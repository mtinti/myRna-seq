#!/usr/bin/env python3
"""Checks of the two job scripts for Slurm clusters, without a cluster and without the pipeline tools.

    python tests/test_slurm/test_slurm_scripts.py

Small programs in tests/test_slurm/programs take the place of apptainer and sacct. The check of existing results
runs the real workflow as a dry run. A full run is replaced by placeholder results. The scripts are made for the
compute nodes of a cluster, so the test needs bash 4 or newer and the GNU versions of cp, mv, date and stat.
"""
import hashlib
import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "test_strand"))
from workflow_copy import NOT_COPIED, REPOSITORY, run_tests  # noqa: E402

PROGRAMS = os.path.join(REPOSITORY, "tests", "test_slurm", "programs")
HEADER = "sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag"
INDEX = [f"genome.{part}.bt2" for part in ("1", "2", "3", "4", "rev.1", "rev.2")]


def md5(path):
    with open(path, "rb") as handle:
        return hashlib.md5(handle.read()).hexdigest()


class Cluster:
    """A temporary folder with the workflow, a reference, reads, and the settings of the array script"""

    def __init__(self):
        self.root = os.path.realpath(tempfile.mkdtemp(prefix="slurm_scripts_"))
        self.workflow = self.path("workflow")
        os.makedirs(self.workflow)
        for name in ("Snakefile", "rules", "envs"):
            source = os.path.join(REPOSITORY, name)
            if os.path.isdir(source):
                shutil.copytree(source, os.path.join(self.workflow, name), ignore=shutil.ignore_patterns(*NOT_COPIED))
            else:
                shutil.copy2(source, self.workflow)
        for name in ("submit_snakemake_slurm.sh", "submit_snakemake_slurm_array.sh", "slurm_download_lib.sh"):
            shutil.copy2(os.path.join(REPOSITORY, name), self.workflow)
        self.put("image.sif", "not an image\n")
        self.put("reference/genome.fa", ">chr\nACGTACGT\n")
        self.put("reference/annotation.gtf", 'chr\tx\tCDS\t1\t9\t.\t+\t0\tgene_id "gene1";\n')
        self.put("reads/A_1.fastq.gz", "reads 1\n")
        self.put("reads/A_2.fastq.gz", "reads 2\n")
        self.configure()
        self.sheet(self.row("SOLO"))
        os.makedirs(self.path("work"))
        os.makedirs(self.path("bin"))

    def __enter__(self):
        return self

    def __exit__(self, *_error):
        shutil.rmtree(self.root, ignore_errors=True)

    def path(self, *parts):
        return os.path.join(self.root, *parts)

    def put(self, name, text):
        path = self.path(name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", newline="") as out:
            out.write(text)
        return path

    def read(self, name):
        with open(self.path(name)) as handle:
            return handle.read()

    def row(self, sample, run_tag=""):
        return f"{sample},paired,local,{self.path('reads/A_1.fastq.gz')},{self.path('reads/A_2.fastq.gz')},,,{run_tag}"

    def sheet(self, *rows, end="\n", last_end=True):
        self.put("samples.csv", end.join([HEADER, *rows]) + (end if last_end else ""))

    def configure(self, **settings):
        """Write the configuration file: config.yaml of the repository with some settings changed"""
        import yaml
        with open(os.path.join(REPOSITORY, "config.yaml")) as handle:
            self.put("config.yaml", yaml.safe_dump({**yaml.safe_load(handle), "selected_samples": [], **settings}))

    def write_index(self, fasta=None, names=("genome.fa", *INDEX), style="{sum}  {name}"):
        """Write six index files and REFERENCE.md5. fasta is the text of a FASTA file that replaces the first one later."""
        for name in INDEX:
            self.put(f"reference/{name}", f"index file {name}\n")
        lines = [style.format(sum=md5(self.path("reference", name)), name=name) for name in names]
        self.put("reference/REFERENCE.md5", "\n".join(lines) + "\n")
        if fasta:
            self.put("reference/genome.fa", fasta)
            # The new FASTA file keeps an old file time, as cp -p and rsync -t leave it.
            os.utime(self.path("reference/genome.fa"), (1, 1))

    def replace_program(self, name, text):
        """Put a program in front of the PATH of the job"""
        path = self.put(f"bin/{name}", text)
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)

    def start(self, script, *arguments, **settings):
        """Start a script with bash and return (exit code, output)"""
        environment = {
            **os.environ, "PATH": os.pathsep.join([self.path("bin"), PROGRAMS, os.environ["PATH"]]),
            "SLURM_SUBMIT_DIR": self.root, "WORKFLOW_DIR": self.workflow, "IMAGE": self.path("image.sif"),
            "WORK_ROOT": self.path("work"), "SAMPLES_CSV": "samples.csv", "REFERENCE_FASTA": self.path("reference/genome.fa"),
            "GTF_FILE": self.path("reference/annotation.gtf"), "RESULTS_DIR": "results", "STEP_LOG_DIR": "steps",
            "SLURM_CPUS_PER_TASK": "2", "CALLS": self.path("calls.txt"), "SACCT_ROWS": self.path("sacct.txt"),
            "PYTHONDONTWRITEBYTECODE": "1", **settings,
        }
        done = subprocess.run(["bash", os.path.join(self.workflow, script), *arguments], cwd=self.root, env=environment,
                              stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=300)
        return done.returncode, done.stdout

    def task(self, number=1, array=9000, **settings):
        """Run one task of a job array"""
        return self.start("submit_snakemake_slurm_array.sh", SLURM_ARRAY_TASK_ID=str(number), SLURM_ARRAY_JOB_ID=str(array),
                          SLURM_JOB_ID=str(array + number), **settings)

    def status(self, *rows):
        """Return {task: [name, state, job, elapsed, max_rss]} for rows of sacct"""
        self.put("sacct.txt", "".join(f"{row}\n" for row in rows))
        code, output = self.start("submit_snakemake_slurm_array.sh", "--status", "2001", "2050")
        assert code == 0, output
        return {line.split("\t")[0]: line.split("\t")[1:] for line in output.splitlines()[1:]}

    def full_runs(self):
        """Return the notes of the full runs of the workflow"""
        if not os.path.exists(self.path("calls.txt")):
            return []
        return [note for note in map(json.loads, self.read("calls.txt").splitlines()) if note["full_run"]]

    def snapshot(self, folder="."):
        """Return {path: (content, file time)} of a folder"""
        found = {}
        for parent, folders, files in os.walk(self.path(folder)):
            for name in folders:
                found[os.path.join(parent, name)] = None
            for name in files:
                path = os.path.join(parent, name)
                with open(path, "rb") as handle:
                    found[path] = (handle.read(), os.stat(path).st_mtime_ns)
        return found


def test_a_group_on_the_last_lines_is_whole_with_and_without_a_final_line_end():
    for end in ("\n", "\r\n"):
        for last_end in (True, False):
            with Cluster() as cluster:
                cluster.sheet(cluster.row("SOLO"), cluster.row("A", "pair"), cluster.row("B", "pair"), end=end, last_end=last_end)
                code, output = cluster.task(2)
                case = f"Line end {end!r}, final line end {last_end}"
                assert code == 0, f"{case}: {output}"
                assert "samples: A B\n" in cluster.read("results/pair/copy_complete.txt"), f"{case}: the group is not whole."
                assert cluster.read("results/pair/pair_counts_paired_all.txt").endswith("\t2\n"), case


def test_a_single_sample_on_a_last_line_without_a_line_end_is_processed():
    with Cluster() as cluster:
        cluster.sheet(cluster.row("FIRST"), cluster.row("LAST"), last_end=False)
        code, output = cluster.task(2)
        assert code == 0, output
        assert "samples: LAST\n" in cluster.read("results/LAST/copy_complete.txt")


def test_a_task_stops_when_the_lines_of_its_samples_do_not_fit_the_task_list():
    with Cluster() as cluster:
        # The sample A stands alone and in a group, so two lines have the name of the one sample of task 1.
        cluster.sheet(cluster.row("A"), cluster.row("A", "pair"), cluster.row("B", "pair"))
        code, output = cluster.task(1)
        assert code == 1 and "gives A the samples A, but the lines read" in output, output
        assert not cluster.full_runs() and not os.path.exists(cluster.path("results")), "The task did not stop before it made files."


def test_an_index_with_matching_md5_sums_is_used():
    for style in ("{sum}  {name}", "{sum} *{name}", "{sum}  ./{name}"):
        with Cluster() as cluster:
            cluster.write_index(style=style)
            code, output = cluster.task()
            assert code == 0 and "bowtie2 index: copied from" in output, output
            assert cluster.full_runs()[0]["index"] == INDEX, output


def test_an_index_that_is_not_proven_to_fit_the_fasta_is_not_used():
    def without(name):
        return [other for other in ("genome.fa", *INDEX) if other != name]

    cases = {
        "a replaced FASTA": (lambda cluster: cluster.write_index(fasta=">chr\nTTTTTTTT\n"), "genome.fa does not have the md5"),
        "a list without the FASTA": (lambda cluster: cluster.write_index(names=without("genome.fa")), "does not list genome.fa"),
        "a list without one index file": (lambda cluster: cluster.write_index(names=without(INDEX[5])), f"does not list {INDEX[5]}"),
        "a changed index file": (lambda cluster: (cluster.write_index(), cluster.put(f"reference/{INDEX[2]}", "other\n")), f"{INDEX[2]} does not have"),
        "a missing index file": (lambda cluster: (cluster.write_index(), os.remove(cluster.path("reference", INDEX[4]))), f"has no file {INDEX[4]}"),
        "no list": (lambda cluster: (cluster.write_index(), os.remove(cluster.path("reference/REFERENCE.md5"))), "has no file REFERENCE.md5"),
    }
    for case, (prepare, reason) in cases.items():
        with Cluster() as cluster:
            prepare(cluster)
            code, output = cluster.task()
            assert code == 0 and "the workflow builds it in this task" in output and reason in output, f"{case}: {output}"
            assert cluster.full_runs()[0]["index"] == [], f"{case}: the workflow got the index."


def test_a_finished_task_ends_at_once_and_changes_nothing():
    with Cluster() as cluster:
        code, output = cluster.task()
        assert code == 0, output
        before = cluster.snapshot("results")
        # The reads are often gone when a user submits the whole array again.
        shutil.rmtree(cluster.path("reads"))
        code, output = cluster.task(array=9100)
        assert code == 0 and "Nothing to do." in output and "state=COMPLETED" in output, output
        assert cluster.snapshot("results") == before, "The task changed the finished results."
        assert len(cluster.full_runs()) == 1, "The task started a full run."
        assert os.listdir(cluster.path("work")) == [], "The task left its job folder."
        last = json.loads(cluster.read("calls.txt").splitlines()[-1])
        assert f"{cluster.path('results/SOLO')}:{cluster.path('results/SOLO')}:ro" in last["binds"], "The results are not bound read-only."


def test_a_task_stops_when_the_existing_results_do_not_fit_and_works_after_the_remedy():
    def partial_group(cluster):
        cluster.sheet(cluster.row("SOLO"), cluster.row("B", "SOLO"))

    def one_file_missing(cluster):
        os.remove(cluster.path("results/SOLO/SOLO_rpkm_paired_all.txt"))

    def only_the_marker(cluster):
        for name in os.listdir(cluster.path("results/SOLO")):
            if name != "copy_complete.txt":
                os.remove(cluster.path("results/SOLO", name))

    cases = {
        "write_cram": (lambda cluster: (cluster.put("reference/genome.fa.fai", "chr\t8\t5\t8\t9\n"), cluster.configure(write_cram=True)), "are not finished"),
        "strand_check": (lambda cluster: cluster.configure(strand_check=True), "are not finished"),
        "bowtie2_options": (lambda cluster: cluster.configure(bowtie2_options="--very-sensitive"), "bowtie2_options of this run"),
        "min_mapping_quality": (lambda cluster: cluster.configure(min_mapping_quality=10), "min_mapping_quality of this run"),
        "one more sample in the group": (partial_group, "are not those of the sample sheet"),
        "a missing file": (one_file_missing, "are not finished"),
        "only the marker": (only_the_marker, "are not finished"),
    }
    for case, (change, reason) in cases.items():
        with Cluster() as cluster:
            code, output = cluster.task()
            assert code == 0, output
            change(cluster)
            before = cluster.snapshot("results")
            code, output = cluster.task(array=9100)
            assert code == 1 and reason in output and "Nothing to do" not in output, f"{case}: {output}"
            assert cluster.path("results/SOLO") in output and "check/results" not in output, f"{case}: the output does not name the folder of the results.\n{output}"
            assert cluster.snapshot("results") == before, f"{case}: the task changed the existing results."
            assert len(cluster.full_runs()) == 1, f"{case}: the task started a full run."
            assert os.listdir(cluster.path("work")) == [], f"{case}: the task left its job folder."
            state = cluster.status("2050_1|FAILED|00:00:03||2026-01-02T00:00:00")["1"][1]
            assert state == "failed: FAILED, older results exist", f"{case}: the status is {state}."
            os.rename(cluster.path("results/SOLO"), cluster.path("results/SOLO.previous"))
            code, output = cluster.task(array=9200)
            assert code == 0 and "published" in output, f"{case}, after the remedy: {output}"


def test_a_copy_that_differs_with_the_same_size_is_not_published():
    with Cluster() as cluster:
        real = shutil.which("cp")
        cluster.replace_program("cp", f"""#!/bin/bash
{real} "$@" || exit
target=${{!#}}
if [[ "$target" == *.incoming_*/ ]]; then echo wrong999 > "$target/SOLO_all.bw"; fi
""")
        code, output = cluster.task()
        assert code == 1 and "differs from the job folder" in output, output
        assert not any("SOLO" in name for name in os.listdir(cluster.path("results"))), "The damaged copy is in the results."


def test_the_report_of_a_failed_cram_check_is_kept_by_both_scripts():
    with Cluster() as cluster:
        code, output = cluster.task(STAND_IN_FAILS="cram")
        assert code == 1 and "starts again from the FASTQ files" in output, output
        kept = cluster.path("steps/SOLO_9000_1/processing/SOLO")
        assert "CRAM 10, BAM 12" in cluster.read(f"{kept}/cram/cram_check.failed.tsv")
        assert os.listdir(f"{kept}/cram") == ["cram_check.failed.tsv"], "The CRAM file was copied with the report."
        assert os.path.exists(f"{kept}/logs/cram_check.log") and os.listdir(cluster.path("work")) == []
    with Cluster() as cluster:
        shutil.copy2(cluster.path("samples.csv"), cluster.workflow)
        cluster.configure(samples_csv="samples.csv", results_dir="results", reference_fasta=cluster.path("reference/genome.fa"),
                          gtf_file=cluster.path("reference/annotation.gtf"))
        code, output = cluster.start("submit_snakemake_slurm.sh", SLURM_SUBMIT_DIR=cluster.workflow, SLURM_JOB_ID="7001", STAND_IN_FAILS="cram",
                                     CONFIGFILE=cluster.path("config.yaml"), SCRATCH=cluster.path("work"), STEP_LOG_DIR=cluster.path("steps"))
        assert code == 1 and "starts again from the FASTQ files" in output, output
        assert "CRAM 10, BAM 12" in cluster.read("steps/7001/processing/SOLO/cram/cram_check.failed.tsv")
        assert os.listdir(cluster.path("work")) == []


def test_the_annotation_of_the_counts_is_published():
    with Cluster() as cluster:
        cluster.sheet(cluster.row("A"), cluster.row("B"), cluster.row("C"))
        runs = {1: "# command 1\nchr\tgene1\n", 2: "# command 2\nchr\tgene1\n", 3: "# command 1\nchr\tother gene\n"}
        for number, text in runs.items():
            code, output = cluster.task(number, STAND_IN_ANNOTATION=text)
            assert code == 0, output
            assert ("differs from the one of this task" in output) == (number == 3), output
        assert cluster.read("results/annotation.gtf") == runs[1], "A later task replaced the shared annotation."
        own = [name for name in "ABC" if os.path.exists(cluster.path(f"results/{name}/annotation.gtf"))]
        assert own == ["C"] and cluster.read("results/C/annotation.gtf") == runs[3], f"The tasks {own} have an annotation of their own."
        assert sorted(os.listdir(cluster.path("results"))) == ["A", "B", "C", "annotation.gtf"], "A temporary file is left."


def test_the_status_names_the_newest_job_in_any_order_of_the_rows():
    old = ["2001_1|FAILED|00:00:07||2026-01-01T10:00:00", "2001_1.batch|FAILED|00:00:07|305912K|2026-01-01T10:00:00"]
    for new, expected in {
        "2050_1|RUNNING|00:00:05||2026-01-02T10:00:00": ["running", "2050_1", "00:00:05", ""],
        "2050_[1,4%2]|PENDING|00:00:00||2026-01-02T10:00:00": ["waiting", "2050_1", "", ""],
        "2050_1|CANCELLED by 12|00:00:09||2026-01-02T10:00:00": ["failed: CANCELLED", "2050_1", "00:00:09", ""],
    }.items():
        with Cluster() as cluster:
            for rows in ([*old, new], [new, *old]):
                found = cluster.status(*rows)["1"][1:]
                assert found == expected, f"The rows {rows} give {found}."
            assert cluster.status()["1"][1] == "waiting or not submitted"


def test_the_status_of_a_finished_task_shows_the_job_that_made_the_results():
    rows = ["2050_1|COMPLETED|00:00:09||2026-01-02T10:00:00", "2050_1.batch|COMPLETED|00:00:09|1024K|2026-01-02T10:00:00",
            "2001_1|COMPLETED|00:20:00||2026-01-01T10:00:00", "2001_1.batch|COMPLETED|00:20:00|1320148K|2026-01-01T10:00:00"]
    with Cluster() as cluster:
        for array in (2001, 2050):
            code, output = cluster.task(array=array)
            assert code == 0, output
        assert cluster.status(*rows)["1"] == ["SOLO", "completed", "2001_1", "00:20:00", "1320148K"]
        # Results without the id of a job, for example of the script for one job
        os.remove(cluster.path("results/SOLO/slurm_job.txt"))
        assert cluster.status(*rows)["1"] == ["SOLO", "completed", "2050_1", "00:00:09", "1024K"]


def test_the_task_list_and_the_status_write_nothing():
    with Cluster() as cluster:
        cluster.put("sacct.txt", "2001_1|FAILED|00:00:07||2026-01-01T10:00:00\n")
        before = cluster.snapshot()
        for arguments in (["--tasks"], ["--status", "2001"]):
            code, output = cluster.start("submit_snakemake_slurm_array.sh", *arguments, DOWNLOAD="1", KEEP_FAILED="1", SLURM_ARRAY_TASK_ID="1")
            assert code == 0, output
            assert cluster.snapshot() == before, f"{arguments[0]} made or changed a file."


if __name__ == "__main__":
    if subprocess.run(["bash", "-c", "(( BASH_VERSINFO[0] >= 4 )) && date -Is && cp --version && mv --version"], capture_output=True).returncode:
        sys.exit("This test needs bash 4 or newer and the GNU versions of cp, mv and date. On a Mac, run it in the image of the workflow.")
    run_tests(globals(), "job scripts for Slurm")
