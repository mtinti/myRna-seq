#!/usr/bin/env python3
"""Checks of the two job scripts for Slurm clusters, without a cluster and without the pipeline tools.

    python tests/test_slurm/test_slurm_scripts.py

Small programs in tests/test_slurm/programs take the place of apptainer and sacct. The check of existing results
runs the real workflow as a dry run. A full run is replaced by placeholder results. The scripts are made for the
compute nodes of a cluster, so the test needs bash 4 or newer, the GNU versions of cp, mv, date, stat and timeout,
and curl.

A test of a sample from the Sequence Read Archive (SRA) writes its own programs in the place of vdb-dump and df.
So no test asks the archive, and the free space of the machine does not decide a test.
"""
import functools
import hashlib
import http.server
import json
import os
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import threading
import time

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "test_strand"))
from workflow_copy import NOT_COPIED, REPOSITORY, run_tests  # noqa: E402

PROGRAMS = os.path.join(REPOSITORY, "tests", "test_slurm", "programs")
HEADER = "sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag"
INDEX = [f"genome.{part}.bt2" for part in ("1", "2", "3", "4", "rev.1", "rev.2")]
GB = 1024 * 1024
# The question that the array script puts to the Sequence Read Archive (SRA) about a run
SRA_QUESTION = ["-R", "1", "-C", "SPOT_COUNT,BASE_COUNT", "-f", "csv"]
# Spots and bases of a run, and the space in kB that the array script estimates from them: two bytes per base and
# 300 bytes per spot give the unpacked FASTQ files, and the sample needs three times their size.
SRA_SPOTS, SRA_BASES = 10_000_000, 2_000_000_000
SRA_KB = (2 * SRA_BASES + 300 * SRA_SPOTS) // 1024 * 3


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

    def sra_row(self, sample, accession, run_tag=""):
        """Return the line of a sample whose reads the workflow downloads from the SRA"""
        return f"{sample},paired,sra_paired,{accession},,,,{run_tag}"

    def large_row(self, sample, megabytes, run_tag=""):
        """Return the line of a local sample with two read files of the given size together.

        The bytes are random, so that no file system stores them in less space.
        """
        for mate in (1, 2):
            with open(self.path(f"reads/large_{mate}.fastq.gz"), "wb") as out:
                out.write(os.urandom(megabytes * 1024 * 1024 // 2))
        return f"{sample},paired,local,{self.path('reads/large_1.fastq.gz')},{self.path('reads/large_2.fastq.gz')},,,{run_tag}"

    def sra_answers(self, commands=f"echo {SRA_SPOTS},{SRA_BASES}"):
        """Put a program in the place of vdb-dump that runs the bash commands, by default one that prints spots and bases"""
        self.replace_program("vdb-dump", f"#!/bin/bash\n{commands}\n")

    def free_space(self, kilobytes):
        """Put a program in the place of df that reports this free space for every folder"""
        self.replace_program("df", "#!/bin/bash\necho 'Filesystem 1024-blocks Used Available Capacity Mounted on'\n"
                                   f"echo 'stand-in {kilobytes} 0 {kilobytes} 0% /'\n")

    def sra_questions(self):
        """Return the arguments of every call of vdb-dump that the scripts made through the container tool"""
        if not os.path.exists(self.path("calls.txt")):
            return []
        commands = [json.loads(line)["command"] for line in self.read("calls.txt").splitlines()]
        return [command[1:] for command in commands if command[0] == "vdb-dump"]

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

    def begin(self, script, *arguments, **settings):
        """Start a script with bash and return its process"""
        environment = {
            **os.environ, "PATH": os.pathsep.join([self.path("bin"), PROGRAMS, os.environ["PATH"]]),
            "SLURM_SUBMIT_DIR": self.root, "WORKFLOW_DIR": self.workflow, "IMAGE": self.path("image.sif"),
            "WORK_ROOT": self.path("work"), "SAMPLES_CSV": "samples.csv", "REFERENCE_FASTA": self.path("reference/genome.fa"),
            "GTF_FILE": self.path("reference/annotation.gtf"), "RESULTS_DIR": "results", "STEP_LOG_DIR": "steps",
            "SLURM_CPUS_PER_TASK": "2", "CALLS": self.path("calls.txt"), "SACCT_ROWS": self.path("sacct.txt"),
            "PYTHONDONTWRITEBYTECODE": "1", **settings,
        }
        return subprocess.Popen(["bash", os.path.join(self.workflow, script), *arguments], cwd=self.root, env=environment,
                                stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    def start(self, script, *arguments, **settings):
        """Run a script with bash and return (exit code, output)"""
        process = self.begin(script, *arguments, **settings)
        try:
            output, _ = process.communicate(timeout=300)
        except subprocess.TimeoutExpired:
            process.kill()
            raise
        return process.returncode, output

    def task(self, number=1, array=9000, begin=False, **settings):
        """Run one task of a job array. With begin, start it and return its process."""
        return (self.begin if begin else self.start)(
            "submit_snakemake_slurm_array.sh", SLURM_ARRAY_TASK_ID=str(number), SLURM_ARRAY_JOB_ID=str(array),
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


def test_a_run_from_the_sra_that_fits_starts_the_workflow_and_the_log_shows_the_estimate():
    with Cluster() as cluster:
        cluster.sheet(cluster.sra_row("S", "SRR17052082"))
        cluster.free_space(400 * GB)
        cluster.sra_answers()
        code, output = cluster.task()
        assert code == 0 and "published" in output, output
        assert cluster.sra_questions() == [["SRR17052082", *SRA_QUESTION]], "The task did not ask the SRA once, with the accession as one word."
        unpacked_mb = (2 * SRA_BASES + 300 * SRA_SPOTS) // 1024 // 1024
        assert (f"S: the SRA reports {SRA_SPOTS} spots and {SRA_BASES} bases for the run SRR17052082. Estimated from these numbers, "
                f"not measured: unpacked FASTQ files of {unpacked_mb} MB, and {SRA_KB // 1024} MB of space for this sample.\n") in output, output
        assert f"\nfastq_gb=0 sra_estimate_gb={SRA_KB // GB} needed_gb={(SRA_KB + 5 * GB) // GB} free_gb=400\n" in output, output
        assert len(cluster.full_runs()) == 1, "The workflow did not start once."


def test_a_task_stops_before_the_workflow_when_a_run_from_the_sra_needs_more_than_the_free_space():
    with Cluster() as cluster:
        cluster.sheet(cluster.sra_row("S", "SRR17052082"))
        cluster.sra_answers()
        need = SRA_KB + 5 * GB
        # The script asks for more free space than the need, so free space equal to the need is too little.
        for array, free in ((9100, need), (9200, 6 * GB)):
            cluster.free_space(free)
            code, output = cluster.task(array=array)
            case = f"{free} kB free, {need} kB needed"
            assert code == 1 and f"ERROR: not enough free space in {cluster.path('work')}" in output, f"{case}: {output}"
            assert f"The task needs about {need // GB} GB. Of these, {SRA_KB // GB} GB are the estimate for its runs from the SRA" in output, f"{case}: {output}"
            assert not cluster.full_runs(), f"{case}: the workflow started."
            assert os.listdir(cluster.path("work")) == [], f"{case}: the task left its job folder."
        cluster.free_space(need + 1)
        code, output = cluster.task(array=9300)
        assert code == 0 and len(cluster.full_runs()) == 1, f"{need + 1} kB free, {need} kB needed: {output}"


def test_a_task_stops_when_the_sra_gives_no_usable_answer():
    unknown = "echo \"vdb-dump err: name not found while resolving query - failed to resolve accession 'SRR17052082' - no data ( 404 )\" >&2"
    cases = {
        "an accession that the SRA does not know, with exit code 0 as vdb-dump --info ends": (unknown, "printed no numbers, and this message: vdb-dump err: name not found"),
        "an accession that the SRA does not know, with exit code 3": (f"{unknown}; exit 3", "exit code 3 and this message: vdb-dump err: name not found"),
        "no output": ("true", "printed no numbers"),
        "text without numbers": ("echo 'acc    : SRR17052082'; echo 'type   : Database'", "did not print one line with the two numbers"),
        "0 spots and 0 bases": ("echo 0,0", "the SRA reports 0 spots and 0 bases"),
        "0 bases": ("echo 20,0", "the SRA reports 20 spots and 0 bases"),
        "0 spots": ("echo 0,4000", "the SRA reports 0 spots and 4000 bases"),
        "numbers with thousands separators": ("echo '74,578,226,7,457,822,600'", "did not print one line with the two numbers"),
        "a size with thousands separators": ("echo 'size   : 4,574,345,898'", "did not print one line with the two numbers"),
        "a semicolon between the numbers": ("echo '20;4000'", "did not print one line with the two numbers"),
        "a tab between the numbers": ("printf '20\\t4000\\n'", "did not print one line with the two numbers"),
        "a space after the comma": ("echo '20, 4000'", "did not print one line with the two numbers"),
        "quoted numbers": ("echo '\"20\",\"4000\"'", "did not print one line with the two numbers"),
        "one number": ("echo 20", "did not print one line with the two numbers"),
        "three numbers": ("echo 20,4000,4000", "did not print one line with the two numbers"),
        "a negative number": ("echo -20,4000", "did not print one line with the two numbers"),
        "a number that starts with 0": ("echo 020,4000", "did not print one line with the two numbers"),
        "a number with an exponent": ("echo 2e7,4e9", "did not print one line with the two numbers"),
        "a number with a decimal point": ("echo 20.0,4000", "did not print one line with the two numbers"),
        "a number too long for the arithmetic of the shell": ("echo 20,99999999999999999999999", "did not print one line with the two numbers"),
        "two lines": ("echo 20,4000; echo 20,4000", "did not print one line with the two numbers"),
        "an empty line before the numbers": ("echo; echo 20,4000", "did not print one line with the two numbers"),
        "a Windows line end": ("printf '20,4000\\r\\n'", "did not print one line with the two numbers"),
        "a null byte after the numbers": ("printf '20,4000\\0\\n'", "did not print one line with the two numbers"),
        "an answer of many lines": ("yes 20,4000 | head -n 200000", "did not print one line with the two numbers"),
        "numbers and exit code 1": ("echo 20,4000; exit 1", "exit code 1"),
        "a tool that fails": ("echo 'the tool is broken' >&2; exit 1", "exit code 1 and this message: the tool is broken"),
        "a tool that is not in the image": ("echo 'FATAL: \"vdb-dump\": executable file not found in $PATH' >&2; exit 255", "exit code 255"),
        "a tool that does not end": ("sleep 300", "the SRA did not answer within 2 seconds"),
        "an answer whose files are gone": ("rm sra_answer.txt sra_errors.txt", "printed no numbers"),
    }
    for case, (commands, reason) in cases.items():
        with Cluster() as cluster:
            cluster.sheet(cluster.sra_row("S", "SRR17052082"))
            cluster.free_space(400 * GB)
            cluster.sra_answers(commands)
            started = time.time()
            code, output = cluster.task(SRA_QUERY_TRIES="1", SRA_QUERY_SECONDS="2")
            assert code == 1 and "ERROR: S: cannot estimate the space for the run SRR17052082, because" in output, f"{case}: {output}"
            assert reason in output and "state=FAILED" in output, f"{case}: the output does not give the reason '{reason}'.\n{output}"
            assert "To run the task without this estimate, set SRA_SPACE_CHECK=0" in output, f"{case}: {output}"
            assert "fastq_gb=" not in output and not cluster.full_runs(), f"{case}: the task went on to the check of the free space."
            assert os.listdir(cluster.path("work")) == [], f"{case}: the task left its job folder."
            assert time.time() - started < 60, f"{case}: the task took {time.time() - started:.0f} seconds."


def test_a_second_answer_of_the_sra_is_used_when_the_first_attempt_fails():
    with Cluster() as cluster:
        cluster.sheet(cluster.sra_row("S", "SRR17052082"))
        cluster.free_space(400 * GB)
        count = cluster.path("count.txt")
        cluster.sra_answers(f'echo call >> {count}\nif (( $(wc -l < {count}) == 1 )); then echo "no connection" >&2; exit 1; fi\necho {SRA_SPOTS},{SRA_BASES}')
        code, output = cluster.task(SRA_QUERY_TRIES="2")
        assert code == 0, output
        assert "S: attempt 1 of 2 to ask the SRA about the run SRR17052082 gave no usable answer: vdb-dump ended with exit code 1 and this message: no connection" in output, output
        assert len(cluster.sra_questions()) == 2 and f"sra_estimate_gb={SRA_KB // GB} " in output, output
    with Cluster() as cluster:
        cluster.sheet(cluster.sra_row("S", "SRR17052082"))
        cluster.free_space(400 * GB)
        cluster.sra_answers("echo 'no connection' >&2; exit 1")
        code, output = cluster.task(SRA_QUERY_TRIES="2")
        assert code == 1 and "attempt 2 of 2" in output and "cannot estimate the space" in output, output
        assert len(cluster.sra_questions()) == 2 and not cluster.full_runs(), output


def test_a_task_runs_without_the_estimate_only_when_the_setting_says_so():
    with Cluster() as cluster:
        cluster.sheet(cluster.sra_row("S", "SRR17052082"))
        cluster.free_space(6 * GB)
        cluster.sra_answers("exit 1")
        code, output = cluster.task(SRA_QUERY_TRIES="1")
        assert code == 1 and "set SRA_SPACE_CHECK=0" in output, output
        # The remedy that the message names
        code, output = cluster.task(array=9100, SRA_SPACE_CHECK="0")
        assert code == 0 and "published" in output, output
        assert "WARNING: S: SRA_SPACE_CHECK=0, so the check of the free space leaves out the run SRR17052082.\n" in output, output
        assert "\nfastq_gb=0 sra_estimate_gb=not_checked needed_gb=5 free_gb=6\n" in output, output
        assert len(cluster.sra_questions()) == 1, "The task asked the SRA although SRA_SPACE_CHECK is 0."
    for setting, value in (("SRA_SPACE_CHECK", "no"), ("SRA_SPACE_CHECK", ""), ("SRA_SPACE_CHECK", "2"), ("SRA_QUERY_SECONDS", "0"),
                           ("SRA_QUERY_SECONDS", "1.5"), ("SRA_QUERY_TRIES", "0"), ("SRA_QUERY_TRIES", "many")):
        with Cluster() as cluster:
            cluster.sheet(cluster.sra_row("S", "SRR17052082"))
            cluster.sra_answers()
            code, output = cluster.task(**{setting: value})
            # An empty value means that the variable is not set, so the default applies.
            if value == "":
                assert code == 0 and "sra_estimate_gb=" in output and "not_checked" not in output, f"{setting} empty: {output}"
                continue
            assert code == 1 and f"ERROR: {setting} must be" in output, f"{setting}={value}: {output}"
            assert not cluster.sra_questions() and not cluster.full_runs(), f"{setting}={value}: the task went on."


def test_a_text_in_the_sheet_that_is_no_accession_reaches_no_program():
    for check in ("1", "0"):
        with Cluster() as cluster:
            trace = cluster.path("trace")
            texts = ["SRR1 2", f"SRR1;touch {trace}", f"$(touch {trace})", f"`touch {trace}`", f"SRR1|touch {trace}", f"SRR1&&touch {trace}",
                     f"SRR1\ttouch {trace}", "-h", "--help", "-R", "SRR1 --option", "--option=SRR1", "", " ", " SRR1", "SRR1 ", "srr17052082",
                     "SRR", "SRR12x", "XRR12", "../SRR1", "/tmp/SRR1", "https://example.org/SRR1", "SRR1'", 'SRR1"', "*", "SRR1\\", "SRR1234567890123456"]
            cluster.free_space(400 * GB)
            cluster.sra_answers(f"touch {trace}; echo {SRA_SPOTS},{SRA_BASES}")
            cluster.sheet(*[cluster.sra_row(f"S{number}", text) for number, text in enumerate(texts, 1)])
            for number, text in enumerate(texts, 1):
                code, output = cluster.task(number, SRA_SPACE_CHECK=check)
                case = f"The text {text!r} with SRA_SPACE_CHECK={check}"
                assert code == 1 and f"ERROR: S{number}: the source sra_paired needs a run accession of the SRA in file_path_1" in output, f"{case}: {output}"
                assert f"The sheet has '{text}'\n" in output, f"{case}: the message does not show the text.\n{output}"
                assert not os.path.exists(trace), f"{case}: a command ran."
                assert not cluster.sra_questions() and not cluster.full_runs(), f"{case}: a program got the text."
                assert os.listdir(cluster.path("work")) == [], f"{case}: the task left its job folder."


def test_local_and_downloaded_samples_log_the_numbers_of_their_files_and_ask_nothing():
    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *_words):
            pass

    with Cluster() as cluster:
        cluster.free_space(400 * GB)
        cluster.sra_answers()
        large = cluster.large_row("LARGE", 160)
        server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=cluster.path("reads")))
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            link = f"http://127.0.0.1:{server.server_address[1]}"
            sums = [md5(cluster.path(f"reads/large_{mate}.fastq.gz")) for mate in (1, 2)]
            cluster.sheet(cluster.row("SMALL"), large, f"LINKS,paired,ftp,{link}/large_1.fastq.gz,{link}/large_2.fastq.gz,{sums[0]},{sums[1]},")
            # 160 MB of FASTQ files need seven times their size and 5 GB: 6.09 GB.
            for number, name, download, line in ((1, "SMALL", "0", "fastq_gb=0 needed_gb=5 free_gb=400"),
                                                 (2, "LARGE", "0", "fastq_gb=0 needed_gb=6 free_gb=400"),
                                                 (3, "LINKS", "1", "fastq_gb=0 needed_gb=6 free_gb=400"),
                                                 # Without DOWNLOAD=1 the workflow downloads the files, and the task has none to count.
                                                 (3, "LINKS", "0", "fastq_gb=0 needed_gb=5 free_gb=400")):
                # The download gate renews its slot in a process that outlives the task by one such interval.
                code, output = cluster.task(number, array=9000 + 100 * int(download), DOWNLOAD=download, GATE_HEARTBEAT_SECONDS="1")
                assert code == 0, f"{name}: {output}"
                assert f"\n{line}\n" in output, f"{name} with DOWNLOAD={download}: the line of the free space is not '{line}'.\n{output}"
                assert "sra" not in output.lower().replace(cluster.root.lower(), ""), f"{name}: the output names the SRA.\n{output}"
                os.rename(cluster.path("results", name), cluster.path("results", f"{name}.{download}"))
            assert not cluster.sra_questions(), "A task without a sample from the SRA asked the SRA."
            # Too little space stops such a task with the message that the instructions list.
            cluster.free_space(6 * GB)
            code, output = cluster.task(2, array=9300)
            assert code == 1 and output.count("not enough free space in") == 1, output
            assert f"ERROR: not enough free space in {cluster.path('work')} on " in output and "The task needs" not in output, output
        finally:
            server.shutdown()
            server.server_close()


def test_a_task_adds_the_space_of_its_local_samples_and_of_its_runs_from_the_sra():
    answers = f'case "$1" in SRR111) echo {SRA_SPOTS},{SRA_BASES} ;; SRR222) echo {2 * SRA_SPOTS},{2 * SRA_BASES} ;; *) exit 1 ;; esac'
    with Cluster() as cluster:
        cluster.sra_answers(answers)
        cluster.sheet(cluster.large_row("A", 160, "mixed"), cluster.sra_row("B", "SRR111", "mixed"),
                      cluster.sra_row("C", "SRR111", "both"), cluster.sra_row("D", "SRR222", "both"), cluster.sra_row("E", "SRR111"))
        local_kb = 7 * int(subprocess.run(["du", "-kc", cluster.path("reads/large_1.fastq.gz"), cluster.path("reads/large_2.fastq.gz")],
                                          capture_output=True, text=True, check=True).stdout.splitlines()[-1].split()[0])
        mixed = local_kb + SRA_KB + 5 * GB
        assert mixed // GB == 25 and (SRA_KB + 5 * GB) // GB == 24 and (local_kb + 5 * GB) // GB == 6, "The sizes of this test do not show the sum."
        cluster.free_space(400 * GB)
        code, output = cluster.task(1)
        assert code == 0 and "\nfastq_gb=0 sra_estimate_gb=19 needed_gb=25 free_gb=400\n" in output, output
        assert cluster.sra_questions() == [["SRR111", *SRA_QUESTION]], "The task did not ask once, for its one run from the SRA."
        code, output = cluster.task(2)
        assert code == 0 and f"\nfastq_gb=0 sra_estimate_gb={3 * SRA_KB // GB} needed_gb={(3 * SRA_KB + 5 * GB) // GB} free_gb=400\n" in output, output
        assert [question[0] for question in cluster.sra_questions()[1:]] == ["SRR111", "SRR222"], "The task did not ask once for each of its two runs."
        # Space that is enough for the run alone and for the local sample alone, but not for both
        cluster.free_space(mixed - 1000)
        code, output = cluster.task(3)
        assert code == 0, f"The run alone fits: {output}"
        os.rename(cluster.path("results/mixed"), cluster.path("results/mixed.previous"))
        code, output = cluster.task(1, array=9100)
        assert code == 1 and "not enough free space" in output and "The task needs about 25 GB. Of these, 19 GB are the estimate" in output, output
        assert len(cluster.full_runs()) == 3, "The task with both samples started the workflow."


def test_the_task_list_the_status_and_a_finished_task_do_not_ask_the_sra():
    with Cluster() as cluster:
        cluster.sheet(cluster.sra_row("S", "SRR17052082"))
        cluster.free_space(400 * GB)
        cluster.sra_answers()
        code, output = cluster.task()
        assert code == 0 and len(cluster.sra_questions()) == 1, output
        code, output = cluster.task(array=9100)
        assert code == 0 and "Nothing to do." in output, output
        cluster.put("sacct.txt", "")
        for arguments in (["--tasks"], ["--status", "9000"]):
            code, output = cluster.start("submit_snakemake_slurm_array.sh", *arguments)
            assert code == 0, output
        assert len(cluster.sra_questions()) == 1, "A call that starts no workflow asked the SRA."


def test_a_cancelled_task_ends_at_once_while_it_waits_for_the_sra():
    with Cluster() as cluster:
        cluster.sheet(cluster.sra_row("S", "SRR17052082"))
        cluster.free_space(400 * GB)
        asked = cluster.path("asked.txt")
        cluster.sra_answers(f"echo $$ > {asked}\nexec sleep 300")
        process = cluster.task(begin=True, SRA_QUERY_SECONDS="600")
        try:
            for _moment in range(600):
                if os.path.exists(asked) and cluster.read("asked.txt").strip():
                    break
                time.sleep(0.1)
            else:
                raise AssertionError("The task did not ask the SRA within 60 seconds.")
            cancelled = time.time()
            process.send_signal(signal.SIGTERM)
            output, _ = process.communicate(timeout=60)
        finally:
            process.kill()
        assert process.returncode == 143 and "The job received a signal" in output and "state=FAILED" in output, output
        assert time.time() - cancelled < 30, f"The task ended {time.time() - cancelled:.0f} seconds after the signal."
        assert os.listdir(cluster.path("work")) == [], "The task left its job folder."
        question = int(cluster.read("asked.txt"))
        for _moment in range(100):
            try:
                os.kill(question, 0)
            except ProcessLookupError:
                break
            time.sleep(0.1)
        else:
            raise AssertionError("The question to the SRA still runs 10 seconds after the task ended.")


if __name__ == "__main__":
    if subprocess.run(["bash", "-c", "(( BASH_VERSINFO[0] >= 4 )) && date -Is && cp --version && mv --version && timeout --version && curl --version"],
                      capture_output=True).returncode:
        sys.exit("This test needs bash 4 or newer, the GNU versions of cp, mv, date and timeout, and curl. On a Mac, run it in the image of the workflow.")
    run_tests(globals(), "job scripts for Slurm")
