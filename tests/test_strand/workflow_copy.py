"""Helpers for the tests that run the workflow without the pipeline tools.

Each test works on a copy of the workflow in a temporary folder. The tests put placeholder
files into the results folder and the processing folder of the copy, then start Snakemake
there. The checkout and its .snakemake folder stay as they are.

Snakemake also schedules work when an input is newer than a marker. That hides a skipped
sample. So every file of the copy gets an old file time, and the placeholders get later
times in the order in which the workflow makes them.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

# Keep the repository free of __pycache__ files written by the tests.
sys.dont_write_bytecode = True

REPOSITORY = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

PAIRED = "STRAND_PAIRED_SENSE"
PAIRED_2 = "STRAND_PAIRED_ANTISENSE"
SINGLE = "STRAND_SINGLE_SENSE"
SINGLE_2 = "STRAND_SINGLE_ANTISENSE"
NANOPORE = "STRAND_NANOPORE_SENSE"
ALL_SAMPLES = (PAIRED, PAIRED_2, SINGLE, SINGLE_2, NANOPORE)

# Names in the checkout that are caches, hidden files or output of the tests
NOT_COPIED = ("__pycache__", ".*", "test_out", "output", "strand_test.??????", "strand_probes.??????",
              "cram_test.??????", "cram_probes.??????")

SHEET = "tests/test_strand/samples_strand.csv"

# The steps after which keep_processing can stop, in the order of the workflow
STEPS = ("align", "merge", "duplicates", "count_all", "count_unique", "benchmarks")


def read_type(sample):
    """Return the read type of a sample of the strand test"""
    return "nanopore" if "NANOPORE" in sample else "paired" if "PAIRED" in sample else "single"


def read_gene_columns(annotation=os.path.join("tests", "test_strand", "genome", "strand_annotation.gtf")):
    """Return the first six columns that featureCounts writes for the CDS features of a GTF file with one CDS per gene"""
    rows = []
    with open(os.path.join(REPOSITORY, annotation)) as handle:
        for line in handle:
            columns = line.rstrip("\n").split("\t")
            if len(columns) == 9 and columns[2] == "CDS":
                gene = re.search(r'gene_id "([^"]+)"', columns[8]).group(1)
                start, end = columns[3:5]
                rows.append("\t".join([gene, columns[0], start, end, columns[6], str(int(end) - int(start) + 1)]))
    return rows


GENE_COLUMNS = read_gene_columns()


def count_table(strandedness, text="new", quality=2, gene_columns=GENE_COLUMNS):
    """Return a placeholder count table with the first line that featureCounts writes and the genes of the strand test.

    The text stands in the name of the last column, so tables with other texts differ.

    quality is the threshold after -Q. The rules write -Q only for the table of unique reads. The placeholder
    of the other table has it too, and the workflow does not read it there.
    """
    option = f'"-s" "{strandedness}" ' if strandedness else ""
    return (
        '# Program:featureCounts v2.1.1; Command:"featureCounts" "-p" "-B" "-C" "-M" "-O" "--countReadPairs" '
        f'{option}"-T" "2" "-t" "CDS" "-g" "gene_id" "-Q" "{quality}" "-a" "genes.gtf" "-o" "counts.txt" "reads.bam" \n'
        f"Geneid\tChr\tStart\tEnd\tStrand\tLength\t{text}.bam\n" + "".join(f"{columns}\t1\n" for columns in gene_columns)
    )


class Run:
    """The outcome of one start of Snakemake: exit code, output and number of jobs per rule"""

    def __init__(self, code, output, errors):
        self.code = code
        self.text = output + errors
        self.errors = errors
        self.jobs = {}
        table = re.search(r"^job +count\n-+ +-+\n((?:\S+ +\d+\n)+)", self.text, re.M)
        if table:
            for line in table.group(1).splitlines():
                rule, count = line.split()
                self.jobs[rule] = int(count)
        self.total = self.jobs.pop("total", 0)

    def says(self, message):
        """Tell whether a line of the output ends with the message.

        Snakemake writes a line and its end in two steps. A message that a job writes in between follows the text
        of Snakemake on the same line. The commands of a failed job, which Snakemake prints, do not end with a message.
        """
        return any(line.endswith(message) for line in self.text.splitlines())

    def tail(self):
        """Return the end of the output, for the message of a failed check"""
        return f"exit code {self.code}, {self.total} jobs\n" + "\n".join(line[:200] for line in self.text.splitlines()[-25:])


class WorkflowCopy:
    """A copy of the workflow in a temporary folder. Use it in a with statement."""

    # The folders with the data of the tests that the copy holds
    TEST_FOLDERS = (os.path.join("tests", "test_strand"),)

    def __init__(self):
        self.root = tempfile.mkdtemp(prefix="strand_workflow_")
        self.folder = os.path.join(self.root, "workflow")
        self.start = time.time() - 100000
        self.clock = self.start
        leave_out = shutil.ignore_patterns(*NOT_COPIED)
        os.makedirs(self.folder)
        for name in ("Snakefile", "config.yaml", "rules", "envs", *self.TEST_FOLDERS):
            source, target = os.path.join(REPOSITORY, name), os.path.join(self.folder, name)
            if os.path.isdir(source):
                shutil.copytree(source, target, ignore=leave_out)
            else:
                shutil.copy2(source, target)
        for folder, _folders, files in os.walk(self.folder):
            for name in files:
                os.utime(os.path.join(folder, name), (self.start, self.start))

    def __enter__(self):
        return self

    def __exit__(self, *_error):
        shutil.rmtree(self.root, ignore_errors=True)

    def path(self, *parts):
        return os.path.join(self.folder, *parts)

    def put(self, path, text="old\n"):
        """Write a file that is one second newer than the file written before it"""
        path = self.path(path)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as out:
            out.write(text)
        self.clock += 1
        os.utime(path, (self.clock, self.clock))
        return path

    def read(self, path):
        with open(self.path(path)) as handle:
            return handle.read()

    def exists(self, path):
        return os.path.lexists(self.path(path))

    def move_aside(self, path):
        """Move a file or folder out of the workflow folder, as the messages ask the user to do"""
        aside = os.path.join(self.root, "aside")
        os.makedirs(aside, exist_ok=True)
        os.rename(self.path(path), os.path.join(aside, f"{len(os.listdir(aside))}_{os.path.basename(path)}"))

    def snapshot(self, folder):
        """Return {path: (content, file time)} of all files below a folder. A folder has the value None, a link its target."""
        found = {}
        for parent, folders, files in os.walk(self.path(folder)):
            for name in folders:
                found[os.path.relpath(os.path.join(parent, name), self.folder)] = None
            for name in files:
                path = os.path.join(parent, name)
                if os.path.islink(path):
                    found[os.path.relpath(path, self.folder)] = os.readlink(path)
                    continue
                with open(path, "rb") as handle:
                    found[os.path.relpath(path, self.folder)] = (handle.read(), os.stat(path).st_mtime_ns)
        return found

    def write_sheet(self, run_tags, name="sheet.csv"):
        """Write a sample sheet. run_tags maps samples of the strand test to run tags, in the order of the rows."""
        with open(self.path(SHEET)) as handle:
            header, *rows = handle.read().splitlines()
        # Every row of the sheet of the strand test ends with an empty run tag.
        by_sample = {row.split(",")[0]: row for row in rows}
        self.put(name, "\n".join([header] + [by_sample[sample] + tag for sample, tag in run_tags.items()]) + "\n")
        os.utime(self.path(name), (self.start, self.start))
        return name

    def snakemake(self, *options, sheet=SHEET, selected=None, strand_check=False, strandedness=0,
                  results="results", processing="processing", cleanup=False, hook=None,
                  stdin=subprocess.DEVNULL, timeout=300, more_config=None, programs=None):
        """Start Snakemake in the copy and return the Run. The options come before --config.

        hook is (text, commands): the shell of each job whose commands hold the text first runs
        these bash commands. The tests use it to change files at that moment or to kill a job.
        more_config holds settings that this function does not name, or other values for its settings.
        programs is a folder whose programs take the place of installed ones.
        """
        config = {
            "processing_dir": processing, "results_dir": results, "benchmark_dir": "benchmarks",
            "reference_fasta": "tests/test_strand/genome/strand_genome.fa",
            "gtf_file": "tests/test_strand/genome/strand_annotation.gtf",
            "samples_csv": sheet, "strandedness": strandedness, "strand_check": strand_check,
            "cleanup_processing": cleanup, "max_cores": 1,
        }
        for step in ("align", "coverage", "fastp", "featurecounts", "flagstat", "nanopore_align"):
            config[f"cores_{step}"] = 1
        if selected is not None:
            config["selected_samples"] = selected
        config.update(more_config or {})
        command = ["snakemake", "--cores", "2", *options, "--config", *(f"{key}={value}" for key, value in config.items())]
        environment = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
        if programs:
            environment["PATH"] = programs + os.pathsep + environment["PATH"]
        if hook:
            # bash reads the file in BASH_ENV before it runs the commands of a job.
            hook_file = os.path.join(self.root, "hook.sh")
            with open(hook_file, "w") as out:
                out.write(f'if [[ "${{BASH_EXECUTION_STRING:-}}" == *"{hook[0]}"* ]]; then\n{hook[1]}\nfi\n')
            environment["BASH_ENV"] = hook_file
        done = subprocess.run(
            command, cwd=self.folder, text=True, stdin=stdin, stdout=subprocess.PIPE,
            stderr=subprocess.PIPE, env=environment, timeout=timeout,
        )
        return Run(done.returncode, done.stdout, done.stderr)

    def run_job_process(self, commands, **settings):
        """Run a job in a process of its own, after the bash commands, and return the Run.

        Snakemake starts such a process for a rule with Python code, and the process reads the
        Snakefile again. The job checks a download from SRA. A function replaces the download
        tool. It writes two short read files and then runs the commands.
        """
        sample = "SRA_SAMPLE"
        self.put("sra.csv", "sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag\n"
                            f"{sample},paired,sra_paired,{sample},,,,\n")
        reads = f"processing/{sample}/sra_download/{sample}"
        tool = (f"fasterq-dump() {{\nprintf '@r\\nA\\n+\\nI\\n' | tee {reads}_1.fastq > {reads}_2.fastq\n{commands}\n}}")
        return self.snakemake(f"processing/{sample}/sra_download/.validated", sheet="sra.csv",
                              hook=("fasterq-dump", tool), **settings)

    def dry_run(self, *options, **settings):
        return self.snakemake("--dry-run", *options, **settings)

    def forget_records(self):
        """Remove the records that Snakemake keeps of earlier runs in this copy"""
        shutil.rmtree(self.path(".snakemake"), ignore_errors=True)

    @staticmethod
    def main_files(run_tag, kind="paired"):
        """Return the names of the six main results of a run tag"""
        return [
            f"{run_tag}_all.bw", f"{run_tag}_unique.bw",
            f"{run_tag}_counts_{kind}_all.txt", f"{run_tag}_counts_{kind}_unique.txt",
            f"{run_tag}_rpkm_{kind}_all.txt", f"{run_tag}_rpkm_{kind}_unique.txt",
        ]

    @staticmethod
    def strand_files(run_tag, kind="paired"):
        """Return the names of the five strand files of a run tag, the summary last"""
        tables = [f"{run_tag}_counts_{kind}_all_s{value}.txt" for value in (1, 2)]
        return [name for table in tables for name in (table, f"{table}.summary")] + ["strand_summary.tsv"]

    @staticmethod
    def old_result(name, strandedness=0, quality=2):
        """Return the text that finish writes into a main result: 'old', in a count table below its first line"""
        return count_table(strandedness, "old", quality) if "_counts_" in name else "old\n"

    def finish(self, run_tag, kind="paired", strand=False, sample_marker=True, results="results", strandedness=0, quality=2):
        """Write the results of a finished run tag, with the text 'old' in every file"""
        for name in self.main_files(run_tag, kind):
            self.put(f"{results}/{run_tag}/{name}", self.old_result(name, strandedness, quality))
        if strand:
            for name in self.strand_files(run_tag, kind):
                self.put(f"{results}/{run_tag}/strand/{name}")
        if sample_marker:
            self.put(f"{results}/{run_tag}/copy_complete.txt")

    def finish_project(self, strand_check=False, results="results"):
        """Write the project marker of a finished run"""
        self.put(f"{results}/copy_complete_all.txt", f"- Strand check: {strand_check}\n")

    def keep_processing(self, run_tag, members, last_step="benchmarks", strand=False, strandedness=0, merged=None, quality=2):
        """Write the processing files of a run tag up to and including last_step, one of STEPS.

        merged are the members that the merge recorded, when they differ from the given members.
        """
        steps = STEPS[:STEPS.index(last_step) + 1]
        kind = "paired" if read_type(members[0]) == "paired" else "single"
        nanopore = read_type(members[0]) == "nanopore"

        def put_all(folder, names, text="new\n"):
            for name in names:
                self.put(f"processing/{folder}/{name}", text)

        for name in ("strand_genome.fa", "strand_annotation.gtf"):
            os.makedirs(self.path("processing/reference"), exist_ok=True)
            shutil.copy2(self.path("tests/test_strand/genome", name), self.path("processing/reference", name))
        put_all("reference", [f"strand_genome{suffix}" for suffix in
                              (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")])
        for member in members:
            reads = [f"{member}.1", f"{member}.2"] if kind == "paired" else [member]
            put_all(member, [f"{name}.fastq.gz" for name in reads])
            put_all(member, [f"acquisition_{kind}_complete.flag", f"checksums_{kind}_verified.flag"])
            if not nanopore:
                put_all(member, [f"{name}.cleaned.fastq.gz" for name in reads] + [f"fastp_{kind}_complete.flag"])
            put_all(member, [f"{member}.bam", f"{member}.bam.bai", f"alignment_{kind}_complete.flag"])
        if "merge" in steps:
            put_all(f"merged/{run_tag}", [f"{run_tag}.bam", f"{run_tag}.bam.bai"])
            self.put(f"processing/merged/{run_tag}/merge_complete.flag",
                     f"BAM merging complete for run tag {run_tag}\nMerged samples: {', '.join(merged or members)}\n")
        if "duplicates" in steps:
            if not nanopore:
                put_all(run_tag, [f"{run_tag}.picard.bam", f"{run_tag}.picard.bam.bai", "markduplicates_complete.flag",
                                  f"qc_{kind}_complete.flag"])
            put_all(run_tag, ["qc/example.txt", f"{run_tag}_all.bw", f"{run_tag}_unique.bw", f"coverage_{kind}_complete.flag"])
        if "count_all" in steps:
            put_all(run_tag, [f"{run_tag}_counts_{kind}_all.txt"], count_table(strandedness, quality=quality))
        if "count_unique" in steps:
            put_all(run_tag, [f"{run_tag}_counts_{kind}_unique.txt"], count_table(strandedness, quality=quality))
            put_all(run_tag, [f"featurecounts_{kind}_complete.flag"])
        if "benchmarks" in steps:
            put_all(run_tag, [f"{run_tag}_rpkm_{kind}_all.txt", f"{run_tag}_rpkm_{kind}_unique.txt", f"rpkm_{kind}_complete.flag"])
            if strand:
                put_all(run_tag, [f"strand/{name}" for name in self.strand_files(run_tag, kind)])
            put_all(run_tag, ["benchmarks/merged_benchmarks.txt", "benchmarks_summary.txt"])


def kill_before(command):
    """Return bash commands for a hook: kill Snakemake and the job just before a command that matches the pattern"""
    return (
        f"trap 'if [[ \"$BASH_COMMAND\" == {command} ]]; then kill -9 $PPID $$; fi' DEBUG"
    )


def take_part(tests, part):
    """Return the tests of one part, for example every fourth test from the second one on for the part 2/4.

    The parts 1/4 to 4/4 together hold each test once. Without a part the result is all tests.
    """
    if not part:
        return tests
    match = re.fullmatch(r"([1-9]\d*)/([1-9]\d*)", part)
    if not match or int(match[1]) > int(match[2]):
        sys.exit(f"Cannot read TEST_PART set to {part!r}. Write the number of the part and the number of parts, for example 2/4.")
    return tests[int(match[1]) - 1::int(match[2])]


def run_tests(namespace, subject, at_a_time=4):
    """Run the functions of the namespace whose names start with test_ and end with exit code 0 or 1.

    The script prints one line per function. Names on the command line run only those functions.
    TEST_PART, for example 2/4, runs only that part of them. GitHub runs the parts at the same time.
    """
    tests = [(name, function) for name, function in namespace.items() if name.startswith("test_") and callable(function)]
    if len(sys.argv) > 1:
        tests = [(name, function) for name, function in tests if name in sys.argv[1:]]
    found = len(tests)
    # The scripts that a check starts must run whole, so they do not get the variable.
    tests = take_part(tests, os.environ.pop("TEST_PART", None))

    def run_one(test):
        name, function = test
        try:
            function()
        except Exception as error:  # a failed check must not hide the checks after it
            return f"FAIL  {name}: {type(error).__name__}: {error}"
        return f"PASS  {name}"

    failed = 0
    # Each test has its own copy of the workflow, so a few can run at the same time.
    with ThreadPoolExecutor(at_a_time) as pool:
        for line in pool.map(run_one, tests):
            failed += line.startswith("FAIL")
            print(line, flush=True)
    print(f"{len(tests) - failed} checks passed, {failed} failed ({subject})")
    sys.exit(1 if failed or not found else 0)
