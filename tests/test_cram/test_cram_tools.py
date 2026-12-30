#!/usr/bin/env python3
"""Checks of write_cram with the real pipeline tools on files that changed or runs that stopped.

    python tests/test_cram/test_cram_tools.py [options for snakemake, for example --use-conda]

run_cram_test.sh runs this script. The checks start from one pipeline run on the sample
CRAM_SINGLE, and each check works on its own copy of the files of that run. The script needs
samtools on the PATH or in SAMTOOLS.
"""
import gzip
import os
import random
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from cram_workflow import CHECKS, GENOME, CramWorkflowCopy, md5, run_tests

OPTIONS = sys.argv[1:]
SAMTOOLS = os.environ.get("SAMTOOLS") or shutil.which("samtools")
TAG = "CRAM_SINGLE"
CRAM_FOLDER = f"processing/{TAG}/cram"
BAM_FILES = [f"processing/{TAG}/{TAG}.bam", f"processing/{TAG}/{TAG}.picard.bam", f"processing/merged/{TAG}/{TAG}.bam"]


def run(copy, *targets, **settings):
    return copy.run_cram_data(*OPTIONS, *targets, **settings)


class CheckScript:
    """Runs cram_check.sh on a copy of the CRAM file in the folder check of a workflow copy"""

    def __init__(self, copy):
        self.copy = copy
        for name in (f"{TAG}.cram", f"{TAG}.cram.crai"):
            os.makedirs(copy.path("check"), exist_ok=True)
            shutil.copy2(copy.path(CRAM_FOLDER, name), copy.path("check", name))
        self.programs = copy.path("programs")
        os.makedirs(self.programs)
        self.reads = copy.path("tests/test_cram/reads/cram_A_R1.fastq.gz")
        with open(self.reads, "rb") as handle:
            packed = handle.read()
        self.packed_sum, self.unpacked_sum = md5(packed), md5(gzip.decompress(packed))
        # The samples of the list: with a sum in the sheet, without one, and with reads that this run packed itself
        self.samples = [f"first sample\t{self.packed_sum}\t{self.reads}\t-\t{self.reads}", f"second\tunpacked\t{self.reads}"]

    def program(self, name, commands):
        """Put a program before the real one on the PATH. The commands can use $real."""
        real = SAMTOOLS if name == "samtools" else shutil.which(name)
        path = os.path.join(self.programs, name)
        with open(path, "w") as out:
            out.write(f"#!/bin/bash\nreal={shlex.quote(real)}\n{commands}\n")
        os.chmod(path, 0o755)

    def run(self, **variables):
        processing = f"processing/{TAG}"
        path = f"{self.programs}:{os.path.dirname(SAMTOOLS)}:{os.environ['PATH']}"
        self.done = subprocess.run(
            ["bash", "rules/scripts/cram_check.sh", "-c", f"check/{TAG}.cram", "-a", f"{processing}/{TAG}.picard.bam", "-r", GENOME,
             "-l", "single", "-1", f"{processing}/{TAG}.cleaned.fastq.gz", "-o", "check/cram_check.tsv", "-m", f"check/{TAG}.cram.md5",
             "-s", "check/cram_reference.tsv", "-b", "check/checked_bam.md5", "-n", "check/cram_samples.txt",
             *(word for line in self.samples for word in ("-i", line))],
            cwd=self.copy.folder, env={**os.environ, "PATH": path, **variables}, text=True, capture_output=True, timeout=300)
        return self.done.returncode

    def left(self):
        """Return the names of the files that the script made"""
        return sorted(set(os.listdir(self.copy.path("check"))) - {f"{TAG}.cram", f"{TAG}.cram.crai"})

    def expect_failure(self, check):
        code = self.run()
        assert code == 1, f"Expected exit code 1. Found {code}. {self.done.stderr}"
        assert self.left() == ["cram_check.failed.tsv"], f"The failed check left {self.left()}."
        rows = [line.split("\t") for line in self.copy.read("check/cram_check.failed.tsv").splitlines()]
        failed = {row[0] for row in rows[1:] if row[1] != "pass"}
        assert failed == {check}, f"These checks failed: {failed}. Expected {check}."


def test_a_good_cram_file_gets_a_report_its_md5_sums_and_the_table_of_its_sequences():
    with BASE.duplicate() as copy:
        script = CheckScript(copy)
        assert script.run() == 0, script.done.stderr
        assert script.left() == [f"{TAG}.cram.md5", "checked_bam.md5", "cram_check.tsv", "cram_reference.tsv", "cram_samples.txt"], script.left()
        rows = [line.split("\t")[:2] for line in copy.read("check/cram_check.tsv").splitlines()]
        assert rows == [["check", "result"]] + [[check, "pass"] for check in CHECKS], rows
        samples = f"first sample\t{script.packed_sum}\t{script.packed_sum}\nsecond\t{script.unpacked_sum}\n"
        assert copy.read("check/cram_samples.txt") == samples, copy.read("check/cram_samples.txt")
        lines = []
        for name in (f"{TAG}.cram", f"{TAG}.cram.crai", "cram_samples.txt"):
            with open(copy.path("check", name), "rb") as handle:
                lines.append(f"{md5(handle.read())}  {name}\n")
        assert copy.read(f"check/{TAG}.cram.md5") == "".join(lines), copy.read(f"check/{TAG}.cram.md5")
        with open(copy.path(f"processing/{TAG}/{TAG}.picard.bam"), "rb") as handle:
            bam_line = f"{md5(handle.read())}  {TAG}.picard.bam\n"
        assert copy.read("check/checked_bam.md5") == bam_line + lines[0], copy.read("check/checked_bam.md5")
        header = subprocess.run([SAMTOOLS, "dict", GENOME], cwd=copy.folder, text=True, capture_output=True, check=True).stdout
        expected = [re.search(r"SN:(\S+)\tLN:(\d+)\tM5:(\S+)", line).groups() for line in header.splitlines() if line.startswith("@SQ")]
        found = [tuple(line.split("\t")) for line in copy.read("check/cram_reference.tsv").splitlines()]
        assert found == expected, f"The table holds {found}. The FASTA file holds {expected}."


def test_these_checks_work_with_a_space_in_the_path_of_samtools():
    with BASE.duplicate() as copy:
        os.mkdir(copy.path("my tools"))
        os.symlink(shutil.which(SAMTOOLS), copy.path("my tools/samtools"))
        names = ["test_a_sample_without_a_mapped_read_passes_the_check_with_a_whole_index_only", "test_a_bam_file_whose_index_cannot_be_read_fails_the_check",
                 "test_a_bam_file_that_changes_during_the_checks_fails_the_check",
                 "test_a_bam_file_that_changed_after_the_checks_is_kept_until_the_named_folder_is_moved_aside"]
        done = subprocess.run([sys.executable, "tests/test_cram/test_cram_tools.py", *OPTIONS, *names], cwd=copy.folder, text=True, capture_output=True,
                              env={**os.environ, "SAMTOOLS": copy.path("my tools/samtools")}, timeout=3600)
        assert done.returncode == 0 and "4 checks passed, 0 failed" in done.stdout, done.stdout + done.stderr


def test_an_md5_sum_that_cannot_be_computed_fails_the_check():
    # The program gives no sum, or a text that is not a sum, for one of the three files.
    for ending, check in ((".cram", "file_end"), (".cram.crai", "index"), (".picard.bam", "alignments")):
        for answer in ("exit 1", "echo 'no sum'", f"echo {'x' * 32}"):
            with BASE.duplicate() as copy:
                script = CheckScript(copy)
                script.program("md5sum", f'[[ "${{1:-}}" == *{ending} ]] && {{ {answer}; exit; }}\nexec "$real" "$@"')
                script.expect_failure(check)


def test_a_read_file_that_the_sheet_does_not_list_or_that_cannot_be_read_stops_the_checks():
    with BASE.duplicate() as copy:
        script = CheckScript(copy)
        script.samples = [f"first\t-\t{script.reads}", f"second\t{'0' * 32}\t{script.reads}"]
        assert script.run() == 3 and script.left() == [], f"Exit code {script.done.returncode}. The script left {script.left()}. {script.done.stderr}"
        message = f"{script.reads} of the sample second has the md5 sum {script.packed_sum}. The sample sheet lists {'0' * 32}."
        assert message in script.done.stderr, script.done.stderr
        # A read file that is cut short has no md5 sum of its reads.
        with open(script.reads, "rb") as handle:
            packed = handle.read()
        with open(script.reads, "wb") as out:
            out.write(packed[:-100])
        script.samples = [f"first\tunpacked\t{script.reads}"]
        assert script.run() == 2 and script.left() == [], f"Exit code {script.done.returncode}. The script left {script.left()}. {script.done.stderr}"
        assert f"The script cannot compute the md5 sum of the reads in {script.reads}." in script.done.stderr, script.done.stderr


OTHER_READS = {"cram_A": "cram_B", "cram_B": "cram_A"}  # {start of the name of a read file: that of another read file}


def write_sheets_of_two_sets_of_reads(copy):
    """Write two.csv and other.csv with samples of the same names, types and run tags, and other reads. Return the run tags."""
    header, *rows = [line.split(",") for line in copy.read("tests/test_cram/samples_cram.csv").splitlines()]
    sums = {row[column]: row[column + 2] for row in rows for column in (3, 4) if row[column]}
    # The nanopore sample has one read file. The other one holds the same reads without the last one.
    long_reads, short = "tests/test_cram/reads/cram_long.fastq.gz", "tests/test_cram/reads/cram_short.fastq.gz"
    with gzip.open(copy.path(long_reads), "rt") as handle:
        kept = "".join(handle.readlines()[:-4]).encode()
    with open(copy.path(short), "wb") as out:
        out.write(gzip.compress(kept, mtime=0))
    with open(copy.path(short), "rb") as handle:
        sums[short] = md5(handle.read())
    os.utime(copy.path(short), (copy.start - 5000, copy.start - 5000))

    def other(path):
        for start, end in OTHER_READS.items():
            if start in path:
                return path.replace(start, end)
        return short if path == long_reads else path

    for name, change in (("two.csv", lambda path: path), ("other.csv", other)):
        lines = []
        for row in rows:
            files = [change(path) if path else "" for path in row[3:5]]
            lines.append(",".join([*row[:3], *files, *(sums.get(path, "") for path in files), row[7]]))
        copy.put(name, "\n".join([",".join(header), *lines]) + "\n")
        os.utime(copy.path(name), (copy.start - 5000, copy.start - 5000))
    return ["CRAM_SINGLE", "CRAM_PAIRED", "CRAM_NANOPORE", "CRAM_MERGED"]


def test_the_list_of_samples_holds_the_md5_sums_of_the_reads_that_were_aligned_not_those_of_the_sheet():
    with BASE.duplicate() as copy:
        run_tags = write_sheets_of_two_sets_of_reads(copy)
        settings = {"sample": None, "processing": "kept", "results": "new"}
        first = run(copy, sheet="two.csv", write_cram=False, **{**settings, "results": "old"})
        assert first.code == 0, first.tail()
        copy.forget_records()
        # The kept files hold the reads of two.csv, and the sheet now lists other reads for the same names.
        stopped = run(copy, "--keep-going", sheet="other.csv", cleanup=True, **settings)
        assert stopped.code == 1, stopped.tail()
        for tag in run_tags:
            members = ["CRAM_MERGED_1", "CRAM_MERGED_2"] if tag == "CRAM_MERGED" else [tag]
            folders = ", ".join(f"kept/{name}" for name in dict.fromkeys([*members, f"merged/{tag}", tag]))
            message = (f"ERROR: The CRAM file of {tag} was not checked. The BAM file was not removed. The processing folder holds other reads than the "
                       f"sample sheet lists. Use a new processing_dir, or move these folders aside and start the workflow again: {folders}")
            assert stopped.says(message), f"The output does not hold '{message}'. {stopped.tail()}"
            assert not copy.exists(f"new/{tag}/{tag}.cram"), f"The results hold a CRAM file of {tag} with the wrong reads."
            assert len(copy.bam_files(*{*members, tag}, processing="kept")) == (2 if tag == "CRAM_NANOPORE" else 4 if tag == "CRAM_MERGED" else 3), tag
        # Without md5 sums in the sheet the list tells which reads were aligned.
        # The rows are in another order. The list follows the names, so its text is the same for the same reads.
        header, *rows = copy.read("other.csv").splitlines()
        copy.put("no_sums.csv", "\n".join([header, *(",".join([*row.split(",")[:5], "", "", row.split(",")[7]]) for row in reversed(rows))]) + "\n")
        os.utime(copy.path("no_sums.csv"), (copy.start - 5000, copy.start - 5000))
        copy.forget_records()
        finished = run(copy, sheet="no_sums.csv", **settings)
        assert finished.code == 0, finished.tail()
        rows = [row.split(",") for row in copy.read("two.csv").splitlines()[1:]]
        for tag in run_tags:
            expected = sorted("\t".join([row[0], *filter(None, row[5:7])]) for row in rows if tag in (row[0], row[7]))
            found = copy.read(f"new/{tag}/cram_samples.txt").splitlines()
            assert found == expected, f"{tag}: the list holds {found}. The aligned reads are {expected}."
        # The two remedies of the message work.
        again = run(copy, sheet="other.csv", cleanup=True, sample="CRAM_NANOPORE,CRAM_MERGED_1,CRAM_MERGED_2", results="first_way", processing="new_processing")
        assert again.code == 0, again.tail()
        for name in ("CRAM_MERGED_1", "CRAM_MERGED_2", "merged/CRAM_MERGED", "CRAM_MERGED"):
            copy.move_aside(f"kept/{name}")
        copy.forget_records()
        again = run(copy, sheet="other.csv", cleanup=True, sample="CRAM_MERGED_1,CRAM_MERGED_2", results="second_way", processing="kept")
        assert again.code == 0, again.tail()
        for folder in ("first_way", "second_way"):
            sums = [line.split("\t")[1] for line in copy.read(f"{folder}/CRAM_MERGED/cram_samples.txt").splitlines()]
            assert sorted(sums) == sorted(row.split(",")[5] for row in copy.read("other.csv").splitlines()[1:] if "CRAM_MERGED_" in row), folder


SRA_FOLDER = "sra_processing/FROM_SRA"


def write_sra_sheet(copy):
    # The two md5 sums in the sheet belong to other files. The workflow does not use them for reads from SRA.
    copy.put("sra.csv", "sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag\n"
                        f"FROM_SRA,paired,sra_paired,RUN_1,,{'1' * 32},{'2' * 32},\n")


def sra_download(reads):
    """Return a bash function that takes the place of fasterq-dump and unpacks two read files of the CRAM test"""
    return ("fasterq-dump() { " + " ".join(f"gzip -dc tests/test_cram/reads/{reads}_R{mate}.fastq.gz > {SRA_FOLDER}/sra_download/RUN_1_{mate}.fastq;"
                                           for mate in (1, 2)) + " }")


def reads_with_sra_headers(copy, reads, mate):
    """Return the reads of a file of the CRAM test with the header lines that the workflow writes for reads from SRA"""
    with gzip.open(copy.path(f"tests/test_cram/reads/{reads}_R{mate}.fastq.gz"), "rt") as handle:
        lines = handle.read().splitlines()
    return "".join(f"@1_{number // 4 + 1} READ/{mate}\n" if number % 4 == 0 else f"{line}\n" for number, line in enumerate(lines))


def test_a_second_download_of_the_same_sra_reads_gives_the_same_list_of_samples():
    with BASE.duplicate() as copy:
        write_sra_sheet(copy)

        def download(reads):
            return run(copy, sample=None, sheet="sra.csv", processing="sra_processing", results="sra_results", cleanup=True,
                       hook=("fasterq-dump", sra_download(reads)))

        first = download("cram_A")
        assert first.code == 0, first.tail()
        lists = [copy.read("sra_results/FROM_SRA/cram_samples.txt")]
        # The sums are those of the reads in the packed files, so these files hold every downloaded read.
        expected = "FROM_SRA\t" + "\t".join(md5(reads_with_sra_headers(copy, "cram_A", mate)) for mate in (1, 2)) + "\n"
        assert lists[0] == expected, f"The list is {lists[0]!r}. The downloaded reads give {expected!r}."
        os.remove(copy.path("sra_results/FROM_SRA/copy_complete.txt"))
        again = download("cram_A")
        assert again.code == 0, again.tail()
        lists.append(copy.read("sra_results/FROM_SRA/cram_samples.txt"))
        assert lists[0] == lists[1], f"The same reads gave two lists: {lists}"
        # Other reads under the same accession do not replace the CRAM file.
        os.remove(copy.path("sra_results/FROM_SRA/copy_complete.txt"))
        stopped = download("cram_B")
        assert stopped.code == 1 and "sra_results/FROM_SRA/FROM_SRA.cram holds other reads of FROM_SRA than" in stopped.text, stopped.tail()
        check_cram_of_the_results(copy, "sra_results", "FROM_SRA", 244)


def test_a_packing_of_sra_reads_that_stops_part_way_fails_the_run_and_the_next_run_packs_the_reads_whole():
    with BASE.duplicate() as copy:
        write_sra_sheet(copy)
        packed = [f"{SRA_FOLDER}/FROM_SRA_R{mate}.fastq.gz" for mate in (1, 2)]

        def pack(commands=""):
            return run(copy, *packed, sample=None, sheet="sra.csv", processing="sra_processing", hook=("", f"{sra_download('cram_A')}\n{commands}"))

        for mate in (1, 2):
            # bgzip writes the start of the packed file of one mate and then fails.
            cut = ('bgzip() {\n'
                   f'    if [[ "$*" == *_{mate}.fq* ]]; then {{ command bgzip "$@" | head -c 100; }} || true; return 1; fi\n'
                   '    command bgzip "$@"\n}')
            stopped = pack(cut)
            assert stopped.code == 1 and stopped.says(f"bgzip did not finish {packed[mate - 1]}. It gives no reason when the disk is full. "
                                                      f"Check the free space of the folder {SRA_FOLDER}."), stopped.tail()
            left = [path for path in packed if copy.exists(path)]
            assert not left, f"The failed step left {left}."
        again = pack()
        assert again.code == 0 and again.jobs == {"gzip_sra_fastq": 1}, again.tail()
        for mate, path in zip((1, 2), packed):
            with gzip.open(copy.path(path), "rt") as handle:
                assert handle.read() == reads_with_sra_headers(copy, "cram_A", mate), f"{path} does not hold the downloaded reads."


def test_a_bam_file_whose_index_cannot_be_read_fails_the_check():
    for commands in ("exit 1", '"$real" "$@"; exit 1', "echo 'cannot read the index' >&2; exit 1"):
        with BASE.duplicate() as copy:
            script = CheckScript(copy)
            script.program("samtools", f'if [[ "$1" == idxstats && "$2" == *.bam ]]; then {commands}; exit; fi\nexec "$real" "$@"')
            script.expect_failure("index")
            assert "samtools idxstats cannot read the BAM file." in copy.read("check/cram_check.failed.tsv"), copy.read("check/cram_check.failed.tsv")
    # samtools ends without an error, and its output lacks one or all of the two sequences in the header of the BAM file.
    for commands, number in (("exit 0", 0), ('"$real" "$@" | sed 1d', 1)):
        with BASE.duplicate() as copy:
            script = CheckScript(copy)
            script.program("samtools", f'if [[ "$1" == idxstats && "$2" == *.bam ]]; then {commands}; exit; fi\nexec "$real" "$@"')
            script.expect_failure("index")
            assert f"samtools idxstats lists {number} of the 2 sequences in the header of the BAM file." in copy.read("check/cram_check.failed.tsv")


def test_a_sample_without_a_mapped_read_passes_the_check_with_a_whole_index_only():
    with BASE.duplicate() as copy:
        script = CheckScript(copy)
        final = copy.path(f"processing/{TAG}/{TAG}.picard.bam")
        # No record has a place, so the check has no sequence to read through the index.
        no_place = ("BEGIN {FS = OFS = \"\\t\"} /^@/ {print; next} {$2 = 4; $3 = $6 = $7 = \"*\"; $4 = $5 = $8 = $9 = 0; "
                    "print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10, $11}")
        with open(copy.path("no_place.awk"), "w") as out:
            out.write(no_place)
        # The CRAM file lost the strand of the reads, so the read files are written from the same records.
        tool, bam = shlex.quote(SAMTOOLS), shlex.quote(final)
        commands = [f"{tool} view -h {bam} | awk -f no_place.awk | {tool} view -b -o new.bam -", f"mv new.bam {bam}",
                    f"{tool} index {bam}", f"{tool} view -C -T {GENOME} -o check/{TAG}.cram {bam}", f"{tool} index check/{TAG}.cram",
                    f"{tool} fastq {bam} | gzip > processing/{TAG}.cleaned.fastq.gz"]
        subprocess.run(["bash", "-c", "set -eo pipefail\n" + "\n".join(commands)], cwd=copy.folder, check=True, capture_output=True)
        shutil.move(copy.path(f"processing/{TAG}.cleaned.fastq.gz"), copy.path(f"processing/{TAG}/{TAG}.cleaned.fastq.gz"))
        idxstats = subprocess.run([SAMTOOLS, "idxstats", final], text=True, capture_output=True, check=True).stdout
        assert all(line.split("\t")[2] == "0" for line in idxstats.splitlines()), idxstats
        assert script.run() == 0, script.done.stderr
        # Without a placed read the check reads nothing through the index, so it must find the cut in the file itself.
        with open(copy.path("check", f"{TAG}.cram.crai"), "rb") as handle:
            index = handle.read()
        for end in (-1, -8, -len(index) // 2):
            with open(copy.path("check", f"{TAG}.cram.crai"), "wb") as out:
                out.write(index[:end])
            script.expect_failure("index")
            assert f"the index check/{TAG}.cram.crai is damaged." in copy.read("check/cram_check.failed.tsv"), copy.read("check/cram_check.failed.tsv")
        with open(copy.path("check", f"{TAG}.cram.crai"), "wb") as out:
            out.write(index)
        assert script.run() == 0, script.done.stderr


def test_an_index_that_changes_or_disappears_during_the_checks_fails_the_check():
    for change in ("mv check/*.crai .", "echo changed > $(ls check/*.crai)"):
        with BASE.duplicate() as copy:
            script = CheckScript(copy)
            script.program("samtools", f'if [[ "$1" == dict && ! -e changed ]]; then {change}; touch changed; fi\nexec "$real" "$@"')
            script.expect_failure("index")


def test_a_bam_file_that_changes_during_the_checks_fails_the_check():
    with BASE.duplicate() as copy:
        script = CheckScript(copy)
        bam = f"processing/{TAG}/{TAG}.picard.bam"
        # The new file holds the same records in other bytes, so only its md5 sum shows the change.
        script.program("samtools", f'if [[ "$1" == dict ]]; then "$real" view -b -l 1 -o new.bam {bam}; mv new.bam {bam}; fi\nexec "$real" "$@"')
        script.expect_failure("alignments")
        assert "the BAM file changed while the CRAM file was checked" in copy.read("check/cram_check.failed.tsv")


def test_a_bam_file_that_changed_after_the_checks_is_kept_until_the_named_folder_is_moved_aside():
    for copy_bam in (True, False):
        with BASE.duplicate() as copy:
            shutil.rmtree(copy.path("results"))
            copy.forget_records()
            bam = copy.path(f"processing/{TAG}/{TAG}.picard.bam")
            # The changed file has one other duplicate flag and the time of the checked file.
            status = os.stat(bam)
            tool, python, damage, old, new = map(shlex.quote, (SAMTOOLS, sys.executable, copy.path("tests/test_cram/probes/damage_sam.py"), bam, f"{bam}.new"))
            changed = f"{tool} view -h {old} | {python} {damage} duplicate_flag_changed | {tool} view -b -o {new} - && mv {new} {old}"
            subprocess.run(["bash", "-c", f"set -eo pipefail; {changed}"], check=True)
            os.utime(bam, ns=(status.st_atime_ns, status.st_mtime_ns))
            settings = {"cleanup": True, "more_config": {"copy_bam": copy_bam}}
            stopped = run(copy, **settings)
            assert "check_cram" not in stopped.jobs, f"The checks ran again, so the copy was not tested. {stopped.tail()}"
            message = f"processing/{TAG}/{TAG}.picard.bam does not have the md5 sum of the BAM file that was checked. Move the folder processing/{TAG} aside"
            assert stopped.code == 1 and message in stopped.text, stopped.tail()
            assert copy.bam_files(TAG) == BAM_FILES, copy.bam_files(TAG)
            copy.move_aside(f"processing/{TAG}")
            again = run(copy, **settings)
            assert again.code == 0, f"The remedy does not work. {again.tail()}"
            check_cram_of_the_results(copy)
            assert not copy.bam_files(TAG) and copy.exists(f"results/{TAG}/{TAG}.picard.bam") == copy_bam


def test_the_report_of_an_earlier_check_does_not_stay_when_the_checks_fail():
    with BASE.duplicate() as copy:
        script = CheckScript(copy)
        assert script.run() == 0, script.done.stderr
        with open(copy.path("check", f"{TAG}.cram.crai"), "wb"):
            pass
        script.expect_failure("index")


def test_a_report_that_cannot_be_written_leaves_no_temporary_file():
    for old in (True, False):
        with BASE.duplicate() as copy:
            script = CheckScript(copy)
            copy.put("mine.txt", "keep\n")
            if old:
                os.symlink("../mine.txt", copy.path("check/cram_check.tsv.part"))
            script.program("cp", 'if [[ "${!#}" == */cram_check.tsv.part ]]; then echo half > "${!#}"; exit 1; fi\nexec "$real" "$@"')
            assert script.run() == 2, f"Exit code {script.done.returncode}. {script.done.stderr}"
            assert "cram_check.tsv" in script.done.stderr and "Check the free space" in script.done.stderr, script.done.stderr
            assert not [name for name in script.left() if name.startswith("cram_check")], script.left()
            assert copy.read("mine.txt") == "keep\n", "The script wrote through a link at the temporary name."
            os.remove(os.path.join(script.programs, "cp"))
            if old:
                os.symlink("../mine.txt", copy.path("check/cram_check.tsv.part"))
            assert script.run() == 0, script.done.stderr
            assert "cram_check.tsv.part" not in script.left() and copy.read("mine.txt") == "keep\n", script.left()


def test_a_check_that_is_killed_leaves_no_report_and_the_next_run_checks_again():
    with BASE.duplicate() as copy:
        for name in ("cram_check.tsv", f"{TAG}.cram.md5", "cram_reference.tsv", "checked_bam.md5"):
            if copy.exists(f"{CRAM_FOLDER}/{name}"):
                os.remove(copy.path(CRAM_FOLDER, name))
        shutil.rmtree(copy.path("results"))
        copy.forget_records()
        # The shell of the job is killed in the middle of the checks, and Snakemake with it.
        kill = ('export KILL_SNAKEMAKE=$PPID; samtools() { if [ "$1" = checksum ]; then kill -9 $KILL_SNAKEMAKE $PPID; kill -9 $$; '
                'else command samtools "$@"; fi; }; export -f samtools')
        killed = run(copy, hook=("Checking the CRAM file of", kill))
        assert killed.code < 0, f"The run was not killed. {killed.tail()}"
        assert not copy.exists(f"{CRAM_FOLDER}/cram_check.tsv"), f"The report holds {copy.read(f'{CRAM_FOLDER}/cram_check.tsv')}"
        copy.forget_records()
        again = run(copy)
        assert again.code == 0, f"The next run fails. {again.tail()}"
        assert copy.exists(f"results/{TAG}/{TAG}.cram")


def test_the_message_of_a_check_that_cannot_start_reaches_the_user_and_its_remedy_works():
    with BASE.duplicate() as copy:
        reads = f"processing/{TAG}/{TAG}.cleaned.fastq.gz"
        status = os.stat(copy.path(reads))
        with open(copy.path(reads), "w"):
            pass
        os.utime(copy.path(reads), (status.st_atime, status.st_mtime))
        for name in ("cram_check.tsv", f"{TAG}.cram.md5"):
            os.remove(copy.path(CRAM_FOLDER, name))
        shutil.rmtree(copy.path("results"))
        copy.forget_records()
        stopped = run(copy, cleanup=True)
        assert stopped.code == 1, stopped.tail()
        message = (f"Cannot check the CRAM file {CRAM_FOLDER}/{TAG}.cram. The file {reads} is missing or empty. "
                   "Move it aside and start the workflow again.")
        assert stopped.says(message), f"The message is not shown. {stopped.tail()}"
        # Snakemake prints the commands of a failed job, so only the end of a line is a message.
        assert stopped.says(f"ERROR: The CRAM file of {TAG} was not checked. The BAM file was not removed."), stopped.tail()
        assert not [line for line in stopped.text.splitlines() if "did not pass its checks" in line and "echo " not in line], stopped.tail()
        assert copy.bam_files(TAG) == BAM_FILES, copy.bam_files(TAG)
        copy.move_aside(reads)
        again = run(copy, cleanup=True)
        assert again.code == 0, f"The remedy does not work. {again.tail()}"


def test_a_check_without_a_temporary_folder_or_free_space_says_what_to_do_and_then_works():
    with BASE.duplicate() as copy:
        script = CheckScript(copy)
        assert script.run(TMPDIR="/missing") == 2, script.done.stderr
        assert ("The script cannot make a folder in /missing. Set TMPDIR to a folder that you can write to and start the "
                "workflow again.") in script.done.stderr, script.done.stderr
        assert script.run(TMPDIR=copy.root) == 0, script.done.stderr
        # A program that writes a part of the file and fails takes the place of a full disk.
        for name in ("cram_reference.tsv", "cram_check.tsv"):
            script.program("cp", f'[[ "$2" == check/{name}* ]] || exec "$real" "$@"\nhead -c 8 "$1" > "$2"; exit 1')
            assert script.run() == 2, script.done.stderr
            assert "Check the free space of its folder and start the workflow again." in script.done.stderr, script.done.stderr
            assert "cram_check.tsv" not in script.left(), f"A part of the report has its name. {script.left()}"
        os.remove(os.path.join(script.programs, "cp"))
        assert script.run() == 0, script.done.stderr


def test_the_details_of_a_failed_check_have_no_spaces_at_the_end():
    with BASE.duplicate() as copy:
        script = CheckScript(copy)
        path = copy.path("check", f"{TAG}.cram")
        with open(path, "rb") as handle:
            content = handle.read()
        with open(path, "wb") as out:
            out.write(content[:-100])
        assert script.run() == 1, script.done.stderr
        lines = copy.read("check/cram_check.failed.tsv").splitlines()
        assert not [line for line in lines if line != line.rstrip()], [line for line in lines if line != line.rstrip()]


def check_cram_of_the_results(copy, results="results", tag=TAG, reads=122, reference=GENOME):
    """Check that the CRAM file in the results fits its md5 file and decodes with the FASTA file of the test"""
    folder = f"{results}/{tag}"
    sums = {}
    for name in (f"{tag}.cram", f"{tag}.cram.crai", "cram_samples.txt"):
        with open(copy.path(folder, name), "rb") as handle:
            sums[name] = md5(handle.read())
    assert copy.read(f"{folder}/{tag}.cram.md5") == "".join(f"{value}  {name}\n" for name, value in sums.items())
    decoded = subprocess.run([SAMTOOLS, "view", "-T", copy.path(reference), "-F", "0x900", copy.path(folder, f"{tag}.cram")],
                             text=True, capture_output=True)
    found = len(decoded.stdout.splitlines())
    assert decoded.returncode == 0 and found == reads, f"The CRAM file gives {found} of {reads} reads. {decoded.stderr}"


def test_write_cram_turned_on_after_a_cleanup_makes_the_cram_file_from_the_reads():
    for records in (True, False):
        with BASE.duplicate() as copy:
            finished = run(copy, write_cram=False, cleanup=True, results="finished")
            assert finished.code == 0 and not copy.bam_files(TAG), finished.tail()
            if not records:
                copy.forget_records()
            again = run(copy, cleanup=True, results="finished")
            assert again.code == 0, again.tail()
            check_cram_of_the_results(copy, "finished")
            assert not copy.bam_files(TAG), copy.bam_files(TAG)


def test_another_fasta_file_keeps_the_bam_files_until_one_of_the_two_ways_out_is_used():
    # The FASTA file is older than the staged copy, or it is newer and replaces that copy at the start.
    for when in (-100, 100):
        for way in ("the old FASTA file", "a new processing_dir"):
            with BASE.duplicate() as copy:
                shutil.rmtree(copy.path("results"))
                copy.forget_records()
                staged = copy.path("processing/reference/cram_genome.fa")
                os.utime(staged, (copy.start - 1000, copy.start - 1000))
                shutil.copy2(copy.path(GENOME), copy.path("old.fa"))
                # The first line of bases differs, so most reads still have their place in the new file.
                header, bases, rest = copy.read(GENOME).split("\n", 2)
                with open(copy.path(GENOME), "w") as out:
                    out.write(f"{header}\n{bases.translate(str.maketrans('ACGT', 'CGTA'))}\n{rest}")
                os.utime(copy.path(GENOME), (copy.start - 1000 + when, copy.start - 1000 + when))
                stopped = run(copy, cleanup=True)
                assert stopped.code == 1 and "does not hold the sequences that the CRAM file was checked against" in stopped.text, stopped.tail()
                assert "check_cram" not in stopped.jobs, f"The checks ran again, so the copy was not tested. {stopped.tail()}"
                assert copy.bam_files(TAG) == BAM_FILES, f"These BAM files are left: {copy.bam_files(TAG)}"
                assert not copy.exists(f"results/{TAG}/{TAG}.cram"), "The refused copy wrote the CRAM file."
                if way == "the old FASTA file":
                    shutil.copy(copy.path("old.fa"), copy.path(GENOME))
                    again = run(copy, cleanup=True)
                else:
                    again = run(copy, cleanup=True, processing="new_processing")
                    assert copy.bam_files(TAG) == BAM_FILES, "The run with a new processing_dir removed the old BAM files."
                assert again.code == 0, f"{way}: {again.tail()}"
                if os.path.exists(copy.path(GENOME + ".fai")):
                    os.remove(copy.path(GENOME + ".fai"))
                check_cram_of_the_results(copy)


def test_after_the_cleanup_the_cram_file_decodes_with_the_configured_fasta_file():
    for place in ("references/genome.fa", "my references/genome.fa", "group_processing/genome.fa", "link.fa"):
        with BASE.duplicate() as copy:
            target = "references/genome.fa" if place == "link.fa" else place
            os.makedirs(os.path.dirname(copy.path(target)), exist_ok=True)
            shutil.copy2(copy.path(GENOME), copy.path(target))
            if place == "link.fa":
                os.symlink(target, copy.path(place))
            finished = run(copy, cleanup=True, results="new_results", processing="group_processing", more_config={"reference_fasta": place})
            assert finished.code == 0, f"{place}: {finished.tail()}"
            assert not copy.exists(f"group_processing/{TAG}") and not copy.exists("group_processing/reference"), f"{place}: the cleanup did not run."
            check_cram_of_the_results(copy, "new_results", reference=place)


def test_an_old_index_of_a_fasta_file_with_new_line_lengths_keeps_the_bam_files_until_it_is_removed():
    for old_index in (True, False):
        with BASE.duplicate() as copy:
            shutil.rmtree(copy.path("results"))
            copy.forget_records()
            text, status = copy.read(GENOME), os.stat(copy.path(GENOME))
            subprocess.run([SAMTOOLS, "faidx", GENOME], cwd=copy.folder, check=True)
            index = copy.read(f"{GENOME}.fai") if old_index else ""
            records = [record.split("\n", 1) for record in text.split(">")[1:]]
            with open(copy.path(GENOME), "w") as out:
                for name, bases in records:
                    bases = "".join(bases.split())
                    out.write(f">{name}\n" + "".join(f"{bases[start:start + 37]}\n" for start in range(0, len(bases), 37)))
            os.utime(copy.path(GENOME), ns=(status.st_atime_ns, status.st_mtime_ns))
            with open(copy.path(f"{GENOME}.fai"), "w") as out:
                out.write(index)
            stopped = run(copy, cleanup=True)
            path = os.path.realpath(copy.path(GENOME))
            message = f"{path}.fai is not the index of {path}, so samtools would read other bases or none. Remove {path}.fai and run the workflow again."
            assert stopped.code == 1 and message in stopped.text, stopped.tail()
            assert "check_cram" not in stopped.jobs, f"The checks ran again, so the copy was not tested. {stopped.tail()}"
            assert copy.bam_files(TAG) == BAM_FILES, copy.bam_files(TAG)
            copy.move_aside(f"{GENOME}.fai")
            again = run(copy, cleanup=True)
            assert again.code == 0, again.tail()
            check_cram_of_the_results(copy)
            # samtools made the index when it read the CRAM file, and the next copy accepts it.
            index = copy.read(f"{GENOME}.fai")
            subprocess.run([SAMTOOLS, "faidx", GENOME], cwd=copy.folder, check=True)
            assert index == copy.read(f"{GENOME}.fai")


def test_an_index_that_does_not_fit_stops_the_rule_that_writes_the_cram_file_until_it_is_removed():
    for case in ("empty", "other line lengths", "missing"):
        with BASE.duplicate() as copy:
            shutil.rmtree(copy.path("results"))
            shutil.rmtree(copy.path(CRAM_FOLDER))
            copy.forget_records()
            subprocess.run([SAMTOOLS, "faidx", GENOME], cwd=copy.folder, check=True)
            index = copy.read(f"{GENOME}.fai")
            if case == "missing":
                os.remove(copy.path(f"{GENOME}.fai"))
            else:
                changed = "" if case == "empty" else "".join("\t".join([*line.split("\t")[:3], "50", "51"]) + "\n" for line in index.splitlines())
                assert changed != index, "The changed index is the right one."
                copy.put(f"{GENOME}.fai", changed)
                stopped = run(copy, cleanup=True)
                path = os.path.realpath(copy.path(GENOME))
                message = (f"ERROR: Cannot write the CRAM file of {TAG}. {path}.fai is not the index of {path}, so samtools would read other bases or none. "
                           f"Remove {path}.fai and run the workflow again. The BAM file was not removed.")
                assert stopped.code == 1 and stopped.says(message), f"{case}: {stopped.tail()}"
                assert "check_cram" not in [line.split()[-1].rstrip(":") for line in stopped.text.splitlines() if line.startswith("localrule")], case
                assert copy.bam_files(TAG) == BAM_FILES, copy.bam_files(TAG)
                os.remove(f"{path}.fai")
            again = run(copy, cleanup=True)
            assert again.code == 0, f"{case}: {again.tail()}"
            check_cram_of_the_results(copy)
            assert copy.read(f"{GENOME}.fai") == index, f"{case}: the index is {copy.read(f'{GENOME}.fai')}. samtools writes {index}."
            assert not [name for name in os.listdir(copy.path(os.path.dirname(GENOME))) if name.endswith(".part")]


def test_a_run_with_the_strand_check_and_the_cram_files_gives_the_expected_counts_and_whole_cram_files():
    genome = "tests/test_strand/genome/strand_genome.fa"
    # Each read file of the strand test holds 127 reads, and fastp keeps them all.
    reads = {"STRAND_PAIRED_SENSE": 254, "STRAND_PAIRED_ANTISENSE": 254, "STRAND_SINGLE_SENSE": 127, "STRAND_SINGLE_ANTISENSE": 127, "STRAND_NANOPORE_SENSE": 127}
    with BASE.duplicate() as copy:
        folders = {"results": "strand_results", "processing": "strand_processing"}
        finished = copy.snakemake("--cores", "4", *OPTIONS, strandedness=1, strand_check=True, write_cram=True, cleanup=True, timeout=3600, **folders)
        assert finished.code == 0, finished.tail()
        counts = subprocess.run([sys.executable, copy.path("tests/test_strand/check_strand_counts.py"), "--results", copy.path("strand_results"),
                                 "--strandedness", "1", "--strand-check"], text=True, capture_output=True)
        assert counts.returncode == 0, "\n".join(line for line in counts.stdout.splitlines() if not line.startswith("PASS")) + counts.stderr
        for sample, number in reads.items():
            check_cram_of_the_results(copy, "strand_results", sample, number, genome)
            report = [line.split("\t")[:2] for line in copy.read(f"strand_results/{sample}/cram_check.tsv").splitlines()[1:]]
            assert report == [[check, "pass"] for check in CHECKS], report
            assert not copy.bam_files(sample, processing="strand_processing"), f"The cleanup left BAM files of {sample}."


def test_a_cram_file_of_three_samples_is_not_replaced_by_one_of_two_samples():
    # The group has a name of its own, or the name of its first member.
    for group in ("GROUP", "CRAM_PAIRED"):
        with BASE.duplicate() as copy:
            header, *rows = copy.read("tests/test_cram/samples_cram.csv").splitlines()
            rows = [row.rsplit(",", 1)[0] + f",{group}\n" for row in rows if row.startswith(("CRAM_PAIRED,", "CRAM_MERGED_"))]
            copy.put("three.csv", header + "\n" + "".join(rows))
            copy.put("two.csv", header + "\n" + "".join(rows[:2]))
            settings = {"sample": None, "cleanup": True, "results": "group", "processing": "group_processing"}
            first = run(copy, sheet="three.csv", **settings)
            assert first.code == 0, first.tail()
            check_cram_of_the_results(copy, "group", group, 324)
            for name in ("copy_complete.txt", f"{group}_all.bw"):
                copy.move_aside(f"group/{group}/{name}")
            copy.forget_records()
            stopped = run(copy, sheet="two.csv", **settings)
            check_cram_of_the_results(copy, "group", group, 324)
            assert stopped.code == 1 and "ERROR: Cannot replace the results" in stopped.text, stopped.tail()
            # The list loses the line of the third sample, so it names the samples of the new sheet.
            whole = copy.read(f"group/{group}/cram_samples.txt")
            copy.put(f"group/{group}/cram_samples.txt", "".join(whole.splitlines(True)[:2]))
            tested = subprocess.run(["md5sum", "-c", f"{group}.cram.md5"], cwd=copy.path("group", group), text=True, capture_output=True)
            assert tested.returncode != 0 and "cram_samples.txt: FAILED" in tested.stdout, tested.stdout
            stopped = run(copy, sheet="two.csv", **settings)
            assert stopped.code == 1 and "cram_samples.txt does not have the md5 sum" in stopped.text, stopped.tail()
            copy.put(f"group/{group}/cram_samples.txt", whole)
            check_cram_of_the_results(copy, "group", group, 324)
            again = run(copy, sheet="two.csv", **{**settings, "results": "new_group"})
            assert again.code == 0, again.tail()
            check_cram_of_the_results(copy, "new_group", group, 284)
            check_cram_of_the_results(copy, "group", group, 324)


class PlantedFiles:
    """Runs cram_check.sh on a BAM file and a CRAM file that a test writes from its own records"""

    def __init__(self, copy, layout="paired"):
        self.copy, self.layout = copy, layout
        self.folder = tempfile.mkdtemp(dir=copy.root)
        choose = random.Random(7)
        self.sequences = [(name, "".join(choose.choice("ACGT") for _ in range(600))) for name in ("chr1", "chr2", "chr3")]
        self.programs = os.path.join(self.folder, "programs")
        os.mkdir(self.programs)

    def path(self, name):
        return os.path.join(self.folder, name)

    def bases(self, sequence, start, length):
        return dict(self.sequences)[sequence][start - 1:start - 1 + length]

    def write_fasta(self, name, sequences=None):
        """Write a FASTA file with 60 bases on a line. A sequence without bases gets its name line only. Return the path."""
        with open(self.path(name), "w") as out:
            for title, bases in self.sequences if sequences is None else sequences:
                out.write(f">{title}\n" + "".join(f"{bases[start:start + 60]}\n" for start in range(0, len(bases), 60)))
        return self.path(name)

    def write_alignment(self, name, records, fasta):
        """Write records, each a list of fields, as a BAM or a CRAM file with its index"""
        header = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{title}\tLN:{len(bases)}\n" for title, bases in self.sequences)
        text = header + "".join("\t".join(map(str, record)) + "\n" for record in records)
        form = ["-C", "-T", fasta] if name.endswith(".cram") else ["-b"]
        subprocess.run([SAMTOOLS, "view", *form, "-o", self.path(name), "-"], input=text, text=True, check=True, capture_output=True)
        subprocess.run([SAMTOOLS, "index", self.path(name)], check=True, capture_output=True)

    def read_fields(self, name, fasta):
        """Return the first nine fields of each record as samtools reads them"""
        done = subprocess.run([SAMTOOLS, "view", "-T", fasta, self.path(name)], text=True, capture_output=True, check=True)
        return [line.split("\t")[:9] for line in done.stdout.splitlines()]

    def show_htslib(self, version):
        """Let samtools --version name another version of htslib. None gives a text without a version."""
        with open(os.path.join(self.programs, "samtools"), "w") as out:
            line = f"Using htslib {version}" if version else "no version"
            out.write(f'#!/bin/bash\nif [[ "$1" == --version ]]; then printf "samtools 1.0\\n{line}\\n"; exit; fi\nexec {shlex.quote(SAMTOOLS)} "$@"\n')
        os.chmod(os.path.join(self.programs, "samtools"), 0o755)

    def check(self, records, cram_records=None, *more_references):
        """Write the files and check them. Return ({check: (result, detail)}, exit code). The reads come from the BAM file."""
        fasta = self.write_fasta("genome.fa")
        self.write_alignment("planted.bam", records, fasta)
        self.write_alignment("planted.cram", records if cram_records is None else cram_records, fasta)
        reads = ["-1", self.path("reads_1.fq"), "-2", self.path("reads_2.fq"), "-s", os.devnull] if self.layout == "paired" else ["-0", self.path("reads_1.fq")]
        subprocess.run([SAMTOOLS, "fastq", "-n", *reads, self.path("planted.bam")], check=True, capture_output=True)
        options = ["-1", self.path("reads_1.fq")] + (["-2", self.path("reads_2.fq")] if self.layout == "paired" else [])
        for reference in (fasta, *more_references):
            options += ["-r", reference]
        self.done = subprocess.run(
            ["bash", "rules/scripts/cram_check.sh", "-c", self.path("planted.cram"), "-a", self.path("planted.bam"), "-l", self.layout, *options,
             "-o", self.path("report.tsv"), "-m", self.path("planted.cram.md5"), "-s", self.path("sequences.tsv")],
            cwd=self.copy.folder, env={**os.environ, "PATH": f"{self.programs}:{os.path.dirname(SAMTOOLS)}:{os.environ['PATH']}"},
            text=True, capture_output=True, timeout=300)
        name = "report.tsv" if self.done.returncode == 0 else "report.failed.tsv"
        assert os.path.exists(self.path(name)), f"The script wrote no {name}. Exit code {self.done.returncode}. {self.done.stderr}"
        with open(self.path(name)) as handle:
            rows = [line.rstrip("\n").split("\t") for line in handle][1:]
        return {check: (result, detail) for check, result, detail in rows}, self.done.returncode

    def expect_failure(self, case, check, words, *files, also=()):
        """Check the files. Only the named check and the checks in also may fail. The detail of the first one must hold the words."""
        report, code = self.check(*files)
        failed = [name for name, (result, _detail) in report.items() if result != "pass"]
        assert code == 1 and sorted(failed) == sorted([check, *also]), f"{case}: exit code {code}, failed checks {failed}. Expected {[check, *also]}."
        assert words in report[check][1], f"{case}: the detail does not hold '{words}': {report[check][1]}"


def make_pair(planted, name, start_1, length_1, start_2, length_2, template_length, first_is_reverse=False):
    """Return the two records of a pair on chr1. The first record has the given template length, the second one the other sign."""
    flags = (83, 163) if first_is_reverse else (99, 147)
    ends = ((flags[0], start_1, length_1, start_2, template_length), (flags[1], start_2, length_2, start_1, -template_length))
    return [[name, flag, "chr1", start, 42, f"{length}M", "=", mate, signed, planted.bases("chr1", start, length), "I" * length, "AS:i:0"]
            for flag, start, length, mate, signed in ends]


def make_pairs_at_one_position(planted):
    """Return 12 pairs whose records start at one position, and one pair at two positions, in file order.

    The first record is as long as the second one, longer or shorter. It has a plus or a minus sign, and one of the two strands.
    """
    records, start = [], 100
    for first_is_reverse in (False, True):
        for length_1, length_2 in ((30, 30), (40, 30), (30, 40)):
            for sign in (1, -1):
                name = f"{'reverse' if first_is_reverse else 'forward'}_{length_1}_{length_2}_{'plus' if sign > 0 else 'minus'}"
                records += make_pair(planted, name, start, length_1, start, length_2, sign * max(length_1, length_2), first_is_reverse)
                start += 10
    return records + make_pair(planted, "two_positions", 300, 30, 320, 30, 50)


def test_a_cram_file_passes_when_samtools_exchanges_the_signs_of_the_template_lengths_of_pairs_at_one_position():
    with BASE.duplicate() as copy:
        planted = PlantedFiles(copy)
        records = make_pairs_at_one_position(planted)
        report, code = planted.check(records)
        found, written = planted.read_fields("planted.cram", planted.path("genome.fa")), [list(map(str, record[:9])) for record in records]
        other = [new[0] for new, old in zip(found, written) if new != old]
        assert sorted(set(other)) == ["forward_40_30_plus", "reverse_40_30_plus"] and len(other) == 4, f"samtools reads these records with other fields: {other}"
        assert code == 0, f"{report['alignments']} {planted.done.stderr}"
        assert "Records with the other sign of the template length in the CRAM: 4." in report["alignments"][1], report["alignments"][1]


def test_the_alignments_check_accepts_no_other_difference_next_to_an_exchanged_sign():
    with BASE.duplicate() as copy:
        planted = PlantedFiles(copy)
        records = make_pairs_at_one_position(planted)
        # {case: (name of the changed pair, function that changes its two records)}. Fields: 1 flag, 3 position, 4 mapping quality, 5 CIGAR,
        # 6 sequence and 7 position of the mate, 8 template length, 11 tag.
        changes = {
            "another template length": ("forward_40_30_plus", lambda one, two: (one.__setitem__(8, 41), two.__setitem__(8, -41))),
            "another template length of a pair of equal records": ("forward_30_30_plus", lambda one, two: (one.__setitem__(8, 31), two.__setitem__(8, -31))),
            "the template length 0": ("forward_40_30_minus", lambda one, two: (one.__setitem__(8, 0), two.__setitem__(8, 0))),
            "the other sign for a pair at two positions": ("two_positions", lambda one, two: (one.__setitem__(8, -50), two.__setitem__(8, 50))),
            "another sequence of the mate": ("forward_40_30_minus", lambda one, two: one.__setitem__(6, "chr2")),
            "another sequence of the mate and the other sign": ("forward_40_30_minus", lambda one, two: (one.__setitem__(6, "chr2"), one.__setitem__(8, 40))),
            "another position of the mate": ("forward_30_40_plus", lambda one, two: one.__setitem__(7, one[7] + 1)),
            "another position of the mate and the other sign": ("forward_30_40_plus", lambda one, two: (one.__setitem__(7, one[7] + 1), one.__setitem__(8, -40))),
            "another mapping quality": ("reverse_40_30_plus", lambda one, two: one.__setitem__(4, 41)),
            "another duplicate flag": ("reverse_40_30_plus", lambda one, two: one.__setitem__(1, one[1] + 1024)),
        }
        for case, (name, change) in changes.items():
            changed = [list(record) for record in records]
            change(*[record for record in changed if record[0] == name])
            planted.expect_failure(case, "alignments", f"CRAM [{name} ", records, changed)
        # The mate is on another sequence at the position with the same number.
        apart = make_pair(planted, "two_sequences", 400, 40, 400, 30, 40)
        apart[0][6], apart[1][2], apart[1][6], apart[1][9] = "chr2", "chr2", "chr1", planted.bases("chr2", 400, 30)
        changed = [list(record) for record in records + apart]
        changed[-2][8], changed[-1][8] = -40, 40
        planted.expect_failure("the other sign for a pair on two sequences", "alignments", "CRAM [two_sequences ", records + apart, changed)
        # samtools prints the same nine fields, so the sums of samtools checksum must find this one.
        changed = [list(record) for record in records]
        changed[0][11] = "AS:i:-1"
        planted.expect_failure("another tag", "alignments", "BAM [", records, changed)
        changed = records[1::-1] + records[2:]
        planted.expect_failure("two records in another order", "alignments", "CRAM [forward_30_30_plus ", records, changed)
        # The last record is in one of the two files only.
        last = "two_positions 147 chr1 320 42 30M = 300 -50"
        lost = {"also": ("index", "read_count", "read_content")}
        planted.expect_failure("a record less", "alignments", f"in file order: 1. The first is record 26: BAM [{last}], CRAM [no record]", records, records[:-1], **lost)
        planted.expect_failure("a record more", "alignments", f"in file order: 1. The first is record 26: BAM [no record], CRAM [{last}]", records[:-1], records, **lost)


def test_the_other_sign_is_accepted_only_with_a_samtools_whose_library_exchanges_it():
    with BASE.duplicate() as copy:
        planted = PlantedFiles(copy)
        records = make_pairs_at_one_position(planted)
        # The CRAM file holds the other signs itself, so the test does not need a samtools that exchanges them.
        changed = [list(record) for record in records]
        changed[0][8], changed[1][8] = records[1][8], records[0][8]
        for version in ("1.22", "1.22.1", "1.9", "0.99", None):
            planted.show_htslib(version)
            planted.expect_failure(f"htslib {version}", "alignments", "CRAM [forward_30_30_plus ", records, changed)
        for version in ("1.23", "1.23.1", "1.25-7-g0123abc", "1.100", "2.0"):
            planted.show_htslib(version)
            report, code = planted.check(records, changed)
            assert code == 0, f"htslib {version}: {report['alignments']}"


def test_reads_that_give_such_a_pair_go_through_the_workflow_and_a_second_start_does_nothing():
    with BASE.duplicate() as copy:
        genome = "".join(copy.read(GENOME).split(">")[1].split("\n")[1:])
        reverse = str.maketrans("ACGT", "TGCA")
        # Both reads of a pair start at one base of the genome, and the first read reaches 15 bases further.
        starts = range(200, 2600, 120)
        pairs = [(f"pair_{start}", genome[start:start + 75], genome[start:start + 60].translate(reverse)[::-1]) for start in starts]
        sums = []
        for mate in (1, 2):
            text = "".join(f"@{pair[0]}/{mate}\n{pair[mate]}\n+\n{'I' * len(pair[mate])}\n" for pair in pairs)
            packed = gzip.compress(text.encode(), mtime=0)
            sums.append(md5(packed))
            with open(copy.path(f"short_{mate}.fastq.gz"), "wb") as out:
                out.write(packed)
        copy.put("short.csv", "sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag\n"
                              f"SHORT,paired,local,short_1.fastq.gz,short_2.fastq.gz,{','.join(sums)},\n")
        for name in ("short_1.fastq.gz", "short_2.fastq.gz", "short.csv"):
            os.utime(copy.path(name), (copy.start - 5000, copy.start - 5000))
        settings = {"sample": None, "sheet": "short.csv", "results": "short_results", "processing": "short_processing"}
        first = run(copy, **settings)
        report = {line.split("\t")[0]: line.split("\t")[1:] for line in copy.read("short_results/SHORT/cram_check.tsv").splitlines()[1:]} if first.code == 0 else {}
        failed = [line for line in first.text.splitlines() if "failed its checks: " in line]
        assert first.code == 0, f"{failed} {first.tail()}"
        assert [report[check][0] for check in CHECKS] == ["pass"] * 6, report
        assert f"Records with the other sign of the template length in the CRAM: {2 * len(pairs)}." in report["alignments"][1], report["alignments"][1]
        check_cram_of_the_results(copy, "short_results", "SHORT", 2 * len(pairs))
        second = run(copy, **settings)
        assert second.code == 0 and "check_cram" not in second.jobs and "copy_results" not in second.jobs, second.tail()
        cleaned = run(copy, **{**settings, "results": "cleaned_results"}, cleanup=True)
        assert cleaned.code == 0 and not copy.bam_files("SHORT", processing="short_processing"), cleaned.tail()
        check_cram_of_the_results(copy, "cleaned_results", "SHORT", 2 * len(pairs))


def test_the_reference_check_leaves_out_sequences_without_bases_and_names_them():
    with BASE.duplicate() as copy:
        planted = PlantedFiles(copy, "single")
        records = [record for record in make_pair(planted, "read", 100, 40, 300, 30, 230) if record[1] == 99]
        records = [[name, 0, *record[:4], "*", 0, 0, *record[7:]] for name, _flag, *record in records]
        one, two, three = planted.sequences
        # The header has no empty sequence, as after bowtie2. samtools dict lists them.
        for case, sequences, names in (
                ("in the middle", [one, ("EMPTY_MARKER", ""), two, three], "EMPTY_MARKER"),
                ("first and last", [("EMPTY_1", ""), one, two, three, ("EMPTY_2", "")], "EMPTY_1, EMPTY_2"),
                ("two in a row", [one, two, ("EMPTY_1", ""), ("EMPTY_2", ""), three], "EMPTY_1, EMPTY_2")):
            report, code = planted.check(records, None, planted.write_fasta("other.fa", sequences))
            assert code == 0, f"{case}: {report['reference']}"
            detail = report["reference"][1]
            assert detail.startswith("the 3 sequences of the CRAM header") and detail.endswith(f"These sequences have no bases and were left out: {names}"), f"{case}: {detail}"
            with open(planted.path("sequences.tsv")) as handle:
                assert [line.split("\t")[0] for line in handle] == ["chr1", "chr2", "chr3"], case
        report, code = planted.check(records)
        assert code == 0 and "left out" not in report["reference"][1], report["reference"]


def test_the_reference_check_names_the_first_sequences_that_differ_next_to_a_sequence_without_bases():
    with BASE.duplicate() as copy:
        planted = PlantedFiles(copy, "single")
        records = [["read", 0, "chr1", 100, 42, "40M", "*", 0, 0, planted.bases("chr1", 100, 40), "I" * 40]]
        one, two, three = planted.sequences
        empty = ("EMPTY_MARKER", "")
        other_base = "C" if two[1][0] == "A" else "A"

        def show(sequence):
            return f"{sequence[0]} (length {len(sequence[1])}, md5 sum {md5(sequence[1])})"

        cases = {
            "a sequence with bases is missing in the header": ([one, empty, two, ("added", "ACGT"), three], f"Only in the FASTA file: {show(('added', 'ACGT'))}"),
            "a sequence with only N is missing in the header": ([one, empty, two, ("only_n", "NNNN"), three], f"Only in the FASTA file: {show(('only_n', 'NNNN'))}"),
            "a sequence is missing in the FASTA file": ([one, empty, two], f"Only in the CRAM header: {show(three)}"),
            "a changed base": ([one, empty, (two[0], other_base + two[1][1:]), three], f"Only in the CRAM header: {show(two)}. Only in the FASTA file: {show((two[0], other_base + two[1][1:]))}"),
            "one base more": ([one, empty, (two[0], two[1] + "A"), three], f"Only in the CRAM header: {show(two)}. Only in the FASTA file: {show((two[0], two[1] + 'A'))}"),
            "another name": ([one, empty, ("renamed", two[1]), three], f"Only in the CRAM header: {show(two)}. Only in the FASTA file: {show(('renamed', two[1]))}"),
            "another order": ([two, empty, one, three], "holds 3. Sequence 1 is chr1 in the CRAM header and chr2 in the FASTA file"),
            "a sequence is named twice": ([one, empty, two, three, three], "holds 4. Sequence 4 is missing in the CRAM header and chr3 in the FASTA file"),
            "a sequence of the header has no bases in the FASTA file": ([one, (two[0], ""), three], f"Only in the CRAM header: {show(two)}"),
            "every sequence is another one": ([(f"other_{name}", bases) for name, bases in [one, two, three, ("four", "ACGT")]], f"{show(three)}. Only in the FASTA file: {show(('other_chr1', one[1]))}"),
            "no sequence has bases": ([empty], f"Only in the CRAM header: {show(one)}"),
        }
        for case, (sequences, words) in cases.items():
            planted.expect_failure(case, "reference", words, records, None, planted.write_fasta("other.fa", sequences))
        # The detail names at most three sequences of each file.
        many = [(f"added_{number}", "ACGT") for number in range(5)]
        planted.expect_failure("many sequences", "reference", "added_2 (length 4, md5 sum f1f8f4bf413b16ad135722aa4591043e) and 2 more", records, None,
                               planted.write_fasta("other.fa", [*planted.sequences, *many]))


def write_genome_with_empty_sequences(copy, path, *places):
    """Write the genome of the CRAM test with a sequence without bases at each place: middle or end"""
    text = copy.read(GENOME)
    if "middle" in places:
        first, second = text.split(">")[1:]
        text = f">{first}>EMPTY_IN_THE_MIDDLE\n>{second}"
    if "end" in places:
        text += ">EMPTY_AT_THE_END\n"
    copy.put(path, text)
    os.utime(copy.path(path), (copy.start - 5000, copy.start - 5000))


def test_a_fasta_file_with_a_sequence_without_bases_goes_through_every_step_of_the_workflow():
    with BASE.duplicate() as copy:
        write_genome_with_empty_sequences(copy, "refs/genome.fa", "middle")
        settings = {"processing": "empty_processing", "results": "empty_results", "more_config": {"reference_fasta": "refs/genome.fa"}}
        first = run(copy, **settings)
        failed = [line for line in first.text.splitlines() if "failed its checks: " in line]
        assert first.code == 0, f"{failed} {first.tail()}"
        report = {line.split("\t")[0]: line.split("\t")[1:] for line in copy.read(f"empty_results/{TAG}/cram_check.tsv").splitlines()[1:]}
        assert [report[check][0] for check in CHECKS] == ["pass"] * 6, report
        assert report["reference"][1].endswith("left out: EMPTY_IN_THE_MIDDLE"), report["reference"]
        check_cram_of_the_results(copy, "empty_results", reference="refs/genome.fa")
        for write_cram in (True, False):
            # With write_cram false the start refuses results that hold a CRAM file, so this run gets a folder of its own.
            results = "empty_results" if write_cram else "results_without_cram"
            for number in range(1 if write_cram else 2):
                again = run(copy, **{**settings, "results": results}, write_cram=write_cram)
                assert again.code == 0, f"write_cram {write_cram}: {again.tail()}"
            assert "copy_results" not in again.jobs and "check_cram" not in again.jobs, f"write_cram {write_cram}: the second start did not skip the sample. {again.tail()}"
        # The copy of the kept CRAM file reads the FASTA file again, and the cleanup follows.
        cleaned = run(copy, **{**settings, "results": "cleaned_results"}, cleanup=True)
        assert cleaned.code == 0 and "check_cram" not in cleaned.jobs and not copy.bam_files(TAG, processing="empty_processing"), cleaned.tail()
        check_cram_of_the_results(copy, "cleaned_results", reference="refs/genome.fa")
        last = run(copy, **{**settings, "results": "cleaned_results"}, cleanup=True)
        assert last.code == 0 and "copy_results" not in last.jobs, last.tail()


def test_a_fasta_file_that_ends_with_a_sequence_without_bases_stops_the_cram_file_until_its_line_is_removed():
    with BASE.duplicate() as copy:
        write_genome_with_empty_sequences(copy, "refs/genome.fa", "middle")
        settings = {"processing": "empty_processing", "more_config": {"reference_fasta": "refs/genome.fa"}}
        aligned = run(copy, **settings, results="first_results", write_cram=False)
        assert aligned.code == 0, aligned.tail()
        # The line comes after the alignment, because samtools 1.25 does not read the header that bowtie2 writes for such a file.
        write_genome_with_empty_sequences(copy, "refs/genome.fa", "middle", "end")
        indexed = subprocess.run([SAMTOOLS, "faidx", copy.path("refs/genome.fa")], text=True, capture_output=True)
        assert indexed.returncode != 0, "samtools made an index of a FASTA file that ends with a sequence without bases."
        stopped = run(copy, **settings, results="empty_results", cleanup=True)
        path = os.path.realpath(copy.path("refs/genome.fa"))
        message = (f"ERROR: Cannot write the CRAM file of {TAG}. samtools cannot make an index of {path}, because the last sequence, EMPTY_AT_THE_END, has no bases. "
                   f"Remove the line of this sequence from {path} and run the workflow again. The BAM file was not removed.")
        assert stopped.code == 1 and stopped.says(message), stopped.tail()
        assert len(copy.bam_files(TAG, processing="empty_processing")) == 3, "The run that stopped removed a BAM file."
        write_genome_with_empty_sequences(copy, "refs/genome.fa", "middle")
        again = run(copy, **settings, results="empty_results", cleanup=True)
        assert again.code == 0, f"The remedy does not work. {again.tail()}"
        check_cram_of_the_results(copy, "empty_results", reference="refs/genome.fa")


def test_the_workflow_reads_the_sequences_of_a_fasta_file_as_samtools_does():
    sys.path.insert(0, BASE.path("rules"))
    from cram_results import read_fasta

    texts = {
        "plain": ">a\nACGT\n>b\nGGCC\n",
        "mixed": ">a description of a\nACGTN\nacgtn\nAC\n>b\tmore\nRYKMacgu\n\nTT\n>c\n>d\nA",
        "windows": ">a\r\nACGT\r\nAC\r\n>b x\r\nGG\r\n",
        "spaces": ">a\nAC GT\n AC\t\n>b\nG*-G\n",
    }
    for case, text in texts.items():
        path = BASE.path(f"{case}.fa")
        with open(path, "w", newline="") as out:
            out.write(text)
        done = subprocess.run([SAMTOOLS, "dict", path], text=True, capture_output=True)
        assert done.returncode == 0, f"{case}: {done.stderr}"
        expected = [list(re.search(r"SN:(\S*)\tLN:(\d+)\tM5:(\S+)", line).groups()) for line in done.stdout.splitlines() if line.startswith("@SQ")]
        assert read_fasta(path)[0] == expected, f"{case}: found {read_fasta(path)[0]}. samtools gives {expected}."


def test_the_workflow_expects_the_index_that_samtools_faidx_writes():
    sys.path.insert(0, BASE.path("rules"))
    from cram_results import read_fasta

    pieces = [">a\n", ">b more\n", ">a\n", "> c\n", ">d\r\n", ">e\t f\n", ">\n", "ACGT\n", "ACGT\n", "ACGT\n", "AC\n", "ACGTACGT\n", "ACGT\r\n", "AC\r\n",
              "\n", "\r\n", "A C\n", "ac>t\n", "N*-\n", "+\n"]
    choose = random.Random(1)
    readable = 0
    with tempfile.TemporaryDirectory() as folder:
        for number in range(600):
            text = ">first\n" + "".join(choose.choice(pieces) for _ in range(choose.randint(1, 7)))
            text = text[:-1] if number % 4 == 0 and not text.endswith("\r\n") else text
            if text.endswith("\n>"):
                continue  # samtools ignores this sequence without a name. The workflow stops on such a file.
            path = os.path.join(folder, "random.fa")
            with open(path, "w", newline="") as out:
                out.write(text)
            if os.path.exists(f"{path}.fai"):
                os.remove(f"{path}.fai")
            done = subprocess.run([SAMTOOLS, "faidx", path], text=True, capture_output=True)
            expected = None
            if done.returncode == 0:
                with open(f"{path}.fai", newline="") as handle:
                    expected = [line.split("\t") for line in handle.read().splitlines()]
            found = read_fasta(path)[1]
            assert found == expected, f"{text!r}: found {found}. samtools gives {expected}."
            readable += expected is not None
    assert readable > 100, f"samtools made only {readable} indexes."


if __name__ == "__main__":
    if not SAMTOOLS or not shutil.which(SAMTOOLS):
        print(f"{f'{SAMTOOLS} is not a program' if SAMTOOLS else 'No samtools is on the PATH'}. "
              "Set SAMTOOLS to the path of samtools and run the test again.")
        sys.exit(1)
    names = [name for name in OPTIONS if name.startswith("test_")]
    OPTIONS = [option for option in OPTIONS if option not in names]
    sys.argv = [sys.argv[0], *names]  # the other arguments are options for Snakemake
    with CramWorkflowCopy() as BASE:
        first = run(BASE)
        if first.code != 0:
            print(f"FAIL  the pipeline run that the checks start from ended with an error. {first.tail()}")
            sys.exit(1)
        run_tests(globals(), "CRAM files with the pipeline tools", at_a_time=1 if "--use-conda" in OPTIONS else 4)
