"""Helpers for the tests of write_cram that run the workflow in a temporary copy.

CramWorkflowCopy adds CRAM files to the copy that the strand tests use. Without the pipeline
tools the tests work with placeholder CRAM files on the samples of the strand test. With the
tools they run the pipeline on the samples of the CRAM test.
"""
import csv
import hashlib
import os
import re
import shutil
import sys

# Keep the repository free of __pycache__ files written by the tests.
sys.dont_write_bytecode = True

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "test_strand"))
from workflow_copy import REPOSITORY, SHEET, WorkflowCopy, run_tests  # noqa: E402,F401

CHECKS = ("file_end", "index", "read_count", "read_content", "reference", "alignments")
GENOME = "tests/test_cram/genome/cram_genome.fa"
# The settings of a run on the samples of the CRAM test
CRAM_DATA = {"reference_fasta": GENOME, "gtf_file": "tests/test_cram/genome/cram_annotation.gtf"}


def md5(content):
    return hashlib.md5(content if isinstance(content, bytes) else content.encode()).hexdigest()


def cram_names(run_tag):
    """Return the names of the CRAM file, its index, its md5 file and the report in the results"""
    return [f"{run_tag}.cram", f"{run_tag}.cram.crai", f"{run_tag}.cram.md5", "cram_check.tsv"]


SAMPLES = "cram_samples.txt"  # the samples of the CRAM file, with the md5 sums of their read files


def sample_list(samples, reads=None):
    """Return the text of cram_samples.txt for samples of the strand test: one line with the name and the md5 sums.

    reads is one character that stands for other reads. Every md5 sum then consists of this character.
    """
    with open(os.path.join(REPOSITORY, SHEET)) as handle:
        rows = {row["sample_name"]: row for row in csv.DictReader(handle)}
    return "".join("\t".join([sample, *(reads * 32 if reads else rows[sample][key] for key in ("checksum_1", "checksum_2") if rows[sample][key])]) + "\n"
                   for sample in samples)


def cram_files(run_tag, text, samples=None, reads=None):
    """Return {name: content} of placeholder CRAM files that belong together. The text goes into the CRAM and its index.

    samples are the members of a merged group. reads is the character of sample_list for other reads.
    """
    cram, index, md5_file, report = cram_names(run_tag)
    files = {cram: f"{text} cram\n", index: f"{text} index\n", SAMPLES: sample_list(samples or [run_tag], reads)}
    files[md5_file] = "".join(f"{md5(content)}  {name}\n" for name, content in files.items())
    files[report] = "check\tresult\tdetail\n" + "".join(f"{check}\tpass\t{text}\n" for check in CHECKS)
    return files


def read_genome(path):
    """Return the lines of cram_reference.tsv for a FASTA file with plain sequences"""
    lines = []
    with open(path) as handle:
        for record in handle.read().split(">")[1:]:
            name, *bases = record.split("\n")
            bases = "".join(bases).upper()
            lines.append(f"{name.split()[0]}\t{len(bases)}\t{md5(bases)}\n")
    return "".join(lines)


def index_of(text):
    """Return the index that samtools faidx writes for a FASTA file whose records have a first line and lines of bases"""
    rows, offset = "", 0
    for record in text.split(">")[1:]:
        name, *lines = record.split("\n")
        offset += len(name) + 2
        width = len(lines[0]) + 1
        rows += f"{name.split()[0]}\t{len(''.join(lines))}\t{offset}\t{len(lines[0])}\t{width}\n"
        offset += len("\n".join(lines))
    return rows


class CramWorkflowCopy(WorkflowCopy):
    """A copy of the workflow that also holds the data of the CRAM test"""

    TEST_FOLDERS = WorkflowCopy.TEST_FOLDERS + (os.path.join("tests", "test_cram"),)

    def checked_bam(self, run_tag):
        """Return the path of the BAM file that the CRAM file of a run tag is written from"""
        path = f"processing/{run_tag}/{run_tag}.picard.bam"
        return path if self.exists(path) else f"processing/merged/{run_tag}/{run_tag}.bam"

    def keep_cram(self, run_tag, text="new", samples=None, reads=None):
        """Write the CRAM files of a run tag into the processing folder, as the rules write_cram and check_cram do"""
        files = cram_files(run_tag, text, samples, reads)
        cram, bam = f"{run_tag}.cram", self.checked_bam(run_tag)
        for name, content in files.items():
            if name == "cram_check.tsv":
                self.put(f"processing/{run_tag}/cram/cram_reference.tsv", read_genome(self.path("tests/test_strand/genome/strand_genome.fa")))
                self.put(f"processing/{run_tag}/cram/checked_bam.md5",
                         f"{md5(self.read(bam))}  {os.path.basename(bam)}\n{md5(files[cram])}  {cram}\n")
            self.put(f"processing/{run_tag}/cram/{name}", content)
        return files

    def finish_cram(self, run_tag, text="old", results="results"):
        """Write the CRAM files of a finished run into the results"""
        files = cram_files(run_tag, text)
        for name, content in files.items():
            self.put(f"{results}/{run_tag}/{name}", content)
        return files

    def finish_with_cram(self, run_tag, kind="single", text="old", results="results", sums=True, samples=None, reads=None):
        """Write the results of a finished run tag with its CRAM files. samples are the members of a merged group.

        Without sums the files are those of an earlier version: the md5 file has no line for the index,
        the sample marker holds no md5 sums, and no file names the samples.
        """
        self.finish(run_tag, kind, sample_marker=False, results=results)
        files = cram_files(run_tag, text, samples, reads)
        md5_file, report = cram_names(run_tag)[2:]
        marker = f"Results copied successfully for {run_tag}\nCopied:\n- CRAM file, index, md5 sum and report of the CRAM checks\n"
        if sums:
            marker += "".join(f"- md5 sum of {name}: {md5(files[name])}\n" for name in (md5_file, report))
        else:
            files[md5_file] = files[md5_file].splitlines(True)[0]
            del files[SAMPLES]
        files["copy_complete.txt"] = marker
        files[report] = files.pop(report)
        for name, content in files.items():
            self.put(f"{results}/{run_tag}/{name}", content)
        return files

    def write_sheet_of_other_reads(self, run_tags, reads, name="other_reads.csv"):
        """Write a sample sheet as write_sheet does, with md5 sums that consist of one character. An empty text gives no md5 sums."""
        header, *rows = self.read(self.write_sheet(run_tags, name)).splitlines()
        rows = [row.split(",") for row in rows]
        self.put(name, "\n".join([header, *(",".join([*row[:5], *(reads * 32 if value else "" for value in row[5:7]), *row[7:]]) for row in rows)]) + "\n")
        os.utime(self.path(name), (self.start, self.start))
        return name

    def result_files(self, run_tag, names, results="results"):
        """Return {name: content} of files in the results of a run tag. A missing file has the value None."""
        found = {}
        for name in names:
            path = f"{results}/{run_tag}/{name}"
            found[name] = self.read(path) if self.exists(path) else None
        return found

    def snakemake(self, *options, write_cram=True, more_config=None, **settings):
        return super().snakemake(*options, more_config={"write_cram": write_cram, **(more_config or {})}, **settings)

    def run_cram_data(self, *options, sample="CRAM_SINGLE", sheet="tests/test_cram/samples_cram.csv", more_config=None, **settings):
        """Run the pipeline on samples of the CRAM test. Separate several samples with commas. None selects all."""
        return self.snakemake("--cores", "4", *options, sheet=sheet, selected=sample,
                              more_config={**CRAM_DATA, **(more_config or {})}, timeout=3600, **settings)

    def bam_files(self, *names, processing="processing"):
        """Return the BAM files below the processing folders of samples and merged groups"""
        found = []
        for name in names:
            for folder in (f"{processing}/{name}", f"{processing}/merged/{name}"):
                found += [path for path, value in self.snapshot(folder).items() if value is not None and path.endswith(".bam")]
        return sorted(found)

    def duplicate(self):
        """Return a second copy with the same files and file times. Use it in a with statement."""
        other = object.__new__(type(self))
        other.__dict__.update(self.__dict__)
        other.root = f"{self.root}_{len(self.duplicates)}"
        self.duplicates.append(other.root)
        shutil.copytree(self.root, other.root, symlinks=True)
        other.folder = os.path.join(other.root, "workflow")
        return other

    def __init__(self):
        super().__init__()
        self.duplicates = []


def error_text(run):
    """Return the lines of the output from the first one that starts with ERROR"""
    found = re.search(r"^ERROR.*", run.text, re.M | re.S)
    return found.group(0) if found else ""
