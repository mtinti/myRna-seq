"""Helpers for the tests of bowtie2_options that run the workflow in a temporary copy.

OptionsWorkflowCopy adds placeholder BAM files to the copy that the strand tests use. A placeholder
has the header of a real BAM file with the line that bowtie2 writes about itself, and no reads. The
workflow reads the options of a kept alignment from that line.
"""
import gzip
import json
import os
import struct
import sys

# Keep the repository free of __pycache__ files written by the tests.
sys.dont_write_bytecode = True

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "test_strand"))
from workflow_copy import REPOSITORY, WorkflowCopy, read_type, run_tests  # noqa: E402,F401

DEFAULT = "--very-sensitive-local"
END_TO_END = "--very-sensitive --no-discordant --phred33"


def bowtie2_line(options, number=""):
    """Return the header line that bowtie2 writes about itself when a rule of the workflow starts it"""
    return (f'@PG\tID:bowtie2{number}\tPN:bowtie2\tVN:2.5.4\tCL:"/opt/conda/bin/bowtie2-align-s --wrapper basic-0 {options} -p 2 '
            '-x processing/reference/strand_genome --rg-id A --rg SM:A -U processing/A/A.cleaned.fastq.gz"\n')


def bam(*options):
    """Return the bytes of a BAM file without reads. The header has one bowtie2 line for each option text."""
    text = "@HD\tVN:1.0\tSO:coordinate\n@SQ\tSN:chr1\tLN:9\n"
    text += "".join(bowtie2_line(value, f"-{number}" if number else "") for number, value in enumerate(options))
    text += "@PG\tID:samtools\tPN:samtools\tVN:1.22\tCL:samtools sort -@ 2 -p 9\n"
    text = text.encode()
    return gzip.compress(b"BAM\1" + struct.pack("<i", len(text)) + text + struct.pack("<ii", 1, 5) + b"chr1\0" + struct.pack("<i", 9))


class OptionsWorkflowCopy(WorkflowCopy):
    """A copy of the workflow with BAM files that name the options of bowtie2"""

    def put_bam(self, path, *options):
        """Write a BAM file over a placeholder. The file time stays when the placeholder exists."""
        time = os.stat(self.path(path)).st_mtime_ns if self.exists(path) else None
        self.put(path)
        with open(self.path(path), "wb") as out:
            out.write(bam(*options))
        time = time or int(self.clock * 1e9)
        os.utime(self.path(path), ns=(time, time))

    def keep_alignment(self, run_tag, members, options, **settings):
        """Write the processing files of a run tag whose alignments were made with the options.

        options is one text, or a list with one text for each member.
        """
        options = [options] * len(members) if isinstance(options, str) else options
        self.keep_processing(run_tag, members, **settings)
        for member, value in zip(members, options):
            self.put_bam(f"processing/{member}/{member}.bam", value)
        for path in (f"processing/merged/{run_tag}/{run_tag}.bam", f"processing/{run_tag}/{run_tag}.picard.bam"):
            if self.exists(path):
                self.put_bam(path, *options)

    def finish_with(self, run_tag, options, results="results", **settings):
        """Write finished results whose sample marker records the options"""
        self.finish(run_tag, results=results, **settings)
        self.put(f"{results}/{run_tag}/copy_complete.txt", f"Bowtie2 options of the alignment: {options}\n")

    def settings_file(self, value, name="options.yaml"):
        """Write a config file that holds bowtie2_options only, and return its name. value is any JSON value."""
        # YAML reads JSON, so a text with quotes, a line break or a dollar sign arrives as it is.
        with open(self.path(name), "w") as out:
            out.write(f"bowtie2_options: {json.dumps(value)}\n")
        return name

    def begin(self, options=None, *arguments, dry_run=True, **settings):
        """Start the workflow with bowtie2_options, or without the key when options is None. Return the Run."""
        if options is not None:
            settings["more_config"] = {**(settings.get("more_config") or {}), "bowtie2_options": options}
        return (self.dry_run if dry_run else self.snakemake)(*arguments, **settings)
