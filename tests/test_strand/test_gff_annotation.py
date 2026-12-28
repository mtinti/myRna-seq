#!/usr/bin/env python3
"""Checks that every step that reads the annotation waits until a GFF file has been converted to GTF.

    python tests/test_strand/test_gff_annotation.py

Each check asks Snakemake for the graph of the planned jobs and runs none of them. So the checks need no pipeline tools.
"""
import os
import re
import sys

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import NANOPORE, PAIRED, SINGLE, WorkflowCopy, read_type, run_tests

GFF = "##gff-version 3\nstrand_chr1\ttest\tCDS\t1\t90\t.\t+\t0\tID=cds1;gene_id=gene1\n"


def planned_jobs(copy, samples, annotation):
    """Return (names of the planned jobs by number, pairs of numbers where the second job waits for the first)"""
    sheet = copy.write_sheet({sample: "" for sample in samples})
    run = copy.snakemake("--dag", sheet=sheet, strand_check=True, more_config={"gtf_file": annotation})
    assert run.code == 0, run.tail()
    names = dict(re.findall(r'^\s*(\d+)\[label = "([^"\\]+)', run.text, re.M))
    return names, set(re.findall(r"^\s*(\d+) -> (\d+)", run.text, re.M))


def test_counting_and_the_last_copy_wait_for_the_conversion():
    problems = []
    for annotation, samples in (("annotation.gff", [NANOPORE]), ("annotation.gff", [SINGLE]), ("annotation.gff", [PAIRED]),
                                ("annotation.gff3", [NANOPORE, SINGLE, PAIRED])):
        with WorkflowCopy() as copy:
            copy.put(annotation, GFF)
            names, waits = planned_jobs(copy, samples, annotation)
            conversion = [number for number, name in names.items() if name == "prepare_annotation"]
            counting = {number: name for number, name in names.items() if name.startswith("featurecounts_")}
            # All reads, unique reads, and two tables of the strand check for each sample
            assert len(counting) == 4 * len(samples), f"{samples}: the planned counting jobs are {sorted(counting.values())}."
            last_copy = {number: name for number, name in names.items() if name == "copy_results_all"}
            assert len(last_copy) == 1, f"{samples}: {len(last_copy)} jobs copy the annotation to the results."
            if len(conversion) != 1:
                problems.append(f"{annotation}, {samples}: {len(conversion)} jobs convert the annotation.")
                continue
            early = sorted(name for number, name in {**counting, **last_copy}.items() if (conversion[0], number) not in waits)
            if early:
                problems.append(f"{annotation}, {samples}: these jobs do not wait for the conversion: {early}")
    assert not problems, "\n      ".join(problems)


def test_a_gtf_file_is_not_converted():
    with WorkflowCopy() as copy:
        names, _waits = planned_jobs(copy, [NANOPORE, PAIRED], "tests/test_strand/genome/strand_annotation.gtf")
        assert "prepare_annotation" not in names.values(), "The workflow plans a conversion of a GTF file."


def test_finished_results_are_not_counted_again_with_a_gff_file():
    with WorkflowCopy() as copy:
        copy.put("annotation.gff", GFF)
        for sample in (NANOPORE, PAIRED):
            copy.finish(sample, "paired" if read_type(sample) == "paired" else "single")
        copy.finish_project()
        # The start converts the annotation and compares it with the counts. A script takes the place of gffread.
        os.chmod(copy.put("programs/gffread", '#!/bin/bash\ncp tests/test_strand/genome/strand_annotation.gtf "$4"\n'), 0o755)
        run = copy.dry_run(sheet=copy.write_sheet({NANOPORE: "", PAIRED: ""}), more_config={"gtf_file": "annotation.gff"},
                           programs=copy.path("programs"))
        assert run.code == 0, run.tail()
        repeated = [rule for rule in run.jobs if rule.startswith("featurecounts_") or rule == "prepare_annotation"]
        assert not repeated, f"The workflow plans {repeated} for finished results."


if __name__ == "__main__":
    run_tests(globals(), "GFF annotation")
