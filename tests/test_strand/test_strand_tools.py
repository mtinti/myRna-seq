#!/usr/bin/env python3
"""Checks with the real pipeline tools of files and selections that must not give wrong counts.

    python tests/test_strand/test_strand_tools.py [options for snakemake, for example --use-conda]

run_strand_test.sh runs this script. Each check runs the pipeline on two samples of the
strand test in a temporary copy of the workflow and compares the count tables with
expected_counts.tsv.
"""
import os
import re
import sys

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from check_strand_counts import read_expected_counts, read_table
from workflow_copy import PAIRED, PAIRED_2, REPOSITORY, SINGLE, WorkflowCopy, read_type, run_tests

EXPECTED = read_expected_counts()
OPTIONS = ["--cores", "4", *sys.argv[1:]]
if "--use-conda" in OPTIONS and not any(option.split("=")[0] == "--conda-prefix" for option in OPTIONS):
    # Use the environments that the other runs of the strand test made.
    OPTIONS += ["--conda-prefix", os.path.join(REPOSITORY, ".snakemake", "conda")]


def run_pipeline(copy, *targets, **settings):
    run = copy.snakemake(*OPTIONS, *targets, timeout=3600, **settings)
    assert run.code == 0, f"The pipeline run failed. {run.tail()}"
    return run


def expect_stop(copy, message, **settings):
    """Check that the workflow stops with the message. Return the folders that it asks to move aside."""
    run = copy.snakemake(*OPTIONS, timeout=3600, **settings)
    assert run.code == 1 and message in run.errors, f"The workflow did not stop with '{message}'. {run.tail()}"
    named = re.search(r"Move these folders aside and run the workflow again:\n((?:  \S+\n)+)", run.errors)
    return named.group(1).split() if named else []


def check_counts(copy, results, run_tag, members, strandedness):
    """Check that both main tables hold the counts of all members, made with the strandedness"""
    kind = "paired" if read_type(members[0]) == "paired" else "single"
    expected = {}
    for member in members:
        for gene, count in EXPECTED[(member, strandedness)].items():
            expected[gene] = expected.get(gene, 0) + count
    for reads in ("all", "unique"):
        path = copy.path(results, run_tag, f"{run_tag}_counts_{kind}_{reads}.txt")
        found = read_table(path)
        assert found == expected, f"The table of {reads} reads of {run_tag} holds {found}. Expected {expected}."
        with open(path) as handle:
            command = handle.readline()
        option = f'"-s" "{strandedness}"' if strandedness else ""
        assert option in command and (option or '"-s"' not in command), f"The table was not made with {strandedness}: {command}"


def check_group_is_unstranded(copy, results):
    """Check the strand call of the group. Its two members are sense and antisense, so the whole group is unstranded."""
    call = copy.read(f"{results}/GROUP/strand/strand_summary.tsv").splitlines()[1].split("\t")[3]
    assert call == "unstranded", f"The call for the group is '{call}'."
    files = sorted(os.listdir(copy.path(results, "GROUP", "strand")))
    assert files == sorted(copy.strand_files("GROUP")), f"The strand folder holds {files}."


def test_a_refused_partial_selection_leaves_the_counts_of_the_whole_group():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({PAIRED: "GROUP", PAIRED_2: "GROUP"})
        run_pipeline(copy, sheet=sheet, cleanup=True)
        check_counts(copy, "results", "GROUP", [PAIRED, PAIRED_2], 0)
        before = copy.snapshot("results")
        expect_stop(copy, "Cannot process part of the merged group GROUP", sheet=sheet, selected=PAIRED, strand_check=True, cleanup=True)
        assert copy.snapshot("results") == before, "The refused run changed the results."
        run_pipeline(copy, sheet=sheet, strand_check=True, cleanup=True)
        check_counts(copy, "results", "GROUP", [PAIRED, PAIRED_2], 0)
        check_group_is_unstranded(copy, "results")


def test_a_kept_merge_of_one_member_is_not_published_for_the_whole_group():
    with WorkflowCopy() as copy:
        one_member = copy.write_sheet({PAIRED: "GROUP"}, "one_member.csv")
        run_pipeline(copy, sheet=one_member, results="old_results")
        copy.forget_records()
        whole = {"sheet": copy.write_sheet({PAIRED: "GROUP", PAIRED_2: "GROUP"}), "strand_check": True}
        folders = expect_stop(copy, "Cannot reuse the merged alignments", **whole)
        assert folders == ["processing/merged/GROUP", "processing/GROUP"], folders
        assert not copy.exists("results"), "The stopped run made the results folder."
        copy.move_aside(folders[0])
        assert expect_stop(copy, "Cannot reuse the merged alignments", **whole) == folders[1:], "The group folder is reused."
        copy.move_aside(folders[1])
        run_pipeline(copy, **whole)
        check_counts(copy, "results", "GROUP", [PAIRED, PAIRED_2], 0)
        check_group_is_unstranded(copy, "results")


def test_kept_counts_of_another_strandedness_are_not_published():
    samples = {PAIRED: "paired", SINGLE: "single"}
    selected = ",".join(samples)

    def expect_stop_for_both(strandedness):
        folders = expect_stop(copy, "Cannot reuse the counts", selected=selected, strandedness=strandedness, results="stopped")
        assert folders == [f"processing/{sample}" for sample in samples], folders
        assert not copy.exists("stopped"), "The stopped run made the results folder."
        return folders

    def run_and_check(strandedness, results):
        run_pipeline(copy, selected=selected, strandedness=strandedness, results=results)
        copy.forget_records()
        for sample in samples:
            check_counts(copy, results, sample, [sample], strandedness)

    with WorkflowCopy() as copy:
        # A run that stops between the two count rules leaves only the table of all reads.
        run_pipeline(copy, *(f"processing/{sample}/{sample}_counts_{kind}_all.txt" for sample, kind in samples.items()),
                     selected=selected, strandedness=2)
        copy.forget_records()
        expect_stop_for_both(0)
        run_and_check(2, "results_2")
        for strandedness in (0, 2):
            for folder in expect_stop_for_both(strandedness):
                copy.move_aside(folder)
            run_and_check(strandedness, f"results_{strandedness}_again")


def test_a_missing_rpkm_table_with_its_flag_is_made_again_in_one_run():
    with WorkflowCopy() as copy:
        run_pipeline(copy, selected=PAIRED)
        names = copy.main_files(PAIRED)

        def main_results():
            found = {}
            for name in names:
                with open(copy.path("results", PAIRED, name), "rb") as handle:
                    found[name] = handle.read()
            return found

        before = main_results()
        table = f"processing/{PAIRED}/{names[5]}"
        assert copy.exists(f"processing/{PAIRED}/rpkm_paired_complete.flag"), "The first run left no RPKM flag."
        os.remove(copy.path(table))
        copy.forget_records()
        run_pipeline(copy, selected=PAIRED, strand_check=True)
        assert copy.exists(table), "The RPKM table was not made again."
        after = main_results()
        changed = [name for name in names if after[name] != before[name]]
        assert not changed, f"These main results differ from those of the first run: {changed}"
        assert copy.exists(f"results/{PAIRED}/copy_complete.txt"), "The second run left no sample marker."


if __name__ == "__main__":
    sys.argv = sys.argv[:1]  # the arguments are options for Snakemake and not names of checks
    # One check at a time, because two runs must not make the same conda environment together.
    run_tests(globals(), "kept files and partial selections with the pipeline tools", at_a_time=1)
