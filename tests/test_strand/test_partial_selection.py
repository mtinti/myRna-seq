#!/usr/bin/env python3
"""Checks that the workflow refuses a selection that holds part of a merged group.

    python tests/test_strand/test_partial_selection.py

The checks start Snakemake in temporary copies of the workflow. They need Snakemake, but
none of the pipeline tools.
"""
import sys

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import NANOPORE, PAIRED, PAIRED_2, SINGLE, SINGLE_2, WorkflowCopy, run_tests

TWO_GROUPS = {PAIRED: "PAIR", PAIRED_2: "PAIR", SINGLE: "SOLO", SINGLE_2: "SOLO", NANOPORE: ""}


def check_refused(copy, run, *sentences):
    """Check that the workflow stopped with the sentences and wrote nothing"""
    assert run.code == 1, f"The workflow accepted the selection. {run.tail()}"
    for sentence in sentences:
        assert sentence in run.text, f"The message does not say '{sentence}'. {run.tail()}"
    for folder in ("processing", "results"):
        assert not copy.exists(folder), f"The refused run made the folder {folder}."


def check_runs(run, results):
    """Check that the workflow accepts the selection and makes this number of results"""
    assert run.code == 0, f"The workflow refused the selection. {run.tail()}"
    assert run.jobs.get("copy_results") == results, f"The workflow does not make {results} results. {run.tail()}"


def test_one_member_of_a_merged_group_is_refused_with_the_strand_check_on_and_off():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(TWO_GROUPS)
        for strand_check in (False, True):
            run = copy.dry_run(sheet=sheet, selected=PAIRED, strand_check=strand_check)
            check_refused(copy, run, "Cannot process part of the merged group PAIR. "
                                     f"selected_samples holds {PAIRED}, but not {PAIRED_2}.")


def test_a_real_start_with_one_member_is_refused_before_it_writes_anything():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(TWO_GROUPS)
        # The target needs no pipeline tool, so that an accepted run would really start.
        run = copy.snakemake(f"processing/{PAIRED}/checksums_paired_verified.flag", sheet=sheet, selected=PAIRED)
        check_refused(copy, run, "Cannot process part of the merged group PAIR.")


def test_the_selection_is_read_as_a_list_and_as_text_with_commas():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(TWO_GROUPS)
        for selected in (f"['{PAIRED}','{NANOPORE}']", f"{PAIRED},{NANOPORE}", f"{PAIRED}, {NANOPORE}"):
            check_refused(copy, copy.dry_run(sheet=sheet, selected=selected), f"holds {PAIRED}, but not {PAIRED_2}.")


def test_every_group_that_is_selected_in_part_is_named():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(TWO_GROUPS)
        run = copy.dry_run(sheet=sheet, selected=f"{PAIRED},{SINGLE_2},{NANOPORE}")
        check_refused(copy, run, f"merged group PAIR. selected_samples holds {PAIRED}, but not {PAIRED_2}.",
                      f"merged group SOLO. selected_samples holds {SINGLE_2}, but not {SINGLE}.")


def test_a_sample_without_run_tag_belongs_to_the_group_that_has_its_name():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({PAIRED: "", PAIRED_2: PAIRED, SINGLE: ""})
        for selected, left_out in ((PAIRED, PAIRED_2), (PAIRED_2, PAIRED)):
            check_refused(copy, copy.dry_run(sheet=sheet, selected=selected), f"holds {selected}, but not {left_out}.")
        check_runs(copy.dry_run(sheet=sheet, selected=f"{PAIRED},{PAIRED_2}"), 1)


def test_samples_without_run_tag_are_not_a_group():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({PAIRED: "", PAIRED_2: "", SINGLE: "SOLO", SINGLE_2: "SOLO"})
        check_runs(copy.dry_run(sheet=sheet, selected=PAIRED), 1)


def test_adding_the_missing_members_lets_the_workflow_run():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(TWO_GROUPS)
        for selected in (f"['{PAIRED}','{PAIRED_2}']", f"{PAIRED},{PAIRED_2}", f"{PAIRED}, {PAIRED_2}"):
            run = copy.dry_run(sheet=sheet, selected=selected)
            check_runs(run, 1)
            assert run.jobs.get("copy_local_paired_files") == 2, f"The group is not made from both members. {run.tail()}"


def test_taking_the_group_out_of_the_selection_lets_the_workflow_run():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(TWO_GROUPS)
        check_runs(copy.dry_run(sheet=sheet, selected=NANOPORE), 1)


def test_an_empty_selection_and_a_sheet_without_run_tags_are_not_refused():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(TWO_GROUPS)
        check_runs(copy.dry_run(sheet=sheet, selected="[]"), 3)
        rows = copy.read(sheet).splitlines()
        copy.put("no_tags.csv", "\n".join(row.rsplit(",", 1)[0] for row in rows) + "\n")
        check_runs(copy.dry_run(sheet="no_tags.csv", selected=PAIRED), 1)


def test_one_member_of_a_finished_group_does_not_replace_the_result_of_the_group():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(TWO_GROUPS)
        copy.finish("PAIR")
        before = copy.snapshot("results")
        run = copy.dry_run(sheet=sheet, selected=PAIRED, strand_check=True)
        assert run.code == 1 and "merged group PAIR" in run.text, f"The workflow accepted the selection. {run.tail()}"
        assert copy.snapshot("results") == before, "The refused run changed the results folder."


def finish_group(copy, group, held):
    """Write the results of a finished group with a sample marker that names its samples"""
    copy.finish(group, sample_marker=False)
    copy.put(f"results/{group}/copy_complete.txt", f"Results copied successfully for {group}\nRun tag group containing samples: {' '.join(held)}\n")
    copy.put(f"results/{group}/{group}.picard.bam", "the only alignment\n")


def test_a_sheet_that_lists_fewer_samples_does_not_replace_the_results_of_a_group():
    third = "STRAND_SINGLE_SENSE"
    # (samples in the sheet, samples that the message names)
    for listed, missing in (([PAIRED], PAIRED_2), ([PAIRED_2], PAIRED)):
        for group in ("GROUP", listed[0]):
            with WorkflowCopy() as copy:
                finish_group(copy, group, [PAIRED, PAIRED_2])
                sheet = copy.write_sheet({**{sample: group for sample in listed}, third: ""})
                before = copy.snapshot("results")
                for options in ((), ("--dry-run",), (f"results/{group}/copy_complete.txt",)):
                    run = copy.snakemake(*options, sheet=sheet, strand_check=True)
                    for sentence in (f"ERROR: Cannot replace the results of these run tags, because they hold samples that the sample sheet does not list: {group}.",
                                     f"  results/{group} holds the samples {PAIRED}, {PAIRED_2}. The sample sheet does not list {missing} for {group}.",
                                     "  - Add the missing samples to the sample sheet.", "  - Use a new results_dir.", f"  - Move these folders aside: results/{group}."):
                        assert run.code == 1 and sentence in run.errors, f"The run does not say '{sentence}'. {run.tail()}"
                    assert copy.snapshot("results") == before and not copy.exists("processing"), f"The stopped run wrote files. {run.tail()}"
                check_runs(copy.dry_run(sheet=sheet, strand_check=True, results="new_results"), 2)
                whole = copy.write_sheet({PAIRED: group, PAIRED_2: group}, "whole.csv")
                check_runs(copy.dry_run(sheet=whole, strand_check=True), 1)
                copy.move_aside(f"results/{group}")
                check_runs(copy.dry_run(sheet=sheet, strand_check=True), 2)


def test_a_target_name_does_not_replace_a_finished_group_with_fewer_samples():
    with WorkflowCopy() as copy:
        finish_group(copy, "GROUP", [PAIRED, PAIRED_2])
        copy.keep_processing("GROUP", [PAIRED])
        before = copy.snapshot("results")
        run = copy.snakemake("results/GROUP/copy_complete.txt", sheet=copy.write_sheet({PAIRED: "GROUP"}))
        assert run.code == 1 and f"The sample sheet does not list {PAIRED_2} for GROUP." in run.errors, run.tail()
        assert "Begin the target name with the new results_dir." in run.errors, run.tail()
        assert copy.snapshot("results") == before, f"The stopped run changed the results. {run.tail()}"


def test_the_same_samples_in_another_order_or_more_samples_can_replace_the_results_of_a_group():
    for held in ([PAIRED_2, PAIRED], [PAIRED]):
        with WorkflowCopy() as copy:
            finish_group(copy, "GROUP", held)
            check_runs(copy.dry_run(sheet=copy.write_sheet({PAIRED: "GROUP", PAIRED_2: "GROUP"}), strand_check=True), 1)


def test_the_sample_marker_names_the_samples_of_every_group_and_not_a_sample_without_a_group():
    line = f"Run tag group containing samples: {PAIRED} {PAIRED_2}\n"
    for group, members in (("GROUP", [PAIRED, PAIRED_2]), (PAIRED, [PAIRED, PAIRED_2]), (PAIRED, [PAIRED])):
        with WorkflowCopy() as copy:
            copy.keep_processing(group, members)
            tag = group if len(members) > 1 else ""
            run = copy.snakemake(sheet=copy.write_sheet({member: tag for member in members}))
            assert run.code == 0, run.tail()
            marker = copy.read(f"results/{group}/copy_complete.txt")
            assert (line in marker) == (len(members) > 1) and ("Run tag group" in marker) == (len(members) > 1), marker


if __name__ == "__main__":
    run_tests(globals(), "partial selection")
