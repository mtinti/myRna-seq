#!/usr/bin/env python3
"""Checks of the start of the workflow over results of an earlier run, with write_cram on or off.

    python tests/test_cram/test_cram_resume.py

The checks start the workflow in temporary copies with placeholder results. They need
Snakemake, but none of the pipeline tools.
"""
import os
import re
import shutil
import sys
import threading

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from cram_workflow import CHECKS, SAMPLES, CramWorkflowCopy, cram_files, cram_names, error_text, index_of, md5, run_tests, sample_list, REPOSITORY

TAG = "STRAND_SINGLE_SENSE"
RESULTS = f"results/{TAG}"
CRAM, INDEX, MD5_FILE, REPORT = cram_names(TAG)
NAMES = [CRAM, INDEX, MD5_FILE, REPORT, SAMPLES]
MARKER = "copy_complete.txt"
NOTHING_LEFT = "Effective samples to process: 0"


def dry_run(copy, *options, **settings):
    return copy.dry_run(*options, **{"selected": TAG, **settings})


def check_copy_scheduled(run):
    assert run.code == 0 and run.jobs.get("copy_results") == 1, f"The run does not copy the results. {run.tail()}"


def check_skipped(run):
    assert run.code == 0 and NOTHING_LEFT in run.text and set(run.jobs) <= {"all"}, f"The finished sample is not skipped. {run.tail()}"


def test_write_cram_turned_on_for_finished_results_adds_the_cram_files():
    for records in (True, False):
        with CramWorkflowCopy() as copy:
            copy.keep_processing(TAG, [TAG])
            copy.keep_cram(TAG)
            first = copy.snakemake(selected=TAG, write_cram=False)
            assert first.code == 0 and not copy.exists(f"{RESULTS}/{CRAM}"), first.tail()
            if not records:
                copy.forget_records()
            options = () if records else ("--rerun-triggers", "mtime")
            second = copy.snakemake(*options, selected=TAG)
            assert second.code == 0, second.tail()
            found = copy.result_files(TAG, NAMES)
            assert found == cram_files(TAG, "new"), f"With records {records} the results hold {found}. {second.tail()}"
            assert "- Write CRAM files: True" in copy.read("results/copy_complete_all.txt")
            check_skipped(dry_run(copy))


def test_write_cram_turned_on_after_a_cleanup_starts_from_the_reads():
    with CramWorkflowCopy() as copy:
        copy.finish(TAG, "single")
        copy.finish_project()
        run = dry_run(copy)
        check_copy_scheduled(run)
        assert run.jobs.get("write_cram") == run.jobs.get("check_cram") == 1 and "copy_results_all" in run.jobs, run.tail()


def test_a_finished_sample_with_whole_cram_files_is_skipped():
    for sums in (True, False):
        with CramWorkflowCopy() as copy:
            copy.finish_with_cram(TAG, sums=sums)
            copy.finish_project()
            check_skipped(dry_run(copy))


def rows(*results):
    return "check\tresult\tdetail\n" + "".join(f"{check}\t{result}\told\n" for check, result in results)


GOOD_ROWS = [(check, "pass") for check in CHECKS]
OLD = cram_files(TAG, "old")
OTHER = cram_files(TAG, "other")

# Changes of a finished sample: {name of the case: ({file: new content}, text that the message must hold)}
DAMAGES = {
    "the report says fail": ({REPORT: rows(*GOOD_ROWS[:-1], ("alignments", "fail"))}, "(alignments)"),
    "the report lacks a check": ({REPORT: rows(*GOOD_ROWS[1:])}, "(file_end)"),
    "the report has the details of another run": ({REPORT: OTHER[REPORT]}, f"{RESULTS}/{REPORT} is not the file that"),
    "the index is one of another file": ({INDEX: OTHER[INDEX]}, f"{RESULTS}/{INDEX} does not have the md5 sum"),
    "the md5 file has no line for the index": ({MD5_FILE: OLD[MD5_FILE].splitlines(True)[0]}, f"{RESULTS}/{MD5_FILE}"),
    "the index and the md5 file fit each other but not the marker": (
        {INDEX: OTHER[INDEX], MD5_FILE: OLD[MD5_FILE].splitlines(True)[0] + OTHER[MD5_FILE].splitlines(True)[1]},
        f"{RESULTS}/{MD5_FILE} is not the file that"),
    "the marker belongs to another sample": ({MARKER: "Results copied successfully for OTHER\n- CRAM file\n"}, "does not belong to"),
    "the marker names no CRAM file": ({MARKER: f"Results copied successfully for {TAG}\n- QC results\n"}, "does not name a CRAM file"),
    "the marker is empty": ({MARKER: ""}, "does not belong to"),
    "the list of samples lost its text": ({SAMPLES: ""}, f"{RESULTS}/{SAMPLES} does not have the md5 sum of the checked file"),
    "the list of samples names another sample": ({SAMPLES: sample_list(["STRAND_SINGLE_ANTISENSE"])}, f"{RESULTS}/{SAMPLES} does not have the md5 sum"),
    "the list of samples is missing": ({SAMPLES: None}, f"The workflow cannot read {RESULTS}/{SAMPLES}"),
    "the md5 file has no line for the list of samples": ({MD5_FILE: "".join(OLD[MD5_FILE].splitlines(True)[:2])}, f"{RESULTS}/{MD5_FILE}"),
    "the CRAM file is empty": ({CRAM: ""}, f"{RESULTS}/{CRAM} is missing, empty or not a regular file"),
    "the CRAM file is missing": ({CRAM: None}, f"{RESULTS}/{CRAM} is missing, empty or not a regular file"),
    "all files are empty": ({name: "" for name in NAMES}, f"{RESULTS}/{MD5_FILE} is missing, empty or not a regular file"),
}


def damage(copy, changes):
    for name, content in changes.items():
        if content is None:
            os.remove(copy.path(RESULTS, name))
        else:
            copy.put(f"{RESULTS}/{name}", content)


def files_to_move(run):
    """Return the files that the message asks to move together"""
    named = re.search(r"Move these files together to another folder and run the workflow again:\n((?:  \S+\n)+)", run.errors)
    assert named, f"The message names no files to move. {run.tail()}"
    return named.group(1).split()


def test_damaged_cram_files_of_a_finished_sample_stop_the_start_until_they_are_moved_aside():
    for case, (changes, text) in DAMAGES.items():
        with CramWorkflowCopy() as copy:
            copy.finish_with_cram(TAG)
            copy.finish_project()
            damage(copy, changes)
            before = copy.snapshot("results")
            for options in ((), ("--dry-run",), ("--unlock",)):
                run = copy.snakemake(*options, selected=TAG)
                assert run.code == 1 and f"ERROR: Cannot use the CRAM files in the results of these run tags: {TAG}." in run.errors, (
                    f"{case}: the start does not stop. {run.tail()}")
                assert text in run.errors, f"{case}: the message does not say '{text}'. {run.tail()}"
                assert copy.snapshot("results") == before and not copy.exists("processing"), f"{case}: the stopped start changed files."
            expected = [f"{RESULTS}/{name}" for name in NAMES if copy.exists(f"{RESULTS}/{name}")]
            assert files_to_move(run) == expected, f"{case}: the message names {files_to_move(run)}."
            assert f"A new folder in results_dir is safe for the files of one run tag, for example {RESULTS}.previous." in run.errors, run.tail()
            os.mkdir(copy.path(f"{RESULTS}.previous"))
            for path in expected:
                os.rename(copy.path(path), copy.path(f"{RESULTS}.previous", os.path.basename(path)))
            for cleanup in (False, True):
                check_copy_scheduled(dry_run(copy, cleanup=cleanup))


def test_the_message_names_a_sample_marker_that_is_not_a_regular_file_among_the_files_to_move():
    with CramWorkflowCopy() as copy:
        copy.finish_with_cram(TAG)
        copy.finish_project()
        os.remove(copy.path(RESULTS, MARKER))
        os.mkdir(copy.path(RESULTS, MARKER))
        run = dry_run(copy)
        assert run.code == 1, run.tail()
        expected = sorted(f"{RESULTS}/{name}" for name in (*NAMES, MARKER))
        assert sorted(files_to_move(run)) == expected, f"The message names {files_to_move(run)}. Expected {expected}."
        for path in files_to_move(run):
            copy.move_aside(path)
        check_copy_scheduled(dry_run(copy))


def test_damaged_cram_files_do_not_stop_a_run_with_write_cram_off():
    with CramWorkflowCopy() as copy:
        copy.finish_with_cram(TAG)
        damage(copy, DAMAGES["the report says fail"][0])
        check_skipped(dry_run(copy, write_cram=False))


def test_damaged_files_of_an_earlier_version_stop_the_start():
    # The index of such a set has no recorded md5 sum, so only the other files are checked.
    for name, content in ((REPORT, rows(*GOOD_ROWS[:-1])), (MD5_FILE, "no sum\n"), (CRAM, ""), (INDEX, "")):
        with CramWorkflowCopy() as copy:
            copy.finish_with_cram(TAG, sums=False)
            damage(copy, {name: content})
            run = dry_run(copy)
            assert run.code == 1 and f"{RESULTS}/{name}" in error_text(run), f"A damaged {name} counts as finished. {run.tail()}"


def test_a_copy_without_its_marker_or_its_report_is_done_again():
    # A stopped copy leaves such files. Snakemake removes the marker and the report before each copy.
    for removed, emptied in (((MARKER,), ()), ((REPORT,), ()), ((MARKER, REPORT), ()), ((MARKER,), (CRAM, INDEX, REPORT)), ((REPORT,), (CRAM, INDEX))):
        with CramWorkflowCopy() as copy:
            copy.finish_with_cram(TAG)
            copy.finish_project()
            damage(copy, {**{name: None for name in removed}, **{name: "" for name in emptied}})
            check_copy_scheduled(dry_run(copy))


def test_a_refused_copy_is_refused_again_by_the_next_run():
    with CramWorkflowCopy() as copy:
        copy.finish_with_cram(TAG)
        copy.finish_project()
        copy.keep_processing(TAG, [TAG])
        copy.keep_cram(TAG)
        copy.put(f"processing/{TAG}/cram/{REPORT}", rows(*GOOD_ROWS[:-1]))
        for options in (("-f", f"{RESULTS}/{MARKER}"), ()):
            run = copy.snakemake(*options, selected=TAG)
            assert run.code == 1 and "does not say pass once for each of the six checks" in error_text(run), run.tail()
            note = (f"The results of an earlier run stay in {RESULTS}, except for {MARKER} and {REPORT}. Snakemake removed them before the "
                    "copy started. The next run with the same settings writes them again.")
            assert note in error_text(run), run.tail()
        kept = (CRAM, INDEX, SAMPLES, MD5_FILE)
        assert copy.result_files(TAG, kept) == {name: OLD[name] for name in kept}, "The refused copy replaced a CRAM file."


def test_a_kill_during_the_copy_over_a_whole_set_is_repaired_by_the_next_run():
    for name in NAMES:
        with CramWorkflowCopy() as copy:
            copy.finish_with_cram(TAG)
            copy.finish_project()
            copy.keep_processing(TAG, [TAG])
            copy.keep_cram(TAG)
            kill = f'mv() {{ if [[ "$2" == *.part/{name} ]]; then echo > killed.txt; kill -9 $PPID $$; fi; command mv "$@"; }}'
            copy.snakemake("-f", f"{RESULTS}/{MARKER}", selected=TAG, cleanup=True, hook=("Copying results for", kill))
            assert copy.exists("killed.txt") and len(copy.bam_files(TAG)) == 3
            copy.snakemake("--unlock", selected=TAG)
            again = copy.snakemake(selected=TAG, cleanup=True)
            if again.code != 0 and "--rerun-incomplete" in again.text:
                assert name == REPORT, again.tail()
                again = copy.snakemake("--rerun-incomplete", selected=TAG, cleanup=True)
            assert again.code == 0, f"After a kill before {name}: {again.tail()}"
            assert copy.result_files(TAG, NAMES) == cram_files(TAG, "new"), f"After a kill before {name} the files do not fit."
            check_skipped(dry_run(copy))


def test_the_marker_holds_the_md5_sums_of_the_md5_file_and_of_the_report():
    with CramWorkflowCopy() as copy:
        copy.keep_processing(TAG, [TAG])
        files = copy.keep_cram(TAG)
        run = copy.snakemake(selected=TAG)
        assert run.code == 0, run.tail()
        marker = copy.read(f"{RESULTS}/{MARKER}").splitlines()
        for name in (MD5_FILE, REPORT):
            assert f"- md5 sum of {name}: {md5(files[name])}" in marker, marker


def test_the_message_about_another_strandedness_asks_to_move_the_marker_only_when_that_is_needed():
    move = f"Move {RESULTS}/{MARKER} aside"
    adds = "The run then adds the {} and writes the other results again"
    # (strand summary exists, CRAM files exist, a main result is lost, strand_check, expected text, the marker must be moved)
    for strand, cram, lost, strand_check, effect, move_marker in (
            (True, False, False, True, adds.format("CRAM file"), False),
            (True, False, True, True, adds.format("CRAM file"), False),
            (False, True, False, True, adds.format("strand check"), False),
            (False, False, False, True, adds.format("strand check and the CRAM file"), False),
            (False, False, False, False, adds.format("CRAM file"), False),
            (True, True, True, True, "The run then makes the missing results", True)):
        case = f"strand summary {strand}, CRAM file {cram}, lost result {lost}, strand_check {strand_check}"
        with CramWorkflowCopy() as copy:
            if cram:
                copy.finish_with_cram(TAG)
            else:
                copy.finish(TAG, "single")
            for name in copy.strand_files(TAG, "single") if strand else ():
                copy.put(f"{RESULTS}/strand/{name}")
            if lost:
                os.remove(copy.path(RESULTS, f"{TAG}_all.bw"))
            run = dry_run(copy, strandedness=2, strand_check=strand_check)
            assert run.code == 1 and effect in run.errors, f"{case}: the message does not say '{effect}'. {run.tail()}"
            assert (move in run.errors) == move_marker, f"{case}: {run.tail()}"
            if move_marker:
                copy.move_aside(f"{RESULTS}/{MARKER}")
            check_copy_scheduled(dry_run(copy, strandedness=0, strand_check=strand_check))


PAIRED, PAIRED_2, SINGLE = "STRAND_PAIRED_SENSE", "STRAND_PAIRED_ANTISENSE", TAG
CANNOT_REPLACE = "ERROR: Cannot replace the results of these run tags, because they hold a CRAM file: {}."
NEW_RESULTS = "  - Use a new results_dir. The old results then stay as they are."
MOVE_FOLDERS = "  - Move these folders aside and run the workflow again: {0}. A new name in results_dir is safe, for example {0}.previous."
TURN_ON = "  - Set write_cram to true. The run then replaces the CRAM file with a new one."


def check_not_replaced(copy, group, sentences, *targets, ways=(NEW_RESULTS, MOVE_FOLDERS), **settings):
    """Check that a start stops on the CRAM file of a group, says why and names the ways out, and changes no result"""
    before = copy.snapshot("results")
    for options in ((), ("--dry-run",), ("--unlock",)):
        run = copy.snakemake(*options, *targets, **settings)
        assert copy.snapshot("results") == before, f"The stopped run changed the results. {run.tail()}"
        if targets and options == ("--unlock",) and run.code == 0:
            continue  # Some versions of Snakemake unlock before they build the job graph.
        for sentence in (CANNOT_REPLACE.format(group), *sentences, *(way.format(f"results/{group}") for way in ways)):
            assert run.code == 1 and sentence in run.errors, f"The run with {options} does not say '{sentence}'. {run.tail()}"
        assert (TURN_ON in run.errors) == (TURN_ON in ways), run.tail()
        assert "Traceback" not in run.text, run.tail()


def test_a_cram_file_of_a_group_is_not_replaced_when_the_sheet_lists_other_samples():
    # (name of the group, samples of the CRAM file, samples in the sheet)
    for group, held, listed in (("GROUP", [PAIRED, PAIRED_2], [PAIRED]), ("GROUP", [PAIRED], [PAIRED, PAIRED_2]),
                                (PAIRED, [PAIRED, PAIRED_2], [PAIRED]), (PAIRED, [PAIRED], [PAIRED, PAIRED_2])):
        for lost in ("copy_complete.txt", REPORT, f"{group}_all.bw"):
            with CramWorkflowCopy() as copy:
                copy.finish_with_cram(group, "paired", samples=held)
                os.remove(copy.path("results", group, lost))
                if lost.endswith(".bw"):
                    os.remove(copy.path("results", group, MARKER))
                sheet = copy.write_sheet({sample: group for sample in listed})
                sentence = f"results/{group}/{group}.cram holds the samples {', '.join(held)}. The sample sheet lists {', '.join(listed)}."
                check_not_replaced(copy, group, [sentence], sheet=sheet)
                assert not copy.exists("processing"), "The stopped start made the processing folder."
                check_copy_scheduled(copy.dry_run(sheet=sheet, results="new_results"))
                copy.move_aside(f"results/{group}")
                check_copy_scheduled(copy.dry_run(sheet=sheet))


def test_a_cram_file_of_the_same_samples_in_another_order_can_be_replaced():
    with CramWorkflowCopy() as copy:
        copy.finish_with_cram("GROUP", "paired", samples=[PAIRED_2, PAIRED])
        os.remove(copy.path("results/GROUP", MARKER))
        check_copy_scheduled(copy.dry_run(sheet=copy.write_sheet({PAIRED: "GROUP", PAIRED_2: "GROUP"})))


def test_a_cram_file_without_a_list_that_belongs_to_it_is_not_replaced():
    held = [PAIRED, PAIRED_2]
    for group in ("GROUP", PAIRED):
        folder, md5_file, whole = f"results/{group}", f"{group}.cram.md5", cram_files(group, "old", held)
        without_the_list = "".join(whole[md5_file].splitlines(True)[:2])
        missing = f"No list of samples is in {folder}/{SAMPLES}"
        changed = f"{folder}/{SAMPLES} does not have the md5 sum that {folder}/{md5_file} records"
        no_sum = f"{folder}/{md5_file} has no md5 sum of {SAMPLES}"
        # {case: (changed files, the reason in the message)}. The sheet lists the samples that the changed list names, or the first one.
        cases = {
            "no list": ({SAMPLES: None}, missing), "an empty list": ({SAMPLES: ""}, missing), "a list with an empty line": ({SAMPLES: "\n"}, missing),
            "the last line is gone": ({SAMPLES: sample_list([PAIRED])}, changed),
            "one name was replaced": ({SAMPLES: sample_list([PAIRED, TAG])}, changed),
            "one line was added": ({SAMPLES: sample_list([*held, "STRAND_NANOPORE_SENSE"])}, changed),
            # An earlier state of the branch wrote such results: a list of names, and an md5 file without a line for it.
            "a list of names without an md5 sum": ({SAMPLES: f"{PAIRED}\n", md5_file: without_the_list}, no_sum),
            "a whole list without an md5 sum": ({md5_file: without_the_list}, no_sum),
            "no md5 file": ({md5_file: None}, no_sum), "an empty md5 file": ({md5_file: ""}, no_sum),
            "an md5 file that is cut short": ({md5_file: whole[md5_file][:-30]}, no_sum),
        }
        for case, (changes, reason) in cases.items():
            for lost in (MARKER, REPORT):
                with CramWorkflowCopy() as copy:
                    copy.finish_with_cram(group, "paired", samples=held)
                    for name, content in {**changes, lost: None}.items():
                        os.remove(copy.path(folder, name)) if content is None else copy.put(f"{folder}/{name}", content)
                    listed = held if "whole" in case or "md5 file" in case else [PAIRED]
                    settings = {"sheet": copy.write_sheet({sample: group for sample in listed})}
                    try:
                        check_not_replaced(copy, group, [f"{reason}, so the workflow cannot tell which samples {folder}/{group}.cram holds."], **settings)
                        check_copy_scheduled(copy.dry_run(results="new_results", **settings))
                        copy.move_aside(folder)
                        check_copy_scheduled(copy.dry_run(**settings))
                    except AssertionError as error:
                        raise AssertionError(f"{group}, {case}, without {lost}: {error}") from None


def test_a_shorter_list_of_samples_does_not_let_a_run_with_a_new_setting_replace_the_cram_file():
    held = [PAIRED, PAIRED_2]
    for group in ("GROUP", PAIRED):
        for write_cram in (True, False):
            with CramWorkflowCopy() as copy:
                copy.finish_with_cram(group, "paired", samples=held)
                copy.finish_project()
                copy.keep_processing(group, [PAIRED], strand=True)
                copy.keep_cram(group, samples=[PAIRED])
                copy.put(f"results/{group}/{SAMPLES}", sample_list([PAIRED]))
                before = copy.snapshot("results")
                settings = {"sheet": copy.write_sheet({PAIRED: group}), "strand_check": True, "write_cram": write_cram, "cleanup": True}
                run = copy.snakemake(**settings)
                assert run.code == 1 and f"results/{group}/{SAMPLES} does not have the md5 sum" in run.errors, run.tail()
                assert copy.snapshot("results") == before, f"The stopped run changed the results. {run.tail()}"
                for path in files_to_move(run) if write_cram else [f"results/{group}"]:
                    copy.move_aside(path)
                run = copy.snakemake(**settings)
                assert run.code == 0 and run.jobs.get("copy_results") == 1, f"The way out does not work. {run.tail()}"


def change_sums(copy, sheet, change):
    """Write the sample sheet again. change gets the row of each sample as a list of columns and returns the new list."""
    header, *rows = copy.read(sheet).splitlines()
    copy.put(sheet, "\n".join([header, *(",".join(change(row.split(","))) for row in rows)]) + "\n")
    os.utime(copy.path(sheet), (copy.start, copy.start))


# The columns of a sample sheet with the md5 sums of the first and of the second read file
SUM_1, SUM_2 = 5, 6


def replace_column(column, value, sample=None):
    return lambda row: [*row[:column], value, *row[column + 1:]] if sample in (None, row[0]) else row


def test_a_cram_file_of_other_reads_under_the_same_sample_names_is_not_replaced():
    held = [PAIRED, PAIRED_2]
    changes = {
        "other first reads": (replace_column(SUM_1, "0" * 32, PAIRED_2), [PAIRED_2]),
        "other second reads": (replace_column(SUM_2, "0" * 32, PAIRED), [PAIRED]),
        "the two files exchanged": (lambda row: [*row[:SUM_1], row[SUM_2], row[SUM_1], *row[SUM_2 + 1:]], held),
        "other first reads and no sum for the second": (lambda row: [*row[:SUM_1], "0" * 32, "", *row[SUM_2 + 1:]], held),
    }
    for group in ("GROUP", PAIRED):
        for case, (change, named) in changes.items():
            for write_cram in (True, False):
                with CramWorkflowCopy() as copy:
                    copy.finish_with_cram(group, "paired", samples=held)
                    os.remove(copy.path("results", group, REPORT))
                    os.remove(copy.path("results", group, f"{group}_all.bw"))
                    sheet = copy.write_sheet({sample: group for sample in held})
                    change_sums(copy, sheet, change)
                    sentence = (f"results/{group}/{group}.cram holds other reads of {', '.join(named)} than the sample sheet lists. The md5 sums of the "
                                f"reads in results/{group}/{SAMPLES} and in the sample sheet differ.")
                    try:
                        check_not_replaced(copy, group, [sentence], sheet=sheet, write_cram=write_cram)
                        check_copy_scheduled(copy.dry_run(sheet=sheet, write_cram=write_cram, results="new_results"))
                        copy.move_aside(f"results/{group}")
                        check_copy_scheduled(copy.dry_run(sheet=sheet, write_cram=write_cram))
                    except AssertionError as error:
                        raise AssertionError(f"{group}, {case}, write_cram {write_cram}: {error}") from None


def test_a_sample_whose_read_type_changed_does_not_replace_its_cram_file():
    with CramWorkflowCopy() as copy:
        copy.finish_with_cram(PAIRED, "paired")
        os.remove(copy.path("results", PAIRED, MARKER))
        sheet = copy.write_sheet({PAIRED: ""})
        change_sums(copy, sheet, replace_column(1, "single"))
        check_not_replaced(copy, PAIRED, [f"holds other reads of {PAIRED} than the sample sheet lists"], sheet=sheet)


def test_without_md5_sums_in_the_sheet_the_names_decide_at_the_start_and_a_list_without_sums_stops():
    held = [PAIRED, PAIRED_2]
    whole = sample_list(held)
    first, second = whole.splitlines(True)
    no_sums = f"{PAIRED}\t-\t-\n{PAIRED_2}\t-\t-\n"
    # {case: (list in the results, change of the sheet, samples without a sum in the sheet, samples without a sum in the list)}
    cases = {
        "sums in both": (whole, lambda row: row, [], []),
        "sums in capital letters": (whole, lambda row: [*row[:SUM_1], row[SUM_1].upper(), f" {row[SUM_2]} ", *row[SUM_2 + 1:]], [], []),
        "no sums in the sheet": (whole, lambda row: [*row[:SUM_1], "", "", *row[SUM_2 + 1:]], held, []),
        "one sum less in the sheet": (whole, replace_column(SUM_2, "", PAIRED_2), [PAIRED_2], []),
        "no sums in the list": (no_sums, lambda row: row, [], held),
        "one line without sums in the list": (f"{first}{PAIRED_2}\t-\t-\n", lambda row: row, [], [PAIRED_2]),
        "no sums at all": (no_sums, lambda row: [*row[:SUM_1], "", "", *row[SUM_2 + 1:]], [], held),
    }
    for case, (content, change, not_in_sheet, not_in_list) in cases.items():
        with CramWorkflowCopy() as copy:
            files = copy.finish_with_cram("GROUP", "paired", samples=held)
            os.remove(copy.path("results/GROUP", MARKER))
            md5_file = files["GROUP.cram.md5"].replace(md5(whole), md5(content))
            copy.put(f"results/GROUP/{SAMPLES}", content)
            copy.put("results/GROUP/GROUP.cram.md5", md5_file)
            sheet = copy.write_sheet({sample: "GROUP" for sample in held})
            change_sums(copy, sheet, change)
            if not_in_list:
                problem = (f"results/GROUP/{SAMPLES} has no md5 sum of the reads of {', '.join(not_in_list)}, so the workflow cannot tell which reads "
                           "results/GROUP/GROUP.cram holds.")
                check_not_replaced(copy, "GROUP", [problem], sheet=sheet)
                continue
            missing = f"The sample sheet has no md5 sum of the reads of {', '.join(not_in_sheet)}."
            note = (f"Note: {missing} The copy to the results replaces results/GROUP/GROUP.cram only when the md5 sums of the read files are those in "
                    f"results/GROUP/{SAMPLES}.")
            for target in ((), (f"results/GROUP/{MARKER}",)):
                run = copy.dry_run(*target, sheet=sheet)
                check_copy_scheduled(run)
                found = [line for line in run.text.splitlines() if line.startswith("Note:")]
                assert found == ([note] if not_in_sheet else []), f"{case}: {found}"
            # With write_cram off the message offers to turn it on, and says the same about the reads.
            os.remove(copy.path("results/GROUP/GROUP_all.bw"))
            run = copy.dry_run(sheet=sheet, write_cram=False)
            told = (f"{missing} The run stops at the copy to the results when the read files have other md5 sums than the list next to the CRAM file."
                    if not_in_sheet else "The sample sheet lists the same md5 sums of the reads.")
            assert run.code == 1 and f"{TURN_ON} {told}" in run.errors, f"{case}: {run.tail()}"


def test_after_a_kill_during_the_copy_the_same_reads_replace_the_cram_file_and_other_reads_do_not():
    held = [PAIRED, PAIRED_2]
    names = [SAMPLES, "GROUP.cram.md5", "GROUP.cram", "GROUP.cram.crai", REPORT]
    for name in names:
        with CramWorkflowCopy() as copy:
            copy.finish_with_cram("GROUP", "paired", samples=held)
            copy.keep_processing("GROUP", held)
            copy.keep_cram("GROUP", samples=held)
            sheet = copy.write_sheet({sample: "GROUP" for sample in held})
            kill = f'mv() {{ if [[ "$*" == *.part/{name}\\ * ]]; then echo > killed.txt; kill -9 $PPID $$; fi; command mv "$@"; }}'
            copy.snakemake("-f", f"results/GROUP/{MARKER}", sheet=sheet, cleanup=True, hook=("Copying results for", kill))
            assert copy.exists("killed.txt") and not copy.exists(f"results/GROUP/{REPORT}")
            copy.snakemake("--unlock", sheet=sheet)
            two = copy.write_sheet({sample: "GROUP" for sample in held}, "other_reads.csv")
            change_sums(copy, two, replace_column(SUM_1, "0" * 32))
            one = copy.write_sheet({PAIRED: "GROUP"}, "one.csv")
            for other, sentence in ((two, "holds other reads of"), (one, "The sample sheet lists")):
                run = copy.dry_run(sheet=other, results="results", processing="new_processing")
                assert run.code == 1 and sentence in run.errors, f"After a kill before {name}: {run.tail()}"
            again = copy.snakemake("--rerun-incomplete", sheet=sheet, cleanup=True)
            assert again.code == 0, f"After a kill before {name}: {again.tail()}"
            new = cram_files("GROUP", "new", held)
            assert copy.result_files("GROUP", new) == new, f"After a kill before {name} the files do not fit."


def test_after_a_kill_between_the_list_and_its_md5_file_a_list_in_another_order_keeps_the_old_cram_file():
    # The list of an earlier version follows the sheet, and the new one follows the names. The samples and reads are the same.
    held = [PAIRED, PAIRED_2]
    with CramWorkflowCopy() as copy:
        old = copy.finish_with_cram("GROUP", "paired", samples=held)
        copy.keep_processing("GROUP", held)
        copy.keep_cram("GROUP", samples=held[::-1])
        sheet = copy.write_sheet({sample: "GROUP" for sample in held})
        kill = 'mv() { if [[ "$*" == *.part/GROUP.cram.md5\\ * ]]; then echo > killed.txt; kill -9 $PPID $$; fi; command mv "$@"; }'
        copy.snakemake("-f", f"results/GROUP/{MARKER}", sheet=sheet, cleanup=True, hook=("Copying results for", kill))
        assert copy.exists("killed.txt"), "The copy was not killed."
        check_not_replaced(copy, "GROUP", [f"results/GROUP/{SAMPLES} does not have the md5 sum that results/GROUP/GROUP.cram.md5 records"], sheet=sheet, cleanup=True)
        assert copy.read("results/GROUP/GROUP.cram") == old["GROUP.cram"], "The CRAM file was replaced."
        assert len(copy.bam_files("GROUP", *held)) == 4, copy.bam_files("GROUP", *held)
        copy.move_aside("results/GROUP")
        copy.snakemake("--unlock", sheet=sheet)
        again = copy.snakemake("--rerun-incomplete", sheet=sheet, cleanup=True)
        assert again.code == 0 and copy.read("results/GROUP/GROUP.cram") == "new cram\n", again.tail()


def test_an_old_bam_file_in_the_results_that_this_run_does_not_replace_gets_one_line():
    def notes(run):
        assert run.code == 0, run.tail()
        return [line for line in run.text.splitlines() if line.startswith("Note:")]

    line = "Note: {0} is from an earlier run. This run does not replace it, because copy_bam is false."
    for tag, name in ((TAG, f"{TAG}.picard.bam"), ("STRAND_NANOPORE_SENSE", "STRAND_NANOPORE_SENSE.bam")):
        with CramWorkflowCopy() as copy:
            old = copy.put(f"results/{tag}/{name}", "old\n")
            expected = [line.format(f"results/{tag}/{name}")]
            for write_cram in (True, False):
                assert notes(copy.dry_run(selected=tag, write_cram=write_cram)) == expected, f"{tag}, write_cram {write_cram}"
                assert notes(copy.dry_run(f"results/{tag}/{MARKER}", selected=tag, write_cram=write_cram)) == expected, f"{tag}, write_cram {write_cram}"
                assert notes(copy.dry_run(selected=tag, write_cram=write_cram, more_config={"copy_bam": True})) == [], "The run writes the BAM file."
                assert notes(copy.dry_run(selected=tag, write_cram=write_cram, results="new_results")) == [], "The new results hold no BAM file."
            # A finished run tag is skipped, so nothing new comes next to its BAM file.
            copy.finish_with_cram(tag, "single")
            assert notes(copy.dry_run(selected=tag)) == [], "The workflow skips the run tag."
            assert copy.read(f"results/{tag}/{name}") == "old\n", old


def test_a_run_with_write_cram_off_does_not_put_new_results_next_to_a_cram_file():
    settings = {"selected": TAG, "strand_check": True}
    for way in ("a new results_dir", "the folder moved aside", "a new name in results_dir", "write_cram on"):
        with CramWorkflowCopy() as copy:
            copy.finish_with_cram(TAG)
            copy.finish_project()
            copy.keep_processing(TAG, [TAG], strand=True)
            copy.keep_cram(TAG)
            old = copy.snapshot(RESULTS)
            sentence = f"write_cram is false, so the new results would be next to {RESULTS}/{CRAM} of an earlier run."
            check_not_replaced(copy, TAG, [sentence], ways=(NEW_RESULTS, MOVE_FOLDERS, TURN_ON), write_cram=False, **settings)
            if way == "a new results_dir":
                run = copy.snakemake(write_cram=False, results="new_results", **settings)
                assert copy.snapshot(RESULTS) == old, "The run changed the old results."
            elif way == "the folder moved aside":
                copy.move_aside(RESULTS)
                run = copy.snakemake(write_cram=False, **settings)
                assert not copy.exists(f"{RESULTS}/{CRAM}")
            elif way == "a new name in results_dir":
                os.rename(copy.path(RESULTS), copy.path(f"{RESULTS}.previous"))
                run = copy.snakemake(write_cram=False, cleanup=True, **settings)
                moved = {path.replace(f"{TAG}.previous", TAG): value for path, value in copy.snapshot(f"{RESULTS}.previous").items()}
                assert moved == old and not copy.exists(f"{RESULTS}/{CRAM}"), f"The run changed the old results. {run.tail()}"
            else:
                run = copy.snakemake(**settings)
                assert copy.result_files(TAG, NAMES) == cram_files(TAG, "new"), "The CRAM file was not replaced."
            assert run.code == 0 and run.jobs.get("copy_results") == 1, f"{way}: {run.tail()}"


def test_finished_results_with_a_cram_file_do_not_stop_a_run_with_write_cram_off():
    with CramWorkflowCopy() as copy:
        copy.finish_with_cram(TAG)
        copy.finish_project()
        check_skipped(dry_run(copy, write_cram=False))
        run = copy.dry_run(selected=f"{TAG},{PAIRED}", write_cram=False)
        check_copy_scheduled(run)


def test_a_target_name_does_not_replace_a_cram_file_of_other_samples():
    with CramWorkflowCopy() as copy:
        copy.finish_with_cram("GROUP", "paired", samples=[PAIRED, PAIRED_2])
        copy.keep_processing("GROUP", [PAIRED])
        copy.keep_cram("GROUP", samples=[PAIRED])
        sheet = copy.write_sheet({PAIRED: "GROUP"})
        for name in (MARKER, REPORT):
            ways = (NEW_RESULTS + " Begin the target name with the new results_dir.", MOVE_FOLDERS)
            check_not_replaced(copy, "GROUP", ["The sample sheet lists"], "-f", f"results/GROUP/{name}", ways=ways, sheet=sheet, cleanup=True)
        assert len(copy.bam_files("GROUP", PAIRED)) == 3, copy.bam_files("GROUP", PAIRED)
        run = copy.snakemake(f"new_results/GROUP/{MARKER}", sheet=sheet, results="new_results")
        assert run.code == 0 and copy.read(f"new_results/GROUP/{SAMPLES}") == sample_list([PAIRED]), run.tail()
        copy.move_aside("results/GROUP")
        check_copy_scheduled(copy.dry_run(f"results/GROUP/{MARKER}", sheet=sheet))


def test_a_finished_group_whose_sheet_lists_other_samples_is_skipped_with_one_line_that_names_the_difference():
    def lines(run):
        return [line for line in run.text.splitlines() if line.startswith("Note:")]

    def finish_without_cram(copy, group, held):
        copy.finish(group, sample_marker=False)
        named = f"Run tag group containing samples: {' '.join(held)}\n" if group != held[0] else ""
        copy.put(f"results/{group}/{MARKER}", f"Results copied successfully for {group}\n{named}")

    held = [PAIRED, PAIRED_2]
    # (name of the group, with a CRAM file, samples in the sheet, the line is expected)
    for group, cram, listed, expected in (
            ("GROUP", True, [PAIRED], True), ("GROUP", True, [PAIRED_2, PAIRED], False), (PAIRED, True, [PAIRED], True),
            ("GROUP", False, [PAIRED], True), ("GROUP", False, [PAIRED_2, PAIRED], False),
            # Without a CRAM file no file names the members of a group with the name of its first member.
            (PAIRED, False, [PAIRED], False)):
        for write_cram in (True, False) if cram else (False,):
            with CramWorkflowCopy() as copy:
                if cram:
                    copy.finish_with_cram(group, "paired", samples=held)
                else:
                    finish_without_cram(copy, group, held)
                run = copy.dry_run(sheet=copy.write_sheet({sample: group for sample in listed}), write_cram=write_cram)
                check_skipped(run)
                line = (f"Note: The finished results of {group} hold the samples {', '.join(held)}. The sample sheet lists {', '.join(listed)}. "
                        f"The workflow skips {group}.")
                assert lines(run) == ([line] if expected else []), f"Expected {expected}: '{line}'. Found {lines(run)}."


def test_a_finished_sample_whose_sheet_lists_other_reads_is_skipped_with_one_line_that_names_it():
    held = [PAIRED, PAIRED_2]
    # {case: (md5 sums in the sheet, samples whose reads differ)}
    for case, (reads, differ) in {"other sums": ("a", held), "the same sums": (None, []), "no sums in the sheet": ("", [])}.items():
        for write_cram in (True, False):
            with CramWorkflowCopy() as copy:
                copy.finish_with_cram("GROUP", "paired", samples=held)
                tags = {sample: "GROUP" for sample in held}
                sheet = copy.write_sheet(tags) if reads is None else copy.write_sheet_of_other_reads(tags, reads)
                run = copy.dry_run(sheet=sheet, write_cram=write_cram)
                check_skipped(run)
                line = (f"Note: The finished results of GROUP hold other reads of {', '.join(held)} than the sample sheet lists. The md5 sums differ. "
                        "The workflow skips GROUP.")
                found = [text for text in run.text.splitlines() if text.startswith("Note:")]
                assert found == ([line] if differ else []), f"{case}, write_cram {write_cram}: {found}"


def test_a_fasta_file_that_the_cleanup_removes_stops_the_start_before_a_file_is_written():
    genome = "tests/test_strand/genome/strand_genome.fa"
    # {case: (configured path, {link: its target}, place of the FASTA file, removed folder that the message names)}
    cases = {
        "in the reference folder": ("processing/reference/strand_genome.fa", {}, "processing/reference/strand_genome.fa", "processing/reference"),
        "in the folder of a run tag": (f"processing/{TAG}/genome.fa", {}, f"processing/{TAG}/genome.fa", f"processing/{TAG}"),
        "in the folder of a member": (f"processing/{PAIRED_2}/sub/genome.fa", {}, f"processing/{PAIRED_2}/sub/genome.fa", f"processing/{PAIRED_2}"),
        "in the merged folder": ("processing/merged/GROUP/genome.fa", {}, "processing/merged/GROUP/genome.fa", "processing/merged/GROUP"),
        "a path with two dots": (f"processing/other/../{TAG}/genome.fa", {}, f"processing/{TAG}/genome.fa", f"processing/{TAG}"),
        "a link from outside": ("refs/genome.fa", {"refs/genome.fa": "../processing/reference/g.fa"}, "processing/reference/g.fa", "processing/reference"),
        "a linked folder": ("refs/genome.fa", {"refs": "processing/reference"}, "processing/reference/genome.fa", "processing/reference"),
        "a link to a link that the cleanup removes": ("genome.fa", {"genome.fa": f"processing/{TAG}/link.fa", f"processing/{TAG}/link.fa": "../../refs/g.fa"},
                                                      "refs/g.fa", f"processing/{TAG}"),
        "a link inside, the file outside": ("processing/reference/genome.fa", {"processing/reference/genome.fa": "../../refs/g.fa"}, "refs/g.fa",
                                            "processing/reference"),
        "a linked processing folder": ("disk/reference/genome.fa", {"processing": "disk"}, "disk/reference/genome.fa", "processing/reference"),
        # The two dots stand for the folder above the target of the link, which is processing/reference.
        "two dots after a link, and the file": ("refs/../genome.fa", {"refs": "processing/reference/sub"}, "processing/reference/genome.fa", "processing/reference"),
        "two dots after a link, then a link that the cleanup removes": (
            "refs/../genome.fa", {"refs": "processing/reference/sub", "processing/reference/genome.fa": "../../store/g.fa"}, "store/g.fa", "processing/reference"),
    }
    sheet_tags = {TAG: "", PAIRED: "GROUP", PAIRED_2: "GROUP"}
    for case, (configured, links, place, folder) in cases.items():
        with CramWorkflowCopy() as copy:
            sheet = copy.write_sheet(sheet_tags)
            os.makedirs(copy.path("processing/other"), exist_ok=True) if "dots" in case else None
            text = copy.read(genome)
            for link, target in links.items():
                os.makedirs(os.path.dirname(copy.path(link)), exist_ok=True)
                os.makedirs(copy.path(target), exist_ok=True) if link in ("refs", "processing") else None
                os.symlink(target, copy.path(link))
            copy.put(place, text)
            before = copy.snapshot(".")
            settings = {"sheet": sheet, "more_config": {"reference_fasta": configured}}
            for targets in ((), (f"results/{TAG}/{MARKER}",)):
                run = copy.snakemake(*targets, cleanup=True, **settings)
                assert run.code == 1, f"{case}: the run did not stop. {run.tail()}"
                real = os.path.realpath(copy.path(configured))
                for sentence in (f"ERROR: The cleanup would remove the FASTA file {configured}, and samtools needs it to read the CRAM files.",
                                 f"  It lies in {folder}, which cleanup_processing removes.", f"  The path leads to {real}.",
                                 "  - Move the FASTA file out of these folders and set reference_fasta to its new path.",
                                 "  - Set cleanup_processing to false."):
                    assert sentence in run.errors, f"{case}: the message does not say '{sentence}'. {run.tail()}"
            after = {path: value for path, value in copy.snapshot(".").items() if not path.startswith(".snakemake")}
            assert after == {path: value for path, value in before.items() if not path.startswith(".snakemake")}, f"{case}: the stopped run changed a file."
            # The two ways out
            assert copy.dry_run(cleanup=False, **settings).code == 0, case
            copy.put("moved/genome.fa", text)
            assert copy.dry_run(cleanup=True, sheet=sheet, more_config={"reference_fasta": "moved/genome.fa"}).code == 0, case


def test_a_fasta_file_that_the_cleanup_leaves_does_not_stop_the_start():
    genome = "tests/test_strand/genome/strand_genome.fa"
    # The two dots stand for the folder above the target of the link, so this path does not lead into processing/reference.
    with CramWorkflowCopy() as copy:
        os.makedirs(copy.path("outside/sub"))
        os.makedirs(copy.path("processing"))
        os.symlink("../outside/sub", copy.path("processing/link"))
        copy.put("outside/reference/genome.fa", copy.read(genome))
        check_copy_scheduled(dry_run(copy, cleanup=True, more_config={"reference_fasta": "processing/link/../reference/genome.fa"}))
    for place, write_cram in ((genome, True), ("processing/genome.fa", True), (f"processing/{TAG}_2/genome.fa", True), ("processing/merged/genome.fa", True),
                              ("results/genome.fa", True), (f"processing/{TAG}/genome.fa", False)):
        with CramWorkflowCopy() as copy:
            copy.put(place, copy.read(genome))
            run = copy.dry_run(selected=TAG, cleanup=True, write_cram=write_cram, more_config={"reference_fasta": place})
            assert run.code == 0 and run.jobs.get("copy_results") == 1, f"{place}: {run.tail()}"


def test_the_cleanup_does_not_remove_the_index_that_samtools_needs_to_read_the_cram_files():
    source, kept = "tests/test_strand/genome/strand_genome.fa", "processing/reference/indexes/genome.fai"
    # {case: (reference_fasta, target of the link refs/genome.fa.fai from its folder, folder that the message names or None)}
    cases = {
        "in the reference folder": ("refs/genome.fa", f"../{kept}", "processing/reference"),
        "in the folder of the run tag": ("refs/genome.fa", f"../processing/{TAG}/genome.fai", f"processing/{TAG}"),
        "a link to a link that the cleanup removes": ("refs/genome.fa", "../processing/reference/link.fai", "processing/reference"),
        "a path with two dots": ("refs/sub/../genome.fa", f"../{kept}", "processing/reference"),
        "outside": ("refs/genome.fa", "../outside/genome.fai", None),
        "in a folder of the processing folder that stays": ("refs/genome.fa", "../processing/other/genome.fai", None),
    }
    # The run copies the kept CRAM file, writes a new one, or finds a CRAM file of an earlier run and writes none.
    for way in ("copy", "write", "earlier"):
        for case, (configured, target, folder) in cases.items():
            with CramWorkflowCopy() as copy:
                label = f"{case}, {way}"
                run_tag = PAIRED if way == "earlier" else TAG
                if case == "in the folder of the run tag":
                    target = target.replace(TAG, run_tag)
                    folder = f"processing/{run_tag}"
                copy.keep_processing(run_tag, [run_tag])
                if way != "write":
                    copy.keep_cram(run_tag)
                if way == "earlier":
                    copy.finish_with_cram(TAG)
                text = copy.read(source)
                copy.put("refs/genome.fa", text)
                os.makedirs(copy.path("refs/sub"))
                shutil.copy2(copy.path(source), copy.path("processing/reference/genome.fa"))
                for file in ("refs/genome.fa", "processing/reference/genome.fa"):
                    os.utime(copy.path(file), (copy.start, copy.start))
                place = os.path.normpath(os.path.join("refs", target))
                if case == "a link to a link that the cleanup removes":
                    place = "store/genome.fai"
                    os.symlink("../../store/genome.fai", copy.path("processing/reference/link.fai"))
                index = index_of(text)
                copy.put(place, index)
                os.symlink(target, copy.path("refs/genome.fa.fai"))
                settings = {"selected": run_tag, "sheet": copy.write_sheet({TAG: "", PAIRED: ""}), "write_cram": way != "earlier",
                            "more_config": {"reference_fasta": configured}}
                bam_files = copy.bam_files(run_tag)
                if way == "write":
                    # Without samtools the rule write_cram cannot run, so only the start is tested.
                    started = copy.dry_run(cleanup=True, **settings)
                else:
                    started = copy.snakemake(cleanup=True, **settings)
                path = os.path.join(os.path.realpath(copy.folder), "refs/genome.fa.fai")
                assert os.path.exists(path) and copy.read("refs/genome.fa.fai") == index, f"{label}: the cleanup removed the index. {started.tail()}"
                if not folder:
                    assert started.code == 0 and (way == "write" or not copy.bam_files(run_tag)), f"{label}: {started.tail()}"
                    continue
                assert started.code == 1 and copy.bam_files(run_tag) == bam_files, f"{label}: the run did not stop at the start. {started.tail()}"
                real = os.path.realpath(path)
                for sentence in (f"ERROR: The cleanup would remove the index {path} of the FASTA file, and samtools needs it to read the CRAM files.",
                                 f"  This link leads to {real}. The path needs {folder}, which cleanup_processing removes.",
                                 f"  - Remove the link {path} and copy {real} to its place.",
                                 "  - Set cleanup_processing to false."):
                    assert sentence in started.errors.splitlines(), f"{label}: the message does not say '{sentence}'. {started.tail()}"
                # The two ways out
                assert copy.dry_run(cleanup=False, **settings).code == 0, label
                os.remove(path)
                shutil.copy(real, path)
                if way == "write":
                    assert copy.dry_run(cleanup=True, **settings).code == 0, label
                    continue
                done = copy.snakemake(cleanup=True, **settings)
                assert done.code == 0 and not copy.bam_files(run_tag) and copy.read("refs/genome.fa.fai") == index, f"{label}: {done.tail()}"


def test_the_index_of_a_fasta_file_behind_a_link_and_two_dots_is_not_written_into_a_folder_that_the_cleanup_removes():
    genome = "strand_genome.fa"
    configured = f"processing/link/../reference/{genome}"  # outside/reference/strand_genome.fa
    with CramWorkflowCopy() as copy:
        copy.keep_processing(TAG, [TAG])
        copy.keep_cram(TAG)
        os.makedirs(copy.path("outside/sub"))
        os.makedirs(copy.path("outside/reference"))
        os.symlink("../outside/sub", copy.path("processing/link"))
        os.rename(copy.path("processing/reference", genome), copy.path("outside/reference", genome))
        # Without a look at the link the path is processing/reference/strand_genome.fa, and that is a link to the same file.
        link = copy.path("processing/reference", genome)
        os.symlink(f"../../outside/reference/{genome}", link)
        # Snakemake can take a link that is newer than the placeholder files for a new input. It then aligns the reads again.
        os.utime(link, ns=(os.stat(link).st_atime_ns, os.stat(link).st_mtime_ns), follow_symlinks=False)
        done = copy.snakemake(selected=TAG, cleanup=True, more_config={"reference_fasta": configured})
        assert done.jobs.get("copy_results") == 1 and not [rule for rule in done.jobs if "align" in rule], f"The run does not only copy the kept files. {done.tail()}"
        assert done.code == 0 and not copy.bam_files(TAG) and not copy.exists("processing/reference"), done.tail()
        assert copy.exists(f"outside/reference/{genome}.fai"), f"The index is not next to the FASTA file. {done.tail()}"


def test_a_path_is_shortened_only_where_two_dots_do_not_follow_a_link():
    sys.path.insert(0, os.path.join(REPOSITORY, "rules"))
    from sample_utils import shorten_path

    with CramWorkflowCopy() as copy:
        folder = os.path.realpath(copy.root)
        os.makedirs(f"{folder}/a/b")
        os.symlink("a/b", f"{folder}/link")
        for path in ("a/b/g.fa", "a/./b//g.fa", "a/../a/b/../g.fa", "../x.fa", "a/b/../../../x.fa", "link/g.fa", "../../../../../../../../../../../../../../g.fa"):
            assert shorten_path(f"{folder}/{path}") == os.path.abspath(f"{folder}/{path}"), path
        for path, short in (("link/../g.fa", "link/../g.fa"), ("a/../link/../b/../g.fa", "link/../g.fa"), ("link/../../g.fa", "link/../../g.fa"),
                            ("a/b/../../link/.././g.fa", "link/../g.fa")):
            assert shorten_path(f"{folder}/{path}") == f"{folder}/{short}", path
            assert os.path.realpath(f"{folder}/{path}") == os.path.realpath(f"{folder}/{short}"), path


def test_a_run_without_write_cram_does_not_remove_what_the_cram_files_of_an_earlier_run_need():
    genome = "tests/test_strand/genome/strand_genome.fa"
    # The earlier run finished the sample TAG. This run adds a sample, and its sheet lists TAG or not.
    for listed in ({TAG: "", PAIRED: ""}, {PAIRED: ""}):
        for fasta, results in (("processing/reference/strand_genome.fa", "results"), (genome, "processing/reference/results")):
            with CramWorkflowCopy() as copy:
                copy.keep_processing(PAIRED, [PAIRED])
                copy.finish_with_cram(TAG, results=results)
                settings = {"sheet": copy.write_sheet(listed), "results": results, "write_cram": False, "more_config": {"reference_fasta": fasta}}
                before = copy.snapshot(results), copy.read("processing/reference/strand_genome.fa")
                stopped = copy.snakemake(cleanup=True, **settings)
                assert copy.exists("processing/reference/strand_genome.fa") and copy.snapshot(results) == before[0], f"The cleanup ran. {stopped.tail()}"
                removed = f"the FASTA file {fasta}" if results == "results" else f"the results in {results}"
                assert stopped.code == 1 and f"ERROR: The cleanup would remove {removed}, and " in stopped.errors, stopped.tail()
                assert copy.dry_run(cleanup=False, **settings).code == 0, fasta
                # Without a CRAM file in the results the workflow does not stop.
                copy.move_aside(f"{results}/{TAG}/{TAG}.cram")
                assert copy.dry_run(cleanup=True, **settings).code == 0, fasta


def test_results_that_the_cleanup_removes_stop_the_start_before_a_file_is_written():
    # {case: (results_dir, {link: its target}, removed folder, results that the message names, their place)}
    cases = {
        "in the reference folder": ("processing/reference/results", {}, "processing/reference", "", "processing/reference/results"),
        "the folder of a run tag": (f"processing/{TAG}", {}, f"processing/{TAG}", "", f"processing/{TAG}"),
        "in the folder of a member": (f"processing/{PAIRED_2}/results", {}, f"processing/{PAIRED_2}", "", f"processing/{PAIRED_2}/results"),
        "in the merged folder": ("processing/merged/GROUP/results", {}, "processing/merged/GROUP", "", "processing/merged/GROUP/results"),
        "a link": ("results", {"results": "processing/reference/results"}, "processing/reference", "", "processing/reference/results"),
        "a linked processing folder": ("disk/reference/results", {"processing": "disk"}, "processing/reference", "", "disk/reference/results"),
        "two dots after a link": ("link/../results", {"link": "processing/reference/sub"}, "processing/reference", "", "processing/reference/results"),
        "the results of one run tag": ("results", {f"results/{TAG}": "../processing/reference/kept"}, "processing/reference", f"/{TAG}", "processing/reference/kept"),
        "results next to the processing files": ("processing/merged", {}, "processing/merged/GROUP", "/GROUP", "processing/merged/GROUP"),
    }
    sheet_tags = {TAG: "", PAIRED: "GROUP", PAIRED_2: "GROUP"}
    for case, (results, links, folder, named, place) in cases.items():
        # The workflow cannot make a folder through a link that leads nowhere, so the links lead to folders that exist.
        for exists in (True,) if links else (True, False):
            with CramWorkflowCopy() as copy:
                sheet = copy.write_sheet(sheet_tags)
                for link, target in links.items():
                    os.makedirs(os.path.dirname(copy.path(link)), exist_ok=True)
                    os.makedirs(os.path.join(os.path.dirname(copy.path(link)), target), exist_ok=True)
                    os.symlink(target, copy.path(link))
                if exists:
                    copy.put(f"{place}/{'' if named else TAG + '/'}old.cram", "old")
                before = copy.snapshot(".")
                targets = ((), (f"{results}/{TAG}/{MARKER}",))
                for target in targets:
                    run = copy.snakemake(*target, sheet=sheet, results=results, cleanup=True)
                    assert run.code == 1, f"{case}, exists {exists}: the run did not stop. {run.tail()}"
                    real = os.path.realpath(copy.path(results + named))
                    way = f"Move these folders to a place that the cleanup leaves: {real}. Then use" if exists else "Use"
                    # processing/merged holds the folders of both run tags.
                    lost = f"{results}/{TAG}, {results}/GROUP" if case == "results next to the processing files" else f"{results}{named}"
                    for sentence in (f"ERROR: The cleanup would remove the results in {lost}, and with them the CRAM files.",
                                     f"  {results}{named} leads to {real}. This path needs {folder}, which cleanup_processing removes.",
                                     f"  - {way} a results_dir that does not lead into a folder that the cleanup removes.",
                                     "  - Set cleanup_processing to false."):
                        assert sentence in run.errors, f"{case}, exists {exists}: the message does not say '{sentence}'. {run.tail()}"
                after = {path: value for path, value in copy.snapshot(".").items() if not path.startswith(".snakemake")}
                assert after == {path: value for path, value in before.items() if not path.startswith(".snakemake")}, f"{case}: the stopped run changed a file."
                # The two ways out
                assert copy.dry_run(sheet=sheet, results=results, cleanup=False).code == 0, case
                if exists:
                    os.rename(real, copy.path("moved"))
                assert copy.dry_run(sheet=sheet, results="moved", cleanup=True).code == 0, case


def test_results_that_the_cleanup_leaves_do_not_stop_the_start():
    # {case: (results_dir, {link: its target}, write_cram)}
    cases = {
        "in the processing folder": ("processing/results", {}, True),
        "a folder with a similar name": (f"processing/{TAG}_2", {}, True),
        "a link to a folder outside": ("results", {"results": "disk/results"}, True),
        "the results of one run tag outside": ("results", {f"results/{TAG}": "../disk/kept"}, True),
        "without CRAM files": ("processing/reference/results", {}, False),
    }
    for case, (results, links, write_cram) in cases.items():
        with CramWorkflowCopy() as copy:
            for link, target in links.items():
                os.makedirs(os.path.dirname(copy.path(link)), exist_ok=True)
                os.makedirs(os.path.join(os.path.dirname(copy.path(link)), target))
                os.symlink(target, copy.path(link))
            run = dry_run(copy, results=results, cleanup=True, write_cram=write_cram)
            assert run.code == 0 and run.jobs.get("copy_results") == 1, f"{case}: {run.tail()}"


def check_that_the_cleanup_keeps(copy, label, lost, files, settings, loss="the CRAM files", folder="processing/reference"):
    """Check that a run with cleanup stops at the start because of a link, and that each way out of the message works.

    lost is the link that the message names. folder is the folder that the cleanup removes. files is {path: content} of the files that must stay.
    """
    def found():
        return {path: copy.read(path) if os.path.exists(copy.path(path)) else None for path in files}

    before = copy.snapshot("processing")
    stopped = copy.snakemake(cleanup=True, **settings)
    assert found() == files, f"{label}: the cleanup removed a file that must stay. {stopped.tail()}"
    assert stopped.code == 1 and copy.snapshot("processing") == before, f"{label}: the run did not stop at the start. {stopped.tail()}"
    real = os.path.realpath(copy.path(lost))
    kind = "folders" if os.path.isdir(real) else "files and folders"
    for sentence in (f"ERROR: The cleanup would remove the results in {lost}, and with them {loss}.",
                     f"  {lost} leads to {real}. This path needs {folder}, which cleanup_processing removes.",
                     f"  - Move these {kind} to a place that the cleanup leaves: {real}. Then use a results_dir that does not lead into "
                     "a folder that the cleanup removes.",
                     f"  - Move them in the same way, keep results_dir, and make these links lead to the new place: {lost}.",
                     "  - Set cleanup_processing to false."):
        assert sentence in stopped.errors.splitlines(), f"{label}: the message does not say '{sentence}'. {stopped.tail()}"
    # The three ways out
    assert copy.dry_run(cleanup=False, **settings).code == 0, label
    os.rename(real, copy.path("moved"))
    assert copy.dry_run(cleanup=True, results="new_results", **settings).code == 0, label
    os.remove(copy.path(lost))
    os.symlink(copy.path("moved"), copy.path(lost))
    done = copy.snakemake(cleanup=True, **settings)
    assert done.code == 0 and found() == files and not copy.bam_files(PAIRED), f"{label}: {done.tail()}"


def test_the_cleanup_does_not_remove_the_cram_file_of_a_sample_that_this_run_does_not_process():
    kept = "processing/reference/kept"
    # {case: {link: its target}}. The results of TAG, or only its CRAM file, are at the other end of the link.
    cases = {
        "a linked results folder": {RESULTS: f"../{kept}"},
        "a link to a link": {RESULTS: "../disk", "disk": kept},
        "a linked CRAM file": {f"{RESULTS}/{CRAM}": f"../../{kept}/{CRAM}"},
    }
    for case, links in cases.items():
        # The sheet lists the finished sample and the run selects another one, or the sheet lists it no longer.
        for listed in ({TAG: "", PAIRED: ""}, {PAIRED: ""}):
            for write_cram in (True, False):
                with CramWorkflowCopy() as copy:
                    copy.keep_processing(PAIRED, [PAIRED])
                    copy.keep_cram(PAIRED)
                    old = copy.finish_with_cram(TAG)
                    lost = list(links)[0]
                    if lost == RESULTS:
                        os.rename(copy.path(RESULTS), copy.path(kept))
                    else:
                        os.mkdir(copy.path(kept))
                        os.rename(copy.path(lost), copy.path(kept, CRAM))
                    for link, target in links.items():
                        os.symlink(target, copy.path(link))
                    check_that_the_cleanup_keeps(copy, f"{case}, listed {TAG in listed}, write_cram {write_cram}", lost,
                                                 {f"{RESULTS}/{name}": content for name, content in old.items()},
                                                 {"sheet": copy.write_sheet(listed), "selected": PAIRED, "write_cram": write_cram})


def test_the_cleanup_does_not_remove_a_cram_file_after_its_results_folder_or_the_file_got_another_name():
    kept = "processing/reference/kept"
    for case in ("a renamed link", "a renamed file in a linked folder", "a linked CRAM file in a renamed folder", "a linked CRAM file with another name"):
        for write_cram in (True, False):
            with CramWorkflowCopy() as copy:
                copy.keep_processing(PAIRED, [PAIRED])
                copy.keep_cram(PAIRED)
                old = copy.finish_with_cram(TAG)
                folder, cram = f"{RESULTS}.previous", CRAM
                if case in ("a renamed link", "a renamed file in a linked folder"):
                    # The user renames the link, and the files stay in the folder that the cleanup removes.
                    os.rename(copy.path(RESULTS), copy.path(kept))
                    os.symlink(f"../{kept}", copy.path(RESULTS))
                    lost = folder
                    if case == "a renamed file in a linked folder":
                        cram = "first.cram"
                        os.rename(copy.path(kept, CRAM), copy.path(kept, cram))
                else:
                    if case == "a linked CRAM file with another name":
                        cram = "first.cram"
                    os.mkdir(copy.path(kept))
                    os.rename(copy.path(RESULTS, CRAM), copy.path(kept, CRAM))
                    os.symlink(copy.path(kept, CRAM), copy.path(RESULTS, cram))
                    lost = f"{folder}/{cram}"
                os.rename(copy.path(RESULTS), copy.path(folder))
                check_that_the_cleanup_keeps(copy, f"{case}, write_cram {write_cram}", lost,
                                             {f"{folder}/{cram if name == CRAM else name}": content for name, content in old.items()},
                                             {"sheet": copy.write_sheet({TAG: "", PAIRED: ""}), "selected": PAIRED, "write_cram": write_cram})


def test_the_cleanup_does_not_remove_a_file_that_belongs_to_the_cram_file_of_another_sample():
    kept = "processing/reference/kept"
    for name in (INDEX, MD5_FILE, REPORT, SAMPLES):
        for folder, write_cram in ((RESULTS, True), (RESULTS, False), (f"{RESULTS}.previous", True)):
            with CramWorkflowCopy() as copy:
                copy.keep_processing(PAIRED, [PAIRED])
                copy.keep_cram(PAIRED)
                old = copy.finish_with_cram(TAG)
                os.mkdir(copy.path(kept))
                os.rename(copy.path(RESULTS, name), copy.path(kept, name))
                os.symlink(f"../../{kept}/{name}", copy.path(RESULTS, name))
                if folder != RESULTS:
                    os.rename(copy.path(RESULTS), copy.path(folder))
                check_that_the_cleanup_keeps(copy, f"{name} in {folder}, write_cram {write_cram}", f"{folder}/{name}",
                                             {f"{folder}/{file}": content for file, content in old.items()},
                                             {"sheet": copy.write_sheet({TAG: "", PAIRED: ""}), "selected": PAIRED, "write_cram": write_cram},
                                             loss="files that belong to a CRAM file")


def test_a_linked_file_that_the_copy_replaces_before_its_own_cleanup_does_not_stop_the_start_and_any_other_does():
    for name in NAMES:
        for place, stops in ((f"processing/{TAG}/kept", False), ("outside", False), (f"processing/{PAIRED}/kept", True), ("processing/reference/kept", True)):
            with CramWorkflowCopy() as copy:
                for run_tag in (TAG, PAIRED):
                    copy.keep_processing(run_tag, [run_tag])
                # The second call wrote the index of the genome again. It must not be newer than the alignment of the first sample.
                for file in os.listdir(copy.path("processing/reference")):
                    os.utime(copy.path("processing/reference", file), (copy.start, copy.start))
                new = copy.keep_cram(TAG)
                copy.keep_cram(PAIRED)
                old = copy.finish_with_cram(TAG)
                # Without the marker the sample is not finished, so this run copies its results again.
                os.remove(copy.path(RESULTS, MARKER))
                os.makedirs(copy.path(place), exist_ok=True)
                os.rename(copy.path(RESULTS, name), copy.path(place, name))
                os.symlink(f"../../{place}/{name}", copy.path(RESULTS, name))
                run = copy.snakemake(sheet=copy.write_sheet({TAG: "", PAIRED: ""}), cleanup=True)
                label = f"{name} in {place}"
                if stops:
                    assert copy.read(f"{RESULTS}/{name}") == old[name], f"{label}: the cleanup removed the file. {run.tail()}"
                    assert run.code == 1 and f"ERROR: The cleanup would remove the results in {RESULTS}/{name}, and " in run.errors, f"{label}: {run.tail()}"
                    assert len(copy.bam_files(TAG, PAIRED)) == 6, f"{label}: {run.tail()}"
                    continue
                assert run.code == 0 and copy.result_files(TAG, new) == new and not os.path.islink(copy.path(RESULTS, name)), f"{label}: {run.tail()}"
                assert not copy.bam_files(TAG, PAIRED) and (place != "outside" or copy.read(f"outside/{name}") == old[name]), f"{label}: {run.tail()}"


def test_the_message_about_lost_results_asks_to_change_only_links_that_exist_and_to_remove_the_others():
    kept, broken = "processing/reference/kept", f"results/{PAIRED}"
    for old_results in (True, False):
        with CramWorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED])
            copy.keep_cram(PAIRED)
            old = {}
            if old_results:
                old = copy.finish_with_cram(TAG)
                os.rename(copy.path(RESULTS), copy.path(kept))
                os.symlink(f"../{kept}", copy.path(RESULTS))
            os.makedirs(copy.path("results"), exist_ok=True)
            os.symlink("../processing/reference/gone", copy.path(broken))
            settings = {"sheet": copy.write_sheet({TAG: "", PAIRED: ""}), "selected": PAIRED}
            stopped = copy.snakemake(cleanup=True, **settings)
            remove = f"remove these links, which lead nowhere: {broken}."
            keep = (f"Move them in the same way, keep results_dir, and make these links lead to the new place: {RESULTS}. Also {remove}" if old_results
                    else f"Keep results_dir, and {remove}")
            for sentence in (f"  - {keep}", f"  - Set cleanup_processing to false, and {remove}"):
                assert stopped.code == 1 and sentence in stopped.errors.splitlines(), f"The message does not say '{sentence}'. {stopped.tail()}"
            # The remedies, each as the message says it
            for cleanup in (False, True):
                with copy.duplicate() as other:
                    os.remove(other.path(broken))
                    if cleanup and old_results:
                        os.rename(other.path(kept), other.path("moved"))
                        os.remove(other.path(RESULTS))
                        os.symlink("../moved", other.path(RESULTS))
                    done = other.snakemake(cleanup=cleanup, **settings)
                    assert done.code == 0 and other.exists(f"{broken}/{PAIRED}.cram") and other.result_files(TAG, old) == old, done.tail()


def test_the_results_of_other_samples_that_the_cleanup_leaves_do_not_stop_the_start_and_are_not_read():
    def put_folder(copy, name, folder):
        os.makedirs(copy.path(folder))
        # A program that opens a named pipe waits for a writer. So a start that reads this file does not end.
        os.mkfifo(copy.path(folder, f"{name}.cram"))

    with CramWorkflowCopy() as copy:
        for number in range(400):
            put_folder(copy, f"OLD_{number}", f"results/OLD_{number}")
        put_folder(copy, "LINKED", "disk/LINKED")
        os.symlink(copy.path("disk/LINKED"), copy.path("results/LINKED"))
        os.makedirs(copy.path("results/LINKED_FILE"))
        os.symlink("../../disk/LINKED/LINKED.cram", copy.path("results/LINKED_FILE/LINKED_FILE.cram"))
        for name in ("LINKED_FILE.cram.crai", "LINKED_FILE.cram.md5", REPORT, SAMPLES):
            copy.put(f"disk/LINKED/{name}")
            os.symlink(f"../../disk/LINKED/{name}", copy.path("results/LINKED_FILE", name))
        # Files that do not belong to a CRAM file
        copy.put("processing/reference/mine.txt")
        os.symlink("../../processing/reference/mine.txt", copy.path("results/LINKED_FILE/mine.txt"))
        # Links that lead nowhere have nothing to lose.
        os.makedirs(copy.path("results/GONE_FILE"))
        os.symlink("../../processing/reference/gone", copy.path("results/GONE_FILE/GONE_FILE.cram"))
        os.symlink("../processing/reference/gone", copy.path("results/GONE"))
        os.symlink("../../processing/reference/gone", copy.path("results/GONE_FILE/GONE_FILE.cram.crai"))
        os.symlink("circle.cram", copy.path("results/GONE_FILE/circle.cram"))
        # This run does not remove the processing folder of another sample.
        put_folder(copy, "KEPT", "processing/KEPT/cram")
        os.symlink("../processing/KEPT/cram", copy.path("results/KEPT"))
        # Folders and files with other names than the workflow gives, and folders without a CRAM file
        put_folder(copy, "OLD", "results/OLD.previous")
        put_folder(copy, "first", "disk/another name")
        os.symlink(copy.path("disk/another name"), copy.path("results/LINKED.previous"))
        os.symlink("../processing/reference/logs", copy.path("results/logs"))
        for folder in ("processing/reference/logs/a.cram", "results/benchmarks"):
            os.makedirs(copy.path(folder))
        for write_cram in (True, False):
            check_copy_scheduled(dry_run(copy, cleanup=True, write_cram=write_cram, timeout=100))


def test_the_start_looks_up_twice_as_many_paths_for_twice_as_many_run_tags():
    sys.path.insert(0, os.path.join(REPOSITORY, "rules"))
    from sample_utils import find_results_that_the_cleanup_removes

    def count_lookups(copy, number):
        """Return the number of path lookups for this number of run tags whose CRAM files are links to files that stay"""
        folder = copy.path(str(number))
        config = {"processing_dir": f"{folder}/processing", "results_dir": f"{folder}/results", "cleanup_processing": True, "write_cram": True}
        run_tags = {f"TAG_{place}": [f"A_{place}", f"B_{place}"] for place in range(number)}
        for run_tag in run_tags:
            os.makedirs(f"{folder}/results/{run_tag}")
            for name in (*cram_names(run_tag), SAMPLES):
                copy.put(f"{number}/store/{run_tag}/{name}")
                os.symlink(f"../../store/{run_tag}/{name}", f"{folder}/results/{run_tag}/{name}")
        # Other tests run in other threads at the same time, and only the calls of this one count.
        thread, calls, functions = threading.get_ident(), [], {name: getattr(os, name) for name in ("stat", "lstat", "readlink", "scandir")}

        def counted(function):
            def call(*arguments, **options):
                if threading.get_ident() == thread:
                    calls.append(function)
                return function(*arguments, **options)
            return call

        for name, function in functions.items():
            setattr(os, name, counted(function))
        try:
            assert find_results_that_the_cleanup_removes(config, run_tags) == {}
        finally:
            for name, function in functions.items():
                setattr(os, name, function)
        return len(calls)

    with CramWorkflowCopy() as copy:
        few, many = count_lookups(copy, 40), count_lookups(copy, 80)
        assert few > 40 and many < 2.2 * few, f"40 run tags need {few} path lookups, 80 run tags need {many}."


def test_finished_cram_files_that_are_links_to_the_processing_folder_of_their_own_sample_do_not_stop_the_start():
    # A finished sample is skipped, so this run does not clean up its processing folder.
    with CramWorkflowCopy() as copy:
        copy.keep_processing(TAG, [TAG])
        copy.keep_cram(TAG)
        copy.finish_with_cram(TAG, text="new")
        for name in NAMES:
            os.remove(copy.path(RESULTS, name))
            os.symlink(f"../../processing/{TAG}/cram/{name}", copy.path(RESULTS, name))
        copy.keep_processing(PAIRED, [PAIRED])
        copy.keep_cram(PAIRED)
        done = copy.snakemake(sheet=copy.write_sheet({TAG: "", PAIRED: ""}), cleanup=True)
        assert done.code == 0 and copy.exists(f"results/{PAIRED}/{PAIRED}.cram") and copy.read(f"{RESULTS}/{CRAM}") == "new cram\n", done.tail()


def test_two_run_tags_that_share_a_processing_folder_stop_a_run_with_cram_files_and_cleanup():
    sheet_text = "sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag\n"
    a_name = "  The sample T of the run tag U has the name of another run tag. Rename the sample or the run tag T in names.csv."
    shared = "  {0} is the name of a folder that all run tags share. Give the sample or run tag {0} another name in names.csv."
    # {case: ([(sample, run tag)], selected samples, line of the message or None)}
    cases = {
        "a sample with the name of another run tag": ([("T", "U"), ("b", "U"), ("c", "T")], None, a_name),
        "only one of the two is selected": ([("T", "U"), ("b", "U"), ("c", "T")], "T,b", a_name),
        "a sample named merged": ([("merged", ""), ("b", "")], None, shared.format("merged")),
        "a run tag named reference": ([("a", "reference"), ("b", "")], None, shared.format("reference")),
        "a run tag with the name of its member": ([("T", "T"), ("b", "T"), ("c", "")], None, None),
        "a member without a run tag": ([("T", ""), ("b", "T"), ("c", "")], None, None),
        # The folder reference holds the annotation, which the end of the run copies to the results.
        "reference alone": ([("reference", "")], None, shared.format("reference")),
        "only a run tag named reference": ([("a", "reference"), ("b", "reference")], None, shared.format("reference")),
        "a member named reference": ([("reference", "G"), ("b", "G")], None, shared.format("reference")),
        # The folder merged holds nothing of the workflow but the merged BAM files, so one run tag can have this name.
        "merged alone": ([("merged", "")], None, None),
        "only a run tag named merged": ([("a", "merged"), ("b", "merged")], None, None),
        "a member named merged": ([("merged", "G"), ("b", "G")], None, None),
    }
    for case, (rows, selected, line) in cases.items():
        with CramWorkflowCopy() as copy:
            reads = "tests/test_strand/reads"
            path = f"{reads}/{sorted(name for name in os.listdir(copy.path(reads)) if name.endswith('.gz'))[0]}"
            copy.put("names.csv", sheet_text + "".join(f"{sample},single,local,{path},,{'0' * 32},,{run_tag}\n" for sample, run_tag in rows))
            for write_cram, cleanup in ((True, True), (False, True), (True, False)):
                run = copy.dry_run(sheet="names.csv", selected=selected, write_cram=write_cram, cleanup=cleanup)
                if line and write_cram and cleanup:
                    assert run.code == 1 and line in run.errors.splitlines(), f"{case}: the message does not say '{line}'. {run.tail()}"
                    assert "ERROR: Cannot clean up the processing files of these samples and run tags" in run.errors and not copy.exists("processing"), run.tail()
                else:
                    assert run.code == 0 and run.jobs.get("copy_results"), f"{case}, write_cram {write_cram}, cleanup {cleanup}: {run.tail()}"
            if line:
                # The remedy of the message
                old = "T" if "T of" in line else line.split()[0]
                copy.put("names.csv", re.sub(rf"^{old},", "new_name,", copy.read("names.csv"), flags=re.M).replace(f",{old}\n", ",new_tag\n"))
                again = copy.dry_run(sheet="names.csv", cleanup=True)
                assert again.code == 0, f"{case}: {again.tail()}"


def test_a_processing_folder_inside_the_results_folder_works_and_a_wrong_target_name_still_stops():
    unknown = "ERROR: Cannot copy the results of UNKNOWN. No sample or merged group of the sample sheet has results with this name."
    not_selected = f"ERROR: Cannot copy the results of {PAIRED}. None of the selected samples belongs to it."
    for write_cram, strand in ((True, False), (False, True), (True, True)):
        for absolute in (False, True):
            with CramWorkflowCopy() as copy:
                copy.keep_processing(TAG, [TAG], strand=True)
                copy.keep_cram(TAG)
                os.mkdir(copy.path("out"))
                os.rename(copy.path("processing"), copy.path("out/processing"))
                start = copy.folder + "/" if absolute else ""
                case = f"write_cram {write_cram}, strand_check {strand}, absolute paths {absolute}"
                settings = {"results": f"{start}out", "processing": f"{start}out/processing", "write_cram": write_cram, "strand_check": strand, "cleanup": True}
                for target, selected, sentence in (("UNKNOWN", None, unknown), (PAIRED, TAG, not_selected)):
                    run = dry_run(copy, f"{start}out/{target}/{MARKER}", **{**settings, "selected": selected})
                    assert run.code == 1 and sentence in run.errors, f"{case}: {run.tail()}"
                check_copy_scheduled(dry_run(copy, **settings))
                run = copy.snakemake(selected=TAG, **settings)
                assert run.code == 0 and copy.exists(f"out/{TAG}/{MARKER}") and not copy.exists(f"out/processing/{TAG}"), f"{case}: {run.tail()}"
                assert copy.exists(f"out/{TAG}/{CRAM}") == write_cram and copy.exists(f"out/{TAG}/strand/strand_summary.tsv") == strand, f"{case}: {run.tail()}"
                check_skipped(dry_run(copy, **settings))


def test_one_folder_for_the_results_and_the_processing_files_stops_the_start_and_says_so():
    for write_cram, strand in ((True, False), (False, True), (True, True)):
        for results, processing, linked in (("out", "out", False), ("out", "./out/", False), ("out", "link", True)):
            with CramWorkflowCopy() as copy:
                if linked:
                    os.symlink("out", copy.path("link"))
                settings = {"write_cram": write_cram, "strand_check": strand}
                run = dry_run(copy, results=results, processing=processing, **settings)
                sentence = (f"ERROR: Cannot use one folder for the results and for the processing files. results_dir is {results} and processing_dir "
                            f"is {processing}. The workflow stopped before it wrote a file.")
                assert run.code == 1 and sentence in run.errors, run.tail()
                assert not copy.exists("out"), "The stopped start made the folder."
                assert f"for example {results}/processing." in run.errors, run.tail()
                check_copy_scheduled(dry_run(copy, results=results, processing=f"{results}/processing", **settings))


def test_a_job_process_does_not_stop_on_a_cram_file_that_the_running_workflow_writes():
    folder = "results/SRA_SAMPLE"
    with CramWorkflowCopy() as copy:
        run = copy.run_job_process(f"mkdir -p {folder}; echo cram > {folder}/SRA_SAMPLE.cram")
        assert run.code == 0 and copy.exists("processing/SRA_SAMPLE/sra_download/.validated"), f"The job did not run. {run.tail()}"
        # The same file stops a new start, so the job process did skip the check.
        run = copy.dry_run(sheet="sra.csv")
        assert run.code == 1 and "No list of samples" in run.text, f"The file of this test does not stop a new start. {run.tail()}"


def test_a_missing_index_of_a_fasta_file_in_a_folder_without_write_access_stops_the_start():
    if os.geteuid() == 0:
        # root can write to every folder, so the test gives the answer of a user who cannot.
        no_access = "import os\nreal = os.access\nos.access = lambda path, mode, **more: not (mode == os.W_OK and str(path).endswith('my refs')) and real(path, mode, **more)\n"
    else:
        no_access = None
    with CramWorkflowCopy() as copy:
        for name in ("strand_genome.fa",):
            copy.put(f"my refs/{name}", copy.read(f"tests/test_strand/genome/{name}"))
        fasta = copy.path("my refs/strand_genome.fa")
        if no_access:
            copy.put("Snakefile", no_access + copy.read("Snakefile"))
        settings = {"more_config": {"reference_fasta": fasta}}
        os.chmod(copy.path("my refs"), 0o555)
        try:
            for options in ((), ("--dry-run",)):
                run = copy.snakemake(*options, selected=TAG, **settings)
                for sentence in (f"ERROR: samtools needs the index {fasta}.fai to write CRAM files. The file is missing, and you cannot write to {copy.path('my refs')}.",
                                 f"samtools faidx '{fasta}'", "set reference_fasta to the copy", "  - Set write_cram to false."):
                    assert run.code == 1 and sentence in run.errors, f"The run does not say '{sentence}'. {run.tail()}"
                assert not copy.exists("processing") and not copy.exists("results"), "The stopped start wrote files."
            check_copy_scheduled(dry_run(copy, write_cram=False, **settings))
        finally:
            os.chmod(copy.path("my refs"), 0o755)
        copy.put("my refs/strand_genome.fa.fai", index_of(copy.read("my refs/strand_genome.fa")))
        os.chmod(copy.path("my refs"), 0o555)
        try:
            check_copy_scheduled(dry_run(copy, **settings))
        finally:
            os.chmod(copy.path("my refs"), 0o755)
        # A finished sample needs no new index.
        os.remove(copy.path("my refs/strand_genome.fa.fai"))
        copy.finish_with_cram(TAG)
        os.chmod(copy.path("my refs"), 0o555)
        try:
            check_skipped(dry_run(copy, **settings))
        finally:
            os.chmod(copy.path("my refs"), 0o755)


if __name__ == "__main__":
    run_tests(globals(), "write_cram on earlier results")
