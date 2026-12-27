#!/usr/bin/env python3
"""Checks of the rule copy_results with strand_check on.

    python tests/test_strand/test_strand_copy.py

The checks run the real rule on placeholder files in temporary copies of the workflow. The
results folder holds old files and the processing folder holds new ones. They need
Snakemake, but none of the pipeline tools.
"""
import os
import pty
import re
import subprocess
import sys

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import PAIRED, SINGLE, WorkflowCopy, count_table, kill_before, run_tests

RESULTS = f"results/{PAIRED}"
STRAND = f"{RESULTS}/strand"
PROCESSING_STRAND = f"processing/{PAIRED}/strand"
FILES = WorkflowCopy.strand_files(PAIRED)
COPY = "Copying results for"  # text in the commands of the rule copy_results only


def prepare(copy):
    """Write a finished sample without strand files, and newer processing files with the strand check"""
    copy.finish(PAIRED)
    copy.finish_project()
    copy.keep_processing(PAIRED, [PAIRED], strand=True)


def check_note(run, names, them):
    """Check that the message of a refused copy says which files of an earlier run stay and which are gone"""
    note = (f"No new result was copied. The results of an earlier run stay in {RESULTS}, except for {names}. Snakemake removed "
            f"{them} before the copy started. The next run with the same settings writes {them} again.")
    assert note in run.errors, f"The message does not say '{note}'. {run.tail()}"
    assert "Nothing was copied" not in run.text, f"The message hides that files are gone. {run.tail()}"


def check_refused(copy, run, sentence):
    """Check that the copy stopped with the sentence, replaced no result and published no strand file"""
    assert run.code == 1, f"The copy did not stop. {run.tail()}"
    for name in copy.main_files(PAIRED):
        assert copy.read(f"{RESULTS}/{name}") == copy.old_result(name), f"The refused copy replaced {name}."
    assert not copy.exists(f"{RESULTS}/qc/example.txt"), "The refused copy copied the QC folder."
    assert not copy.exists(f"{RESULTS}/copy_complete.txt"), "The refused copy left a sample marker."
    assert not os.path.isfile(copy.path(STRAND, "strand_summary.tsv")), "The refused copy left a strand summary."
    left = [name for name in FILES if os.path.isfile(copy.path(STRAND, name))]
    assert not left, f"The refused copy left strand files: {left}"
    left = [f"{name}.part" for name in FILES if os.path.isfile(copy.path(STRAND, f"{name}.part"))]
    assert not left, f"The refused copy left temporary files: {left}"
    assert sentence in run.errors, f"The message does not say '{sentence}'. {run.tail()}"
    check_note(run, "copy_complete.txt and strand/strand_summary.tsv", "them")


def check_whole(copy, run):
    """Check that the run ended well and that every result of the sample is new"""
    assert run.code == 0, f"The run failed. {run.tail()}"
    for name in copy.main_files(PAIRED):
        expected = count_table(0) if "_counts_" in name else "new\n"
        assert copy.read(f"{RESULTS}/{name}") == expected, f"{name} is not the new file."
    for name in FILES:
        assert copy.exists(f"{STRAND}/{name}"), f"The strand file {name} is missing."
        assert copy.read(f"{STRAND}/{name}") == "new\n", f"The strand file {name} is not the new file."
    marker = copy.read(f"{RESULTS}/copy_complete.txt")
    assert "- Strand check tables and summary\n" in marker, f"The sample marker is not whole: {marker!r}"
    project = copy.read("results/copy_complete_all.txt")
    assert "- Strand check: True\n" in project, f"The project marker does not record the strand check: {project!r}"
    assert copy.exists("results/strand_annotation.gtf"), "The annotation was not copied to the results folder."
    extra = sorted(set(os.listdir(copy.path(STRAND))) - set(FILES))
    assert not extra, f"The copy left other files in the strand folder: {extra}"


def test_the_copy_replaces_the_results_and_adds_the_strand_files():
    with WorkflowCopy() as copy:
        prepare(copy)
        check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))
        run = copy.dry_run(selected=PAIRED, strand_check=True)
        assert run.jobs in ({}, {"all": 1}), f"The next run copies again. {run.tail()}"


def test_the_project_copy_replaces_a_write_protected_annotation_of_an_earlier_run():
    # The workflow copies the annotation with its permissions. A write-protected annotation
    # therefore leaves a write-protected copy in the results, which the next run must replace.
    # The user root can write to such a file, so there this check passes with any copy command.
    annotation = "strand_annotation.gtf"
    with WorkflowCopy() as copy:
        os.chmod(copy.path("tests/test_strand/genome", annotation), 0o444)
        prepare(copy)
        os.chmod(copy.put(f"results/{annotation}", "of an earlier run\n"), 0o444)
        check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))
        assert copy.read(f"results/{annotation}") == copy.read(f"processing/reference/{annotation}"), \
            "The annotation in the results folder is still the one of the earlier run."


def test_an_unusable_strand_file_in_the_processing_folder_refuses_the_copy():
    for name in FILES:
        for how in ("empty", "folder"):
            with WorkflowCopy() as copy:
                prepare(copy)
                path = f"{PROCESSING_STRAND}/{name}"
                time = os.stat(copy.path(path)).st_mtime
                os.remove(copy.path(path))
                if how == "folder":
                    os.mkdir(copy.path(path))
                else:
                    copy.put(path, "")
                os.utime(copy.path(path), (time, time))
                run = copy.snakemake(selected=PAIRED, strand_check=True)
                check_refused(copy, run, f"Cannot copy the strand check of {PAIRED}. The strand file {path} in the "
                                         "processing folder is missing, empty or not a regular file.")


def test_a_refused_copy_says_which_files_are_gone_and_the_next_run_writes_them_again():
    marker, summary = f"{RESULTS}/copy_complete.txt", f"{STRAND}/strand_summary.tsv"
    table, strand_table = f"processing/{PAIRED}/{PAIRED}_counts_paired_all.txt", f"{PROCESSING_STRAND}/{FILES[0]}"
    cases = [  # file that is empty at the time of the copy, strand check, files that are gone, word for them
        (strand_table, True, {marker, summary}, "copy_complete.txt and strand/strand_summary.tsv", "them"),
        (table, True, {marker, summary}, "copy_complete.txt and strand/strand_summary.tsv", "them"),
        (table, False, {marker}, "copy_complete.txt", "it"),
    ]
    for path, strand_check, gone, names, them in cases:
        with WorkflowCopy() as copy:
            copy.finish(PAIRED, strand=True)
            copy.finish_project(strand_check=True)
            # Without a coverage track the sample is processed again.
            os.remove(copy.path(f"{RESULTS}/{PAIRED}_all.bw"))
            copy.keep_processing(PAIRED, [PAIRED], strand=True)
            for old in (marker, summary):
                # Older than the processing files, so that Snakemake makes both files again
                os.utime(copy.path(old), (copy.start, copy.start))
            before = {name: held for name, held in copy.snapshot("results").items() if held}
            settings = {"selected": PAIRED, "strand_check": strand_check}
            run = copy.snakemake(hook=(COPY, f"cp -p {path} saved.txt; : > {path}"), **settings)
            assert run.code == 1, f"The copy did not stop. {run.tail()}"
            check_note(run, names, them)
            after = copy.snapshot("results")
            changed = {name for name in before if after.get(name) != before[name]}
            assert changed == gone, f"The refused copy removed or changed {changed}. The message names {gone}."
            os.replace(copy.path("saved.txt"), copy.path(path))
            run = copy.snakemake(**settings)
            assert run.code == 0, f"The next run failed. {run.tail()}"
            assert "Strandedness used for counting" in copy.read(marker), "The next run did not write the sample marker."
            if strand_check:
                check_whole(copy, run)


def test_a_strand_file_that_disappears_before_the_copy_refuses_the_copy():
    with WorkflowCopy() as copy:
        prepare(copy)
        path = f"{PROCESSING_STRAND}/{FILES[2]}"
        run = copy.snakemake(selected=PAIRED, strand_check=True, hook=(COPY, f"rm {path}"))
        check_refused(copy, run, f"The strand file {path} in the processing folder is missing")


def test_moving_the_strand_folder_of_the_processing_folder_aside_makes_the_check_again():
    with WorkflowCopy() as copy:
        prepare(copy)
        copy.put(f"{PROCESSING_STRAND}/{FILES[0]}", "")
        run = copy.snakemake(selected=PAIRED, strand_check=True, hook=(COPY, "true"))
        assert f"Move the folder {PROCESSING_STRAND} aside and run the workflow again." in run.errors, run.tail()
        copy.move_aside(PROCESSING_STRAND)
        run = copy.dry_run(selected=PAIRED, strand_check=True)
        expected = {"all": 1, "featurecounts_paired_strand_check": 2, "strand_check_summary": 1, "merge_benchmarks": 1,
                    "merge_benchmarks_summary": 1, "copy_results": 1, "copy_results_all": 1}
        assert run.jobs == expected, f"Expected {expected}. {run.tail()}"


def test_a_folder_at_the_place_of_a_strand_file_in_the_results_refuses_the_copy():
    for name in FILES[:4]:
        with WorkflowCopy() as copy:
            prepare(copy)
            os.makedirs(copy.path(STRAND, name))
            run = copy.snakemake(selected=PAIRED, strand_check=True)
            check_refused(copy, run, f"Cannot copy the strand check of {PAIRED}. {STRAND}/{name} in the results folder is "
                                     "not a regular file.")
            assert f"Move the folder {STRAND} aside and run the workflow again." in run.errors, run.tail()
            copy.move_aside(STRAND)
            check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))


def test_a_file_at_the_place_of_the_strand_folder_in_the_results_refuses_the_copy():
    with WorkflowCopy() as copy:
        prepare(copy)
        # The file appears after the checks at the start, just before the copy.
        run = copy.snakemake(selected=PAIRED, strand_check=True, hook=(COPY, f"rmdir {STRAND}; echo old > {STRAND}"))
        check_refused(copy, run, f"{STRAND} in the results folder is not a folder.")
        assert f"Move {STRAND} aside and run the workflow again." in run.errors, run.tail()
        copy.move_aside(STRAND)
        check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))


def test_a_link_that_leads_nowhere_at_the_strand_folder_in_the_results_refuses_the_copy():
    with WorkflowCopy() as copy:
        prepare(copy)
        run = copy.snakemake(selected=PAIRED, strand_check=True, hook=(COPY, f"rmdir {STRAND}; ln -s nowhere {STRAND}"))
        check_refused(copy, run, f"{STRAND} in the results folder is not a folder.")
        assert f"Move {STRAND} aside and run the workflow again." in run.errors, run.tail()
        copy.move_aside(STRAND)
        check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))


def test_the_copy_leaves_the_other_entries_of_the_strand_folder_as_they_are():
    with WorkflowCopy() as copy:
        prepare(copy)
        kept = [f"{folder}/{name}" for folder in (".strand_copy.backup", ".strand_copy.123456", "backup") for name in FILES]
        kept += [".strand_copy.saved1", "notes.txt", "notes.txt.part", f".{FILES[0]}.part", f"{FILES[0]}.part.old"]
        for path in kept:
            copy.put(f"{STRAND}/{path}", "keep\n")
        os.mkdir(copy.path(STRAND, ".strand_copy.Empty1"))
        links = {".strand_copy.Link12": "backup", ".strand_copy.Nolink": "nowhere"}
        for path, target in links.items():
            os.symlink(target, copy.path(STRAND, path))
        run = copy.snakemake(selected=PAIRED, strand_check=True)
        assert run.code == 0, f"The other entries stopped the copy. {run.tail()}"
        lost = [path for path in kept if not copy.exists(f"{STRAND}/{path}") or copy.read(f"{STRAND}/{path}") != "keep\n"]
        lost += [path for path in links if not os.path.islink(copy.path(STRAND, path))]
        lost += [] if copy.exists(f"{STRAND}/.strand_copy.Empty1") else [".strand_copy.Empty1"]
        assert not lost, f"The copy removed or changed entries that it did not make: {lost}"
        for name in {path.split("/")[0] for path in (*kept, *links, ".strand_copy.Empty1")}:
            copy.move_aside(f"{STRAND}/{name}")
        check_whole(copy, run)


def test_the_copy_publishes_only_the_count_tables_that_it_tested():
    with WorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED])
        for name in (f"{PAIRED}_counts_single_all.txt", f"{PAIRED}_counts_paired_all_old.txt", f"{PAIRED}_rpkm_single_all.txt"):
            copy.put(f"processing/{PAIRED}/{name}", count_table(2))
        run = copy.snakemake(selected=PAIRED)
        assert run.code == 0, run.tail()
        found = sorted(os.listdir(copy.path(RESULTS)))
        expected = sorted([*copy.main_files(PAIRED), "qc", "logs", "merged_benchmarks.txt", "copy_complete.txt"])
        assert found == expected, f"The results folder holds {found}. Expected {expected}."


def test_a_folder_at_the_temporary_name_of_a_strand_file_refuses_the_copy():
    for name in FILES:
        with WorkflowCopy() as copy:
            prepare(copy)
            folder = f"{STRAND}/{name}.part"
            copy.put(f"{folder}/note.txt", "keep\n")
            run = copy.snakemake(selected=PAIRED, strand_check=True)
            check_refused(copy, run, f"Cannot copy the strand check of {PAIRED}. {folder} in the results folder is a folder, "
                                     "and the copy needs this name for a temporary file.")
            assert f"Move {folder} aside and run the workflow again." in run.errors, run.tail()
            assert copy.read(f"{folder}/note.txt") == "keep\n", "The refused copy changed a folder that it did not make."
            copy.move_aside(folder)
            check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))


def test_a_link_at_the_temporary_name_of_a_strand_file_is_replaced_and_its_target_stays():
    for target in ("file", "folder", "nowhere"):
        with WorkflowCopy() as copy:
            prepare(copy)
            copy.put("saved/file", "keep\n")
            copy.put("saved/folder/note.txt", "keep\n")
            for name in FILES:
                os.makedirs(copy.path(STRAND), exist_ok=True)
                os.symlink(copy.path("saved", target), copy.path(STRAND, f"{name}.part"))
            before = copy.snapshot("saved")
            run = copy.snakemake(selected=PAIRED, strand_check=True)
            assert copy.snapshot("saved") == before, f"The copy wrote through the link to the {target}."
            check_whole(copy, run)
            links = [name for name in FILES if os.path.islink(copy.path(STRAND, name))]
            assert not links, f"The copy published links: {links}"


def test_the_published_strand_files_can_be_read_by_other_users_like_the_other_results():
    with WorkflowCopy() as copy:
        prepare(copy)
        old_mask = os.umask(0o022)
        try:
            run = copy.snakemake(selected=PAIRED, strand_check=True)
        finally:
            os.umask(old_mask)
        check_whole(copy, run)
        for path in [f"{STRAND}/{name}" for name in FILES] + [f"{RESULTS}/{PAIRED}_all.bw"]:
            mode = os.stat(copy.path(path)).st_mode & 0o777
            assert mode == 0o644, f"{path} has the mode {mode:o}, expected 644."


def test_a_write_protected_strand_file_does_not_make_the_copy_wait_for_an_answer():
    with WorkflowCopy() as copy:
        prepare(copy)
        for name in FILES[:4]:
            os.chmod(copy.put(f"{STRAND}/{name}"), 0o444)
        # mv asks its question only when the input is a terminal.
        terminal, terminal_input = pty.openpty()
        try:
            run = copy.snakemake(selected=PAIRED, strand_check=True, stdin=terminal_input, timeout=60)
        except subprocess.TimeoutExpired:
            raise AssertionError("The copy waits for an answer.") from None
        finally:
            os.close(terminal)
            os.close(terminal_input)
        check_whole(copy, run)


def test_the_temporary_files_of_a_killed_copy_are_replaced_and_removed():
    for mode in (0o644, 0o444):
        with WorkflowCopy() as copy:
            prepare(copy)
            for name in FILES:
                os.chmod(copy.put(f"{STRAND}/{name}.part", "half\n"), mode)
            check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))


def test_a_copy_that_fails_leaves_no_temporary_file():
    stop = "trap 'if [[ \"$BASH_COMMAND\" == {} ]]; then {}; fi' DEBUG"
    cases = {
        "half a table is written": "cat() { echo half; return 1; }",
        "the first table cannot be renamed": "mv() { return 1; }",
        "the job ends before the sample marker": stop.format("*Results\\ copied\\ successfully*", "exit 1"),
        "the job is asked to stop before the summary is renamed": stop.format("mv\\ *strand_summary.tsv*", "kill -TERM $$"),
    }
    for case, commands in cases.items():
        with WorkflowCopy() as copy:
            prepare(copy)
            run = copy.snakemake(selected=PAIRED, strand_check=True, hook=(COPY, commands))
            assert run.code != 0, f"The copy did not fail although {case}. {run.tail()}"
            # Snakemake removes the folder of a missing output when that folder is empty.
            left = sorted(set(os.listdir(copy.path(STRAND))) - set(FILES)) if copy.exists(STRAND) else []
            assert not left, f"The failed copy left {left} although {case}."
            assert not copy.exists(f"{STRAND}/strand_summary.tsv"), f"The strand summary was published although {case}."
            check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))


def steps_of_the_copy():
    """Return {number: command} of the commands that write files, up to the end of the publication.

    The number counts all commands of the job. The last command is the last rename of a strand
    file or the last line of the sample marker, whichever comes later.
    """
    with WorkflowCopy() as copy:
        prepare(copy)
        log = os.path.join(copy.root, "commands.txt")
        run = copy.snakemake(selected=PAIRED, strand_check=True,
                             hook=(COPY, f"trap 'printf \"%q\\n\" \"$BASH_COMMAND\" >> \"{log}\"' DEBUG"))
        assert run.code == 0, f"The copy failed. {run.tail()}"
        with open(log) as handle:
            commands = dict(enumerate(handle.read().splitlines(), start=1))
    writes = {number: command for number, command in commands.items()
              if re.match(r"(cp|cat|rm|mv|mkdir)\b", command) or "copy_complete.txt" in command}
    last = max(number for number, command in writes.items()
               if command.startswith("mv") or "copy_complete.txt" in command)
    return {number: command for number, command in writes.items() if number <= last}


def kill_before_step(number):
    return (COPY, "STEP=0; trap 'STEP=$((STEP + 1)); if [[ $STEP == " + str(number) + " ]]; then kill -9 $PPID $$; fi' DEBUG")


def test_a_copy_that_is_killed_before_any_step_is_finished_by_the_next_run():
    steps = steps_of_the_copy()
    assert len(steps) > 25, f"Only {len(steps)} steps of the copy were found: {steps}"
    failed = []
    left_by_the_kills = set()
    for number, command in steps.items():
        with WorkflowCopy() as copy:
            prepare(copy)
            run = copy.snakemake(selected=PAIRED, strand_check=True, hook=kill_before_step(number))
            assert run.code != 0, f"The copy was not killed before step {number}: {command}"
            copy.forget_records()
            if copy.exists(STRAND):
                left_by_the_kills.update(name for name in os.listdir(copy.path(STRAND)) if name.endswith(".part"))
            try:
                assert not copy.exists(f"{STRAND}/strand_summary.tsv"), "The killed copy published the strand summary."
                check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True))
            except AssertionError as error:
                failed.append(f"killed before step {number} ({command[:90]}): {str(error).splitlines()[0]}")
    assert not failed, f"{len(failed)} of {len(steps)} kills are not repaired.\n" + "\n".join(failed)
    # Without such files the check above would not show that the next run removes them.
    expected = {f"{name}.part" for name in FILES}
    assert left_by_the_kills == expected, f"The kills left {left_by_the_kills}. Expected {expected}."


def test_a_killed_copy_is_also_finished_with_the_records_of_the_killed_run():
    with WorkflowCopy() as copy:
        prepare(copy)
        run = copy.snakemake(selected=PAIRED, strand_check=True, hook=(COPY, kill_before('mv\\ *strand_summary.tsv*')))
        assert run.code != 0 and copy.exists(f"{RESULTS}/copy_complete.txt"), f"The copy was not killed. {run.tail()}"
        run = copy.snakemake("--unlock", selected=PAIRED, strand_check=True)
        assert run.code == 0, f"Unlocking failed. {run.tail()}"
        check_whole(copy, copy.snakemake("--rerun-incomplete", selected=PAIRED, strand_check=True))


def test_the_cleanup_runs_after_the_strand_files_are_published():
    with WorkflowCopy() as copy:
        prepare(copy)
        check_whole(copy, copy.snakemake(selected=PAIRED, strand_check=True, cleanup=True))
        for folder in (PAIRED, f"merged/{PAIRED}", "reference"):
            assert not copy.exists(f"processing/{folder}"), f"The cleanup left processing/{folder}."


def test_with_the_check_off_the_copy_makes_no_strand_folder():
    with WorkflowCopy() as copy:
        copy.keep_processing(SINGLE, [SINGLE])
        run = copy.snakemake(selected=SINGLE)
        assert run.code == 0, run.tail()
        assert not copy.exists(f"results/{SINGLE}/strand"), "The copy made a strand folder."
        assert "- Strand check: False\n" in copy.read("results/copy_complete_all.txt"), "The project marker is wrong."


if __name__ == "__main__":
    run_tests(globals(), "copy of the strand files")
