#!/usr/bin/env python3
"""Checks of runs that turn strand_check on for results of an earlier run.

    python tests/test_strand/test_strand_resume.py

A finished sample without strand files must be processed again, also when Snakemake has no
records of the earlier run. A strand folder with missing or empty files must stop the
workflow. So must count tables in the results that this run would replace with counts of
another strandedness. The checks start Snakemake in temporary copies of the workflow. They need
Snakemake, but none of the pipeline tools.
"""
import os
import re
import shutil
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import (
    NANOPORE, PAIRED, PAIRED_2, REPOSITORY, SINGLE, SINGLE_2, WorkflowCopy, count_table, kill_before, read_type, run_tests,
)

sys.path.insert(0, os.path.join(REPOSITORY, "rules"))

GROUP = {PAIRED: "GROUP", PAIRED_2: "GROUP"}
STRAND_JOBS = {"strand_check_summary": 1, "copy_results": 1, "copy_results_all": 1}
# The states of the two markers that an earlier run can leave: (sample marker, project marker)
MARKERS = ((True, True), (True, False), (False, True), (False, False))
BROKEN = "Cannot use the strand check results of these run tags"
FINISHED_COUNTS = "Cannot replace the counts in the results of these run tags"
NEW_FOLDERS = ("  - Use a new results_dir, and also a new processing_dir when you kept the processing files. "
               "The old results then stay as they are.")
NEW_FOLDERS_BY_NAME = NEW_FOLDERS.replace("files. The", "files. Begin the target name with the new results_dir. The")


def kind_of(sample):
    return "paired" if read_type(sample) == "paired" else "single"


def check_scheduled(run, jobs):
    assert run.code == 0, f"The workflow stopped. {run.tail()}"
    for rule, count in jobs.items():
        assert run.jobs.get(rule) == count, f"The workflow does not schedule {count} job(s) of {rule}. Jobs: {run.jobs}"


def check_nothing_scheduled(run):
    assert run.code == 0 and run.jobs in ({}, {"all": 1}), f"The workflow schedules work for finished samples. {run.tail()}"


def test_a_finished_sample_without_strand_files_gets_the_strand_check():
    for sample in (PAIRED, SINGLE, NANOPORE):
        for sample_marker, project_marker in MARKERS:
            with WorkflowCopy() as copy:
                copy.finish(sample, kind_of(sample), sample_marker=sample_marker)
                if project_marker:
                    copy.finish_project()
                check_scheduled(copy.dry_run(selected=sample, strand_check=True),
                                {f"featurecounts_{kind_of(sample)}_strand_check": 2, **STRAND_JOBS})


def test_a_finished_merged_group_without_strand_files_gets_the_strand_check():
    for sample_marker, project_marker in MARKERS:
        with WorkflowCopy() as copy:
            sheet = copy.write_sheet(GROUP)
            copy.finish("GROUP", sample_marker=sample_marker)
            if project_marker:
                copy.finish_project()
            check_scheduled(copy.dry_run(sheet=sheet, strand_check=True),
                            {"copy_local_paired_files": 2, "featurecounts_paired_strand_check": 2, **STRAND_JOBS})


def test_a_new_sample_in_a_finished_project_is_processed():
    for sheet_tags, name in (({PAIRED: "", SINGLE: ""}, SINGLE), ({SINGLE: "", **GROUP}, "GROUP")):
        with WorkflowCopy() as copy:
            sheet = copy.write_sheet(sheet_tags)
            copy.finish(PAIRED if name == SINGLE else SINGLE, "paired" if name == SINGLE else "single")
            copy.finish_project()
            run = copy.dry_run(sheet=sheet)
            check_scheduled(run, {"merge_bams": 1, "copy_results": 1, "copy_results_all": 1})


def test_a_sample_with_a_strand_summary_but_without_a_main_result_and_its_marker_is_processed():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strand=True, sample_marker=False)
        copy.finish_project(strand_check=True)
        os.remove(copy.path(f"results/{PAIRED}/{PAIRED}_unique.bw"))
        check_scheduled(copy.dry_run(selected=PAIRED, strand_check=True), STRAND_JOBS)


def test_only_the_sample_without_strand_files_is_processed_again():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        copy.finish(SINGLE, "single", strand=True)
        copy.finish_project(strand_check=True)
        run = copy.dry_run(selected=f"{PAIRED},{SINGLE}", strand_check=True)
        check_scheduled(run, STRAND_JOBS)
        assert "featurecounts_single_strand_check" not in run.jobs, f"The finished sample is processed again. {run.jobs}"


def test_with_kept_processing_files_only_the_strand_check_and_the_copy_run():
    for members, run_tag in (([PAIRED], PAIRED), ([PAIRED, PAIRED_2], "GROUP"), ([SINGLE], SINGLE), ([NANOPORE], NANOPORE)):
        with WorkflowCopy() as copy:
            sheet = copy.write_sheet({member: "" if run_tag == member else run_tag for member in members})
            copy.keep_processing(run_tag, members)
            copy.finish(run_tag, kind_of(members[0]))
            copy.finish_project()
            run = copy.dry_run(sheet=sheet, strand_check=True)
            expected = {"all": 1, f"featurecounts_{kind_of(members[0])}_strand_check": 2, "merge_benchmarks": 1,
                        "merge_benchmarks_summary": 1, **STRAND_JOBS}
            assert run.jobs == expected, f"Expected {expected}. Found {run.jobs}. {run.tail()}"


def test_finished_samples_are_skipped_with_the_check_off_and_with_strand_files():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        copy.finish_project()
        check_nothing_scheduled(copy.dry_run(selected=PAIRED))
        for name in copy.strand_files(PAIRED):
            copy.put(f"results/{PAIRED}/strand/{name}")
        check_nothing_scheduled(copy.dry_run(selected=PAIRED, strand_check=True))
        check_nothing_scheduled(copy.dry_run(selected=PAIRED))


def test_an_empty_results_folder_gives_89_jobs_and_104_with_the_strand_check():
    with WorkflowCopy() as copy:
        for strand_check, total in ((False, 89), (True, 104)):
            run = copy.dry_run(strand_check=strand_check)
            assert run.total == total, f"Expected {total} jobs with strand_check {strand_check}. Found {run.total}. {run.tail()}"


def test_a_missing_project_marker_asked_by_name_needs_the_strand_check():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        check_scheduled(copy.dry_run("results/copy_complete_all.txt", selected=PAIRED, strand_check=True), STRAND_JOBS)


def test_an_existing_project_marker_asked_by_name_is_not_written_again():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        copy.finish_project()
        before = copy.snapshot("results")
        run = copy.snakemake("results/copy_complete_all.txt", selected=PAIRED, strand_check=True)
        check_nothing_scheduled(run)
        assert copy.snapshot("results") == before, "The run changed the results folder."


def test_a_missing_strand_table_in_the_processing_folder_is_made_again():
    for missing in range(4):
        with WorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED], strand=True)
            copy.finish(PAIRED)
            os.remove(copy.path(f"processing/{PAIRED}/strand", copy.strand_files(PAIRED)[missing]))
            check_scheduled(copy.dry_run(selected=PAIRED, strand_check=True),
                            {"featurecounts_paired_strand_check": 1, "copy_results": 1})


def test_a_missing_rpkm_table_is_made_again_before_the_copy_although_its_flag_exists():
    for members, run_tag in (([PAIRED], PAIRED), ([PAIRED, PAIRED_2], "GROUP"), ([SINGLE], SINGLE), ([NANOPORE], NANOPORE)):
        kind = kind_of(members[0])
        for reads in ("all", "unique"):
            for strand_check in (True, False):
                with WorkflowCopy() as copy:
                    sheet = copy.write_sheet({member: "" if run_tag == member else run_tag for member in members})
                    copy.keep_processing(run_tag, members, strand=True)
                    if strand_check:
                        copy.finish(run_tag, kind)
                    os.remove(copy.path(f"processing/{run_tag}/{run_tag}_rpkm_{kind}_{reads}.txt"))
                    run = copy.dry_run(sheet=sheet, strand_check=strand_check)
                    check_scheduled(run, {f"rpkm_{kind}_{reads}": 1, "copy_results": 1, "copy_results_all": 1})
                    other = f"rpkm_{kind}_{'unique' if reads == 'all' else 'all'}"
                    unwanted = [rule for rule in run.jobs if rule == other or rule.startswith(("featurecounts", "merge_bams", "align"))]
                    assert not unwanted, f"The workflow makes files again that are there: {unwanted}. Jobs: {run.jobs}"


def check_stopped(copy, broken, folders, **settings):
    """Check that a real start stops, names each broken path and folder, and writes nothing"""
    before = copy.snapshot("results")
    # The target needs no pipeline tool. A start that is not stopped would finish quickly.
    run = copy.snakemake("results/copy_complete_all.txt", strand_check=True, **settings)
    assert run.code == 1, f"The workflow did not stop on the strand folder. {run.tail()}"
    assert not copy.exists("processing"), "The stopped run made the processing folder."
    assert copy.snapshot("results") == before, "The stopped run changed the results folder."
    assert BROKEN in run.errors, f"The message is not in the error stream. {run.tail()}"
    listed = re.findall(r"^  (\S+)$", run.errors, re.M)
    assert listed == broken + folders, f"The message names {listed}. Expected {broken + folders}."


def break_file(copy, path, how):
    os.remove(copy.path(path))
    if how == "empty":
        copy.put(path, "")
    elif how == "folder":
        os.mkdir(copy.path(path))


def test_a_strand_folder_with_a_missing_or_empty_file_stops_the_workflow():
    folder = f"results/{PAIRED}/strand"
    for name in WorkflowCopy.strand_files(PAIRED):
        for how in ("missing", "empty", "folder"):
            if how == "missing" and name == "strand_summary.tsv":
                continue  # without a summary the strand check is made again
            with WorkflowCopy() as copy:
                copy.finish(PAIRED, strand=True)
                copy.finish_project(strand_check=True)
                break_file(copy, f"{folder}/{name}", how)
                check_stopped(copy, [f"{folder}/{name}"], [folder], selected=PAIRED)


def test_moving_the_named_strand_folders_aside_lets_the_workflow_make_the_check_again():
    with WorkflowCopy() as copy:
        for sample in (PAIRED, SINGLE):
            copy.finish(sample, kind_of(sample), strand=True)
        copy.finish_project(strand_check=True)
        folders = [f"results/{sample}/strand" for sample in (PAIRED, SINGLE)]
        summary, table = f"{folders[0]}/strand_summary.tsv", f"{folders[1]}/{SINGLE}_counts_single_all_s2.txt"
        break_file(copy, summary, "empty")
        break_file(copy, table, "missing")
        check_stopped(copy, [summary, table], folders, selected=f"{PAIRED},{SINGLE}")
        for folder in folders:
            copy.move_aside(folder)
        check_scheduled(copy.dry_run(selected=f"{PAIRED},{SINGLE}", strand_check=True),
                        {"strand_check_summary": 2, "copy_results": 2, "copy_results_all": 1})


def test_a_path_that_must_be_the_strand_folder_but_is_not_stops_the_workflow():
    folder = f"results/{PAIRED}/strand"
    for how in ("file", "link that leads nowhere"):
        with WorkflowCopy() as copy:
            copy.finish(PAIRED)
            if how == "file":
                copy.put(folder)
            else:
                os.symlink("nowhere", copy.path(folder))
            check_stopped(copy, [folder], [folder], selected=PAIRED)
            copy.move_aside(folder)
            check_scheduled(copy.dry_run(selected=PAIRED, strand_check=True), STRAND_JOBS)


def test_a_broken_strand_folder_of_a_merged_group_is_named_once():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.finish("GROUP", strand=True)
        table = "results/GROUP/strand/GROUP_counts_paired_all_s1.txt"
        break_file(copy, table, "empty")
        check_stopped(copy, [table], ["results/GROUP/strand"], sheet=sheet)


def test_a_broken_strand_folder_does_not_stop_a_run_that_does_not_use_it():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strand=True)
        break_file(copy, f"results/{PAIRED}/strand/strand_summary.tsv", "empty")
        check_scheduled(copy.dry_run(selected=SINGLE, strand_check=True), STRAND_JOBS)
        check_nothing_scheduled(copy.dry_run(selected=PAIRED))


def test_temporary_files_of_a_stopped_copy_do_not_stop_the_workflow():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strand=True)
        for name in copy.strand_files(PAIRED):
            copy.put(f"results/{PAIRED}/strand/{name}.part", "")
        check_nothing_scheduled(copy.dry_run(selected=PAIRED, strand_check=True))


def test_a_job_process_does_not_stop_on_a_strand_folder_that_the_running_workflow_replaces():
    folder = "results/SRA_SAMPLE/strand"
    with WorkflowCopy() as copy:
        run = copy.run_job_process(f"mkdir -p {folder}; echo summary > {folder}/strand_summary.tsv", strand_check=True)
        assert run.code == 0 and copy.exists("processing/SRA_SAMPLE/sra_download/.validated"), f"The job did not run. {run.tail()}"
        # The same folder stops a new start, so the job process did skip the check.
        run = copy.dry_run(sheet="sra.csv", strand_check=True)
        assert run.code == 1 and BROKEN in run.text, f"The folder of this test does not stop a new start. {run.tail()}"


def way_with_the_old_value(value, samples=None, result="then adds the strand check and writes the other results again",
                           targets_of=None, marker=None, processing=None):
    """Return the line of the message that offers the strandedness of the old counts.

    marker and processing are the paths that the user must move aside first.
    """
    line = f"  - Set strandedness to {value}{f' and selected_samples to {samples}' if samples else ''}."
    if targets_of:
        line += f" Name only targets of {targets_of}."
    if marker:
        line += f" Move {marker} aside, because the workflow does not make a missing result again while copy_complete.txt exists."
    if processing:
        line += f" Move {processing} aside, because the counts there do not have strandedness {value}."
    return f"{line} The run {result}, and the counts keep strandedness {value}."


# The effect of the old strandedness when the results lack no strand check, and for a target name
MISSING = {"result": "then makes the missing results"}
BY_NAME = {"result": "can then copy the results again"}


def way_without_the_target_name(value, run_tag, samples=None):
    """Return the line that offers the old strandedness when the processing folder has no counts to copy with it"""
    return (f"  - Set strandedness to {value}{f' and selected_samples to {samples}' if samples else ''}. Leave the target name out, "
            f"because processing/{run_tag} does not hold the two count tables with strandedness {value}. "
            f"The counts in the results then keep strandedness {value}.")


def check_counts_not_replaced(copy, run_tags, tables, ways, *options, without_a_value=(), by_name=False, moved_too=(),
                              select="", **settings):
    """Check that a start stops on count tables in the results, names tables and ways out, and changes no file.

    tables maps the path of each table to its strandedness, or to None when it is not clear.
    by_name says that a target name, and not the start check, leads to the stop. moved_too are
    processing folders to move aside together with the results folders of without_a_value.
    select is the sentence that asks to select more samples.
    """
    settings = {"strand_check": True, **settings}
    before = copy.snapshot(".")
    run = copy.snakemake(*options, **settings)
    after = copy.snapshot(".")
    # Snakemake 9.16 makes a log of its own before it reads the Snakefile. Only a new log may appear.
    logs = re.compile(r"\.snakemake(/log(/[^/]+\.snakemake\.log)?)?")
    if by_name:
        # Snakemake makes the folders for its records before it builds the job graph.
        logs = re.compile(r"\.snakemake(/[^/]+|/log/[^/]+\.snakemake\.log)?")
    changed = [path for path, held in after.items()
               if before.get(path, "missing") != held and (path in before or not logs.fullmatch(path))]
    lost = set(before) - set(after)
    assert run.code == 1, f"The workflow did not stop on the counts in the results. {run.tail()}"
    assert not changed and not lost, f"The stopped start changed {changed} and removed {lost}."
    expected = [f"ERROR: {FINISHED_COUNTS}: {', '.join(run_tags)}.",
                f"This run asks for strandedness {settings.get('strandedness', 0)}. The results hold these count tables:"]
    for path, value in tables.items():
        expected.append(f"  The first line of {path} does not say with which strandedness it was made." if value is None
                        else f"  {path} was made with strandedness {value}.")
    if by_name:
        expected += ["A target that you named lets the workflow copy new results over these tables. The workflow stopped before the "
                     "first job, and the results stay as they are. You can go on in one of these ways:", *ways,
                     NEW_FOLDERS_BY_NAME.replace("The old", f"{select}The old")]
    else:
        expected += ["The workflow stopped before it changed the results or the processing folder. You can go on in one of these ways:",
                     *ways, NEW_FOLDERS]
    if without_a_value:
        folders = ", ".join([*(f"results/{run_tag}" for run_tag in without_a_value), *moved_too])
        expected.append(f"No single strandedness fits the count tables of {', '.join(without_a_value)}. Use a new results_dir "
                        f"for these run tags, or move these folders aside and run the workflow again: {folders}. "
                        f"{select}The workflow then makes their results with strandedness {settings.get('strandedness', 0)}.")
    assert "Traceback" not in run.text and "Exception" not in run.text, f"The message comes with a Python error. {run.tail()}"
    assert "\n".join(expected) in run.errors, "The message differs from:\n" + "\n".join(expected) + f"\n{run.tail()}"


def result_tables(run_tag, kind, *values):
    """Return {path: strandedness} for the two count tables in the results of a run tag"""
    values = values * 2 if len(values) == 1 else values
    return {f"results/{run_tag}/{run_tag}_counts_{kind}_{reads}.txt": value for reads, value in zip(("all", "unique"), values)}


# A target that needs no pipeline tool, so that a start that is not stopped finishes quickly
QUICK_TARGET = "processing/reference/strand_genome.1.bt2"


def test_finished_counts_of_another_strandedness_stop_the_strand_check():
    for sample in (PAIRED, SINGLE, NANOPORE):
        for made_with, asked in ((2, 0), (0, 1), (1, 2)):
            with WorkflowCopy() as copy:
                copy.finish(sample, kind_of(sample), strandedness=made_with)
                copy.finish_project()
                for options in ((QUICK_TARGET,), ("--dry-run",), ("--unlock",)):
                    check_counts_not_replaced(copy, [sample], result_tables(sample, kind_of(sample), made_with),
                                              [way_with_the_old_value(made_with)], *options, selected=sample, strandedness=asked)


def test_a_finished_group_of_another_strandedness_stops_the_strand_check():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.finish("GROUP", strandedness=2)
        check_counts_not_replaced(copy, ["GROUP"], result_tables("GROUP", "paired", 2), [way_with_the_old_value(2)],
                                  QUICK_TARGET, sheet=sheet)
        check_scheduled(copy.dry_run(sheet=sheet, strand_check=True, strandedness=2), {"merge_bams": 1, **STRAND_JOBS})


def test_the_old_strandedness_lets_the_strand_check_run_and_keeps_the_counts():
    for sample, made_with, asked in ((PAIRED, 2, 0), (PAIRED, 0, 1), (SINGLE, 2, 0)):
        kind = kind_of(sample)
        with WorkflowCopy() as copy:
            copy.finish(sample, kind, strandedness=made_with)
            copy.finish_project()
            settings = {"selected": sample, "strand_check": True, "strandedness": made_with}
            # After a cleanup the counts are made again from the reads, with the old strandedness.
            check_scheduled(copy.dry_run(**settings), {"merge_bams": 1, f"featurecounts_{kind}_all": 1, **STRAND_JOBS})
            # With kept processing files the run needs no pipeline tool. These files fit the old counts,
            # so the message must not ask the user to move them.
            copy.keep_processing(sample, [sample], strand=True, strandedness=made_with)
            check_counts_not_replaced(copy, [sample], result_tables(sample, kind, made_with), [way_with_the_old_value(made_with)],
                                      QUICK_TARGET, selected=sample, strandedness=asked)
            run = copy.snakemake(**settings)
            assert run.code == 0, f"The run with the old strandedness failed. {run.tail()}"
            assert copy.exists(f"results/{sample}/strand/strand_summary.tsv"), "The run did not add the strand check."
            for path in result_tables(sample, kind, made_with):
                assert copy.read(path) == count_table(made_with), f"{path} was not made with strandedness {made_with}."
            check_nothing_scheduled(copy.dry_run(**settings))


def test_new_folders_let_the_run_go_on_and_keep_the_old_results():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strandedness=2)
        copy.finish_project()
        # A new results_dir is enough when the processing folder was cleaned up or fits the request.
        settings = {"selected": PAIRED, "strand_check": True, "results": "new_results"}
        check_scheduled(copy.dry_run(**settings), {"copy_local_paired_files": 1, "featurecounts_paired_all": 1, **STRAND_JOBS})
        shutil.rmtree(copy.path("processing"))
        copy.keep_processing(PAIRED, [PAIRED], strand=True)
        old = copy.snapshot("results")
        check_counts_not_replaced(copy, [PAIRED], result_tables(PAIRED, "paired", 2),
                                  [way_with_the_old_value(2, processing=f"processing/{PAIRED}")], QUICK_TARGET, selected=PAIRED)
        run = copy.snakemake(**settings)
        assert run.code == 0, f"The run with a new results_dir failed. {run.tail()}"
        assert copy.read(f"new_results/{PAIRED}/{PAIRED}_counts_paired_all.txt") == count_table(0), "The new results lack the counts."
        assert copy.snapshot("results") == old, "The run changed the old results."
    with WorkflowCopy() as copy:
        # Processing files of the old run were kept, so the run needs both new folders.
        copy.finish(PAIRED, strandedness=2)
        copy.keep_processing(PAIRED, [PAIRED], strandedness=2)
        settings = {"selected": PAIRED, "strand_check": True, "results": "new_results"}
        assert copy.dry_run(**settings).code == 1, "The kept processing files of this test do not stop the workflow."
        old = copy.snapshot("results"), copy.snapshot("processing")
        run = copy.dry_run(processing="new_processing", **settings)
        check_scheduled(run, {"copy_local_paired_files": 1, "featurecounts_paired_all": 1, **STRAND_JOBS})
        assert (copy.snapshot("results"), copy.snapshot("processing")) == old, "The run changed the old folders."


def test_an_unclear_or_disagreeing_count_table_in_the_results_stops_the_run_until_new_or_moved_results_folders():
    cases = [  # text of the two tables, their strandedness
        ((count_table(0), ""), (0, None)),
        ((count_table(2)[:60], count_table(0)), (None, 0)),
        (("Geneid\tChr\n", "Geneid\tChr\n"), (None, None)),
        ((count_table(0), count_table(2)), (0, 2)),
        ((count_table(2), count_table(1)), (2, 1)),
        ((None, count_table(0)), (None, 0)),
    ]
    for texts, values in cases:
        with WorkflowCopy() as copy:
            copy.finish(PAIRED)
            tables = result_tables(PAIRED, "paired", *values)
            for path, text in zip(tables, texts):
                if text is None:
                    os.remove(copy.path(path))
                    os.mkdir(copy.path(path))
                else:
                    copy.put(path, text)
            check_counts_not_replaced(copy, [PAIRED], tables, [], QUICK_TARGET, without_a_value=[PAIRED], selected=PAIRED)
            old = copy.snapshot("results")
            check_scheduled(copy.dry_run(selected=PAIRED, strand_check=True, results="new_results"), STRAND_JOBS)
            assert copy.snapshot("results") == old, "The run changed the old results."
            os.rename(copy.path(f"results/{PAIRED}"), copy.path("moved_aside"))
            moved = copy.snapshot("moved_aside")
            check_scheduled(copy.dry_run(selected=PAIRED, strand_check=True),
                            {"copy_local_paired_files": 1, "featurecounts_paired_all": 1, **STRAND_JOBS})
            assert copy.snapshot("moved_aside") == moved, "The run changed the folder that was moved aside."


def test_one_count_table_that_is_left_in_the_results_is_checked():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strandedness=2, sample_marker=False)
        os.remove(copy.path(f"results/{PAIRED}/{PAIRED}_counts_paired_unique.txt"))
        path = f"results/{PAIRED}/{PAIRED}_counts_paired_all.txt"
        # The sample is not finished, so it is processed with the strand check off too.
        for strand_check in (False, True):
            check_counts_not_replaced(copy, [PAIRED], {path: 2}, [way_with_the_old_value(2, **({} if strand_check else MISSING))],
                                      QUICK_TARGET, selected=PAIRED, strand_check=strand_check)
            check_scheduled(copy.dry_run(selected=PAIRED, strand_check=strand_check, strandedness=2), {"copy_results": 1})


def test_run_tags_of_different_strandedness_are_named_with_the_samples_to_select():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({SINGLE: "", **GROUP, SINGLE_2: "", NANOPORE: ""})
        copy.finish("GROUP", strandedness=2)
        copy.finish(SINGLE, "single", strandedness=1)
        copy.finish(SINGLE_2, "single")
        ways = [way_with_the_old_value(1, SINGLE), way_with_the_old_value(2, f"{PAIRED},{PAIRED_2}")]
        tables = {**result_tables(SINGLE, "single", 1), **result_tables("GROUP", "paired", 2)}
        check_counts_not_replaced(copy, [SINGLE, "GROUP"], tables, ways, QUICK_TARGET, sheet=sheet)
        for value, selected in ((1, SINGLE), (2, f"{PAIRED},{PAIRED_2}"), (0, f"{SINGLE_2},{NANOPORE}")):
            run = copy.dry_run(sheet=sheet, strand_check=True, strandedness=value, selected=selected)
            check_scheduled(run, {"strand_check_summary": 2 if value == 0 else 1})
        # An unclear table does not take the way with the old value from the other run tags.
        copy.put(f"results/{SINGLE}/{SINGLE}_counts_single_all.txt", "")
        tables[f"results/{SINGLE}/{SINGLE}_counts_single_all.txt"] = None
        check_counts_not_replaced(copy, [SINGLE, "GROUP"], tables, ways[1:], QUICK_TARGET, without_a_value=[SINGLE], sheet=sheet)


def test_finished_counts_of_the_requested_strandedness_and_results_without_counts_go_on():
    for strandedness in (0, 1, 2):
        for sample in (PAIRED, SINGLE):
            with WorkflowCopy() as copy:
                copy.finish(sample, kind_of(sample), strandedness=strandedness)
                settings = {"selected": sample, "strand_check": True, "strandedness": strandedness}
                check_scheduled(copy.dry_run(**settings), STRAND_JOBS)
                for path in result_tables(sample, kind_of(sample), 0):
                    os.remove(copy.path(path))
                check_scheduled(copy.dry_run(**settings), {"copy_results": 1})


def marker_and_summary(run_tag):
    return f"results/{run_tag}/copy_complete.txt", f"results/{run_tag}/strand/strand_summary.tsv"


def finish_with_newer_processing_files(copy, run_tag, members, made_with, processing_with):
    """Write a finished run tag with its strand check, and newer processing files that may have another strandedness"""
    copy.finish(run_tag, kind_of(members[0]), strand=True, strandedness=made_with)
    copy.finish_project(strand_check=True)
    copy.keep_processing(run_tag, members, strand=True, strandedness=processing_with)


# Run tags with their members, as a target name can ask for them
NAMED = (([PAIRED], PAIRED), ([SINGLE], SINGLE), ([NANOPORE], NANOPORE), ([PAIRED, PAIRED_2], "GROUP"))


def test_a_finished_run_tag_asked_by_name_keeps_counts_of_another_strandedness():
    for members, run_tag in NAMED:
        for made_with, asked in ((2, 0), (0, 1)):
            with WorkflowCopy() as copy:
                sheet = copy.write_sheet({member: "" if run_tag == member else run_tag for member in members})
                finish_with_newer_processing_files(copy, run_tag, members, made_with, asked)
                marker, summary = marker_and_summary(run_tag)
                way = way_without_the_target_name(made_with, run_tag)
                for options in ((marker,), (summary,), (marker, summary), ("--dry-run", marker), ("--dry-run", summary),
                                ("--touch", marker)):
                    check_counts_not_replaced(copy, [run_tag], result_tables(run_tag, kind_of(members[0]), made_with), [way],
                                              *options, by_name=True, sheet=sheet, strandedness=asked)
                # Snakemake 9.27 unlocks before it builds the job graph, so the check does not run there.
                # Older versions stop. With both, the unlock leaves the results as they are.
                old = copy.snapshot("results")
                unlock = copy.snakemake("--unlock", marker, sheet=sheet, strandedness=asked, strand_check=True)
                stopped = unlock.code == 1 and FINISHED_COUNTS in unlock.errors
                assert stopped or unlock.code == 0, f"The unlock with a target name failed in another way. {unlock.tail()}"
                assert copy.snapshot("results") == old, "The unlock with a target name changed the results."
                # The strand check changes what is finished, but not the protection of the counts.
                check_counts_not_replaced(copy, [run_tag], result_tables(run_tag, kind_of(members[0]), made_with), [way],
                                          marker, by_name=True, sheet=sheet, strandedness=asked, strand_check=False)


def test_a_finished_run_tag_asked_by_name_with_its_strandedness_is_copied_again():
    for members, run_tag in NAMED:
        for strandedness in (0, 2):
            for target in marker_and_summary(run_tag):
                with WorkflowCopy() as copy:
                    sheet = copy.write_sheet({member: "" if run_tag == member else run_tag for member in members})
                    finish_with_newer_processing_files(copy, run_tag, members, strandedness, strandedness)
                    run = copy.snakemake(target, sheet=sheet, strand_check=True, strandedness=strandedness)
                    check_scheduled(run, {"copy_results": 1})
                    for path in result_tables(run_tag, kind_of(members[0]), 0):
                        assert copy.read(path) == count_table(strandedness), f"The run did not copy {path}."


def test_the_old_strandedness_without_the_target_name_keeps_the_results():
    for members, run_tag in NAMED:
        with WorkflowCopy() as copy:
            sheet = copy.write_sheet({member: "" if run_tag == member else run_tag for member in members})
            finish_with_newer_processing_files(copy, run_tag, members, 2, 0)
            before = copy.snapshot("results")
            run = copy.snakemake(sheet=sheet, strand_check=True, strandedness=2)
            check_nothing_scheduled(run)
            assert copy.snapshot("results") == before, "The run changed the results."


def test_the_old_strandedness_lets_a_target_name_copy_processing_files_that_fit():
    with WorkflowCopy() as copy:
        # The other sample has results of its own strandedness, so the message names what to select.
        copy.finish(SINGLE, "single", strand=True, strandedness=1)
        finish_with_newer_processing_files(copy, PAIRED, [PAIRED], 2, 2)
        for target in marker_and_summary(PAIRED):
            way = way_with_the_old_value(2, PAIRED, targets_of=PAIRED, **BY_NAME)
            check_counts_not_replaced(copy, [PAIRED], result_tables(PAIRED, "paired", 2), [way], target, by_name=True,
                                      selected=f"{PAIRED},{SINGLE}")
        run = copy.snakemake(target, selected=PAIRED, strand_check=True, strandedness=2)
        check_scheduled(run, {"copy_results": 1})
        assert copy.read(f"results/{PAIRED}/{PAIRED}_counts_paired_all.txt") == count_table(2), "The counts lost their strandedness."


def test_new_folders_let_a_run_with_a_target_name_go_on():
    with WorkflowCopy() as copy:
        finish_with_newer_processing_files(copy, PAIRED, [PAIRED], 2, 0)
        old = copy.snapshot("results")
        for number, target in enumerate(marker_and_summary(PAIRED)):
            settings = {"selected": PAIRED, "strand_check": True, "results": f"new_results_{number}"}
            new_target = target.replace("results", settings["results"], 1)
            run = copy.dry_run(new_target, processing="new_processing", **settings)
            check_scheduled(run, {"copy_local_paired_files": 1, "featurecounts_paired_all": 1, "copy_results": 1})
            run = copy.snakemake(new_target, **settings)
            check_scheduled(run, {"copy_results": 1})
            assert copy.exists(new_target), "The run did not make the target."
        assert copy.snapshot("results") == old, "The runs changed the old results."


def test_unclear_or_disagreeing_tables_stop_a_target_name_until_the_named_folders_are_moved():
    cases = [((count_table(0), ""), (0, None)), ((count_table(0), count_table(2)), (0, 2))]
    for texts, values in cases:
        for processing_with in (0, 2):
            with WorkflowCopy() as copy:
                copy.finish(PAIRED, strand=True)
                tables = result_tables(PAIRED, "paired", *values)
                for path, text in zip(tables, texts):
                    copy.put(path, text)
                copy.keep_processing(PAIRED, [PAIRED], strand=True, strandedness=processing_with)
                moved_too = [f"processing/{PAIRED}"] if processing_with else []
                for target in marker_and_summary(PAIRED):
                    check_counts_not_replaced(copy, [PAIRED], tables, [], target, by_name=True, without_a_value=[PAIRED],
                                              moved_too=moved_too, selected=PAIRED)
                for folder in (f"results/{PAIRED}", *moved_too):
                    copy.move_aside(folder)
                check_scheduled(copy.dry_run(target, selected=PAIRED, strand_check=True), {"copy_results": 1})
                if not moved_too:
                    check_scheduled(copy.snakemake(target, selected=PAIRED, strand_check=True), {"copy_results": 1})
                    assert copy.read(list(tables)[1]) == count_table(0), "The run did not make the counts again."


def test_a_target_name_of_a_run_tag_that_is_not_selected_keeps_counts_of_another_strandedness():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({SINGLE: "", **GROUP})
        finish_with_newer_processing_files(copy, "GROUP", [PAIRED, PAIRED_2], 2, 0)
        settings = {"by_name": True, "sheet": sheet, "selected": SINGLE, "select": "Select the samples of GROUP too. "}
        tables = result_tables("GROUP", "paired", 2)
        for target in marker_and_summary("GROUP"):
            check_counts_not_replaced(copy, ["GROUP"], tables, [way_without_the_target_name(2, "GROUP", "the samples of GROUP")],
                                      target, **settings)
        select_group = {"sheet": sheet, "selected": f"{PAIRED},{PAIRED_2}", "strand_check": True}
        check_nothing_scheduled(copy.dry_run(strandedness=2, **select_group))
        run = copy.dry_run(target.replace("results", "new_results", 1), results="new_results", processing="new_processing", **select_group)
        check_scheduled(run, {"copy_local_paired_files": 2, "featurecounts_paired_all": 1, "copy_results": 1})
        # Processing files of a third strandedness are moved aside together with unclear results.
        table = "results/GROUP/GROUP_counts_paired_all.txt"
        copy.put(table, "")
        check_counts_not_replaced(copy, ["GROUP"], {**tables, table: None}, [], target, without_a_value=["GROUP"],
                                  moved_too=["processing/GROUP"], strandedness=1, **settings)
        copy.move_aside("results/GROUP")
        copy.move_aside("processing/GROUP")
        check_scheduled(copy.dry_run(target, strandedness=1, **select_group), {"featurecounts_paired_all": 1, "copy_results": 1})


def test_a_target_name_next_to_a_new_sample_does_not_hide_counts_of_another_strandedness():
    with WorkflowCopy() as copy:
        finish_with_newer_processing_files(copy, PAIRED, [PAIRED], 2, 0)
        way = way_without_the_target_name(2, PAIRED, PAIRED)
        # The rule all brings a job that needs the project marker. Such a job must not hide the stop.
        for target in marker_and_summary(PAIRED):
            for options in ((target,), ("--dry-run", "all", target), ("--dry-run", "copy_results_all", target)):
                check_counts_not_replaced(copy, [PAIRED], result_tables(PAIRED, "paired", 2), [way], *options, by_name=True,
                                          selected=f"{PAIRED},{SINGLE}")
        # Without the target name the project copy takes in the new sample only.
        for target in ("all", "copy_results_all"):
            check_scheduled(copy.dry_run(target, selected=f"{PAIRED},{SINGLE}", strand_check=True), {"copy_results": 1})


def test_a_target_name_with_results_that_are_up_to_date_stops_on_another_strandedness():
    with WorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED], strand=True, strandedness=2)
        copy.finish(PAIRED, strand=True, strandedness=2)
        marker = marker_and_summary(PAIRED)[0]
        check_nothing_scheduled(copy.dry_run(marker, selected=PAIRED, strand_check=True, strandedness=2))
        check_counts_not_replaced(copy, [PAIRED], result_tables(PAIRED, "paired", 2), [way_with_the_old_value(2, **BY_NAME)], marker,
                                  by_name=True, selected=PAIRED)


def test_a_stop_on_a_target_name_after_a_cleanup_adds_only_the_reference_files():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strand=True, strandedness=2)
        before = copy.snapshot("results")
        run = copy.snakemake(marker_and_summary(PAIRED)[0], selected=PAIRED, strand_check=True)
        assert run.code == 1 and FINISHED_COUNTS in run.errors, f"The workflow did not stop. {run.tail()}"
        assert copy.snapshot("results") == before, "The stopped run changed the results."
        made = set(copy.snapshot("processing"))
        reference = {"processing/reference", "processing/reference/strand_genome.fa", "processing/reference/strand_annotation.gtf"}
        assert made == reference, f"The stopped run made {made - reference} in the processing folder."


def check_target_refused(copy, target, sentences, *options, **settings):
    """Check that a run with a target name and cleanup stops with the sentences and leaves the results and the processing files"""
    before = copy.snapshot("results"), {path: held for path, held in copy.snapshot("processing").items() if "/reference" not in path}
    for start in (("-f", target), ("--dry-run", target), ("--unlock", target)):
        run = copy.snakemake(*start, *options, cleanup=True, **settings)
        after = copy.snapshot("results"), {path: held for path, held in copy.snapshot("processing").items() if "/reference" not in path}
        assert after == before, f"The run with {start} changed the results or the processing files. {run.tail()}"
        if start[0] == "--unlock" and run.code == 0:
            continue  # Some versions of Snakemake unlock before they build the job graph.
        assert run.code == 1, f"The run with {start} does not stop. {run.tail()}"
        for sentence in sentences:
            assert sentence in run.errors, f"The message does not say '{sentence}'. {run.tail()}"
        assert "Traceback" not in run.text, run.tail()


def test_a_target_name_of_a_group_that_is_not_selected_stops_and_keeps_the_processing_files():
    message = ("ERROR: Cannot copy the results of GROUP. None of the selected samples belongs to it. Add all samples of GROUP to "
               "selected_samples, or leave the target name out.")
    for merged in ([PAIRED, PAIRED_2], [PAIRED]):
        with WorkflowCopy() as copy:
            sheet = copy.write_sheet({SINGLE: "", **GROUP})
            copy.keep_processing("GROUP", [PAIRED, PAIRED_2], strand=True, merged=merged)
            for target in marker_and_summary("GROUP"):
                check_target_refused(copy, target, [message], sheet=sheet, selected=SINGLE, strand_check=True)
            # Both ways out of the message
            check_scheduled(copy.dry_run(sheet=sheet, selected=SINGLE, strand_check=True), {"copy_results": 1})
            if merged == [PAIRED, PAIRED_2]:
                run = copy.snakemake(target, sheet=sheet, selected=f"{PAIRED},{PAIRED_2}", strand_check=True)
                check_scheduled(run, {"copy_results": 1})
                assert copy.exists(target), f"The run did not make the target. {run.tail()}"


def test_a_target_name_that_has_no_results_of_its_own_stops():
    # A member of a group has its results under the name of the group.
    for name in (PAIRED, "MISSPELT"):
        with WorkflowCopy() as copy:
            sheet = copy.write_sheet(GROUP)
            copy.keep_processing(name, [PAIRED], strand=True)
            message = (f"ERROR: Cannot copy the results of {name}. No sample or merged group of the sample sheet has results with this name. "
                       "The results of a merged group have the name of its run tag. Correct the target name, or leave it out.")
            check_target_refused(copy, f"results/{name}/copy_complete.txt", [message], sheet=sheet)
            check_scheduled(copy.dry_run(sheet=sheet), {"copy_results": 1})
            check_scheduled(copy.dry_run("results/GROUP/copy_complete.txt", sheet=sheet), {"copy_results": 1})


def test_a_target_name_of_a_finished_group_stops_on_a_kept_merge_of_other_samples():
    for merged in ([PAIRED], [PAIRED, PAIRED_2, SINGLE]):
        with WorkflowCopy() as copy:
            sheet = copy.write_sheet(GROUP)
            copy.finish("GROUP", strand=True)
            copy.keep_processing("GROUP", [PAIRED, PAIRED_2], strand=True, merged=merged)
            settings = {"sheet": sheet, "strand_check": True}
            for target in marker_and_summary("GROUP"):
                check_target_refused(copy, target, ["ERROR: Cannot reuse the merged alignments of these run tags:",
                                                    "The processing folder holds a merge of"], **settings)
            check_nothing_scheduled(copy.dry_run(**settings))


def test_a_target_name_of_a_finished_sample_stops_on_kept_counts_of_another_strandedness():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strand=True)
        copy.keep_processing(PAIRED, [PAIRED], strand=True, strandedness=2)
        settings = {"selected": PAIRED, "strand_check": True}
        for target in marker_and_summary(PAIRED):
            check_target_refused(copy, target, [f"ERROR: Cannot reuse the counts of these run tags: {PAIRED}."], **settings)
        check_nothing_scheduled(copy.dry_run(**settings))
        copy.move_aside(f"processing/{PAIRED}")
        copy.move_aside("results")
        check_scheduled(copy.dry_run(target, **settings), {"copy_results": 1})


def test_the_process_of_a_copy_job_does_not_stop_on_counts_that_the_running_workflow_replaces():
    with WorkflowCopy() as copy:
        finish_with_newer_processing_files(copy, PAIRED, [PAIRED], 0, 0)
        table = f"results/{PAIRED}/{PAIRED}_counts_paired_all.txt"
        copy.put(table, "")  # as a first attempt of the job leaves it when it is killed during the copy
        marker = marker_and_summary(PAIRED)[0]
        # The same table stops a start by the user.
        run = copy.dry_run(marker, selected=PAIRED, strand_check=True)
        assert run.code == 1 and FINISHED_COUNTS in run.errors, f"The table of this test does not stop a new start. {run.tail()}"
        # A cluster executor starts the process of a job with these options.
        run = copy.snakemake("--mode", "remote", "--target-jobs", f"copy_results:run_tag={PAIRED}", "--allowed-rules", "copy_results",
                             "--nolock", selected=PAIRED, strand_check=True)
        assert run.code == 0 and copy.read(table) == count_table(0), f"The job did not copy the counts. {run.tail()}"


def finish_and_lose(copy, run_tag, members, strand, lost, processing_with=2):
    """Write a finished run tag with strandedness 2 that lost one result.

    The results are newer than the processing files, as after a real run. Newer processing files
    would make Snakemake copy again, also when the markers exist.
    """
    copy.keep_processing(run_tag, members, strand=True, strandedness=processing_with)
    copy.finish(run_tag, kind_of(members[0]), strand=strand, strandedness=2)
    copy.finish_project(strand_check=strand)
    os.remove(copy.path(lost))


def test_the_advice_for_a_lost_result_brings_it_back():
    for members, run_tag in NAMED:
        lost_files = [f"results/{run_tag}/{WorkflowCopy.main_files(run_tag, kind_of(members[0]))[number]}" for number in (1, 3, 4)]
        for lost in lost_files if run_tag == PAIRED else lost_files[:1]:
            for strand_check in (False, True):
                with WorkflowCopy() as copy:
                    sheet = copy.write_sheet({member: "" if run_tag == member else run_tag for member in members})
                    finish_and_lose(copy, run_tag, members, strand_check, lost)
                    marker = marker_and_summary(run_tag)[0]
                    tables = result_tables(run_tag, kind_of(members[0]), 2)
                    tables.pop(lost, None)
                    check_counts_not_replaced(copy, [run_tag], tables, [way_with_the_old_value(2, marker=marker, **MISSING)],
                                              QUICK_TARGET, sheet=sheet, strand_check=strand_check)
                    settings = {"sheet": sheet, "strand_check": strand_check, "strandedness": 2}
                    # Only the marker hides the lost file. The next assertion shows that this step is needed.
                    run = copy.snakemake(**settings)
                    assert run.code == 0 and not copy.exists(lost), f"The file of this test comes back without the advice. {run.tail()}"
                    copy.move_aside(marker)
                    run = copy.snakemake(**settings)
                    check_scheduled(run, {"copy_results": 1})
                    assert copy.exists(lost), f"The run after the advice did not make {lost}. {run.tail()}"
                    assert copy.exists(marker), "The run did not write the sample marker."
                    for path in result_tables(run_tag, kind_of(members[0]), 2):
                        assert copy.read(path) == count_table(2), f"{path} was not made with strandedness 2."
                    check_nothing_scheduled(copy.dry_run(**settings))


def test_the_advice_for_a_lost_result_and_a_missing_strand_summary_brings_both_back():
    with WorkflowCopy() as copy:
        lost = f"results/{PAIRED}/{PAIRED}_unique.bw"
        finish_and_lose(copy, PAIRED, [PAIRED], False, lost)
        check_counts_not_replaced(copy, [PAIRED], result_tables(PAIRED, "paired", 2), [way_with_the_old_value(2)], QUICK_TARGET, selected=PAIRED)
        run = copy.snakemake(selected=PAIRED, strand_check=True, strandedness=2)
        check_scheduled(run, {"copy_results": 1})
        assert copy.exists(lost) and copy.exists(marker_and_summary(PAIRED)[1]), f"The run did not make both files. {run.tail()}"
        assert copy.read(f"results/{PAIRED}/{PAIRED}_counts_paired_all.txt") == count_table(2), "The counts lost their strandedness."


def test_the_advice_for_a_lost_result_names_processing_files_of_another_strandedness():
    with WorkflowCopy() as copy:
        lost = f"results/{PAIRED}/{PAIRED}_unique.bw"
        finish_and_lose(copy, PAIRED, [PAIRED], True, lost, processing_with=0)
        marker, folder = marker_and_summary(PAIRED)[0], f"processing/{PAIRED}"
        check_counts_not_replaced(copy, [PAIRED], result_tables(PAIRED, "paired", 2),
                                  [way_with_the_old_value(2, marker=marker, processing=folder, **MISSING)], QUICK_TARGET, selected=PAIRED)
        settings = {"selected": PAIRED, "strand_check": True, "strandedness": 2}
        copy.move_aside(marker)
        assert copy.dry_run(**settings).code == 1, "The processing files of this test do not stop the workflow."
        copy.move_aside(folder)
        check_scheduled(copy.dry_run(**settings), {"featurecounts_paired_all": 1, "copy_results": 1})


def test_the_advice_names_only_the_markers_that_hide_a_lost_result():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({PAIRED: "", SINGLE: "", SINGLE_2: "", PAIRED_2: ""})
        lost = {sample: f"results/{sample}/{sample}_unique.bw" for sample in (PAIRED, SINGLE, SINGLE_2)}
        finish_and_lose(copy, PAIRED, [PAIRED], True, lost[PAIRED])
        finish_and_lose(copy, SINGLE, [SINGLE], True, lost[SINGLE])
        os.remove(copy.path(marker_and_summary(SINGLE)[0]))
        finish_and_lose(copy, SINGLE_2, [SINGLE_2], False, lost[SINGLE_2])
        # The samples share the reference. Its files must be older than the files of the first sample.
        for name in os.listdir(copy.path("processing/reference")):
            os.utime(copy.path("processing/reference", name), (copy.start, copy.start))
        tables = {}
        for sample in lost:
            tables.update(result_tables(sample, kind_of(sample), 2))
        ways = [way_with_the_old_value(2, f"{PAIRED},{SINGLE}", marker=marker_and_summary(PAIRED)[0], **MISSING),
                way_with_the_old_value(2, SINGLE_2)]
        check_counts_not_replaced(copy, list(lost), tables, ways, QUICK_TARGET, sheet=sheet)
        copy.move_aside(marker_and_summary(PAIRED)[0])
        for selected in (f"{PAIRED},{SINGLE}", SINGLE_2):
            run = copy.snakemake(sheet=sheet, selected=selected, strand_check=True, strandedness=2)
            check_scheduled(run, {"copy_results": 2 if "," in selected else 1})
        left = [path for path in lost.values() if not copy.exists(path)]
        assert not left, f"The runs did not make {left}."


def test_a_skipped_sample_with_counts_of_another_strandedness_does_not_stop_the_run():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strandedness=2)
        copy.finish(SINGLE, "single", strand=True, strandedness=1)
        # A skipped sample is not read, so an unclear table does not stop the run either.
        copy.put(f"results/{SINGLE}/{SINGLE}_counts_single_unique.txt", "")
        before = copy.snapshot("results")
        check_nothing_scheduled(copy.dry_run(selected=f"{PAIRED},{SINGLE}"))
        check_scheduled(copy.dry_run(selected=f"{PAIRED},{SINGLE},{NANOPORE}"), {"copy_results": 1})
        check_scheduled(copy.dry_run(selected=f"{SINGLE},{NANOPORE}", strand_check=True), {"copy_results": 1})
        assert copy.snapshot("results") == before, "The runs changed the results."


def test_a_locked_folder_is_unlocked_with_the_old_strandedness():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strandedness=2)
        copy.keep_processing(PAIRED, [PAIRED], strand=True, strandedness=2)
        old = {"selected": PAIRED, "strand_check": True, "strandedness": 2}
        run = copy.snakemake(hook=("Copying results for", kill_before("mkdir*")), **old)
        assert run.code != 0 and os.listdir(copy.path(".snakemake/locks")), f"The killed run left no lock. {run.tail()}"
        check_counts_not_replaced(copy, [PAIRED], result_tables(PAIRED, "paired", 2), [way_with_the_old_value(2)],
                                  "--unlock", selected=PAIRED)
        run = copy.snakemake("--unlock", **old)
        # Snakemake removes the folder of the locks when it unlocks.
        locks = copy.snapshot(".snakemake/locks")
        assert run.code == 0 and not locks, f"The folder is still locked. {run.tail()}"
        run = copy.snakemake("--rerun-incomplete", **old)
        assert run.code == 0 and copy.exists(f"results/{PAIRED}/strand/strand_summary.tsv"), run.tail()


def test_a_job_process_does_not_stop_on_counts_that_the_running_workflow_replaces():
    table = "results/SRA_SAMPLE/SRA_SAMPLE_counts_paired_all.txt"
    with WorkflowCopy() as copy:
        run = copy.run_job_process(f"mkdir -p {os.path.dirname(table)}; : > {table}")
        assert run.code == 0 and copy.exists("processing/SRA_SAMPLE/sra_download/.validated"), f"The job did not run. {run.tail()}"
        # The same table stops a new start, so the job process did skip the check.
        run = copy.dry_run(sheet="sra.csv")
        assert run.code == 1 and FINISHED_COUNTS in run.text, f"The table of this test does not stop a new start. {run.tail()}"


def test_the_strand_table_names_follow_the_run_tag_and_the_kind():
    from sample_utils import get_strand_table_names

    assert get_strand_table_names("S", "single") == [
        "S_counts_single_all_s1.txt", "S_counts_single_all_s1.txt.summary",
        "S_counts_single_all_s2.txt", "S_counts_single_all_s2.txt.summary",
    ], get_strand_table_names("S", "single")


def test_a_strand_summary_that_disappears_during_the_test_is_not_broken():
    import sample_utils

    names = WorkflowCopy.strand_files("S")
    with tempfile.TemporaryDirectory() as results:
        folder = os.path.join(results, "S", "strand")
        summary = os.path.join(folder, "strand_summary.tsv")
        os.makedirs(folder)
        real_stat = os.stat

        def stat_then_remove(path, *args, **options):
            status = real_stat(path, *args, **options)
            if path == summary:
                os.remove(summary)
            return status

        for content in ("summary\n", ""):
            for name in names:
                with open(os.path.join(folder, name), "w") as out:
                    out.write("x\n" if name != "strand_summary.tsv" else content)
            os.stat = stat_then_remove
            try:
                broken = sample_utils.find_broken_strand_files({"results_dir": results}, "S", "paired")
            finally:
                os.stat = real_stat
            assert broken == ([] if content else [summary]), f"With the summary {content!r} the broken files are {broken}."
            assert sample_utils.find_broken_strand_files({"results_dir": results}, "S", "paired") == [], "A missing summary counts as broken."


def test_a_copy_without_the_strand_check_moves_the_strand_files_of_an_earlier_alignment_aside():
    strand, earlier = f"results/{PAIRED}/strand", f"results/{PAIRED}/strand.earlier"
    for records in (True, False):
        with WorkflowCopy() as copy:
            copy.finish(PAIRED, strand=True)
            old = {name: copy.read(f"{strand}/{name}") for name in copy.strand_files(PAIRED)}
            for name in copy.main_files(PAIRED)[:1]:
                os.remove(copy.path(f"results/{PAIRED}/{name}"))
            os.remove(copy.path(f"results/{PAIRED}/copy_complete.txt"))
            copy.keep_processing(PAIRED, [PAIRED], strand=True)
            # The second time the name strand.earlier is in use.
            copy.put(f"{earlier}/kept.txt", "kept\n") if not records else None
            run = copy.snakemake(selected=PAIRED)
            assert run.code == 0 and not copy.exists(strand), f"The old strand files stay next to the new counts. {run.tail()}"
            target = earlier if records else f"{earlier}.2"
            assert {name: copy.read(f"{target}/{name}") for name in old} == old, "The old strand files are not whole."
            assert records or copy.read(f"{earlier}/kept.txt") == "kept\n"
            assert run.says(f"Note: The strand check in {strand} belongs to an earlier alignment. It is now in {target}. Set strand_check to true to make a new one."), run.tail()
            check_nothing_scheduled(copy.dry_run(selected=PAIRED))
            if not records:
                copy.forget_records()
            run = copy.snakemake(selected=PAIRED, strand_check=True)
            assert run.code == 0 and copy.read(f"{strand}/strand_summary.tsv") == "new\n", f"The strand check is not made again. {run.tail()}"
            check_nothing_scheduled(copy.dry_run(selected=PAIRED, strand_check=True))


def test_strand_files_that_the_last_copy_did_not_make_stop_the_strand_check_until_they_are_moved_aside():
    marker = f"Results copied successfully for {PAIRED}\nCopied:\n- Feature counts\n"
    folder = f"results/{PAIRED}/strand"
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, strand=True)
        copy.put(f"results/{PAIRED}/copy_complete.txt", marker)
        before = copy.snapshot("results")
        run = copy.snakemake(selected=PAIRED, strand_check=True)
        for sentence in (f"ERROR: Cannot use the strand check results of these run tags: {PAIRED}.",
                         "copied the counts later without the strand check", f"  {folder}\n"):
            assert run.code == 1 and sentence in run.errors, f"The run does not say '{sentence}'. {run.tail()}"
        assert copy.snapshot("results") == before and not copy.exists("processing"), run.tail()
        check_nothing_scheduled(copy.dry_run(selected=PAIRED))
        check_scheduled(copy.dry_run(selected=SINGLE, strand_check=True), STRAND_JOBS)
        copy.move_aside(folder)
        check_scheduled(copy.dry_run(selected=PAIRED, strand_check=True), STRAND_JOBS)
        copy.put(f"results/{PAIRED}/copy_complete.txt", marker + "- Strand check tables and summary\n")
        for name in copy.strand_files(PAIRED):
            copy.put(f"{folder}/{name}")
        check_nothing_scheduled(copy.dry_run(selected=PAIRED, strand_check=True))


if __name__ == "__main__":
    run_tests(globals(), "strand check on earlier results")
