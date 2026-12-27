#!/usr/bin/env python3
"""Checks that the workflow does not publish unfitting files of an earlier run.

    python tests/test_strand/test_kept_processing.py

An earlier run can leave merged alignments and count tables in the processing folder. The
workflow must stop when they come from other samples or were made with another strandedness
than this run asks for. The checks start Snakemake in temporary copies of the workflow. They
need Snakemake, but none of the pipeline tools.
"""
import os
import re
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import (
    ALL_SAMPLES, NANOPORE, PAIRED, PAIRED_2, REPOSITORY, SINGLE, SINGLE_2, WorkflowCopy, count_table, kill_before, run_tests,
)

sys.path.insert(0, os.path.join(REPOSITORY, "rules"))

MERGES = "Cannot reuse the merged alignments of these run tags"
COUNTS = "Cannot reuse the counts of these run tags"
GROUP = {PAIRED: "GROUP", PAIRED_2: "GROUP"}


def check_stopped(copy, message, *sentences, **settings):
    """Check that a real start stops with the message and changes no file. Return the folders to move aside."""
    before = copy.snapshot("processing"), copy.snapshot("results")
    # The target needs no pipeline tool. A start that is not stopped would finish quickly.
    run = copy.snakemake("processing/reference/strand_genome.1.bt2", **settings)
    assert run.code == 1 and message in run.text, f"The workflow did not stop with '{message}'. {run.tail()}"
    for sentence in sentences:
        assert sentence in run.text, f"The message does not say '{sentence}'. {run.tail()}"
    assert (copy.snapshot("processing"), copy.snapshot("results")) == before, "The stopped run changed files."
    named = re.search(r"Move these folders aside and run the workflow again:\n((?:  \S+\n)+)", run.text)
    assert named, f"The message names no folder to move aside. {run.tail()}"
    return named.group(1).split()


def check_not_stopped(copy, **settings):
    run = copy.dry_run(**settings)
    assert run.code == 0, f"The workflow stopped. {run.tail()}"
    return run


def test_a_kept_merge_of_one_member_stops_the_run_of_the_whole_group():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_processing("GROUP", [PAIRED, PAIRED_2], merged=[PAIRED])
        for strand_check in (False, True):
            check_stopped(copy, MERGES, f"holds a merge of {PAIRED}. The sample sheet lists {PAIRED}, {PAIRED_2}.",
                          sheet=sheet, strand_check=strand_check)


def test_moving_the_named_folders_aside_makes_the_workflow_merge_all_members():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_processing("GROUP", [PAIRED, PAIRED_2], merged=[PAIRED])
        folders = check_stopped(copy, MERGES, sheet=sheet, strand_check=True)
        assert folders == ["processing/merged/GROUP", "processing/GROUP"], folders
        for folder in folders:
            copy.move_aside(folder)
        run = check_not_stopped(copy, sheet=sheet, strand_check=True)
        for rule in ("merge_bams", "mark_duplicates", "featurecounts_paired_all", "featurecounts_paired_unique", "copy_results"):
            assert run.jobs.get(rule) == 1, f"The workflow does not run {rule} again. {run.tail()}"
        assert "align_paired_end" not in run.jobs, f"The workflow aligns again. {run.tail()}"


def test_the_message_names_the_samples_that_start_from_the_reads_after_the_move():
    sentence = "The workflow starts from the reads for: "
    cases = [  # sample sheet, run tag, members, samples whose reads are in the named folders
        ({PAIRED: ""}, PAIRED, [PAIRED], 1),
        ({PAIRED: "", PAIRED_2: PAIRED}, PAIRED, [PAIRED, PAIRED_2], 1),
        (GROUP, "GROUP", [PAIRED, PAIRED_2], 0),
    ]
    for run_tags, run_tag, members, from_the_reads in cases:
        with WorkflowCopy() as copy:
            sheet = copy.write_sheet(run_tags)
            copy.keep_processing(run_tag, members, merged=[SINGLE])
            sentences = [f"{sentence}{run_tag}."] if from_the_reads else []
            folders = check_stopped(copy, MERGES, *sentences, sheet=sheet)
            if not from_the_reads:
                assert sentence not in copy.dry_run(sheet=sheet).text, "The message names a sample whose reads are not in the folders."
            for folder in folders:
                copy.move_aside(folder)
            run = check_not_stopped(copy, sheet=sheet)
            for rule in ("copy_local_paired_files", "align_paired_end"):
                assert run.jobs.get(rule, 0) == from_the_reads, f"Expected {from_the_reads} job(s) of {rule}. {run.tail()}"
            for rule in ("merge_bams", "featurecounts_paired_all", "copy_results"):
                assert run.jobs.get(rule) == 1, f"The workflow does not run {rule} again. {run.tail()}"


def test_moving_only_the_merge_folder_aside_does_not_let_the_old_group_through():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_processing("GROUP", [PAIRED, PAIRED_2], merged=[PAIRED])
        copy.move_aside("processing/merged/GROUP")
        folders = check_stopped(copy, MERGES, "does not say which samples were merged", sheet=sheet)
        assert folders == ["processing/GROUP"], folders
        copy.move_aside("processing/GROUP")
        assert check_not_stopped(copy, sheet=sheet).jobs.get("merge_bams") == 1, "The workflow does not merge again."


def test_kept_alignments_or_counts_without_a_record_of_the_merge_stop_the_run():
    for members, run_tags in (((PAIRED, PAIRED_2), GROUP), ((SINGLE, SINGLE_2), {SINGLE: "GROUP", SINGLE_2: "GROUP"})):
        for last_step in ("duplicates", "count_all", "count_unique", "benchmarks"):
            with WorkflowCopy() as copy:
                sheet = copy.write_sheet(run_tags)
                copy.keep_processing("GROUP", members, last_step=last_step)
                copy.move_aside("processing/merged/GROUP")
                check_stopped(copy, MERGES, "does not say which samples were merged", sheet=sheet)


def test_kept_nanopore_counts_without_a_record_of_the_merge_stop_the_run():
    with WorkflowCopy() as copy:
        copy.keep_processing(NANOPORE, [NANOPORE])
        copy.move_aside(f"processing/merged/{NANOPORE}")
        check_stopped(copy, MERGES, selected=NANOPORE)


def test_a_record_of_the_merge_that_names_no_samples_stops_the_run():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_processing("GROUP", [PAIRED, PAIRED_2])
        flag = "processing/merged/GROUP/merge_complete.flag"
        for text in ("", "BAM merging complete for run tag GROUP\n", "Merged samples: \n", "Merged samples:\n"):
            copy.put(flag, text)
            check_stopped(copy, MERGES, "does not say which samples were merged", sheet=sheet)
        os.remove(copy.path(flag))
        os.mkdir(copy.path(flag))
        check_stopped(copy, MERGES, "does not say which samples were merged", sheet=sheet)


def test_a_merge_of_the_same_members_in_another_order_is_reused():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_processing("GROUP", [PAIRED, PAIRED_2], merged=[PAIRED_2, PAIRED])
        run = check_not_stopped(copy, sheet=sheet)
        assert run.jobs == {"all": 1, "copy_results": 1, "copy_results_all": 1}, run.tail()


def test_a_member_that_left_the_group_stops_the_run():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({PAIRED: "GROUP", PAIRED_2: ""})
        copy.keep_processing("GROUP", [PAIRED], merged=[PAIRED, PAIRED_2])
        check_stopped(copy, MERGES, f"holds a merge of {PAIRED_2}, {PAIRED}. The sample sheet lists {PAIRED}.", sheet=sheet)


def test_a_group_without_kept_merged_files_starts_as_before():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        assert check_not_stopped(copy, sheet=sheet).jobs.get("merge_bams") == 1, "The workflow does not merge a new group."
        copy.keep_processing("GROUP", [PAIRED, PAIRED_2], last_step="align")
        run = check_not_stopped(copy, sheet=sheet)
        assert run.jobs.get("merge_bams") == 1 and "align_paired_end" not in run.jobs, run.tail()


def test_a_group_with_the_name_of_a_member_is_not_stopped_by_the_alignment_of_that_member():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({PAIRED: "", PAIRED_2: PAIRED})
        copy.keep_processing(PAIRED, [PAIRED, PAIRED_2], last_step="align")
        assert check_not_stopped(copy, sheet=sheet).jobs.get("merge_bams") == 1, "The workflow does not merge the group."


def test_a_merge_that_stopped_before_its_record_runs_again():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_processing("GROUP", [PAIRED, PAIRED_2], last_step="merge")
        os.remove(copy.path("processing/merged/GROUP/merge_complete.flag"))
        assert check_not_stopped(copy, sheet=sheet).jobs.get("merge_bams") == 1, "The workflow does not merge again."


def test_a_finished_group_is_not_stopped_by_kept_files():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_processing("GROUP", [PAIRED, PAIRED_2], merged=[PAIRED], strandedness=2)
        copy.finish("GROUP")
        run = check_not_stopped(copy, sheet=sheet)
        assert run.jobs == {"all": 1}, f"The workflow processes a finished group. {run.tail()}"


def test_the_merge_rule_writes_its_record_in_one_step():
    flag = f"processing/merged/{PAIRED}/merge_complete.flag"
    with WorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED], last_step="align")
        # A merge of one sample copies files, so it needs no pipeline tool.
        run = copy.snakemake(flag, selected=PAIRED, hook=("Merging/copying BAM files", kill_before("*Merged\\ samples:*")))
        assert run.code != 0, f"The job was not killed. {run.tail()}"
        assert copy.exists(f"processing/merged/{PAIRED}/{PAIRED}.bam"), "The job was killed too early for this check."
        assert not copy.exists(flag), f"A half-written record was left: {copy.read(flag)!r}"
        copy.forget_records()
        run = copy.snakemake(flag, selected=PAIRED)
        assert run.code == 0 and copy.read(flag).endswith(f"Merged samples: {PAIRED}\n"), run.tail()
        left = sorted(os.listdir(os.path.dirname(copy.path(flag))))
        assert not [name for name in left if name.endswith(".part")], f"The merge left a temporary file: {left}"


def test_the_merge_rule_does_not_write_through_a_link_or_stop_on_a_leftover_temporary_file():
    flag = f"processing/merged/{PAIRED}/merge_complete.flag"
    for leftover in ("link to a file", "link that leads nowhere", "read-only file"):
        with WorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED], last_step="align")
            saved = copy.put("saved.txt", "keep\n")
            part = copy.path(f"{flag}.part")
            os.makedirs(os.path.dirname(part))
            if leftover == "read-only file":
                os.chmod(copy.put(f"{flag}.part"), 0o444)
            else:
                os.symlink(saved if leftover == "link to a file" else copy.path("nowhere.txt"), part)
            old_mask = os.umask(0o022)
            try:
                run = copy.snakemake(flag, selected=PAIRED)
            finally:
                os.umask(old_mask)
            assert run.code == 0, f"The merge stopped on a {leftover}. {run.tail()}"
            assert copy.read("saved.txt") == "keep\n", "The merge changed the linked file."
            assert not copy.exists("nowhere.txt"), "The merge made a file through the link."
            assert not os.path.islink(copy.path(flag)), f"The record of the merge is a link after a {leftover}."
            assert os.stat(copy.path(flag)).st_mode & 0o777 == 0o644, "Other users cannot read the record of the merge."
            assert copy.read(flag).endswith(f"Merged samples: {PAIRED}\n"), copy.read(flag)
            assert not os.path.lexists(part), "The merge left a temporary file."


def test_the_strandedness_is_read_from_the_first_line_of_a_count_table():
    from count_strandedness import read_count_strandedness

    start = '# Program:featureCounts v2.1.1; Command:"featureCounts" "-p" '
    end = '"-T" "2" "-a" "g.gtf" "-o" "c.txt" "r.bam" \n'
    cases = [
        (start + end, 0), (start + '"-s" "0" ' + end, 0), (start + '"-s" "1" ' + end, 1), (start + '"-s" "2" ' + end, 2),
        (start + '"-s2" ' + end, 2),
        # An attribute with the name -s, and names that hold the text of an option
        (start + '"-g" "-s" "-t" "2" ' + end, 0), (start + '"-s" "2" "-g" "-s" ' + end, 2),
        (start + '"-T" "2" "-a" "-s 1.gtf" "-o" "x -s 2.txt" "r.bam" \n', 0),
        # Lines that do not hold the whole command, or a value that the workflow does not write
        ("", None), ("\n", None), ("Geneid\tChr\n", None), (start, None), (start + "\n", None),
        (start + '"-s" "2" ' + end.rstrip("\n"), None), (start + '"-s"\n', None), (start + '"-s" "3" ' + end, None),
        (start + '"-s" "1,2" ' + end, None), ("x" + start + end, None),
        # Other options of featureCounts, with and without a value
        (start + '"--fraction" "--minOverlap" "5" "-s" "1" ' + end, 1), (start + '"--tmpDir" "-s2" ' + end, 0),
        # Text that is not an argument in double quotes, or not between the arguments
        (start + '-s 2 ' + end, None), (start + "'-s' '2' " + end, None), (start + ' "-s" "2" ' + end, None),
        (start + '"-s""2" ' + end, None), (start + end.replace('"r.bam" ', '"r.bam" -s 2 '), None),
        (start + end.replace('"r.bam" ', '"r.bam"'), None), (start + '"" ' + end, None), (start + '"-T" "2 ' + end, None),
        (start.replace("; ", "; -s 2 ") + end, None), (start.replace("featureCounts v", "other v") + end, None),
        (start.replace('"featureCounts"', '"other"') + end, None), (start.replace('"featureCounts" ', "") + end, None),
        # An option that is not known, and options that are given twice
        (start + '"--strand" "2" ' + end, None), (start + '"-ps2" ' + end, None), (start + '"2" ' + end, None),
        (start + '"-s" "2" "-s" "0" ' + end, None), (start + '"-s" "2" "-s" "2" ' + end, None),
        (start + '"-s2" "-s" "0" ' + end, None), (start + '"-o" "a.txt" ' + end, None),
        # A command without the annotation, the value of -o or the alignments
        (start + '"-o" "c.txt" "r.bam" \n', None), (start + '"-a" "g.gtf" "-o" \n', None),
        (start + '"-a" "g.gtf" "-o"\n', None), (start + '"-a" "g.gtf" "-o" "c.txt" \n', None),
        # An alignment with the name of an option
        (start + '"-a" "g.gtf" "-o" "c.txt" "-s2" \n', None), (start + '"-a" "g.gtf" "-o" "c.txt" "r.bam" "-s" "2" \n', None),
        (start + '"-a" "g.gtf" "-o" "c.txt" "dir/-s2" \n', 0), (start + '"-a" "g.gtf" "-o" "-s2" "r.bam" \n', 0),
    ]
    wrong = []
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "table.txt")
        for line, expected in cases:
            with open(path, "w") as out:
                out.write(line)
            try:
                found = read_count_strandedness(path)
            except ValueError:
                found = None
            if found != expected:
                wrong.append(f"The line {line!r} gave {found}, expected {expected}.")
    assert not wrong, f"{len(wrong)} of {len(cases)} lines are read wrongly.\n" + "\n".join(wrong)


def test_the_commands_of_the_counting_rules_are_read_with_their_strandedness():
    """Take the commands from the rules, so that a new option in a rule cannot make the reader refuse its table"""
    from count_strandedness import read_count_strandedness

    commands = 0
    with WorkflowCopy() as copy:
        path = os.path.join(copy.root, "table.txt")
        for strandedness in (0, 1, 2):
            run = copy.dry_run("--printshellcmds", strandedness=strandedness)
            for command in re.findall(r"^ *featureCounts ((?:.*\\\n)+)", run.text, re.M):
                arguments = command.replace("\\\n", " ").split()
                with open(path, "w") as out:
                    out.write('# Program:featureCounts v2.1.1; Command:"featureCounts" ')
                    out.write("".join(f'"{argument}" ' for argument in arguments) + "\n")
                assert read_count_strandedness(path) == strandedness, f"Not read as {strandedness}: {arguments}"
                commands += 1
    assert commands == 3 * 2 * len(ALL_SAMPLES), f"Found {commands} commands."


# Changes of the text '"-s" "2"' in the first line that hide the strandedness of a table
UNCLEAR_OPTIONS = ("-s 2", '"-s" "2" "-s" "0"')


def test_a_count_table_with_an_unclear_strand_option_stops_the_run():
    for option in UNCLEAR_OPTIONS:
        with WorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED])
            table = f"processing/{PAIRED}/{PAIRED}_counts_paired_all.txt"
            copy.put(table, count_table(2).replace('"-s" "2"', option))
            check_stopped(copy, COUNTS, f"The first line of {table} does not say with which strandedness it was made.", selected=PAIRED)


def test_the_copy_refuses_a_count_table_with_an_unclear_strand_option():
    table = f"processing/{PAIRED}/{PAIRED}_counts_paired_all.txt"
    for option in UNCLEAR_OPTIONS:
        with WorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED])
            copy.put("other.txt", count_table(2).replace('"-s" "2"', option))
            run = copy.snakemake(selected=PAIRED, hook=("Copying results for", f"cp other.txt {table}"))
            assert run.code == 1 and f"The first line of {table} does not say" in run.text, f"The copy did not refuse the table. {run.tail()}"
            assert not copy.exists(f"results/{PAIRED}/{PAIRED}_counts_paired_all.txt"), "The refused copy published the table."


def test_kept_counts_of_another_strandedness_stop_the_run():
    for sample in (PAIRED, SINGLE, NANOPORE):
        kind = "paired" if sample == PAIRED else "single"
        for made_with, asked in ((0, 2), (2, 0), (1, 2)):
            with WorkflowCopy() as copy:
                copy.keep_processing(sample, [sample], strandedness=made_with)
                sentences = [f"processing/{sample}/{sample}_counts_{kind}_{reads}.txt was made with strandedness {made_with}."
                             for reads in ("all", "unique")]
                check_stopped(copy, COUNTS, f"This run asks for strandedness {asked}.", *sentences,
                              selected=sample, strandedness=asked)


def test_a_table_of_all_reads_that_outlived_a_stopped_run_stops_the_run():
    for sample in (PAIRED, SINGLE):
        with WorkflowCopy() as copy:
            copy.keep_processing(sample, [sample], last_step="count_all", strandedness=2)
            check_stopped(copy, COUNTS, "_all.txt was made with strandedness 2.", selected=sample, strandedness=0)


def test_only_the_table_that_does_not_fit_is_named():
    with WorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED], strandedness=0)
        copy.put(f"processing/{PAIRED}/{PAIRED}_counts_paired_all.txt", count_table(2))
        run = copy.dry_run(selected=PAIRED)
        assert run.code == 1 and "_all.txt was made with strandedness 2." in run.text, run.tail()
        assert "_unique.txt" not in run.text, f"The message names a table that fits. {run.tail()}"


def test_a_count_table_without_the_featurecounts_command_stops_the_run():
    with WorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED])
        table = f"processing/{PAIRED}/{PAIRED}_counts_paired_unique.txt"
        for text in ("", "Geneid\tChr\n", count_table(2)[:60]):
            copy.put(table, text)
            check_stopped(copy, COUNTS, f"The first line of {table} does not say with which strandedness it was made.", selected=PAIRED)
        os.remove(copy.path(table))
        os.mkdir(copy.path(table))
        check_stopped(copy, COUNTS, f"The first line of {table} does not say", selected=PAIRED)


def test_moving_the_named_folder_aside_makes_the_workflow_count_again():
    with WorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED], strandedness=0)
        folders = check_stopped(copy, COUNTS, selected=PAIRED, strandedness=2)
        assert folders == [f"processing/{PAIRED}"], folders
        copy.move_aside(folders[0])
        run = check_not_stopped(copy, selected=PAIRED, strandedness=2)
        for rule in ("mark_duplicates", "qualimap_bamqc", "featurecounts_paired_all", "featurecounts_paired_unique", "copy_results"):
            assert run.jobs.get(rule) == 1, f"The workflow does not run {rule} again. {run.tail()}"
        assert "merge_bams" not in run.jobs, f"The workflow does not start from the merged alignments. {run.tail()}"


def test_kept_counts_of_the_requested_strandedness_are_reused():
    for strandedness in (0, 1, 2):
        with WorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED], strandedness=strandedness)
            run = check_not_stopped(copy, selected=PAIRED, strandedness=strandedness)
            assert run.jobs == {"all": 1, "copy_results": 1, "copy_results_all": 1}, run.tail()


def test_the_copy_refuses_count_tables_that_do_not_fit_and_replaces_no_result():
    table = f"processing/{PAIRED}/{PAIRED}_counts_paired_unique.txt"
    cases = [
        (f"cp other.txt {table}", f"{table} was made with strandedness 2."),
        (f": > {table}", f"The first line of {table} does not say with which strandedness it was made."),
        (f"rm {table}", f"{table} is missing."),
    ]
    for change, sentence in cases:
        with WorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED])
            copy.put("other.txt", count_table(2))
            copy.finish(PAIRED, sample_marker=False)
            os.remove(copy.path(f"results/{PAIRED}/{PAIRED}_all.bw"))
            before = {path: held for path, held in copy.snapshot("results").items() if held}
            # The tables change after the checks at the start, just before the copy.
            run = copy.snakemake(selected=PAIRED, hook=("Copying results for", change))
            assert run.code == 1 and sentence in run.text, f"The copy did not refuse the table. {run.tail()}"
            assert f"Cannot copy the counts of {PAIRED}. This run asks for strandedness 0." in run.text, run.tail()
            after = copy.snapshot("results")
            assert {path: after.get(path) for path in before} == before, "The refused copy replaced results."
            assert not copy.exists(f"results/{PAIRED}/copy_complete.txt"), "The refused copy left a sample marker."
            assert not copy.exists(f"results/{PAIRED}/{PAIRED}_all.bw"), "The refused copy copied a coverage track."


def test_a_copy_of_fitting_tables_records_the_strandedness():
    with WorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED], strandedness=2)
        run = copy.snakemake(selected=PAIRED, strandedness=2)
        assert run.code == 0, run.tail()
        marker = copy.read(f"results/{PAIRED}/copy_complete.txt")
        assert "Strandedness used for counting (-s of featureCounts): 2\n" in marker, marker
        assert copy.read(f"results/{PAIRED}/{PAIRED}_counts_paired_all.txt") == count_table(2), "The table was not copied."


def test_a_job_process_does_not_stop_on_files_that_the_running_workflow_replaces():
    folder = "processing/merged/SRA_SAMPLE"
    with WorkflowCopy() as copy:
        run = copy.run_job_process(f"mkdir -p {folder}; echo 'Merged samples: OTHER' > {folder}/merge_complete.flag")
        assert run.code == 0 and copy.exists("processing/SRA_SAMPLE/sra_download/.validated"), f"The job did not run. {run.tail()}"
        # The same files stop a new start, so the job process did skip the check.
        run = copy.dry_run(sheet="sra.csv")
        assert run.code == 1 and MERGES in run.text, f"The files of this test do not stop a new start. {run.tail()}"


if __name__ == "__main__":
    run_tests(globals(), "kept processing files")
