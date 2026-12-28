#!/usr/bin/env python3
"""Checks of a changed bowtie2_options on the files of an earlier run.

    python tests/test_bowtie2_options/test_bowtie2_resume.py

The results of a run tag must come from an alignment with the options that the settings name. So
the workflow must stop at the start when finished results or kept alignments were made with other
options, and each way out that the message names must work. The checks start Snakemake in temporary
copies of the workflow. They need Snakemake, but none of the pipeline tools.
"""
import os
import sys

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from options_workflow import DEFAULT, END_TO_END, OptionsWorkflowCopy, bam, run_tests
from workflow_copy import NANOPORE, PAIRED, PAIRED_2, SINGLE

RESULTS = "The results of these run tags do not come from an alignment with the bowtie2_options of this run"
KEPT = "Cannot reuse the alignments of these run tags"
GROUP = {PAIRED: "GROUP", PAIRED_2: "GROUP"}
RECORD = "Bowtie2 options of the alignment: "
EARLIER = "An earlier version of the workflow wrote it, and the earlier versions align with --very-sensitive-local"


def check_stopped(copy, message, *sentences, options=None, arguments=("processing/reference/strand_genome.1.bt2",), **settings):
    """Check that a real start stops with the message and changes no file"""
    before = copy.snapshot("processing"), copy.snapshot("results")
    # The target needs no pipeline tool. A start that is not stopped would finish quickly.
    run = copy.begin(options, *arguments, dry_run=False, **settings)
    assert run.code == 1 and message in run.text, f"The workflow did not stop with '{message}'. {run.tail()}"
    for sentence in sentences:
        assert sentence in run.text, f"The message does not say '{sentence}'. {run.tail()}"
    assert "Traceback" not in run.text, run.tail()
    if arguments[0].startswith("processing/reference"):
        assert (copy.snapshot("processing"), copy.snapshot("results")) == before, "The stopped run changed files."
    return run


def check_goes_on(copy, options=None, jobs=None, **settings):
    """Check that a dry run is not stopped and that it plans the given numbers of jobs"""
    run = copy.begin(options, **settings)
    assert run.code == 0, f"The workflow stopped. {run.tail()}"
    for rule, number in (jobs or {}).items():
        assert run.jobs.get(rule, 0) == number, f"Expected {number} job(s) of {rule}. {run.tail()}"
    return run


def test_finished_results_of_other_options_stop_the_start_with_the_check_off_and_on():
    for held, asked in ((DEFAULT, END_TO_END), (END_TO_END, None), (END_TO_END, "--very-sensitive")):
        for write_cram in (False, True):
            with OptionsWorkflowCopy() as copy:
                copy.finish_with(SINGLE, held, kind="single")
                copy.finish_project()
                check_stopped(copy, RESULTS, f"This run asks for {asked or DEFAULT}", f"results/{SINGLE}/copy_complete.txt records {held}.",
                              f"  - Set bowtie2_options to {held}. The workflow then keeps these results.", options=asked, selected=SINGLE,
                              more_config={"write_cram": write_cram})


def test_finished_results_of_the_same_options_are_skipped():
    for options in (DEFAULT, END_TO_END):
        with OptionsWorkflowCopy() as copy:
            copy.finish_with(SINGLE, options, kind="single")
            run = check_goes_on(copy, options, selected=SINGLE)
            assert run.jobs in ({}, {"all": 1}), f"The workflow works on finished results. {run.tail()}"


def test_each_way_out_that_the_message_names_for_finished_results_works():
    aligned = {"align_paired_end": 1, "copy_results": 1}
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        check_stopped(copy, RESULTS, f"move these folders aside and run the workflow again: results/{PAIRED}.", options=END_TO_END, selected=PAIRED)
        check_goes_on(copy, DEFAULT, {"align_paired_end": 0, "copy_results": 0}, selected=PAIRED)
        check_goes_on(copy, END_TO_END, aligned, selected=PAIRED, results="results_2")
        copy.move_aside(f"results/{PAIRED}")
        check_goes_on(copy, END_TO_END, aligned, selected=PAIRED)


def test_each_way_out_works_when_the_processing_files_were_kept_too():
    aligned = {"align_paired_end": 1, "copy_results": 1}
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        copy.keep_alignment(PAIRED, [PAIRED], DEFAULT)
        check_stopped(copy, RESULTS, "Use a new results_dir and a new processing_dir",
                      f"move these folders aside and run the workflow again: results/{PAIRED}, processing/{PAIRED}, processing/merged/{PAIRED}.",
                      options=END_TO_END, selected=PAIRED)
        check_goes_on(copy, DEFAULT, {"align_paired_end": 0}, selected=PAIRED)
        check_goes_on(copy, END_TO_END, aligned, selected=PAIRED, results="results_2", processing="processing_2")
        for folder in (f"results/{PAIRED}", f"processing/merged/{PAIRED}", f"processing/{PAIRED}"):
            copy.move_aside(folder)
        check_goes_on(copy, END_TO_END, aligned, selected=PAIRED)


def test_run_tags_of_different_options_are_named_with_the_samples_to_select():
    with OptionsWorkflowCopy() as copy:
        sheet = copy.write_sheet({**GROUP, SINGLE: ""})
        copy.finish_with("GROUP", END_TO_END)
        copy.finish_with(SINGLE, DEFAULT, kind="single")
        check_stopped(copy, RESULTS, f"  - Set bowtie2_options to {END_TO_END} and selected_samples to {PAIRED},{PAIRED_2}.", options=DEFAULT, sheet=sheet)
        run = check_goes_on(copy, END_TO_END, sheet=sheet, selected=f"{PAIRED},{PAIRED_2}")
        assert run.jobs in ({}, {"all": 1}), run.tail()


def test_each_way_out_works_next_to_a_sample_that_is_only_aligned():
    batch, aligned = f"{PAIRED},{SINGLE}", {"align_paired_end": 1, "align_single_end": 1, "copy_results": 2}
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        copy.keep_alignment(SINGLE, [SINGLE], DEFAULT, last_step="align")
        check_stopped(copy, RESULTS, f"  - Set bowtie2_options to {DEFAULT}. The workflow then keeps these results.",
                      "  - Use a new results_dir and a new processing_dir.",
                      f"move these folders aside and run the workflow again: results/{PAIRED}, processing/{SINGLE}.", options=END_TO_END, selected=batch)
        check_goes_on(copy, DEFAULT, {"align_paired_end": 0, "align_single_end": 0, "copy_results": 1}, selected=batch)
        check_goes_on(copy, END_TO_END, aligned, selected=batch, results="results_2", processing="processing_2")
        for folder in (f"results/{PAIRED}", f"processing/{SINGLE}"):
            copy.move_aside(folder)
        check_goes_on(copy, END_TO_END, aligned, selected=batch)


def test_the_way_back_to_the_old_options_names_the_samples_to_select_when_a_kept_alignment_does_not_fit_them():
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        copy.keep_alignment(SINGLE, [SINGLE], END_TO_END, last_step="align")
        check_stopped(copy, RESULTS, f"  - Set bowtie2_options to {DEFAULT} and selected_samples to {PAIRED}.", "  - Use a new results_dir. ",
                      options=END_TO_END, selected=f"{PAIRED},{SINGLE}")
        check_goes_on(copy, DEFAULT, {"copy_results": 0}, selected=PAIRED)
        check_goes_on(copy, END_TO_END, {"align_paired_end": 1, "align_single_end": 0}, selected=f"{PAIRED},{SINGLE}", results="results_2")


def test_the_message_names_the_old_threshold_too_when_both_settings_changed():
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        check_stopped(copy, RESULTS, f"  - Set bowtie2_options to {DEFAULT} and min_mapping_quality to 2. The workflow then keeps these results.",
                      options=END_TO_END, selected=PAIRED, more_config={"min_mapping_quality": 10})
        run = check_goes_on(copy, DEFAULT, selected=PAIRED, more_config={"min_mapping_quality": 2})
        assert run.jobs in ({}, {"all": 1}), run.tail()


def test_each_way_out_works_when_a_nanopore_sample_has_only_the_old_threshold():
    settings = {"selected": f"{PAIRED},{NANOPORE}", "more_config": {"min_mapping_quality": 10}}
    aligned = {"align_paired_end": 1, "align_nanopore": 1, "copy_results": 2}
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        copy.finish(NANOPORE, kind="single")
        check_stopped(copy, RESULTS, f"  - Set bowtie2_options to {DEFAULT} and min_mapping_quality to 2. The workflow then keeps these results.",
                      f"move these folders aside and run the workflow again: results/{PAIRED}, results/{NANOPORE}.", options=END_TO_END, **settings)
        check_goes_on(copy, DEFAULT, {"copy_results": 0}, selected=settings["selected"])
        check_goes_on(copy, END_TO_END, aligned, results="results_2", **settings)
        for sample in (PAIRED, NANOPORE):
            copy.move_aside(f"results/{sample}")
        check_goes_on(copy, END_TO_END, aligned, **settings)


def test_a_finished_run_tag_next_to_a_new_one_stops_too():
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        check_stopped(copy, RESULTS, f"results/{PAIRED}/copy_complete.txt records", options=END_TO_END, selected=f"{PAIRED},{SINGLE}")


def test_results_of_an_earlier_version_go_on_with_the_default_only():
    with OptionsWorkflowCopy() as copy:
        copy.finish(PAIRED)
        run = check_goes_on(copy, None, selected=PAIRED)
        assert run.jobs in ({}, {"all": 1}), run.tail()
        check_stopped(copy, RESULTS, f"results/{PAIRED}/copy_complete.txt has no line with the options. {EARLIER}.",
                      f"  - Set bowtie2_options to {DEFAULT}. The workflow then keeps these results.", options=END_TO_END, selected=PAIRED)


def test_without_a_sample_marker_the_log_of_the_copy_tells_the_options():
    with OptionsWorkflowCopy() as copy:
        copy.finish(PAIRED, sample_marker=False)
        copy.put(f"results/{PAIRED}/logs/copy_results.log", f"Copying results for {PAIRED} to results/{PAIRED}\n{RECORD}{END_TO_END}\n")
        check_stopped(copy, RESULTS, f"results/{PAIRED}/logs/copy_results.log records {END_TO_END}.", options=None, selected=PAIRED)
        check_goes_on(copy, END_TO_END, selected=PAIRED)


def test_results_without_any_record_stop_a_run_with_other_options_than_the_default():
    for record in (None, f"{RECORD}not known\n"):
        with OptionsWorkflowCopy() as copy:
            copy.finish(PAIRED, sample_marker=False)
            if record:
                copy.put(f"results/{PAIRED}/copy_complete.txt", record)
            check_goes_on(copy, None, selected=PAIRED)
            run = check_stopped(copy, RESULTS, "does not say with which options" if record else "holds no file that says with which options",
                                options=END_TO_END, selected=PAIRED)
            assert "Set bowtie2_options to" not in run.text, f"The message names a setting that nobody knows. {run.tail()}"
            copy.move_aside(f"results/{PAIRED}")
            check_goes_on(copy, END_TO_END, {"align_paired_end": 1}, selected=PAIRED)


def test_an_empty_results_folder_does_not_stop_the_start():
    with OptionsWorkflowCopy() as copy:
        os.makedirs(copy.path(f"results/{PAIRED}/logs"))
        check_goes_on(copy, END_TO_END, {"align_paired_end": 1}, selected=PAIRED)


def test_kept_alignments_of_other_options_stop_the_start_until_the_named_folders_are_moved():
    for last_step in ("align", "merge", "duplicates", "benchmarks"):
        for held, asked in ((DEFAULT, END_TO_END), (END_TO_END, None)):
            for write_cram in (False, True):
                with OptionsWorkflowCopy() as copy:
                    copy.keep_alignment(PAIRED, [PAIRED], held, last_step=last_step)
                    settings = {"selected": PAIRED, "more_config": {"write_cram": write_cram}}
                    check_stopped(copy, KEPT, f"processing/{PAIRED}/{PAIRED}.bam was aligned with {held}.", f"  processing/{PAIRED}\n",
                                  f"Or set bowtie2_options to {held}, and the workflow uses the kept alignments.", options=asked, **settings)
                    check_goes_on(copy, held, {"align_paired_end": 0}, **settings)
                    for folder in (f"processing/merged/{PAIRED}", f"processing/{PAIRED}"):
                        if copy.exists(folder):
                            copy.move_aside(folder)
                    check_goes_on(copy, asked, {"align_paired_end": 1, "copy_results": 1}, **settings)


def test_a_merged_group_stops_when_one_member_has_other_options():
    with OptionsWorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_alignment("GROUP", [PAIRED, PAIRED_2], [END_TO_END, DEFAULT])
        run = check_stopped(copy, KEPT, f"processing/{PAIRED_2}/{PAIRED_2}.bam was aligned with {DEFAULT}.",
                            f"processing/merged/GROUP/GROUP.bam holds alignments with {END_TO_END} and alignments with {DEFAULT}.",
                            f"  processing/{PAIRED_2}\n", "  processing/merged/GROUP\n", "  processing/GROUP\n", options=END_TO_END, sheet=sheet)
        assert f"  processing/{PAIRED}\n" not in run.text, f"The message names the folder of a member that fits. {run.tail()}"
        for folder in (PAIRED_2, "merged/GROUP", "GROUP"):
            copy.move_aside(f"processing/{folder}")
        check_goes_on(copy, END_TO_END, {"align_paired_end": 1, "merge_bams": 1, "copy_results": 1}, sheet=sheet)


def test_a_merge_of_other_options_stops_although_the_alignments_of_the_members_fit():
    with OptionsWorkflowCopy() as copy:
        sheet = copy.write_sheet(GROUP)
        copy.keep_alignment("GROUP", [PAIRED, PAIRED_2], END_TO_END)
        for path in ("processing/merged/GROUP/GROUP.bam", "processing/GROUP/GROUP.picard.bam"):
            copy.put_bam(path, DEFAULT, DEFAULT)
        check_stopped(copy, KEPT, options=END_TO_END, sheet=sheet)
        for folder in ("merged/GROUP", "GROUP"):
            copy.move_aside(f"processing/{folder}")
        check_goes_on(copy, END_TO_END, {"align_paired_end": 0, "merge_bams": 1, "copy_results": 1}, sheet=sheet)


def test_kept_files_that_do_not_tell_their_options_go_on_with_the_default_only():
    contents = {"text": b"new\n", "empty": b"", "cut": bam(END_TO_END)[:60], "without a bowtie2 line": bam()}
    for what, content in contents.items():
        with OptionsWorkflowCopy() as copy:
            copy.keep_alignment(PAIRED, [PAIRED], END_TO_END)
            for path in (f"processing/{PAIRED}/{PAIRED}.bam", f"processing/merged/{PAIRED}/{PAIRED}.bam", f"processing/{PAIRED}/{PAIRED}.picard.bam"):
                time = os.stat(copy.path(path)).st_mtime
                with open(copy.path(path), "wb") as out:
                    out.write(content)
                os.utime(copy.path(path), (time, time))
            check_goes_on(copy, None, {"align_paired_end": 0}, selected=PAIRED)
            run = check_stopped(copy, KEPT, f"The header of processing/{PAIRED}/{PAIRED}.bam does not say with which options it was aligned.",
                                options=END_TO_END, selected=PAIRED)
            assert "Or set bowtie2_options" not in run.text, f"{what}: the message names a setting that nobody knows. {run.tail()}"


def test_kept_counts_without_their_alignment_stop_a_run_with_other_options_than_the_default():
    with OptionsWorkflowCopy() as copy:
        copy.keep_alignment(PAIRED, [PAIRED], DEFAULT)
        for path in (f"processing/{PAIRED}/{PAIRED}.bam", f"processing/merged/{PAIRED}/{PAIRED}.bam", f"processing/{PAIRED}/{PAIRED}.picard.bam"):
            os.remove(copy.path(path))
        check_stopped(copy, KEPT, f"processing/{PAIRED}/{PAIRED}.picard.bam is missing", options=END_TO_END, selected=PAIRED)


def test_an_alignment_that_a_kill_left_without_its_flag_is_made_again():
    with OptionsWorkflowCopy() as copy:
        copy.keep_alignment(PAIRED, [PAIRED], DEFAULT, last_step="align")
        copy.put(f"processing/{PAIRED}/{PAIRED}.bam", "half a file")
        os.remove(copy.path(f"processing/{PAIRED}/alignment_paired_complete.flag"))
        check_goes_on(copy, END_TO_END, {"align_paired_end": 1}, selected=PAIRED)


def test_a_nanopore_sample_does_not_depend_on_the_options():
    with OptionsWorkflowCopy() as copy:
        copy.finish(NANOPORE, kind="single")
        run = check_goes_on(copy, END_TO_END, selected=NANOPORE)
        assert run.jobs in ({}, {"all": 1}), run.tail()
        copy.move_aside(f"results/{NANOPORE}")
        copy.keep_processing(NANOPORE, [NANOPORE])
        check_goes_on(copy, END_TO_END, {"align_nanopore": 0, "copy_results": 1}, selected=NANOPORE)


def test_a_target_asked_by_name_does_not_replace_results_of_other_options():
    target = f"results/{PAIRED}/copy_complete.txt"
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        copy.finish_with(SINGLE, END_TO_END, kind="single")
        copy.keep_alignment(PAIRED, [PAIRED], END_TO_END)
        # The start checks the selected samples. The target belongs to a sample that is not selected.
        run = check_stopped(copy, "Cannot copy the results of", options=END_TO_END, selected=SINGLE, arguments=("--force", target))
        assert copy.read(target) == f"{RECORD}{DEFAULT}\n", f"The old marker is gone. {run.tail()}"
        check_stopped(copy, RESULTS, options=END_TO_END, selected=f"{PAIRED},{SINGLE}", arguments=("--force", target))
        assert copy.read(target) == f"{RECORD}{DEFAULT}\n", "The old marker is gone."


def test_a_target_asked_by_name_does_not_copy_a_kept_alignment_of_other_options():
    target = f"results/{PAIRED}/copy_complete.txt"
    with OptionsWorkflowCopy() as copy:
        copy.finish_with(PAIRED, DEFAULT)
        copy.keep_alignment(PAIRED, [PAIRED], END_TO_END)
        check_stopped(copy, KEPT, selected=PAIRED, arguments=("--force", target))
        assert copy.read(target) == f"{RECORD}{DEFAULT}\n", "The old marker is gone."


def test_a_job_process_does_not_stop_on_an_alignment_that_the_running_workflow_replaces():
    folder = "processing/SRA_SAMPLE"
    with OptionsWorkflowCopy() as copy:
        copy.put_bam("other.bam", DEFAULT)
        run = copy.run_job_process(f"cp other.bam {folder}/SRA_SAMPLE.bam; touch {folder}/alignment_paired_complete.flag",
                                   more_config={"bowtie2_options": END_TO_END})
        assert run.code == 0 and copy.exists(f"{folder}/sra_download/.validated"), f"The job did not run. {run.tail()}"
        # The same file stops a new start, so the job process did skip the check.
        run = copy.begin(END_TO_END, sheet="sra.csv")
        assert run.code == 1 and KEPT in run.text, f"The alignment of this test does not stop a new start. {run.tail()}"


def test_the_copy_records_the_options_of_the_alignment_in_the_results():
    for options in (DEFAULT, END_TO_END):
        with OptionsWorkflowCopy() as copy:
            copy.keep_alignment(PAIRED, [PAIRED], options)
            run = copy.begin(options, dry_run=False, selected=PAIRED)
            assert run.code == 0, run.tail()
            for name in ("copy_complete.txt", "logs/copy_results.log"):
                assert copy.read(f"results/{PAIRED}/{name}").count(f"{RECORD}{options}\n") == 1, f"{name} does not record the options."
            assert f"- Bowtie2 options: {options}\n" in copy.read("results/copy_complete_all.txt"), "The project marker does not record the options."
            other = END_TO_END if options == DEFAULT else DEFAULT
            check_stopped(copy, RESULTS, options=other, selected=PAIRED)


def test_the_copy_records_nothing_about_bowtie2_for_a_nanopore_sample():
    with OptionsWorkflowCopy() as copy:
        copy.keep_processing(NANOPORE, [NANOPORE])
        run = copy.begin(END_TO_END, dry_run=False, selected=NANOPORE)
        assert run.code == 0 and RECORD not in copy.read(f"results/{NANOPORE}/copy_complete.txt"), run.tail()


def test_a_default_run_on_an_alignment_that_does_not_tell_its_options_says_so_in_the_marker():
    with OptionsWorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED])
        run = copy.begin(None, dry_run=False, selected=PAIRED)
        assert run.code == 0 and f"{RECORD}not known\n" in copy.read(f"results/{PAIRED}/copy_complete.txt"), run.tail()


def test_the_copy_is_refused_when_the_alignment_changed_after_the_start():
    with OptionsWorkflowCopy() as copy:
        copy.finish(PAIRED, sample_marker=False)
        os.remove(copy.path(f"results/{PAIRED}/{PAIRED}_all.bw"))
        copy.keep_alignment(PAIRED, [PAIRED], DEFAULT)
        copy.put_bam("other.bam", END_TO_END)
        bam_file = f"processing/{PAIRED}/{PAIRED}.picard.bam"
        run = copy.begin(None, dry_run=False, selected=PAIRED, hook=("Copying results for", f"cp other.bam {bam_file}"))
        assert run.code == 1, f"The copy published the counts of another alignment. {run.tail()}"
        for sentence in (f"ERROR: Cannot copy the results of {PAIRED}. This run asks for bowtie2_options {DEFAULT}.", f"{bam_file} was aligned with {END_TO_END}.",
                         f"Move the folder processing/{PAIRED} aside and run the workflow again.", "No new result was copied."):
            assert sentence in run.errors, f"The message does not say '{sentence}'. {run.tail()}"
        name = f"{PAIRED}_counts_paired_all.txt"
        assert copy.read(f"results/{PAIRED}/{name}") == copy.old_result(name), "The refused copy replaced a count table."
        assert not copy.exists(f"results/{PAIRED}/copy_complete.txt"), "The refused copy left a sample marker."


def test_a_copy_that_is_killed_leaves_a_record_of_the_options():
    from workflow_copy import kill_before
    with OptionsWorkflowCopy() as copy:
        copy.keep_alignment(PAIRED, [PAIRED], END_TO_END)
        run = copy.begin(END_TO_END, dry_run=False, selected=PAIRED, hook=("Copying results for", kill_before("*Copying*bigWig*")))
        assert run.code != 0 and not copy.exists(f"results/{PAIRED}/copy_complete.txt"), f"The copy was not killed. {run.tail()}"
        for folder in (f"processing/merged/{PAIRED}", f"processing/{PAIRED}"):
            copy.move_aside(folder)
        copy.snakemake("--unlock", selected=PAIRED, more_config={"bowtie2_options": END_TO_END})
        check_stopped(copy, RESULTS, f"logs/copy_results.log records {END_TO_END}.", options=None, selected=PAIRED)


def test_an_alignment_that_bowtie2_refuses_leaves_its_message_in_the_log():
    with OptionsWorkflowCopy() as copy:
        programs = os.path.join(copy.root, "programs")
        os.makedirs(programs)
        for name, commands in (("bowtie2", "[ \"$1\" != --version ] || exit 0; echo 'Error: the message of bowtie2' >&2; exit 1"), ("samtools", "[ \"$1\" != --version ] || exit 0; cat > /dev/null; exit 1")):
            with open(os.path.join(programs, name), "w") as out:
                out.write(f"#!/bin/bash\n{commands}\n")
            os.chmod(os.path.join(programs, name), 0o755)
        for sample, kind in ((PAIRED, "paired"), (SINGLE, "single")):
            copy.keep_processing(sample, [sample], last_step="align")
            for name in (f"{sample}.bam", f"{sample}.bam.bai", f"alignment_{kind}_complete.flag"):
                os.remove(copy.path(f"processing/{sample}/{name}"))
            run = copy.begin("--very-sensitive", f"processing/{sample}/{sample}.bam", dry_run=False, selected=sample,
                             hook=("Command: bowtie2", f'export PATH="{programs}:$PATH"'))
            log = copy.read(f"processing/{sample}/logs/alignment_{kind}.log")
            assert run.code == 1 and "Error: the message of bowtie2" in log, f"The log does not hold the message: {log[-600:]}"


if __name__ == "__main__":
    run_tests(globals(), "bowtie2_options and earlier runs")
