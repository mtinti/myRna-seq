#!/usr/bin/env python3
"""Checks of a changed min_mapping_quality on the count tables of an earlier run.

    python tests/test_strand/test_count_threshold.py

featureCounts counts a read as unique when its mapping quality reaches min_mapping_quality. The
workflow must stop at the start when the unique counts of a selected run tag were made with another
threshold, and each way out that the message names must work. An unchanged threshold must stop no run. The
checks start Snakemake in temporary copies of the workflow. They need Snakemake, but none of the
pipeline tools.
"""
import os
import re
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import ALL_SAMPLES, NANOPORE, PAIRED, PAIRED_2, REPOSITORY, SINGLE, WorkflowCopy, count_table, read_type, run_tests

sys.path.insert(0, os.path.join(REPOSITORY, "rules"))

RESULTS = "The unique counts in the results of these run tags were not made with the min_mapping_quality of this run"
KEPT = "Cannot reuse the counts of these run tags"
GROUP = {PAIRED: "GROUP", PAIRED_2: "GROUP"}


def kind_of(sample):
    return "paired" if read_type(sample) == "paired" else "single"


def unique_table(run_tag, kind="paired", folder="results"):
    return f"{folder}/{run_tag}/{run_tag}_counts_{kind}_unique.txt"


def with_quality(quality, **more):
    """Return the settings of a run with min_mapping_quality, or with the value of config.yaml, 2, when quality is None"""
    return {"more_config": {**({} if quality is None else {"min_mapping_quality": quality}), **more}}


def check_stopped(copy, message, *sentences, arguments=(), **settings):
    """Check that a real start stops with the message and changes no file"""
    before = copy.snapshot("processing"), copy.snapshot("results")
    run = copy.snakemake(*arguments, **settings)
    assert run.code == 1 and message in run.text, f"The workflow did not stop with '{message}'. {run.tail()}"
    for sentence in sentences:
        assert sentence in run.text, f"The message does not say '{sentence}'. {run.tail()}"
    assert "Traceback" not in run.text, run.tail()
    # The checks of a target name come after the copy of the reference files.
    assert arguments or (copy.snapshot("processing"), copy.snapshot("results")) == before, "The stopped run changed files."
    assert copy.snapshot("results") == before[1], "The stopped run changed the results."
    return run


def check_goes_on(copy, jobs, **settings):
    """Check that a dry run is not stopped and that it plans the given numbers of jobs"""
    run = copy.dry_run(**settings)
    assert run.code == 0, f"The workflow stopped. {run.tail()}"
    for rule, number in jobs.items():
        assert run.jobs.get(rule, 0) == number, f"Expected {number} job(s) of {rule}. {run.tail()}"


def check_skipped(copy, *options, **settings):
    run = copy.dry_run(*options, **settings)
    assert run.code == 0 and run.jobs in ({}, {"all": 1}), f"The workflow does not skip the finished results. {run.tail()}"


def test_finished_unique_counts_of_another_threshold_stop_the_start():
    for sample in (PAIRED, SINGLE, NANOPORE):
        for held, asked in ((2, 10), (10, None)):
            # With write_cram or strand_check the workflow would process the finished sample again.
            for more in ({}, {"write_cram": True}, {"strand_check": True}):
                with WorkflowCopy() as copy:
                    copy.finish(sample, kind_of(sample), quality=held)
                    copy.finish_project()
                    check_stopped(copy, f"{RESULTS}: {sample}.", f"This run asks for min_mapping_quality {asked or 2}.",
                                  f"  {unique_table(sample, kind_of(sample))} was made with min_mapping_quality {held}.",
                                  f"  - Set min_mapping_quality to {held}. The workflow then keeps these results.",
                                  selected=sample, **with_quality(asked, **more))


def test_finished_unique_counts_of_the_same_threshold_are_skipped():
    for sample in (PAIRED, SINGLE, NANOPORE):
        for quality in (0, 2, 10):
            with WorkflowCopy() as copy:
                copy.finish(sample, kind_of(sample), quality=quality)
                check_skipped(copy, selected=sample, **with_quality(quality))


def test_a_threshold_in_quotes_and_a_missing_threshold_are_compared_as_numbers():
    with WorkflowCopy() as copy:
        text = "".join(line for line in copy.read("config.yaml").splitlines(True) if not line.startswith("min_mapping_quality:"))
        copy.put("config.yaml", text)
        copy.finish(PAIRED, quality=2)
        copy.finish(SINGLE, "single", quality=10)
        check_skipped(copy, selected=PAIRED)
        check_stopped(copy, f"{RESULTS}: {SINGLE}.", "This run asks for min_mapping_quality 2.", selected=SINGLE)
        copy.put("config.yaml", text + 'min_mapping_quality: "10"\n')
        check_skipped(copy, selected=SINGLE)


def test_results_that_lost_a_file_stop_on_another_threshold_too():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, sample_marker=False)
        os.remove(copy.path(f"results/{PAIRED}/{PAIRED}_all.bw"))
        check_stopped(copy, f"{RESULTS}: {PAIRED}.", selected=PAIRED, **with_quality(10))
        check_goes_on(copy, {"copy_results": 1}, selected=PAIRED)


def test_each_way_out_works_when_the_processing_files_were_kept_too():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        copy.keep_processing(PAIRED, [PAIRED])
        new = with_quality(10)
        check_stopped(copy, RESULTS, "  - Use a new results_dir and a new processing_dir.",
                      f"move these folders aside and run the workflow again: results/{PAIRED}, processing/{PAIRED}.", selected=PAIRED, **new)
        check_skipped(copy, selected=PAIRED)
        check_goes_on(copy, {"align_paired_end": 1, "featurecounts_paired_unique": 1}, selected=PAIRED, results="results_2", processing="processing_2", **new)
        for folder in (f"results/{PAIRED}", f"processing/{PAIRED}"):
            copy.move_aside(folder)
        recounted = {"align_paired_end": 0, "generate_unique_reads_coverage_paired": 1, "featurecounts_paired_unique": 1, "copy_results": 1}
        check_goes_on(copy, recounted, selected=PAIRED, **new)


def test_each_way_out_works_next_to_a_sample_with_kept_counts_and_no_results():
    batch, new = f"{PAIRED},{SINGLE}", with_quality(10)
    counted = {"featurecounts_paired_unique": 1, "featurecounts_single_unique": 1, "copy_results": 2}
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        copy.keep_processing(SINGLE, [SINGLE])
        check_stopped(copy, f"{RESULTS}: {PAIRED}.", "  - Set min_mapping_quality to 2. The workflow then keeps these results.",
                      "  - Use a new results_dir and a new processing_dir.",
                      f"move these folders aside and run the workflow again: results/{PAIRED}, processing/{SINGLE}.", selected=batch, **new)
        check_goes_on(copy, {"featurecounts_paired_unique": 0, "featurecounts_single_unique": 0, "copy_results": 1}, selected=batch)
        check_goes_on(copy, counted, selected=batch, results="results_2", processing="processing_2", **new)
        for folder in (f"results/{PAIRED}", f"processing/{SINGLE}"):
            copy.move_aside(folder)
        check_goes_on(copy, counted, selected=batch, **new)


def test_run_tags_of_different_thresholds_are_named_with_the_samples_to_select():
    with WorkflowCopy() as copy:
        sheet = copy.write_sheet({**GROUP, SINGLE: ""})
        copy.finish("GROUP", quality=2)
        copy.finish(SINGLE, "single", quality=10)
        check_stopped(copy, f"{RESULTS}: GROUP.", f"  - Set min_mapping_quality to 2 and selected_samples to {PAIRED},{PAIRED_2}.", sheet=sheet, **with_quality(10))
        check_skipped(copy, sheet=sheet, selected=f"{PAIRED},{PAIRED_2}")


def test_kept_unique_counts_of_another_threshold_are_not_published():
    for sample in (PAIRED, SINGLE, NANOPORE):
        kind = kind_of(sample)
        with WorkflowCopy() as copy:
            # The placeholders have no records of Snakemake, so it would copy them as they are.
            copy.keep_processing(sample, [sample])
            check_stopped(copy, f"{KEPT}: {sample}.", "This run asks for min_mapping_quality 10.",
                          f"  {unique_table(sample, kind, 'processing')} was made with min_mapping_quality 2.",
                          f"Move these folders aside and run the workflow again:\n  processing/{sample}\n", selected=sample, **with_quality(10))
            check_goes_on(copy, {f"featurecounts_{kind}_unique": 0, "copy_results": 1}, selected=sample)
            copy.move_aside(f"processing/{sample}")
            check_goes_on(copy, {f"featurecounts_{kind}_unique": 1, "copy_results": 1}, selected=sample, **with_quality(10))


def test_a_target_asked_by_name_does_not_replace_results_with_kept_counts_of_another_threshold():
    target = f"results/{PAIRED}/copy_complete.txt"
    with WorkflowCopy() as copy:
        copy.finish(PAIRED, quality=10)
        copy.keep_processing(PAIRED, [PAIRED])
        check_stopped(copy, f"{KEPT}: {PAIRED}.", arguments=("--force", target), selected=PAIRED, **with_quality(10))


def test_a_skipped_table_that_does_not_tell_its_threshold_does_not_stop_the_run():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        copy.put(unique_table(PAIRED), "Geneid\tChr\n")
        for quality in (None, 10):
            check_skipped(copy, selected=PAIRED, **with_quality(quality))


def test_the_threshold_is_read_from_the_first_line_of_a_count_table():
    from count_strandedness import read_count_mapping_quality

    table = count_table(1, quality=10)
    cases = [(table, 10), (table.replace('"-Q" "10" ', ""), 0), (table.replace('"-g" "gene_id"', '"-g" "-Q"'), 10),
             (table.replace('"10"', '"ten"'), None), (table.replace('"-Q" "10"', '"-Q" "10" "-Q" "2"'), None), ("Geneid\tChr\n", None), ("", None)]
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "table.txt")
        for text, expected in cases:
            with open(path, "w") as out:
                out.write(text)
            try:
                found = read_count_mapping_quality(path)
            except ValueError:
                found = None
            assert found == expected, f"Expected {expected}, found {found} in {text[:250]!r}"


def test_the_commands_of_the_counting_rules_are_read_with_their_threshold():
    """Take the commands from the rules, so that a new option in a rule cannot hide the threshold of its table"""
    from count_strandedness import read_count_mapping_quality

    with WorkflowCopy() as copy:
        path = os.path.join(copy.root, "table.txt")
        run = copy.dry_run("--printshellcmds", **with_quality(10))
        found = []
        for command in re.findall(r"^ *featureCounts ((?:.*\\\n)+)", run.text, re.M):
            arguments = command.replace("\\\n", " ").split()
            with open(path, "w") as out:
                out.write('# Program:featureCounts v2.1.1; Command:"featureCounts" ' + "".join(f'"{argument}" ' for argument in arguments) + "\n")
            found.append(("_unique.txt" in command, read_count_mapping_quality(path)))
        assert sorted(found) == [(False, 0)] * len(ALL_SAMPLES) + [(True, 10)] * len(ALL_SAMPLES), found


if __name__ == "__main__":
    run_tests(globals(), "threshold of the unique counts")
