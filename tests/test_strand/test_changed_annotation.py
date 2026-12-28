#!/usr/bin/env python3
"""Checks that one set of results never mixes the counts of two annotations.

    python tests/test_strand/test_changed_annotation.py

The checks need no pipeline tools. A small script takes the place of gffread.
"""
import os
import re
import shutil
import sys

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import NANOPORE, PAIRED, PAIRED_2, REPOSITORY, SINGLE, WorkflowCopy, count_table, read_gene_columns, run_tests

sys.path.insert(0, os.path.join(REPOSITORY, "rules"))
from count_annotation import AnnotationCheck, read_gtf_genes  # noqa: E402

ANNOTATION = "tests/test_strand/genome/strand_annotation.gtf"
REFUSED = "ERROR: The counts in the results of these run tags were not made with the annotation of this run: "
CHANGES = {
    "a gene has another name": ('gene_id "geneA"', 'gene_id "geneX"'),
    "a gene has another position": ("\t301\t900\t", "\t301\t930\t"),
    "a gene is on the other strand": ("\t301\t900\t.\t+", "\t301\t900\t.\t-"),
}


def change(copy, old, new, name="changed.gtf"):
    """Write a changed copy of the annotation, with a file time before all results, and return its name"""
    text = copy.read(ANNOTATION)
    assert old in text, f"The annotation does not hold {old!r}."
    copy.put(name, text.replace(old, new))
    os.utime(copy.path(name), (copy.start, copy.start))
    return name


def fake_gffread(copy, commands):
    """Write a gffread that runs the bash commands and return its folder. $1 is the GFF file and $4 the output."""
    os.chmod(copy.put("programs/gffread", f"#!/bin/bash\n{commands}\n"), 0o755)
    return copy.path("programs")


def job_only_gffread(copy):
    """Write a gffread that works only in the job, as with a conda environment for each rule, and return its folder.

    The GFF files of these checks hold GTF lines, so the conversion is a copy.
    """
    return fake_gffread(copy, 'case "$4" in processing/*) cp "$1" "$4";; *) exit 1;; esac')


def counting_jobs(run):
    return sorted(rule for rule in run.jobs if rule.startswith("featurecounts_"))


def write_annotations(copy, *paths):
    """Write the annotation of the strand test with geneA to the first path and with geneX to the others"""
    for path in paths:
        name = change(copy, *CHANGES["a gene has another name"], path) if path != paths[0] else copy.put(path, copy.read(ANNOTATION))
        os.utime(copy.path(name), (copy.start, copy.start))


def prepare(copy, annotation, **settings):
    """Plan a run with the annotation, convert the annotation when the plan does, and return (plan, conversion or None, counted lines).

    The counted lines are the text of the annotation that featureCounts would read.
    """
    settings["more_config"] = {"gtf_file": annotation, **settings.get("more_config", {})}
    plan = copy.dry_run("--printshellcmds", **settings)
    assert plan.code == 0, f"{annotation}: {plan.tail()}"
    counted = re.search(r"-a (\S+)", plan.text).group(1)
    conversion = copy.snakemake(counted, **settings) if "prepare_annotation" in plan.jobs else None
    return plan, conversion, copy.read(counted) if copy.exists(counted) else ""


def write_counts(copy, folder, run_tag, annotation, strand=False):
    """Write count tables with the genes of the annotation over those of a paired run tag"""
    genes = read_gene_columns(copy.path(annotation))
    names = [f"strand/{run_tag}_counts_paired_all_s{value}.txt" for value in (1, 2)] if strand else [
        f"{run_tag}_counts_paired_{reads}.txt" for reads in ("all", "unique")]
    for name in names:
        copy.put(f"{folder}/{run_tag}/{name}", count_table(0, gene_columns=genes))


def test_results_of_another_annotation_stop_the_workflow():
    for title, (old, new) in CHANGES.items():
        with WorkflowCopy() as copy:
            copy.finish(PAIRED)
            settings = {"more_config": {"gtf_file": change(copy, old, new)}}
            before = copy.snapshot("results")
            # The finished sample alone, and together with a sample that would get other counts
            for run_tags in ({PAIRED: ""}, {PAIRED: "", SINGLE: ""}):
                for options in ([], ["--dry-run"]):
                    run = copy.snakemake(*options, sheet=copy.write_sheet(run_tags), **settings)
                    assert run.code == 1 and run.says(f"{REFUSED}{PAIRED}."), f"{title}, {options}: {run.tail()}"
            assert "geneA" in run.text or "geneX" in run.text, f"{title}: the message names no gene."
            assert copy.snapshot("results") == before, f"{title}: the refused run changed the results."
            assert not copy.exists("processing"), f"{title}: the refused run wrote to the processing folder."


def test_another_feature_type_stops_the_workflow():
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        annotation = change(copy, "\texon\t301\t900", "\texon\t301\t950")
        run = copy.dry_run(sheet=copy.write_sheet({PAIRED: ""}), more_config={"gtf_file": annotation, "feature_type": "exon"})
        assert run.code == 1 and "feature_type to CDS" in run.text, run.tail()


def test_a_change_that_featurecounts_does_not_read_stops_nothing():
    for old, new in (("strand_genome\tPrediction\ttranscript\t301", "# comment\nstrand_genome\tPrediction\ttranscript\t301"),
                     ('transcript_id "geneA.1"', 'transcript_id "other"')):
        with WorkflowCopy() as copy:
            copy.finish(PAIRED)
            run = copy.dry_run(sheet=copy.write_sheet({PAIRED: "", SINGLE: ""}), more_config={"gtf_file": change(copy, old, new)})
            assert run.code == 0 and counting_jobs(run) == ["featurecounts_single_all", "featurecounts_single_unique"], run.tail()


def test_the_workflow_goes_on_after_each_way_of_the_message():
    old, new = CHANGES["a gene has another name"]
    with WorkflowCopy() as copy:
        copy.finish(PAIRED)
        sheet = copy.write_sheet({PAIRED: "", SINGLE: ""})
        changed = {"more_config": {"gtf_file": change(copy, old, new)}}
        for title, results, settings in (("old annotation", "results", {}), ("new results_dir", "new_results", changed)):
            run = copy.dry_run(sheet=sheet, results=results, **settings)
            assert run.code == 0, f"{title}: {run.tail()}"
        copy.move_aside(f"results/{PAIRED}")
        run = copy.dry_run(sheet=sheet, **changed)
        assert run.code == 0 and run.jobs["copy_results"] == 2, run.tail()


def test_kept_counts_of_another_annotation_are_made_again():
    old, new = CHANGES["a gene has another name"]
    for name in ("strand_annotation.gtf", "other_name.gtf"):
        with WorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED])
            sheet = copy.write_sheet({PAIRED: ""})
            run = copy.dry_run(sheet=sheet)
            assert run.code == 0 and not counting_jobs(run), f"The workflow does not use the kept counts. {run.tail()}"
            run = copy.dry_run(sheet=sheet, more_config={"gtf_file": change(copy, old, new, f"other/{name}")})
            assert run.code == 0 and counting_jobs(run) == ["featurecounts_paired_all", "featurecounts_paired_unique"], f"{name}: {run.tail()}"
            assert "geneX" in copy.read(f"processing/reference/{name}"), f"{name}: the processing folder holds the old annotation."


def test_a_write_protected_annotation_is_replaced_in_the_processing_folder():
    # A normal user cannot write into the protected copy. As root this check passes in any case.
    old, new = CHANGES["a gene has another name"]
    for newer in (False, True):
        with WorkflowCopy() as copy:
            copy.keep_processing(PAIRED, [PAIRED])
            staged = "processing/reference/strand_annotation.gtf"
            os.chmod(copy.path(staged), 0o444)
            annotation = change(copy, old, new, "other/strand_annotation.gtf")
            if newer:
                os.utime(copy.path(annotation))
            os.chmod(copy.path(annotation), 0o444)
            run = copy.dry_run(sheet=copy.write_sheet({PAIRED: ""}), more_config={"gtf_file": annotation})
            assert run.code == 0 and counting_jobs(run) == ["featurecounts_paired_all", "featurecounts_paired_unique"], run.tail()
            assert "geneX" in copy.read(staged), "The processing folder holds the old annotation."


def test_a_gff_annotation_is_converted_and_compared():
    old, new = CHANGES["a gene has another name"]
    with WorkflowCopy() as copy:
        copy.finish(NANOPORE, "single")
        copy.put("annotation.gff", "##gff-version 3\n")
        settings = {"sheet": copy.write_sheet({NANOPORE: ""}), "more_config": {"gtf_file": "annotation.gff"}}
        run = copy.dry_run(programs=fake_gffread(copy, f'cp {ANNOTATION} "$4"'), **settings)
        assert run.code == 0 and "Note: The start" not in run.text, run.tail()
        run = copy.dry_run(programs=fake_gffread(copy, f'cp {change(copy, old, new)} "$4"'), **settings)
        assert run.code == 1 and run.says(f"{REFUSED}{NANOPORE}."), run.tail()


def test_the_conversion_job_compares_when_the_start_cannot():
    old, new = CHANGES["a gene has another name"]
    with WorkflowCopy() as copy:
        copy.finish(NANOPORE, "single")
        copy.put("annotation.gff", "##gff-version 3\n")
        before = copy.snapshot("results")
        target = "processing/reference/converted/annotation.gff/annotation.gtf"
        settings = {"sheet": copy.write_sheet({NANOPORE: "", PAIRED: ""}), "more_config": {"gtf_file": "annotation.gff"}}
        # This gffread works only for the job, as with a conda environment for each rule.
        for source, code in ((change(copy, old, new), 1), (ANNOTATION, 0)):
            programs = fake_gffread(copy, f'case "$4" in processing/*) cp {source} "$4";; *) exit 1;; esac')
            run = copy.snakemake(target, programs=programs, **settings)
            assert run.code == code and "Note: The start did not compare" in run.text, f"{source}: {run.tail()}"
            assert (f"{REFUSED}{NANOPORE}." in run.text) == bool(code), f"{source}: {run.tail()}"
            assert copy.exists(target) != bool(code), f"{source}: the converted annotation is {'there' if code else 'missing'}."
        assert copy.snapshot("results") == before, "The run changed the results."


def test_the_annotation_is_read_as_featurecounts_reads_it():
    # The expected genes are those that featureCounts 2.1.1 wrote for the same lines.
    lines = [
        ("1", "10", ".", 'gene_id "dot";'), ("40", "50", "+", 'gene_id "twice";'), ("40", "50", "+", 'gene_id "twice";'),
        ("45", "60", "+", 'gene_id "twice";'), ("90", "99", "-", "gene_id bare;"),
        ("100", "110", "+", 'transcript_id "t1"; gene_id "second"; note "a;b"'), ("120", "130", "+", 'note "x; gene_id y"; gene_id "quoted"'),
        ("140", "150", "+", 'gene_id "with space";'), ("160", "170", "+", "gene_id=equals;x=1"), ("0200", "0210", "+", 'gene_id "zeros";'),
    ]
    expected = {
        "dot": {("1", "10", ".")}, "twice": {("40", "50", "+"), ("45", "60", "+")}, "bare": {("90", "99", "-")}, "second": {("100", "110", "+")},
        "quoted": {("120", "130", "+")}, "with space": {("140", "150", "+")}, "equals": {("160", "170", "+")}, "zeros": {("200", "210", "+")},
    }
    with WorkflowCopy() as copy:
        for end in ("\n", "\r\n"):
            path = copy.put("odd.gtf", "# comment" + end + "".join(
                "\t".join(["chr1", "x", "CDS", start, stop, ".", strand, ".", text]) + end for start, stop, strand, text in lines))
            found = read_gtf_genes(path, "CDS", "gene_id")
            assert found == {gene: {("chr1", *feature) for feature in features} for gene, features in expected.items()}, found


def test_a_table_that_cannot_be_read_stops_nothing():
    with WorkflowCopy() as copy:
        check = AnnotationCheck(lambda: {})
        whole = count_table(0)
        assert check.find_difference(copy.put("table.txt", whole)), "The check does not see that a table differs."
        for text in ("", "old\n", "Geneid\tChr\n", whole.split("\n")[0] + "\n", whole.replace("# Program", "Program"), whole[:-20]):
            assert check.find_difference(copy.put("table.txt", text)) is None, f"The check compares {text[-40:]!r}."
        assert check.find_difference(copy.path("missing.txt")) is None


def test_a_line_that_was_cut_off_makes_a_table_unreadable():
    genes = {columns.split("\t")[0]: {tuple(columns.split("\t")[1:5])} for columns in read_gene_columns()}
    with WorkflowCopy() as copy:
        check = AnnotationCheck(lambda: genes)
        whole = count_table(0)
        assert check.find_difference(copy.put("table.txt", whole)) is None, "The whole table does not fit."
        start = whole.rstrip("\n").rindex("\n") + 1
        columns = whole[start:].split("\t")
        ends = [start + len("\t".join(columns[:number])) for number in range(1, 6)]
        for end in [start + 2, *ends, *(end + 1 for end in ends), ends[2] - 1]:
            assert check.find_difference(copy.put("table.txt", whole[:end])) is None, f"The check compares a line that ends with {whole[start:end]!r}."


def test_a_supplied_gtf_never_takes_the_place_of_a_conversion():
    # The annotations have the same name without the ending. The last three switches repeat the first ones.
    for first, second in (("genes.gff", "genes.gtf"), ("genes.gtf", "genes.gff"), ("genes.gff", "genes.gff3")):
        for records in (True, False):
            with WorkflowCopy() as copy:
                write_annotations(copy, f"v1/{first}", f"v2/{second}")
                copy.keep_processing(NANOPORE, [NANOPORE], "duplicates")
                settings = {"sheet": copy.write_sheet({NANOPORE: ""}), "programs": fake_gffread(copy, 'cp "$1" "$4"')}
                for annotation, gene in 2 * ((f"v1/{first}", "geneA"), (f"v2/{second}", "geneX")):
                    _plan, _conversion, counted = prepare(copy, annotation, **settings)
                    assert f'gene_id "{gene}"' in counted, f"{first} and {second}, records {records}: the counts for {annotation} would miss {gene}."
                    if not records:
                        copy.forget_records()


def test_a_replaced_gff_is_converted_again_with_any_file_time():
    # Each time is relative to the time of the conversion before it. The start has no gffread.
    for age in (-50000, 50000):
        for records in (True, False):
            with WorkflowCopy() as copy:
                write_annotations(copy, "v1/genes.gff", "v2/genes.gff")
                copy.keep_processing(PAIRED, [PAIRED])
                settings = {"sheet": copy.write_sheet({PAIRED: ""}), "programs": job_only_gffread(copy)}
                prepare(copy, "v1/genes.gff", **settings)
                for annotation, gene in (("v2/genes.gff", "geneX"), ("v1/genes.gff", "geneA"), ("v2/genes.gff", "geneX")):
                    if not records:
                        copy.forget_records()
                    write_counts(copy, "processing", PAIRED, "v1/genes.gff" if gene == "geneX" else "v2/genes.gff")
                    for name in copy.main_files(PAIRED):
                        os.utime(copy.path(f"processing/{PAIRED}/{name}"))
                    now = os.stat(copy.path(f"processing/{PAIRED}/{name}")).st_mtime
                    os.utime(copy.path(annotation), (now + age, now + age))
                    plan, conversion, counted = prepare(copy, annotation, **settings)
                    label = f"{annotation}, file time {age} s, records {records}"
                    assert conversion and conversion.code == 0 and f'gene_id "{gene}"' in counted, f"{label}: {plan.tail()}"
                    assert counting_jobs(plan) == ["featurecounts_paired_all", "featurecounts_paired_unique"], f"{label}: {plan.tail()}"


def test_a_planned_run_with_another_gff_does_not_hide_the_comparison():
    # The plan replaces the copied GFF file, and the next run brings back the content that Snakemake has a record of.
    with WorkflowCopy() as copy:
        write_annotations(copy, "v1/genes.gff", "v2/genes.gff")
        copy.keep_processing(PAIRED, [PAIRED], "duplicates")
        settings = {"sheet": copy.write_sheet({PAIRED: "", NANOPORE: ""}), "programs": job_only_gffread(copy)}
        assert prepare(copy, "v2/genes.gff", **settings)[1].code == 0
        copy.dry_run(more_config={"gtf_file": "v1/genes.gff"}, **settings)
        copy.finish(NANOPORE, "single")
        before = copy.snapshot("results")
        plan, conversion, _counted = prepare(copy, "v2/genes.gff", **settings)
        assert conversion and conversion.code == 1 and f"{REFUSED}{NANOPORE}." in conversion.text, plan.tail()
        assert copy.snapshot("results") == before, "The run changed the results."


def test_the_start_compares_with_a_kept_conversion_when_gffread_is_missing():
    for records in (True, False):
        with WorkflowCopy() as copy:
            write_annotations(copy, "v1/genes.gff", "v2/genes.gff")
            copy.finish(PAIRED)
            write_counts(copy, "other_results", PAIRED, "v2/genes.gff")
            for name in copy.main_files(PAIRED):
                if not copy.exists(f"other_results/{PAIRED}/{name}"):
                    copy.put(f"other_results/{PAIRED}/{name}")
            copy.put(f"other_results/{PAIRED}/copy_complete.txt")
            alone, both = copy.write_sheet({PAIRED: ""}, "alone.csv"), copy.write_sheet({PAIRED: "", SINGLE: ""}, "both.csv")
            programs = job_only_gffread(copy)
            for annotation, fits, other in 2 * (("v1/genes.gff", "results", "other_results"), ("v2/genes.gff", "other_results", "results")):
                # Nothing proves yet that the conversion belongs to this annotation.
                note = copy.snakemake(results=other, sheet=alone, programs=programs, more_config={"gtf_file": annotation})
                assert note.code == 0 and set(note.jobs) <= {"all"} and "Note: The start did not compare" in note.text, note.tail()
                assert prepare(copy, annotation, results=fits, sheet=both, programs=programs)[1].code == 0
                if not records:
                    copy.forget_records()
                for sheet in (alone, both):
                    run = copy.dry_run(results=other, sheet=sheet, programs=programs, more_config={"gtf_file": annotation})
                    assert run.code == 1 and run.says(f"{REFUSED}{PAIRED}."), f"{annotation}, {sheet}: {run.tail()}"
                    run = copy.dry_run(results=fits, sheet=sheet, programs=programs, more_config={"gtf_file": annotation})
                    assert run.code == 0 and "Note: The start did not" not in run.text, f"{annotation}, {sheet}: {run.tail()}"
                    assert "prepare_annotation" not in run.jobs, f"{annotation}, {sheet}: {run.tail()}"


def test_kept_counts_are_made_again_when_the_start_cannot_compare_them():
    # The conversion of an earlier version of the workflow lies next to the copied GFF file.
    for old_conversion in (False, True):
        with WorkflowCopy() as copy:
            write_annotations(copy, "v1/genes.gff", "v2/genes.gff")
            copy.keep_processing(PAIRED, [PAIRED])
            if old_conversion:
                shutil.copy2(copy.path("v2/genes.gff"), copy.path("processing/reference/genes.gff"))
                copy.put("processing/reference/genes.gtf", copy.read("v1/genes.gff"))
            settings = {"sheet": copy.write_sheet({PAIRED: ""}), "programs": job_only_gffread(copy)}
            # A run for one sample does not copy the annotation to the results, so only the counting needs the conversion.
            plan = copy.dry_run(f"results/{PAIRED}/copy_complete.txt", more_config={"gtf_file": "v2/genes.gff"}, **settings)
            assert plan.code == 0 and "prepare_annotation" in plan.jobs and counting_jobs(plan), plan.tail()
            plan, conversion, counted = prepare(copy, "v2/genes.gff", **settings)
            assert conversion and conversion.code == 0 and 'gene_id "geneX"' in counted, plan.tail()
            assert counting_jobs(plan) == ["featurecounts_paired_all", "featurecounts_paired_unique"], plan.tail()


def test_kept_strand_tables_of_another_annotation_are_made_again():
    for old, new in (("v1/one.gtf", "v2/two.gtf"), ("v2/two.gtf", "v1/one.gtf")):
        with WorkflowCopy() as copy:
            write_annotations(copy, "v1/one.gtf", "v2/two.gtf")
            copy.keep_processing(PAIRED, [PAIRED], strand=True)
            write_counts(copy, "processing", PAIRED, old, strand=True)
            write_counts(copy, "processing", PAIRED, new)
            run = copy.dry_run(sheet=copy.write_sheet({PAIRED: ""}), strand_check=True, more_config={"gtf_file": new})
            assert run.code == 0 and run.jobs.get("featurecounts_paired_strand_check") == 2, f"{new}: {run.tail()}"


def test_old_kept_counts_do_not_repeat_the_counts_of_other_samples():
    staged = "processing/reference/strand_annotation.gtf"
    with WorkflowCopy() as copy:
        write_annotations(copy, "v1/strand_annotation.gtf", "v2/strand_annotation.gtf")
        # The counts of the first sample are older than the copied annotation, and the second sample was counted after it.
        copy.keep_processing(PAIRED, [PAIRED])
        copy.clock += 1
        copied_at = copy.clock
        copy.keep_processing(PAIRED_2, [PAIRED_2])
        for name in os.listdir(copy.path("processing/reference")):
            os.utime(copy.path("processing/reference", name), (copy.start, copy.start))
        shutil.copy2(copy.path("v2/strand_annotation.gtf"), copy.path(staged))
        os.utime(copy.path(staged), (copied_at, copied_at))
        times = {name: os.stat(copy.path(f"processing/{PAIRED_2}/{name}")).st_mtime for name in copy.main_files(PAIRED_2)}
        write_counts(copy, "processing", PAIRED_2, "v2/strand_annotation.gtf")
        for name, counted_at in times.items():
            os.utime(copy.path(f"processing/{PAIRED_2}/{name}"), (counted_at, counted_at))
        before = os.stat(copy.path(staged)).st_mtime_ns
        for _start in range(2):
            run = copy.dry_run(sheet=copy.write_sheet({PAIRED: "", PAIRED_2: ""}), more_config={"gtf_file": "v2/strand_annotation.gtf"})
            assert run.code == 0 and run.jobs.get("featurecounts_paired_all") == 1, run.tail()
            assert os.stat(copy.path(staged)).st_mtime_ns == before, "The start gave the copied annotation a new time."


def test_kept_counts_of_another_annotation_never_replace_finished_results():
    refused = f"ERROR: Cannot copy the results of {PAIRED} again from the processing folder."
    target = f"results/{PAIRED}/copy_complete.txt"
    for old, new in (("v1/one.gtf", "v2/two.gtf"), ("v2/two.gtf", "v1/one.gtf"), ("v1/one.gff", "v2/two.gff")):
        for strand in (False, True):
            with WorkflowCopy() as copy:
                write_annotations(copy, *sorted((old, new)))
                copy.keep_processing(PAIRED, [PAIRED], strand=True)
                copy.finish(PAIRED, strand=True)
                write_counts(copy, "results", PAIRED, new)
                # Only the strand tables of the processing folder have the other annotation, or only the main tables.
                write_counts(copy, "processing", PAIRED, new if strand else old)
                write_counts(copy, "processing", PAIRED, old if strand else new, strand=True)
                settings = {"sheet": copy.write_sheet({PAIRED: ""}), "strand_check": strand, "more_config": {"gtf_file": new}}
                if new.endswith(".gff"):
                    settings["programs"] = job_only_gffread(copy)
                before = copy.snapshot("results")
                for options in ([], ["--dry-run"]):
                    run = copy.snakemake(*options, "--force", target, **settings)
                    assert run.code == 1 and run.says(refused), f"{new}, strand {strand}, {options}: {run.tail()}"
                assert copy.snapshot("results") == before, f"{new}, strand {strand}: the refused run changed the results."
                copy.move_aside(f"results/{PAIRED}")
                run = copy.dry_run("--force", target, **settings)
                assert run.code == 0 and counting_jobs(run), f"{new}, strand {strand}: {run.tail()}"


def test_kept_counts_that_fit_can_be_copied_again():
    with WorkflowCopy() as copy:
        copy.keep_processing(PAIRED, [PAIRED])
        copy.finish(PAIRED)
        run = copy.dry_run("--force", f"results/{PAIRED}/copy_complete.txt", sheet=copy.write_sheet({PAIRED: ""}))
        assert run.code == 0 and run.jobs == {"copy_results": 1}, run.tail()


def test_a_leftover_of_a_stopped_copy_does_not_break_the_next_copy():
    # A normal user cannot write into the protected leftover. As root this check passes in any case.
    for newer in (False, True):
        with WorkflowCopy() as copy:
            write_annotations(copy, "v1/strand_annotation.gtf", "v2/strand_annotation.gtf")
            copy.keep_processing(PAIRED, [PAIRED])
            staged = "processing/reference/strand_annotation.gtf"
            os.chmod(copy.put(f"{staged}.part", "half a li"), 0o444)
            if newer:
                os.utime(copy.path("v2/strand_annotation.gtf"))
            run = copy.dry_run(sheet=copy.write_sheet({PAIRED: ""}), more_config={"gtf_file": "v2/strand_annotation.gtf"})
            assert run.code == 0 and counting_jobs(run), run.tail()
            assert "geneX" in copy.read(staged) and not copy.exists(f"{staged}.part"), "The processing folder holds the old annotation."


def test_a_failed_copy_of_the_annotation_stops_the_workflow():
    for newer in (False, True):
        with WorkflowCopy() as copy:
            write_annotations(copy, "v1/strand_annotation.gtf", "v2/strand_annotation.gtf")
            copy.keep_processing(PAIRED, [PAIRED])
            if newer:
                os.utime(copy.path("v2/strand_annotation.gtf"))
            # A folder at the temporary name makes the copy fail, also for root.
            blocked = "processing/reference/strand_annotation.gtf.part"
            copy.put(f"{blocked}/file.txt")
            settings = {"sheet": copy.write_sheet({PAIRED: ""}), "more_config": {"gtf_file": "v2/strand_annotation.gtf"}}
            run = copy.dry_run(**settings)
            assert run.code == 1 and "ERROR: Cannot copy the annotation v2/strand_annotation.gtf to " in run.text and not run.total, run.tail()
            copy.move_aside(blocked)
            # Root can read a file without permissions.
            if os.geteuid():
                os.chmod(copy.path("v2/strand_annotation.gtf"), 0)
                run = copy.dry_run(**settings)
                assert run.code == 1 and "ERROR: Cannot copy the annotation v2/strand_annotation.gtf to " in run.text, run.tail()
                os.chmod(copy.path("v2/strand_annotation.gtf"), 0o644)
            run = copy.dry_run(**settings)
            assert run.code == 0 and counting_jobs(run), run.tail()


if __name__ == "__main__":
    run_tests(globals(), "changed annotation")
