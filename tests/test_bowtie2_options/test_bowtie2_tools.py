#!/usr/bin/env python3
"""Runs the whole pipeline with two values of bowtie2_options and compares the alignments and the counts.

    python tests/test_bowtie2_options/test_bowtie2_tools.py [options for snakemake, for example --use-conda]

One run leaves bowtie2_options out. The other run has the options --very-sensitive --no-discordant --phred33
with min_mapping_quality 10 and write_cram. The checks share the files of these two runs. The script needs the
pipeline tools. It takes samtools from SAMTOOLS, from the PATH or from the conda environments of Snakemake.
"""
import glob
import os
import re
import shutil
import subprocess
import sys

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from options_data import SAMPLES, SETS_OF_RUN_TAGS, expected_counts, make_data
from options_workflow import DEFAULT, END_TO_END, REPOSITORY, OptionsWorkflowCopy, run_tests

OPTIONS = sys.argv[1:]
TYPES = {"OPTIONS_SINGLE": "single", "OPTIONS_PAIRED": "paired", "OPTIONS_MERGED": "paired"}
RUNS = {"local": (DEFAULT, 2), "end_to_end": (END_TO_END, 10)}


def run(copy, *arguments, results="results_local", processing="processing_local", **settings):
    """Start the workflow on the data of this test"""
    return copy.snakemake(*OPTIONS, *arguments, results=results, processing=processing, more_config={**DATA, "copy_bam": True, **settings}, timeout=1800)


def samtools(*arguments):
    done = subprocess.run([SAMTOOLS, *arguments], capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, f"samtools {' '.join(arguments)} failed: {done.stderr}"
    return done.stdout.splitlines()


def alignments(name, run_tag):
    """Return the records of the BAM file in the results of a run as lists of their fields"""
    return [line.split("\t") for line in samtools("view", BASE.path(f"results_{name}/{run_tag}/{run_tag}.picard.bam"))]


def tail_flags(name, run_tag):
    """Return for each read with a mismatching tail whether it has a place in the genome, and the operations of its CIGAR"""
    return [(not int(fields[1]) & 4, fields[5]) for fields in alignments(name, run_tag) if fields[0].startswith("tail")]


def test_the_counts_of_both_modes_are_those_that_follow_from_the_reads():
    problems = []
    for name, (options, threshold) in RUNS.items():
        for run_tag, kind in TYPES.items():
            for reads in ("all", "unique"):
                with open(BASE.path(f"results_{name}/{run_tag}/{run_tag}_counts_{kind}_{reads}.txt")) as handle:
                    found = {fields[0]: int(fields[6]) for fields in (line.split("\t") for line in handle.readlines()[2:])}
                expected = expected_counts(run_tag, options == END_TO_END, threshold, reads == "unique")
                if found != expected:
                    problems.append(f"{name}, {run_tag}, {reads} reads: expected {expected}, found {found}")
    assert not problems, "\n      ".join(problems)


def test_only_local_mode_clips_the_ends_of_reads():
    for run_tag in TYPES:
        clipped = {name: sum("S" in fields[5] for fields in alignments(name, run_tag)) for name in RUNS}
        assert clipped["local"] > 0 and clipped["end_to_end"] == 0, f"{run_tag}: clipped alignments {clipped}"


def test_a_read_with_a_mismatching_tail_has_a_place_in_local_mode_only():
    for run_tag in TYPES:
        for name, aligned in (("local", True), ("end_to_end", False)):
            found = tail_flags(name, run_tag)
            assert found and all(place == aligned for place, _cigar in found), f"{name}, {run_tag}: {found}"
            assert not aligned or all(re.search(r"^30S|30S$", cigar) for _place, cigar in found), f"{name}, {run_tag}: {found}"


def test_a_close_second_place_gives_mapping_quality_11_in_local_mode_and_6_end_to_end():
    for run_tag in TYPES:
        for name, expected in (("local", {"11"}), ("end_to_end", {"6"})):
            found = {fields[4] for fields in alignments(name, run_tag) if fields[0].startswith("near")}
            assert found == expected, f"{name}, {run_tag}: expected {expected}, found {found}"


def test_no_discordant_reaches_bowtie2_for_pairs_and_does_no_harm_for_single_reads():
    for run_tag, kind in TYPES.items():
        found = {name: {field for fields in alignments(name, run_tag) if fields[0].startswith("far") for field in fields[11:] if field.startswith("YT:")}
                 for name in RUNS}
        expected = {"local": {"YT:Z:DP"}, "end_to_end": {"YT:Z:UP"}} if kind == "paired" else dict.fromkeys(RUNS, {"YT:Z:UU"})
        assert found == expected, f"{run_tag}: expected {expected}, found {found}"


def test_the_logs_name_the_options_that_bowtie2_got():
    for name, (options, _threshold) in RUNS.items():
        for sample, read_type, _set, _run_tag in SAMPLES:
            log = BASE.read(f"processing_{name}/{sample}/logs/alignment_{read_type}.log")
            assert f"Command: bowtie2 {options} -p 1 -x " in log, f"The log of {sample} does not name the options {options}."


def test_the_header_line_of_bowtie2_stays_through_every_step():
    for name, (options, _threshold) in RUNS.items():
        files = [(f"processing_{name}/{sample}/{sample}.bam", 1) for sample, *_rest in SAMPLES]
        for run_tag, sets in SETS_OF_RUN_TAGS.items():
            files += [(path, len(sets)) for path in (f"processing_{name}/merged/{run_tag}/{run_tag}.bam", f"processing_{name}/{run_tag}/{run_tag}.picard.bam",
                                                     f"results_{name}/{run_tag}/{run_tag}.picard.bam")]
            if name == "end_to_end":
                files.append((f"results_{name}/{run_tag}/{run_tag}.cram", len(sets)))
        for path, number in files:
            lines = [line for line in samtools("view", "-H", BASE.path(path)) if line.startswith("@PG") and "PN:bowtie2" in line]
            assert len(lines) == number and all(f" --wrapper basic-0 {options} -p 1 -x " in line for line in lines), f"{path}: {lines}"


def test_the_results_record_the_options():
    for name, (options, _threshold) in RUNS.items():
        assert f"- Bowtie2 options: {options}\n" in BASE.read(f"results_{name}/copy_complete_all.txt")
        for run_tag in TYPES:
            assert f"Bowtie2 options of the alignment: {options}\n" in BASE.read(f"results_{name}/{run_tag}/copy_complete.txt"), f"{name}, {run_tag}"


def test_the_cram_files_of_the_end_to_end_run_passed_their_checks():
    for run_tag in TYPES:
        rows = [line.split("\t")[:2] for line in BASE.read(f"results_end_to_end/{run_tag}/cram_check.tsv").splitlines()[1:]]
        assert len(rows) == 6 and all(result == "pass" for _check, result in rows), f"{run_tag}: {rows}"


def test_other_options_stop_on_the_real_files_and_the_ways_out_give_the_right_counts():
    selected = "OPTIONS_MERGED_1,OPTIONS_MERGED_2"
    with OptionsWorkflowCopy() as copy:
        for folder in ("processing_local", "results_local"):
            shutil.copytree(BASE.path(folder), copy.path(folder))
        other = {"bowtie2_options": END_TO_END, "min_mapping_quality": 10, "selected_samples": selected}
        stopped = run(copy, **other)
        assert stopped.code == 1 and f"results_local/OPTIONS_MERGED/copy_complete.txt records {DEFAULT}." in stopped.text, stopped.tail()
        # A new results folder alone is not enough, because the kept alignments are those of the first run.
        stopped = run(copy, results="results_new", **other)
        assert stopped.code == 1 and f"processing_local/OPTIONS_MERGED_1/OPTIONS_MERGED_1.bam was aligned with {DEFAULT}." in stopped.text, stopped.tail()
        assert f"processing_local/OPTIONS_MERGED/OPTIONS_MERGED.picard.bam was aligned with {DEFAULT}." in stopped.text, stopped.tail()
        folders = re.search(r"Move these folders aside and run the workflow again:\n((?:  \S+\n)+)", stopped.text).group(1).split()
        for folder in folders:
            copy.move_aside(folder)
        done = run(copy, results="results_new", **other)
        assert done.code == 0, done.tail()
        for reads in ("all", "unique"):
            name = f"OPTIONS_MERGED/OPTIONS_MERGED_counts_paired_{reads}.txt"
            assert copy.read(f"results_new/{name}").split("\n", 2)[2] == BASE.read(f"results_end_to_end/{name}").split("\n", 2)[2], f"{name} differs."


def test_options_that_bowtie2_itself_refuses_leave_its_message_in_the_log():
    with OptionsWorkflowCopy() as copy:
        stopped = run(copy, "processing_local/OPTIONS_PAIRED/OPTIONS_PAIRED.bam", bowtie2_options="--very-sensitive-local --score-min L,-0.6,-0.6", selected_samples="OPTIONS_PAIRED")
        log = copy.read("processing_local/OPTIONS_PAIRED/logs/alignment_paired.log")
        assert stopped.code == 1 and "Error: the match penalty is greater than 0" in log.split("Messages of bowtie2:", 1)[-1], f"The log does not hold the message: {log[-800:]}"


def find_samtools(prefix):
    """Return the samtools in SAMTOOLS, on the PATH or in the conda environments below the prefix"""
    return os.environ.get("SAMTOOLS") or shutil.which("samtools") or next(iter(sorted(glob.glob(os.path.join(prefix, "*", "bin", "samtools")))), None)


if __name__ == "__main__":
    names = [name for name in OPTIONS if name.startswith("test_")]
    OPTIONS = [option for option in OPTIONS if option not in names]
    sys.argv = [sys.argv[0], *names]  # the other arguments are options for Snakemake
    PREFIX = os.path.join(REPOSITORY, ".snakemake", "conda")
    for number, option in enumerate(OPTIONS):
        if option.startswith("--conda-prefix"):
            PREFIX = option.split("=", 1)[1] if "=" in option else OPTIONS[number + 1]
    if "--use-conda" in OPTIONS and not any(option.startswith("--conda-prefix") for option in OPTIONS):
        OPTIONS = ["--conda-prefix", PREFIX, *OPTIONS]
    with OptionsWorkflowCopy() as BASE:
        DATA = make_data(os.path.join(BASE.root, "data"))
        for run_name, settings in (("local", {}), ("end_to_end", {"bowtie2_options": END_TO_END, "min_mapping_quality": 10, "write_cram": True})):
            first = run(BASE, results=f"results_{run_name}", processing=f"processing_{run_name}", **settings)
            if first.code != 0:
                print(f"FAIL  the pipeline run {run_name} that the checks start from ended with an error. {first.tail()}")
                sys.exit(1)
        SAMTOOLS = find_samtools(PREFIX)
        if not SAMTOOLS:
            print("No samtools was found. Set SAMTOOLS to the path of samtools and run the test again.")
            sys.exit(1)
        run_tests(globals(), "bowtie2_options with the pipeline tools", at_a_time=1 if "--use-conda" in OPTIONS else 4)
