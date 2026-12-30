#!/usr/bin/env python3
"""Checks of the minimap2 command that the workflow builds for nanopore reads.

    python tests/test_strand/test_nanopore_command.py

The checks start Snakemake in temporary copies of the workflow. They need Snakemake, but
none of the pipeline tools. The last check runs the alignment job with small programs in
the place of minimap2 and samtools.
"""
import os
import re
import shlex
import sys

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import NANOPORE, WorkflowCopy, run_tests

BAM = f"processing/{NANOPORE}/{NANOPORE}.bam"
READS = f"processing/{NANOPORE}/{NANOPORE}.fastq.gz"
REFERENCE = "processing/reference/strand_genome.fa"
# The options of earlier versions. Another alignment would not fit the results of those versions.
OPTIONS = ["-ax", "splice", "-uf", "-k14", "-G", "10000"]
# minimap2 reads the two characters backslash and t as a tab.
READ_GROUP = rf"@RG\tID:{NANOPORE}\tSM:{NANOPORE}\tLB:{NANOPORE}_lib\tPU:{NANOPORE}_unit\tPL:ONT"


def expected_words(threads):
    """Return the words of the minimap2 command for a number of threads"""
    return ["minimap2", *OPTIONS, "-t", str(threads), "-R", READ_GROUP, REFERENCE, READS]


def planned_commands(copy, **more_config):
    """Return the minimap2 command of a dry run and the command that the job writes to its log, each as words"""
    run = copy.dry_run("--printshellcmds", "--cores", "8", BAM, selected=NANOPORE, more_config=more_config)
    assert run.code == 0 and run.jobs.get("align_nanopore") == 1, run.tail()
    commands = re.findall(r"^\s*(minimap2 .*?) 2> ", run.text, re.M)
    logged = re.findall(r'^\s*echo "Command: (minimap2 .*?)" >> ', run.text, re.M)
    assert len(commands) == 1 and len(logged) == 1, f"Expected one command and one log line, found {commands} and {logged}."
    return shlex.split(commands[0]), shlex.split(logged[0])


def test_the_command_holds_the_options_of_earlier_versions_and_the_read_group_of_the_sample():
    with WorkflowCopy() as copy:
        command, _logged = planned_commands(copy)
        assert command == expected_words(1), f"The command is {command}."


def test_the_command_holds_one_thread_option_with_the_threads_of_the_job():
    with WorkflowCopy() as copy:
        # Snakemake gives a job no more threads than the cores of the run.
        for setting, threads in ((1, 1), (6, 6), (24, 8)):
            command, _logged = planned_commands(copy, cores_nanopore_align=setting)
            assert command.count("-t") == 1 and command == expected_words(threads), f"With cores_nanopore_align={setting} the command is {command}."


def test_the_log_gets_the_command_that_runs():
    with WorkflowCopy() as copy:
        command, logged = planned_commands(copy, cores_nanopore_align=6)
        assert logged == command, f"The log gets {logged}, but the job runs {command}."


def test_a_configuration_that_still_holds_nanopore_preset_builds_the_same_command():
    with WorkflowCopy() as copy:
        for value in ("map-ont", "splice", "sr"):
            command, logged = planned_commands(copy, nanopore_preset=value)
            assert command == logged == expected_words(1), f"With nanopore_preset={value} the command is {command}."


def put_programs(copy):
    """Write a minimap2 that records its words and a samtools that writes empty files, and return their folder"""
    programs = {
        "minimap2": 'printf "%s\\n" "$@" > words_of_minimap2.txt',
        "samtools": 'case "$1" in\n'
                    "    view) cat ;;\n"
                    '    sort) cat > /dev/null; while (( $# > 1 )); do if [[ "$1" == -o ]]; then : > "$2"; fi; shift; done ;;\n'
                    '    index) : > "${@: -1}.bai" ;;\n'
                    "esac",
    }
    folder = os.path.join(copy.root, "programs")
    os.makedirs(folder)
    for name, commands in programs.items():
        path = os.path.join(folder, name)
        with open(path, "w") as out:
            out.write(f"#!/bin/bash\n{commands}\n")
        os.chmod(path, 0o755)
    return folder


def test_minimap2_gets_the_read_group_as_one_word_and_the_log_holds_the_command():
    with WorkflowCopy() as copy:
        # The files that the steps before the alignment write
        for path in (READS, f"processing/{NANOPORE}/acquisition_single_complete.flag", f"processing/{NANOPORE}/checksums_single_verified.flag"):
            copy.put(path)
        run = copy.snakemake(BAM, selected=NANOPORE, more_config={"cores_nanopore_align": 2}, programs=put_programs(copy))
        assert run.code == 0 and run.jobs == {"align_nanopore": 1}, run.tail()
        words = copy.read("words_of_minimap2.txt").splitlines()
        assert ["minimap2", *words] == expected_words(2), f"minimap2 got the words {words}."
        log = copy.read(f"processing/{NANOPORE}/logs/alignment_nanopore.log").splitlines()
        commands = [line[len("Command: "):] for line in log if line.startswith("Command: ")]
        assert len(commands) == 1 and shlex.split(commands[0]) == expected_words(2), f"The log holds {log}."


if __name__ == "__main__":
    run_tests(globals(), "command of the nanopore alignment")
