#!/usr/bin/env python3
"""Checks of the setting bowtie2_options at the start of the workflow.

    python tests/test_bowtie2_options/test_bowtie2_settings.py

The checks start Snakemake in a temporary copy of the workflow. They need Snakemake, but none of
the pipeline tools.
"""
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from options_workflow import DEFAULT, END_TO_END, REPOSITORY, OptionsWorkflowCopy, run_tests
from workflow_copy import SINGLE

STOPPED = "ERROR: Cannot align with bowtie2_options set to"
BAM = f"processing/{SINGLE}/{SINGLE}.bam"


def check_refused(cases):
    """Start the workflow with each value of {value: text that the message must hold} and expect the stop"""
    def problem(case):
        number, (value, sentence) = case
        run = copy.begin(None, "--configfile", copy.settings_file(value, f"options_{number}.yaml"), selected=SINGLE)
        if run.code != 1 or STOPPED not in run.text:
            return f"The value {value!r} did not stop the workflow (exit code {run.code})."
        if sentence not in run.text:
            return f"The message about {value!r} does not say '{sentence}'. {run.tail()}"
        if "Traceback" in run.text or run.jobs:
            return f"The value {value!r} did not stop the start with a plain message. {run.tail()}"
        return None

    with OptionsWorkflowCopy() as copy:
        with ThreadPoolExecutor(4) as pool:
            problems = [text for text in pool.map(problem, enumerate(cases.items())) if text]
        assert not problems, "\n      ".join(problems)
        assert not copy.exists("processing") and not copy.exists("results"), "A refused start wrote files."


def put_programs(folder):
    """Write a bowtie2 and a samtools that stand in for the real ones.

    The program bowtie2 is a script that joins its arguments and gives them to a second shell. The
    stand-in does the same, so a value that is quoted for the first shell only is seen here too.
    """
    os.makedirs(folder)
    for name, commands in (("bowtie2", 'sh -c "true $*"'), ("samtools", "cat > /dev/null")):
        path = os.path.join(folder, name)
        with open(path, "w") as out:
            out.write(f"#!/bin/bash\n{commands}\n")
        os.chmod(path, 0o755)


def test_a_missing_key_gives_the_default_of_earlier_versions():
    for value in (None, DEFAULT):
        with OptionsWorkflowCopy() as copy:
            with open(copy.path("config.yaml")) as handle:
                lines = [line for line in handle if not line.startswith("bowtie2_options")]
            copy.put("config.yaml", "".join(lines))
            run = copy.begin(value, "--printshellcmds", BAM, selected=SINGLE)
            commands = re.findall(r"bowtie2 (.*?) -p 1 ", run.text)
            assert run.code == 0 and commands == [DEFAULT, DEFAULT], f"Expected the default in both lines, found {commands}. {run.tail()}"


def test_the_options_reach_the_command_and_the_logged_command():
    with OptionsWorkflowCopy() as copy:
        run = copy.begin("  --very-sensitive   --no-discordant --phred33 ", "--printshellcmds", BAM, selected=SINGLE)
        commands = re.findall(r"bowtie2 (.*?) -p 1 ", run.text)
        assert run.code == 0 and commands == [END_TO_END, END_TO_END], f"Found {commands}. {run.tail()}"


def test_an_environment_variable_can_hold_the_options():
    os.environ["OPTIONS_OF_THE_TEST"] = END_TO_END
    os.environ["BAD_OPTIONS_OF_THE_TEST"] = "--very-sensitive -p 8"
    with OptionsWorkflowCopy() as copy:
        run = copy.begin("$OPTIONS_OF_THE_TEST", "--printshellcmds", BAM, selected=SINGLE)
        assert run.code == 0 and f"bowtie2 {END_TO_END} -p 1" in run.text, run.tail()
        for value, sentence in (("$BAD_OPTIONS_OF_THE_TEST", "sets -p itself"), ("$NOT_SET_IN_THE_TEST", "the character '$'")):
            run = copy.begin(value, selected=SINGLE)
            assert run.code == 1 and sentence in run.text, run.tail()


def test_options_that_the_rule_sets_are_refused_by_name():
    own = "The workflow sets {} itself"
    check_refused({
        "--very-sensitive -p 8": own.format("-p"), "--very-sensitive -p8": own.format("-p"), "--threads 8": own.format("--threads"),
        "--threads=8": own.format("--threads"), "--very-sensitive -tp8": own.format("-p"), "-qp 8": own.format("-p"),
        "-x other": own.format("-x"), "--index other": own.format("--index"), "-1 a.fastq": own.format("-1"), "-2 a.fastq": own.format("-2"),
        "-U a.fastq": own.format("-U"), "-Ua.fastq": own.format("-U"), "--unpaired a.fastq": own.format("--unpaired"),
        "--rg SM:x": own.format("--rg"), "--rg-id x": own.format("--rg-id"), "--rg-id=x": own.format("--rg-id"),
        "--sam-rg-id x": own.format("--sam-rg-id"), "-S out.sam": own.format("-S"), "-tS out.sam": own.format("-S"), "--output out.sam": own.format("--output"),
    })


def test_the_message_about_threads_names_the_setting_to_use():
    check_refused({"-p 8": "Take -p out of bowtie2_options. The setting cores_align gives the number of threads."})


def test_options_that_break_a_later_step_are_refused_with_the_reason():
    several = "The count tables would count such a read more than once"
    lost = "The BAM file would not hold every read as it was sequenced"
    extra = "Every sample would write to the same files"
    reads = "The workflow gives bowtie2 FASTQ files"
    check_refused({
        "-k 5": several, "-k5": several, "-a": several, "--all": several,
        "--no-unal": lost, "-s 5": lost, "-u 50": lost, "-5 5": lost, "-3 5": lost, "--trim-to 50": lost, "--trim5 5": lost,
        "--un u.fastq": extra, "--al a.fastq": extra, "--un-conc-gz u.gz": extra, "--met-file m.txt": extra,
        "-b": reads, "-f": reads, "-r": reads, "-c": reads, "--interleaved": reads, "--tab5": reads, "--tab6": reads, "--qseq": reads, "--phred64": reads,
        "--int-quals": reads, "--xeq": "The CRAM checks compare", "--no-head": "need the whole header", "--no-sq": "need the whole header",
    })


def test_unknown_options_and_wrong_values_are_refused():
    check_refused({
        "--very-sensitiv": "does not support --very-sensitiv", "--thread 8": "does not support --thread", "--version": "does not support --version",
        "very-sensitive": "'very-sensitive' is not an option", "--very-sensitive 5": "'5' is not an option", "-N": "-N needs a value", "-N --local": "-N needs a value",
        "-N 5": "-N cannot take '5'", "-L 40": "-L cannot take '40'", "-L 3": "-L cannot take '3'", "--score-min 5": "--score-min cannot take '5'",
        "-I=5": "Write each option and its value as separate words", "-N1": "Write each option and its value as separate words", "--seed=7": "Write each option and its value as separate words",
        "-": "'-' is not an option", "--": "does not support --",
    })


def test_values_that_are_no_text_or_empty_are_refused_with_what_to_write():
    remedy = "Leave the key out for the default"
    with OptionsWorkflowCopy() as copy:
        problems = []
        for text in ("bowtie2_options:\n", 'bowtie2_options: ""\n', 'bowtie2_options: "  "\n', "bowtie2_options: 5\n", "bowtie2_options: 0.5\n",
                     "bowtie2_options: true\n", "bowtie2_options: false\n", "bowtie2_options: [--local]\n", "bowtie2_options: []\n", "bowtie2_options: {--local: 1}\n"):
            with open(copy.path("typed.yaml"), "w") as out:
                out.write(text)
            run = copy.begin(None, "--configfile", "typed.yaml", selected=SINGLE)
            if run.code != 1 or STOPPED not in run.text or remedy not in run.text or "Traceback" in run.text:
                problems.append(f"{text!r} did not stop the workflow with the remedy (exit code {run.code}).")
        assert not problems, "\n      ".join(problems)


def test_text_that_a_shell_would_run_stops_the_start_and_nothing_runs():
    programs = None
    values = ("--very-sensitive; touch RAN; true", "--very-sensitive $(touch RAN)", "--very-sensitive `touch RAN`", '--very-sensitive" ; touch RAN ; "',
              "--very-sensitive\ntouch RAN\ntrue", "--very-sensitive '--seed 1;touch RAN;true'", "--very-sensitive & touch RAN;", "--very-sensitive | tee RAN",
              "--very-sensitive > RAN", "--very-sensitive || touch RAN #", "--very-sensitive\\;touch RAN;", "--very-sensitive {touch,RAN}", "--very-sensitive *",
              "--very-sensitive ~", "--very-sensitive\t--local", "--very-sensitive\r", "–very-sensitive", "--very-sensitive\u00a0--local")
    ran, went_on = [], []
    for value in values:
        with OptionsWorkflowCopy() as copy:
            programs = os.path.join(copy.root, "programs")
            put_programs(programs)
            copy.keep_processing(SINGLE, [SINGLE], last_step="align")
            for name in (f"{SINGLE}.bam", f"{SINGLE}.bam.bai", "alignment_single_complete.flag"):
                os.remove(copy.path(f"processing/{SINGLE}/{name}"))
            # BASH_ENV puts the stand-ins before the real programs in the jobs of this start only.
            run = copy.snakemake(BAM, "--configfile", copy.settings_file(value), selected=SINGLE, hook=("bowtie2", f'export PATH="{programs}:$PATH"'))
            if copy.exists("RAN"):
                ran.append(value)
            if run.code != 1 or STOPPED not in run.text or "contains the character" not in run.text or run.jobs:
                went_on.append(value)
    assert not ran and not went_on, f"Commands of these values ran: {ran}. These values did not stop the start: {went_on}."


def test_every_supported_option_is_accepted_as_it_is_written():
    sys.path.insert(0, os.path.join(REPOSITORY, "rules"))
    from bowtie2_options import validate_bowtie2_options
    values = [
        *(f"--{speed}{end}" for speed in ("very-fast", "fast", "sensitive", "very-sensitive") for end in ("", "-local")),
        "--local", "--end-to-end", "-q", "--phred33", "--ignore-quals", "--nofw", "--norc", "--no-1mm-upfront", "--fr", "--rf", "--ff", "--no-mixed",
        "--no-discordant", "--dovetail", "--no-contain", "--no-overlap", "--reorder", "--mm", "--non-deterministic",
        "-N 0", "-N 1", "-L 4", "-L 31", "-i S,1,0.75", "--n-ceil L,0,0.15", "--dpad 15", "--gbar 4", "--ma 0", "--mp 6", "--mp 6,2", "--np 1", "--rdg 5,3",
        "--rfg 5,3", "--score-min L,-0.6,-0.6", "--score-min G,20,8", "-D 20", "-R 3", "-I 0", "--minins 0", "-X 800", "--maxins 800", "--seed 7",
        END_TO_END, "--very-sensitive-local -N 1 -L 18 -i S,1,0.75 -X 800",
    ]
    for value in values:
        config = {"bowtie2_options": value}
        validate_bowtie2_options(config)
        assert config["bowtie2_options"] == value, f"{value!r} became {config['bowtie2_options']!r}"


def test_the_readme_names_every_supported_option():
    sys.path.insert(0, os.path.join(REPOSITORY, "rules"))
    from bowtie2_options import SUPPORTED
    with open(os.path.join(REPOSITORY, "README.md")) as handle:
        section = handle.read().split("\n### Bowtie2 Options\n", 1)[1].split("\n### ", 1)[0]
    missing = [option for option in SUPPORTED if f"`{option}`" not in section]
    assert not missing, f"The section Bowtie2 Options of the README does not name {missing}."


if __name__ == "__main__":
    run_tests(globals(), "bowtie2_options setting", 3)
