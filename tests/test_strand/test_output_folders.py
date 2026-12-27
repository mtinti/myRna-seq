#!/usr/bin/env python3
"""Checks of the folders and the exit codes of run_strand_test.sh and probes/run_probes.sh.

    python tests/test_strand/test_output_folders.py

The scripts must remove only what they made, and the probes must not end with 0 when a probe
gave an unexpected result. Each check runs one of the two scripts in a temporary copy of the checkout. Small scripts
take the place of Snakemake and of the strand test, so the checks need no pipeline tool and
do not start Snakemake.
"""
import os
import shutil
import signal
import subprocess
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import NOT_COPIED, REPOSITORY, run_tests

STRAND_TEST = "tests/test_strand/run_strand_test.sh"
PROBES = "tests/test_strand/probes/run_probes.sh"

# Takes the place of Snakemake. It refuses strandedness 3 as the workflow does. Otherwise it
# leaves a record in its folder and writes one count table. It notes the options of each call.
SNAKEMAKE = """#!/bin/bash
mkdir -p .snakemake && echo record > .snakemake/record
echo "$*" >> "$OPTIONS_LOG"
if [[ "$*" == *"strandedness=3"* ]]; then
    echo "Cannot count reads with strandedness set to 3"
    exit 1
fi
for argument in "$@"; do
    if [[ "$argument" == results_dir=* ]]; then
        mkdir -p "${argument#*=}/SAMPLE" && echo counts > "${argument#*=}/SAMPLE/SAMPLE_counts_paired_all.txt"
    fi
done
echo "Effective samples to process: 0"
exit ${SNAKEMAKE_CODE:-0}
"""

# Takes the place of the strand test in a copy that run_probes.sh made. It counts the copies of itself.
COPIED_TEST = """#!/bin/bash
echo "copies of the strand test: $(find . -name run_strand_test.sh | wc -l | tr -d ' ')"
echo "STRAND_TEST_OUT: ${STRAND_TEST_OUT:-not set}"
echo "options: $*"
echo "FAIL  STRAND_PAIRED_SENSE: placeholder"
exit 1
"""

# Takes the place of the strand test. Every probe gives the expected result: the test fails in
# the changed copies and passes in the unchanged copy, whose folder has that name.
EXPECTED_TEST = """#!/bin/bash
[[ "$(basename "$PWD")" == unchanged ]] && exit 0
echo "FAIL  STRAND_PAIRED_SENSE: placeholder"
exit 1
"""

# Takes the place of the strand test. It misses every change, so five probes give an unexpected result.
PASSING_TEST = "#!/bin/bash\nexit 0\n"

# Notes each call and then does what rm does
RM = """#!/bin/bash
echo "$*" >> "$RM_LOG"
exec /bin/rm "$@"
"""


class Checkout:
    """A temporary copy of the checkout, with folders next to it. Use it in a with statement."""

    def __enter__(self):
        self.root = os.path.realpath(tempfile.mkdtemp(prefix="strand_folders_"))
        self.folder = os.path.join(self.root, "checkout")
        leave_out = shutil.ignore_patterns(*NOT_COPIED)
        for name in ("rules", "envs", os.path.join("tests", "test_strand")):
            shutil.copytree(os.path.join(REPOSITORY, name), os.path.join(self.folder, name), ignore=leave_out)
        for name in ("Snakefile", "config.yaml"):
            shutil.copy2(os.path.join(REPOSITORY, name), os.path.join(self.folder, name))
        self.programs = os.path.join(self.root, "programs")
        os.mkdir(self.programs)
        self.program("snakemake", SNAKEMAKE)
        self.program("rm", RM)
        self.options_log = os.path.join(self.root, "options.log")
        self.temporary = os.path.join(self.root, "temporary")
        os.mkdir(self.temporary)
        return self

    def __exit__(self, *_error):
        shutil.rmtree(self.root, ignore_errors=True)

    def program(self, name, text):
        path = os.path.join(self.programs, name)
        with open(path, "w") as out:
            out.write(text)
        os.chmod(path, 0o755)

    def with_copied_test(self, text=COPIED_TEST):
        """Replace the strand test. By default a probe then only looks at its copy."""
        with open(os.path.join(self.folder, STRAND_TEST), "w") as out:
            out.write(text)

    def folder_with_files(self, name, *files):
        """Make a folder next to the checkout, or in it, with files that the scripts must not touch"""
        folder = os.path.join(self.root, name)
        for file in files:
            path = os.path.join(folder, file)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "w") as out:
                out.write("keep\n")
        return folder

    def run(self, script, *options, folder=None, **variables):
        """Run a script and return (exit code, output, calls of rm)"""
        log = os.path.join(self.root, "rm.log")
        environment = {name: value for name, value in os.environ.items() if name not in ("STRAND_TEST_OUT", "PROBE_WORK")}
        environment.update(PATH=f"{self.programs}:{os.environ['PATH']}", RM_LOG=log, OPTIONS_LOG=self.options_log, TMPDIR=self.temporary, **variables)
        process = subprocess.Popen(["bash", os.path.join(self.folder, script), *options], cwd=folder or self.root, env=environment, text=True,
                                   stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            output, _errors = process.communicate(timeout=60)
        except subprocess.TimeoutExpired:
            # Also end the programs that the script started, such as a copy that copies itself.
            os.killpg(process.pid, signal.SIGKILL)
            process.communicate()
            raise AssertionError(f"{script} did not end within 60 seconds.") from None
        calls = []
        if os.path.exists(log):
            with open(log) as handle:
                calls = handle.read().splitlines()
        return process.returncode, output, calls


def files_below(folder):
    return sorted(os.path.relpath(os.path.join(parent, name), folder)
                  for parent, _folders, files in os.walk(folder) for name in files)


def check_kept(folder, *files):
    left = files_below(folder)
    lost = [file for file in files if file not in left]
    assert not lost, f"The script removed {lost} from {folder}."


def test_the_strand_test_leaves_other_files_in_the_named_folder():
    files = ("notes.txt", "s0/results/mine.txt", "workflow/mine.txt")
    for code, python in (("0", "true"), ("1", "false")):
        with Checkout() as checkout:
            folder = checkout.folder_with_files("mine", *files)
            found, output, _calls = checkout.run(STRAND_TEST, STRAND_TEST_OUT=folder, SNAKEMAKE_CODE=code, PYTHON=python)
            assert found == int(code), f"Expected exit code {code}. Found {found}.\n{output}"
            check_kept(folder, *files)
            new = sorted(set(os.listdir(folder)) - {"notes.txt", "s0", "workflow"})
            assert len(new) == 1 and new[0].startswith("strand_test."), f"The output is not in one new folder: {new}"
            assert os.path.join(folder, new[0]) in output, f"The script does not say where the output is.\n{output}"


def test_the_probes_leave_other_files_in_the_named_folder_and_remove_their_own():
    files = ("notes.txt", "unchanged/mine.txt", "strand_option_ignored/mine.txt")
    with Checkout() as checkout:
        checkout.with_copied_test()
        folder = checkout.folder_with_files("mine", *files)
        checkout.run(PROBES, PROBE_WORK=folder)
        check_kept(folder, *files)
        assert files_below(folder) == sorted(files), f"The script left files behind: {files_below(folder)}"
        assert sorted(os.listdir(folder)) == ["notes.txt", "strand_option_ignored", "unchanged"], os.listdir(folder)


def check_copies(checkout, output):
    """Check that every probe looked at one copy of the workflow, without copies inside it"""
    results = os.path.join(checkout.folder, "tests", "test_strand", "probes", "output")
    probes = [name for name in os.listdir(results) if name != "summary.txt"]
    assert len(probes) > 4, f"The probes did not run.\n{output}"
    for name in probes:
        with open(os.path.join(results, name)) as handle:
            text = handle.read()
        assert "copies of the strand test: 1\n" in text, f"The copy of {name} holds copies of the workflow: {text}"


def test_a_work_folder_inside_the_checkout_is_not_copied_into_the_copy():
    for place in ("the checkout", "a link into the checkout"):
        with Checkout() as checkout:
            checkout.with_copied_test()
            # Other folders of this name in the checkout belong to someone else.
            before = checkout.folder_with_files("checkout/tests", "mine.txt")
            if place == "the checkout":
                _code, output, _calls = checkout.run(PROBES, folder=checkout.folder, PROBE_WORK=".")
            else:
                os.symlink(before, os.path.join(checkout.root, "link"))
                _code, output, _calls = checkout.run(PROBES, PROBE_WORK=os.path.join(checkout.root, "link"))
            check_copies(checkout, output)
            left = [name for parent, folders, _files in os.walk(checkout.folder) for name in folders if name.startswith("strand_probes.")]
            assert not left, f"The script left {left} in the checkout."


def test_an_output_folder_inside_the_checkout_is_not_copied_into_the_copy():
    with Checkout() as checkout:
        code, output, _calls = checkout.run(STRAND_TEST, folder=checkout.folder, STRAND_TEST_OUT="tests/test_strand", PYTHON="true")
        assert code == 0, output
        copies = [file for file in files_below(checkout.folder) if file.endswith("run_strand_test.sh")]
        assert len(copies) == 2, f"The copy holds copies of the workflow: {copies}"


def test_output_folders_of_earlier_runs_inside_the_checkout_are_not_copied_into_the_copy():
    with Checkout() as checkout:
        for _run in range(2):
            code, output, _calls = checkout.run(STRAND_TEST, folder=checkout.folder, STRAND_TEST_OUT="tests/test_strand", PYTHON="true")
            assert code == 0, output
        # A killed run of the probes leaves its work folder.
        checkout.folder_with_files("checkout/tests/strand_probes.abc123/unchanged/tests/test_strand", "run_strand_test.sh")
        checkout.folder_with_files("checkout/tests/test_strand/strand_probes.abc123/unchanged/tests/test_strand", "run_strand_test.sh")
        checkout.run(STRAND_TEST, folder=checkout.folder, STRAND_TEST_OUT="tests/test_strand", PYTHON="true")
        folder = os.path.join(checkout.folder, "tests", "test_strand")
        outputs = [name for name in os.listdir(folder) if name.startswith("strand_test.")]
        assert len(outputs) == 3, f"Expected one output folder per run. Found {outputs}."
        for name in outputs:
            copies = [file for file in files_below(os.path.join(folder, name)) if file.endswith("run_strand_test.sh")]
            assert copies == ["workflow/tests/test_strand/run_strand_test.sh"], f"{name} holds copies of the workflow: {copies}"
        checkout.with_copied_test()
        _code, output, _calls = checkout.run(PROBES)
        check_copies(checkout, output)


# Options of the caller, and the --conda-prefix options that Snakemake must get
def conda_cases(checkout):
    prefix = os.path.join(checkout.folder, ".snakemake", "conda")
    return [
        ([], []),
        (["--use-conda"], ["--conda-prefix", prefix]),
        (["--use-conda", "--conda-prefix", "/mine"], ["--conda-prefix", "/mine"]),
        (["--conda-prefix=/mine", "--use-conda"], ["--conda-prefix=/mine"]),
        (["--conda-prefix", "/mine"], ["--conda-prefix", "/mine"]),
    ]


def prefix_options(options):
    """Return the --conda-prefix options of a line of options, each with its value"""
    options = options.split()
    found = []
    for place, option in enumerate(options):
        if option.startswith("--conda-prefix"):
            found += options[place:place + 1 if "=" in option else place + 2]
    return found


def test_the_strand_test_names_the_folder_of_the_conda_environments_once():
    with Checkout() as checkout:
        for options, expected in conda_cases(checkout):
            if os.path.exists(checkout.options_log):
                os.remove(checkout.options_log)
            code, output, _calls = checkout.run(STRAND_TEST, *options, PYTHON="true")
            assert code == 0, output
            with open(checkout.options_log) as handle:
                calls = handle.read().splitlines()
            assert len(calls) == 6, f"Expected 6 starts of Snakemake. Found {len(calls)}."
            for call in calls:
                assert prefix_options(call) == expected, f"The options {options} gave {call}."


def test_every_probe_uses_the_conda_environments_of_the_checkout():
    with Checkout() as checkout:
        checkout.with_copied_test()
        folder = os.path.join(checkout.folder, "tests", "test_strand", "probes", "output")
        for options, expected in conda_cases(checkout):
            checkout.run(PROBES, *options)
            probes = [name for name in os.listdir(folder) if name != "summary.txt"]
            assert len(probes) == 6, f"Expected the output of 6 probes. Found {probes}."
            for name in probes:
                with open(os.path.join(folder, name)) as handle:
                    line = next(line for line in handle if line.startswith("options:"))
                assert prefix_options(line) == expected, f"The options {options} gave the probe {name} {line}."


def test_the_checks_with_the_pipeline_tools_add_no_second_conda_folder():
    with Checkout() as checkout:
        folder = os.path.join(checkout.folder, "tests", "test_strand")
        for options, expected in conda_cases(checkout):
            code = f"import sys; sys.path.insert(0, {folder!r}); import test_strand_tools; print(*test_strand_tools.OPTIONS)"
            done = subprocess.run([sys.executable, "-c", code, *options], text=True, capture_output=True, check=True, timeout=60)
            assert prefix_options(done.stdout) == expected, f"The options {options} gave {done.stdout}."


def test_a_relative_path_starts_at_the_folder_of_the_caller():
    with Checkout() as checkout:
        caller = checkout.folder_with_files("caller", "mine.txt")
        code, output, _calls = checkout.run(STRAND_TEST, folder=caller, STRAND_TEST_OUT="out", PYTHON="true")
        assert code == 0 and len(os.listdir(os.path.join(caller, "out"))) == 1, f"The output is not in the folder of the caller.\n{output}"
        assert not os.path.exists(os.path.join(checkout.folder, "out")), "The script made the folder in the checkout."
        checkout.with_copied_test()
        checkout.run(PROBES, folder=caller, PROBE_WORK="work")
        assert os.path.isdir(os.path.join(caller, "work")), "The work folder is not in the folder of the caller."
        assert not os.path.exists(os.path.join(checkout.folder, "work")), "The script made the work folder in the checkout."


def test_a_folder_that_cannot_be_made_stops_the_script_before_it_removes_anything():
    for script, variable in ((STRAND_TEST, "STRAND_TEST_OUT"), (PROBES, "PROBE_WORK")):
        for reason in ("a file is in the way", "mktemp fails"):
            with Checkout() as checkout:
                checkout.with_copied_test() if script == PROBES else None
                folder = checkout.folder_with_files("mine", "notes.txt", "unchanged/mine.txt")
                path = os.path.join(folder, "notes.txt", "out")
                if reason == "mktemp fails":
                    checkout.program("mktemp", "#!/bin/bash\nexit 1\n")
                    path = folder
                code, output, calls = checkout.run(script, PYTHON="true", **{variable: path})
                assert code == 1, f"The script goes on although {reason}. Exit code {code}.\n{output}"
                assert not calls, f"The script called rm although {reason}: {calls}"
                assert f"Set {variable} to a folder that you can write to." in output, output
                assert files_below(folder) == ["notes.txt", "unchanged/mine.txt"], files_below(folder)


def test_without_the_variables_the_scripts_use_test_out_and_a_temporary_folder():
    with Checkout() as checkout:
        old = checkout.folder_with_files("checkout/tests/test_strand/test_out", "old.log")
        code, output, _calls = checkout.run(STRAND_TEST, PYTHON="true")
        assert code == 0, output
        assert "old.log" not in os.listdir(old) and "snakemake_s0.log" in os.listdir(old), os.listdir(old)
        checkout.with_copied_test()
        _code, output, _calls = checkout.run(PROBES)
        check_copies(checkout, output)
        assert os.listdir(checkout.temporary) == [], f"The probes left {os.listdir(checkout.temporary)} behind."


def test_the_strand_test_does_not_touch_the_snakemake_records_or_other_files_of_the_checkout():
    with Checkout() as checkout:
        checkout.folder_with_files("checkout/.snakemake", "record")
        before = files_below(checkout.folder)
        folder = checkout.folder_with_files("mine", "notes.txt")
        code, output, _calls = checkout.run(STRAND_TEST, STRAND_TEST_OUT=folder, PYTHON="true")
        assert code == 0, output
        with open(os.path.join(checkout.folder, ".snakemake", "record")) as handle:
            assert handle.read() == "keep\n", "The strand test changed the records of Snakemake in the checkout."
        assert files_below(checkout.folder) == before, "The strand test added files to the checkout."


def test_a_probe_does_not_hand_the_output_folder_of_the_caller_to_the_strand_test():
    with Checkout() as checkout:
        checkout.with_copied_test()
        checkout.run(PROBES, STRAND_TEST_OUT=checkout.temporary)
        with open(os.path.join(checkout.folder, "tests", "test_strand", "probes", "output", "unchanged.txt")) as handle:
            text = handle.read()
        assert "STRAND_TEST_OUT: not set\n" in text, text


ALL_EXPECTED = "Probes: every probe gave the expected result"
SOME_UNEXPECTED = "Probes: at least one probe gave an unexpected result"


def block_the_summary(checkout, how):
    """Make a summary of an earlier run that the probes cannot write to, and return its path"""
    path = os.path.join(checkout.folder, "tests", "test_strand", "probes", "output", "summary.txt")
    if how == "folder":
        os.makedirs(path)
    else:
        os.makedirs(os.path.dirname(path))
        with open(path, "w") as out:
            out.write("unchanged: as expected: the strand test passed\n")
        os.chmod(path, 0o444)
    return path


def ways_to_block_the_summary():
    # The user root can write to a write-protected file, so there that file blocks nothing.
    return ("folder",) if os.geteuid() == 0 else ("folder", "write-protected file")


def test_the_exit_code_of_the_probes_follows_their_results():
    for test, expected, sentence, unexpected in ((PASSING_TEST, 1, SOME_UNEXPECTED, 5), (EXPECTED_TEST, 0, ALL_EXPECTED, 0)):
        with Checkout() as checkout:
            checkout.with_copied_test(test)
            code, output, _calls = checkout.run(PROBES)
            assert code == expected and output.endswith(f"{sentence}\n"), f"Expected exit code {expected}. Found {code}.\n{output}"
            assert output.count("UNEXPECTED") == unexpected, f"Expected {unexpected} unexpected results.\n{output}"
            with open(os.path.join(checkout.folder, "tests", "test_strand", "probes", "output", "summary.txt")) as handle:
                assert len(handle.read().splitlines()) == 6, "The summary does not have one line per probe."


def test_unexpected_results_end_the_probes_with_1_when_the_summary_cannot_be_written():
    for how in ways_to_block_the_summary():
        with Checkout() as checkout:
            checkout.with_copied_test(PASSING_TEST)
            block_the_summary(checkout, how)
            code, output, _calls = checkout.run(PROBES)
            assert output.count("UNEXPECTED") == 5, f"Expected 5 unexpected results.\n{output}"
            assert code == 1, f"The probes ended with {code} although the summary path is a {how}.\n{output}"
            assert SOME_UNEXPECTED in output and ALL_EXPECTED not in output, output


def test_a_summary_that_cannot_be_written_ends_the_probes_with_1_until_it_is_moved_aside():
    for how in ways_to_block_the_summary():
        with Checkout() as checkout:
            checkout.with_copied_test(EXPECTED_TEST)
            path = block_the_summary(checkout, how)
            code, output, _calls = checkout.run(PROBES)
            assert "UNEXPECTED" not in output, output
            assert code == 1, f"The probes ended with {code} although the summary path is a {how}.\n{output}"
            assert f"Cannot write the summary of the probes to {path}. Move it aside and run the probes again." in output, output
            assert ALL_EXPECTED not in output and SOME_UNEXPECTED not in output, output
            os.rename(path, os.path.join(checkout.root, "aside"))
            code, output, _calls = checkout.run(PROBES)
            assert code == 0 and ALL_EXPECTED in output, f"The probes do not succeed after the move.\n{output}"


CHANGED_COPIES = ("strand_option_ignored", "strand_values_exchanged", "single_rule_without_option",
                  "strand_check_tables_exchanged", "strand_summary_not_requested")


def output_folder(checkout):
    """Make the folder for the outputs of the probes and return its path"""
    folder = os.path.join(checkout.folder, "tests", "test_strand", "probes", "output")
    os.makedirs(folder, exist_ok=True)
    return folder


def test_write_protected_outputs_of_an_earlier_run_are_not_read_as_the_new_results():
    # The user root can write to a write-protected file, so there this check passes in any case.
    with Checkout() as checkout:
        checkout.with_copied_test(PASSING_TEST)
        folder = output_folder(checkout)
        for name in CHANGED_COPIES:
            path = os.path.join(folder, f"{name}.txt")
            with open(path, "w") as out:
                out.write("FAIL  STRAND_PAIRED_SENSE: of an earlier run\nexit code of the strand test: 1\n")
            os.chmod(path, 0o444)
        code, output, _calls = checkout.run(PROBES)
        assert output.count("UNEXPECTED") == 5, f"Expected 5 unexpected results.\n{output}"
        assert code == 1 and SOME_UNEXPECTED in output, f"The probes ended with {code}.\n{output}"
        for name in CHANGED_COPIES:
            with open(os.path.join(folder, f"{name}.txt")) as handle:
                assert "of an earlier run" not in handle.read(), f"The output of {name} is still the one of the earlier run."


def test_an_output_that_cannot_be_written_ends_the_probes_with_1_until_the_cause_is_removed():
    # The user root can write to a write-protected folder, so there only the folder case is checked.
    for cause in ("a folder with the name of the output",) + (() if os.geteuid() == 0 else ("a write-protected output folder",)):
        with Checkout() as checkout:
            checkout.with_copied_test(EXPECTED_TEST)
            folder = output_folder(checkout)
            path = os.path.join(folder, "unchanged.txt")
            if cause.startswith("a folder"):
                os.makedirs(path)
            else:
                os.chmod(folder, 0o555)
            try:
                code, output, _calls = checkout.run(PROBES)
            finally:
                os.chmod(folder, 0o755)
            assert code == 1, f"The probes ended with {code} with {cause}.\n{output}"
            message = (f"cannot write the output of this probe to {path}. Check that you can write to the folder "
                       f"{folder} and that {path} is not a folder, then run the probes again.")
            assert message in output and ALL_EXPECTED not in output, output
            if cause.startswith("a folder"):
                os.rename(path, os.path.join(checkout.root, "aside"))
            code, output, _calls = checkout.run(PROBES)
            assert code == 0 and ALL_EXPECTED in output, f"The probes do not succeed after {cause} is removed.\n{output}"
            assert files_below(checkout.temporary) == [], f"The probes left files in their work folder: {files_below(checkout.temporary)}"


def test_the_test_scripts_leave_no_python_caches_in_the_checkout():
    with Checkout() as checkout:
        folder = os.path.join(checkout.folder, "tests", "test_strand")
        environment = {name: value for name, value in os.environ.items() if name != "PYTHONDONTWRITEBYTECODE"}
        for name in sorted(os.listdir(folder)):
            if name.startswith("test_") and name.endswith(".py"):
                # Under another name than __main__ the script loads its modules and runs no test.
                code = f"import runpy, sys; sys.argv = [{name!r}]; sys.path.insert(0, {folder!r}); runpy.run_path({os.path.join(folder, name)!r})"
                subprocess.run([sys.executable, "-c", code], env=environment, check=True, timeout=60)
        caches = [os.path.relpath(parent, checkout.folder) for parent, _folders, _files in os.walk(checkout.folder)
                  if os.path.basename(parent) == "__pycache__"]
        assert not caches, f"The test scripts left {caches}."


if __name__ == "__main__":
    run_tests(globals(), "folders of the two test scripts")
