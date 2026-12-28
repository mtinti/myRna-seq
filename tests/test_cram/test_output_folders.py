#!/usr/bin/env python3
"""Checks of the folders and the exit codes of run_cram_test.sh and probes/run_probes.sh.

    python tests/test_cram/test_output_folders.py

The scripts must remove only what they made, and the probes must not end with 0 when a result
is unexpected or cannot be written. Each check runs one of the two scripts in a temporary copy
of the checkout. Small programs take the place of Snakemake and samtools, so the checks need no
pipeline tool and do not start Snakemake.
"""
import argparse
import contextlib
import io
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "test_strand"))
from workflow_copy import NOT_COPIED, REPOSITORY, run_tests  # noqa: E402

CRAM_TEST = "tests/test_cram/run_cram_test.sh"
PROBES = "tests/test_cram/probes/run_probes.sh"
OUTPUT = "tests/test_cram/probes/output"
VARIABLES = {CRAM_TEST: "CRAM_TEST_OUT", PROBES: "PROBE_WORK"}

# Takes the place of Snakemake. It refuses the two wrong settings as the workflow does. Otherwise it
# writes the few files that the two scripts look for. A CRAM file that was cut short makes it fail.
SNAKEMAKE = r"""#!/bin/bash
echo "$*" >> "$OPTIONS_LOG"
mkdir -p .snakemake && echo record > .snakemake/record
case "$*" in
    *write_cram=maybe*) echo "Cannot read write_cram set to 'maybe'"; exit 1 ;;
    *remove_duplicates=True*) echo "Cannot write CRAM files with remove_duplicates set to true"; exit 1 ;;
esac
[[ "${SNAKEMAKE_CODE:-0}" == 0 ]] || exit "$SNAKEMAKE_CODE"
for argument in "$@"; do
    case "$argument" in processing_dir=*) processing=${argument#*=} ;; results_dir=*) results=${argument#*=} ;; esac
done
content=$(printf 'c%.0s' {1..200})
for tag in CRAM_SINGLE CRAM_PAIRED; do
    cram=$processing/$tag/cram/$tag.cram
    if [[ -s "$cram" && "$(cat "$cram")" != "$content" ]]; then
        echo "The CRAM file $cram failed its checks: file_end."
        echo "ERROR: To write the CRAM file again, remove the folder $processing/$tag/cram and start the workflow again."
        echo fail > "$processing/$tag/cram/cram_check.failed.tsv"
        exit 1
    fi
    mkdir -p "$processing/$tag/cram" "$processing/merged/$tag" "$results/$tag"
    printf %s "$content" > "$cram"
    echo index > "$cram.crai"
    for bam in "$processing/$tag/$tag.picard.bam" "$processing/merged/$tag/$tag.bam" "$processing/$tag/$tag.bam"; do
        echo bam > "$bam"; echo index > "$bam.bai"
        [[ "$*" != *cleanup_processing=True* ]] || rm "$bam"
    done
    echo cram > "$results/$tag/$tag.cram"
    echo done > "$results/$tag/copy_complete.txt"
done
"""

# Takes the place of cram_check.sh in the probes. It accepts every file.
CRAM_CHECK = r"""#!/bin/bash
while getopts "c:a:r:l:1:2:o:m:s:b:n:i:t:" option; do
    case "$option" in o) report=$OPTARG ;; m) md5_file=$OPTARG ;; esac
done
printf 'check\tresult\tdetail\nindex\tpass\tx\n' > "$report"
echo sum > "$md5_file"
"""


class Checkout:
    """A temporary copy of the checkout, with folders next to it. Use it in a with statement."""

    def __enter__(self):
        self.root = os.path.realpath(tempfile.mkdtemp(prefix="cram_folders_"))
        self.folder = os.path.join(self.root, "checkout")
        leave_out = shutil.ignore_patterns(*NOT_COPIED, "cram_test.??????", "cram_probes.??????")
        for name in ("rules", "envs", os.path.join("tests", "test_cram"), os.path.join("tests", "test_strand")):
            shutil.copytree(os.path.join(REPOSITORY, name), os.path.join(self.folder, name), ignore=leave_out)
        for name in ("Snakefile", "config.yaml"):
            shutil.copy2(os.path.join(REPOSITORY, name), os.path.join(self.folder, name))
        self.programs = os.path.join(self.root, "programs")
        os.mkdir(self.programs)
        self.program(os.path.join(self.programs, "snakemake"), SNAKEMAKE)
        self.options_log = os.path.join(self.root, "options.log")
        self.write(f"{OUTPUT}/CRAM_SINGLE.tsv", "stored\n")
        self.write(f"{OUTPUT}/summary.txt", "stored\n")
        return self

    def __exit__(self, *_error):
        shutil.rmtree(self.root, ignore_errors=True)

    def write(self, name, text):
        path = os.path.join(self.folder, name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as out:
            out.write(text)
        return path

    def program(self, path, text):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as out:
            out.write(text)
        os.chmod(path, 0o755)

    def with_two_probes(self, check=CRAM_CHECK):
        """Keep only the two probes on files without damage, which need no samtools"""
        path = os.path.join(self.folder, PROBES)
        with open(path) as handle:
            text = handle.read()
        text = re.sub(r'^ +probe "\$tag" (?!original).*\n', "", text, flags=re.M)
        text = re.sub(r"^workflow_probe (?!unchanged).*\n", "", text, flags=re.M)
        text = text.replace("for tag in CRAM_SINGLE CRAM_PAIRED CRAM_NANOPORE CRAM_MERGED; do", "for tag in CRAM_SINGLE; do")
        # Without this line bash finds no command in a branch that lost its probes.
        text = re.sub(r"^( +)(if|elif) (.*); then$", r"\1\2 \3; then :", text, flags=re.M)
        self.write(PROBES, text)
        self.program(os.path.join(self.folder, "rules", "scripts", "cram_check.sh"), check)

    def folder_with_files(self, name, *files):
        """Make a folder next to the checkout with files that the scripts must not touch"""
        folder = os.path.join(self.root, name)
        for file in files:
            path = os.path.join(folder, file)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "w") as out:
                out.write("keep\n")
        return folder

    def run(self, script, *options, folder=None, path=None, **variables):
        """Run a script and return (exit code, output)"""
        environment = {name: value for name, value in os.environ.items() if name not in ("CRAM_TEST_OUT", "PROBE_WORK", "SAMTOOLS")}
        environment.update(PATH=f"{self.programs}:{path or os.environ['PATH']}", OPTIONS_LOG=self.options_log, **variables)
        process = subprocess.Popen(["bash", os.path.join(self.folder, script), *options], cwd=folder or self.root, env=environment,
                                   text=True, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            output, _errors = process.communicate(timeout=120)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.communicate()
            raise AssertionError(f"{script} did not end within 120 seconds.") from None
        return process.returncode, output

    def run_test(self, *options, **variables):
        """Run the CRAM test with programs that accept every result. Only the program that cuts the CRAM file is Python."""
        python = os.path.join(self.programs, "python_for_the_test")
        self.program(python, f'#!/bin/bash\n[[ "$1" == - ]] && exec {sys.executable} "$@"\necho "$*" >> "$OPTIONS_LOG.python"\n')
        return self.run(CRAM_TEST, *options, PYTHON=python, **{"SAMTOOLS": "/bin/true", **variables})

    def read(self, name):
        with open(os.path.join(self.folder, name)) as handle:
            return handle.read()


def files_below(folder):
    return sorted(os.path.relpath(os.path.join(parent, name), folder)
                  for parent, _folders, files in os.walk(folder) for name in files)


def check_kept(folder, files):
    left = files_below(folder)
    lost = [file for file in files if file not in left]
    assert not lost, f"The script removed {lost} from {folder}."


def test_the_cram_test_leaves_other_files_in_the_named_folder():
    files = ("notes.txt", "kept/processing/mine.txt", "workflow/mine.txt")
    for snakemake_code in ("0", "1"):
        with Checkout() as checkout:
            folder = checkout.folder_with_files("mine", *files)
            code, output = checkout.run_test(CRAM_TEST_OUT=folder, SNAKEMAKE_CODE=snakemake_code)
            check_kept(folder, files)
            assert code == int(snakemake_code), f"Expected exit code {snakemake_code}. Found {code}.\n{output}"
            new = sorted(set(os.listdir(folder)) - {"notes.txt", "kept", "workflow"})
            assert len(new) == 1 and new[0].startswith("cram_test."), f"The output is not in one new folder: {new}"
            assert os.path.join(folder, new[0]) in output, f"The script does not say where the output is.\n{output}"


def test_the_probes_leave_other_files_in_the_named_folder():
    files = ("notes.txt", "base/processing/mine.txt", "workflow/mine.txt")
    for snakemake_code in ("0", "1"):
        with Checkout() as checkout:
            checkout.with_two_probes()
            folder = checkout.folder_with_files("mine", *files)
            code, output = checkout.run(PROBES, PROBE_WORK=folder, SNAKEMAKE_CODE=snakemake_code)
            check_kept(folder, files)
            assert code == int(snakemake_code), f"Expected exit code {snakemake_code}. Found {code}.\n{output}"
            new = sorted(set(os.listdir(folder)) - {"notes.txt", "base", "workflow"})
            assert len(new) == 1 and new[0].startswith("cram_probes."), f"The work files are not in one new folder: {new}"
            assert os.path.join(folder, new[0]) in output, f"The script does not say where the work files are.\n{output}"


def test_a_folder_that_cannot_be_made_stops_the_script_before_it_removes_anything():
    for script, variable in VARIABLES.items():
        for reason in ("a file is in the way", "mktemp fails"):
            with Checkout() as checkout:
                folder = checkout.folder_with_files("mine", "notes.txt", "workflow/mine.txt")
                path = os.path.join(folder, "notes.txt", "out")
                if reason == "mktemp fails":
                    checkout.program(os.path.join(checkout.programs, "mktemp"), "#!/bin/bash\nexit 1\n")
                    path = folder
                before = files_below(checkout.folder)
                code, output = checkout.run(script, **{variable: path})
                check_kept(folder, ("notes.txt", "workflow/mine.txt"))
                assert code == 1, f"{script} goes on although {reason}. Exit code {code}.\n{output}"
                assert f"Set {variable} to a folder that you can write to." in output, output
                assert files_below(folder) == ["notes.txt", "workflow/mine.txt"], files_below(folder)
                assert files_below(checkout.folder) == before, "The script changed the checkout."


def test_a_relative_path_starts_at_the_folder_of_the_caller():
    for script, variable in VARIABLES.items():
        with Checkout() as checkout:
            checkout.with_two_probes()
            caller = checkout.folder_with_files("caller", "mine.txt")
            run = checkout.run_test if script == CRAM_TEST else lambda **values: checkout.run(PROBES, **values)
            code, output = run(folder=caller, **{variable: "out"})
            assert code == 0, output
            assert len(os.listdir(os.path.join(caller, "out"))) == 1, f"The output is not in the folder of the caller.\n{output}"
            assert not os.path.exists(os.path.join(checkout.folder, "out")), "The script made the folder in the checkout."


def test_without_the_variables_the_scripts_use_test_out_and_change_nothing_else_in_the_checkout():
    for script in VARIABLES:
        with Checkout() as checkout:
            checkout.with_two_probes()
            checkout.write(".snakemake/record", "keep\n")
            checkout.write("tests/test_cram/test_out/probes/old.log" if script == PROBES else "tests/test_cram/test_out/old.log", "old\n")
            before = [name for name in files_below(checkout.folder) if "test_out" not in name and not name.startswith(OUTPUT)]
            code, output = checkout.run_test() if script == CRAM_TEST else checkout.run(PROBES)
            assert code == 0, output
            after = [name for name in files_below(checkout.folder) if "test_out" not in name and not name.startswith(OUTPUT)]
            assert after == before, f"{script} added or removed files: {set(after) ^ set(before)}"
            assert checkout.read(".snakemake/record") == "keep\n", f"{script} changed the records of Snakemake in the checkout."
            assert not [name for name in files_below(checkout.folder) if name.endswith("old.log")], "The output of an earlier run is still there."


def test_output_folders_inside_the_checkout_are_not_copied_into_the_copy():
    for script, variable in VARIABLES.items():
        with Checkout() as checkout:
            checkout.with_two_probes()
            for _run in range(2):
                run = checkout.run_test if script == CRAM_TEST else lambda **values: checkout.run(PROBES, **values)
                code, output = run(folder=checkout.folder, **{variable: "tests/test_cram"})
                assert code == 0, output
            copies = [name for name in files_below(checkout.folder) if name.endswith("run_cram_test.sh")]
            assert len(copies) == 3, f"Expected the script of the checkout and one in each of two copies. Found {copies}."


def test_both_scripts_use_the_conda_environments_of_the_checkout():
    with Checkout() as checkout:
        checkout.with_two_probes()
        prefix = os.path.join(checkout.folder, ".snakemake", "conda")
        for script in VARIABLES:
            for options, expected in (([], None), (["--use-conda"], f"--conda-prefix {prefix}"),
                                      (["--use-conda", "--conda-prefix", "/mine"], "--conda-prefix /mine"),
                                      (["--conda-prefix=/mine", "--use-conda"], "--conda-prefix=/mine")):
                open(checkout.options_log, "w").close()
                code, output = checkout.run_test(*options) if script == CRAM_TEST else checkout.run(script, *options)
                assert code == 0, output
                with open(checkout.options_log) as handle:
                    calls = handle.read().splitlines()
                assert calls, "Snakemake was not started."
                for call in calls:
                    found = re.findall(r"--conda-prefix[= ]\S+", call)
                    assert found == ([expected] if expected else []), f"{script} with {options} started snakemake {call}"


def test_the_cram_test_finds_samtools_in_the_conda_folder_and_a_relative_path_from_the_caller():
    with Checkout() as checkout:
        in_checkout = os.path.join(checkout.folder, ".snakemake", "conda", "abc", "bin", "samtools")
        in_prefix = os.path.join(checkout.root, "prefix", "abc", "bin", "samtools")
        of_the_caller = os.path.join(checkout.root, "tools", "samtools")
        for path in (in_checkout, in_prefix, of_the_caller):
            checkout.program(path, "#!/bin/bash\necho samtools 1.25\n")
        for options, variables, expected in ((["--use-conda"], {"SAMTOOLS": ""}, in_checkout),
                                             (["--use-conda", "--conda-prefix", os.path.join(checkout.root, "prefix")], {"SAMTOOLS": ""}, in_prefix),
                                             ([f"--conda-prefix={checkout.root}/prefix", "--use-conda"], {"SAMTOOLS": ""}, in_prefix),
                                             ([], {"SAMTOOLS": "tools/samtools"}, of_the_caller)):
            open(checkout.options_log + ".python", "w").close()
            code, output = checkout.run_test(*options, path="/usr/bin:/bin", **variables)
            assert code == 0, output
            with open(checkout.options_log + ".python") as handle:
                found = set(re.findall(r"--samtools (\S+)", handle.read()))
            assert found == {expected}, f"With {options} and {variables} the test reads the CRAM files with {found}."


def samtools_program(version):
    return f"#!/bin/bash\necho 'samtools {version}'\necho 'Using htslib {version}'\n"


def test_the_cram_test_takes_a_samtools_of_the_conda_folder_only_from_version_1_24_on():
    # {names and versions in the conda folder: the one that the test takes}
    cases = ((("a", "1.22"), ("b", "1.25"), "b"), (("a", "1.9"), ("b", "1.24"), "b"), (("a", "2.0"), ("b", "1.25"), "a"),
             (("a", "1.22"), ("b", "1.23.1"), None), (("a", "1.22"), ("b", "text"), None))
    for *found, taken in cases:
        with Checkout() as checkout:
            conda = os.path.join(checkout.folder, ".snakemake", "conda")
            for name, version in found:
                checkout.program(os.path.join(conda, name, "bin", "samtools"), samtools_program(version))
            code, output = checkout.run_test("--use-conda", path="/usr/bin:/bin", SAMTOOLS="")
            with open(checkout.options_log + ".python") as handle:
                calls = handle.read()
            if taken:
                assert code == 0, output
                used = set(re.findall(r"--samtools (\S+)", calls))
                assert used == {os.path.join(conda, taken, "bin", "samtools")}, f"With {found} the test reads the CRAM files with {used}."
            else:
                message = f"FAIL  no samtools is on the PATH, and none of version 1.24 or newer is in {conda}. Set SAMTOOLS to the path of samtools and run the test again."
                assert code == 1 and message in output, f"With {found}: exit code {code}.\n{output}"
                assert "--write-cram on" not in calls and "test_cram_tools.py" not in calls, f"The test went on without samtools.\n{calls}"
                assert output.rstrip().endswith("CRAM test: FAILED"), output
                own = os.path.join(checkout.root, "tools", "samtools")
                checkout.program(own, samtools_program("1.25"))
                code, output = checkout.run_test("--use-conda", path="/usr/bin:/bin", SAMTOOLS=own)
                assert code == 0, f"The remedy does not work.\n{output}"


def test_the_cram_test_needs_samtools_only_after_a_run_that_writes_cram_files():
    with Checkout() as checkout:
        # Snakemake makes the environment with this samtools during the first run with write_cram on.
        made_later = os.path.join(checkout.folder, ".snakemake", "conda", "abc", "bin", "samtools")
        source = checkout.write("new_samtools", samtools_program("1.25"))
        make = f'if [[ "$*" == *write_cram=True\\ copy_bam* ]]; then mkdir -p {os.path.dirname(made_later)}; cp {source} {made_later}; chmod +x {made_later}; fi\n'
        checkout.program(os.path.join(checkout.programs, "snakemake"), SNAKEMAKE + make)
        code, output = checkout.run_test("--use-conda", path="/usr/bin:/bin", SAMTOOLS="")
        assert code == 0, output
        with open(checkout.options_log + ".python") as handle:
            calls = [line for line in handle.read().splitlines() if "check_cram_results.py" in line]
        assert [f"--samtools {made_later}" in call for call in calls] == ["--write-cram on" in call for call in calls], calls


def test_the_tests_with_the_real_tools_name_the_variable_when_they_find_no_samtools():
    with Checkout() as checkout:
        environment = {**os.environ, "PATH": checkout.programs}
        for value, sentence in ((None, "No samtools is on the PATH. Set SAMTOOLS to the path of samtools and run the test again."),
                                ("/missing/samtools", "/missing/samtools is not a program. Set SAMTOOLS to the path of samtools and run the test again.")):
            environment.pop("SAMTOOLS", None)
            if value:
                environment["SAMTOOLS"] = value
            done = subprocess.run([sys.executable, os.path.join(checkout.folder, "tests/test_cram/test_cram_tools.py")], env=environment,
                                  text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=100)
            assert done.returncode == 1 and done.stdout == f"{sentence}\n", f"Exit code {done.returncode}.\n{done.stdout}"


def test_a_file_of_write_cram_that_a_run_without_it_left_fails_the_check_of_the_results():
    sys.path.insert(0, os.path.join(REPOSITORY, "tests", "test_cram"))
    import check_cram_results

    tag = "CRAM_SINGLE"
    names = (None, f"results/{tag}/cram_samples.txt", f"results/{tag}/cram_reference.tsv", f"results/{tag}/checked_bam.md5",
             f"processing/{tag}/cram_samples.txt", f"processing/{tag}/cram_reference.tsv", f"results/{tag}/cram_check.tsv", f"results/{tag}/{tag}.cram")
    for name in names:
        with Checkout() as checkout:
            checkout.write(f"results/{tag}/copy_complete.txt", "done\n")
            if name:
                checkout.write(name, "left\n")
            arguments = argparse.Namespace(results=os.path.join(checkout.folder, "results"), processing=os.path.join(checkout.folder, "processing"),
                                           copy_bam="off", cleanup="on")
            printed = io.StringIO()
            with contextlib.redirect_stdout(printed):
                check_cram_results.check_no_cram(tag, "single", [tag], arguments)
            failed = [line for line in printed.getvalue().splitlines() if line.startswith("FAIL")]
            assert len(failed) == (1 if name else 0) and all(name in line for line in failed), f"{name}: {failed}"


ALL_EXPECTED = "Probes: every probe gave the expected result"


def test_the_probes_replace_the_stored_output_when_every_result_is_as_expected():
    with Checkout() as checkout:
        checkout.with_two_probes()
        code, output = checkout.run(PROBES)
        assert code == 0 and ALL_EXPECTED in output, f"Exit code {code}.\n{output}"
        assert "original" in checkout.read(f"{OUTPUT}/CRAM_SINGLE.tsv") and "stored" not in checkout.read(f"{OUTPUT}/summary.txt")


def test_a_pipeline_run_that_fails_keeps_the_stored_output_of_the_probes():
    with Checkout() as checkout:
        checkout.with_two_probes()
        before = {name: checkout.read(f"{OUTPUT}/{name}") for name in os.listdir(os.path.join(checkout.folder, OUTPUT))}
        code, output = checkout.run(PROBES, SNAKEMAKE_CODE="1")
        after = {name: checkout.read(f"{OUTPUT}/{name}") for name in os.listdir(os.path.join(checkout.folder, OUTPUT))}
        assert before == after, f"The stored output changed: {sorted(before)} became {sorted(after)}."
        assert code == 1 and ALL_EXPECTED not in output, output


def test_an_unexpected_result_ends_the_probes_with_1():
    with Checkout() as checkout:
        checkout.with_two_probes(check="#!/bin/bash\nexit 1\n")
        code, output = checkout.run(PROBES)
        assert code == 1 and "UNEXPECTED" in output and ALL_EXPECTED not in output, f"Exit code {code}.\n{output}"


def test_the_probes_replace_a_link_in_their_output_and_leave_the_file_behind_it():
    for name in ("summary.txt", "CRAM_SINGLE.tsv", "workflow_unchanged.txt"):
        for target in ("file", "folder", "missing"):
            with Checkout() as checkout:
                checkout.with_two_probes()
                path = os.path.join(checkout.folder, OUTPUT, name)
                if os.path.exists(path):
                    os.remove(path)
                mine = checkout.folder_with_files("mine", "file", "folder/file")
                os.symlink(os.path.join(mine, target), path)
                code, output = checkout.run(PROBES)
                assert files_below(mine) == ["file", "folder/file"], f"The probes wrote through the link {name}: {files_below(mine)}"
                with open(os.path.join(mine, "file")) as handle:
                    assert handle.read() == "keep\n", f"The probes changed the file behind the link {name}."
                assert code == 0 and os.path.isfile(path) and not os.path.islink(path), f"Exit code {code}. The link {name} is still there.\n{output}"


# Takes the place of cram_check.sh. samtools prints its error lines in changing order, and so does this program.
CRAM_CHECK_WITH_ERROR_LINES = CRAM_CHECK.replace("index\\tpass\\tx\\n", "read_content\\tpass\\tFASTQ [8 a], CRAM [not readable "
                                                 "([E::one] line $RANDOM (at 5) [E::two] $RANDOM)]. BAM [not readable ([E::three] $RANDOM)]. "
                                                 "Fields: BAM not readable ($RANDOM (at 6)), CRAM not readable ([E::four] $RANDOM)\\n").replace(
                                                     "printf '", 'printf "').replace("$RANDOM)\\n'", '$RANDOM)\\n"')


def test_the_stored_reports_are_the_same_when_samtools_prints_other_error_lines():
    reports = []
    for _run in range(2):
        with Checkout() as checkout:
            checkout.with_two_probes(check=CRAM_CHECK_WITH_ERROR_LINES)
            code, output = checkout.run(PROBES)
            assert code == 0, output
            reports.append(checkout.read(f"{OUTPUT}/CRAM_SINGLE_reports.txt"))
            with open(os.path.join(checkout.folder, "tests/test_cram/test_out/probes/checks/CRAM_SINGLE/original/cram_check.tsv")) as handle:
                assert "[E::one]" in handle.read(), "The work folder does not hold the report as the script wrote it."
    expected = ("read_content\tpass\tFASTQ [8 a], CRAM [not readable (error lines of samtools)]. BAM [not readable (error lines of samtools)]. "
                "Fields: BAM not readable (error lines of samtools), CRAM not readable (error lines of samtools)\n")
    assert expected in reports[0], reports[0]
    assert reports[0] == reports[1], "The stored reports of two runs differ."


def test_an_output_that_cannot_be_written_ends_the_probes_with_1_until_it_is_moved_aside():
    for name in ("summary.txt", "CRAM_SINGLE.tsv", "workflow_unchanged.txt"):
        with Checkout() as checkout:
            checkout.with_two_probes()
            path = os.path.join(checkout.folder, OUTPUT, name)
            if os.path.exists(path):
                os.remove(path)
            os.makedirs(path)
            # Without this file mv or rm could replace the folder.
            checkout.write(f"{OUTPUT}/{name}/mine.txt", "keep\n")
            code, output = checkout.run(PROBES)
            assert checkout.read(f"{OUTPUT}/{name}/mine.txt") == "keep\n"
            assert os.listdir(path) == ["mine.txt"], f"The probes wrote into the folder {name}."
            assert code == 1 and ALL_EXPECTED not in output, f"Exit code {code} although {name} is a folder.\n{output}"
            assert f"Cannot write {path}. Move it aside and run the probes again." in output, output
            os.rename(path, os.path.join(checkout.root, "aside"))
            code, output = checkout.run(PROBES)
            assert code == 0 and ALL_EXPECTED in output, f"The probes do not succeed after the move.\n{output}"


if __name__ == "__main__":
    run_tests(globals(), "folders of the two CRAM scripts")
