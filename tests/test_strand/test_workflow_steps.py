#!/usr/bin/env python3
"""Checks that a failed test ends its step of the GitHub workflows with an error.

    python tests/test_strand/test_workflow_steps.py

Each check runs the commands of a step from .github/workflows with the shell that the step
names. Shell functions take the place of the programs. One of them fails, and the step must
fail too. The checks need PyYAML, which Snakemake installs, and none of the pipeline tools.
"""
import os
import subprocess
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from workflow_copy import REPOSITORY, run_tests, take_part

WORKFLOWS = ("test-PR.yml", "test_push.yml")
PROGRAMS = ("source", "conda", "python", "snakemake", "bash", "ls", "head")

# Each function notes its call. The call with the number FAILING_CALL fails.
FUNCTIONS = "".join(f'{name}() {{ note_call {name} "$@"; }}\n' for name in PROGRAMS) + """
note_call() {
    echo "$*" | tr '\\n' ' ' >> "$CALLS"
    echo >> "$CALLS"
    [ "$(wc -l < "$CALLS")" -ne "$FAILING_CALL" ]
}
"""


def read_steps():
    """Return {name: (shell, commands)} of the steps in both workflows that run Snakemake or a test script"""
    import yaml

    steps = {}
    for workflow in WORKFLOWS:
        with open(os.path.join(REPOSITORY, ".github", "workflows", workflow)) as handle:
            jobs = yaml.safe_load(handle)["jobs"]
        for job in jobs.values():
            for step in job["steps"]:
                commands = step.get("run", "")
                if any(text in commands for text in ("snakemake --cores", "tests/test_strand/", "tests/test_cram/", "tests/test_bowtie2_options/", "tests/test_slurm/")):
                    # GitHub uses bash -e when a step names no shell.
                    steps[f"{workflow}: {step['name']}"] = (step.get("shell", "bash -e {0}"), commands)
    return steps


def run_step(shell, commands, failing_call=0):
    """Run the commands of a step with the functions and return (exit code, calls)"""
    with tempfile.TemporaryDirectory() as folder:
        script, calls = os.path.join(folder, "step.sh"), os.path.join(folder, "calls.txt")
        with open(script, "w") as out:
            out.write(FUNCTIONS + commands)
        # A home folder without files keeps the settings of the user out of the login shell.
        environment = {**os.environ, "HOME": folder, "CALLS": calls, "FAILING_CALL": str(failing_call)}
        done = subprocess.run(shell.replace("{0}", script).split(), cwd=folder, env=environment, capture_output=True, text=True, timeout=60)
        with open(calls) as handle:
            return done.returncode, handle.read().splitlines()


def test_a_step_without_a_failure_runs_all_its_commands_and_succeeds():
    steps = read_steps()
    assert len(steps) == 6, f"Expected 6 steps that run tests. Found {list(steps)}."
    for name, (shell, commands) in steps.items():
        code, calls = run_step(shell, commands)
        assert code == 0, f"The step '{name}' fails although every command succeeds."
        expected = sum(line.strip().split(" ")[0] in PROGRAMS for line in commands.splitlines())
        assert len(calls) == expected, f"The step '{name}' made {len(calls)} of {expected} calls: {calls}"


def test_a_step_fails_when_any_of_its_commands_fails():
    hidden = []
    for name, (shell, commands) in read_steps().items():
        _code, calls = run_step(shell, commands)
        for number, call in enumerate(calls, start=1):
            code, made = run_step(shell, commands, failing_call=number)
            if code == 0:
                hidden.append(f"{name}: {call[:80]}")
            else:
                assert len(made) == number, f"The step '{name}' goes on after the failed command {call[:80]}."
    assert not hidden, f"{len(hidden)} failed commands do not make their step fail:\n" + "\n".join(hidden)


def test_the_jobs_of_the_pull_request_workflow_run_every_part_of_their_checks():
    import yaml

    with open(os.path.join(REPOSITORY, ".github", "workflows", "test-PR.yml")) as handle:
        jobs = yaml.safe_load(handle)["jobs"]
    split = [name for name, job in jobs.items() if "TEST_PART" in str(job)]
    assert split, "No job uses TEST_PART."
    for name in split:
        parts = jobs[name]["strategy"]["matrix"]["part"]
        assert parts == [f"{number}/{len(parts)}" for number in range(1, len(parts) + 1)], f"The job {name} does not run every part: {parts}"
        assert jobs[name]["env"]["TEST_PART"] == "${{ matrix.part }}", f"The job {name} does not hand on its part."


def test_the_parts_of_a_script_together_run_each_check_once():
    tests = list(range(10))
    for count in (1, 3, 4, 12):
        found = [test for number in range(1, count + 1) for test in take_part(tests, f"{number}/{count}")]
        assert sorted(found) == tests, f"{count} parts run {sorted(found)}."
    for wrong in ("0/4", "5/4", "2", "a/b", "2/4 "):
        try:
            take_part(tests, wrong)
        except SystemExit as stopped:
            assert "Cannot read TEST_PART" in str(stopped)
        else:
            raise AssertionError(f"TEST_PART {wrong!r} was accepted.")


def test_the_pull_request_workflow_runs_every_strand_script_that_needs_no_pipeline_tools():
    folder = os.path.join(REPOSITORY, "tests", "test_strand")
    scripts = [name for name in sorted(os.listdir(folder)) if name.startswith("test_") and name.endswith(".py")]
    commands = "\n".join(text for name, (_shell, text) in read_steps().items() if name.startswith("test-PR.yml"))
    # run_strand_test.sh runs these two.
    missing = [name for name in scripts if name not in ("test_strand_settings.py", "test_strand_tools.py")
               and f"python tests/test_strand/{name}" not in commands]
    assert not missing, f"test-PR.yml does not run {missing}."
    assert "bash tests/test_strand/run_strand_test.sh" in commands, "test-PR.yml does not run the strand test."


def test_the_pull_request_workflow_runs_every_cram_script_that_needs_no_pipeline_tools():
    folder = os.path.join(REPOSITORY, "tests", "test_cram")
    scripts = [name for name in sorted(os.listdir(folder)) if name.startswith("test_") and name.endswith(".py")]
    commands = "\n".join(text for name, (_shell, text) in read_steps().items() if name.startswith("test-PR.yml"))
    # run_cram_test.sh runs these two.
    missing = [name for name in scripts if name not in ("test_cram_settings.py", "test_cram_tools.py")
               and f"python tests/test_cram/{name}" not in commands]
    assert not missing, f"test-PR.yml does not run {missing}."
    assert "bash tests/test_cram/run_cram_test.sh" in commands, "test-PR.yml does not run the CRAM test."


def test_the_pull_request_workflow_runs_every_script_of_the_bowtie2_options():
    folder = os.path.join(REPOSITORY, "tests", "test_bowtie2_options")
    scripts = [name for name in sorted(os.listdir(folder)) if name.startswith("test_") and name.endswith(".py")]
    commands = "\n".join(text for name, (_shell, text) in read_steps().items() if name.startswith("test-PR.yml"))
    missing = [name for name in scripts if f"python tests/test_bowtie2_options/{name}" not in commands]
    assert scripts and not missing, f"test-PR.yml does not run {missing}."


def test_the_pull_request_workflow_runs_every_script_for_slurm():
    folder = os.path.join(REPOSITORY, "tests", "test_slurm")
    scripts = [name for name in sorted(os.listdir(folder)) if name.startswith("test_") and name.endswith(".py")]
    commands = "\n".join(text for name, (_shell, text) in read_steps().items() if name.startswith("test-PR.yml"))
    missing = [name for name in scripts if f"python tests/test_slurm/{name}" not in commands]
    assert scripts and not missing, f"test-PR.yml does not run {missing}."


if __name__ == "__main__":
    run_tests(globals(), "steps of the GitHub workflows")
