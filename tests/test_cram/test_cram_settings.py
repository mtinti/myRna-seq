#!/usr/bin/env python3
"""Checks of the write_cram setting that need no pipeline run.

    python tests/test_cram/test_cram_settings.py

Each function calls the code of the workflow with one input and checks the outcome. The
script prints one line per function and ends with exit code 1 when one fails.
"""
import os
import sys
import tempfile

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

REPOSITORY = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPOSITORY, "rules"))

from sample_utils import is_sample_completed, validate_cram_settings  # noqa: E402


def refused(config):
    """Return the message when validate_cram_settings refuses the config, otherwise None."""
    try:
        validate_cram_settings(config)
    except ValueError as error:
        return str(error)
    return None


def test_a_config_without_the_key_writes_no_cram():
    config = {}
    validate_cram_settings(config)
    assert config == {"write_cram": False}, config


def test_write_cram_is_accepted_as_true_or_false_as_a_value_and_as_text():
    for given, stored in ((True, True), (False, False), ("true", True), ("False", False), (" TRUE ", True)):
        config = {"write_cram": given}
        validate_cram_settings(config)
        assert config["write_cram"] is stored, (given, config)


def test_any_other_value_of_write_cram_is_refused_with_a_message_that_names_the_key_and_both_values():
    # 1 and 0 compare equal to True and False in Python. None is what YAML reads from an empty value.
    for given in (1, 0, 1.0, None, "", "yes", "no", "on", "maybe", "cram", "1", [True], {"write": True}):
        message = refused({"write_cram": given})
        assert message is not None, f"write_cram {given!r} was accepted"
        assert "write_cram" in message and "true" in message and "false" in message, message


def test_write_cram_is_refused_together_with_remove_duplicates():
    for remove_duplicates in (True, "true", "True"):
        message = refused({"write_cram": True, "remove_duplicates": remove_duplicates})
        assert message is not None, f"write_cram was accepted with remove_duplicates {remove_duplicates!r}"
        assert "remove_duplicates" in message and "write_cram" in message, message


def test_remove_duplicates_alone_and_write_cram_alone_are_accepted():
    for config in ({"write_cram": False, "remove_duplicates": True},
                   {"write_cram": True, "remove_duplicates": False},
                   {"write_cram": True},
                   {"remove_duplicates": True}):
        assert refused(dict(config)) is None, config


def test_with_write_cram_on_a_sample_without_its_cram_files_is_not_complete():
    import pandas as pd

    samples = pd.DataFrame({"read_type": ["single"]}, index=["S1"])
    cram_files = ("S1.cram", "S1.cram.crai", "S1.cram.md5", "cram_check.tsv")
    with tempfile.TemporaryDirectory() as results:
        sample_folder = os.path.join(results, "S1")
        os.makedirs(sample_folder)
        for name in ("S1_counts_single_all.txt", "S1_counts_single_unique.txt", "S1_rpkm_single_all.txt",
                     "S1_rpkm_single_unique.txt", "S1_all.bw", "S1_unique.bw"):
            open(os.path.join(sample_folder, name), "w").close()
        assert is_sample_completed({"results_dir": results, "write_cram": False}, "S1", samples)
        assert is_sample_completed({"results_dir": results}, "S1", samples)
        assert not is_sample_completed({"results_dir": results, "write_cram": True}, "S1", samples)
        # Each of the four files is needed: with one missing the sample is not complete.
        for missing in cram_files:
            for name in cram_files:
                path = os.path.join(sample_folder, name)
                if name == missing:
                    if os.path.exists(path):
                        os.remove(path)
                else:
                    open(path, "w").close()
            assert not is_sample_completed({"results_dir": results, "write_cram": True}, "S1", samples), missing
        for name in cram_files:
            open(os.path.join(sample_folder, name), "w").close()
        assert is_sample_completed({"results_dir": results, "write_cram": True}, "S1", samples)


def main():
    failed = 0
    tests = [(name, function) for name, function in sorted(globals().items()) if name.startswith("test_")]
    for name, function in tests:
        try:
            function()
        except Exception as error:  # a failed check must not hide the checks after it
            failed += 1
            print(f"FAIL  {name}: {error!r}")
        else:
            print(f"PASS  {name}")
    print(f"{len(tests) - failed} checks passed, {failed} failed (CRAM settings)")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
