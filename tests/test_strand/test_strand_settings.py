#!/usr/bin/env python3
"""Checks of the strand settings and of the strand call that need no pipeline run.

    python tests/test_strand/test_strand_settings.py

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
sys.path.insert(0, os.path.join(REPOSITORY, "rules", "scripts"))

from sample_utils import is_sample_completed, validate_strand_settings  # noqa: E402
import strand_summary  # noqa: E402


def refused(config):
    """Return the message when validate_strand_settings refuses the config, otherwise None."""
    try:
        validate_strand_settings(config)
    except ValueError as error:
        return str(error)
    return None


def test_a_config_without_the_strand_keys_counts_unstranded_and_makes_no_strand_check():
    config = {}
    validate_strand_settings(config)
    assert config == {"strandedness": 0, "strand_check": False}, config


def test_strandedness_0_1_and_2_are_accepted_as_numbers_and_as_text():
    for given, stored in ((0, 0), (1, 1), (2, 2), ("0", 0), ("1", 1), ("2", 2), (" 2 ", 2)):
        config = {"strandedness": given}
        validate_strand_settings(config)
        assert config["strandedness"] == stored and type(config["strandedness"]) is int, (given, config)


def test_any_other_strandedness_is_refused_with_a_message_that_names_the_three_values():
    # True and 1.0 compare equal to 1 in Python. YAML reads "yes" and "on" as True.
    for given in (3, -1, True, False, 1.0, 2.5, None, "", "forward", "reverse", "1,2", "01", [1], {"s": 1}):
        message = refused({"strandedness": given})
        assert message is not None, f"strandedness {given!r} was accepted"
        assert "strandedness" in message and "0 (unstranded)" in message and "1 (" in message and "2 (" in message, message


def test_strand_check_is_accepted_as_true_or_false_and_refused_otherwise():
    for given, stored in ((True, True), (False, False), ("true", True), ("False", False), (" TRUE ", True)):
        config = {"strand_check": given}
        validate_strand_settings(config)
        assert config["strand_check"] is stored, (given, config)
    for given in (1, 0, None, "", "yes", "maybe", [True]):
        message = refused({"strand_check": given})
        assert message is not None, f"strand_check {given!r} was accepted"
        assert "strand_check" in message and "true" in message and "false" in message, message


def test_the_call_follows_the_share_of_reads_assigned_with_s_2():
    sense, antisense, unstranded, unclear = (
        strand_summary.CALL_SENSE, strand_summary.CALL_ANTISENSE,
        strand_summary.CALL_UNSTRANDED, strand_summary.CALL_UNCLEAR,
    )
    cases = [
        (100, 0, sense), (90, 10, sense), (899, 101, unclear), (61, 39, unclear),
        (60, 40, unstranded), (50, 50, unstranded), (40, 60, unstranded), (39, 61, unclear),
        (101, 899, unclear), (10, 90, antisense), (0, 100, antisense),
    ]
    for assigned_sense, assigned_antisense, expected in cases:
        _share, call = strand_summary.make_call(assigned_sense, assigned_antisense)
        assert call == expected, (assigned_sense, assigned_antisense, call)


def test_a_run_without_assigned_reads_is_called_unclear():
    share, call = strand_summary.make_call(0, 0)
    assert (share, call) == (0.0, strand_summary.CALL_UNCLEAR), (share, call)


def test_the_summary_table_holds_both_numbers_the_share_and_the_call():
    with tempfile.TemporaryDirectory() as folder:
        for name, assigned in (("s1", 1357895), ("s2", 52452)):
            with open(os.path.join(folder, name), "w") as out:
                out.write(f"Status\tsample.bam\nAssigned\t{assigned}\nUnassigned_NoFeatures\t7\n")
        out_path = os.path.join(folder, "strand", "strand_summary.tsv")
        strand_summary.write_summary(os.path.join(folder, "s1"), os.path.join(folder, "s2"), out_path)
        text = open(out_path).read()
    assert text == (
        "assigned_first_read_sense\tassigned_first_read_antisense\tshare_antisense\tcall\n"
        "1357895\t52452\t0.0372\tstranded, first read sense\n"
    ), text


def test_a_summary_file_without_an_assigned_line_stops_the_summary():
    with tempfile.TemporaryDirectory() as folder:
        good, bad = os.path.join(folder, "good"), os.path.join(folder, "bad")
        with open(good, "w") as out:
            out.write("Status\tsample.bam\nAssigned\t5\n")
        with open(bad, "w") as out:
            out.write("Status\tsample.bam\nUnassigned_NoFeatures\t7\n")
        try:
            strand_summary.write_summary(good, bad, os.path.join(folder, "out.tsv"))
        except ValueError as error:
            assert "no Assigned line" in str(error), error
        else:
            raise AssertionError("the summary was written from a file without an Assigned line")
        assert not os.path.exists(os.path.join(folder, "out.tsv")), "a summary table was left behind"


def test_an_error_while_the_summary_is_written_leaves_no_half_table_and_no_temporary_file():
    class FileThatFills:
        """A file in which the first write works and the second one fails, as on a full disk"""

        def __init__(self, path, *args, **options):
            self.file = open(path, *args, **options)
            self.writes = 0

        def __enter__(self):
            return self

        def __exit__(self, *_error):
            self.file.close()

        def __iter__(self):
            return iter(self.file)

        def write(self, text):
            self.writes += 1
            if self.writes > 1:
                raise OSError("No space left on device")
            self.file.write(text)

    with tempfile.TemporaryDirectory() as folder:
        for name in ("s1", "s2"):
            with open(os.path.join(folder, name), "w") as out:
                out.write("Status\tsample.bam\nAssigned\t5\n")
        strand_folder = os.path.join(folder, "strand")
        strand_summary.open = FileThatFills
        try:
            strand_summary.write_summary(os.path.join(folder, "s1"), os.path.join(folder, "s2"),
                                         os.path.join(strand_folder, "strand_summary.tsv"))
        except OSError as error:
            assert "No space left" in str(error), error
        else:
            raise AssertionError("the error was not reported")
        finally:
            del strand_summary.open
        assert os.listdir(strand_folder) == [], f"files were left behind: {os.listdir(strand_folder)}"


def test_the_summary_leaves_no_temporary_file_and_replaces_an_old_table():
    with tempfile.TemporaryDirectory() as folder:
        for name in ("s1", "s2"):
            with open(os.path.join(folder, name), "w") as out:
                out.write("Status\tsample.bam\nAssigned\t5\n")
        out_path = os.path.join(folder, "strand", "strand_summary.tsv")
        for _run in range(2):
            strand_summary.write_summary(os.path.join(folder, "s1"), os.path.join(folder, "s2"), out_path)
            assert os.listdir(os.path.dirname(out_path)) == ["strand_summary.tsv"], os.listdir(os.path.dirname(out_path))


def test_the_summary_does_not_write_through_a_link_or_stop_on_a_leftover_temporary_file():
    for leftover in ("link to a file", "link that leads nowhere", "read-only file"):
        with tempfile.TemporaryDirectory() as folder:
            source, saved, nowhere, out_path = (os.path.join(folder, name) for name in ("s1", "saved.txt", "nowhere.txt", "strand_summary.tsv"))
            with open(source, "w") as out:
                out.write("Status\tsample.bam\nAssigned\t5\n")
            with open(saved, "w") as out:
                out.write("keep\n")
            if leftover == "read-only file":
                with open(f"{out_path}.part", "w") as out:
                    out.write("old\n")
                os.chmod(f"{out_path}.part", 0o444)
            else:
                os.symlink(saved if leftover == "link to a file" else nowhere, f"{out_path}.part")
            old_mask = os.umask(0o022)
            try:
                strand_summary.write_summary(source, source, out_path)
            finally:
                os.umask(old_mask)
            with open(saved) as handle:
                assert handle.read() == "keep\n", "the linked file was changed"
            assert not os.path.exists(nowhere), "a file was made through the link"
            assert not os.path.islink(out_path), f"the summary is a link after a {leftover}"
            assert os.stat(out_path).st_mode & 0o777 == 0o644, "other users cannot read the summary"
            with open(out_path) as handle:
                assert handle.read().endswith("5\t5\t0.5000\tunstranded\n"), "the summary is not whole"
            assert not os.path.lexists(f"{out_path}.part"), "a temporary file was left behind"


def test_with_strand_check_on_a_sample_without_strand_summary_is_not_complete():
    import pandas as pd

    samples = pd.DataFrame({"read_type": ["single"]}, index=["S1"])
    with tempfile.TemporaryDirectory() as results:
        sample_folder = os.path.join(results, "S1")
        os.makedirs(sample_folder)
        for name in ("S1_counts_single_all.txt", "S1_counts_single_unique.txt", "S1_rpkm_single_all.txt",
                     "S1_rpkm_single_unique.txt", "S1_all.bw", "S1_unique.bw"):
            open(os.path.join(sample_folder, name), "w").close()
        assert is_sample_completed({"results_dir": results, "strand_check": False}, "S1", samples)
        assert not is_sample_completed({"results_dir": results, "strand_check": True}, "S1", samples)
        os.makedirs(os.path.join(sample_folder, "strand"))
        open(os.path.join(sample_folder, "strand", "strand_summary.tsv"), "w").close()
        assert is_sample_completed({"results_dir": results, "strand_check": True}, "S1", samples)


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
    print(f"{len(tests) - failed} checks passed, {failed} failed (strand settings)")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
