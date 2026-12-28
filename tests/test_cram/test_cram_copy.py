#!/usr/bin/env python3
"""Checks of the rule copy_results with write_cram on.

    python tests/test_cram/test_cram_copy.py

The checks run the real rule on placeholder files in temporary copies of the workflow. The
results folder holds files of an earlier run and the processing folder holds new ones. They
need Snakemake, but none of the pipeline tools.
"""
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

# Keep the repository free of __pycache__ files written by this script.
sys.dont_write_bytecode = True

from cram_workflow import CHECKS, SAMPLES, CramWorkflowCopy, cram_files, cram_names, error_text, index_of, md5, run_tests, sample_list

TAG = "STRAND_SINGLE_SENSE"
RESULTS = f"results/{TAG}"
KEPT = f"processing/{TAG}/cram"
CRAM, INDEX, MD5_FILE, REPORT = cram_names(TAG)
NAMES = [CRAM, INDEX, SAMPLES, MD5_FILE, REPORT]
COPY = "Copying results for"  # text in the commands of the rule copy_results only
# The folder in the results that holds the files of one copy until they get their names
TEMPORARY = re.compile(r"cram_copy\.(\d+)\.([0-9a-f]{12})\.([^/ ]+)\.part")


def prepare(copy, strand=False):
    """Write the results of an earlier run without its sample marker and report, and newer processing files with a CRAM file"""
    copy.finish(TAG, "single", sample_marker=False)
    copy.finish_cram(TAG)
    os.remove(copy.path(RESULTS, REPORT))
    copy.keep_processing(TAG, [TAG], strand=strand)
    copy.keep_cram(TAG)


def run(copy, *options, strand=False, **settings):
    return copy.snakemake(*options, selected=TAG, cleanup=True, strand_check=strand, **settings)


def check_refused(copy, stopped, *sentences):
    """Check that the copy stopped with the sentences, replaced no result and removed no BAM file.

    The word TEMPORARY in a sentence stands for the name of the temporary folder.
    """
    assert stopped.code == 1, f"The copy did not stop. {stopped.tail()}"
    text = TEMPORARY.sub("TEMPORARY", error_text(stopped))
    for sentence in sentences:
        assert sentence in text, f"The message does not say '{sentence}'. {stopped.tail()}"
    for name in copy.main_files(TAG, "single"):
        assert copy.read(f"{RESULTS}/{name}") == copy.old_result(name), f"The refused copy replaced {name}."
    old = cram_files(TAG, "old")
    for name in (CRAM, INDEX, SAMPLES, MD5_FILE):
        assert copy.read(f"{RESULTS}/{name}") == old[name], f"The refused copy replaced {name}."
    for name in (REPORT, "copy_complete.txt"):
        assert not copy.exists(f"{RESULTS}/{name}"), f"The refused copy wrote {name}."
    check_no_temporary_files(copy)
    assert len(copy.bam_files(TAG)) == 3, f"These BAM files are left: {copy.bam_files(TAG)}"


def check_no_temporary_files(copy):
    left = [path for path in copy.snapshot("results") if path.endswith(".part")]
    assert not left, f"These temporary files are left: {left}"


def check_finished(copy, finished):
    """Check that the results hold the new CRAM files and that the cleanup removed the BAM files"""
    assert finished.code == 0, f"The copy failed. {finished.tail()}"
    found = copy.result_files(TAG, NAMES)
    assert found == cram_files(TAG, "new"), f"The results hold {found}."
    assert "- CRAM file, index, md5 sum and report of the CRAM checks\n" in copy.read(f"{RESULTS}/copy_complete.txt")
    check_no_temporary_files(copy)
    assert not copy.bam_files(TAG), f"The cleanup left {copy.bam_files(TAG)}."


def test_the_five_files_are_copied_before_the_cleanup_removes_the_bam_files():
    for strand in (False, True):
        with CramWorkflowCopy() as copy:
            prepare(copy, strand)
            finished = run(copy, strand=strand)
            check_finished(copy, finished)
            assert "check_cram" not in finished.jobs, f"The checks ran again. {finished.tail()}"


def test_a_copy_of_any_file_that_is_cut_short_stops_before_a_result_is_replaced():
    for strand, name in [(False, name) for name in NAMES] + [(True, CRAM), (True, REPORT)]:
        with CramWorkflowCopy() as copy:
            prepare(copy, strand)
            cut = (f'cat() {{ case "$1" in */cram/{name}) echo > cut.txt; head -c 8 "$1";; *) command cat "$@";; esac; }}\n'
                   f'cp() {{ command cp "$@"; if [[ "$1" == */cram/{name} ]]; then echo > cut.txt; head -c 8 "$1" > "$2/{name}"; fi; }}')
            stopped = run(copy, strand=strand, hook=(COPY, cut))
            assert copy.exists("cut.txt"), f"The copy of {name} was not cut. {stopped.tail()}"
            check_refused(copy, stopped, f"The copy {RESULTS}/TEMPORARY/{name} differs from {KEPT}/{name}.",
                          "Check the free space of the results folder and run the workflow again.")
            check_finished(copy, run(copy, strand=strand))


def test_the_list_of_samples_holds_all_members_of_a_merged_group():
    members = ["STRAND_PAIRED_SENSE", "STRAND_PAIRED_ANTISENSE"]
    # A group can have the name of its first member. The sample marker then does not name the members.
    for group in ("GROUP", members[0]):
        with CramWorkflowCopy() as copy:
            sheet = copy.write_sheet({member: group for member in members})
            copy.keep_processing(group, members)
            copy.keep_cram(group, samples=members)
            finished = copy.snakemake(sheet=sheet)
            assert finished.code == 0, finished.tail()
            assert copy.read(f"results/{group}/{SAMPLES}") == sample_list(members)


def test_a_copy_that_fails_stops_before_a_result_is_replaced():
    with CramWorkflowCopy() as copy:
        prepare(copy)
        fail = f'cat() {{ case "$1" in */cram/{INDEX}) command cat "$1"; return 1;; *) command cat "$@";; esac; }}'
        check_refused(copy, run(copy, hook=(COPY, fail)), "Check the free space of the results folder")


def test_a_source_file_that_is_gone_and_a_failing_md5sum_have_messages_of_their_own():
    settings = {"more_config": {"copy_bam": True}}
    bam = f"processing/{TAG}/{TAG}.picard.bam"
    for source in (f"{KEPT}/{MD5_FILE}", f"{KEPT}/{CRAM}", f"{KEPT}/{REPORT}", bam, f"{bam}.bai"):
        # The file disappears just before the copy reads it.
        with CramWorkflowCopy() as copy:
            prepare(copy)
            gone = f'trap \'if [[ "$BASH_COMMAND" == refuse_unreadable* && "$source_file" == {source} ]]; then mv {source} gone.txt; fi\' DEBUG'
            stopped = run(copy, hook=(COPY, gone), **settings)
            assert copy.exists("gone.txt"), f"{source} did not disappear. {stopped.tail()}"
            os.rename(copy.path("gone.txt"), copy.path(source))
            check_refused(copy, stopped, f"The workflow cannot read {source}. Check that the file exists and that you can read it, and run the workflow again.")
            check_finished(copy, run(copy, **settings))
    tool = "md5sum" if shutil.which("md5sum") else "md5"
    for name in (INDEX, SAMPLES, f"{TAG}.picard.bam", f"{TAG}.picard.bam.bai"):
        with CramWorkflowCopy() as copy:
            prepare(copy)
            fail = f'{tool}() {{ if [[ "$*" == *.part/{name} ]]; then return 1; fi; command {tool} "$@"; }}'
            stopped = run(copy, hook=(COPY, fail), **settings)
            check_refused(copy, stopped, f"The workflow cannot compute the md5 sum of {RESULTS}/TEMPORARY/{name}. Check that the command md5sum works and run the workflow again.")
            check_finished(copy, run(copy, **settings))
    # The last sum before the cleanup
    with CramWorkflowCopy() as copy:
        prepare(copy)
        fail = f'{tool}() {{ if [[ "$*" == *{bam} && -e {RESULTS}/{REPORT} ]]; then return 1; fi; command {tool} "$@"; }}'
        stopped = run(copy, hook=(COPY, fail))
        message = (f"ERROR: The cleanup of {TAG} did not start. The workflow cannot compute the md5 sum of {bam}. No file of the processing folder was "
                   "removed. Check that the command md5sum works and run the workflow again.")
        assert stopped.code == 1 and stopped.says(message) and len(copy.bam_files(TAG)) == 3, stopped.tail()
        check_finished(copy, run(copy))


def test_a_kill_before_any_rename_keeps_the_bam_files_and_the_next_run_completes_the_files():
    # The results hold the CRAM file of an earlier run, or they are new.
    for strand, new_results in ((False, False), (True, False), (False, True)):
        for name in NAMES + (["strand_summary.tsv"] if strand else []):
            with CramWorkflowCopy() as copy:
                prepare(copy, strand)
                if new_results:
                    shutil.rmtree(copy.path("results"))
                kill = "".join(f'{command}() {{ if [[ "$*" == *{end}* ]]; then echo > killed.txt; kill -9 $PPID $$; fi; command {command} "$@"; }}\n'
                               for command, end in (("mv", f".part/{name}\\ " if name in NAMES else f"/{name}.part"), ("cp", f"/cram/{name}")))
                killed = run(copy, strand=strand, hook=(COPY, kill))
                assert copy.exists("killed.txt"), f"The copy was not killed before {name} got its name. {killed.tail()}"
                assert len(copy.bam_files(TAG)) == 3, f"These BAM files are left: {copy.bam_files(TAG)}"
                assert not copy.exists(f"{RESULTS}/{REPORT}"), "The report is there although the copy was killed."
                run(copy, "--unlock", strand=strand)
                again = run(copy, strand=strand)
                if again.code != 0 and "--rerun-incomplete" in again.text:
                    # Snakemake found the sample marker of the killed job.
                    assert name in (REPORT, "strand_summary.tsv"), again.tail()
                    again = run(copy, "--rerun-incomplete", strand=strand)
                check_finished(copy, again)


def rows(*results):
    return "check\tresult\tdetail\n" + "".join(f"{check}\t{result}\tx\n" for check, result in results)


GOOD_ROWS = [(check, "pass") for check in CHECKS]
REPORTS = {
    "one check says fail": (rows(*GOOD_ROWS[:3], ("read_content", "fail"), *GOOD_ROWS[4:]), "read_content"),
    "one check is missing": (rows(*GOOD_ROWS[:5]), "alignments"),
    "one check says pass and fail": (rows(*GOOD_ROWS, ("index", "fail")), "index"),
    "one check says pass twice": (rows(*GOOD_ROWS, ("index", "pass")), "index"),
    "an unknown check says fail": (rows(*GOOD_ROWS, ("extra", "fail")), "extra"),
    "only the header": (rows(), "file_end"),
    "no header": (rows(*GOOD_ROWS).split("\n", 1)[1], "header"),
    "an empty file": ("", "header"),
}


def write_with_the_old_time(path, content):
    """Give a file another content and its old time, so that no rule runs again"""
    status = os.stat(path)
    with open(path, "w") as out:
        out.write(content)
    os.utime(path, ns=(status.st_atime_ns, status.st_mtime_ns))


def change_after_the_checks(copy, name, content):
    """Give a file of the CRAM folder in the processing folder another content"""
    write_with_the_old_time(copy.path(KEPT, name), content)


def check_refused_until_the_folder_is_moved(copy, *sentences, **settings):
    stopped = run(copy, **settings)
    check_refused(copy, stopped, *sentences, f"Move the folder {KEPT} aside and run the workflow again.")
    assert "check_cram" not in stopped.jobs, f"The checks ran again, so the copy was not tested. {stopped.tail()}"
    copy.move_aside(KEPT)
    again = run(copy, "--dry-run")
    assert again.jobs.get("write_cram") == again.jobs.get("check_cram") == again.jobs.get("copy_results") == 1, (
        f"The next run does not write the CRAM file again. {again.tail()}")


def test_a_report_without_exactly_one_pass_for_each_check_stops_the_copy():
    for case, (content, named) in REPORTS.items():
        with CramWorkflowCopy() as copy:
            prepare(copy)
            change_after_the_checks(copy, REPORT, content)
            try:
                check_refused_until_the_folder_is_moved(copy, f"{KEPT}/{REPORT} does not say pass once for each of the six checks", named)
            except AssertionError as error:
                raise AssertionError(f"{case}: {error}") from None


def test_an_md5_file_without_one_sum_for_each_file_stops_the_copy():
    good = cram_files(TAG, "new")[MD5_FILE]
    cram_line, index_line, samples_line = good.splitlines(True)
    cases = {
        "empty": "", "only the CRAM file": cram_line, "only the index": index_line, "one line twice": cram_line + good,
        "no line for the list of samples": cram_line + index_line,
        "one more file": good + cram_line.replace(CRAM, "other.cram"), "no sum for the index": f"{cram_line}  {INDEX}\n{samples_line}",
        "a short sum": cram_line[1:] + index_line + samples_line, "letters that no sum has": "x" * 32 + cram_line[32:] + index_line + samples_line,
        "names exchanged": f"{cram_line[:32]}  {INDEX}\n{index_line[:32]}  {CRAM}\n{samples_line}",
    }
    for case, content in cases.items():
        with CramWorkflowCopy() as copy:
            prepare(copy)
            change_after_the_checks(copy, MD5_FILE, content)
            try:
                check_refused_until_the_folder_is_moved(copy, "md5 sum")
            except AssertionError as error:
                raise AssertionError(f"{case}: {error}") from None


def test_a_cram_file_an_index_or_a_list_of_samples_that_changed_after_the_checks_stops_the_copy():
    for name in (CRAM, INDEX, SAMPLES):
        for content in ("", "other\n"):
            with CramWorkflowCopy() as copy:
                prepare(copy)
                change_after_the_checks(copy, name, content)
                check_refused_until_the_folder_is_moved(copy, f"{KEPT}/{name} does not have the md5 sum of the checked file.")


BAM = f"processing/{TAG}/{TAG}.picard.bam"
BAM_RECORD = "checked_bam.md5"  # the md5 sums of the checked BAM file and of its CRAM file
NOT_THE_CHECKED_BAM = "{} does not have the md5 sum of the BAM file that was checked."


def test_a_bam_file_that_changed_after_the_checks_stops_the_copy_until_the_named_folders_are_moved_aside():
    nanopore, members = "STRAND_NANOPORE_SENSE", ["STRAND_PAIRED_SENSE", "STRAND_PAIRED_ANTISENSE"]
    # (run tag, its samples, folders that the message names, a rule that makes the BAM file again)
    for tag, samples, folders, rule in ((TAG, [TAG], [f"processing/{TAG}"], "mark_duplicates"),
                                        (nanopore, [nanopore], [f"processing/{nanopore}", f"processing/merged/{nanopore}"], "merge_bams"),
                                        ("GROUP", members, ["processing/GROUP"], "mark_duplicates"),
                                        (members[0], members, [f"processing/{members[0]}"], "mark_duplicates")):
        for copy_bam in (True, False):
            for newer in (False, True):
                with CramWorkflowCopy() as copy:
                    sheet = copy.write_sheet({sample: "" if tag == sample and len(samples) == 1 else tag for sample in samples})
                    copy.keep_processing(tag, samples)
                    copy.keep_cram(tag, samples=samples)
                    bam = copy.checked_bam(tag)
                    old = os.stat(copy.path(bam)).st_mtime_ns
                    with open(copy.path(bam), "a") as out:
                        out.write("changed\n")
                    settings = {"sheet": sheet, "cleanup": True, "more_config": {"copy_bam": copy_bam}}
                    if newer:
                        # A BAM file that is newer than its CRAM file is converted and checked again.
                        os.utime(copy.path(bam), ns=(old, old + 10**12))
                        again = copy.dry_run(**settings)
                        assert again.jobs.get("write_cram") == again.jobs.get("check_cram") == 1, f"The newer BAM file is not converted. {again.tail()}"
                    # The time is the one of the checked BAM file, or a later one that is before the times of all files made from it.
                    os.utime(copy.path(bam), ns=(old, old + (5 * 10**8 if newer else 0)))
                    stopped = copy.snakemake(**settings)
                    case = f"{tag}, copy_bam {copy_bam}, newer {newer}"
                    names = f"the folder {folders[0]}" if len(folders) == 1 else f"the folders {folders[0]} and {folders[1]}"
                    assert stopped.code == 1, f"{case}: the copy did not stop. {stopped.tail()}"
                    assert "check_cram" not in stopped.jobs, f"{case}: the checks ran again, so the copy was not tested. {stopped.tail()}"
                    for sentence in (NOT_THE_CHECKED_BAM.format(bam), f"Move {names} aside and run the workflow again."):
                        assert sentence in error_text(stopped), f"{case}: the message does not say '{sentence}'. {stopped.tail()}"
                    files = [path for path in copy.snapshot(f"results/{tag}") if not path.endswith("copy_results.log") and "." in path]
                    assert not files, f"{case}: the refused copy wrote {files}."
                    kept = len(set([f"processing/{sample}/{sample}.bam" for sample in samples] + [f"processing/merged/{tag}/{tag}.bam", bam]))
                    assert len(copy.bam_files(tag, *(sample for sample in samples if sample != tag))) == kept, f"{case}: a BAM file is gone."
                    for folder in folders:
                        copy.move_aside(folder)
                    again = copy.dry_run(**settings)
                    assert all(again.jobs.get(name) == 1 for name in (rule, "write_cram", "check_cram", "copy_results")), f"{case}: {again.tail()}"


def test_a_bam_file_without_a_record_of_its_md5_sum_stops_the_copy():
    with CramWorkflowCopy() as copy:
        prepare(copy)
        good = copy.read(f"{KEPT}/{BAM_RECORD}")
    bam_line, cram_line = good.splitlines(True)
    cases = {"empty": "", "no line for the BAM file": cram_line, "another BAM file": bam_line.replace(TAG, "OTHER") + cram_line,
             "no sum for the BAM file": f"  {TAG}.picard.bam\n{cram_line}", "a sum that is no sum": "x" * 32 + bam_line[32:] + cram_line,
             "no line for the CRAM file": bam_line, "the BAM file was checked with another CRAM file": bam_line + "0" * 32 + cram_line[32:]}
    for case, content in cases.items():
        for copy_bam in (True, False):
            with CramWorkflowCopy() as copy:
                prepare(copy)
                change_after_the_checks(copy, BAM_RECORD, content)
                try:
                    check_refused_until_the_folder_is_moved(
                        copy, f"{KEPT}/{BAM_RECORD} does not say that {BAM} was checked with this CRAM file.", more_config={"copy_bam": copy_bam})
                except AssertionError as error:
                    raise AssertionError(f"{case}, copy_bam {copy_bam}: {error}") from None


def test_a_bam_file_that_changes_during_the_copy_is_not_removed():
    # (setting copy_bam, command before which the BAM file changes, a result of this run is already there)
    before_its_copy = "\n".join(f'{command}() {{ case "$1" in *.picard.bam) echo changed >> "$1"; echo > changed.txt;; esac; command {command} "$@"; }}'
                                for command in ("cat", "cp"))
    before_the_cleanup = f'mv() {{ command mv "$@"; case "$*" in */{REPORT}) echo changed >> {BAM}; echo > changed.txt;; esac; }}'
    for copy_bam, change, copied in ((True, before_its_copy, False), (True, before_the_cleanup, True), (False, before_the_cleanup, True)):
        with CramWorkflowCopy() as copy:
            prepare(copy)
            stopped = run(copy, hook=(COPY, change), more_config={"copy_bam": copy_bam})
            assert copy.exists("changed.txt"), f"The BAM file did not change. {stopped.tail()}"
            if copied:
                assert stopped.code == 1, stopped.tail()
                for sentence in (f"ERROR: The cleanup of {TAG} did not start.", NOT_THE_CHECKED_BAM.format(BAM), "No file of the processing folder was removed.",
                                 f"Move the folder processing/{TAG} aside and run the workflow again."):
                    assert sentence in error_text(stopped), f"The message does not say '{sentence}'. {stopped.tail()}"
                assert len(copy.bam_files(TAG)) == 3, copy.bam_files(TAG)
                check_no_temporary_files(copy)
            else:
                check_refused(copy, stopped, NOT_THE_CHECKED_BAM.format(BAM), f"Move the folder processing/{TAG} aside")
                assert not copy.exists(f"{RESULTS}/{TAG}.picard.bam"), "The refused copy wrote the BAM file."
            copy.move_aside(f"processing/{TAG}")
            again = run(copy, "--dry-run")
            assert all(again.jobs.get(name) == 1 for name in ("mark_duplicates", "write_cram", "copy_results")), again.tail()


def test_a_bam_file_that_is_gone_before_the_cleanup_has_the_message_of_a_missing_file():
    with CramWorkflowCopy() as copy:
        prepare(copy)
        gone = f'mv() {{ command mv "$@"; case "$*" in */{REPORT}) command mv {BAM} gone.bam;; esac; }}'
        stopped = run(copy, hook=(COPY, gone))
        message = (f"ERROR: The cleanup of {TAG} did not start. The workflow cannot read {BAM}. No file of the processing folder was removed. Check that the file exists "
                   f"and that you can read it. When it is gone, move the folder processing/{TAG} aside, and run the workflow again.")
        assert stopped.code == 1 and copy.exists("gone.bam") and stopped.says(message), stopped.tail()
        assert len(copy.bam_files(TAG)) == 2, copy.bam_files(TAG)
        # The two ways out
        with copy.duplicate() as other:
            other.move_aside(f"processing/{TAG}")
            again = run(other, "--dry-run")
            assert all(again.jobs.get(name) == 1 for name in ("mark_duplicates", "write_cram", "copy_results")), again.tail()
        os.rename(copy.path("gone.bam"), copy.path(BAM))
        check_finished(copy, run(copy))


def test_a_copy_of_the_bam_file_or_of_its_index_that_is_cut_short_stops_before_a_result_is_replaced():
    for name in (f"{TAG}.picard.bam", f"{TAG}.picard.bam.bai"):
        with CramWorkflowCopy() as copy:
            prepare(copy)
            cut = (f'cat() {{ case "$1" in */{name}) echo > cut.txt; head -c 2 "$1";; *) command cat "$@";; esac; }}\n'
                   f'cp() {{ command cp "$@"; if [[ "$1" == */{name} ]]; then echo > cut.txt; head -c 2 "$1" > "$2/{name}"; fi; }}')
            stopped = run(copy, hook=(COPY, cut), more_config={"copy_bam": True})
            assert copy.exists("cut.txt"), f"The copy of {name} was not cut. {stopped.tail()}"
            check_refused(copy, stopped, f"The copy {RESULTS}/TEMPORARY/{name} differs from processing/{TAG}/{name}.", "Check the free space of the results folder")
            finished = run(copy, more_config={"copy_bam": True})
            check_finished(copy, finished)
            assert copy.read(f"{RESULTS}/{name}") == "new\n", f"The results do not hold {name}."


def test_an_md5_sum_for_the_marker_that_cannot_be_computed_stops_the_copy_before_a_result_is_replaced():
    for name in (MD5_FILE, REPORT):
        for answer in ("return 1", "return 0", "echo 'no sum'; return 0", f"echo {'0' * 31}; return 0"):
            with CramWorkflowCopy() as copy:
                prepare(copy)
                fault = f'md5sum() {{ case "$1" in *.part/{name}) echo > asked.txt; {answer};; esac; command md5sum "$@"; }}'
                stopped = run(copy, hook=(COPY, fault))
                assert copy.exists("asked.txt"), f"{name}: The copy did not ask for the md5 sum. {stopped.tail()}"
                try:
                    check_refused(copy, stopped, f"The workflow cannot compute the md5 sum of {RESULTS}/TEMPORARY/{name}.",
                                  "Check that the command md5sum works and run the workflow again.")
                except AssertionError as error:
                    raise AssertionError(f"{name}, {answer}: {error}") from None
                check_finished(copy, run(copy))
                marker = copy.read(f"{RESULTS}/copy_complete.txt")
                for path in (MD5_FILE, REPORT):
                    assert f"- md5 sum of {path}: {md5(copy.read(f'{RESULTS}/{path}'))}\n" in marker, marker


def test_a_lost_file_of_the_processing_folder_is_made_again():
    for name in [*NAMES, "cram_reference.tsv", BAM_RECORD]:
        with CramWorkflowCopy() as copy:
            prepare(copy)
            os.remove(copy.path(KEPT, name))
            again = run(copy, "--dry-run")
            assert again.jobs.get("check_cram") == 1, f"The checks do not run again without {name}. {again.tail()}"
            assert again.jobs.get("write_cram", 0) == (name in (CRAM, INDEX)), f"Without {name}: {again.jobs}"


def test_a_folder_in_the_place_of_a_file_stops_the_copy_until_it_is_moved_aside():
    for name in NAMES:
        with CramWorkflowCopy() as copy:
            prepare(copy)
            path = f"{RESULTS}/{name}"
            os.remove(copy.path(RESULTS, f"{TAG}_all.bw"))  # so the sample does not count as finished
            if copy.exists(path):
                os.remove(copy.path(path))
            copy.put(f"{path}/mine.txt", "keep\n")
            if name in (SAMPLES, MD5_FILE):
                os.remove(copy.path(RESULTS, CRAM))  # the start stops on a CRAM file without a list of samples
            stopped = run(copy)
            assert stopped.code == 1, stopped.tail()
            assert f"{path} in the results folder is not a regular file. Move {path} aside and run the workflow again." in error_text(stopped), stopped.tail()
            assert copy.snapshot(path)[f"{path}/mine.txt"][0] == b"keep\n" and len(copy.snapshot(path)) == 1, "The folder changed."
            assert len(copy.bam_files(TAG)) == 3 and not copy.exists(f"{RESULTS}/copy_complete.txt"), stopped.tail()
            assert copy.read(f"{RESULTS}/{TAG}_unique.bw") == "old\n", "A main result was replaced."
            copy.move_aside(path)
            check_finished(copy, run(copy))


def test_the_copy_does_not_write_through_links_in_the_results():
    for name in NAMES:
        with CramWorkflowCopy() as copy:
            prepare(copy)
            content = cram_files(TAG, "old")[name]  # the file at the other end of the link is the one of the earlier run
            copy.put("archive/file", content)
            os.remove(copy.path(RESULTS, f"{TAG}_all.bw"))  # so the sample does not count as finished
            path = copy.path(RESULTS, name)
            if os.path.lexists(path):
                os.remove(path)
            os.symlink(copy.path("archive/file"), path)
            before = os.stat(copy.path("archive/file")).st_mtime_ns
            check_finished(copy, run(copy))
            after = os.stat(copy.path("archive/file")).st_mtime_ns
            assert (copy.read("archive/file"), after) == (content, before), f"The copy wrote through the link {name}."
            assert not os.path.islink(path), f"{name} is still a link."


def test_the_copied_files_do_not_take_the_access_rights_of_the_processing_folder():
    with CramWorkflowCopy() as copy:
        prepare(copy, strand=True)
        for name in NAMES:
            os.chmod(copy.path(KEPT, name), 0o600)
        check_finished(copy, run(copy, strand=True))
        modes = {name: oct(os.stat(copy.path(RESULTS, name)).st_mode & 0o777) for name in (*NAMES, "copy_complete.txt")}
        assert len(set(modes.values())) == 1, f"The files have different access rights: {modes}"


PAIRED, PAIRED_2, NANOPORE = "STRAND_PAIRED_SENSE", "STRAND_PAIRED_ANTISENSE", "STRAND_NANOPORE_SENSE"
# {run tag: ({sample: run tag in the sheet}, kind of the count tables)}
GROUPS = {TAG: ({TAG: ""}, "single"), PAIRED: ({PAIRED: ""}, "paired"), NANOPORE: ({NANOPORE: ""}, "single"),
          "GROUP": ({PAIRED: "GROUP", PAIRED_2: "GROUP"}, "paired")}


def folders_to_move(run):
    """Return the folders that the last message asks to move aside"""
    found = re.findall(r"[Mm]ove the folders? (\S+?(?:(?:, | and )\S+?)*) aside(?:, for example to \S+,)? and run the workflow again", error_text(run).split("\n")[0])
    assert found, f"The message names no folder. {run.tail()}"
    return re.split(", | and ", found[-1])


def test_kept_processing_files_of_other_reads_than_the_sheet_lists_do_not_reach_the_results():
    for group, (sheet_tags, kind) in GROUPS.items():
        # The results hold the CRAM file of the reads in the sheet, or they are new. The target is asked for by name, or not.
        for finished, target in ((True, False), (True, True), (False, False)):
            with CramWorkflowCopy() as copy:
                members = list(sheet_tags)
                copy.keep_processing(group, members)
                copy.keep_cram(group, samples=members, reads="a")
                if finished:
                    copy.finish_with_cram(group, kind, samples=members, reads="b")
                    for name in ("copy_complete.txt", f"{group}_all.bw"):
                        os.remove(copy.path("results", group, name))
                settings = {"sheet": copy.write_sheet_of_other_reads(sheet_tags, "b"), "cleanup": True, "more_config": {"copy_bam": True}}
                before, bam_files = copy.snapshot("results"), copy.bam_files(group, *members)
                stopped = copy.snakemake(*([f"results/{group}/copy_complete.txt"] if target else []), **settings)
                case = f"{group}, results {finished}, target {target}"
                cram = f"processing/{group}/cram"
                assert stopped.code == 1, f"{case}: the copy did not stop. {stopped.tail()}"
                assert "check_cram" not in stopped.jobs, f"{case}: the checks ran again, so the copy was not tested. {stopped.tail()}"
                sentence = (f"ERROR: Cannot copy the CRAM file of {group}. {cram}/{group}.cram holds other reads of {', '.join(members)} than the sample "
                            f"sheet lists. The md5 sums of the reads in {cram}/{SAMPLES} and in the sample sheet differ. Use a new processing_dir, or move")
                assert sentence in error_text(stopped), f"{case}: the message does not say '{sentence}'. {stopped.tail()}"
                after = {path: value for path, value in copy.snapshot("results").items() if "/logs" not in path and value is not None}
                lost = (f"results/{group}/cram_check.tsv",)  # Snakemake removes it before the copy starts
                expected = {path: value for path, value in before.items() if value is not None and path not in lost}
                assert after == expected, f"{case}: the refused copy changed {sorted(set(after.items()) ^ set(expected.items()))}."
                assert copy.bam_files(group, *members) == bam_files, f"{case}: a BAM file is gone."
                folders = [f"processing/{name}" for name in dict.fromkeys([*members, f"merged/{group}", group])]
                assert folders_to_move(stopped) == folders, f"{case}: the message names {folders_to_move(stopped)}. Expected {folders}."
                again = copy.dry_run(processing="new_processing", **settings)
                assert again.jobs.get("merge_bams") == again.jobs.get("copy_results") == 1, f"{case}: {again.tail()}"
                for folder in folders:
                    copy.move_aside(folder)
                again = copy.dry_run(**settings)
                read_files = "copy_local_paired_files" if kind == "paired" else "copy_local_single_file"
                assert again.jobs.get(read_files) == len(members) and again.jobs.get("copy_results") == 1, f"{case}: {again.tail()}"


def test_without_md5_sums_in_the_sheet_the_copy_compares_the_kept_cram_file_with_the_one_in_the_results():
    members = [PAIRED, PAIRED_2]
    for reads in ("b", "a"):
        with CramWorkflowCopy() as copy:
            copy.keep_processing("GROUP", members)
            copy.keep_cram("GROUP", samples=members, reads="a")
            old = copy.finish_with_cram("GROUP", "paired", samples=members, reads=reads)
            os.remove(copy.path("results/GROUP/copy_complete.txt"))
            done = copy.snakemake(sheet=copy.write_sheet_of_other_reads({member: "GROUP" for member in members}, ""), cleanup=True)
            names = ["GROUP.cram", "GROUP.cram.crai", "GROUP.cram.md5", SAMPLES]
            if reads == "a":
                new = cram_files("GROUP", "new", members, "a")
                assert done.code == 0 and copy.result_files("GROUP", new) == new, done.tail()
                continue
            assert copy.result_files("GROUP", names) == {name: old[name] for name in names}, f"A CRAM file of other reads was replaced. {done.tail()}"
            message = (f"results/GROUP/GROUP.cram holds other reads of {', '.join(members)} than processing/GROUP/cram/{SAMPLES} lists. The md5 sums of the "
                       f"reads in results/GROUP/{SAMPLES} and in processing/GROUP/cram/{SAMPLES} differ. When the processing folder holds the wrong reads, "
                       "use a new processing_dir. Otherwise use a new results_dir, or move the folder results/GROUP aside, for example to results/GROUP.previous, and run the workflow again.")
            assert done.code == 1 and message in error_text(done), done.tail()
            assert len(copy.bam_files("GROUP", *members)) == 4, copy.bam_files("GROUP", *members)


def test_a_kept_list_of_samples_without_md5_sums_stops_the_copy_until_the_cram_folder_is_moved_aside():
    with CramWorkflowCopy() as copy:
        copy.keep_processing(TAG, [TAG])
        files = copy.keep_cram(TAG)
        text = f"{TAG}\t-\n"
        copy.put(f"processing/{TAG}/cram/{SAMPLES}", text)
        copy.put(f"processing/{TAG}/cram/{TAG}.cram.md5", files[f"{TAG}.cram.md5"].replace(md5(files[SAMPLES]), md5(text)))
        stopped = copy.snakemake(selected=TAG, cleanup=True)
        message = (f"processing/{TAG}/cram/{SAMPLES} has no md5 sum of the reads of {TAG}, so the workflow cannot tell which reads "
                   f"processing/{TAG}/cram/{TAG}.cram holds. Move the folder processing/{TAG}/cram aside and run the workflow again.")
        assert stopped.code == 1 and message in error_text(stopped), stopped.tail()
        assert len(copy.bam_files(TAG)) == 3 and not copy.exists(f"results/{TAG}/{TAG}.cram"), stopped.tail()
        copy.move_aside(f"processing/{TAG}/cram")
        again = copy.dry_run(selected=TAG, cleanup=True)
        assert again.jobs.get("check_cram") == 1 and "align_single_end" not in again.jobs, again.tail()


def test_a_kept_cram_file_of_other_samples_than_the_sheet_lists_does_not_reach_the_results():
    for held, listed in (([PAIRED, PAIRED_2], [PAIRED]), ([PAIRED], [PAIRED, PAIRED_2])):
        with CramWorkflowCopy() as copy:
            copy.keep_processing("GROUP", [PAIRED, PAIRED_2], merged=listed)
            copy.keep_cram("GROUP", samples=held)
            settings = {"sheet": copy.write_sheet({sample: "GROUP" for sample in listed}), "cleanup": True}
            stopped = copy.snakemake(**settings)
            sentence = f"processing/GROUP/cram/GROUP.cram holds the samples {', '.join(held)}. The sample sheet lists {', '.join(listed)}."
            assert stopped.code == 1 and sentence in error_text(stopped), stopped.tail()
            assert not copy.exists("results/GROUP/GROUP.cram") and len(copy.bam_files("GROUP", PAIRED, PAIRED_2)) == 4, stopped.tail()
            assert folders_to_move(stopped) == ["processing/merged/GROUP", "processing/GROUP"], stopped.tail()
            for folder in folders_to_move(stopped):
                copy.move_aside(folder)
            again = copy.dry_run(**settings)
            assert again.jobs.get("merge_bams") == again.jobs.get("copy_results") == 1, again.tail()


def test_a_cram_file_of_other_reads_or_samples_that_arrives_in_the_results_during_the_run_is_not_replaced():
    members = [PAIRED, PAIRED_2]
    # {case: (samples, reads) of the CRAM file that arrives}
    arrivals = {"more samples": ([*members, "STRAND_SINGLE_SENSE"], None), "other reads": (members, "b")}
    for case, (samples, reads) in arrivals.items():
        # The files arrive when the copy starts, or after it replaced the first main results.
        for when in ("start", "late"):
            for copy_bam in (True, False):
                with CramWorkflowCopy() as copy:
                    copy.keep_processing("GROUP", members)
                    copy.keep_cram("GROUP", samples=members)
                    copy.finish_with_cram("GROUP", "paired", results="arriving", samples=samples, reads=reads)
                    copy.put("arriving/GROUP/GROUP.picard.bam", "the BAM file of the other run\n")
                    arrive = "mkdir -p results; cp -Rp arriving/GROUP results/; echo > arrived.txt"
                    hook = arrive if when == "start" else f'cp() {{ command cp "$@"; if [[ "$1" == */GROUP_unique.bw ]]; then {arrive.replace("cp ", "command cp ")}; fi; }}'
                    settings = {"sheet": copy.write_sheet({sample: "GROUP" for sample in members}), "cleanup": True, "more_config": {"copy_bam": copy_bam}}
                    stopped = copy.snakemake(hook=(COPY, hook), **settings)
                    label = f"{case}, {when}, copy_bam {copy_bam}"
                    assert copy.exists("arrived.txt"), f"{label}: nothing arrived. {stopped.tail()}"
                    old = cram_files("GROUP", "old", samples, reads)
                    kept = copy.result_files("GROUP", old)
                    # Snakemake removes the declared outputs of a job that fails. The report is one of them.
                    changed = [name for name in old if kept[name] != old[name] and name != "cram_check.tsv"]
                    assert not changed and kept["cram_check.tsv"] in (None, old["cram_check.tsv"]), f"{label}: the copy changed {changed}. {stopped.tail()}"
                    assert copy.read("results/GROUP/GROUP.picard.bam") == "the BAM file of the other run\n", f"{label}: the BAM file was replaced."
                    assert len(copy.bam_files("GROUP", *members)) == 4, f"{label}: {copy.bam_files('GROUP', *members)}"
                    text = error_text(stopped).split("\n")[0]  # Snakemake prints the commands below the message
                    sentence = "holds the samples" if reads is None else f"holds other reads of {', '.join(members)} than"
                    assert stopped.code == 1 and f"results/GROUP/GROUP.cram {sentence}" in text, f"{label}: {stopped.tail()}"
                    assert ("No new result was copied." in text) == (when == "start"), f"{label}: {stopped.tail()}"
                    assert ("The other results of this run are already in results/GROUP." in text) == (when == "late"), f"{label}: {stopped.tail()}"
                    check_no_temporary_files(copy)
                    assert "Use a new results_dir, or move the folder results/GROUP aside, for example to results/GROUP.previous, and run the workflow again." in text, f"{label}: {stopped.tail()}"
                    copy.move_aside("results/GROUP")
                    again = copy.snakemake(**settings)
                    new = cram_files("GROUP", "new", members)
                    assert again.code == 0 and copy.result_files("GROUP", new) == new, f"{label}: {again.tail()}"


def test_a_cram_file_of_the_same_samples_and_reads_is_replaced():
    for group, (sheet_tags, kind) in GROUPS.items():
        # With another order of the samples in the sheet the reads are the same.
        for order in (1, -1):
            with CramWorkflowCopy() as copy:
                members = list(sheet_tags)[::order]
                copy.finish_with_cram(group, kind, samples=list(sheet_tags))
                os.remove(copy.path("results", group, "copy_complete.txt"))
                copy.keep_processing(group, members)
                copy.keep_cram(group, samples=members)
                finished = copy.snakemake(sheet=copy.write_sheet({member: sheet_tags[member] for member in members}), cleanup=True)
                new = cram_files(group, "new", members)
                assert finished.code == 0 and copy.result_files(group, new) == new, f"{group}: {finished.tail()}"
                assert not copy.bam_files(group, *members), group


def test_two_runs_that_copy_one_run_tag_at_the_same_time_do_not_exchange_their_files():
    names = [CRAM, INDEX, SAMPLES, MD5_FILE]
    # {case: (md5 sums in the two sheets, md5 sums of the reads of the two runs, where the second run waits)}
    before_the_list = 'trap \'if [[ "$BASH_COMMAND" == source_file=* && "$name" == cram_samples.txt ]]; then wait_here; fi\' DEBUG'
    before_the_qc = 'cp() { if [[ "$1" == -R ]]; then wait_here; fi; command cp "$@"; }'
    cases = {
        "other reads, no md5 sums in the sheet": (("", "b"), ("a", "b"), before_the_qc),
        "other reads, md5 sums in both sheets": (("a", "b"), ("a", "b"), before_the_list),
        "the same reads": (("a", "a"), ("a", "a"), before_the_qc),
    }
    for case, (sheets, reads, place) in cases.items():
        for copy_bam in (False, True):
            with CramWorkflowCopy() as first, CramWorkflowCopy() as second, ThreadPoolExecutor(2) as pool:
                shared, label = first.path("results"), f"{case}, copy_bam {copy_bam}"
                copies, files, runs = {"first": first, "second": second}, {}, {}
                for (writer, copy), sheet, kept in zip(copies.items(), sheets, reads):
                    copy.keep_processing(TAG, [TAG])
                    write_with_the_old_time(copy.path(BAM), f"the BAM file of the {writer} run\n")
                    files[writer] = copy.keep_cram(TAG, writer, reads=kept)
                    go, waiting = first.path(f"{writer}.go"), first.path(f"{writer}.waiting")
                    wait = f'wait_here() {{ if [[ ! -e {waiting} ]]; then echo > {waiting}; until [[ -e {go} ]]; do sleep 0.05; done; fi; }}\n'
                    copy.settings = {"sheet": copy.write_sheet_of_other_reads({TAG: ""}, sheet), "results": shared, "cleanup": True,
                                     "more_config": {"copy_bam": copy_bam}, "hook": (COPY, wait + (place if writer == "second" else before_the_qc))}
                try:
                    for writer, copy in copies.items():
                        runs[writer] = pool.submit(copy.snakemake, **copy.settings)
                        while not os.path.exists(first.path(f"{writer}.waiting")):
                            assert not runs[writer].done(), f"{label}: the {writer} run did not reach its copy. {runs[writer].result().tail()}"
                            time.sleep(0.05)
                    for writer, copy in copies.items():
                        open(first.path(f"{writer}.go"), "w").close()
                        done, found = runs[writer].result(), first.result_files(TAG, names)
                        own = {name: files[writer][name] for name in names}
                        assert found == own or len(copy.bam_files(TAG)) == 3, f"{label}: the {writer} run removed its BAM files, and the results hold other files. {done.tail()}"
                        if copy_bam and not copy.bam_files(TAG):
                            assert first.read(f"{RESULTS}/{TAG}.picard.bam") == f"the BAM file of the {writer} run\n", f"{label}: the results hold the other BAM file."
                        # The second run meets a finished CRAM file of the first one. It replaces the file only when the reads are the same.
                        if writer == "first" or reads[0] == reads[1]:
                            assert done.code == 0 and found == own, f"{label}: the {writer} run did not finish. {done.tail()}"
                        else:
                            assert done.code == 1 and found == {name: files["first"][name] for name in names}, f"{label}: {done.tail()}"
                            assert "holds other reads of" in error_text(done), f"{label}: {done.tail()}"
                finally:
                    for writer in copies:
                        open(first.path(f"{writer}.go"), "w").close()
                check_no_temporary_files(first)


def test_files_of_another_run_that_replace_the_copied_ones_keep_the_bam_files():
    bam = f"{TAG}.picard.bam"
    tool = "md5sum" if shutil.which("md5sum") else "md5"
    after_the_renames = f'mv() {{ command mv "$@"; if [[ "$*" == */{REPORT} ]]; then change; fi; }}'
    # The other run gives its files their names while this one reads the CRAM file, or the BAM file, at the end.
    def after_the_sum_of(path):
        return f'{tool}() {{ command {tool} "$@"; if [[ -e {RESULTS}/{REPORT} && "$*" == *{path} ]]; then change; fi; }}'

    # {case: (commands that change the results, copy_bam, cleanup, moment, file that the message names)}
    cases = {f"{name} is replaced": (f"echo other > {RESULTS}/{name}", False, True, after_the_renames, name) for name in NAMES}
    cases.update({f"{name} is gone": (f"rm -f {RESULTS}/{name}", False, True, after_the_renames, name) for name in NAMES})
    cases.update({f"{name} is replaced": (f"echo other > {RESULTS}/{name}", True, True, after_the_renames, name) for name in (bam, f"{bam}.bai")})
    all_files = f"cp -p arriving/{TAG}/* {RESULTS}/"
    cases.update({"without a cleanup": (all_files, False, False, after_the_renames, CRAM),
                  "all files while the CRAM file is read": (all_files, False, True, after_the_sum_of(f"{RESULTS}/{CRAM}"), None),
                  "all files while the BAM file is read": (all_files, False, True, after_the_sum_of(BAM), None),
                  "all files while the copy of the BAM file is read": (all_files, True, True, after_the_sum_of(f"{RESULTS}/{bam}"), CRAM)})
    for case, (change, copy_bam, cleanup, moment, named) in cases.items():
        with CramWorkflowCopy() as copy:
            prepare(copy)
            copy.finish_with_cram(TAG, text="other", results="arriving")
            settings = {"more_config": {"copy_bam": copy_bam}}
            hook = f"change() {{ if [[ ! -e changed.txt ]]; then echo > changed.txt; {change}; fi; }}\n{moment}"
            stopped = copy.snakemake(selected=TAG, cleanup=cleanup, hook=(COPY, hook), **settings)
            assert copy.exists("changed.txt"), f"{case}: nothing changed. {stopped.tail()}"
            assert len(copy.bam_files(TAG)) == 3, f"{case}: the BAM files are gone. {stopped.tail()}"
            text = error_text(stopped).split("\n")[0]
            assert stopped.code == 1 and text.startswith(f"ERROR: The copy of {TAG} stopped after the results got their names. {RESULTS}/{named or ''}"), f"{case}: {stopped.tail()}"
            for sentence in (" is not the file that this run copied, or it is gone. Another run can have written the same results. No file of the processing folder was removed. ",
                             f" Let one run at a time write the results of {TAG}. Use a new results_dir, or, when no other run uses it, move the folder {RESULTS} aside, for example to {RESULTS}.previous, and run the workflow again."):
                assert sentence in text, f"{case}: the message does not say '{sentence}'. {stopped.tail()}"
            for name in (REPORT, "copy_complete.txt"):
                assert not copy.exists(f"{RESULTS}/{name}"), f"{case}: {name} is there, so the next run skips the sample."
            check_no_temporary_files(copy)
            # The two ways out
            again = copy.dry_run(selected=TAG, results="new_results", cleanup=True, **settings)
            assert again.code == 0 and again.jobs.get("copy_results") == 1, f"{case}: {again.tail()}"
            copy.move_aside(RESULTS)
            check_finished(copy, run(copy, **settings))


def test_an_md5_sum_that_cannot_be_computed_after_the_renames_keeps_the_bam_files():
    tool = "md5sum" if shutil.which("md5sum") else "md5"
    with CramWorkflowCopy() as copy:
        prepare(copy)
        fail = f'{tool}() {{ if [[ "$*" == *{RESULTS}/{CRAM} ]]; then return 1; fi; command {tool} "$@"; }}'
        stopped = run(copy, hook=(COPY, fail))
        message = (f"ERROR: The copy of {TAG} stopped after the results got their names. The workflow cannot compute the md5 sum of {RESULTS}/{CRAM}. No file of "
                   "the processing folder was removed. Check that the command md5sum works and run the workflow again.")
        assert stopped.code == 1 and stopped.says(message) and len(copy.bam_files(TAG)) == 3, stopped.tail()
        check_finished(copy, run(copy))


def test_the_temporary_files_of_a_killed_copy_are_removed_and_those_of_a_copy_that_can_still_run_are_not():
    def stages(copy):
        return sorted(name for name in os.listdir(copy.path(RESULTS)) if name.endswith(".part"))

    sleeper = subprocess.Popen(["sleep", "300"])
    try:
        for name in (SAMPLES, CRAM):
            with CramWorkflowCopy() as copy:
                prepare(copy)
                kill = f'mv() {{ if [[ "$2" == */{name} ]]; then kill -9 $PPID $$; fi; command mv "$@"; }}'
                run(copy, hook=(COPY, kill))
                run(copy, "--unlock")
                killed = stages(copy)
                assert len(killed) == 1 and CRAM in os.listdir(copy.path(RESULTS, killed[0])), f"The killed copy left {killed}."
                process, number, host = TEMPORARY.fullmatch(killed[0]).groups()
                # A copy that runs, copies on another computer, and files that no copy of a CRAM file wrote
                others = [f"cram_copy.{sleeper.pid}.{number}.{host}.part", f"cram_copy.{process}.{number}.other-host.part"]
                mine = [f"cram_copy.{number}.part", f"cram_copy.{process}.{number}.{host}.part.old", "notes.part"]
                for folder in others + mine:
                    copy.put(f"{RESULTS}/{folder}/{CRAM}", "keep\n")
                # A link with the name of a killed copy, a file with such a name, and the temporary names of other programs
                copy.put("archive/keep.txt", "keep\n")
                link = f"cram_copy.{process}.{'0' * 12}.{host}.part"
                os.symlink(copy.path("archive"), copy.path(RESULTS, link))
                copy.put(f"{RESULTS}/{CRAM}.part", "keep\n")
                finished = run(copy)
                assert finished.code == 0 and copy.result_files(TAG, NAMES) == cram_files(TAG, "new") and not copy.bam_files(TAG), finished.tail()
                assert not copy.exists(f"{RESULTS}/{killed[0]}"), f"The files of the killed copy are still there. {finished.tail()}"
                for folder in others + mine:
                    assert copy.read(f"{RESULTS}/{folder}/{CRAM}") == "keep\n", f"{folder} is gone."
                assert copy.read("archive/keep.txt") == copy.read(f"{RESULTS}/{CRAM}.part") == "keep\n" and copy.exists(f"{RESULTS}/{link}")
                for folder, pid, where in ((others[0], sleeper.pid, host), (others[1], process, "other-host")):
                    message = (f"Note: {RESULTS}/{folder} holds the temporary files of another copy of {TAG}, process {pid} on {where}. "
                               "Remove this folder when that process has ended.")
                    assert finished.says(message) and message in copy.read(f"{RESULTS}/logs/copy_results.log"), f"The run does not say '{message}'. {finished.tail()}"
                assert finished.text.count("holds the temporary files of another copy") == 2, finished.tail()
    finally:
        sleeper.kill()
        sleeper.wait()


FASTA = "tests/test_strand/genome/strand_genome.fa"


def prepare_two_sequences(copy):
    """Prepare a copy whose FASTA file has a second sequence. Return the text of that file."""
    with open(copy.path(FASTA), "a") as out:
        out.write(">second_sequence\nGGCCTTAAGG\nCCAATT\n")
    os.utime(copy.path(FASTA), (copy.start, copy.start))
    prepare(copy)
    return copy.read(FASTA)


def replace_fasta(copy, text, when=0):
    """Replace the FASTA file of the user. when is its time in seconds after the time of the staged copy."""
    path = copy.path(FASTA)
    with open(path, "w", newline="") as out:
        out.write(text)
    os.utime(copy.path("processing/reference/strand_genome.fa"), (copy.start - 10, copy.start - 10))
    os.utime(path, (copy.start - 10 + when, copy.start - 10 + when))


def other_sequences(text):
    """Return FASTA files with other sequences than the given one: {what differs: text}"""
    first, second = (">" + record for record in text.split(">")[1:3])
    header, bases = first.split("\n", 1)
    rest = text[len(first):]
    return {
        "one base": header + "\n" + ("C" if bases[0].upper() == "A" else "A") + bases[1:] + rest,
        "one base more": header + "\nA" + bases + rest,
        "one name": ">other_name\n" + bases + rest,
        "a sequence is missing": text[len(first):],
        "a sequence was added": text.rstrip("\n") + "\n>added\nACGT\n",
        "the order": second + first + text[len(first) + len(second):],
        "no sequence": "\n",
    }


CASES = list(other_sequences(">a\nAC\n>b\nGT\n"))


def test_another_fasta_file_stops_the_copy_and_keeps_the_bam_files():
    # A FASTA file that is newer than the staged copy replaces that copy at the start.
    for when in (0, 5):
        for case in CASES:
            with CramWorkflowCopy() as copy:
                text = prepare_two_sequences(copy)
                replace_fasta(copy, other_sequences(text)[case], when)
                stopped = run(copy)
                assert "check_cram" not in stopped.jobs, f"{case}: the checks ran again, so the copy was not tested. {stopped.tail()}"
                check_refused(copy, stopped, f"{copy.path(FASTA)} does not hold the sequences that the CRAM file was checked against.",
                              "Set reference_fasta to the FASTA file of the kept files", "or use a new processing_dir",
                              "and run the workflow again.")


def test_the_two_ways_out_after_another_fasta_file_let_the_run_go_on():
    with CramWorkflowCopy() as copy:
        text = prepare_two_sequences(copy)
        replace_fasta(copy, other_sequences(text)["one base"])
        assert run(copy).code == 1
        again = copy.dry_run(selected=TAG, processing="new_processing")
        assert all(again.jobs.get(rule) == 1 for rule in ("align_single_end", "write_cram", "copy_results")), again.tail()
        replace_fasta(copy, text)
        check_finished(copy, run(copy))


def test_a_fasta_file_with_the_same_sequences_in_another_layout_is_accepted():
    def layouts(text):
        records = [record.split("\n", 1) for record in text.split(">")[1:]]
        joined = [(name, "".join(bases.split())) for name, bases in records]
        return {
            "one line for each sequence": "".join(f">{name}\n{bases}\n" for name, bases in joined),
            "lower case": "".join(f">{name}\n{bases.lower()}\n" for name, bases in joined),
            "a description after the name": "".join(f">{name.split()[0]} new description\n{bases}" for name, bases in records),
            "line ends of Windows": text.replace("\n", "\r\n"),
            "no line end after the last line": text.rstrip("\n"),
        }

    for case in layouts(">a\nAC\n"):
        with CramWorkflowCopy() as copy:
            text = prepare_two_sequences(copy)
            replace_fasta(copy, layouts(text)[case])
            finished = run(copy)
            try:
                check_finished(copy, finished)
            except AssertionError as error:
                raise AssertionError(f"{case}: {error}") from None


def test_an_empty_record_of_the_checked_sequences_stops_the_copy():
    for fasta in ("the FASTA file of the kept files", "a FASTA file without a sequence"):
        with CramWorkflowCopy() as copy:
            prepare_two_sequences(copy)
            if fasta == "a FASTA file without a sequence":
                replace_fasta(copy, "\n")
            change_after_the_checks(copy, "cram_reference.tsv", "")
            try:
                check_refused_until_the_folder_is_moved(copy, f"{KEPT}/cram_reference.tsv names no sequence.")
            except AssertionError as error:
                raise AssertionError(f"{fasta}: {error}") from None


def test_a_copy_that_cannot_be_written_keeps_the_text_of_the_shell_in_the_log_and_is_not_read_again():
    for name in (*NAMES, f"{TAG}.picard.bam", f"{TAG}.picard.bam.bai"):
        with CramWorkflowCopy() as copy:
            prepare(copy)
            # Another file appears at the temporary name just before the copy writes it.
            fault = (f'trap \'if [[ "$BASH_COMMAND" == cat*source_file* && "$part" == */{name} && ! -e "$part" ]]; then echo other > "$part"; fi\' DEBUG\n'
                     'for program in md5sum cmp; do eval "$program() { echo \\"\\$*\\" >> asked.txt; command $program \\"\\$@\\"; }"; done')
            stopped = run(copy, hook=(COPY, fault), more_config={"copy_bam": True})
            assert stopped.code == 1 and f"The copy {RESULTS}/TEMPORARY/{name} differs from" in TEMPORARY.sub("TEMPORARY", stopped.text), stopped.tail()
            assert "cannot overwrite existing file" not in stopped.text, f"{name}: the text of the shell reaches the user. {stopped.tail()}"
            assert "cannot overwrite existing file" in copy.read(f"{RESULTS}/logs/copy_results.log"), f"{name}: the log does not hold the text of the shell."
            asked = copy.read("asked.txt") if copy.exists("asked.txt") else ""
            assert f".part/{name}\n" not in asked, f"{name}: the copy was read although it was not written. {asked}"


def rewrap(text, width):
    """Return the same sequences with another number of bases on each line"""
    records = [record.split("\n", 1) for record in text.split(">")[1:]]
    joined = [(name, "".join(bases.split())) for name, bases in records]
    return "".join(f">{name}\n" + "".join(f"{bases[start:start + width]}\n" for start in range(0, len(bases), width)) for name, bases in joined)


def test_an_index_of_the_fasta_file_that_does_not_fit_stops_the_copy_until_it_is_removed():
    # {case: (line length of the FASTA file, function that gives the index from the text before and after)}
    cases = {
        "the index of the old line length": (50, lambda old, new: index_of(old)),
        "an empty index": (None, lambda old, new: ""),
        "an index without the last sequence": (None, lambda old, new: index_of(new).splitlines(True)[0]),
        "an index with one more sequence": (None, lambda old, new: index_of(new) + "more\t4\t99999\t4\t5\n"),
        "a text that is no index": (None, lambda old, new: "text\n"),
        "a folder": (None, None), "a link to a missing file": (None, None),
    }
    for case, (width, index) in cases.items():
        with CramWorkflowCopy() as copy:
            text = prepare_two_sequences(copy)
            new = rewrap(text, width) if width else text
            replace_fasta(copy, new)
            if case == "a folder":
                os.mkdir(copy.path(f"{FASTA}.fai"))
            elif index is None:
                os.symlink("missing", copy.path(f"{FASTA}.fai"))
            else:
                copy.put(f"{FASTA}.fai", index(text, new))
            stopped = run(copy)
            path = os.path.realpath(copy.path(FASTA))
            try:
                check_refused(copy, stopped, f"{path}.fai is not the index of {path}, so samtools would read other bases or none.",
                              f"Remove {path}.fai and run the workflow again.")
                copy.move_aside(f"{FASTA}.fai")
                check_finished(copy, run(copy))
            except AssertionError as error:
                raise AssertionError(f"{case}: {error}") from None


def test_the_index_that_follows_from_the_fasta_file_is_accepted():
    for width in (None, 50):
        with CramWorkflowCopy() as copy:
            text = prepare_two_sequences(copy)
            new = rewrap(text, width) if width else text
            replace_fasta(copy, new)
            copy.put(f"{FASTA}.fai", index_of(new))
            check_finished(copy, run(copy))


def test_the_copy_makes_a_missing_index_of_the_fasta_file_or_stops():
    with CramWorkflowCopy() as copy:
        text = prepare_two_sequences(copy)
        finished = run(copy)
        check_finished(copy, finished)
        assert "write_cram" not in finished.jobs, f"The CRAM file was written again, so the copy was not tested. {finished.tail()}"
        assert copy.exists(f"{FASTA}.fai") and copy.read(f"{FASTA}.fai") == index_of(text), f"The CRAM file is the only alignment, and the index is missing. {finished.tail()}"
    # In a folder without write access samtools cannot make the index later.
    with CramWorkflowCopy() as copy:
        text = prepare_two_sequences(copy)
        copy.put("refs/strand_genome.fa", text)
        fasta = copy.path("refs/strand_genome.fa")
        os.utime(fasta, (copy.start, copy.start))
        settings = {"more_config": {"reference_fasta": fasta}}
        # The start stops when the folder has no write access then. Here the folder loses it before the copy.
        settings["hook"] = (COPY, f"chmod 555 {shlex.quote(copy.path('refs'))}")
        try:
            stopped = run(copy, **settings)
            if os.access(copy.path("refs"), os.W_OK):  # root can write to every folder
                check_finished(copy, stopped)
                return
            check_refused(copy, stopped, f"ERROR: Cannot copy the CRAM file of {TAG}. samtools needs the index {fasta}.fai. The file is missing, and the workflow cannot write it: "
                          f"Permission denied. Make the index once with the command samtools faidx {fasta}, as a user who can write to that folder. Or copy the FASTA file to a "
                          "folder that you can write to and set reference_fasta to the copy and run the workflow again.")
            # The first way out. The folder then holds a fitting index and stays without write access.
            os.chmod(copy.path("refs"), 0o755)
            copy.put("refs/strand_genome.fa.fai", index_of(text))
            os.chmod(copy.path("refs"), 0o555)
            with copy.duplicate() as other:
                try:
                    check_finished(other, run(other, more_config={"reference_fasta": other.path("refs/strand_genome.fa")}))
                finally:
                    os.chmod(other.path("refs"), 0o755)
            # The second way out
            os.chmod(copy.path("refs"), 0o755)
            os.remove(copy.path("refs/strand_genome.fa.fai"))
            os.chmod(copy.path("refs"), 0o555)
            shutil.copytree(copy.path("refs"), copy.path("own"))
            os.chmod(copy.path("own"), 0o755)
            check_finished(copy, run(copy, more_config={"reference_fasta": copy.path("own/strand_genome.fa")}))
        finally:
            os.chmod(copy.path("refs"), 0o755)


def test_the_copy_reads_the_fasta_file_once():
    with CramWorkflowCopy() as copy:
        prepare_two_sequences(copy)
        program = ("import builtins, sys; sys.path.insert(0, 'rules'); import cram_results; opened, real = [], open\n"
                   "builtins.open = lambda path, *rest, **more: (opened.append(str(path)), real(path, *rest, **more))[1]\n"
                   f"print(cram_results.find_reference_problem('{KEPT}', '{FASTA}'), opened.count('{FASTA}'))")
        done = subprocess.run([sys.executable, "-B", "-c", program], cwd=copy.folder, text=True, capture_output=True)
        assert done.stdout == "(None, None) 1\n" and copy.exists(f"{FASTA}.fai"), done.stdout + done.stderr


def test_a_missing_index_in_a_folder_without_write_access_gives_a_message_with_two_remedies():
    def prepare_index(copy, fasta):
        return subprocess.run([sys.executable, "rules/cram_results.py", "index", TAG, fasta], cwd=copy.folder, text=True, capture_output=True)

    with CramWorkflowCopy() as copy:
        fasta = copy.path("my refs/genome.fa")
        copy.put("my refs/genome.fa", copy.read(FASTA))
        os.chmod(copy.path("my refs"), 0o555)
        try:
            done = prepare_index(copy, fasta)
            if os.geteuid() == 0:  # root can write to every folder
                assert done.returncode == 0 and copy.exists("my refs/genome.fa.fai"), done.stdout + done.stderr
                return
            message = (f"ERROR: Cannot write the CRAM file of {TAG}. samtools needs the index {fasta}.fai. The file is missing, and the workflow cannot write "
                       f"it: Permission denied. Make the index once with the command samtools faidx '{fasta}', as a user who can write to that folder. Or copy "
                       "the FASTA file to a folder that you can write to and set reference_fasta to the copy and run the workflow again. The BAM file was not removed.\n")
            assert done.returncode == 1 and done.stdout == message, done.stdout + done.stderr
        finally:
            os.chmod(copy.path("my refs"), 0o755)
        # The second way out, which leaves the index that the first way out makes
        copy.put("own/genome.fa", copy.read(FASTA))
        assert prepare_index(copy, copy.path("own/genome.fa")).returncode == 0
        shutil.copy2(copy.path("own/genome.fa.fai"), f"{fasta}.fai")
        os.chmod(copy.path("my refs"), 0o555)
        try:
            assert prepare_index(copy, fasta).returncode == 0, "A fitting index in a folder without write access was refused."
        finally:
            os.chmod(copy.path("my refs"), 0o755)


def test_a_sequence_without_bases_in_the_fasta_file_does_not_stop_the_copy():
    # {case: the FASTA file from the text of the first one}. The CRAM file was checked against the file of the first case.
    def layouts(text):
        first, second = text.split(">")[1:3]
        return {"in the middle": f">{first}>empty\n>{second}", "no empty sequence": text, "another empty sequence": f">other_empty\n>{first}>{second}"}

    # The list of an earlier check can name the empty sequence with the length 0.
    for listed in (False, True):
        for case in layouts(">a\nAC\n>b\nGT\n"):
            with CramWorkflowCopy() as copy:
                text = prepare_two_sequences(copy)
                if listed:
                    lines = copy.read(f"{KEPT}/cram_reference.tsv").splitlines(True)
                    change_after_the_checks(copy, "cram_reference.tsv", "".join([lines[0], f"empty\t0\t{md5('')}\n", *lines[1:]]))
                replace_fasta(copy, layouts(text)[case])
                finished = run(copy)
                try:
                    check_finished(copy, finished)
                except AssertionError as error:
                    raise AssertionError(f"{case}, listed {listed}: {error}") from None
                assert "empty" not in copy.read(f"{FASTA}.fai"), f"{case}: samtools faidx leaves the empty sequence out of the index."


def test_other_sequences_next_to_a_sequence_without_bases_stop_the_copy():
    for case in CASES:
        with CramWorkflowCopy() as copy:
            text = prepare_two_sequences(copy)
            replace_fasta(copy, ">empty\n" + other_sequences(text)[case])
            check_refused(copy, run(copy), f"{copy.path(FASTA)} does not hold the sequences that the CRAM file was checked against.")


def test_a_fasta_file_that_ends_with_a_sequence_without_bases_stops_the_copy_until_its_line_is_removed():
    with CramWorkflowCopy() as copy:
        text = prepare_two_sequences(copy)
        replace_fasta(copy, text + ">empty with a description\n")
        path = os.path.realpath(copy.path(FASTA))
        check_refused(copy, run(copy), f"samtools cannot make an index of {path}, because the last sequence, empty, has no bases.",
                      f"Remove the line of this sequence from {path} and run the workflow again.")
        replace_fasta(copy, text)
        check_finished(copy, run(copy))


def test_a_fasta_file_that_samtools_cannot_index_stops_the_copy_until_its_lines_have_one_length():
    with CramWorkflowCopy() as copy:
        text = prepare_two_sequences(copy)
        header, first, rest = text.split("\n", 2)
        replace_fasta(copy, f"{header}\n{first[:7]}\n{first[7:]}\n{rest}")
        path = os.path.realpath(copy.path(FASTA))
        check_refused(copy, run(copy), f"samtools cannot make an index of {path}. The lines of each sequence must have one length.",
                      f"Write {path} with lines of one length and run the workflow again.")
        replace_fasta(copy, rewrap(text, 60))
        check_finished(copy, run(copy))


if __name__ == "__main__":
    run_tests(globals(), "copy of the CRAM files")
