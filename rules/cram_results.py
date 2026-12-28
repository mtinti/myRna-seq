"""Read the report, the md5 file and the sample marker of a CRAM file.

The start of the workflow uses these functions for the results of an earlier run. copy_results runs
this file as a script before it replaces any result. The script ends with exit code 1 when the files in
the CRAM folder do not belong to one CRAM file that passed its checks, when samtools cannot read the CRAM
file with the FASTA file of the user, or when the BAM file is not the one that was checked:

    python cram_results.py <CRAM folder> <run tag> <FASTA file> <BAM file> <last sentences of the message>

copy_results also runs it to compare the samples and reads of the CRAM file that it copied to a temporary folder with
those of the sample sheet and of a CRAM file in the results. It ends with exit code 1 when they differ:

    python cram_results.py compare <CRAM folder> <run tag> <results folder of the run tag> <copied list> <last sentences of the message> <line>...

Each line is one line of the list of samples, as it follows from the sample sheet.

Before that, copy_results runs it to make the temporary folder in the results folder. It removes the temporary folders of
copies that were killed, and prints the path of the new folder:

    python cram_results.py folder <results folder of the run tag> <run tag> <process id of the copy> <log> <last sentences of the message>

The rule write_cram runs it before samtools reads the FASTA file. It tests the index <FASTA file>.fai, and writes it
when there is none, as the copy does. It ends with exit code 1 when the index does not fit or cannot be written:

    python cram_results.py index <run tag> <FASTA file>
"""
import hashlib
import os
import re
import shlex
import shutil
import socket
import sys
import uuid

# The checks of cram_check.sh, in the order of its report
CHECKS = ("file_end", "index", "read_count", "read_content", "reference", "alignments")

# cram_check.sh writes one line for each sample whose reads the CRAM file holds: the name and, after tabs, the md5
# sum that it computed of each read file. The md5 file of the CRAM file holds the md5 sum of this list. An earlier
# version wrote the sums of the sample sheet, and NO_SUM for a sum that the sheet did not give.
SAMPLES_FILE = "cram_samples.txt"
NO_SUM = "-"

# cram_check.sh writes the md5 sums of the BAM file and of the CRAM file that it compared.
BAM_MD5_FILE = "checked_bam.md5"


def file_md5(path):
    """Return the md5 sum of a file"""
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def find_report_problem(path):
    """Return one sentence when a report does not say pass once for each of the six checks, otherwise None"""
    with open(path, encoding="utf-8", errors="replace") as handle:
        header, *rows = [line.rstrip("\n").split("\t") for line in handle] or [[]]
    results = [(row[0], row[1] if len(row) > 1 else "") for row in rows]
    wrong = [check for check in CHECKS if [result for name, result in results if name == check] != ["pass"]]
    wrong += [name for name, _result in results if name not in CHECKS]
    if header[:2] != ["check", "result"]:
        wrong = ["no header line"]
    if wrong:
        return f"{path} does not say pass once for each of the six checks ({', '.join(wrong)})."
    return None


def read_md5_file(path):
    """Return {file name: md5 sum} of a file in the format of md5sum, or an empty dictionary when a line does not fit"""
    sums = {}
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            value, separator, name = line.rstrip("\n").partition("  ")
            if not separator or len(value) != 32 or set(value) - set("0123456789abcdef") or name in sums:
                return {}
            sums[name] = value
    return sums


def get_cram_names(run_tag):
    """Return the names of the CRAM file, its index, its md5 file and the report of its checks"""
    return [f"{run_tag}.cram", f"{run_tag}.cram.crai", f"{run_tag}.cram.md5", "cram_check.tsv"]


def parse_samples(text):
    """Return {name: [md5 sums of the reads]} from the text of a list of samples"""
    rows = [line.split("\t") for line in text.split("\n") if line]
    return {name: sums for name, *sums in rows}


def read_cram_samples(folder, run_tag):
    """Return (samples, problem) for the CRAM file of a results folder.

    samples is {name: [md5 sums of the reads]}. It is None when the list is missing, or is not the list that
    the md5 file of the CRAM file records. problem then is the reason. The same bytes are tested and read.
    """
    path, md5_file = os.path.join(folder, SAMPLES_FILE), os.path.join(folder, f"{run_tag}.cram.md5")
    try:
        with open(path, "rb") as handle:
            content = handle.read()
    except OSError:
        content = b""
    if not content.strip():
        return None, f"No list of samples is in {path}"
    try:
        recorded = read_md5_file(md5_file).get(SAMPLES_FILE)
    except OSError:
        recorded = None
    if recorded is None:
        return None, f"{md5_file} has no md5 sum of {SAMPLES_FILE}"
    if hashlib.md5(content).hexdigest() != recorded:
        return None, f"{path} does not have the md5 sum that {md5_file} records"
    return parse_samples(content.decode("utf-8", errors="replace")), None


def find_samples_with_other_reads(samples, other_samples):
    """Return the names whose md5 sums differ between two results of parse_samples with the same names"""
    return [name for name in other_samples if len(samples[name]) != len(other_samples[name])
            or any(one != two and NO_SUM not in (one, two) for one, two in zip(samples[name], other_samples[name]))]


def find_other_samples(cram, samples, cram_list, other, other_samples):
    """Return (problem, names) after a comparison of the samples of a CRAM file with those of the sample sheet or of another list.

    samples and other_samples come from parse_samples. cram_list and other are the words that name the two lists. problem is a
    sentence when the names or the md5 sums of the reads differ, and names is empty. problem is also a sentence when the
    list of the CRAM file lacks an md5 sum, and names are the samples without one. An earlier version wrote such lists.
    Otherwise problem is None, and names are the samples whose reads cannot be compared, because the other list lacks a sum.
    """
    if set(samples) != set(other_samples):
        return f"{cram} holds the samples {', '.join(samples)}. {other[0].upper()}{other[1:]} lists {', '.join(other_samples)}.", []
    other_reads = find_samples_with_other_reads(samples, other_samples)
    if other_reads:
        return (f"{cram} holds other reads of {', '.join(other_reads)} than {other} lists. The md5 sums of the reads in "
                f"{cram_list} and in {other} differ."), []
    without_sums = [name for name in samples if NO_SUM in samples[name]]
    if without_sums:
        return (f"{cram_list} has no md5 sum of the reads of {', '.join(without_sums)}, so the workflow cannot tell which reads "
                f"{cram} holds."), without_sums
    return None, [name for name in other_samples if NO_SUM in other_samples[name]]


def find_results_cram_problem(results, run_tag, other, other_samples):
    """Return (problem, names) of find_other_samples for the CRAM file in the results folder of a run tag.

    A CRAM file whose samples no list tells is a problem too. Without a CRAM file the result is (None, []).
    """
    cram = os.path.join(results, f"{run_tag}.cram")
    if not os.path.lexists(cram):
        return None, []
    held, reason = read_cram_samples(results, run_tag)
    if held is None:
        return f"{reason}, so the workflow cannot tell which samples {cram} holds.", []
    return find_other_samples(cram, held, os.path.join(results, SAMPLES_FILE), other, other_samples)


def find_copy_problem(folder, run_tag, results, copied_list, sheet_lines):
    """Return (problem, remedy) when the copied CRAM file must not get its name in the results, otherwise (None, None).

    folder is the CRAM folder in the processing folder. copied_list is the list of samples in the temporary folder. It is
    compared with the sample sheet, because the kept processing files can hold other reads. The CRAM file in the results is compared
    with both. It can be from another run that finished while this one worked.
    """
    kept_list, listed = os.path.join(folder, SAMPLES_FILE), parse_samples("\n".join(sheet_lines))
    move_results = f"se a new results_dir, or move the folder {results} aside, for example to {results}.previous,"
    try:
        with open(copied_list, encoding="utf-8", errors="replace") as handle:
            new = parse_samples(handle.read())
        problem, without_sums = find_other_samples(os.path.join(folder, f"{run_tag}.cram"), new, kept_list, "the sample sheet", listed)
        if problem and without_sums:
            # The rules then write the CRAM file and the list again from the kept files.
            return problem, f"Move the folder {folder} aside"
        if problem:
            # The CRAM folder is <processing_dir>/<run tag>/cram.
            processing = os.path.dirname(os.path.dirname(folder))
            samples = [name for name in listed if set(new) == set(listed)]
            folders = [os.path.join(processing, name) for name in dict.fromkeys([*samples, os.path.join("merged", run_tag), run_tag])]
            return problem, f"Use a new processing_dir, or move {join_folders([path for path in folders if os.path.exists(path)])} aside"
        problem, _names = find_results_cram_problem(results, run_tag, "the sample sheet", listed)
        if problem:
            return problem, f"U{move_results}"
        problem, _names = find_results_cram_problem(results, run_tag, kept_list, new)
        if problem:
            return problem, f"When the processing folder holds the wrong reads, use a new processing_dir. Otherwise u{move_results}"
    except OSError as error:
        return f"The workflow cannot read {error.filename}: {error.strerror}.", f"U{move_results}"
    return None, None


def join_folders(folders):
    """Return the words that name folders in a message"""
    *names, last = folders
    return f"the folders {', '.join(names)} and {last}" if names else f"the folder {last}"


def find_cram_file_problems(folder, run_tag, earlier_versions=()):
    """Return one sentence for each problem of the report, the md5 file, the index and the list of samples in a folder.

    The CRAM file can be large, so this function does not read it. Earlier versions of the workflow wrote
    fewer lines into the md5 file. earlier_versions are the sets of names that are accepted too.
    """
    cram, index = f"{run_tag}.cram", f"{run_tag}.cram.crai"
    md5_file = os.path.join(folder, f"{cram}.md5")
    try:
        problems = [find_report_problem(os.path.join(folder, "cram_check.tsv"))]
        sums = read_md5_file(md5_file)
        if set(sums) != {cram, index, SAMPLES_FILE} and set(sums) not in earlier_versions:
            problems.append(f"{md5_file} does not hold one md5 sum each of the CRAM file, of its index and of {SAMPLES_FILE}.")
        else:
            problems += [f"{os.path.join(folder, name)} does not have the md5 sum of the checked file."
                         for name in (index, SAMPLES_FILE) if name in sums and file_md5(os.path.join(folder, name)) != sums[name]]
    except OSError as error:
        problems = [f"The workflow cannot read {error.filename}: {error.strerror}."]
    return [problem for problem in problems if problem]


def find_finished_cram_problems(folder, run_tag):
    """Return one sentence for each reason why the CRAM files of a results folder are not one whole, checked copy.

    The sample marker must name the run tag and a CRAM file. It records the md5 sums of the md5 file and
    of the report. An earlier version wrote no such sums, and an md5 file with the CRAM file only. Another one wrote
    an md5 file without the list of samples. Its results are finished, but read_cram_samples does not trust its list.
    """
    problems = []
    for name in get_cram_names(run_tag):
        path = os.path.join(folder, name)
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            problems.append(f"{path} is missing, empty or not a regular file.")
    if problems:
        return problems
    marker = os.path.join(folder, "copy_complete.txt")
    try:
        with open(marker, encoding="utf-8", errors="replace") as handle:
            lines = [line.rstrip("\n") for line in handle]
        if lines[:1] != [f"Results copied successfully for {run_tag}"]:
            problems.append(f"{marker} does not belong to {run_tag}.")
        elif not any(line.startswith("- CRAM file") for line in lines):
            problems.append(f"{marker} does not name a CRAM file, so the CRAM file is from an earlier run.")
        start = "- md5 sum of "
        recorded = dict(line[len(start):].rsplit(": ", 1) for line in lines if line.startswith(start) and ": " in line)
        if recorded:
            for name in get_cram_names(run_tag)[2:]:
                path = os.path.join(folder, name)
                if recorded.get(name) != file_md5(path):
                    problems.append(f"{path} is not the file that {marker} records.")
    except OSError as error:
        return problems + [f"The workflow cannot read {error.filename}: {error.strerror}."]
    cram, index = f"{run_tag}.cram", f"{run_tag}.cram.crai"
    return problems + find_cram_file_problems(folder, run_tag, [{cram, index}] if recorded else [{cram}, {cram, index}])


# samtools counts the characters from ! to ~ as bases and takes the md5 sum of their upper case.
NOT_A_BASE = bytes(value for value in range(256) if not 33 <= value <= 126)
UPPER_CASE = bytes(range(256)).upper()

OTHER_REFERENCE_REMEDY = ("Set reference_fasta to the FASTA file of the kept files, or use a new processing_dir to align the reads "
                          "to this FASTA file,")


def read_fasta(fasta):
    """Return (sequences, index) of a FASTA file.

    sequences holds [name, length, md5 sum] of each sequence, as the command samtools dict gives them. index holds
    the five fields of each line that samtools faidx writes: the name, the length, the place of the first base in
    the file, the bases on a line and the bytes of a line. index is None when samtools cannot make one.
    The rule copy_results runs without the environment of samtools, so this function reads the file itself.
    """
    sequences, index = [], []
    digest, length, position = None, 0, 0
    # A shorter line or an empty line ends the bases of a sequence. The index has no place for more bases after it.
    ended, can_index = True, True
    with open(fasta, "rb") as handle:
        for line in handle:
            position += len(line)
            if line.startswith(b">"):
                if sequences:
                    sequences[-1] += [str(length), digest.hexdigest()]
                sequences.append([re.match(rb"\S*", line[1:]).group().decode(errors="replace")])
                digest, length = hashlib.md5(), 0
                words = line[1:].split()
                index.append([words[0].decode(errors="replace") if words else "", 0, position, 0, 0])
                ended = False
                continue
            if sequences:
                bases = line.translate(UPPER_CASE, NOT_A_BASE)
                digest.update(bases)
                length += len(bases)
            if line == b"\n" or (ended and line == b"\r\n"):
                ended = True
            elif ended:
                can_index = False
            else:
                row = index[-1]
                # samtools counts a line end also when the last line of the file has none.
                width = len(line) + (not line.endswith(b"\n"))
                if row[4] == 0:
                    row[3:] = [len(bases), width]
                can_index = can_index and width <= row[4]
                ended = width < row[4]
                row[1] += len(bases)
    if sequences:
        sequences[-1] += [str(length), digest.hexdigest()]
    if not index or index[-1][4] == 0:
        can_index = False
    # samtools leaves out a sequence without a line of bases, and a name that it met before.
    rows = {}
    for row in index:
        if row[4]:
            rows.setdefault(row[0], [str(field) for field in row])
    return sequences, list(rows.values()) if can_index else None


def leave_out_empty_sequences(sequences):
    """Return the sequences of read_fasta or of cram_reference.tsv that have bases.

    A FASTA file can hold a name line without bases below it. bowtie2 leaves such a sequence out unless it is the last one.
    """
    return [sequence for sequence in sequences if sequence[1:2] != ["0"]]


def find_reference_problem(folder, fasta):
    """Return (problem, remedy) when samtools cannot read the CRAM file with a FASTA file, otherwise (None, None).

    The file must hold the sequences that the CRAM file was checked against. Sequences without bases do not count, as in
    the check "reference" of cram_check.sh. samtools finds the bases with the
    index <FASTA file>.fai, and does not compare an old one with the FASTA file. The function writes a missing index,
    because samtools cannot do that later when the folder has no write access.
    """
    try:
        with open(os.path.join(folder, "cram_reference.tsv"), encoding="utf-8", errors="replace") as handle:
            checked = leave_out_empty_sequences([line.rstrip("\n").split("\t") for line in handle])
        sequences, expected = read_fasta(fasta)
    except OSError as error:
        return f"The workflow cannot read {error.filename}: {error.strerror}.", OTHER_REFERENCE_REMEDY
    if not checked:
        return f"{os.path.join(folder, 'cram_reference.tsv')} names no sequence.", f"Move the folder {folder} aside"
    if checked != leave_out_empty_sequences(sequences):
        return f"{fasta} does not hold the sequences that the CRAM file was checked against.", OTHER_REFERENCE_REMEDY
    return provide_index(fasta, sequences, expected)


def find_index_problem(fasta, sequences, expected):
    """Return (problem, remedy) when samtools cannot use the index of a FASTA file, otherwise (None, None).

    sequences and expected come from read_fasta. A missing index is no problem here, because provide_index writes it.
    """
    if expected is None and sequences and sequences[-1][1] == "0":
        return (f"samtools cannot make an index of {fasta}, because the last sequence, {sequences[-1][0]}, has no bases.",
                f"Remove the line of this sequence from {fasta}")
    if expected is None:
        return (f"samtools cannot make an index of {fasta}. The lines of each sequence must have one length.",
                f"Write {fasta} with lines of one length")
    path = f"{fasta}.fai"
    if os.path.lexists(path):
        try:
            with open(path, encoding="utf-8", errors="replace", newline="\n") as handle:
                found = [line.rstrip("\n").split("\t") for line in handle]
        except OSError:
            found = None
        if found != expected:
            return f"{path} is not the index of {fasta}, so samtools would read other bases or none.", f"Remove {path}"
    return None, None


def prepare_index(fasta):
    """Read a FASTA file, then test its index or write it. Return (problem, remedy) as provide_index does."""
    try:
        sequences, expected = read_fasta(fasta)
    except OSError as error:
        return f"The workflow cannot read {error.filename}: {error.strerror}.", "Set reference_fasta to a file that you can read"
    return provide_index(fasta, sequences, expected)


def provide_index(fasta, sequences, expected):
    """Test the index of a FASTA file and write it when there is none. Return (problem, remedy) as find_index_problem does.

    sequences and expected come from read_fasta. Several jobs write CRAM files at the same time. The index gets its name in one
    step, so none of them reads a part of it.
    """
    path = f"{fasta}.fai"
    problem, remedy = find_index_problem(fasta, sequences, expected)
    if problem or os.path.lexists(path):
        return problem, remedy
    part = f"{path}.{uuid.uuid4().hex}.part"
    try:
        with open(part, "w", encoding="utf-8", newline="\n") as out:
            out.writelines("\t".join(row) + "\n" for row in expected)
        os.replace(part, path)
    except OSError as error:
        if os.path.exists(part):
            os.remove(part)
        return (f"samtools needs the index {path}. The file is missing, and the workflow cannot write it: {error.strerror}.",
                f"Make the index once with the command samtools faidx {shlex.quote(fasta)}, as a user who can write to that folder. "
                "Or copy the FASTA file to a folder that you can write to and set reference_fasta to the copy")
    return None, None


def find_bam_record_problem(folder, run_tag, bam):
    """Return one sentence when no record says that this BAM file was checked with this CRAM file, otherwise None"""
    record, cram = os.path.join(folder, BAM_MD5_FILE), f"{run_tag}.cram"
    try:
        sums = read_md5_file(record)
        if set(sums) != {os.path.basename(bam), cram} or sums[cram] != read_md5_file(os.path.join(folder, f"{cram}.md5")).get(cram):
            return f"{record} does not say that {bam} was checked with this CRAM file."
    except OSError as error:
        return f"The workflow cannot read {error.filename}: {error.strerror}."
    return None


def find_bam_problem(folder, bam):
    """Return one sentence when a BAM file does not have the md5 sum in the record of the checks, otherwise None.

    The function reads the whole BAM file. A changed file can have the size and the time of the checked one.
    """
    try:
        if file_md5(bam) != read_md5_file(os.path.join(folder, BAM_MD5_FILE)).get(os.path.basename(bam)):
            return f"{bam} does not have the md5 sum of the BAM file that was checked."
    except OSError as error:
        return f"The workflow cannot read {error.filename}: {error.strerror}."
    return None


def describe_bam_remedy(folder, bam):
    """Return the words that name the folders to move aside, so that the workflow makes the BAM file and all that follows again.

    folder is the CRAM folder. The BAM file of a nanopore run tag is not in the folder of the run tag.
    """
    folders = list(dict.fromkeys([os.path.dirname(folder), os.path.dirname(bam)]))
    return f"Move {join_folders(folders)} aside"


# The temporary folder of a copy: cram_copy.<process id>.<random number>.<name of the computer>.part
TEMPORARY_FOLDER = re.compile(r"cram_copy\.(\d+)\.[0-9a-f]{12}\.(.+)\.part")


def get_computer_name():
    """Return the name of this computer with the characters that a file name can hold"""
    return re.sub(r"[^A-Za-z0-9.-]", "_", socket.gethostname()) or "unknown"


def is_running(process):
    """Tell whether a process of this computer runs, also when it belongs to another user"""
    try:
        os.kill(process, 0)
    except ProcessLookupError:
        return False
    except (OSError, OverflowError):
        pass
    return True


def make_temporary_folder(results, run_tag, process):
    """Make a folder in the results folder of a run tag that only the copy with this process id uses. Return (path, notes).

    A copy that was killed leaves such a folder. It is removed when its process ran on this computer and has ended. The
    notes name the other ones, because a copy can still run on another computer.
    """
    computer, notes = get_computer_name(), []
    for name in sorted(os.listdir(results)):
        path, found = os.path.join(results, name), TEMPORARY_FOLDER.fullmatch(name)
        if not found or os.path.islink(path) or not os.path.isdir(path):
            continue
        if found.group(2) == computer and not is_running(int(found.group(1))):
            shutil.rmtree(path, ignore_errors=True)
        if os.path.exists(path):
            notes.append(f"Note: {path} holds the temporary files of another copy of {run_tag}, process {found.group(1)} on {found.group(2)}. "
                         "Remove this folder when that process has ended.")
    path = os.path.join(results, f"cram_copy.{process}.{uuid.uuid4().hex[:12]}.{computer}.part")
    os.mkdir(path)
    return path, notes


def refuse(run_tag, problem, remedy, note, action="copy"):
    """Print the message of a step that must not go on and end the script with exit code 1"""
    print(f"ERROR: Cannot {action} the CRAM file of {run_tag}. {problem} {remedy} and run the workflow again. {note}")
    sys.exit(1)


def main():
    if len(sys.argv) > 7 and sys.argv[1] == "compare":
        folder, run_tag, results, copied_list, note, *sheet_lines = sys.argv[2:]
        problem, remedy = find_copy_problem(folder, run_tag, results, copied_list, sheet_lines)
        if problem:
            refuse(run_tag, problem, remedy, note)
        return
    if len(sys.argv) == 7 and sys.argv[1] == "folder":
        results, run_tag, process, log, note = sys.argv[2:]
        try:
            path, notes = make_temporary_folder(results, run_tag, process)
        except OSError as error:
            refuse(run_tag, f"The workflow cannot make a folder in {results}: {error.strerror}.", "Check that you can write to it", note)
        with open(log, "a", encoding="utf-8") as out:
            for line in notes:
                print(line, file=sys.stderr)
                print(line, file=out)
        print(path)
        return
    if len(sys.argv) == 4 and sys.argv[1] == "index":
        run_tag, fasta = sys.argv[2:]
        problem, remedy = prepare_index(fasta)
        if problem:
            refuse(run_tag, problem, remedy, "The BAM file was not removed.", "write")
        return
    if len(sys.argv) != 6:
        raise SystemExit(__doc__)
    folder, run_tag, fasta, bam, note = sys.argv[1:]
    remedy = f"Move the folder {folder} aside"
    problems = find_cram_file_problems(folder, run_tag)
    if not problems:
        problems = [find_bam_record_problem(folder, run_tag, bam)]
    if not any(problems):
        problem, remedy = find_reference_problem(folder, fasta)
        problems = [problem]
    if not any(problems):
        problems = [find_bam_problem(folder, bam)]
        remedy = describe_bam_remedy(folder, bam)
    if any(problems):
        refuse(run_tag, " ".join(problems), remedy, note)


if __name__ == "__main__":
    main()
