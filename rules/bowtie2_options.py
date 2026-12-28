"""Check the setting bowtie2_options, and read from an alignment with which options bowtie2 made it.

bowtie2 writes its command into the header of the BAM file, in a line that starts with @PG. The line
stays there through sorting, merging, duplicate marking and the CRAM file. The Snakefile uses this
module for the setting itself, for alignments that an earlier run left in the processing folder and
for the results of earlier runs. The rule copy_results runs it as a script before it replaces a result:

    python bowtie2_options.py <run tag> <BAM file> <bowtie2_options> <note>

The script prints the line that records the options in the results. It ends with exit code 1 and a
message when the BAM file was aligned with other options. The message ends with the note, which says
what the refused copy leaves in the results folder.
"""
import gzip
import os
import re
import struct
import sys
import zlib

# Every earlier version of the workflow aligned with this option.
DEFAULT = "--very-sensitive-local"

NOT_KNOWN = "not known"
RECORD_START = "Bowtie2 options of the alignment: "

NUMBER = r"-?\d+(\.\d+)?"
WHOLE = r"\d+"
PAIR = r"\d+,\d+"
FUNCTION = rf"[CLSG],{NUMBER}(,{NUMBER})?"

# The options that the setting can hold, with the form of the value. None means that the option takes no value.
SUPPORTED = {
    **{f"--{speed}{end}": None for speed in ("very-fast", "fast", "sensitive", "very-sensitive") for end in ("", "-local")},
    "--local": None, "--end-to-end": None,
    "-N": "[01]", "-L": r"[4-9]|[12]\d|3[01]", "-i": FUNCTION, "--n-ceil": FUNCTION, "--dpad": WHOLE, "--gbar": WHOLE,
    "--ignore-quals": None, "--nofw": None, "--norc": None, "--no-1mm-upfront": None,
    "--ma": WHOLE, "--mp": r"\d+(,\d+)?", "--np": WHOLE, "--rdg": PAIR, "--rfg": PAIR, "--score-min": FUNCTION,
    "-D": WHOLE, "-R": WHOLE,
    "-I": WHOLE, "--minins": WHOLE, "-X": WHOLE, "--maxins": WHOLE, "--fr": None, "--rf": None, "--ff": None,
    "--no-mixed": None, "--no-discordant": None, "--dovetail": None, "--no-contain": None, "--no-overlap": None,
    "-q": None, "--phred33": None, "--reorder": None, "--mm": None, "--seed": WHOLE, "--non-deterministic": None,
}

# The options that the alignment rules give to bowtie2, with the setting or the place that they come from
THREADS = "The setting cores_align gives the number of threads."
INDEX = "The setting reference_fasta gives the genome."
READS = "The sample sheet gives the reads."
GROUPS = "The read group follows from the names in the sample sheet."
OUTPUT = "The setting processing_dir gives the folder of the alignments."
SET_BY_THE_RULES = {
    "-p": THREADS, "--threads": THREADS, "-x": INDEX, "--index": INDEX,
    **dict.fromkeys(("-1", "-2", "-U", "--unpaired", "--reads"), READS),
    **dict.fromkeys(("--rg", "--rg-id", "--RG", "--sam-rg", "--sam-RG", "--sam-rg-id"), GROUPS),
    "-S": OUTPUT, "--output": OUTPUT,
}

# Other options of bowtie2 that do not fit the workflow, with the reason
SEVERAL = "bowtie2 then writes several alignments of a read. The count tables would count such a read more than once, also the table of unique reads."
LOST = "The BAM file would not hold every read as it was sequenced."
FILES = "Every sample would write to the same files."
FORMAT = "The workflow gives bowtie2 FASTQ files with Phred+33 qualities."
HEADER = "The next steps of the workflow need the whole header of the BAM file."
UNFITTING = {
    **dict.fromkeys(("-k", "-a", "--all", "-M"), SEVERAL),
    **dict.fromkeys(("--no-unal", "-s", "--skip", "-u", "--upto", "--qupto", "-5", "--trim5", "-3", "--trim3", "--trim-to"), LOST),
    **dict.fromkeys([f"--{kind}{end}" for kind in ("un", "al", "un-conc", "al-conc", "un-mates") for end in ("", "-gz", "-bz2", "-lz4")]
                    + ["--met-file"], FILES),
    **dict.fromkeys(("-b", "-f", "-r", "-c", "-F", "--qseq", "--interleaved", "--tab5", "--tab6", "--phred64", "--solexa-quals", "--int-quals",
                     "--align-paired-reads", "--preserve-tags", "--qc-filter"), FORMAT),
    **dict.fromkeys(("--no-head", "--no-hd", "--no-sq"), HEADER),
    "--xeq": "The CRAM checks compare the BAM file with the CRAM file, and a CRAM file does not keep the signs = and X.",
}

# The short options of bowtie2 whose value can follow in the same word, as in -p8
SHORT_WITH_A_VALUE = "FusP35wpkM12IXQNiLUxSgODR"

REFERENCE = "The section Bowtie2 Options of the README lists the options that you can use."


def describe_word(word, before):
    """Return the problem of a word at the place of an option, and what to do about it"""
    name = word.split("=", 1)[0]
    if not word.startswith("-") or word == "-":
        after = f" {before} takes no more values." if before else ""
        return f"'{word}' is not an option.{after}", REFERENCE
    names = [name]
    if not word.startswith("--"):
        # bowtie2 reads -tp8 as -t -p 8.
        names = []
        for letter in word[1:]:
            names.append(f"-{letter}")
            if letter in SHORT_WITH_A_VALUE:
                break
    for name in names:
        if name in SET_BY_THE_RULES:
            return f"The workflow sets {name} itself.", f"Take {name} out of bowtie2_options. {SET_BY_THE_RULES[name]}"
    for name in names:
        if name in UNFITTING:
            return f"The workflow does not support {name}. {UNFITTING[name]}", f"Take {name} out of bowtie2_options."
    if word != names[0] and all(name in SUPPORTED for name in names):
        return f"The workflow cannot read '{word}'.", "Write each option and its value as separate words, for example -N 1."
    return f"The workflow does not support {word.split('=', 1)[0]}.", f"Write the whole name of the option. {REFERENCE}"


def find_problem(value):
    """Return the problem of a value of bowtie2_options and what to do about it, or None"""
    if not isinstance(value, str) or not value.strip():
        what = "The value is empty." if value is None or value == [] or isinstance(value, str) else "The value is not a text."
        return what, f'Leave the key out for the default, {DEFAULT}, or write the options in quotes, for example "--very-sensitive".'
    # The value becomes a part of shell commands, and the program bowtie2 gives it to a second shell. So
    # only characters without a meaning for a shell pass. The options below need no others.
    for character in value:
        if not re.fullmatch(r"[A-Za-z0-9.,:+= -]", character):
            return f"It contains the character {character!r}, which no option needs.", "Write only options and their values, separated by spaces."
    words = value.split()
    option = None
    while words:
        word = words.pop(0)
        if word not in SUPPORTED:
            return describe_word(word, option)
        option, form = word, SUPPORTED[word]
        if form is None:
            continue
        if not words or words[0] in SUPPORTED:
            return f"{option} needs a value.", REFERENCE
        if not re.fullmatch(form, words[0]):
            return f"{option} cannot take '{words[0]}' as its value.", REFERENCE
        words.pop(0)
    return None


def validate_bowtie2_options(config):
    """Check the setting bowtie2_options and store it with one space between the words.

    A missing key takes its default. The options are compared as this text with those of earlier runs.
    """
    value = config.get("bowtie2_options", DEFAULT)
    problem = find_problem(value)
    if problem:
        raise ValueError(f"ERROR: Cannot align with bowtie2_options set to {value!r}. {' '.join(problem)}")
    config["bowtie2_options"] = " ".join(value.split())


def read_header(bam_path):
    """Return the text of the header of a BAM file. A file that is no whole BAM header gives a ValueError."""
    try:
        with gzip.open(bam_path, "rb") as handle:
            start = handle.read(8)
            if len(start) != 8 or start[:4] != b"BAM\1":
                raise ValueError(f"{bam_path} is not a BAM file.")
            length = struct.unpack("<i", start[4:])[0]
            text = handle.read(max(length, 0))
    except (EOFError, zlib.error, gzip.BadGzipFile) as error:
        raise ValueError(f"{bam_path} is not a whole BAM file.") from error
    if len(text) != length:
        raise ValueError(f"{bam_path} is not a whole BAM file.")
    return text.decode("utf-8", errors="replace")


def read_alignment_options(bam_path):
    """Return the options with which bowtie2 made the alignments of a BAM file, as a list without repeats.

    A merged BAM file has one line of bowtie2 for each sample. The list is empty when the header
    does not tell the options of every line, when the file is not a whole BAM file or when it is missing.
    """
    try:
        header = read_header(bam_path)
    except (OSError, ValueError):
        return []
    found = []
    for line in header.splitlines():
        fields = line.split("\t")
        if fields[0] != "@PG" or "PN:bowtie2" not in fields:
            continue
        # The rules write -p after the options, and the setting cannot hold -p.
        command = re.search(r"\tCL:.*? --wrapper basic-0 (.+?) -p \d+ -x ", line)
        if not command:
            return []
        if command.group(1) not in found:
            found.append(command.group(1))
    return found


def describe_alignment(bam_path, found):
    """Return one sentence that says with which options a BAM file was aligned"""
    if not found:
        if not os.path.exists(bam_path):
            return f"{bam_path} is missing, so the workflow cannot tell with which options the kept files were made."
        return f"The header of {bam_path} does not say with which options it was aligned."
    if len(found) == 1:
        return f"{bam_path} was aligned with {found[0]}."
    return f"{bam_path} holds {' and '.join(f'alignments with {options}' for options in found)}."


def fits(found, options):
    """Tell whether an alignment can be used in a run with the options. found is a result of read_alignment_options.

    The workflow writes the options into every alignment, so an unknown alignment is not one of a run
    with other options than the default, unless somebody changed the file.
    """
    return found == [options] or (not found and options == DEFAULT)


def get_names(run_tag, run_tag_samples):
    return [str(sample) for sample in run_tag_samples.get(run_tag, [run_tag])]


def is_nanopore(run_tag, samples_df, run_tag_samples):
    """Tell whether minimap2 aligns the reads of a run tag"""
    member = run_tag_samples.get(run_tag, [run_tag])[0]
    return member in samples_df.index and samples_df.loc[member, "read_type"] == "nanopore"


def find_kept_alignments_of_other_options(config, run_tags, samples_df, run_tag_samples):
    """Return {run tag: [(BAM file, its options)]} for kept alignments that do not fit bowtie2_options.

    A BAM file without the flag of its step is left out, because Snakemake makes it again.
    """
    processing = config["processing_dir"]
    found = {}
    for run_tag in run_tags:
        if is_nanopore(run_tag, samples_df, run_tag_samples):
            continue
        files = []
        for sample in get_names(run_tag, run_tag_samples):
            folder = os.path.join(processing, sample)
            if any(os.path.exists(os.path.join(folder, f"alignment_{kind}_complete.flag")) for kind in ("paired", "single")):
                files.append(os.path.join(folder, f"{sample}.bam"))
        for folder, flag, name in ((os.path.join(processing, "merged", str(run_tag)), "merge_complete.flag", f"{run_tag}.bam"),
                                   (os.path.join(processing, str(run_tag)), "markduplicates_complete.flag", f"{run_tag}.picard.bam")):
            if os.path.exists(os.path.join(folder, flag)):
                files.append(os.path.join(folder, name))
        problems = [(path, options) for path, options in ((path, read_alignment_options(path)) for path in files)
                    if not fits(options, config["bowtie2_options"])]
        if problems:
            found[run_tag] = problems
    return found


def get_folders_to_move(config, run_tag, problems):
    """Return the folders to move aside: those of the samples that do not fit, and those of the steps after the alignment"""
    folders = [os.path.dirname(path) for path, _options in problems]
    folders += [os.path.join(config["processing_dir"], "merged", str(run_tag)), os.path.join(config["processing_dir"], str(run_tag))]
    return [folder for folder in dict.fromkeys(folders) if os.path.exists(folder)]


def describe_kept_alignments(config, kept_alignments):
    """Return the message for kept alignments that do not fit bowtie2_options"""
    lines = [f"ERROR: Cannot reuse the alignments of these run tags: {', '.join(str(run_tag) for run_tag in kept_alignments)}.",
             f"This run asks for bowtie2_options {config['bowtie2_options']}."]
    lines.extend(f"  {describe_alignment(path, options)}" for problems in kept_alignments.values() for path, options in problems)
    lines.append("Move these folders aside and run the workflow again:")
    folders = [folder for run_tag, problems in kept_alignments.items() for folder in get_folders_to_move(config, run_tag, problems)]
    lines.extend(f"  {folder}" for folder in dict.fromkeys(folders))
    lines.append("The folder of a sample also holds its reads. Without it the workflow gets the reads again and aligns them with the new options.")
    held = {tuple(options) for problems in kept_alignments.values() for _path, options in problems}
    if len(held) == 1 and len(next(iter(held))) == 1:
        lines.append(f"Or set bowtie2_options to {next(iter(held))[0]}, and the workflow uses the kept alignments.")
    return "\n".join(lines)


def read_recorded_options(config, run_tag):
    """Return (options, sentence) for the results of a run tag, or None when there are no results.

    The options are None when no file of the results tells them. The rule copy_results writes the record
    into its log first and into the sample marker last. Snakemake removes the marker before a new copy, so
    the log tells the options of a copy that was stopped.
    """
    folder = os.path.join(config["results_dir"], str(run_tag))
    marker = os.path.join(folder, "copy_complete.txt")
    for path in (marker, os.path.join(folder, "logs", "copy_results.log")):
        try:
            with open(path, encoding="utf-8", errors="replace") as handle:
                records = [line[len(RECORD_START):].strip() for line in handle if line.startswith(RECORD_START)]
        except OSError:
            continue
        if records and records[-1] != NOT_KNOWN:
            return records[-1], f"{path} records {records[-1]}."
        if records:
            return None, f"{path} does not say with which options the reads were aligned."
        if path == marker:
            return DEFAULT, (f"{path} has no line with the options. An earlier version of the workflow wrote it, and the earlier "
                             f"versions align with {DEFAULT}.")
    try:
        has_results = any(name.startswith((f"{run_tag}_counts_", f"{run_tag}_rpkm_")) or name.endswith((".bw", ".bam", ".cram"))
                          for name in os.listdir(folder))
    except OSError:
        has_results = False
    return (None, f"{folder} holds no file that says with which options the reads were aligned.") if has_results else None


def find_results_of_other_options(config, run_tags, samples_df, run_tag_samples):
    """Return {run tag: (options or None, sentence)} for results that do not fit bowtie2_options.

    Results without a record are those of an earlier version, so they fit the default.
    """
    found = {}
    for run_tag in run_tags:
        record = None if is_nanopore(run_tag, samples_df, run_tag_samples) else read_recorded_options(config, run_tag)
        if record and (record[0] or DEFAULT) != config["bowtie2_options"]:
            found[run_tag] = record
    return found


def main():
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    run_tag, bam_path, options, note = sys.argv[1:]
    found = read_alignment_options(bam_path)
    if fits(found, options):
        print(f"{RECORD_START}{found[0] if found else NOT_KNOWN}")
        return
    print(f"ERROR: Cannot copy the results of {run_tag}. This run asks for bowtie2_options {options}.")
    print(describe_alignment(bam_path, found))
    print(f"Move the folder {os.path.dirname(bam_path)} aside and run the workflow again.")
    print(note)
    sys.exit(1)


if __name__ == "__main__":
    main()
