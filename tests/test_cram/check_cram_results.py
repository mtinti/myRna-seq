#!/usr/bin/env python3
"""Compare the output of one pipeline run on the CRAM test data with the expected values.

    python tests/test_cram/check_cram_results.py --results <results folder> \
        --processing <processing folder> --write-cram on|off --copy-bam on|off \
        --cleanup on|off [--samtools <samtools>]

With --write-cram on, the script reads every CRAM file of the results with samtools and
compares its reads, its records and their places with expected_records.tsv and
expected_places.tsv, which make_cram_test_data.py wrote from the design of the data. It
also compares the CRAM with each BAM file that the settings leave behind, and checks that
the BAM files are where the settings say, and nowhere else.

With --write-cram off, it checks that the run left no CRAM file and no trace of one.

The script prints one line per check, starting with PASS or FAIL, and ends with exit code
1 when a check fails.
"""
import argparse
import csv
import hashlib
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REFERENCE = os.path.join(HERE, "genome", "cram_genome.fa")
CHECKS = ["file_end", "index", "read_count", "read_content", "reference", "alignments"]
# minimap2 may start the record of the second part of a chimeric read a few bases early,
# when the bases before the join fit the second place by chance.
NANOPORE_TOLERANCE = 5
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

failures = 0


def check(passed, label, detail=""):
    """Print one PASS or FAIL line."""
    global failures
    if passed:
        print(f"PASS  {label}")
    else:
        failures += 1
        print(f"FAIL  {label}" + (f": {detail}" if detail else ""))
    return passed


def read_table(name):
    with open(os.path.join(HERE, name)) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run_tags_and_samples():
    """Return {run tag: (read type, {sample: line in cram_samples.txt})} from the sample sheet of the test.

    The line holds the name of the sample and the md5 sum of each read file, or "-" when the sheet has no sum.
    """
    tags = {}
    with open(os.path.join(HERE, "samples_cram.csv")) as handle:
        for row in csv.DictReader(handle):
            tag = row["run_tag"] or row["sample_name"]
            columns = ("checksum_1", "checksum_2") if row["read_type"] == "paired" else ("checksum_1",)
            line = "\t".join([row["sample_name"], *(row.get(column) or "-" for column in columns)])
            tags.setdefault(tag, (row["read_type"], {}))[1][row["sample_name"]] = line
    return tags


def samtools(arguments, samtools_path):
    """Run samtools and return its output lines. A failed command returns None."""
    result = subprocess.run([samtools_path] + arguments, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"      samtools {' '.join(arguments)}: {result.stderr.strip()[:300]}")
        return None
    return result.stdout.splitlines()


def reference_sequences():
    """Return [(name, length, md5 of the upper-case bases)] of the genome of the test."""
    sequences, name, parts = [], None, []
    with open(REFERENCE) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    sequences.append((name, "".join(parts)))
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line.upper())
    sequences.append((name, "".join(parts)))
    return [(name, len(bases), hashlib.md5(bases.encode("ascii")).hexdigest()) for name, bases in sequences]


def mate_of(flag):
    if flag & 0x40:
        return 1
    if flag & 0x80:
        return 2
    return 0


def bam_paths(tag, read_type, samples, results, processing):
    """Return the BAM files of a run tag: the copy in the results, and the files in processing."""
    if read_type == "nanopore":
        in_results = os.path.join(results, tag, f"{tag}.bam")
        final = os.path.join(processing, "merged", tag, f"{tag}.bam")
        in_processing = [final]
    else:
        in_results = os.path.join(results, tag, f"{tag}.picard.bam")
        final = os.path.join(processing, tag, f"{tag}.picard.bam")
        in_processing = [final, os.path.join(processing, "merged", tag, f"{tag}.bam")]
    in_processing += [os.path.join(processing, sample, f"{sample}.bam") for sample in samples]
    return in_results, final, in_processing


def fields_without_computed_tags(record):
    """The eleven fixed fields and the sorted tags of a record, without MD and NM."""
    parts = record.split("\t")
    tags = sorted(tag for tag in parts[11:] if not tag.startswith(("MD:", "NM:")))
    return parts[:11] + tags


def check_cram_of_run_tag(tag, read_type, samples, expected, places, arguments):
    results, processing = arguments.results, arguments.processing
    folder = os.path.join(results, tag)
    cram = os.path.join(folder, f"{tag}.cram")
    names = [f"{tag}.cram", f"{tag}.cram.crai", "cram_samples.txt", f"{tag}.cram.md5", "cram_check.tsv"]
    missing = [name for name in names if not os.path.isfile(os.path.join(folder, name))]
    if not check(not missing, f"{tag}: the results hold the CRAM, its index, its list of samples, its md5 file and the report of the checks",
                 f"missing: {missing}"):
        return

    with open(os.path.join(folder, "cram_check.tsv")) as handle:
        report = {row["check"]: row["result"] for row in csv.DictReader(handle, delimiter="\t")}
    check(list(report) == CHECKS and all(result == "pass" for result in report.values()),
          f"{tag}: the report holds the six checks, and each says pass", f"found {report}")

    md5 = {}
    for name in names[:3]:
        with open(os.path.join(folder, name), "rb") as handle:
            md5[name] = hashlib.md5(handle.read()).hexdigest()
    with open(os.path.join(folder, f"{tag}.cram.md5")) as handle:
        recorded = handle.read()
    check(recorded == "".join(f"{value}  {name}\n" for name, value in md5.items()),
          f"{tag}: the md5 file holds the md5 sums of the CRAM, of its index and of its list of samples in the results",
          f"file {recorded!r}, results {md5}")
    with open(os.path.join(folder, "cram_samples.txt")) as handle:
        listed = handle.read().splitlines()
    check(listed == list(samples.values()), f"{tag}: the list of samples names each sample with the md5 sums of its reads in the sample sheet",
          f"found {listed}, expected {list(samples.values())}")

    header = samtools(["view", "-H", cram], arguments.samtools)
    records = samtools(["view", "-T", REFERENCE, cram], arguments.samtools)
    if not check(header is not None and records is not None, f"{tag}: samtools reads the CRAM with the genome of the test"):
        return

    in_header = []
    for line in header:
        if line.startswith("@SQ"):
            fields = dict(field.split(":", 1) for field in line.split("\t")[1:])
            in_header.append((fields.get("SN"), int(fields.get("LN", 0)), fields.get("M5")))
    check(in_header == reference_sequences(),
          f"{tag}: the header names the sequences of the genome with their lengths and md5 sums",
          f"header {in_header}")

    # Counts of reads and records
    parsed = []
    for record in records:
        parts = record.split("\t")
        parsed.append({"name": parts[0], "flag": int(parts[1]), "sequence_name": parts[2], "start": int(parts[3]),
                       "bases": parts[9], "qualities": parts[10]})
    primary = [record for record in parsed if not record["flag"] & 0x900]
    found = {
        "reads": len(primary),
        "placed_reads": sum(1 for record in primary if not record["flag"] & 0x4),
        "reads_without_place": sum(1 for record in primary if record["flag"] & 0x4),
        "secondary_records": sum(1 for record in parsed if record["flag"] & 0x100),
        "supplementary_records": sum(1 for record in parsed if record["flag"] & 0x800),
        "records": len(parsed),
    }
    wanted = {key: int(expected[key]) for key in found}
    check(found == wanted, f"{tag}: the CRAM holds the expected numbers of reads and records "
          f"({wanted['reads']} reads, {wanted['reads_without_place']} of them without a place, {wanted['records']} records)",
          f"found {found}")

    # Names, bases and qualities of the reads, as they were made
    lines = []
    for record in primary:
        bases, qualities = record["bases"], record["qualities"]
        if record["flag"] & 0x10:
            bases, qualities = bases.translate(COMPLEMENT)[::-1], qualities[::-1]
        lines.append(f"{record['name']}\t{mate_of(record['flag'])}\t{bases}\t{qualities}\n")
    digest = hashlib.md5("".join(sorted(lines)).encode("ascii")).hexdigest()
    check(digest == expected["md5_of_the_sorted_reads"],
          f"{tag}: the reads of the CRAM have the names, bases and qualities that were made",
          f"md5 of the sorted reads {digest}, expected {expected['md5_of_the_sorted_reads']}")

    # Places
    tolerance = NANOPORE_TOLERANCE if read_type == "nanopore" else 0
    by_read = {}
    for record in parsed:
        by_read.setdefault((record["name"], mate_of(record["flag"])), []).append(record)
    wrong = []
    for row in places:
        key = (row["name"], int(row["mate"]))
        read_records = by_read.pop(key, [])
        allowed = [] if row["places"] == "none" else [place.split(":") for place in row["places"].split(",")]
        if len(read_records) != int(row["records"]):
            wrong.append(f"{key}: {len(read_records)} records, expected {row['records']}")
            continue
        used = set()
        for record in read_records:
            if record["flag"] & 0x4:
                if allowed:
                    wrong.append(f"{key}: without a place, expected {row['places']}")
                continue
            strand = "-" if record["flag"] & 0x10 else "+"
            fits = [index for index, (name, start, place_strand) in enumerate(allowed)
                    if name == record["sequence_name"] and place_strand == strand
                    and abs(int(start) - record["start"]) <= tolerance]
            if not fits:
                wrong.append(f"{key}: at {record['sequence_name']}:{record['start']}:{strand}, expected {row['places']}")
            used.update(fits)
        # A read with two records has one at each of its two places.
        if len(read_records) > 1 and len(used) != len(read_records):
            wrong.append(f"{key}: its {len(read_records)} records are not at {len(read_records)} different places")
    wrong += [f"{key}: not expected in the CRAM" for key in by_read]
    check(not wrong, f"{tag}: every read lies at its expected place, and the reads without a place are the expected ones",
          f"{len(wrong)} problems, for example {wrong[:3]}")

    # The index: each sequence, read through the index, gives the records that lie on it.
    index_problems = []
    for name, _length, _md5 in reference_sequences():
        counted = samtools(["view", "-c", "-T", REFERENCE, cram, name], arguments.samtools)
        on_sequence = sum(1 for record in parsed if record["sequence_name"] == name)
        if counted is None or int(counted[0]) != on_sequence:
            index_problems.append(f"{name}: {counted} through the index, {on_sequence} in the file")
    check(not index_problems, f"{tag}: the index finds the records of each sequence", "; ".join(index_problems))

    # The BAM files: where the settings say, and the same records as the CRAM
    in_results, final, in_processing = bam_paths(tag, read_type, samples, results, processing)
    if arguments.copy_bam == "on":
        check(os.path.isfile(in_results), f"{tag}: copy_bam is on and the results hold the BAM")
    else:
        check(not os.path.exists(in_results), f"{tag}: copy_bam is off and the results hold no BAM")
    present = [path for path in in_processing if os.path.exists(path)]
    if arguments.cleanup == "on":
        check(not present, f"{tag}: cleanup_processing is on and the BAM files of the processing folder are removed",
              f"still there: {present}")
    else:
        check(present == in_processing, f"{tag}: cleanup_processing is off and the processing folder holds every BAM",
              f"missing: {[path for path in in_processing if path not in present]}")
    for label, bam in (("in the results", in_results), ("after duplicate marking in the processing folder", final)):
        if not os.path.isfile(bam):
            continue
        bam_records = samtools(["view", bam], arguments.samtools)
        same = bam_records is not None and len(bam_records) == len(records) and all(
            fields_without_computed_tags(a) == fields_without_computed_tags(b) for a, b in zip(bam_records, records))
        check(same, f"{tag}: the CRAM holds the records of the BAM {label}, field by field and in the same order")

    with open(os.path.join(folder, "copy_complete.txt")) as handle:
        check("- CRAM file, index, md5 sum and report of the CRAM checks" in handle.read(),
              f"{tag}: copy_complete.txt records the CRAM")


def check_no_cram(tag, read_type, samples, arguments):
    results, processing = arguments.results, arguments.processing
    found = []
    for root in (os.path.join(results, tag), os.path.join(processing, tag)):
        for folder, directories, names in os.walk(root):
            # The names of the samples hold the word CRAM, so the test looks at the endings.
            found += [os.path.join(folder, name) for name in names + directories
                      if name in ("cram", "cram_samples.txt", "cram_reference.tsv", "checked_bam.md5")
                      or name.startswith("cram_check") or ".cram" in name]
    check(not found, f"{tag}: write_cram is off and the run left no CRAM file, report or folder", f"found {found}")
    with open(os.path.join(results, tag, "copy_complete.txt")) as handle:
        check("CRAM file" not in handle.read(), f"{tag}: copy_complete.txt does not mention a CRAM file")
    in_results, _final, in_processing = bam_paths(tag, read_type, samples, results, processing)
    check(os.path.isfile(in_results) == (arguments.copy_bam == "on"),
          f"{tag}: the results hold a BAM only when copy_bam is on (copy_bam is {arguments.copy_bam})")
    present = [path for path in in_processing if os.path.exists(path)]
    if arguments.cleanup == "on":
        check(not present, f"{tag}: cleanup_processing is on and the BAM files of the processing folder are removed, as without write_cram",
              f"still there: {present}")
    else:
        check(present == in_processing, f"{tag}: cleanup_processing is off and the processing folder holds every BAM")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", required=True)
    parser.add_argument("--processing", required=True)
    for option in ("--write-cram", "--copy-bam", "--cleanup"):
        parser.add_argument(option, required=True, choices=("on", "off"))
    parser.add_argument("--samtools", default="samtools")
    arguments = parser.parse_args()

    expected = {row["run_tag"]: row for row in read_table("expected_records.tsv")}
    places = {}
    for row in read_table("expected_places.tsv"):
        places.setdefault(row["run_tag"], []).append(row)

    for tag, (read_type, samples) in run_tags_and_samples().items():
        if not check(os.path.isfile(os.path.join(arguments.results, tag, "copy_complete.txt")),
                     f"{tag}: the run finished and wrote copy_complete.txt"):
            continue
        if arguments.write_cram == "on":
            check_cram_of_run_tag(tag, read_type, samples, expected[tag], places[tag], arguments)
        else:
            check_no_cram(tag, read_type, samples, arguments)

    with open(os.path.join(arguments.results, "copy_complete_all.txt")) as handle:
        text = handle.read()
    if arguments.write_cram == "on":
        check("- Write CRAM files: True" in text, "copy_complete_all.txt records that CRAM files were written")
    else:
        check("CRAM files" not in text, "copy_complete_all.txt does not mention CRAM files")

    print(f"{failures} checks failed (write_cram {arguments.write_cram}, copy_bam {arguments.copy_bam}, "
          f"cleanup_processing {arguments.cleanup})")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
