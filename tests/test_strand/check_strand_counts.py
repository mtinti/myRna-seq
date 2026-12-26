#!/usr/bin/env python3
"""Compare the results of one pipeline run on the strand test data with the expected tables.

    python tests/test_strand/check_strand_counts.py --results <results folder> --strandedness <0|1|2> [--strand-check]

--strandedness is the value that the pipeline ran with. With --strand-check the run had
strand_check on, so each sample must also have the two tables of the strand check and the
strand summary. Without it no sample may have a strand folder.

The script prints one line per check and ends with exit code 1 when a check fails.
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def read_expected_counts():
    """Return {(sample, strandedness): {gene: count}} from expected_counts.tsv."""
    expected = {}
    with open(os.path.join(HERE, "expected_counts.tsv")) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["sample"], int(row["strandedness"]))
            expected.setdefault(key, {})[row["gene"]] = int(row["count"])
    return expected


def read_expected_summary():
    """Return {sample: the line of strand_summary.tsv that the sample must have}."""
    expected = {}
    with open(os.path.join(HERE, "expected_strand_summary.tsv")) as handle:
        next(handle)
        for line in handle:
            sample, rest = line.rstrip("\n").split("\t", 1)
            expected[sample] = rest
    return expected


def read_sample_kinds():
    """Return {sample: 'paired' or 'single'}, as the count tables are named. Nanopore samples are named single."""
    kinds = {}
    with open(os.path.join(HERE, "samples_strand.csv")) as handle:
        for row in csv.DictReader(handle):
            kinds[row["sample_name"]] = "paired" if row["read_type"] == "paired" else "single"
    return kinds


def read_gene_lengths():
    """Return {gene: length} from the CDS lines of the annotation."""
    lengths = {}
    with open(os.path.join(HERE, "genome", "strand_annotation.gtf")) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[2] == "CDS":
                gene = fields[8].split('gene_id "')[1].split('"')[0]
                lengths[gene] = int(fields[4]) - int(fields[3]) + 1
    return lengths


def read_table(path):
    """Return {gene: value of the last column} of a featureCounts or RPKM table."""
    values = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            fields = line.rstrip("\n").split("\t")
            values[fields[0]] = float(fields[-1])
    return values


class Report:
    def __init__(self):
        self.failed = 0
        self.passed = 0

    def check(self, passed, text, detail=""):
        if passed:
            self.passed += 1
            print(f"PASS  {text}")
        else:
            self.failed += 1
            print(f"FAIL  {text}")
            if detail:
                print(f"      {detail}")


def describe(counts):
    return " ".join(f"{gene}={int(value) if value == int(value) else value}" for gene, value in sorted(counts.items()))


def compare_counts(report, path, expected, text):
    if not os.path.exists(path):
        report.check(False, text, f"The file {path} does not exist.")
        return
    found = read_table(path)
    report.check(
        found == expected, text,
        f"Expected {describe(expected)}. Found {describe(found)}.",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", required=True)
    parser.add_argument("--strandedness", required=True, type=int, choices=(0, 1, 2))
    parser.add_argument("--strand-check", action="store_true")
    args = parser.parse_args()

    expected_counts = read_expected_counts()
    expected_summary = read_expected_summary()
    lengths = read_gene_lengths()
    report = Report()
    s = args.strandedness

    for sample, kind in read_sample_kinds().items():
        folder = os.path.join(args.results, sample)
        expected = expected_counts[(sample, s)]

        for which in ("all", "unique"):
            compare_counts(
                report, os.path.join(folder, f"{sample}_counts_{kind}_{which}.txt"), expected,
                f"{sample}: the table of {which} reads holds the counts expected with -s {s}",
            )

        # The RPKM table is made from the count table, so it must follow the strand as well.
        total = sum(expected.values())
        expected_rpkm = {gene: 1e9 * count / (total * lengths[gene]) for gene, count in expected.items()}
        rpkm_path = os.path.join(folder, f"{sample}_rpkm_{kind}_all.txt")
        if os.path.exists(rpkm_path):
            found_rpkm = read_table(rpkm_path)
            same = found_rpkm.keys() == expected_rpkm.keys() and all(
                abs(found_rpkm[gene] - value) <= 1e-6 * max(1.0, value) for gene, value in expected_rpkm.items()
            )
            report.check(
                same, f"{sample}: the RPKM table of all reads follows the counts expected with -s {s}",
                f"Expected {describe(expected_rpkm)}. Found {describe(found_rpkm)}.",
            )
        else:
            report.check(False, f"{sample}: the RPKM table of all reads follows the counts expected with -s {s}",
                         f"The file {rpkm_path} does not exist.")

        record = f"Strandedness used for counting (-s of featureCounts): {s}"
        complete_path = os.path.join(folder, "copy_complete.txt")
        lines = open(complete_path).read().splitlines() if os.path.exists(complete_path) else []
        report.check(record in lines, f"{sample}: copy_complete.txt records strandedness {s}",
                     f"No line '{record}' in {complete_path}.")

        strand_folder = os.path.join(folder, "strand")
        if args.strand_check:
            for value in (1, 2):
                compare_counts(
                    report, os.path.join(strand_folder, f"{sample}_counts_{kind}_all_s{value}.txt"),
                    expected_counts[(sample, value)],
                    f"{sample}: the strand check table made with -s {value} holds the counts expected with -s {value}",
                )
            summary_path = os.path.join(strand_folder, "strand_summary.tsv")
            found_line = ""
            if os.path.exists(summary_path):
                summary_lines = open(summary_path).read().splitlines()
                found_line = summary_lines[1] if len(summary_lines) == 2 else "\n".join(summary_lines)
            report.check(
                found_line == expected_summary[sample],
                f"{sample}: the strand summary gives the expected numbers and call",
                f"Expected '{expected_summary[sample]}'. Found '{found_line}'.",
            )
        else:
            report.check(not os.path.exists(strand_folder),
                         f"{sample}: no strand folder when strand_check is off",
                         f"{strand_folder} exists.")

    all_path = os.path.join(args.results, "copy_complete_all.txt")
    record = f"- Strandedness (-s of featureCounts): {s}"
    lines = open(all_path).read().splitlines() if os.path.exists(all_path) else []
    report.check(record in lines, f"copy_complete_all.txt records strandedness {s}", f"No line '{record}' in {all_path}.")

    print(f"{report.passed} checks passed, {report.failed} failed (strandedness {s}, strand check {'on' if args.strand_check else 'off'})")
    sys.exit(1 if report.failed else 0)


if __name__ == "__main__":
    main()
