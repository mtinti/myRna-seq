"""Summarise the strand check of one run.

The strand check counts all reads twice with featureCounts: with -s 1 (the read, or the
first read of a pair, is on the strand of the transcript) and with -s 2 (it is on the
opposite strand). This script reads the number of assigned reads from the two summary
files of featureCounts and writes one line: both numbers, the share assigned with -s 2,
and a call.

The Snakemake rule strand_check_summary runs it. It also runs on its own:

    python strand_summary.py <summary with -s 1> <summary with -s 2> <output table>
"""
import os
import sys

CALL_SENSE = "stranded, first read sense"
CALL_ANTISENSE = "stranded, first read antisense (dUTP method)"
CALL_UNSTRANDED = "unstranded"
CALL_UNCLEAR = "unclear"

HEADER = "assigned_first_read_sense\tassigned_first_read_antisense\tshare_antisense\tcall"


def read_assigned(path):
    """Return the number on the Assigned line of a featureCounts summary file."""
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "Assigned":
                if len(fields) != 2:
                    raise ValueError(
                        f"Cannot read the strand check of {path}. Its Assigned line has "
                        f"{len(fields) - 1} values, and the strand check counts one BAM file."
                    )
                return int(fields[1])
    raise ValueError(f"Cannot read the strand check of {path}. The file has no Assigned line.")


def make_call(sense, antisense):
    """Return the share of reads assigned with -s 2 and the call for the library.

    A share of 0.9 or more means the first read is antisense, 0.1 or less means it is
    sense, and 0.4 to 0.6 means the library is unstranded. Any other share is unclear, and
    so is a run in which no read was assigned either way.
    """
    total = sense + antisense
    if total == 0:
        return 0.0, CALL_UNCLEAR
    share = antisense / total
    if share >= 0.9:
        return share, CALL_ANTISENSE
    if share <= 0.1:
        return share, CALL_SENSE
    if 0.4 <= share <= 0.6:
        return share, CALL_UNSTRANDED
    return share, CALL_UNCLEAR


def write_summary(sense_summary, antisense_summary, out_path):
    """Write the strand summary table from the two summary files of featureCounts.

    The table gets its name only when it is whole, so a stopped run leaves no half table. An
    entry that a stopped run left at the temporary name is removed, never written through.
    """
    sense = read_assigned(sense_summary)
    antisense = read_assigned(antisense_summary)
    share, call = make_call(sense, antisense)
    out_dir = os.path.dirname(out_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    part_path = f"{out_path}.part"
    if os.path.lexists(part_path):
        os.remove(part_path)
    out = open(part_path, "x", encoding="utf-8")
    try:
        with out:
            out.write(HEADER + "\n")
            out.write(f"{sense}\t{antisense}\t{share:.4f}\t{call}\n")
        os.replace(part_path, out_path)
    except BaseException:
        if os.path.lexists(part_path):
            os.remove(part_path)
        raise
    return sense, antisense, share, call


def _run_from_snakemake():
    sense, antisense, share, call = write_summary(
        snakemake.input.sense, snakemake.input.antisense, snakemake.output.summary
    )
    if snakemake.log:
        os.makedirs(os.path.dirname(snakemake.log[0]), exist_ok=True)
        with open(snakemake.log[0], "w", encoding="utf-8") as log_handle:
            log_handle.write(f"Summary with -s 1: {snakemake.input.sense}\n")
            log_handle.write(f"Summary with -s 2: {snakemake.input.antisense}\n")
            log_handle.write(f"Assigned with -s 1: {sense}\n")
            log_handle.write(f"Assigned with -s 2: {antisense}\n")
            log_handle.write(f"Share assigned with -s 2: {share:.4f}\n")
            log_handle.write(f"Call: {call}\n")


if "snakemake" in globals():
    _run_from_snakemake()
elif __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    write_summary(sys.argv[1], sys.argv[2], sys.argv[3])
