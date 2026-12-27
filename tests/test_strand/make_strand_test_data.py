#!/usr/bin/env python3
"""Make the synthetic data of the strand test and the tables of expected counts.

Run it from the folder tests/test_strand:

    python make_strand_test_data.py

It writes the genome, the annotation, three read files, the sample sheet and two tables:
expected_counts.tsv and expected_strand_summary.tsv. Everything is made from the fragment
groups below with a fixed random seed, so a second run writes the same bytes.

The expected counts do not come from the pipeline. Each fragment has a known place and a
known strand of origin. The script works out which genes its reads overlap and applies the
strand rule of featureCounts (README.md in this folder explains the rule).
"""
import gzip
import hashlib
import io
import os
import random

SEED = 427
GENOME_NAME = "strand_genome"
GENOME_LENGTH = 6000
READ_LENGTH = 100
FRAGMENT_LENGTH = 300

# Genes: name, first base, last base (1-based, both included), strand.
# geneC and geneD overlap on opposite strands. geneE and geneF touch on opposite strands.
GENES = [
    ("geneA", 301, 900, "+"),
    ("geneB", 1301, 1900, "-"),
    ("geneC", 2301, 3300, "+"),
    ("geneD", 2901, 3900, "-"),
    ("geneE", 4301, 4900, "+"),
    ("geneF", 4901, 5500, "-"),
]

# Fragment groups: name, strand of the transcript that the fragment comes from, lowest and
# highest first base of the fragment (1-based), number of fragments.
# A fragment covers FRAGMENT_LENGTH bases from its first base. The limits keep every
# fragment at least 10 bases away from a gene that it must not touch.
GROUPS = [
    # inside geneA, from the transcript of geneA
    ("geneA_sense", "+", 311, 591, 30),
    # inside geneA, from a transcript on the other strand
    ("geneA_antisense", "-", 311, 591, 2),
    ("geneB_sense", "-", 1311, 1591, 24),
    ("geneB_antisense", "+", 1311, 1591, 1),
    # in the part of geneC that geneD does not cover
    ("geneC_only", "+", 2311, 2591, 20),
    # in the part of geneD that geneC does not cover
    ("geneD_only", "-", 3311, 3591, 16),
    # inside the part that geneC and geneD share, from the transcript of geneC
    ("geneCD_shared_from_geneC", "+", 2911, 2991, 3),
    # inside the shared part, from the transcript of geneD
    ("geneCD_shared_from_geneD", "-", 2911, 2991, 2),
    ("geneE_sense", "+", 4311, 4591, 14),
    ("geneF_sense", "-", 4911, 5191, 10),
    # a transcript of geneE that runs on into geneF: the left 100 bases of the fragment are
    # in geneE, the right 100 bases are in geneF
    ("geneE_into_geneF", "+", 4721, 4781, 2),
    # outside every gene
    ("between_genes", "+", 5561, 5691, 3),
]

# Samples of the test: name, read type of the sample sheet, the read files, and how the
# reads relate to the fragment.
#   paired_sense       first read from the start of the transcript, on its strand
#   paired_antisense   the same files exchanged, so the first read is on the opposite strand
#   single_sense       the first read file alone
#   single_antisense   the second read file alone
#   long_sense         the whole fragment as one read, on the strand of the transcript
SAMPLES = [
    ("STRAND_PAIRED_SENSE", "paired", ["strand_R1.fastq.gz", "strand_R2.fastq.gz"], "paired_sense"),
    ("STRAND_PAIRED_ANTISENSE", "paired", ["strand_R2.fastq.gz", "strand_R1.fastq.gz"], "paired_antisense"),
    ("STRAND_SINGLE_SENSE", "single", ["strand_R1.fastq.gz"], "single_sense"),
    ("STRAND_SINGLE_ANTISENSE", "single", ["strand_R2.fastq.gz"], "single_antisense"),
    ("STRAND_NANOPORE_SENSE", "nanopore", ["strand_long.fastq.gz"], "long_sense"),
]

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def make_fragments(rng):
    """Return one dict per fragment: name, group, strand of the transcript, first and last base."""
    fragments = []
    for group, strand, low, high, number in GROUPS:
        for index in range(number):
            start = rng.randint(low, high)
            fragments.append({
                "name": f"{group}_{index + 1}",
                "group": group,
                "strand": strand,
                "start": start,
                "end": start + FRAGMENT_LENGTH - 1,
            })
    return fragments


def read_intervals(fragment, layout):
    """Return the genome intervals that the counted reads of a fragment cover, for a sample layout."""
    left = (fragment["start"], fragment["start"] + READ_LENGTH - 1)
    right = (fragment["end"] - READ_LENGTH + 1, fragment["end"])
    whole = (fragment["start"], fragment["end"])
    # The first read file holds the start of the transcript. For a transcript on the forward
    # strand that is the left end of the fragment, for the reverse strand the right end.
    first_file = left if fragment["strand"] == "+" else right
    second_file = right if fragment["strand"] == "+" else left
    if layout in ("paired_sense", "paired_antisense"):
        return [left, right]
    if layout == "single_sense":
        return [first_file]
    if layout == "single_antisense":
        return [second_file]
    if layout == "long_sense":
        return [whole]
    raise ValueError(f"unknown layout {layout}")


def counted_strand(fragment, layout):
    """Return the strand that featureCounts takes for the read or the pair.

    For a pair it is the strand of the first read. In the sense layouts that is the strand
    of the transcript, in the antisense layouts the opposite strand.
    """
    if layout.endswith("_antisense"):
        return "-" if fragment["strand"] == "+" else "+"
    return fragment["strand"]


def assigned_genes(fragment, layout, strandedness):
    """Return the genes that a fragment is counted for with -s strandedness."""
    intervals = read_intervals(fragment, layout)
    strand = counted_strand(fragment, layout)
    genes = []
    for name, first, last, gene_strand in GENES:
        if not any(start <= last and end >= first for start, end in intervals):
            continue
        if strandedness == 0:
            genes.append(name)
        elif strandedness == 1 and gene_strand == strand:
            genes.append(name)
        elif strandedness == 2 and gene_strand != strand:
            genes.append(name)
    return genes


def strand_call(sense, antisense):
    """The call of rules/scripts/strand_summary.py, written out again so that the test does not import the code it checks."""
    total = sense + antisense
    if total == 0:
        return 0.0, "unclear"
    share = antisense / total
    if share >= 0.9:
        return share, "stranded, first read antisense (dUTP method)"
    if share <= 0.1:
        return share, "stranded, first read sense"
    if 0.4 <= share <= 0.6:
        return share, "unstranded"
    return share, "unclear"


def write_gzip(path, text):
    """Write text as gzip without a time stamp or file name, so the md5 sum stays the same."""
    buffer = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, mtime=0) as handle:
        handle.write(text.encode("ascii"))
    with open(path, "wb") as out:
        out.write(buffer.getvalue())


def fastq_record(name, sequence):
    return f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n"


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, "genome"), exist_ok=True)
    os.makedirs(os.path.join(here, "reads"), exist_ok=True)
    rng = random.Random(SEED)

    genome = "".join(rng.choice("ACGT") for _ in range(GENOME_LENGTH))
    with open(os.path.join(here, "genome", "strand_genome.fa"), "w") as out:
        out.write(f">{GENOME_NAME}\n")
        for offset in range(0, GENOME_LENGTH, 60):
            out.write(genome[offset:offset + 60] + "\n")

    with open(os.path.join(here, "genome", "strand_annotation.gtf"), "w") as out:
        for name, first, last, strand in GENES:
            attributes = f'transcript_id "{name}.1"; gene_id "{name}";'
            for feature, frame in (("transcript", "."), ("exon", "."), ("CDS", "0")):
                out.write(f"{GENOME_NAME}\tPrediction\t{feature}\t{first}\t{last}\t.\t{strand}\t{frame}\t{attributes}\n")

    fragments = make_fragments(rng)
    # Shuffle so that the read files are not sorted by gene.
    rng.shuffle(fragments)

    first_file, second_file, long_file = [], [], []
    for fragment in fragments:
        sequence = genome[fragment["start"] - 1:fragment["end"]]
        # The transcript reads as the fragment on the forward strand, or as its reverse
        # complement on the reverse strand.
        transcript = sequence if fragment["strand"] == "+" else reverse_complement(sequence)
        first_file.append(fastq_record(f"{fragment['name']}/1", transcript[:READ_LENGTH]))
        second_file.append(fastq_record(f"{fragment['name']}/2", reverse_complement(transcript[-READ_LENGTH:])))
        long_file.append(fastq_record(fragment["name"], transcript))
    write_gzip(os.path.join(here, "reads", "strand_R1.fastq.gz"), "".join(first_file))
    write_gzip(os.path.join(here, "reads", "strand_R2.fastq.gz"), "".join(second_file))
    write_gzip(os.path.join(here, "reads", "strand_long.fastq.gz"), "".join(long_file))

    def md5(name):
        with open(os.path.join(here, "reads", name), "rb") as handle:
            return hashlib.md5(handle.read()).hexdigest()

    with open(os.path.join(here, "samples_strand.csv"), "w") as out:
        out.write("sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag\n")
        for sample, read_type, files, _layout in SAMPLES:
            paths = [f"tests/test_strand/reads/{name}" for name in files]
            sums = [md5(name) for name in files]
            if len(files) == 1:
                paths.append("")
                sums.append("")
            out.write(f"{sample},{read_type},local,{paths[0]},{paths[1]},{sums[0]},{sums[1]},\n")

    with open(os.path.join(here, "expected_counts.tsv"), "w") as counts_out, \
            open(os.path.join(here, "expected_strand_summary.tsv"), "w") as summary_out:
        counts_out.write("sample\tstrandedness\tgene\tcount\n")
        summary_out.write("sample\tassigned_first_read_sense\tassigned_first_read_antisense\tshare_antisense\tcall\n")
        for sample, _read_type, _files, layout in SAMPLES:
            assigned = {}
            for strandedness in (0, 1, 2):
                counts = {name: 0 for name, _first, _last, _strand in GENES}
                assigned[strandedness] = 0
                for fragment in fragments:
                    genes = assigned_genes(fragment, layout, strandedness)
                    for gene in genes:
                        counts[gene] += 1
                    # The summary of featureCounts counts a read once, also when it is
                    # counted for two genes.
                    if genes:
                        assigned[strandedness] += 1
                for gene, count in counts.items():
                    counts_out.write(f"{sample}\t{strandedness}\t{gene}\t{count}\n")
            share, call = strand_call(assigned[1], assigned[2])
            summary_out.write(f"{sample}\t{assigned[1]}\t{assigned[2]}\t{share:.4f}\t{call}\n")

    print(f"Wrote {len(fragments)} fragments, {len(SAMPLES)} samples and the expected tables to {here}")


if __name__ == "__main__":
    main()
