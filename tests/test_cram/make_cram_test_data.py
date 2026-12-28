#!/usr/bin/env python3
"""Make the synthetic data of the CRAM test and the tables of expected values.

Run it from the folder tests/test_cram:

    python make_cram_test_data.py

It writes the genome, the annotation, a second genome for one probe, seven read files, the
sample sheet and two tables: expected_records.tsv and expected_places.tsv. Everything is
made from the fragment groups below with a fixed random seed, so a second run writes the
same bytes.

The expected values do not come from the pipeline. Each read has a known name, known
bases and qualities and a known place in the genome, or no place at all. README.md in this
folder explains the design.
"""
import gzip
import hashlib
import io
import os
import random

SEED = 20261226
READ_LENGTH = 100
FRAGMENT_LENGTH = 300

# The genome: two sequences. Bases 3001 to 3500 of cram_chr1 are repeated as bases 1001 to
# 1500 of cram_chr2, so a read from there has two places.
SEQUENCES = [("cram_chr1", 5000), ("cram_chr2", 3000)]
REPEAT = {"from": ("cram_chr1", 3001), "to": ("cram_chr2", 1001), "length": 500}

# Genes: name, sequence, first base, last base (1-based, both included), strand.
GENES = [
    ("geneA", "cram_chr1", 301, 900, "+"),
    ("geneB", "cram_chr1", 1301, 1900, "-"),
    ("geneC", "cram_chr1", 3001, 3500, "+"),
    ("geneD", "cram_chr2", 201, 800, "+"),
    ("geneE", "cram_chr2", 1001, 1500, "+"),
    ("geneF", "cram_chr2", 2001, 2600, "-"),
]

# Fragment groups: name, kind, sequence, strand of the transcript, lowest and highest first
# base of the fragment (1-based), number of fragments in read set A, B and C.
#   placed        300 bases of the genome with one place
#   repeat        300 bases inside the repeat: two places
#   foreign       300 random bases that are not in the genome: no place
#   half_foreign  200 bases of the genome, then 100 random bases: the second read of the
#                 pair has no place
#   low_quality   as placed, with the lowest quality at every base: fastp removes the read
GROUPS = [
    ("chr1_forward", "placed", "cram_chr1", "+", 101, 2600, (40, 6, 5)),
    ("chr1_reverse", "placed", "cram_chr1", "-", 101, 2600, (30, 4, 4)),
    ("chr2_forward", "placed", "cram_chr2", "+", 1, 700, (15, 2, 3)),
    ("chr2_reverse", "placed", "cram_chr2", "-", 1601, 2700, (15, 2, 2)),
    ("repeat", "repeat", "cram_chr1", "+", 3001, 3201, (10, 3, 3)),
    ("foreign", "foreign", None, "+", 0, 0, (8, 2, 2)),
    ("half_foreign", "half_foreign", "cram_chr1", "+", 101, 2600, (4, 1, 1)),
    ("low_quality", "low_quality", "cram_chr1", "+", 101, 2600, (3, 1, 1)),
]

# Long reads that only the nanopore sample has: two parts of 300 bases from different
# sequences in one read. The aligner writes one record for each part.
#   name, first base of the part on cram_chr1, first base and strand of the part on cram_chr2
CHIMERIC = [
    ("chimeric_1", 400, 300, "+"),
    ("chimeric_2", 1200, 1800, "+"),
    ("chimeric_3", 2100, 2300, "-"),
    ("chimeric_4", 800, 100, "-"),
    ("chimeric_5", 1700, 2600, "+"),
]

# Samples: name, read type, read files, run tag, read sets of the run tag.
SAMPLES = [
    ("CRAM_SINGLE", "single", ["cram_A_R1.fastq.gz"], ""),
    ("CRAM_PAIRED", "paired", ["cram_A_R1.fastq.gz", "cram_A_R2.fastq.gz"], ""),
    ("CRAM_NANOPORE", "nanopore", ["cram_long.fastq.gz"], ""),
    ("CRAM_MERGED_1", "paired", ["cram_B_R1.fastq.gz", "cram_B_R2.fastq.gz"], "CRAM_MERGED"),
    ("CRAM_MERGED_2", "paired", ["cram_C_R1.fastq.gz", "cram_C_R2.fastq.gz"], "CRAM_MERGED"),
]

COMPLEMENT = str.maketrans("ACGT", "TGCA")
LOWEST_QUALITY = "#"


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def random_bases(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def random_qualities(rng, length, lowest, highest):
    """Return one quality character per base, for Phred values from lowest to highest."""
    return "".join(chr(33 + rng.randint(lowest, highest)) for _ in range(length))


def make_genome(rng):
    genome = {name: random_bases(rng, length) for name, length in SEQUENCES}
    source_name, source_start = REPEAT["from"]
    target_name, target_start = REPEAT["to"]
    copy = genome[source_name][source_start - 1:source_start - 1 + REPEAT["length"]]
    target = genome[target_name]
    genome[target_name] = target[:target_start - 1] + copy + target[target_start - 1 + REPEAT["length"]:]
    return genome


def make_fragments(rng, genome, set_index):
    """Return one dict per fragment of a read set: name, kind, bases, strand, places."""
    fragments = []
    for group, kind, sequence_name, strand, low, high, numbers in GROUPS:
        for index in range(numbers[set_index]):
            fragment = {"name": f"{group}_{index + 1}", "kind": kind, "strand": strand, "places": []}
            if kind == "foreign":
                fragment["bases"] = random_bases(rng, FRAGMENT_LENGTH)
            else:
                start = rng.randint(low, high)
                fragment["start"] = start
                fragment["sequence_name"] = sequence_name
                fragment["places"].append((sequence_name, start))
                if kind == "half_foreign":
                    fragment["bases"] = genome[sequence_name][start - 1:start - 1 + 200] + random_bases(rng, 100)
                else:
                    fragment["bases"] = genome[sequence_name][start - 1:start - 1 + FRAGMENT_LENGTH]
                if kind == "repeat":
                    shift = REPEAT["to"][1] - REPEAT["from"][1]
                    fragment["places"].append((REPEAT["to"][0], start + shift))
            fragments.append(fragment)
    return fragments


def read_places(fragment, which):
    """Return the expected places of a read of a fragment as (sequence, first base, strand).

    which is "first" (the first 100 bases of the transcript), "second" (its last 100
    bases, read from the other strand) or "long" (the whole fragment).
    """
    if fragment["kind"] == "foreign":
        return []
    forward = fragment["strand"] == "+"
    places = []
    for sequence_name, start in fragment["places"]:
        end = start + FRAGMENT_LENGTH - 1
        if which == "long":
            places.append((sequence_name, start, fragment["strand"]))
        elif which == "first":
            places.append((sequence_name, start, "+") if forward else (sequence_name, end - READ_LENGTH + 1, "-"))
        else:
            if fragment["kind"] == "half_foreign":
                return []
            places.append((sequence_name, end - READ_LENGTH + 1, "-") if forward else (sequence_name, start, "+"))
    return places


def write_gzip(path, text):
    """Write text as gzip without a time stamp or file name, so the md5 sum stays the same."""
    buffer = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, mtime=0) as handle:
        handle.write(text.encode("ascii"))
    with open(path, "wb") as out:
        out.write(buffer.getvalue())


def fastq_record(name_line, sequence, qualities):
    return f"@{name_line}\n{sequence}\n+\n{qualities}\n"


def make_short_read_set(rng, genome, set_index, letter):
    """Return the two FASTQ texts of a read set and the list of expected reads.

    An expected read is a dict: name as the aligner keeps it, mate (1 or 2), bases,
    qualities, places, kept (False when fastp removes it).
    """
    fragments = make_fragments(rng, genome, set_index)
    rng.shuffle(fragments)
    first_file, second_file, reads = [], [], []
    for number, fragment in enumerate(fragments, start=1):
        transcript = fragment["bases"] if fragment["strand"] == "+" else reverse_complement(fragment["bases"])
        first = transcript[:READ_LENGTH]
        second = reverse_complement(transcript[-READ_LENGTH:])
        if fragment["kind"] == "low_quality":
            first_qualities = second_qualities = LOWEST_QUALITY * READ_LENGTH
        else:
            first_qualities = random_qualities(rng, READ_LENGTH, 30, 40)
            second_qualities = random_qualities(rng, READ_LENGTH, 30, 40)
        if letter == "A":
            # The name of the fragment, with /1 and /2 at the end.
            name = fragment["name"]
            first_line, second_line = f"{name}/1", f"{name}/2"
        else:
            # As in files of the read archives: a numbered name, then a space and more text.
            name = f"CRAM{letter}.{number}"
            first_line, second_line = f"{name} {fragment['name']}/1", f"{name} {fragment['name']}/2"
        first_file.append(fastq_record(first_line, first, first_qualities))
        second_file.append(fastq_record(second_line, second, second_qualities))
        kept = fragment["kind"] != "low_quality"
        reads.append({"name": name, "mate": 1, "bases": first, "qualities": first_qualities,
                      "places": read_places(fragment, "first"), "kept": kept, "group": fragment["name"]})
        reads.append({"name": name, "mate": 2, "bases": second, "qualities": second_qualities,
                      "places": read_places(fragment, "second"), "kept": kept, "group": fragment["name"]})
    return "".join(first_file), "".join(second_file), reads, fragments


def make_long_reads(rng, genome, fragments):
    """Return the FASTQ text of the long reads and the list of expected reads.

    The long reads are the whole fragments of read set A, the low quality ones included,
    and the chimeric reads.
    """
    records, reads = [], []
    for fragment in fragments:
        transcript = fragment["bases"] if fragment["strand"] == "+" else reverse_complement(fragment["bases"])
        if fragment["kind"] == "low_quality":
            qualities = LOWEST_QUALITY * len(transcript)
        else:
            qualities = random_qualities(rng, len(transcript), 8, 40)
        places = read_places(fragment, "long")
        reads.append({"name": fragment["name"], "mate": 0, "bases": transcript, "qualities": qualities,
                      "places": places, "kept": True, "group": fragment["name"],
                      "records": max(1, len(places))})
        records.append((fragment["name"], transcript, qualities))
    for name, first_start, second_start, second_strand in CHIMERIC:
        first_part = genome["cram_chr1"][first_start - 1:first_start - 1 + FRAGMENT_LENGTH]
        second_part = genome["cram_chr2"][second_start - 1:second_start - 1 + FRAGMENT_LENGTH]
        if second_strand == "-":
            second_part = reverse_complement(second_part)
        bases = first_part + second_part
        qualities = random_qualities(rng, len(bases), 8, 40)
        reads.append({"name": name, "mate": 0, "bases": bases, "qualities": qualities,
                      "places": [("cram_chr1", first_start, "+"), ("cram_chr2", second_start, second_strand)],
                      "kept": True, "group": name, "records": 2, "chimeric": True})
        records.append((name, bases, qualities))
    order = list(range(len(records)))
    rng.shuffle(order)
    text = "".join(fastq_record(*records[index]) for index in order)
    return text, reads


def digest_of_reads(reads):
    """md5 of the sorted lines name, mate, bases, qualities of the reads that the aligner gets."""
    lines = sorted(f"{read['name']}\t{read['mate']}\t{read['bases']}\t{read['qualities']}\n" for read in reads)
    return hashlib.md5("".join(lines).encode("ascii")).hexdigest()


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    for folder in ("genome", "reads", "probes"):
        os.makedirs(os.path.join(here, folder), exist_ok=True)
    rng = random.Random(SEED)

    genome = make_genome(rng)

    def write_fasta(path, sequences):
        with open(path, "w") as out:
            for name, _length in SEQUENCES:
                out.write(f">{name}\n")
                for offset in range(0, len(sequences[name]), 60):
                    out.write(sequences[name][offset:offset + 60] + "\n")

    write_fasta(os.path.join(here, "genome", "cram_genome.fa"), genome)
    with open(os.path.join(here, "genome", "cram_annotation.gtf"), "w") as out:
        for name, sequence_name, first, last, strand in GENES:
            attributes = f'transcript_id "{name}.1"; gene_id "{name}";'
            for feature, frame in (("transcript", "."), ("exon", "."), ("CDS", "0")):
                out.write(f"{sequence_name}\tPrediction\t{feature}\t{first}\t{last}\t.\t{strand}\t{frame}\t{attributes}\n")

    expected = {}  # run tag -> list of expected reads
    set_a_fragments = None
    for set_index, letter in enumerate("ABC"):
        first_text, second_text, reads, fragments = make_short_read_set(rng, genome, set_index, letter)
        write_gzip(os.path.join(here, "reads", f"cram_{letter}_R1.fastq.gz"), first_text)
        write_gzip(os.path.join(here, "reads", f"cram_{letter}_R2.fastq.gz"), second_text)
        if letter == "A":
            set_a_fragments = fragments
            expected["CRAM_PAIRED"] = reads
            # The single-end sample holds the first read file alone. bowtie2 keeps the
            # whole first word of the name line of an unpaired read, /1 included.
            expected["CRAM_SINGLE"] = [dict(read, mate=0, name=f"{read['name']}/1") for read in reads if read["mate"] == 1]
        else:
            expected.setdefault("CRAM_MERGED", []).extend(reads)
    long_text, long_reads = make_long_reads(rng, genome, set_a_fragments)
    write_gzip(os.path.join(here, "reads", "cram_long.fastq.gz"), long_text)
    expected["CRAM_NANOPORE"] = long_reads

    # The second genome of the probe "other reference": the same names and lengths, other bases.
    other = {name: random_bases(rng, length) for name, length in SEQUENCES}
    write_fasta(os.path.join(here, "probes", "other_reference.fa"), other)

    def md5(name):
        with open(os.path.join(here, "reads", name), "rb") as handle:
            return hashlib.md5(handle.read()).hexdigest()

    with open(os.path.join(here, "samples_cram.csv"), "w") as out:
        out.write("sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag\n")
        for sample, read_type, files, run_tag in SAMPLES:
            paths = [f"tests/test_cram/reads/{name}" for name in files]
            sums = [md5(name) for name in files]
            if len(files) == 1:
                paths.append("")
                sums.append("")
            out.write(f"{sample},{read_type},local,{paths[0]},{paths[1]},{sums[0]},{sums[1]},{run_tag}\n")

    with open(os.path.join(here, "expected_records.tsv"), "w") as records_out, \
            open(os.path.join(here, "expected_places.tsv"), "w") as places_out:
        records_out.write("run_tag\treads_in_the_input\treads_removed_by_fastp\treads\tplaced_reads\treads_without_place\t"
                          "secondary_records\tsupplementary_records\trecords\tmd5_of_the_sorted_reads\n")
        places_out.write("run_tag\tname\tmate\trecords\tplaces\n")
        for run_tag in ("CRAM_SINGLE", "CRAM_PAIRED", "CRAM_NANOPORE", "CRAM_MERGED"):
            reads = expected[run_tag]
            kept = [read for read in reads if read["kept"]]
            placed = [read for read in kept if read["places"]]
            secondary = supplementary = 0
            if run_tag == "CRAM_NANOPORE":
                # minimap2 writes one record more for the second place of a read from the
                # repeat (secondary) and for the second part of a chimeric read (supplementary).
                secondary = sum(1 for read in kept if not read.get("chimeric") and len(read["places"]) == 2)
                supplementary = sum(1 for read in kept if read.get("chimeric"))
            records_out.write(
                f"{run_tag}\t{len(reads)}\t{len(reads) - len(kept)}\t{len(kept)}\t{len(placed)}\t{len(kept) - len(placed)}\t"
                f"{secondary}\t{supplementary}\t{len(kept) + secondary + supplementary}\t{digest_of_reads(kept)}\n")
            for read in sorted(kept, key=lambda read: (read["name"], read["mate"])):
                places = ",".join(f"{name}:{start}:{strand}" for name, start, strand in read["places"]) or "none"
                # bowtie2 writes one record per read. minimap2 writes one per place.
                records = read.get("records", 1)
                places_out.write(f"{run_tag}\t{read['name']}\t{read['mate']}\t{records}\t{places}\n")

    print(f"Wrote the genome, 7 read files, {len(SAMPLES)} samples and the expected tables to {here}")


if __name__ == "__main__":
    main()
