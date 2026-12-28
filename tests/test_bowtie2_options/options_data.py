"""Synthetic reads whose alignment depends on the mode of bowtie2.

make_data writes the genome, the annotation, the read files and the sample sheet into a folder. A fixed
random seed gives the same bytes each time. The expected counts follow from how the reads are made, not
from a run of the pipeline. README.md in this folder explains the design.
"""
import gzip
import hashlib
import os
import random

READ_LENGTH = 100
FRAGMENT_LENGTH = 300
TAIL_LENGTH = 30

# Genes: name, sequence, first base, last base. All are on the forward strand.
GENES = [("gene_plain", "chr1", 501, 2500), ("gene_tail", "chr1", 3001, 5000), ("gene_near", "chr1", 6001, 8000),
         ("gene_near_copy", "chr2", 1001, 3000), ("gene_far", "chr2", 4001, 6000)]
LENGTHS = {"chr1": 9000, "chr2": 9000}

# Fragments of each kind in the read sets A, B and C
#   plain  the reads match the genome
#   tail   the last 30 bases of each read differ from the genome at every base
#   near   the reads match gene_near, and gene_near_copy has one other base in each read
#   far    the two reads of the pair are 1000 bases further apart than the other pairs
KINDS = {"plain": (20, 5, 6), "tail": (7, 2, 3), "near": (6, 2, 2), "far": (4, 1, 1)}
PLACES = {"plain": ("chr1", 501, 2500), "tail": ("chr1", 3001, 5000), "near": ("chr1", 6001, 8000), "far": ("chr2", 4001, 6000)}

# Sample, read type, read set and run tag
SAMPLES = [("OPTIONS_SINGLE", "single", "A", ""), ("OPTIONS_PAIRED", "paired", "A", ""),
           ("OPTIONS_MERGED_1", "paired", "B", "OPTIONS_MERGED"), ("OPTIONS_MERGED_2", "paired", "C", "OPTIONS_MERGED")]
SETS_OF_RUN_TAGS = {"OPTIONS_SINGLE": "A", "OPTIONS_PAIRED": "A", "OPTIONS_MERGED": "BC"}

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def expected_counts(run_tag, end_to_end, min_mapping_quality, unique):
    """Return {gene: count} of a run tag. A single read and a pair both count once."""
    number = {kind: sum(numbers["ABC".index(name)] for name in SETS_OF_RUN_TAGS[run_tag]) for kind, numbers in KINDS.items()}
    # A read of the kind near has a second place that is almost as good. bowtie2 gives it the mapping
    # quality 11 in local mode and 6 in end-to-end mode.
    near_counts = not unique or (6 if end_to_end else 11) >= min_mapping_quality
    return {"gene_plain": number["plain"], "gene_tail": 0 if end_to_end else number["tail"],
            "gene_near": number["near"] if near_counts else 0, "gene_near_copy": 0, "gene_far": number["far"]}


def make_genome(rng):
    genome = {name: [rng.choice("ACGT") for _ in range(length)] for name, length in LENGTHS.items()}
    # gene_near_copy is gene_near with another base at every 100th place, so each read covers one of them.
    genome["chr2"][1000:3000] = genome["chr1"][6000:8000]
    for place in range(1050, 3000, READ_LENGTH):
        genome["chr2"][place] = genome["chr2"][place].translate(COMPLEMENT)
    return {name: "".join(bases) for name, bases in genome.items()}


def make_reads(rng, genome, set_name):
    """Return the lines of the two read files of a read set"""
    files = ([], [])
    for kind, numbers in KINDS.items():
        sequence, first, last = PLACES[kind]
        length = FRAGMENT_LENGTH + (1000 if kind == "far" else 0)
        for index in range(numbers["ABC".index(set_name)]):
            start = rng.randint(first, last - length + 1)
            fragment = genome[sequence][start - 1:start - 1 + length]
            for number, bases in enumerate((fragment, fragment.translate(COMPLEMENT)[::-1])):
                read = bases[:READ_LENGTH]
                if kind == "tail":
                    read = read[:-TAIL_LENGTH] + read[-TAIL_LENGTH:].translate(COMPLEMENT)
                files[number].append(f"@{kind}_{set_name}{index + 1}/{number + 1}\n{read}\n+\n{'I' * READ_LENGTH}\n")
    return files


def make_data(folder):
    """Write the data and return the settings of the workflow that name them. The paths are absolute."""
    rng = random.Random(20261228)
    os.makedirs(folder, exist_ok=True)
    genome = make_genome(rng)
    paths = {name: os.path.join(folder, name) for name in ("options_genome.fa", "options_annotation.gtf", "samples_options.csv")}
    with open(paths["options_genome.fa"], "w") as out:
        for name, bases in genome.items():
            out.write(f">{name}\n" + "".join(f"{bases[start:start + 60]}\n" for start in range(0, len(bases), 60)))
    with open(paths["options_annotation.gtf"], "w") as out:
        for gene, sequence, first, last in GENES:
            for feature in ("gene", "transcript", "exon", "CDS"):
                transcript = "" if feature == "gene" else f' transcript_id "{gene}.1";'
                out.write(f'{sequence}\ttest\t{feature}\t{first}\t{last}\t.\t+\t{"0" if feature == "CDS" else "."}\tgene_id "{gene}";{transcript}\n')
    reads = {}
    for set_name in "ABC":
        reads[set_name] = []
        for number, records in enumerate(make_reads(rng, genome, set_name)):
            path = os.path.join(folder, f"options_{set_name}_R{number + 1}.fastq.gz")
            with open(path, "wb") as out:
                out.write(gzip.compress("".join(records).encode(), mtime=0))
            with open(path, "rb") as handle:
                reads[set_name].append((path, hashlib.md5(handle.read()).hexdigest()))
    with open(paths["samples_options.csv"], "w") as out:
        out.write("sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag\n")
        for sample, read_type, set_name, run_tag in SAMPLES:
            (first, first_sum), (second, second_sum) = reads[set_name] if read_type == "paired" else (reads[set_name][0], ("", ""))
            out.write(f"{sample},{read_type},local,{first},{second},{first_sum},{second_sum},{run_tag}\n")
    return {"reference_fasta": paths["options_genome.fa"], "gtf_file": paths["options_annotation.gtf"], "samples_csv": paths["samples_options.csv"]}
