# Strand test

This test checks the settings `strandedness` and `strand_check` on synthetic data. It runs
the whole pipeline with `strandedness` 0, 1 and 2 and compares every count table with
counts that follow from how the reads were made.

## Run it

From the root of the repository:

```bash
bash tests/test_strand/run_strand_test.sh --use-conda
```

The script passes its arguments on to Snakemake. Leave `--use-conda` out when the tools of
the pipeline are on the PATH, for example inside the container. The three runs take a few
minutes together. The output goes to `tests/test_strand/test_out`.

The script ends with `Strand test: passed` and exit code 0, or with `Strand test: FAILED`
and exit code 1. Every check prints one line that starts with `PASS` or `FAIL`.

| Step | What it checks |
|------|----------------|
| `test_strand_settings.py` | The two settings and the strand call, without a pipeline run |
| Dry run with `strandedness=3` | The workflow stops at the start and names the three values |
| Run with `strandedness=0`, `strand_check=False` | Counts expected with `-s 0`. No `strand` folder |
| Run with `strandedness=1`, `strand_check=True` | Counts expected with `-s 1`. Strand check tables and summary |
| Run with `strandedness=2`, `strand_check=True` | Counts expected with `-s 2`. Strand check tables and summary |

For each sample and run, `check_strand_counts.py` compares the table of all reads, the
table of unique reads, the RPKM table and the record of the setting in
`copy_complete.txt`. Every read of the test data has one place in the genome, so the
table of unique reads holds the same counts as the table of all reads.

## The data

`make_strand_test_data.py` writes all files of this folder from a list of fragment groups
and a fixed random seed. Run it again only to change the design: it rewrites the read
files, the sample sheet and the two expected tables.

The genome is one random sequence of 6,000 bases. The annotation has six genes:

| Gene | First base | Last base | Strand | Note |
|------|-----------|-----------|--------|------|
| geneA | 301 | 900 | + | |
| geneB | 1301 | 1900 | - | |
| geneC | 2301 | 3300 | + | shares bases 2901 to 3300 with geneD |
| geneD | 2901 | 3900 | - | |
| geneE | 4301 | 4900 | + | touches geneF |
| geneF | 4901 | 5500 | - | |

A fragment is 300 bases long and comes from a transcript on a known strand. Its reads are
the first and the last 100 bases.

| Fragment group | Strand of the transcript | Fragments | Where |
|----------------|--------------------------|-----------|-------|
| geneA_sense | + | 30 | inside geneA |
| geneA_antisense | - | 2 | inside geneA |
| geneB_sense | - | 24 | inside geneB |
| geneB_antisense | + | 1 | inside geneB |
| geneC_only | + | 20 | in the part of geneC that geneD does not cover |
| geneD_only | - | 16 | in the part of geneD that geneC does not cover |
| geneCD_shared_from_geneC | + | 3 | inside the part that geneC and geneD share |
| geneCD_shared_from_geneD | - | 2 | inside the part that geneC and geneD share |
| geneE_sense | + | 14 | inside geneE |
| geneF_sense | - | 10 | inside geneF |
| geneE_into_geneF | + | 2 | left 100 bases in geneE, right 100 bases in geneF |
| between_genes | + | 3 | outside every gene |

Three read files hold the 127 fragments:

- `reads/strand_R1.fastq.gz`: the first 100 bases of the transcript, on its strand.
- `reads/strand_R2.fastq.gz`: the last 100 bases of the transcript, on the opposite strand.
- `reads/strand_long.fastq.gz`: the whole fragment as one read, on the strand of the transcript.

Five samples use them:

| Sample | Read type | Files | The counted read is |
|--------|-----------|-------|---------------------|
| STRAND_PAIRED_SENSE | paired | R1, R2 | on the strand of the transcript |
| STRAND_PAIRED_ANTISENSE | paired | R2, R1 (exchanged) | on the opposite strand, as in a dUTP library |
| STRAND_SINGLE_SENSE | single | R1 | on the strand of the transcript |
| STRAND_SINGLE_ANTISENSE | single | R2 | on the opposite strand |
| STRAND_NANOPORE_SENSE | nanopore | long | on the strand of the transcript |

## How the expected counts follow from the design

The rule of featureCounts, as the pipeline calls it (`-O`, so a read counts for every gene
that it overlaps):

- A read overlaps a gene when it shares at least one base with it. For a pair, either
  read may overlap. The 100 bases between the two reads of a pair do not count.
- With `-s 0` the read counts for every gene that it overlaps.
- With `-s 1` it counts only for genes on the strand of the read. For a pair, the strand
  of the first read decides.
- With `-s 2` it counts only for genes on the opposite strand.

Applied to the groups, for a sample whose counted read is on the strand of the transcript:

- geneA: 30 sense and 2 antisense fragments. 32 with `-s 0`, 30 with `-s 1`, 2 with `-s 2`.
- geneB: 24 sense and 1 antisense. 25, 24, 1.
- geneC: 20 of its own, and the 5 fragments in the shared part, of which 3 are on its
  strand. 25, 23, 2.
- geneD: 16 of its own, and the 5 fragments in the shared part, of which 2 are on its
  strand. 21, 18, 3.
- geneE: 14 of its own and the 2 fragments that run on into geneF. 16, 16, 0.
- geneF: 10 of its own. The 2 fragments from geneE reach it with their right end, on the
  strand opposite to geneF. 12, 10, 2.

The two fragments that run from geneE into geneF make the sample types differ. A pair and
a long read cover both genes. The single-end sample made from R1 holds only the left end,
which is in geneE. The single-end sample made from R2 holds only the right end, which is
in geneF.

For the two samples whose counted read is on the opposite strand, the counts of `-s 1`
and `-s 2` change places.

`expected_counts.tsv` holds the full table. `make_strand_test_data.py` writes it from the
places and strands of the fragments, not from any output of the pipeline:

| Sample | `-s` | geneA | geneB | geneC | geneD | geneE | geneF |
|--------|------|-------|-------|-------|-------|-------|-------|
| STRAND_PAIRED_SENSE | 0 | 32 | 25 | 25 | 21 | 16 | 12 |
| STRAND_PAIRED_SENSE | 1 | 30 | 24 | 23 | 18 | 16 | 10 |
| STRAND_PAIRED_SENSE | 2 | 2 | 1 | 2 | 3 | 0 | 2 |
| STRAND_PAIRED_ANTISENSE | 0 | 32 | 25 | 25 | 21 | 16 | 12 |
| STRAND_PAIRED_ANTISENSE | 1 | 2 | 1 | 2 | 3 | 0 | 2 |
| STRAND_PAIRED_ANTISENSE | 2 | 30 | 24 | 23 | 18 | 16 | 10 |
| STRAND_SINGLE_SENSE | 0 | 32 | 25 | 25 | 21 | 16 | 10 |
| STRAND_SINGLE_SENSE | 1 | 30 | 24 | 23 | 18 | 16 | 10 |
| STRAND_SINGLE_SENSE | 2 | 2 | 1 | 2 | 3 | 0 | 0 |
| STRAND_SINGLE_ANTISENSE | 0 | 32 | 25 | 25 | 21 | 14 | 12 |
| STRAND_SINGLE_ANTISENSE | 1 | 2 | 1 | 2 | 3 | 0 | 2 |
| STRAND_SINGLE_ANTISENSE | 2 | 30 | 24 | 23 | 18 | 14 | 10 |
| STRAND_NANOPORE_SENSE | 0 | 32 | 25 | 25 | 21 | 16 | 12 |
| STRAND_NANOPORE_SENSE | 1 | 30 | 24 | 23 | 18 | 16 | 10 |
| STRAND_NANOPORE_SENSE | 2 | 2 | 1 | 2 | 3 | 0 | 2 |

## The strand summary

With `strand_check` on, each sample gets `strand/strand_summary.tsv`. The summary of
featureCounts counts a read once, also when it counts for two genes.
`expected_strand_summary.tsv` holds the expected line of each sample:

| Sample | Assigned with `-s 1` | Assigned with `-s 2` | Share with `-s 2` | Call |
|--------|----------------------|----------------------|-------------------|------|
| STRAND_PAIRED_SENSE | 121 | 10 | 0.0763 | stranded, first read sense |
| STRAND_PAIRED_ANTISENSE | 10 | 121 | 0.9237 | stranded, first read antisense (dUTP method) |
| STRAND_SINGLE_SENSE | 121 | 8 | 0.0620 | stranded, first read sense |
| STRAND_SINGLE_ANTISENSE | 10 | 119 | 0.9225 | stranded, first read antisense (dUTP method) |
| STRAND_NANOPORE_SENSE | 121 | 10 | 0.0763 | stranded, first read sense |

For STRAND_PAIRED_SENSE: 121 fragments lie in a gene of their own strand (all but the 3
antisense fragments and the 3 between genes). 10 fragments reach a gene of the opposite
strand: 3 antisense, 5 in the shared part of geneC and geneD, and 2 that run into geneF.

## Probes: the test fails when the strand option is wrong

`probes/run_probes.sh` changes a copy of the workflow in one place, runs the test on the
copy and expects it to fail. `probes/output/` holds the output of each probe.

| Probe | Change to the copy | Checks that fail | Failed checks |
|-------|--------------------|------------------|---------------|
| `strand_option_ignored` | The counting rules never get `-s` | The count and RPKM tables of every sample in the runs with `strandedness` 1 and 2 | 30 |
| `strand_values_exchanged` | `strandedness` 1 gives `-s 2`, and 2 gives `-s 1` | The same tables | 30 |
| `single_rule_without_option` | The paired-end rules get `-s`, the single-end rules do not | The count and RPKM tables of the single-end and nanopore samples. The paired-end samples pass | 18 |
| `strand_check_tables_exchanged` | The strand check writes the `-s 2` counts into the `_s1` table and the other way round | The two strand check tables and the strand summary of every sample | 30 |
| `unchanged` | Nothing | None: the test passes on an unchanged copy | 0 |

`probes/output/summary.txt` has one line per probe. The stored output comes from a run
inside the container `mtinti/rna_seq` (featureCounts 2.1.1), without `--use-conda`.
