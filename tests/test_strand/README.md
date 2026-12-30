# Strand test

This test checks the settings `strandedness` and `strand_check` on synthetic data. It runs
the whole pipeline with `strandedness` 0, 1 and 2 and compares every count table with
counts that follow from how the reads were made. It also checks that files and results of
earlier runs do not give wrong counts.

Words used here: a **run tag** is the name of a results folder, a sample name or the name of
a merged group. The **strand folder** is `strand/` in the results of a run tag. The **sample
marker** is `copy_complete.txt` of a run tag, and the **project marker** is
`copy_complete_all.txt`. The **records** are what Snakemake keeps of earlier runs in
`.snakemake`.

## Run it

From the root of the repository:

```bash
bash tests/test_strand/run_strand_test.sh --use-conda
```

The script passes its arguments on to Snakemake. Leave `--use-conda` out when the tools of
the pipeline are on the PATH, for example inside the container. The runs take a few
minutes together. They use a copy of the workflow, so the records of the checkout stay as
they are.

With `--use-conda` the environments go to `.snakemake/conda` of the checkout, so later runs
and the probes use them again. Add `--conda-prefix` with an absolute path to use another
folder.

The output goes to `tests/test_strand/test_out`, and the script empties that folder first.
Set `STRAND_TEST_OUT` to use another folder. The script then makes a new folder inside it
and leaves everything else there as it is.

The script ends with `Strand test: passed` and exit code 0, or with `Strand test: FAILED`
and exit code 1. Every check prints one line that starts with `PASS` or `FAIL`.

| Step | What it checks |
|------|----------------|
| `test_strand_settings.py` | The two settings and the strand call, without a pipeline run |
| Dry run with `strandedness=3` | The workflow stops at the start and names the three values |
| Run with `strandedness=0`, `strand_check=False` | Counts expected with `-s 0`. No `strand` folder |
| Run with `strandedness=1`, `strand_check=True` | Counts expected with `-s 1`. Strand check tables and summary |
| Run with `strandedness=2`, `strand_check=True` | Counts expected with `-s 2`. Strand check tables and summary |
| Run with `strandedness=0`, `strand_check=True` on the finished results of the first run | Every sample gets its strand folder. The main count tables stay as they were. A further run has nothing to do |
| `test_strand_tools.py` | A selection with part of a merged group, a kept merge of one member, and kept counts of another strandedness stop the workflow. After the advice of the message the counts are right. A missing RPKM table in the processing folder is made again in one run |

For each sample and run, `check_strand_counts.py` compares the table of all reads, the
table of unique reads, the RPKM table and the record of the setting in
`copy_complete.txt`. Every read of the test data has one place in the genome, so the
table of unique reads holds the same counts as the table of all reads.

## Tests that need no pipeline tools

These scripts need Snakemake but none of the pipeline tools. They start the workflow in
temporary copies, with placeholder files in the place of real results. The last two start
no workflow. The GitHub workflow for
pull requests runs all of them.

```bash
python tests/test_strand/test_partial_selection.py
python tests/test_strand/test_kept_processing.py
python tests/test_strand/test_count_threshold.py
python tests/test_strand/test_gff_annotation.py
python tests/test_strand/test_changed_annotation.py
python tests/test_strand/test_strand_resume.py
python tests/test_strand/test_strand_copy.py
python tests/test_strand/test_nanopore_command.py
python tests/test_strand/test_output_folders.py
python tests/test_strand/test_workflow_steps.py
```

| Script | What it checks |
|--------|----------------|
| `test_partial_selection.py` | `selected_samples` must hold all members of a merged group or none |
| `test_kept_processing.py` | Merged alignments of other samples and counts of another strandedness in the processing folder stop the workflow. So does a count table whose first line does not hold a whole featureCounts command |
| `test_count_threshold.py` | Unique counts of another `min_mapping_quality` in the results or in the processing folder stop the workflow at the start, for each read type. After each way that the message names, the workflow goes on. An unchanged threshold stops no run |
| `test_gff_annotation.py` | Every counting job, and the job that copies the annotation to the results, waits until a `.gff` or `.gff3` file has been converted to GTF. This holds for each read type and for a run with all of them. Finished results are not counted again. The check reads the plan of Snakemake and does not run `gffread` |
| `test_changed_annotation.py` | Finished counts that were made with another annotation stop the workflow, also for samples that it would skip. A change that featureCounts does not read stops nothing. After each way that the message names, the workflow goes on. Kept counts of another annotation in the processing folder are made again, also the tables of the strand check. They never replace finished results. A GFF file is compared after the conversion, at the start or in the job that converts it. Without `gffread` the start uses a kept conversion only for the GFF file that it was made from. After each switch between two annotations with the same name, the counting reads the right one. When the annotation cannot be copied, the workflow stops |
| `test_strand_resume.py` | Finished samples without a strand folder are processed again, also without records. A strand folder with missing or empty files stops the workflow. Count tables in the results stop it too, when the run would replace them and they were made with another strandedness, disagree or have an unreadable first line. The same holds for a finished run tag whose sample marker or strand summary is asked for by name, also when its samples are not selected. With the strandedness of the results such a target is copied again. Such a stop changes no file, also with `--dry-run` and `--unlock`. Only the folders and the log that Snakemake itself writes to `.snakemake` are new, and the reference files after a cleanup of the processing folder. After each way that the message names, the workflow goes on. The way with the old strandedness brings a lost result back, with the strand check on and off. The process of a job does not stop on tables that the running workflow replaces. A missing RPKM table in the processing folder is made again, although the flag of the RPKM step exists |
| `test_strand_copy.py` | The copy to the results replaces no result when a strand file or a count table is unusable. Its message says which files of an earlier run stay and which are gone, and the next run writes the missing ones again. A copy that is killed at any step before the strand summary gets its name is finished by the next run. The copy publishes only the count tables that it tested, and leaves other files and folders in the strand folder as they are. It replaces only files and links at the temporary names, which end with `.part`, and a folder at such a name stops it before it replaces anything. The project copy replaces a write-protected annotation that an earlier run left in the results |
| `test_nanopore_command.py` | The minimap2 command for nanopore reads holds the options of earlier versions, one thread option with the threads of the job, and the read group of the sample. The log of the job gets the same command. A config file that still holds `nanopore_preset`, a setting that the workflow never used, builds the same command. minimap2 gets the read group as one word |
| `test_output_folders.py` | `run_strand_test.sh` and `probes/run_probes.sh` remove only what they made, do not copy the output of earlier runs, and keep the conda environments in one place. The probes end with exit code 1 when a probe gave an unexpected result, or when an output or the summary cannot be written. They never read the output of an earlier run as a new result |
| `test_workflow_steps.py` | A test that fails in the middle of a step of the GitHub workflows makes the step fail. Shell functions take the place of the programs, so this check does not run the steps themselves |

A script runs only the checks whose names you give, for example
`python tests/test_strand/test_strand_copy.py test_the_copy_replaces_the_results_and_adds_the_strand_files`.
`workflow_copy.py` holds the shared helpers. It sets the file times of the copy, because
Snakemake also runs a job when an input is newer than its output.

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
copy and expects it to fail. `probes/output/` holds the output of each probe. The copies go
to a new temporary folder. Set `PROBE_WORK` to have that folder made inside another one.

The workflow refuses to copy count tables that were made with another strandedness than the
requested one. The first three probes take that test out, so that the pipeline finishes and
the checks of the counts must find the wrong tables.

| Probe | Change to the copy | Checks that fail | Failed checks |
|-------|--------------------|------------------|---------------|
| `strand_option_ignored` | The counting rules never get `-s` | The count and RPKM tables of every sample in the runs with `strandedness` 1 and 2. The check of kept counts in `test_strand_tools.py` | 31 |
| `strand_values_exchanged` | `strandedness` 1 gives `-s 2`, and 2 gives `-s 1` | The same tables and the same check | 31 |
| `single_rule_without_option` | The paired-end rules get `-s`, the single-end rules do not | The count and RPKM tables of the single-end and nanopore samples. The paired-end samples pass. The check of kept counts in `test_strand_tools.py` | 19 |
| `strand_check_tables_exchanged` | The strand check writes the `-s 2` counts into the `_s1` table and the other way round | The two strand check tables and the strand summary of every sample, in the three runs with `strand_check` on | 45 |
| `strand_summary_not_requested` | The workflow neither asks for the strand summary nor declares it as an output | The strand tables and the strand summary of every sample in the run that turns `strand_check` on for finished results. The further run after it. The check of a missing RPKM table in `test_strand_tools.py` | 17 |
| `unchanged` | Nothing | None: the test passes on an unchanged copy | 0 |

`probes/output/summary.txt` has one line per probe. The stored output comes from a run
inside the container `mtinti/rna_seq` (featureCounts 2.1.1), without `--use-conda`.
