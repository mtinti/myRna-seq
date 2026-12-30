# VSG meta-analysis: runs and experiment tables

This folder lists the sequencing runs of a meta-analysis of published RNA-seq experiments on the control of VSG
expression in *Trypanosoma brucei*, and says which runs are compared with which. The runs are counted with this
pipeline and the reference genome in `reference/tb927_plus_427_v1.0/`.

The tables are a copy of version 2 of the analysis, made on 29 December 2026. They are still under review and will be
refreshed before the release.

## Files

| File | Content |
|---|---|
| `samples.csv` | The sample sheet of the pipeline for all 385 runs: 379 short-read runs, then 6 Nanopore runs. |
| `config_vsg_meta_analysis.yaml` | The configuration file of the pipeline for these runs. |
| `runs.tsv` | One row for each of the 385 runs: its study, kind of reads, source, bases, read length, and the comparisons that use it. |
| `experiment_table.tsv` | One row for each of the 56 factors of the figure: the factor, its publication, and its control and treatment runs. |
| `experiment_table_all_comparisons.tsv` | The same for all 79 comparisons of these factors, for example every time point of a series. |
| `MD5SUMS` | The checksums of the sample sheet, of `runs.tsv` and of the two experiment tables. |

## How to count the runs

These steps follow `CLUSTER_SLURM_INSTRUCTIONS.md`, which explains each setting. We ran them on a Slurm cluster with
the image `mtinti/rna_seq:2026-12-27`.

1. Set up the workflow, the image and your cluster as sections 3a to 3c of the Slurm instructions say.
2. Unzip and check the reference genome (`reference/tb927_plus_427_v1.0/README.md`, steps 1 and 2). Then make its
   index once, as section 3d of the Slurm instructions says. The CRAM files need the file `.fai` that this step
   writes.
3. Set the values that are the same for all runs:

   ```bash
   cd /path/to/myRna-seq
   mkdir -p logs/slurm
   export IMAGE=/path/to/rna_seq_2026-12-27.sif
   export SAMPLES_CSV=studies/vsg_meta_analysis/samples.csv
   export REFERENCE_FASTA=reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.fa
   export GTF_FILE=reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.gtf
   export RESULTS_DIR=results_vsg_meta_analysis
   export DOWNLOAD=1
   export GATE_SLOTS=8
   export EXPECTED_FEATURES=8963
   bash submit_snakemake_slurm_array.sh --tasks
   ```

   The last command lists 385 tasks. Tasks 1 to 379 are the short-read runs and tasks 380 to 385 the Nanopore runs.
   `DOWNLOAD=1` makes each task download its read files and try again when the archive refuses a request. Without
   it, a task failed after 19 seconds on our cluster.

4. Submit one task first, then the others. The two groups of runs have their own configuration file:

   ```bash
   # the 379 short-read runs: bowtie2 end-to-end, mapping quality 10
   export CONFIGFILE=studies/vsg_meta_analysis/config_vsg_meta_analysis.yaml
   sbatch --array=1 --cpus-per-task=16 --mem=64G submit_snakemake_slurm_array.sh
   sbatch --array=2-379%24 --cpus-per-task=16 --mem=64G submit_snakemake_slurm_array.sh

   # the 6 Nanopore runs: minimap2, mapping quality 60
   export CONFIGFILE=studies/vsg_meta_analysis/config_vsg_meta_analysis_nanopore.yaml
   sbatch --array=380-385 --cpus-per-task=16 --mem=64G submit_snakemake_slurm_array.sh
   ```

   Both configuration files write a CRAM file for each run and remove the BAM file after the CRAM file passed its
   checks.

What we measured in tests of single runs, with 16 CPUs for a task:

| Kind of run | Time of a task | Highest memory, as Slurm reports it |
|---|---|---|
| Single-end, 50 bases | 5 minutes | 3.5 G |
| Paired-end, 100 bases, from the European Nucleotide Archive | 79 minutes | 36.7 G |
| Paired-end, from the Sequence Read Archive | 199 minutes | 40.0 G, the limit that we had set |
| Nanopore, 0.3 to 2.1 gigabases | 3 to 31 minutes | 3.4 to 13.5 G |

The count tables of the single-end run and of the two paired-end runs equal those of an earlier run of the same
samples at all 8,963 features. All CRAM files passed their checks.

- **Memory.** The default of the job script, `--mem=24G`, is too low for a paired-end run. One paired-end test
  reached the 40 G that we had set for it, so the commands above ask for 64 G.
- **Disk.** A task works in `/tmp` of its node and needs about ten times the size of its read files there while it
  runs. Slurm does not know how much space a node has. Leave out nodes with a small `/tmp` with `--exclude`, and
  limit the tasks that run at the same time so that the tasks of one node fit. The `%24` above is an example and
  not a tested value. Section 9 of the Slurm instructions describes the other choice, a work folder on the shared
  file system.
- **Runs from the Sequence Read Archive.** The 30 runs with the source `sra_paired` are tasks of the sheet like the
  others. The pipeline fetches them itself, and a task needs about two hours before the alignment starts.

The sample sheet has one line for each run, and the name of a sample is its run accession.

- 355 runs come from the European Nucleotide Archive, with the md5 sum of each read file: 349 short-read runs and
  the 6 Nanopore runs.
- 30 paired-end runs of the study PRJNA784098 come from the Sequence Read Archive (`sra_paired`). The European
  Nucleotide Archive holds one read file for each of these runs, which does not give the pairs.

## How the tables fit together

A row of an experiment table names its runs in the columns `control_runs` and `treatment_runs`.

- A comma and a space separate samples: `SRR1, SRR2` are two samples.
- A plus sign joins the runs of one sample: `SRR1+SRR2` is one sample that was sequenced in two runs. Add the counts
  of these runs before you compute a value.

`runs.tsv` gives the other direction. Its columns `in_experiment_table` and `in_all_comparisons` name each comparison
that uses the run, with the role of the run, for example `RBP10_2_RNAi15:treatment`. A control run can serve several
comparisons.

Three control runs are in the archive under two accessions each, with the same reads: SRR10871270 and SRR11449135,
SRR10871271 and SRR11449136, SRR10871272 and SRR11449137. Both accessions of each pair are in the tables, because
different comparisons name them.

## Columns of the experiment tables

| Column | Content |
|---|---|
| `factor` | The protein, drug or condition that the experiment changes. |
| `factor_kind` | `tested factor`, or `control factor` when the publication reports no broad effect on VSGs or expression sites. |
| `gene_name`, `gene_id` | The targeted gene and its TREU927 id, when there is one. |
| `pmid`, `doi`, `title` | The publication. |
| `claim_kind`, `claim`, `claim_quote` | What the publication reports for the factor, in short, and in its own words. |
| `paper_comparison`, `departs_from_paper` | The comparison of the publication, and whether the row differs from it. |
| `experiment`, `comparison` | The name of the experiment and of the comparison in the analysis. |
| `control_condition`, `treatment_condition`, `time_h` | The two conditions, and the time of the treatment in hours. |
| `control_runs`, `treatment_runs` | The runs of each side. |
| `study_accession` | The archive study. |
| `read_layout` | Paired-end, single-end or Nanopore reads. |
| `probable_runs`, `open_point` | Runs whose role is probable and not certain, and a question on the row that is not decided. |

## Limits

- The reference README says that the read length changes the ESAG counts. `runs.tsv` gives the read length of each
  run in `read_1_length` and `read_2_length`, measured on the reads before trimming. In every comparison of the two
  tables, the control and the treatment runs have the same kind of reads and the same read length. Use caution when
  you compare the ESAG counts of two different comparisons.
- The Nanopore runs belong to one factor, the PIP5Pase D360A/N362A mutant. They are aligned with minimap2 and
  counted with mapping quality 60, the highest value that minimap2 gives. In our six runs this removed 69 % of the
  reads that mapping quality 2 counts for the ESAGs, and 13 % for the genes of the TREU927 chromosomes.
