# RNA-seq Snakemake Pipeline

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17924900.svg)](https://doi.org/10.5281/zenodo.17924900)



> **This pipeline is no longer developed, and this repository is archived.** Its successor is [nf-tryprnaseq](https://github.com/mtinti/nf-tryprnaseq) (DOI [10.5281/zenodo.25864158](https://doi.org/10.5281/zenodo.25864158)). It gives the same counts for the 385 runs of the VSG meta-analysis, and it holds the reference genome and the study files. Release v1.0 of myRna-seq stays available here and on Zenodo.

A comprehensive RNA-seq analysis pipeline built with Snakemake that supports multiple data types including paired-end, single-end, and nanopore sequencing data.

This workflow made the first counts of the [Meta-Analysis of VSG Expression](https://vsgs-web-server.pages.dev/) in *Trypanosoma brucei*. The web site now names nf-tryprnaseq, which gives the same counts. The study reanalyzes 385 RNA-seq runs (66 single-end, 313 paired-end and 6 Nanopore) from 33 publications, covering 56 experimental factors in 79 comparisons. The folder `studies/vsg_meta_analysis/` lists the runs and the comparisons, and the web site hosts the tables and figures.

## Features

- **Multi-format support**: Paired-end, single-end and nanopore data
- **Flexible input sources**: Local files and FTP downloads
- **Quality control**: Comprehensive QC with fastp, samtools, and Qualimap
- **Run tag grouping**: Combine multiple samples for joint analysis
- **Checksum verification**: Ensure data integrity
- **CRAM files**: Optional CRAM file of each sample, checked against the BAM file and the reads before a BAM file is removed
- **Containerized**: Singularity support
- **Benchmarking**: Detailed performance metrics
- **Modular design**: Rules are automatically included based on your data
- **On-demand directories**: Sample folders are created only when processing starts and cleaned up when finished

## Pipeline Architecture

```
Input Data
    ↓
Acquisition & Checksum Verification
(local / ftp)
    ↓
Quality Filtering* (fastp)
    ↓
Alignment (bowtie2/minimap2)
    ↓
BAM Merging for technical replicates
    ↓
Mark Duplicates* (Picard)
    ↓
Quality Control (samtools + Qualimap*)
    ↓
Coverage Tracks (bamCoverage)
    ↓
Feature Counting (featureCounts)
    ↓
RPKM Calculation
    ↓
Results & Cleanup

* Step skipped for nanopore data
```

### Data Type Processing:
- **Paired/Single/Nanopore**: Full pipeline with bowtie2
- **Nanopore**: Direct minimap2 alignment, skips QC/duplicate steps

## Supported Data Types

### 1. Paired-end Illumina Data
- **read_type**: `paired`
- **Description**: Standard paired-end sequencing with separate R1 and R2 files
- **Required fields**: `file_path_1` (R1), `file_path_2` (R2)
- **Processing**: Quality filtering with fastp → Alignment with bowtie2 → Standard QC

### 2. Single-end Illumina Data
- **read_type**: `single`
- **Description**: Single-end sequencing with one file per sample
- **Required fields**: `file_path_1` only
- **Processing**: Quality filtering with fastp → Alignment with bowtie2 → Standard QC

### 3. Nanopore Long-read Data
- **read_type**: `nanopore`
- **Description**: Oxford Nanopore long-read sequencing data
- **Required fields**: `file_path_1` only
- **Processing**: Direct alignment with minimap2 → Coverage analysis (skips quality filtering and duplicate marking)
- **Special considerations**:
  - Uses minimap2 with splice-aware alignment (`-ax splice`)
  - Skips fastp quality filtering (nanopore reads handled differently)
  - Skips Picard MarkDuplicates (not applicable to long reads)
  - Skips Qualimap RNA-seq QC (optimized for short reads)

## Quick Start

### 1. Installation

```bash
# Clone the repository
git clone <repository-url>
cd rna-seq-pipeline

# Install Snakemake (if not already installed)
conda install -c conda-forge -c bioconda snakemake==9.1.9
```

### 2. Prepare your sample sheet

Create a `samples.csv` file with your sample information:

```csv
sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag
sample1,paired,local,/data/sample1_R1.fastq.gz,/data/sample1_R2.fastq.gz,abc123,def456,experiment_A
sample2,single,ftp,ftp://server.com/sample2.fastq.gz,,xyz789,,experiment_B
sample4,nanopore,local,/data/sample4_nanopore.fastq.gz,,pqr678,,long_read_set
```

### 3. Configure the pipeline

Edit `config.yaml` to specify your reference genome and processing parameters:

```yaml
# Core directories
processing_dir: "processing"
results_dir: "results"

# Sample information
samples_csv: "samples.csv"

# Reference genome (FASTA must end with .fa)
reference_fasta: "reference/genome/genome.fa"
gtf_file: "reference/genome/annotation.gtf"

# Processing parameters
cores_align: 8
feature_type: "CDS"
```

The workflow stages the FASTA inside the processing directory and builds the
Bowtie2 index automatically, so you only need to provide the reference FASTA
(with a `.fa` extension) and annotation file. The pipeline will exit with an
error if the FASTA does not use the required `.fa` suffix.

**Annotation Format Support:**
The pipeline accepts both GTF and GFF annotation files. When a GFF file is provided,
it is implicitly converted to GTF format during processing. 
```bash
gffread in.gff3 -T -o out.gtf
```
Users should ensure that
the attributes and feature types specified in the configuration (e.g., `feature_type`,
`attribute_type`) are present in the original file and will be preserved in the
GFF-to-GTF conversion. This is particularly important for custom annotations or
non-standard attribute names.

### 4. Run the pipeline

```bash
# Dry run to check the workflow
snakemake -n

# Run the pipeline
snakemake --cores 8
```

### Running with Singularity

For a cluster with the Slurm scheduler, see `CLUSTER_SLURM_INSTRUCTIONS.md` and the job scripts
`submit_snakemake_slurm.sh` and `submit_snakemake_slurm_array.sh`.

When running with Singularity on shared HPC filesystems, the container needs
access to the full host paths used by the workflow. Use absolute paths in your
configuration and bind the project directory when launching Snakemake.

```bash
snakemake --cores 40 \
  --configfile config_rit.yaml \
  --use-singularity \
  --singularity-args "-B /gpfs/uod-scale-01/cluster/majf_lab/mtinti --pwd /gpfs/uod-scale-01/cluster/majf_lab/mtinti/myRna-seq"
```

In the config file, provide full paths for the core directories. For example:

```yaml
# Core directories
processing_dir: "/tmp/3549775.1.rhel9.q/processing"
results_dir: "/gpfs/uod-scale-01/cluster/majf_lab/mtinti/myRna-seq/results_singularity"
benchmark_dir: "/gpfs/uod-scale-01/cluster/majf_lab/mtinti/myRna-seq/benchmarks"
```

Also use full absolute paths in the samples sheet (`file_path_1` and
`file_path_2`) so files are visible inside the container runtime. Example:

```csv
sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag
SAMPLE_rit1,paired,local,/gpfs/uod-scale-01/cluster/majf_lab/mtinti/myRna-seq/indata/TbRIT-8166/V350168884_L02_B5GTBRjalrRAACA-4_1.fq.gz,/gpfs/uod-scale-01/cluster/majf_lab/mtinti/myRna-seq/indata/TbRIT-8166/V350168884_L02_B5GTBRjalrRAACA-4_2.fq.gz,db36979b3164a2a29c9af85e6b3072fd,01aad38e21bc8ea452612b10037a58a7,TbRIT-8166
SAMPLE_rit2,paired,local,/gpfs/uod-scale-01/cluster/majf_lab/mtinti/myRna-seq/indata/TbRIT-8166/V350194510_L02_B5GTBRjalrRAACA-4_1.fq.gz,/gpfs/uod-scale-01/cluster/majf_lab/mtinti/myRna-seq/indata/TbRIT-8166/V350194510_L02_B5GTBRjalrRAACA-4_2.fq.gz,876109f629db0fef6c93918137d467a0,6871417faaf83beae9c72051a12519ce,TbRIT-8166
```

You can pull the Singularity image from the Docker release by following the
instructions in:
[mtinti/myRna-seq-docker](https://github.com/mtinti/myRna-seq-docker).

```bash
# briefly
singularity pull rna_seq.sif docker://mtinti/rna_seq:2026-12-27
```

The tag `2026-12-27` names one image, with samtools 1.25 and Snakemake 9.27.2. The tag `latest` moves
to each new image, so it does not keep the tools of a project the same.

## Testing the Pipeline

You can test the pipeline with the included test dataset:

```bash
snakemake --cores 4 --use-conda --config \
            processing_dir="tests/test_counts/test_out/processing" \
            results_dir="tests/test_counts/test_out/results" \
            benchmark_dir="tests/test_counts/test_out/benchmarks" \
            reference_fasta="tests/test_counts/genome/random_genome.fa" \
            gtf_file="tests/test_counts/genome/annotation.gtf" \
            samples_csv="test_samples_local.csv" \
            cleanup_processing='True' \
            cores_align=2 cores_coverage=2 cores_fastp=2 cores_featurecounts=2 \
            cores_flagstat=2 cores_nanopore_align=2 max_cores=2
```

Make sure the FASTA you reference ends with `.fa`; other extensions will cause
the workflow to abort during validation.

Expected output from the test dataset:

| Gene | Counts 
|------|-------|
| gene1 | 10
| gene2 | 8
| gene3 | 2

### Strand test

A second test dataset checks the `strandedness` and `strand_check` settings. It has genes
on both strands, two genes that overlap on opposite strands and two that touch, and reads
whose strand of origin is known. Five samples cover paired-end, single-end and nanopore
reads. The script runs the whole pipeline three times, with `strandedness` 0, 1 and 2,
and compares every count table with `tests/test_strand/expected_counts.tsv`. It then checks
that results and processing files of earlier runs do not give wrong counts:

```bash
bash tests/test_strand/run_strand_test.sh --use-conda
```

The script passes its arguments on to Snakemake. It ends with `Strand test: passed` and
exit code 0, or with `Strand test: FAILED` and exit code 1. See
`tests/test_strand/README.md` for the design of the data and the expected counts.

### Bowtie2 options test

A test makes its own reads and checks the `bowtie2_options` setting. Some reads have an end that does
not match the genome, so they have a place in local mode and none in end-to-end mode. The script
runs the whole pipeline once in each mode and compares the alignments, the counts and the records:

```bash
python tests/test_bowtie2_options/test_bowtie2_tools.py --use-conda
```

The script passes its arguments on to Snakemake and ends with exit code 1 when a check fails. See
`tests/test_bowtie2_options/README.md` for the design of the reads and the tests that need no
pipeline tools.

### Slurm test

A test checks the two job scripts for Slurm clusters. Small programs take the place of Slurm and
Apptainer, so it needs no cluster and no pipeline tools, only Snakemake:

```bash
python tests/test_slurm/test_slurm_scripts.py
```

It needs bash 4 or newer and the GNU versions of `cp`, `mv` and `date`, as Linux has them.

### CRAM test

A third test dataset checks the `write_cram` setting. It has reads with one place in the
genome, with two places and with none, reads that fastp removes, and long reads made of
two parts. Four run tags cover single-end, paired-end and nanopore reads and a run tag of
two samples. The script runs the whole pipeline with `write_cram` off and on, compares
every CRAM file with the reads and places that the data were made with, and checks which
BAM files are left. It then cuts a CRAM file short and checks that the workflow stops and
keeps the BAM files. More checks change the reference, stop runs and use the results of
earlier runs:

```bash
bash tests/test_cram/run_cram_test.sh --use-conda
```

The script passes its arguments on to Snakemake. It ends with `CRAM test: passed` and exit
code 0, or with `CRAM test: FAILED` and exit code 1. See `tests/test_cram/README.md` for
the design of the data, the expected values and the probes that damage a CRAM file.

## Sample CSV Format

Your `samples.csv` file should include these columns:

| Column | Required | Description |
|--------|----------|-------------|
| `sample_name` | Yes | Unique identifier for each sample |
| `read_type` | Yes | One of: `paired`, `single`, `nanopore` |
| `source_type` | Yes | `local`, `ftp`, or `sra_paired` |
| `file_path_1` | Yes | Path to first/only FASTQ file |
| `file_path_2` | Conditional | Path to second FASTQ file (required for `paired` only) |
| `checksum_1` | Optional | MD5 checksum for file_path_1 |
| `checksum_2` | Optional | MD5 checksum for file_path_2 |
| `run_tag` | Optional | Group samples for combined analysis |

### Example CSV entries:

```csv
sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2,run_tag
illumina_pe_01,paired,local,/data/sample1_R1.fastq.gz,/data/sample1_R2.fastq.gz,abc123,def456,experiment_A
illumina_se_01,single,ftp,ftp://server.com/sample2.fastq.gz,,xyz789,,experiment_B
nanopore_01,nanopore,local,/data/sample4_nanopore.fastq.gz,,pqr678,,long_read_set
```

## Using SRA Data

The pipeline can download reads directly from NCBI SRA. Set `source_type` to `sra_paired` and specify the accession in `file_path_1`:

```csv
sample_name,read_type,source_type,file_path_1,file_path_2,checksum_1,checksum_2
MySRA,paired,sra_paired,SRR12345678,,,
```

SRA reads are downloaded with `fasterq-dump`, reformatted, and gzipped before entering the standard workflow.
Each download touches a `.download_complete` file to signal that the FASTQ files are fully written before validation and further processing.

## Processing Differences by Data Type

### Quality Control Steps

| Step | Paired | Single | Nanopore |
|------|--------|--------|----------|
| fastp filtering | ✅ Yes | ✅ Yes | ❌ No |
| Alignment tool | bowtie2 | bowtie2 | minimap2 |
| Mark duplicates | ✅ Yes | ✅ Yes | ❌ No |
| Qualimap BAM QC | ✅ Yes | ✅ Yes | ❌ No |
| Qualimap RNA-seq QC | ✅ Yes | ✅ Yes | ❌ No |
| FeatureCounts QC | ✅ Yes | ✅ Yes | ✅ Yes |

### Alignment Parameters

**Illumina data (paired/single):**
- Tool: bowtie2
- Options: `--very-sensitive-local` (configurable via `bowtie2_options`, see "Bowtie2 Options" below)
- Read groups: Automatically added for Picard compatibility

**Nanopore data:**
- Tool: minimap2
- Preset: `map-ont` (configurable via `nanopore_preset`)
- Options: `-ax splice -uf -k14 -G 10000` (splice-aware alignment)
- Read groups: Platform set to "ONT"

## Configuration

### Core Configuration (`config.yaml`)

```yaml
# Core directories
processing_dir: "processing"
results_dir: "results"

# Sample information
samples_csv: "samples.csv"
selected_samples: []  # Empty list means all samples are processed

# Reference genome (FASTA must end with .fa)
reference_fasta: "reference/genome/genome.fa"
gtf_file: "reference/genome/annotation.gtf"

# Processing parameters
cores_align: 8
cores_coverage: 8
cores_featurecounts: 8
cores_fastp: 8
cores_default: 1
feature_type: "CDS"

# Alignment of paired-end and single-end reads (see "Bowtie2 Options" below)
bowtie2_options: "--very-sensitive-local"

# Strand of the library (see "Strand of the Library" below)
strandedness: 0        # 0 unstranded, 1 read on the strand of the transcript, 2 opposite strand
strand_check: false    # true: also count with -s 1 and -s 2 and write a strand summary

# Nanopore-specific settings
nanopore_preset: "map-ont"        # Minimap2 preset
cores_nanopore_align: 8           # CPU cores for nanopore alignment
mem_nanopore_align: 16000         # Memory for nanopore alignment (MB)

# Mark Duplicates parameters
remove_duplicates: false  # Set to true to remove duplicates, false to only mark

# QC parameters
qualimap_memory: "10G"

# Coverage track parameters
coverage_bin_size: 10
coverage_normalize: "RPKM"
min_mapping_quality: 2

# File handling preferences
copy_fastq: false        # Whether to copy FASTQ files to results
copy_bam: false          # Whether to copy BAM files to results
copy_benchmarks: true    # Whether to copy benchmark files
copy_logs: true          # Whether to copy log files
cleanup_processing: false  # Remove processing directory and reference after completion
write_cram: false        # true: write a checked CRAM file of each sample (see "CRAM Files" below)

# Container support
singularity_image: "/path/to/container.sif"
```

### Resource Configuration

```yaml
# Resource limits
max_resources:
  network: 3    # Maximum concurrent FTP downloads
  io: 1000      # Maximum concurrent IO operations
```

### Bowtie2 Options

**`bowtie2_options`** holds the options with which bowtie2 aligns paired-end and single-end
reads. The setting is optional. A config file without it aligns with `--very-sensitive-local`,
as every earlier version did. Nanopore reads are aligned with minimap2, so the setting has no
effect on them. The setting replaces the whole default, so `-X 1000` alone aligns end to end. Write
`--very-sensitive-local -X 1000` to stay in local mode.

bowtie2 has two modes. In local mode it can leave out the ends of a read when they do not match
the genome (soft clipping). In end-to-end mode every base of the read is part of the alignment.
Give one mode only: a preset that ends with `-local`, or one that does not.

To align and count as Lansink et al. 2026 (Nature Microbiology, PubMed 41912648):

```yaml
bowtie2_options: "--very-sensitive --no-discordant --phred33"
min_mapping_quality: 10
```

`--no-discordant` has no effect on single-end reads. `min_mapping_quality` applies to the table and
the track of unique reads, so use `{sample}_counts_*_unique.txt` for these counts.

**Options that you can use.** The names are those of the bowtie2 manual. Write the whole name, and
each option and its value as separate words, for example `-N 1`.

| Purpose | Options |
|---------|---------|
| Presets | `--very-fast`, `--fast`, `--sensitive`, `--very-sensitive`, `--very-fast-local`, `--fast-local`, `--sensitive-local`, `--very-sensitive-local` |
| Mode | `--end-to-end`, `--local` |
| Search | `-N`, `-L`, `-i`, `-D`, `-R`, `--n-ceil`, `--dpad`, `--gbar`, `--no-1mm-upfront`, `--nofw`, `--norc` |
| Scores | `--ma`, `--mp`, `--np`, `--rdg`, `--rfg`, `--score-min`, `--ignore-quals` |
| Pairs | `-I`, `--minins`, `-X`, `--maxins`, `--fr`, `--rf`, `--ff`, `--no-mixed`, `--no-discordant`, `--dovetail`, `--no-contain`, `--no-overlap` |
| Other | `-q`, `--phred33`, `--reorder`, `--mm`, `--seed`, `--non-deterministic` |

Any other option or value stops the workflow at the start, before a job runs:

- Options that the workflow sets itself: `-p`, `-x`, `-1`, `-2`, `-U`, `-S`, `--rg`, `--rg-id` and
  their other names. For the number of threads use `cores_align`.
- `-k` and `-a`: a read with several places would count more than once, also in the table of unique reads.
- `--no-unal`, `-s`, `-u`, `-5`, `-3` and `--trim-to`: the BAM file would lack reads or bases, and the
  CRAM checks fail. `--xeq` fails them too.
- `--un`, `--al`, `--met-file` and similar: every sample would write to the same files.
- Options for other read files, such as `-f`, `-b`, `--tab5`, `--interleaved` and `--phred64`: the
  workflow gives bowtie2 FASTQ files with Phred+33 qualities.
- Signs with a meaning for a shell, such as quotes, `;` and `$`, and an empty value.

Some options that are fine alone do not fit together, for example `--local` with a `--score-min` for
end-to-end mode. bowtie2 then ends with an error. Its message is at the end of
`processing/{sample}/logs/alignment_paired.log` or `alignment_single.log`.

**Where the options are recorded.** The workflow reads them from the header of the BAM file and
writes them into `copy_complete.txt` of each sample, in the line `Bowtie2 options of the alignment`.
The value `not known` there means that the header does not tell them. `copy_complete_all.txt`
lists the setting. The whole command is in the log of the alignment and in the header of the BAM
file and of the CRAM file:

```bash
samtools view -H {sample}.cram | grep PN:bowtie2
```

**Changing the options.** Results and kept processing files of one alignment do not go into a run
with other options. The workflow stops at the start when the results of a selected sample or
merged group, or its alignments in the processing folder, were made with other options. The message
names the files and what you can do: set the old options again, use a new `results_dir` (and a new
`processing_dir`, when kept processing files of a selected sample do not fit), or move the named folders
aside. When the results also have another `min_mapping_quality`, the message gives both old values. The
workflow compares the options as text, so the same options in another order count as other options.
Results of an earlier version hold no record. They count as aligned with `--very-sensitive-local`.
So do results and alignments whose record is missing or not readable, as long as you use the default.

**Mapping quality in the two modes.** The same `min_mapping_quality` is a stricter cut in end-to-end
mode. bowtie2 2.5.4 compares the score of the best place with that of the second best place:

| Read | Local mode | End-to-end mode |
|------|------------|-----------------|
| Two equally good places | 0 or 1 | 0 or 1 |
| The second place is almost as good (the difference is less than a tenth of the score range) | 11, or 2 for a low best score | 6, or 2 for a low best score |
| The second place is worse than that | 9 or more | 11 or more for a good best score, down to 0 for a low one |
| Only one place | 22 or more | 42 down to 0 as the score falls |

The score range goes from the lowest score that bowtie2 accepts to the score of a read without a
mismatch. With `min_mapping_quality: 10` most reads of the second row count in local mode, and none of
them counts in end-to-end mode. A read with one place and many mismatches can also fall below 10
in end-to-end mode.

**The threshold and pairs.** The workflow gives `min_mapping_quality` to the option `-Q` of
featureCounts, which counts a pair when at least one of its two reads reaches the threshold. A filter
with `samtools view -q` before the count keeps only the reads that reach it, and a pair with one such
read is then not counted. For single-end reads the two ways give the same counts. In ten paired-end
runs of 100 bases, aligned end to end with a threshold of 10, the filter gave 0.02 to 0.12 percent fewer
counts in total. A few genes lost most of their counts. The workflow has no such filter step.

**Changing the threshold.** The workflow stops at the start when the unique counts of a selected
sample or merged group were made with another `min_mapping_quality`. This holds for all read types, also
for results that the workflow would skip, and for counts in the processing folder that it would use.
The message names the run tags, both values and the same ways to go on: set the old value again, use
new folders, or move the named folders aside. The workflow reads the threshold from the first line of
`{sample}_counts_*_unique.txt`, where featureCounts writes its command, so the check also works for results
of an earlier version. When it cannot read that line in the results of a finished sample, for example
because another program saved the table, it cannot compare the threshold and skips the sample.

### Changing the Annotation

The workflow stops at the start when the counts in the results of a selected sample or merged group were
made with another annotation. This also holds for samples that it would skip. Otherwise one results folder
would hold counts of two annotations. The message names the run tags, a gene that differs, and the ways to go
on: use the old annotation, use a new `results_dir`, or move the named folders aside.

The workflow compares the genes and the positions of their features with the count tables, where
featureCounts writes them. So the check also works for results of an earlier version, and it sees another
`feature_type` or `attribute_type` too. A new comment or a changed description in the annotation stops nothing.
Kept counts of another annotation in the processing folder are made again, without a new alignment.
When you ask for a finished sample by name, for example with `--force`, such kept counts stop the workflow
instead, and the finished results stay as they are.

To compare a GFF file, the start needs `gffread`. It can be missing there, for example when Snakemake installs
the tools of each rule with conda. The start then reads the conversion that an earlier run kept in the
processing folder, if that run converted the same GFF file. Otherwise the start prints a note, and the workflow
converts the file, compares the results and makes kept counts again before it copies results. When all samples
are finished, the workflow converts nothing, and the results are not compared.

The check covers the samples of this run. It does not read the results of other samples in the same folder.

### Strand of the Library

Two settings control how featureCounts uses the strand of a read. Both are optional. A
config file without them gives unstranded counts and the same output as before these
settings existed.

**`strandedness`** goes to the `-s` option of featureCounts in every count: paired-end,
single-end and nanopore, all reads and unique reads.

| Value | Meaning | Typical library |
|-------|---------|-----------------|
| `0` | Unstranded (default). A read counts for a gene on either strand. | Unstranded kits |
| `1` | The read, or the first read of a pair, is on the strand of the transcript. | Ligation-based stranded kits, nanopore direct RNA |
| `2` | The read, or the first read of a pair, is on the opposite strand. | dUTP-based stranded kits |

For a pair, featureCounts takes the strand of the first read as the strand of the pair.
Any other value stops the workflow at the start. The RPKM tables are made from the count
tables, so they follow the same setting. The coverage tracks do not use it.

Each result records the value: `copy_complete.txt` of a sample has the line
`Strandedness used for counting (-s of featureCounts)`, and `copy_complete_all.txt` lists
both settings. With `1` or `2` the first line of each count table also shows `-s` in the
featureCounts command.

**`strand_check`** finds the strand of a library from the data. Set it to `true` when the
archive record or the lab notes do not say how the library was made. The workflow then
counts all reads two more times, with `-s 1` and with `-s 2`, and adds a `strand` folder
to the results of each sample:

```
results/{sample_or_run_tag}/strand/
├── {sample}_counts_*_all_s1.txt           # Feature counts with -s 1
├── {sample}_counts_*_all_s1.txt.summary   # featureCounts summary of that table
├── {sample}_counts_*_all_s2.txt           # Feature counts with -s 2
├── {sample}_counts_*_all_s2.txt.summary
└── strand_summary.tsv                     # Assigned reads each way, share, call
```

While the workflow copies these five files, it uses their names with `.part` at the end in
the same folder. It replaces a file or link that has such a name.

`strand_summary.tsv` has one line with four columns: the reads assigned with `-s 1`
(`assigned_first_read_sense`), the reads assigned with `-s 2`
(`assigned_first_read_antisense`), the share assigned with `-s 2` (`share_antisense`),
and a call.

| Share assigned with `-s 2` | Call | `strandedness` to use |
|----------------------------|------|-----------------------|
| 0.1 or less | `stranded, first read sense` | `1` |
| 0.4 to 0.6 | `unstranded` | `0` |
| 0.9 or more | `stranded, first read antisense (dUTP method)` | `2` |
| anything else, or no read assigned | `unclear` | Look at the two tables before you choose |

The strand check does not change the main count tables. They follow `strandedness`. A
typical use is one run with `strand_check: true` on a few samples, then the full run with
the `strandedness` that the summary gives.

The workflow skips a sample whose results exist. After you change `strandedness`, use a new
`results_dir`, and a new `processing_dir` when you kept the processing files. In the old
folders a sample that the workflow skips keeps its old counts. For a sample that it
processes, the workflow stops at the start when the results or the processing folder hold
counts that were made with another `strandedness`.

With `strand_check: true` the workflow processes again each selected sample or merged group
whose results have no `strand/strand_summary.tsv`. When the processing folder was cleaned
up, it starts from the reads and replaces the counts, RPKM tables and coverage tracks of
that sample or merged group. Run the workflow without a target name for this. Snakemake does
nothing when you ask for `copy_complete_all.txt` by name and that file exists.

The workflow does not replace counts in the results that were made with another
`strandedness`. It stops at the start and names the count tables. You can go on in two ways:

- Set `strandedness` to the value of the old counts. The run then adds the strand check or
  makes the missing results, and the counts keep that strandedness. The message gives the
  value. It also names the samples to select when this value does not fit all samples of the
  run, and the files and folders to move aside first:
  - `copy_complete.txt` of a sample or merged group that lost a result. While this file and the
    strand summary, when `strand_check` is on, exist, the workflow does not make the missing
    result again.
  - The processing folder of a sample or merged group, when the counts there have another
    `strandedness` than the old counts.
- Use a new `results_dir`, and also a new `processing_dir` when you kept the processing
  files. The old results then stay as they are.

The first way does not help when the workflow cannot read the strandedness of a count table,
or when the two count tables of a sample or merged group disagree. Use the second way then, or
move the results folder of that sample or merged group aside. The message names the folder,
and also the processing folder when the counts there do not fit the requested `strandedness`.
The workflow then makes these results again with the requested `strandedness`.

The counts are also protected when you ask by name for `copy_complete.txt` or
`strand/strand_summary.tsv` of a finished sample or merged group. The workflow then stops while
Snakemake builds the job graph, before the first job runs. The results stay as they are. In the
processing folder only the copies of the reference files can be new. The workflow also stops
when the copy would have nothing to do. The message names the same two ways, with these
differences:

- With the `strandedness` of the old counts, the workflow copies the processing files again when
  their counts fit. Otherwise leave the target name out. The old counts then stay.
- With a new `results_dir`, begin the target name with that folder.

List all members of a merged group in the sample sheet when you turn `strand_check` or `write_cram`
on for its results. The workflow stops at the start when it would replace results that hold a sample
the sheet does not list for that group. The message names the missing samples. The workflow
reads the old members from `copy_complete.txt`. It cannot compare them when this file is gone, or
when an earlier version wrote it for a merged group with the name of its first member. A finished
merged group is skipped. When its results name other samples than the sheet lists, the workflow prints one line
that starts with `Note:` and names both lists. A list of samples next to a CRAM file also holds the md5
sums of the reads, and the workflow prints such a line when they differ from the sheet.

A target name of the copy to the results must belong to the selected samples. The workflow stops
when none of the selected samples belongs to it, because it cannot check the kept files then. It
also stops when the processing folder holds a merge of other samples or counts of another
`strandedness`, as it does for a run without a target name.

The strand files belong to the alignment that was copied with them. When a later run copies the
results of a sample again with `strand_check: false`, it renames the old folder to
`strand.earlier` and prints a line that starts with `Note:`. The next run with `strand_check: true`
makes new strand files. Results of an earlier version can hold strand files that the last copy
did not make. A run with `strand_check: true` then stops at the start and names the folders to
move aside.

The workflow stops at the start when a strand folder in the results holds a
`strand_summary.tsv` and one of the five files, the summary included, is missing or empty.
The message names the folders to move aside.

Every check at the start also stops `snakemake --unlock` and `snakemake --dry-run`. This holds
for the checks of `selected_samples`, of the counts and CRAM files in the results, of the
processing folder and of the strand folders. Do what the message says first, then unlock with the same settings
as the next run. The check of a sample or merged group that you ask for by name stops
`snakemake --dry-run` too, when you give it the target name. `snakemake --unlock` with a target
name stops only with Snakemake versions that build the job graph before they unlock. It
changes no result in either case.

### CRAM Files

**`write_cram`** adds a CRAM file of each sample to the results. The setting is optional
and off by default. A config file without it gives the same output as before the setting
existed.

A CRAM file holds the same records as a BAM file in less space, because it stores each
read as its differences from the reference. With `write_cram: true` the workflow writes
the BAM file after duplicate marking as CRAM, against the FASTA file in `reference_fasta`.
Nanopore samples skip duplicate marking, so their CRAM comes from the merged BAM file. No
record is left out: the CRAM holds the reads without a place in the genome too. A run tag
with several samples gets one CRAM file, as it gets one BAM file.

The results of each sample get five more files:

```
results/{sample_or_run_tag}/
├── {sample}.cram            # All records of the BAM file after duplicate marking
├── {sample}.cram.crai       # Index of the CRAM file
├── {sample}.cram.md5        # md5 sums of the CRAM file that passed the checks, of its index and of the list of samples
├── cram_samples.txt         # List of samples whose reads the CRAM file holds, with the md5 sums of these reads
└── cram_check.tsv           # One line per check: name, pass, detail
```

The md5 file has the format of `md5sum`, with one line each for the CRAM file, the index and
the list of samples. Run `md5sum -c {sample}.cram.md5` in the folder to check a copy of the
three files.

The rule that checks the CRAM file writes the list of samples. Each line holds the sample name
and, after a tab, the md5 sum of each read file. The rule computes these sums from the read files
in the processing folder, for every source type, so the list tells which reads were aligned. This
reads each of these files once more.

- When the sample sheet gives another sum in `checksum_1` or `checksum_2`, the processing folder
  holds other reads than the sheet lists. The workflow stops, and the BAM file stays.
- For a sample from SRA the sum is that of the unpacked reads (`gzip -dc file.fastq.gz | md5sum`).
  Each run packs the downloaded reads itself, and the packed files of two runs differ.
- A `-` in the list comes from an earlier version, which wrote it when the sheet gave no sum. The
  workflow then cannot tell which reads the CRAM file holds, and does not replace the file.

**The checks.** The CRAM file must pass six checks. In the list below, a record is one
line of the BAM or CRAM file. A read is a record that is neither secondary nor
supplementary, so each read of the FASTQ files has one.

| Check | What must hold |
|-------|----------------|
| `file_end` | `samtools quickcheck` finds the header and the end-of-file marker. The file did not change while it was checked. |
| `index` | The index has the content of a new index of the CRAM. One sequence, read through the index, gives as many records from the CRAM as from the BAM. |
| `read_count` | The CRAM holds as many records as the BAM, and as many reads as the FASTQ files that the aligner read. |
| `read_content` | `samtools checksum` gives the same sums for the reads of the CRAM and for those FASTQ files. |
| `reference` | Every sequence in the CRAM header has the name, the length and the md5 sum of the sequence in `reference_fasta` and in the copy that the aligner used, in the same order. Sequences without bases do not count. |
| `alignments` | `samtools checksum` gives the same sums for the CRAM and for the BAM, over every field except those of the mate. The first nine fields of all records, in file order, are the same in both files, apart from the sign of some template lengths (see below). The BAM file did not change while it was checked. |

`read_content` compares the CRAM with the reads, not with the BAM. It covers the name, the
bases, the qualities and the flags "paired", "first read" and "second read" of every read.

- The FASTQ files are the ones that the aligner read: the files after fastp for
  paired-end and single-end samples, the input files for nanopore samples. A read that
  fastp removed is not in the CRAM.
- The order of the reads does not count, so the sorted CRAM can be compared with the
  unsorted FASTQ files.
- A read on the reverse strand is turned back before it is summed.
- Secondary and supplementary records are left out, so each read counts once. minimap2
  writes a supplementary record with only part of the bases (hard clipping). The primary
  record holds the whole read.
- The name is compared as the aligners write it: the name line up to the first space or
  tab and, for a pair, without `/1` or `/2` at its end. The rest of the name line is not
  in the BAM, so it is not in the CRAM either.

`reference` leaves out a sequence without bases, which is a name line in the FASTA file with
nothing below it. bowtie2 leaves it out too, unless it is the last one. The detail of the check
names each sequence that was left out. A sequence of only `N` counts like any other.

`alignments` compares the CRAM with the BAM, record by record and in file order: flag,
bases, qualities, name, sequence, position, mapping quality, CIGAR, the place of the
mate, and the tags. The tags `MD` and `NM` are left out, because samtools computes them
from the reference when it reads a CRAM. The first nine fields are name, flag, sequence
name, position, mapping quality, CIGAR, and the sequence name, the position and the
template length of the mate. The check compares them as `samtools view` prints them. Only this
comparison covers the three fields of the mate and the flags "secondary", "fails quality
checks", "duplicate" and "supplementary", because the sums of `samtools checksum` do not change
with these flags (seen with samtools 1.22, 1.23 and 1.25).

When both records of a pair start at the same position, samtools 1.23 and later can show the signs
of their two template lengths swapped when they read a CRAM file. The check accepts this difference
when the length without its sign is the same, and its detail says how many records have the other
sign. Every other difference in the nine fields fails the check. With a samtools whose htslib
is older than 1.23 the other sign fails the check too, because that version does not swap the signs.

The checks need samtools 1.22 or newer, which has `samtools checksum`. `envs/samtools.yaml`
asks for samtools 1.25.

**When a check fails.** The workflow stops. The message names the checks that failed and
the file with their details, `cram_check.failed.tsv` in `processing/{run_tag}/cram/`. No
BAM file is removed, and the results get no CRAM file. To write the CRAM file again,
remove the folder `processing/{run_tag}/cram` and start the workflow again. One failed check stops
the start for all samples. The Snakemake option `--keep-going` lets the other samples finish.

When the new CRAM file fails the same check, a third try does not help. Look at the details:

- `read_count` and `read_content` also fail when the BAM file does not hold the reads of the
  FASTQ files.
- `reference`: the FASTA file changed after the alignment, or the aligner used another FASTA file.
  The detail names the first sequences that are only in the CRAM header or only in the FASTA file.
  Set `reference_fasta` to the FASTA file of the alignment, or use a new `processing_dir`.
- `alignments`: samtools reads other records from the CRAM file than from the BAM file. When one of
  the first nine fields differs, the detail names the first such record and shows it from both files.
  Otherwise the two lists of sums show which fields differ, in the order that the detail gives.
  Keep the BAM file, and report the line of this check with the version of samtools.

**The copy to the results.** The workflow tests these files before it replaces any result:

- The CRAM file, its index and the list of samples must have the recorded md5 sums, and the
  report must say `pass` for each check.
- The list of samples must fit the sample sheet and, when the results hold a CRAM file, the list
  next to that file. The workflow makes this test once more just before the new files get their
  names, because another run can write the same results in the meantime.
- The BAM file must have the md5 sum of the BAM file that was checked. The checks write this
  sum to `checked_bam.md5` in the processing folder. The workflow reads the whole BAM file for
  this test, and once more before the cleanup.
- `reference_fasta` must hold the sequences that the CRAM file was checked against, because
  samtools needs that file to read the CRAM file.
- When the index `<reference_fasta>.fai` exists, it must fit the FASTA file. samtools does not
  notice an old index and then reads other bases or none. The workflow writes the index when there
  is none, so without this file you need write access to the folder of the FASTA file. The start
  stops when the index is missing and you cannot write to that folder. The rule that
  writes the CRAM file makes the same test first. Each of the two tests reads the FASTA file once for
  each sample.

The workflow then copies the files to a temporary folder in the results folder of the sample,
compares the copies with the md5 sums and gives them their names. With `copy_bam: true` it does the
same with the BAM file. `cram_check.tsv` comes last. When the files have their names, the workflow
computes their md5 sums once more and compares them with the sums of the files that it copied. For
this it reads the CRAM file in the results, and the BAM file with `copy_bam: true`, one more time.
When a test fails, no BAM file is removed, and the message says what to do.

One results folder takes one run at a time for a sample or run tag. Two runs that write the same
sample at the same time can mix their count tables. The workflow does not lock the folder. When the
last test finds the files of another run, it stops and removes nothing. Snakemake then removes
`cram_check.tsv` and `copy_complete.txt` from the results of that sample, as after each failed copy.

The temporary folder has the name `cram_copy.<process id>.<random number>.<computer>.part`. A copy
that was killed leaves it behind. The next copy of the same sample removes it when its process ran on
the same computer and has ended. Otherwise the workflow prints a line that starts with `Note:` and
names the folder. Remove it by hand when that process has ended.

After a change of `reference_fasta` there are two ways:

- Set `reference_fasta` to the FASTA file of the kept files. A file with the same sequences in
  another layout is accepted when the lines of each sequence have one length.
- Use a new `processing_dir`. The workflow then aligns the reads to the new FASTA file.

**`write_cram`, `copy_bam` and `cleanup_processing`.** The three settings are independent.
`write_cram` alone removes nothing. `cleanup_processing` removes the processing folders of
a sample, and with them every BAM file of the sample, after its results are copied. With
`write_cram: true` it does so only after the CRAM file passed the six checks, the copy in the
results has the md5 sum of the checked file, and the BAM file is still the one that was checked.

| `write_cram` | `copy_bam` | `cleanup_processing` | Results hold | Processing folder holds | BAM files removed |
|--------------|------------|----------------------|--------------|-------------------------|-------------------|
| false | false | false | neither | every BAM | none |
| false | true | false | BAM | every BAM | none |
| false | false | true | neither | nothing | all, without a check. The alignment is gone |
| false | true | true | BAM | nothing | those in the processing folder |
| true | false | false | CRAM | every BAM, and the CRAM | none |
| true | true | false | CRAM and BAM | every BAM, and the CRAM | none |
| true | false | true | CRAM | nothing | all, after the CRAM passed its checks |
| true | true | true | CRAM and BAM | nothing | those in the processing folder, after the CRAM passed its checks |

"BAM" in the results is the BAM file that the CRAM is written from, with its index: the
file after duplicate marking, or the merged BAM file of a nanopore sample. "CRAM" stands
for the five files above.

With `copy_bam: false` a BAM file of an earlier run stays in the results, next to the new results. It
can hold other reads. The workflow then prints one line at the start that begins with `Note:` and names the file.

The rule `copy_results` is the only rule that removes a BAM file. It runs for a sample
after the quality control, the coverage tracks, the counts, the RPKM tables, the strand
check and the CRAM checks of that sample have finished. So no rule reads a BAM file that
was removed.

**Reading the CRAM file.** samtools needs the reference to read a CRAM file. Keep the
FASTA file of the run, and name it when the path has changed:

```bash
samtools view -T reference/genome/genome.fa results/sample_A/sample_A.cram | head
samtools view -b -T reference/genome/genome.fa -o sample_A.bam results/sample_A/sample_A.cram
```

The header of the CRAM file records the path of the FASTA file (`UR`) and the md5 sum of
each sequence (`M5`). samtools refuses a FASTA file whose sequences have other md5 sums.

**CRAM files of an earlier run.** After a cleanup a CRAM file can be the only alignment that is
left. So the workflow replaces a CRAM file in the results only with one of the same samples and
reads. It stops at the start, before it changes the results, in these cases:

- The CRAM file holds other samples than the sample sheet lists for the merged group.
- The md5 sums of the reads in `cram_samples.txt` and in the sample sheet differ.
- The workflow cannot tell what the CRAM file holds: `cram_samples.txt` is missing, empty or
  changed, it holds a `-` in place of an md5 sum, or the md5 file does not name it. Results of an
  earlier version can be like this. The list and the md5 file also do not fit after a copy that
  was killed between them, when the list of an earlier version names the samples in another order.
- `write_cram` is false. The new counts and the old CRAM file would not come from the same
  alignment.

Use a new `results_dir`, or move the results folder of that sample or merged group aside. A new name
directly in `results_dir`, such as `results/sample_A.previous`, is safe. When the folder is a link into
a processing folder, do not move it deeper, for example to `results/old/sample_A`. A later cleanup can remove
the files behind that link, because the test described under "Limits" does not look there. When
only `write_cram` is the reason, you can also set it to true. The run then replaces the CRAM
file. When the sample sheet has no md5 sum of a read file, the workflow can compare only the names of
that sample at the start. It prints a line that says so, and compares the md5 sums of the read files
before it replaces the CRAM file. The workflow makes the same tests for a target that you ask for by name.

With `write_cram: true` the workflow also reads the files `.cram`, `.cram.crai`, `.cram.md5`,
`cram_samples.txt` and `cram_check.tsv` of each finished sample. It stops when one is missing or empty,
or when the files do not belong together. The message names the files to move to another folder.
The workflow does not read the whole CRAM file for this. Use `md5sum -c` to find a change inside it.

**Limits.**

- `write_cram: true` together with `remove_duplicates: true` stops the workflow at the
  start. That BAM file lacks the removed reads, so its CRAM could not hold every read.
- Any value other than `true` or `false` stops the workflow at the start.
- samtools cannot make an index of a FASTA file whose last sequence has no bases, so the workflow
  cannot write a CRAM file with it. Remove the name line of that sequence.
- samtools 1.25 does not read an alignment whose header names a sequence without bases. minimap2
  names each such sequence of the FASTA file, and bowtie2 names it when it is the last one. The
  alignment then fails, with `write_cram` true or false. With samtools 1.23 the alignment of
  Nanopore reads works, but samtools writes a CRAM file without md5 sums of the sequences, and
  the check `reference` fails. Remove the name line of that sequence.
- With `cleanup_processing: true` the workflow stops at the start when the cleanup would remove a file
  that CRAM files need. It makes this test when `write_cram` is true or `results_dir` holds a CRAM file.
  The cleanup removes `processing/reference` and the processing folder of each sample and merged group.
  These files and folders, and the links on the way to them, must lie outside of the removed folders:
  - `reference_fasta` and its index `<reference_fasta>.fai`.
  - `results_dir` and the results folder of each sample or merged group.
  - Every folder directly in `results_dir` that holds a file with the ending `.cram`, whatever the names of
    the folder and the file are. The run does not need to process that sample, and the sample sheet does not need to list it.
  - The files that belong to such a CRAM file, when they are links: the CRAM file, its `.crai` file, its `.md5` file,
    `cram_samples.txt` and `cram_check.tsv`. A link that this run replaces before it cleans up the same sample does not count.

  The test does not look at CRAM files directly in `results_dir`, in folders deeper in `results_dir` such as
  `results/old/sample_A`, or in other results folders. There, links into a processing folder are not safe. Files
  and folders that are no links are safe at any place in `results_dir` outside of `processing_dir`.
  `processing_dir` can lie in `results_dir`.
- `write_cram: true` together with `cleanup_processing: true` stops the workflow at the start when a
  sample has the name of the run tag of other samples. Both have one folder in `processing_dir`, so
  the cleanup of one would remove files of the other. The name `reference` stops it too, because all
  samples share this folder and the end of the run needs it. The name `merged` stops it when the sheet
  lists more than one sample or merged group.
- Do not change the files of a kept processing folder by hand. Use a new `processing_dir` for other
  reads. When you copy a read file over the one in the processing folder and it has an old time stamp,
  the workflow can take the alignments and counts of the earlier reads for those of the new file.
  The checks do not notice this: they compare the CRAM file with the cleaned reads, and nothing records
  which read file these reads come from.
- When you replace a local read file under the same path, use a new `processing_dir`. Without an md5 sum
  in the sample sheet the workflow does not notice the new file and goes on with the copy in the
  processing folder. The list of samples then holds the md5 sums of the reads that were aligned. With
  the md5 sum of the new file in the sheet, a run with `write_cram: true` stops.
- `results_dir` and `processing_dir` must be two folders. With `write_cram: true` or
  `strand_check: true` the workflow stops at the start when they are one.
- The workflow skips a sample whose results exist. It stops instead when these results were made with
  other `bowtie2_options` or another `min_mapping_quality`. With `write_cram: true` a sample counts
  as finished only when its results hold whole CRAM files, so the workflow processes a sample
  again when its results have none. When the processing folder was cleaned up, it starts from
  the reads and replaces the counts, RPKM tables and coverage tracks.

## Output Structure

```
results/
├── {sample_or_run_tag}/
│   ├── {sample}_all.bw                    # Coverage track (all reads)
│   ├── {sample}_unique.bw                 # Coverage track (unique reads)
│   ├── {sample}_counts_*_all.txt          # Feature counts (all reads)
│   ├── {sample}_counts_*_unique.txt       # Feature counts (unique reads)
│   ├── {sample}.cram                      # CRAM file with index and md5 file (with write_cram)
│   ├── cram_samples.txt                   # Samples of the CRAM file (with write_cram)
│   ├── cram_check.tsv                     # Report of the CRAM checks (with write_cram)
│   ├── qc/                                # Quality control reports
│   │   ├── fastp/                         # fastp reports (if applicable)
│   │   ├── flagstat/                      # samtools flagstat
│   │   ├── stats/                         # samtools stats
│   │   ├── {sample}_qualimap_bam/         # Qualimap BAM QC
│   │   ├── {sample}_qualimap_rnaseq/      # Qualimap RNA-seq QC (if applicable)
│   │   ├── markduplicates/                # Picard metrics (if applicable)
│   │   └── feature_counts/                # featureCounts summaries
│   ├── benchmarks/                        # Performance benchmarks (optional)
│   └── logs/                              # Log files (optional)
└── copy_complete_all.txt                  # Pipeline completion marker
```

If `cleanup_processing` is enabled, the pipeline removes each sample's processing
directory after the results are copied. The `processing/reference` directory is
also removed at the end of the run. The BAM files are in the processing directory: see
"CRAM Files" for how to keep the alignment.

## Run Tags and Sample Grouping

The `run_tag` column allows you to group samples for combined analysis:

```csv
sample_name,read_type,source_type,file_path_1,run_tag
sample_A1,paired,local,/data/A1_R1.fastq.gz,experiment_1
sample_A2,paired,local,/data/A2_R1.fastq.gz,experiment_1
sample_B1,nanopore,local,/data/B1.fastq.gz,long_reads
```

**Important notes:**
- All samples within a run tag group must have the same `read_type`
- BAM files are merged by run tag before downstream analysis
- Final outputs use the run tag name, not individual sample names
- If no `run_tag` is specified, each sample is processed independently
- `selected_samples` must hold all members of a run tag group or none of them. The workflow
  stops at the start on a selection that holds only some members, because the result would
  carry the name of the group and hold only part of its reads
- The workflow skips a finished group, also after you add a sample to it. Use a new
  `results_dir` then. When the processing folder still holds alignments that were merged from
  other members, the workflow stops and names the folders to move aside

## Advanced Usage

### Running Specific Samples

```bash
# Process only specific samples
snakemake --cores 8 --config selected_samples="['sample1','sample2']"
```

When a sample has a `run_tag`, select all samples with that `run_tag`.

### Container Usage

```bash
# With Singularity
snakemake --cores 8 --use-singularity
```

### Resource Management

```bash
# Limit concurrent FTP downloads
snakemake --cores 8 --resources network=2
```

### Resource Management

```bash
# Limit concurrent FTP downloads
snakemake --cores 8 --resources network=2
```
### Standalone MultiQC

A dedicated `MultiqcOnly.smk` workflow is provided to generate a consolidated MultiQC report from existing pipeline outputs. This standalone workflow expects results organized in the same format as the main RNA-seq pipeline and can be executed with:

```bash
snakemake --snakefile MultiqcOnly.smk \
  --config results_dir=/path/to/pipeline/results/ \
  samples_csv=/path/to/samples.csv \
  --cores 1 --use-conda
```

This allows MultiQC to be run independently on previously generated results.
