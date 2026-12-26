# CRAM test

This test checks the setting `write_cram` on synthetic data. It runs the whole pipeline
with the setting off and on, and compares every CRAM file with the reads and the places
that the data were made with. It also checks which BAM files each combination of
`write_cram`, `copy_bam` and `cleanup_processing` leaves behind.

Words used here: a **record** is one line of a BAM or CRAM file. A **read** is a record
that is neither secondary nor supplementary, so each read of the FASTQ files has one. A
read is **placed** when the aligner gave it a position in the genome.

## Run it

From the root of the repository:

```bash
bash tests/test_cram/run_cram_test.sh --use-conda
```

The script passes its arguments on to Snakemake. Leave `--use-conda` out when the tools of
the pipeline are on the PATH, for example inside the container. The script needs samtools
to read the CRAM files. It takes the one named in the variable `SAMTOOLS`, or the one on
the PATH, or the one in the conda environments that Snakemake made. The output goes to
`tests/test_cram/test_out`.

The script ends with `CRAM test: passed` and exit code 0, or with `CRAM test: FAILED` and
exit code 1. Every check prints one line that starts with `PASS` or `FAIL`.

| Step | Settings | What it checks |
|------|----------|----------------|
| `test_cram_settings.py` | | The setting, without a pipeline run: default, text values, refused values, when a sample counts as finished |
| Dry run | `write_cram=maybe` | The workflow stops at the start and names the two values |
| Dry run | `write_cram=True`, `remove_duplicates=True` | The workflow stops at the start and says why |
| Run "off" | `write_cram` not given, `cleanup_processing=True` | No CRAM file, no report and no CRAM line in `copy_complete.txt` |
| Run "kept" | `write_cram=True`, `copy_bam=True`, `cleanup_processing=False` | CRAM and BAM in the results. Every BAM still in the processing folder |
| Run "cleaned" | `write_cram=True`, `copy_bam=False`, `cleanup_processing=True` | CRAM in the results. No BAM left anywhere |
| A failed check | Run "kept" again with `cleanup_processing=True`, after the CRAM of CRAM_PAIRED was cut short by 100 bytes | The workflow stops and names the check `file_end`. The three BAM files of CRAM_PAIRED are still there. The results hold no CRAM of it |
| The remedy of the message | The same run again, after the folder of the damaged CRAM was removed | The workflow writes a new CRAM and finishes. The results pass the checks of run "cleaned" |

For each run tag of a run with `write_cram` on, `check_cram_results.py` checks:

- the four files in the results (`.cram`, `.cram.crai`, `.cram.md5`, `cram_check.tsv`),
  the six `pass` lines of the report and the md5 sum of the CRAM;
- the names, lengths and md5 sums of the sequences in the CRAM header against the genome;
- the numbers of records, reads, placed reads, secondary and supplementary records
  against `expected_records.tsv`;
- the md5 sum of the sorted reads (name, bases, qualities, each read turned back to the
  strand it was sequenced on) against `expected_records.tsv`;
- the place and strand of every record against `expected_places.tsv`;
- each sequence read through the index;
- every record of the CRAM against the same record of each BAM that is left, field by
  field;
- which BAM files exist in the results and in the processing folder.

## The data

`make_cram_test_data.py` writes all files of this folder from a list of fragment groups
and a fixed random seed. Run it again only to change the design: it rewrites the genome,
the read files, the sample sheet and the two expected tables.

The genome has two sequences, `cram_chr1` (5,000 bases) and `cram_chr2` (3,000 bases).
Bases 3001 to 3500 of `cram_chr1` are repeated as bases 1001 to 1500 of `cram_chr2`.

A fragment is 300 bases long. Its two reads are the first 100 bases and the last 100
bases, the second read on the opposite strand. The long read is the whole fragment.

| Fragment group | What it is | Read set A | Read set B | Read set C |
|----------------|------------|-----------:|-----------:|-----------:|
| chr1_forward | From `cram_chr1`, forward strand, one place | 40 | 6 | 5 |
| chr1_reverse | From `cram_chr1`, reverse strand, one place | 30 | 4 | 4 |
| chr2_forward | From `cram_chr2`, forward strand, one place | 15 | 2 | 3 |
| chr2_reverse | From `cram_chr2`, reverse strand, one place | 15 | 2 | 2 |
| repeat | Inside the repeat: two places | 10 | 3 | 3 |
| foreign | 300 random bases that are not in the genome: no place | 8 | 2 | 2 |
| half_foreign | 200 bases of the genome, then 100 random bases: the second read has no place | 4 | 1 | 1 |
| low_quality | One place, lowest quality at every base: fastp removes the read | 3 | 1 | 1 |
| Total | | 125 | 21 | 21 |

The nanopore file holds the 125 long reads of set A and five more, `chimeric_1` to
`chimeric_5`. Each of these is made of 300 bases from `cram_chr1` followed by 300 bases
from `cram_chr2`.

The read names differ on purpose. Set A names its reads `group_number/1` and
`group_number/2`. Sets B and C use the style of the European Nucleotide Archive,
`CRAMB.number group_number/1`, where the aligner keeps only the first word.

Four run tags use the files:

| Run tag | Read type | Files |
|---------|-----------|-------|
| CRAM_SINGLE | single | first reads of set A |
| CRAM_PAIRED | paired | set A |
| CRAM_NANOPORE | nanopore | the long reads |
| CRAM_MERGED | paired | two samples, CRAM_MERGED_1 with set B and CRAM_MERGED_2 with set C |

## How the expected values follow from the design

`expected_records.tsv` has one line per run tag:

| Run tag | Reads in the input | Removed by fastp | Reads | Placed | Without place | Secondary | Supplementary | Records |
|---------|-------------------:|-----------------:|------:|-------:|--------------:|----------:|--------------:|--------:|
| CRAM_SINGLE | 125 | 3 | 122 | 114 | 8 | 0 | 0 | 122 |
| CRAM_PAIRED | 250 | 6 | 244 | 224 | 20 | 0 | 0 | 244 |
| CRAM_NANOPORE | 130 | 0 | 130 | 122 | 8 | 10 | 5 | 145 |
| CRAM_MERGED | 84 | 4 | 80 | 70 | 10 | 0 | 0 | 80 |

- CRAM_SINGLE: fastp removes the 3 low_quality reads. The 8 foreign reads have no place.
  The first read of a half_foreign fragment lies in the genome, so it is placed.
- CRAM_PAIRED: fastp removes the 3 low_quality pairs, which are 6 reads. Without a place
  are the 16 reads of the 8 foreign pairs and the second reads of the 4 half_foreign
  pairs.
- CRAM_NANOPORE: nanopore reads do not go through fastp, so the low_quality reads stay.
  The 8 foreign reads have no place. Each of the 10 repeat reads gets a secondary record
  for its second place. Each of the 5 chimeric reads gets a supplementary record for its
  second part. The supplementary record holds only the bases of that part (hard
  clipping), the primary record holds the whole read.
- CRAM_MERGED: the two samples together have 42 pairs. fastp removes the 2 low_quality
  pairs. Without a place are the 8 reads of the 4 foreign pairs and the second reads of
  the 2 half_foreign pairs.

The last column of the file is the md5 sum of the reads that the CRAM must hold: name,
bases and qualities of every read that fastp keeps, sorted. The generator computes it from
the reads it wrote, not from any output of the pipeline.

`expected_places.tsv` has one line per read: the sequence, the first base and the strand
of each of its records. A read of the repeat group may be placed at either of its two
places. For the second part of a chimeric read the test accepts a start up to 5 bases
away, because minimap2 may begin that record a few bases early when the bases before the
join fit the second place by chance.

## Probes: the checks fail when the CRAM is damaged

`probes/run_probes.sh` needs snakemake, samtools and python3 on the PATH. It runs the
pipeline once with `write_cram` on, then works in two parts. `probes/output/` holds its
output.

**Damaged copies.** For each of the four run tags the script makes copies of the CRAM
with one damage each (`probes/damage_sam.py`) and runs `rules/scripts/cram_check.sh` on
the copy, with the BAM, the reads and the reference of the run. Each probe names the
checks that must fail. Every other check must pass, apart from the checks that cannot run
on a file that samtools cannot read.

| Damage | Checks that fail |
|--------|------------------|
| `original`, `unchanged` (the CRAM itself, and a copy written again without a change) | none |
| `truncated`: the last 100 bytes are missing | `file_end`, and the four checks that read the records |
| `read_removed`, `unplaced_read_removed`, `unplaced_reads_removed` | `read_count`, `read_content`, `alignments` |
| `base_changed`, `quality_changed`, `name_changed`: one base, one quality or the name of one read | `read_content`, `alignments` |
| `strand_flag_changed`: one read flagged as on the other strand | `read_content`, `alignments` |
| `mate_flags_exchanged`: a first read flagged as second read (paired run tags) | `read_content`, `alignments` |
| `other_reference`: the CRAM written against `probes/other_reference.fa`, which has the same names and lengths and other bases | `reference`, `read_content`, `alignments` |
| `alignment_moved`: one read starts one base later | `alignments` |
| `cigar_changed`, `mapping_quality_changed` | `alignments` |
| `tag_changed`, `text_tag_changed`: a tag with a number, a tag with text | `alignments` |
| `mate_place_changed`, `template_length_changed` (paired run tags) | `alignments` |
| `duplicate_flag_changed`, `quality_fail_flag_changed` | `alignments` |
| `read_made_secondary`, `read_made_supplementary` | `read_count`, `read_content`, `alignments` |
| `secondary_removed`, `supplementary_removed` (nanopore run tag) | `read_count`, `alignments` |
| `missing_index`, `index_of_another_file`, `stale_index` (the index of a CRAM that held one read more) | `index` |

`<run tag>.tsv` has one line per probe, and `<run tag>_reports.txt` the report of each.

Three of these probes found gaps in `samtools checksum` (versions 1.22 and 1.23). Its sums
do not change when the template length changes, or when one of the flags "secondary",
"fails quality checks", "duplicate" or "supplementary" changes. The release notes of
samtools 1.25 say that the option for the mate fields gave wrong sums before version
1.24. The check
`alignments` therefore also compares the md5 sum of the first nine fields of every record:
name, flag, sequence name, position, mapping quality, CIGAR, and sequence name, position
and template length of the mate.

**The workflow on a changed processing folder.** Each probe copies the processing folder
of the first run, changes one thing and runs the workflow with `cleanup_processing=True`.
The workflow must stop, and every BAM file of the run tag must still be there.

| Probe | Change | The workflow stops in |
|-------|--------|-----------------------|
| `alignment_moved` | The CRAM holds one alignment at another place. The report is gone, as after a new CRAM was written | `check_cram`, which names the check `alignments` |
| `changed_cram_with_the_old_report` | The same CRAM, with the old report still there | `check_cram`, or `copy_results` when Snakemake does not run `check_cram` again |
| `report_says_fail` | One line of the report says `fail` | `copy_results`, which reads the report again |
| `report_without_one_check` | The report lost the line of one check | `copy_results` |
| `cram_replaced_after_the_checks` | The CRAM was replaced by a file without one read and keeps the time of the old file | `copy_results`, which compares the md5 sum with the one of the checked file |
| `empty_md5_file` | The md5 file of the checks is empty | `copy_results` |
| `unchanged` | Nothing | Nowhere: the workflow finishes, the BAM files are removed and the results hold the CRAM |

`probes/output/summary.txt` has one line per probe. The stored output comes from a run
inside the container of the pipeline (samtools 1.23, Snakemake 9.16.3), without
`--use-conda`.
