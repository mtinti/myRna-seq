# Test of the bowtie2 options

These tests check the setting `bowtie2_options`: which values the workflow accepts, what it does with
results and alignments of earlier runs, and that the options reach the alignment and the counts.

## Run it

From the root of the repository:

```bash
python tests/test_bowtie2_options/test_bowtie2_tools.py --use-conda
```

The script passes its arguments on to Snakemake. Leave `--use-conda` out when the tools of the
pipeline are on the PATH, for example inside the container. It works in a temporary folder and
removes it at the end. With `--use-conda` the environments go to `.snakemake/conda` of the checkout.
Every check prints one line that starts with `PASS` or `FAIL`. The exit code is 1 when a check failed.

| Run | `bowtie2_options` | `min_mapping_quality` | `write_cram` |
|-----|-------------------|-----------------------|--------------|
| local | not set | 2 | false |
| end to end | `--very-sensitive --no-discordant --phred33` | 10 | true |

## The reads

`options_data.py` makes two sequences, five genes and three sets of read pairs with a fixed random
seed. Each read has 100 bases. The run tags are a single-end sample, a paired-end sample and a merged
group of two paired-end samples.

| Kind of read | Design | Local mode | End-to-end mode |
|--------------|--------|------------|-----------------|
| `plain` | Matches one place | Counted | Counted |
| `tail` | The last 30 bases do not match | Counted, with these bases clipped | No place in the genome |
| `near` | Matches one place, and a second place with one other base | Mapping quality 11, counted as unique | Mapping quality 6, not counted as unique with a threshold of 10 |
| `far` | The two reads of the pair are further apart than bowtie2 expects | Marked as a discordant pair | Marked as two single alignments, because of `--no-discordant` |

The expected counts follow from these numbers in `expected_counts`, not from a run of the pipeline.

## Tests that need no pipeline tools

```bash
python tests/test_bowtie2_options/test_bowtie2_settings.py
python tests/test_bowtie2_options/test_bowtie2_resume.py
```

| Script | What it checks |
|--------|----------------|
| `test_bowtie2_settings.py` | The default, the supported options, and the stop at the start for every other value. Text that a shell would run does not run |
| `test_bowtie2_resume.py` | Results and kept alignments of other options stop the start, and each way out in the message works. The copy to the results records the options of the BAM file |

These two scripts start the workflow in temporary copies, with placeholder files in the place of real
results. A placeholder BAM file has a real header and no reads.
