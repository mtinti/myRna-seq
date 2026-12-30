# tb927_plus_427_v1.0

This folder contains a reference genome and its annotation for RNA-seq of *Trypanosoma brucei* Lister 427 cells.

The genome joins two strains. The chromosomes come from strain TREU927, which has a well-annotated genome. The genes for the
surface coat come from strain Lister 427, because these genes differ between the two strains. The genome lets you count the
reads of both groups of genes in one run.

## Words in this document

| Word | Meaning |
|---|---|
| VSG | Variant surface glycoprotein, the protein of the surface coat. A cell expresses one VSG at a time. |
| Expression site (BES) | The place at the end of a chromosome from which a bloodstream cell expresses its VSG. Lister 427 has several, for example BES1. |
| ESAG | Expression site-associated gene. ESAGs lie next to the VSG in an expression site. |
| Procyclin | The surface protein of the insect stage of the parasite. |
| Tb427v12 | Version 12 of the Lister 427 genome. |
| Mapping quality | A score that the aligner gives to each read. A low score means that the read fits more than one place. |

## Files

| File | Content |
|---|---|
| `tb927_plus_427_v1.0.fa.gz` | The genome. It has 916 sequences and 28,096,656 bases. |
| `tb927_plus_427_v1.0.gtf.gz` | The annotation. |
| `MD5SUMS` | The checksums of the two files after you unzip them. |
| `genes_to_use_with_care.tsv` | The genes whose counts can mislead you, with the reason for each gene. |
| `changes.tsv` | Every sequence that we added, masked or left out, with the reason. |
| `config_tb927_plus_427_v1.0.yaml` | The configuration file of the pipeline for this genome. |

## How to use the genome

1. Unzip the two files. The pipeline does not read zipped files.

   ```bash
   cd reference/tb927_plus_427_v1.0
   gunzip -k *.gz
   ```

2. Check the two files. Both lines must end with `OK`. On macOS without `md5sum`, compare the output of `md5 -r *.fa *.gtf` with
   the file `MD5SUMS`.

   ```bash
   md5sum -c MD5SUMS
   ```

3. Use the configuration file `config_tb927_plus_427_v1.0.yaml` of this folder. It is `config.yaml` of the pipeline with these
   values. We tested the genome with these values.

   ```yaml
   reference_fasta: "reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.fa"
   gtf_file: "reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.gtf"
   feature_type: "CDS"
   attribute_type: "gene_id"
   bowtie2_options: "--very-sensitive --no-discordant --phred33"
   min_mapping_quality: 10
   ```

   Copy the file, set `samples_csv` in the copy to your sample sheet, and give the copy to the pipeline: with `--configfile` for
   Snakemake, or in `CONFIGFILE` for the Slurm scripts.

The pipeline builds the Bowtie2 index from the genome.

### Align the reads end-to-end

End-to-end means that every base of the read is part of the alignment. Bowtie2 uses this mode when you do not
ask for local mode. The option `--very-sensitive` in step 3 keeps this mode. The default of the pipeline is `--very-sensitive-local`, which
is local mode, so you must change it.

Many ESAGs and VSGs have near copies in the genome. Often only a few bases show which copy a read comes from. In local mode the
aligner can leave out the ends of a read, and these bases with them. We did not test this genome in local mode.

### Count only the reads with mapping quality 10 or more

The value `min_mapping_quality: 10` in step 3 keeps the reads with a mapping quality of 10 or higher. The default of the pipeline is 2, so
you must change it. With a lower limit, reads of the active expression site also count for ESAGs of silent expression sites.

For a pair of reads, one of the two reads must have this quality.

### Use the right count file

The pipeline writes two count files for each sample. Use the file whose name ends with `_unique.txt`. It contains only the reads with
mapping quality 10 or more. The file whose name ends with `_all.txt` also contains the reads that fit more than one place.

### Without the pipeline

These commands use the same settings for the alignment and the counts. The pipeline also trims the reads with fastp before the alignment.

```bash
bowtie2-build tb927_plus_427_v1.0.fa index

# pairs of reads
bowtie2 --very-sensitive --no-discordant --phred33 -x index -1 reads_1.fq.gz -2 reads_2.fq.gz | samtools sort -o sample.bam -
featureCounts -t CDS -g gene_id -C -O -Q 10 -p -B --countReadPairs -a tb927_plus_427_v1.0.gtf -o counts.txt sample.bam

# single reads
bowtie2 --very-sensitive --phred33 -x index -U reads.fq.gz | samtools sort -o sample.bam -
featureCounts -t CDS -g gene_id -C -O -Q 10 -a tb927_plus_427_v1.0.gtf -o counts.txt sample.bam
```

## What the genome contains

| Sequences | Number | Bases | Annotated genes |
|---|---|---|---|
| Chromosomes of TREU927 | 11 | 26,520,491 | 8,431 |
| Mitochondrial genes (maxicircle, M94286.1) | 1 | 23,016 | 14 |
| Expression sites of Lister 427 | 14 | 598,697 | 153 |
| VSGs of Lister 427 | 352 | 422,200 | 352 |
| Procyclin genes of Lister 427 | 3 | 8,132 | 6 |
| Marker genes that laboratories put into cells | 7 | 6,762 | 7 |
| Competing regions of Lister 427 | 528 | 517,358 | none |

**VSGs.** The genome contains the first 1,200 bases of each VSG. Three VSGs are shorter: VSG-2061 has 1,161 bases, VSG_Tb427_0110565600
has 1,122 and VSG-1952.3 has 1,117. A VSG count is therefore the number of reads in the first part of the gene, not in the
whole gene. For VSG_Tb427_B000055000 the pipeline counts the first 894 bases, and for VSG_Tb427_0110535600 the first 996.

**Competing regions.** Some regions of the Lister 427 genome are nearly identical to an ESAG or a VSG. Without these regions, their
reads would count for the wrong gene. The genome contains the regions, but the annotation does not. The reads align to
their own region, and the pipeline does not count them.

**Masked regions.** We replaced two groups of TREU927 sequences with the letter N, so that no read aligns there:

- 37 regions that match a Lister 427 VSG in this genome over 90% or more of its bases.
- The six procyclin genes of TREU927, with 500 bases on each side.

The annotation does not contain the six procyclin genes and 13 VSG genes that we masked.

**Procyclin genes.** The Lister 427 genes replace the TREU927 genes:

| TREU927 gene | Lister 427 gene in this genome |
|---|---|
| Tb927.6.510 | Tb427_A060008500 |
| Tb927.6.520 | Tb427_A060008600 |
| Tb927.10.10250 | Tb427_A100107900 and Tb427_B100273800 |
| Tb927.10.10260 | Tb427_A100108000 and Tb427_B100273900 |
| Tb927.6.450 | none |
| Tb927.6.480 | none |

Two genes have two ids, because the two copies of chromosome 10 differ. Add the counts of the two ids to get the count of the gene.

## How well the counts find the right gene

We made reads from the whole Tb427v12 genome, so we knew the gene of every read. We counted these reads with the settings above.
The table shows how many of the counted reads came from another gene. It covers ESAGs, VSGs and procyclins. It does not cover the 54 VSGs
that we took from Tb427v12. For those, 13 of 5,417 single reads and 8 of 1,870 pairs came from another gene.

| Reads | Counted reads | Reads from another gene |
|---|---|---|
| Single reads of 75 bases | 27,748 | 36 (0.13%) |
| Pairs of 75 bases | 10,958 | 24 (0.22%) |

For an ESAG, the test accepts a read from any place in the same expression site. The test therefore does not show when two genes of
one site exchange reads.

## Limits

- **Some genes have few reads because they have near copies.** The `_unique` counts leave out a read that fits two places equally well. For 54
  of the 141 ESAGs that we tested, less than 20% of the reads of the gene count. A low count does not show that such a gene is silent.
- **Read the file `genes_to_use_with_care.tsv` before you draw a conclusion from one gene.** The file lists ESAGs, VSGs and TREU927 genes.
- **The read length changes the ESAG counts.** Shorter reads often fit more than one ESAG, so fewer of them count. Single reads of 99
  bases or more also lose counts, because they need two bases that differ from the near copy. Shorter reads need one. Use caution when
  you compare the ESAG counts of runs with different read lengths. The VSG counts change very little. The table shows the share
  of its reads that a typical ESAG (the median) counts:

  | Single reads | Share that counts |
  |---|---|
  | 55 bases | 20% |
  | 74 bases | 28% |
  | 98 bases | 39% |
  | 100 bases | 17% |

- **The expression sites BES8 and BES14 are not complete in this genome.** Their GenBank records do not contain the whole site.
  Some of their ESAGs therefore have no sequence here, and the pipeline cannot count them. The VSGs of both sites, VSG-14 and
  VSG-19, are in the genome and are counted.
  - **BES8** (FM162575.1) has 8,664 bases and one annotated gene, an ESAG7. The records of the other sites have 25,224 to 57,079
    bases and 5 to 21 genes. Tb427v12 has no sequence named BES8, so we could not add the missing part. A read from a missing
    ESAG of BES8 has no place of its own in this genome. If it fits an ESAG of another expression site, it can count for that
    gene. We did not measure how often this happens.
  - **BES14** (FM162580.1) has 31,864 bases and 10 annotated genes. Tb427v12 has a longer BES14, with 77,774 bases. This genome
    contains 10,098 bases of it that the record lacks, as six competing regions (`Tb427v12_BES14_...` in `changes.tsv`). In
    Tb427v12 these bases hold three genes: Tb427_000010000, which is similar to the ESAG4 genes of other sites, and
    Tb427_000010100 and Tb427_000010200, which are similar to the ESAG8 genes.
    **The six regions are in the genome to protect the counts of other genes, not to count these three genes.** Without the
    regions, a read of one of the three genes would align to the ESAG4 or ESAG8 of another expression site and count there.
    With the regions, the read aligns to its own place and counts for no gene. The annotation does not contain the three
    genes, so the pipeline does not count them. To count them, add them to the annotation and count again. The alignments
    stay the same.
- **The procyclin genes are very similar to each other.** Use the sum of all procyclin genes when you can.
- **We did not test** counts for each strand, Nanopore reads, or Lister 427 sequences that Tb427v12 does not contain.

## Sources

| Sequences | Source |
|---|---|
| Chromosomes of TREU927 | VEuPathDB, sequences `Tb927_01_v5.1` to `Tb927_11_v5.1`, version 2020-11-01 |
| Maxicircle | GenBank M94286.1 |
| Expression sites | GenBank records FM162566.1 to FM162582.1 (14 of these records). Hertz-Fowler et al. 2008, PLoS ONE 3(10): e3527 |
| 54 VSGs, procyclin genes and competing regions | Tb427v12, doi 10.5281/zenodo.18755145, licence CC BY 4.0. We cut the regions out of the genome and masked parts of some regions. |
| 298 VSGs and the marker genes | TO COMPLETE |

`changes.tsv` lists the 54 VSGs under "added VSG" and the competing regions under "added region".
