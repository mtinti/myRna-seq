"""
Rules for counting reads in genomic features for single-end samples using featureCounts
Handles both all reads and uniquely mapped reads
Updated to work with run tags
"""
import os
import re

# Helper function to check if a run tag is for single-end samples
def is_valid_single_run_tag(run_tag):
    # For standard samples that are their own run tag
    if run_tag in SAMPLES_DF.index and run_tag not in RUN_TAGS:
        return is_single_end(run_tag) or is_nanopore(run_tag)
        
    # For actual run tags that group multiple samples
    if run_tag in RUN_TAG_SAMPLES:
        samples = RUN_TAG_SAMPLES[run_tag]
        if samples:
            # Check the first sample in the group to determine type
            return is_single_end(samples[0]) or is_nanopore(samples[0])
    
    # Default case - assume it's not valid for this rule
    return False

# Define which run tags are single-end
SINGLE_RUN_TAGS = [rt for rt in EFFECTIVE_SAMPLES_TO_PROCESS if is_valid_single_run_tag(rt)]

# Each counting rule names the annotation as an input. Snakemake then converts a GFF file before the
# counting starts. The workflow skips finished samples, so a changed annotation does not count them again.

# featureCounts options. The strand check below counts all reads with the same options,
# so they are written once.
SINGLE_COUNT_OPTIONS_ALL = "-C -O -M"
SINGLE_COUNT_OPTIONS_UNIQUE = "-C -O"

# Rule for counting all reads in single-end data
rule featurecounts_single_all:
    wildcard_constraints:
        run_tag = "|".join([re.escape(rt) for rt in SINGLE_RUN_TAGS]) if SINGLE_RUN_TAGS else "^$"
    input:
        bam = get_picard_bam,
        bai = lambda wildcards: f"{get_picard_bam(wildcards)}.bai",
        gtf = get_annotation_gtf,
        coverage_complete = get_processing_path("{run_tag}/coverage_single_complete.flag")
    output:
        counts = get_processing_path("{run_tag}/{run_tag}_counts_single_all.txt"),
        summary = get_processing_path("{run_tag}/qc/feature_counts/{run_tag}_counts_single_all.txt.summary")
    params:
        feature_type = config["feature_type"],
        attribute_type = config["attribute_type"],
        extra = SINGLE_COUNT_OPTIONS_ALL + get_strand_option()  # Single-end specific options (no -p, -B)
    log:
        get_processing_path("{run_tag}/logs/featurecounts_single_all.log")
    benchmark:
        get_processing_path("{run_tag}/benchmarks/featurecounts_single_all.benchmark.txt")
    threads: 
        config["cores_featurecounts"]
    conda:
        "../../envs/subread.yaml"
    singularity:
        config.get("singularity_image", "")
    shell:
        """
        # Create output directory
        mkdir -p $(dirname {output.counts})
        mkdir -p $(dirname {output.summary})
        mkdir -p $(dirname {log})
        
        # Log start
        echo "Running featureCounts (single-end, all reads) for {wildcards.run_tag}" > {log}
        echo "Input BAM: {input.bam}" >> {log}
        echo "Output: {output.counts}" >> {log}
        echo "Summary: {output.summary}" >> {log}
        echo "GTF file: {input.gtf}" >> {log}
        echo "Feature type: {params.feature_type}" >> {log}
        echo "Extra options: {params.extra}" >> {log}
        
        # Check if GTF file exists
        if [[ ! -f {input.gtf} ]]; then
            echo "ERROR: GTF file {input.gtf} not found" >> {log}
            exit 1
        fi
        
        # Run featureCounts for single-end data, all reads
        featureCounts {params.extra} \\
            -T {threads} \\
            -t {params.feature_type} \\
            -g {params.attribute_type} \\
            -a {input.gtf} \\
            -o {output.counts} \\
            {input.bam} \\
            2>> {log}
        
        # Check if output was created successfully
        if [[ ! -s {output.counts} ]]; then
            echo "ERROR: Failed to create counts file" >> {log}
            exit 1
        fi
        
        # featureCounts automatically creates a summary file with .summary extension
        auto_summary="{output.counts}.summary"
        if [[ -f $auto_summary ]]; then
            echo "Moving summary file to QC directory" >> {log}
            mv $auto_summary {output.summary}
        else
            echo "ERROR: Summary file not found at $auto_summary" >> {log}
            exit 1
        fi
        
        echo "featureCounts (single-end, all reads) completed successfully" >> {log}
        """

# Rule for counting uniquely mapped reads in single-end data
rule featurecounts_single_unique:
    wildcard_constraints:
        run_tag = "|".join([re.escape(rt) for rt in SINGLE_RUN_TAGS]) if SINGLE_RUN_TAGS else "^$"
    input:
        bam = get_picard_bam,
        bai = lambda wildcards: f"{get_picard_bam(wildcards)}.bai",
        gtf = get_annotation_gtf,
        coverage_complete = get_processing_path("{run_tag}/coverage_single_complete.flag"),
        counts_all = get_processing_path("{run_tag}/{run_tag}_counts_single_all.txt")
    output:
        counts = get_processing_path("{run_tag}/{run_tag}_counts_single_unique.txt"),
        summary = get_processing_path("{run_tag}/qc/feature_counts/{run_tag}_counts_single_unique.txt.summary"),
        flag = get_processing_path("{run_tag}/featurecounts_single_complete.flag")
    params:
        feature_type = config["feature_type"],
        attribute_type = config["attribute_type"],
        extra = SINGLE_COUNT_OPTIONS_UNIQUE + get_strand_option(),  # Single-end specific options (no -p, -B)
        min_mapping_quality = config.get("min_mapping_quality", 2)
    log:
        get_processing_path("{run_tag}/logs/featurecounts_single_unique.log")
    benchmark:
        get_processing_path("{run_tag}/benchmarks/featurecounts_single_unique.benchmark.txt")
    threads: 
        config["cores_featurecounts"]
    conda:
        "../../envs/subread.yaml"
    singularity:
        config.get("singularity_image", "")
    shell:
        """
        # Create output directory
        mkdir -p $(dirname {output.counts})
        mkdir -p $(dirname {output.summary})
        mkdir -p $(dirname {log})
        
        # Log start
        echo "Running featureCounts (single-end, unique reads) for {wildcards.run_tag}" > {log}
        echo "Input BAM: {input.bam}" >> {log}
        echo "Output: {output.counts}" >> {log}
        echo "Summary: {output.summary}" >> {log}
        echo "GTF file: {input.gtf}" >> {log}
        echo "Feature type: {params.feature_type}" >> {log}
        echo "Extra options: {params.extra}" >> {log}
        echo "Min mapping quality: {params.min_mapping_quality}" >> {log}
        
        # Check if GTF file exists
        if [[ ! -f {input.gtf} ]]; then
            echo "ERROR: GTF file {input.gtf} not found" >> {log}
            exit 1
        fi
        
        # Run featureCounts for single-end data, uniquely mapped reads
        featureCounts {params.extra} \\
            -T {threads} \\
            -t {params.feature_type} \\
            -g {params.attribute_type} \\
            -Q {params.min_mapping_quality} \\
            -a {input.gtf} \\
            -o {output.counts} \\
            {input.bam} \\
            2>> {log}
        
        # Check if output was created successfully
        if [[ ! -s {output.counts} ]]; then
            echo "ERROR: Failed to create counts file" >> {log}
            exit 1
        fi
        
        # featureCounts automatically creates a summary file with .summary extension
        auto_summary="{output.counts}.summary"
        if [[ -f $auto_summary ]]; then
            echo "Moving summary file to QC directory" >> {log}
            mv $auto_summary {output.summary}
        else
            echo "ERROR: Summary file not found at $auto_summary" >> {log}
            exit 1
        fi
        
        # Create flag file to indicate completion
        echo "Feature counting completed for single-end sample {wildcards.run_tag}" > {output.flag}
        echo "Timestamp: $(date)" >> {output.flag}
        echo "---------------------------------" >> {output.flag}
        echo "All reads counts: {input.counts_all}" >> {output.flag}
        echo "Unique reads counts: {output.counts}" >> {output.flag}
        
        echo "featureCounts (single-end, unique reads) completed successfully" >> {log}
        """

# Rule for the strand check: counts all reads once with -s 1 and once with -s 2.
# The tables go to the strand folder of the run tag. featureCounts writes the summary of
# each table next to it.
rule featurecounts_single_strand_check:
    wildcard_constraints:
        run_tag = "|".join([re.escape(rt) for rt in SINGLE_RUN_TAGS]) if SINGLE_RUN_TAGS else "^$",
        strand_value = "1|2"
    input:
        bam = get_picard_bam,
        bai = lambda wildcards: f"{get_picard_bam(wildcards)}.bai",
        gtf = get_annotation_gtf,
        coverage_complete = get_processing_path("{run_tag}/coverage_single_complete.flag")
    output:
        counts = get_processing_path("{run_tag}/strand/{run_tag}_counts_single_all_s{strand_value}.txt"),
        summary = get_processing_path("{run_tag}/strand/{run_tag}_counts_single_all_s{strand_value}.txt.summary")
    params:
        feature_type = config["feature_type"],
        attribute_type = config["attribute_type"],
        extra = SINGLE_COUNT_OPTIONS_ALL
    log:
        get_processing_path("{run_tag}/logs/featurecounts_single_strand_check_s{strand_value}.log")
    benchmark:
        get_processing_path("{run_tag}/benchmarks/featurecounts_single_strand_check_s{strand_value}.benchmark.txt")
    threads:
        config["cores_featurecounts"]
    conda:
        "../../envs/subread.yaml"
    singularity:
        config.get("singularity_image", "")
    shell:
        """
        # Create output directory
        mkdir -p $(dirname {output.counts})
        mkdir -p $(dirname {log})

        # Log start
        echo "Running featureCounts (single-end, all reads, strand check with -s {wildcards.strand_value}) for {wildcards.run_tag}" > {log}
        echo "Input BAM: {input.bam}" >> {log}
        echo "Output: {output.counts}" >> {log}
        echo "Summary: {output.summary}" >> {log}
        echo "GTF file: {input.gtf}" >> {log}
        echo "Feature type: {params.feature_type}" >> {log}
        echo "Extra options: {params.extra} -s {wildcards.strand_value}" >> {log}

        # Check if GTF file exists
        if [[ ! -f {input.gtf} ]]; then
            echo "ERROR: GTF file {input.gtf} not found" >> {log}
            exit 1
        fi

        # Run featureCounts for single-end data, all reads, with the strand of the check
        featureCounts {params.extra} \\
            -s {wildcards.strand_value} \\
            -T {threads} \\
            -t {params.feature_type} \\
            -g {params.attribute_type} \\
            -a {input.gtf} \\
            -o {output.counts} \\
            {input.bam} \\
            2>> {log}

        # Check if both outputs were created successfully
        if [[ ! -s {output.counts} ]]; then
            echo "ERROR: Failed to create counts file" >> {log}
            exit 1
        fi
        if [[ ! -s {output.summary} ]]; then
            echo "ERROR: Summary file not found at {output.summary}" >> {log}
            exit 1
        fi

        echo "featureCounts (single-end, strand check with -s {wildcards.strand_value}) completed successfully" >> {log}
        """
