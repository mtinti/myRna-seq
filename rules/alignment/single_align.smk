"""
Rules for alignment with bowtie2 for single-end reads
Including read group information for Picard compatibility
"""
import os
import re

# Rule for aligning single-end reads with bowtie2
rule align_single_end:
    wildcard_constraints:
        sample = "|".join([re.escape(s) for s in SINGLE_LOCAL_SAMPLES + SINGLE_FTP_SAMPLES])
    input:
        r = get_cleaned_fastq_single,
        fastp_flag = get_processing_path("{sample}/fastp_single_complete.flag"),
        index = get_bowtie2_index_files()
    output:
        bam = get_processing_path("{sample}/{sample}.bam"),
        bai = get_processing_path("{sample}/{sample}.bam.bai"),
        stats = get_processing_path("{sample}/qc/bowtie2/{sample}.bowtie2_single_stats.txt"),
        flag = get_processing_path("{sample}/alignment_single_complete.flag")
    params:
        genome_index = config["processing_genome_index"],  # Use the copied genome index
        # The Snakefile has checked that a shell reads this text as plain words
        bowtie2_options = config["bowtie2_options"],
        # Read group parameters
        rg_id = lambda wildcards: wildcards.sample,
        rg_sm = lambda wildcards: wildcards.sample,
        rg_lb = lambda wildcards: f"{wildcards.sample}_lib",
        rg_pu = lambda wildcards: f"{wildcards.sample}_unit",
        rg_pl = "ILLUMINA"
    log:
        get_processing_path("{sample}/logs/alignment_single.log")
    benchmark:
        get_processing_path("{sample}/benchmarks/align_single.benchmark.txt")
    threads: 
        config["cores_align"]
    resources:
        mem_mb = 8000
    # Container and environment options
    conda:
        "../../envs/alignment.yaml"
    singularity:
        config.get("singularity_image", "")
    shell:
        """
        # Create necessary directories
        mkdir -p $(dirname {log})
        mkdir -p $(dirname {output.bam})
        mkdir -p $(dirname {output.stats})
        
        # Start logging
        echo "Aligning single-end reads for {wildcards.sample}" > {log}
        echo "Using genome index: {params.genome_index}" >> {log}
        echo "Input file: {input.r}" >> {log}
        echo "Output BAM: {output.bam}" >> {log}
        echo "Including read group information:" >> {log}
        echo "  RG ID: {params.rg_id}" >> {log}
        echo "  RG SM: {params.rg_sm}" >> {log}
        echo "  RG LB: {params.rg_lb}" >> {log}
        echo "  RG PU: {params.rg_pu}" >> {log}
        echo "  RG PL: {params.rg_pl}" >> {log}
        
        # Check if genome index exists
        if [[ ! -f {params.genome_index}.1.bt2 && ! -f {params.genome_index}.1.bt2l ]]; then
            echo "ERROR: Genome index files not found at {params.genome_index}" >> {log}
            echo "Please ensure the reference_fasta path in config.yaml is correct" >> {log}
            echo "and that the Bowtie2 index build step completed successfully." >> {log}
            exit 1
        fi
        
        # Check if input file exists and has content
        if [[ ! -s {input.r} ]]; then
            echo "ERROR: Input file {input.r} does not exist or is empty!" >> {log}
            exit 1
        fi
        
        # Check for command availability
        echo "Checking for bowtie2 availability..." >> {log}
        if ! command -v bowtie2 &> /dev/null; then
            echo "ERROR: bowtie2 command not found!" >> {log}
            echo "Please make sure bowtie2 is installed and in PATH in your container." >> {log}
            exit 1
        fi
        
        echo "Checking for samtools availability..." >> {log}
        if ! command -v samtools &> /dev/null; then
            echo "ERROR: samtools command not found!" >> {log}
            echo "Please make sure samtools is installed and in PATH in your container." >> {log}
            exit 1
        fi
        
        # Verify bowtie2 and samtools versions
        # sed reads every line of the version output. head -n 1 ends after the first line.
        # A tool that writes again after that is stopped by the signal SIGPIPE, and the
        # rule fails.
        echo "Bowtie2 version:" >> {log}
        bowtie2 --version | sed -n 1p >> {log}
        echo "Samtools version:" >> {log}
        samtools --version | sed -n 1p >> {log}
        
        # Check if output file already exists and has content
        if [[ -s {output.bam} && -s {output.bai} ]]; then
            echo "Alignment output already exists for {wildcards.sample}, skipping alignment" >> {log}
        else
            echo "Running bowtie2 on {wildcards.sample}" >> {log}
            
            # Run alignment with bowtie2 with read group information
            echo "Command: bowtie2 {params.bowtie2_options} -p {threads} -x {params.genome_index} \\
                     -U {input.r} \\
                     --rg-id '{params.rg_id}' \\
                     --rg 'SM:{params.rg_sm}' \\
                     --rg 'LB:{params.rg_lb}' \\
                     --rg 'PU:{params.rg_pu}' \\
                     --rg 'PL:{params.rg_pl}'" >> {log}
            
            # Run with output captured to QC file
            (bowtie2 {params.bowtie2_options} -p {threads} -x {params.genome_index} \\
                     -U {input.r} \\
                     --rg-id '{params.rg_id}' \\
                     --rg 'SM:{params.rg_sm}' \\
                     --rg 'LB:{params.rg_lb}' \\
                     --rg 'PU:{params.rg_pu}' \\
                     --rg 'PL:{params.rg_pl}' \\
                     2> {output.stats} | \\
             samtools view -bSu -@ {threads} | \\
             samtools sort -@ {threads} -o {output.bam}) >> {log} 2>&1 || {{
                # Snakemake removes the statistics file of a failed job, and the error message of bowtie2 is in it.
                echo "ERROR: The alignment failed. Messages of bowtie2:" >> {log}
                cat {output.stats} >> {log}
                exit 1
            }}
             
            # Check if BAM file was created successfully
            if [[ ! -s {output.bam} ]]; then
                echo "ERROR: Failed to create BAM file. Check logs for details." >> {log}
                cat {output.stats} >> {log}
                exit 1
            fi
            
            # Create index for the BAM file
            echo "Indexing BAM file with {threads} threads..." >> {log}
            samtools index -@ {threads} {output.bam}
            
            echo "Alignment complete for {wildcards.sample}" >> {log}
        fi
        
        # Create flag file to indicate completion
        echo "Alignment complete for single-end sample {wildcards.sample}" > {output.flag}
        echo "Timestamp: $(date)" >> {output.flag}
        echo "Files created:" >> {output.flag}
        echo "- BAM file: {output.bam}" >> {output.flag}
        echo "- BAM index: {output.bai}" >> {output.flag}
        echo "- Bowtie2 stats: {output.stats}" >> {output.flag}
        """