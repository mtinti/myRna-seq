"""
Rules for the CRAM file of a run tag.
The Snakefile includes this file only when write_cram is true.

write_cram writes the BAM after duplicate marking as CRAM, unmapped reads included, and
its index. For nanopore run tags, which skip duplicate marking, it takes the merged BAM.
check_cram compares the CRAM with the BAM, with the reads that were aligned and with the
reference. copy_results waits for the report of check_cram, and it is the only rule that
removes a BAM. So a BAM is removed only after its CRAM passed every check.
"""
import os


def get_cram_fastq_files(wildcards, mate):
    """Return the FASTQ files that the aligner read for a run tag: one file per sample.

    mate is 1 or 2. Single-end and nanopore run tags have no files for mate 2.
    Paired and single samples are aligned after fastp, nanopore samples as they come in.
    """
    run_tag = wildcards.run_tag
    files = []
    for sample in RUN_TAG_SAMPLES.get(run_tag, [run_tag]):
        if is_paired_end(run_tag):
            files.append(get_processing_path(f"{sample}/{sample}.{mate}.cleaned.fastq.gz"))
        elif mate == 1 and is_nanopore(run_tag):
            files.append(get_processing_path(f"{sample}/{sample}.fastq.gz"))
        elif mate == 1:
            files.append(get_processing_path(f"{sample}/{sample}.cleaned.fastq.gz"))
    return files


def get_cram_layout(wildcards):
    """Return 'paired', 'single' or 'nanopore' for a run tag"""
    if is_nanopore(wildcards.run_tag):
        return "nanopore"
    return get_count_kind(wildcards.run_tag)


# Rule to write the CRAM file of a run tag and its index
rule write_cram:
    input:
        bam = get_picard_bam,
        bai = lambda wildcards: f"{get_picard_bam(wildcards)}.bai",
        markduplicates_flag = get_markduplicates_flag,
        reference = get_cram_reference()
    output:
        cram = get_processing_path("{run_tag}/cram/{run_tag}.cram"),
        crai = get_processing_path("{run_tag}/cram/{run_tag}.cram.crai")
    log:
        get_processing_path("{run_tag}/logs/cram_write.log")
    benchmark:
        get_processing_path("{run_tag}/benchmarks/cram_write.benchmark.txt")
    threads:
        config["cores_flagstat"]
    conda:
        "../../envs/samtools.yaml"
    singularity:
        config.get("singularity_image", "")
    shell:
        """
        mkdir -p $(dirname {output.cram})
        mkdir -p $(dirname {log})

        echo "Writing the CRAM file of {wildcards.run_tag}" > {log}
        echo "Input BAM: {input.bam}" >> {log}
        echo "Reference: {input.reference}" >> {log}
        echo "Samtools version:" >> {log}
        samtools --version | sed -n 1p >> {log}

        # No filter: every record of the BAM goes into the CRAM, unmapped reads included.
        samtools view -@ {threads} -C -T {input.reference} -o {output.cram} {input.bam} 2>> {log}
        samtools index -@ {threads} {output.cram} 2>> {log}

        echo "CRAM file and index written" >> {log}
        """


# Rule to check the CRAM file of a run tag. It fails when a check fails, and the BAM stays.
rule check_cram:
    input:
        cram = get_processing_path("{run_tag}/cram/{run_tag}.cram"),
        crai = get_processing_path("{run_tag}/cram/{run_tag}.cram.crai"),
        bam = get_picard_bam,
        bai = lambda wildcards: f"{get_picard_bam(wildcards)}.bai",
        reference = get_cram_reference(),
        # The copy of the reference in the processing directory, which the aligners used
        staged_reference = get_reference_fasta(),
        fastq_1 = lambda wildcards: get_cram_fastq_files(wildcards, 1),
        fastq_2 = lambda wildcards: get_cram_fastq_files(wildcards, 2),
        script = os.path.join(workflow.basedir, "rules", "scripts", "cram_check.sh")
    output:
        report = get_processing_path("{run_tag}/cram/cram_check.tsv"),
        md5 = get_processing_path("{run_tag}/cram/{run_tag}.cram.md5")
    params:
        layout = get_cram_layout,
        fastq_1 = lambda wildcards, input: " ".join(f"-1 {path}" for path in input.fastq_1),
        fastq_2 = lambda wildcards, input: " ".join(f"-2 {path}" for path in input.fastq_2)
    log:
        get_processing_path("{run_tag}/logs/cram_check.log")
    benchmark:
        get_processing_path("{run_tag}/benchmarks/cram_check.benchmark.txt")
    threads:
        config["cores_flagstat"]
    conda:
        "../../envs/samtools.yaml"
    singularity:
        config.get("singularity_image", "")
    shell:
        """
        mkdir -p $(dirname {output.report})
        mkdir -p $(dirname {log})

        echo "Checking the CRAM file of {wildcards.run_tag}" > {log}
        echo "CRAM: {input.cram}" >> {log}
        echo "BAM: {input.bam}" >> {log}
        echo "FASTQ files: {input.fastq_1} {input.fastq_2}" >> {log}

        # The script prints the names of the failed checks. The message goes to the log
        # and to the output of Snakemake.
        status=0
        bash {input.script} -c {input.cram} -a {input.bam} \\
            -r {input.reference} -r {input.staged_reference} \\
            -l {params.layout} {params.fastq_1} {params.fastq_2} \\
            -o {output.report} -m {output.md5} -t {threads} 2> {log}.message || status=$?
        cat {log}.message >> {log}
        cat {output.report} >> {log}
        if [ "$status" -ne 0 ]; then
            cat {log}.message >&2
            rm -f {log}.message
            remedy="To write the CRAM file again, remove the folder $(dirname {output.report}) and start the workflow again."
            echo "ERROR: The CRAM file of {wildcards.run_tag} did not pass its checks. The BAM file was not removed. $remedy" >> {log}
            echo "ERROR: The CRAM file of {wildcards.run_tag} did not pass its checks. The BAM file was not removed. $remedy" >&2
            exit 1
        fi
        rm -f {log}.message

        echo "Every check of the CRAM file passed" >> {log}
        """
