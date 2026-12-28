"""
Rules for the CRAM file of a run tag.
The Snakefile includes this file only when write_cram is true.

write_cram writes the BAM after duplicate marking as CRAM, unmapped reads included, and
its index. For nanopore run tags, which skip duplicate marking, it takes the merged BAM.
check_cram compares the CRAM with the BAM, with the reads that were aligned and with the
reference. copy_results waits for the report of check_cram, and it is the only rule that
removes a BAM. So a BAM is removed only after its CRAM passed every check, and only while it
has the md5 sum of the BAM that was checked.
"""
import os
import sys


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


def get_acquired_reads(wildcards):
    """Return the read files of a run tag as this run copied or downloaded them, for all samples"""
    return [path for sample in RUN_TAG_SAMPLES.get(wildcards.run_tag, [wildcards.run_tag]) for path in get_raw_fastq_files(sample)]


def get_cram_sample_options(wildcards):
    """Return the options that name the samples of a run tag, their read files and the md5 sums of the sample sheet.

    The samples are sorted by name, so the list of samples has one text for the same samples and reads.
    """
    options, samples = [], sorted(RUN_TAG_SAMPLES.get(wildcards.run_tag, [wildcards.run_tag]), key=str)
    for sample, line in zip(samples, get_sample_lines(samples, SAMPLES_DF)):
        name, *sums = line.split("\t")
        if get_source_type(sample) == "sra_paired":
            sums = ["unpacked"] * len(sums)
        words = [name] + [word for known, path in zip(sums, get_raw_fastq_files(sample)) for word in (known, path)]
        options += ["-i", "\t".join(words)]
    return options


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
    params:
        cram_test = os.path.join(workflow.basedir, "rules", "cram_results.py")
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

        # samtools does not notice an index of another FASTA file, and then writes other bases or none. The Python of
        # Snakemake can be missing in a container.
        python={sys.executable:q}
        if ! "$python" -c "" 2> /dev/null; then python=python3; fi
        "$python" {params.cram_test:q} index {wildcards.run_tag:q} {input.reference:q} | tee -a {log} >&2

        # No filter: every record of the BAM goes into the CRAM, unmapped reads included.
        samtools view -@ {threads} -C -T {input.reference:q} -o {output.cram} {input.bam} 2>> {log}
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
        # The read files before fastp. The script writes their md5 sums into the list of samples.
        acquired_reads = get_acquired_reads,
        script = os.path.join(workflow.basedir, "rules", "scripts", "cram_check.sh")
    output:
        report = get_processing_path("{run_tag}/cram/cram_check.tsv"),
        # The md5 sums of the CRAM file, of its index and of the list of samples
        md5 = get_processing_path("{run_tag}/cram/{run_tag}.cram.md5"),
        # Name, length and md5 sum of the sequences that the CRAM file was checked against
        sequences = get_processing_path("{run_tag}/cram/cram_reference.tsv"),
        # The md5 sums of the BAM file and of the CRAM file that was compared with it
        bam_md5 = get_processing_path("{run_tag}/cram/checked_bam.md5"),
        # The samples of the CRAM file, with the md5 sums of the read files that were aligned
        samples = get_processing_path("{run_tag}/cram/cram_samples.txt")
    params:
        layout = get_cram_layout,
        fastq_1 = lambda wildcards, input: " ".join(f"-1 {path}" for path in input.fastq_1),
        fastq_2 = lambda wildcards, input: " ".join(f"-2 {path}" for path in input.fastq_2),
        samples = get_cram_sample_options,
        # The folders that hold the reads of the run tag and what was made from them
        folders = lambda wildcards: [get_processing_path(name) for name in dict.fromkeys(
            [*RUN_TAG_SAMPLES.get(wildcards.run_tag, [wildcards.run_tag]), f"merged/{wildcards.run_tag}", wildcards.run_tag])]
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
        bash {input.script:q} -c {input.cram} -a {input.bam} \\
            -r {input.reference:q} -r {input.staged_reference} \\
            -l {params.layout} {params.fastq_1} {params.fastq_2} \\
            -o {output.report} -m {output.md5} -s {output.sequences} -b {output.bam_md5} \\
            -n {output.samples} {params.samples:q} -t {threads} 2> {log}.message || status=$?
        cat {log}.message >> {log}
        # The script writes the report only when every check passed.
        if [ -f {output.report} ]; then cat {output.report} >> {log}; fi
        if [ "$status" -ne 0 ]; then
            cat {log}.message >&2
            rm -f {log}.message
            if [ "$status" -ne 1 ]; then
                # The checks did not start, and the message of the script says why.
                remedy=
                if [ "$status" -eq 3 ]; then
                    folders=
                    for folder in {params.folders:q}; do
                        if [ -e "$folder" ]; then folders="$folders${{folders:+, }}$folder"; fi
                    done
                    remedy=" The processing folder holds other reads than the sample sheet lists. Use a new processing_dir, or move these folders aside and start the workflow again: $folders"
                fi
                echo "ERROR: The CRAM file of {wildcards.run_tag} was not checked. The BAM file was not removed.$remedy" | tee -a {log} >&2
                exit 1
            fi
            remedy="To write the CRAM file again, remove the folder $(dirname {output.report}) and start the workflow again."
            echo "ERROR: The CRAM file of {wildcards.run_tag} did not pass its checks. The BAM file was not removed. $remedy" >> {log}
            echo "ERROR: The CRAM file of {wildcards.run_tag} did not pass its checks. The BAM file was not removed. $remedy" >&2
            exit 1
        fi
        rm -f {log}.message

        echo "Every check of the CRAM file passed" >> {log}
        """
