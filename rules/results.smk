"""
Rules for copying final results to the results directory
Updated to handle run tag groups with a simpler approach
"""
import os
import re
import shutil
import sys

from cram_results import describe_bam_remedy

def describe_refused_copy(run_tag, declared_outputs):
    """Return the sentences that say what a refused copy leaves in the results folder of a run tag.

    Snakemake removes the declared outputs of a rule before its commands run. So a copy that
    is refused by its first tests has already lost these files of an earlier run.
    """
    folder = get_results_path(run_tag)
    *names, last = sorted(os.path.relpath(path, folder) for path in declared_outputs)
    names = f"{', '.join(names)} and {last}" if names else last
    them = "it" if len(declared_outputs) == 1 else "them"
    return (
        f"No new result was copied. The results of an earlier run stay in {folder}, except for {names}. "
        f"Snakemake removed {them} before the copy started. The next run with the same settings writes {them} again."
    )

def describe_stopped_copy(run_tag):
    """Return the sentences that say what a copy leaves that stops after it replaced the main results"""
    return (
        f"The other results of this run are already in {get_results_path(run_tag)}. The CRAM file there was not replaced, "
        "and no file of the processing folder was removed."
    )

def check_results_to_replace(wildcards):
    """Stop the workflow when a copy would replace or publish files that do not fit the run tag. Return no input files.

    Snakemake calls this function for each copy job while it builds the job graph. No job has run
    then, and Snakemake removes the old outputs of a job only when the job starts. The check at the
    start of the Snakefile does not see a run tag that the user asks for by name and that is finished or
    not selected.
    stop_workflow ends the program here. Snakemake catches an exception of an input function: it
    ignores the exception when the output exists and another job needs it, or adds a traceback.
    """
    # The process of a job builds a job graph too, while the copy replaces the tables.
    if workflow.is_main_process:
        run_tags = list(dict.fromkeys([*RUN_TAG_SAMPLES, wildcards.run_tag]))
        finished_counts = find_finished_counts_of_another_strandedness(
            config, [wildcards.run_tag], SAMPLES_DF, RUN_TAG_SAMPLES
        )
        if finished_counts:
            stop_workflow(describe_finished_counts(
                config, finished_counts, run_tags, SAMPLES_DF, RUN_TAG_SAMPLES, asked_by_name=True))
        if wildcards.run_tag not in RUN_TAG_SAMPLES:
            stop_workflow(describe_unknown_run_tag(config, wildcards.run_tag))
        stop_on_results_of_other_options([wildcards.run_tag])
        stop_on_cram_files_to_keep([wildcards.run_tag], asked_by_name=True)
        stop_on_results_of_more_samples([wildcards.run_tag], asked_by_name=True)
        stop_on_kept_files([wildcards.run_tag])
        stop_on_kept_counts_for_finished_results(wildcards.run_tag)
    return []

# Rule to copy final results to the results directory
# Rule to copy final results to the results directory and optionally clean up processing files
# Rule to copy final results to the results directory and optionally clean up processing files
# Rule to copy final results to the results directory and optionally clean up processing files
rule copy_results:
    wildcard_constraints:
        # The processing folder can lie in the results folder. Without this line its files, such as
        # processing/<sample>/cram/cram_check.tsv, look like results of a run tag with slashes in its name. The
        # results folder can also be processing/<sample>, and the same file then looks like results of "cram".
        run_tag = "|".join([r"(?!cram/)[^/]+", *(re.escape(str(run_tag)) for run_tag in RUN_TAG_SAMPLES)])
    input:
        # No file, only a check of the results that the copy would replace and of the kept processing files
        results_to_replace = check_results_to_replace,
        # Required inputs from previous steps - use helper functions to get type-specific flags
        qc_complete = lambda wildcards: get_qc_flag(wildcards.run_tag),
        featurecounts_complete = lambda wildcards: get_featurecounts_flag(wildcards.run_tag),
        rpkm_complete = lambda wildcards: get_rpkm_flag(wildcards.run_tag),
        # The two RPKM tables by name, so that a missing table is made again although its flag exists
        rpkm_tables = lambda wildcards: get_rpkm_tables(wildcards.run_tag),
        coverage_complete = lambda wildcards: get_coverage_flag(wildcards.run_tag),
        benchmark_summary = get_processing_path("{run_tag}/benchmarks_summary.txt"),
        # Tables and summary of the strand check, only when strand_check is on
        strand_check_complete = lambda wildcards: get_strand_check_files(wildcards.run_tag),
        # The CRAM file of the run tag and the files of its checks, only when write_cram is on. The
        # rule check_cram writes its files only when every check passed.
        cram_check_complete = lambda wildcards: get_cram_files(wildcards.run_tag)
    output:
        # The copied strand summary, only when strand_check is on
        *get_strand_summary_results(["{run_tag}"]),
        # The copied report of the CRAM checks, only when write_cram is on. Snakemake removes the outputs
        # of a rule before the rule starts, so the CRAM file itself is not declared here.
        *get_cram_report_results(["{run_tag}"]),
        # Flag in results directory (won't be cleaned up)
        complete = get_results_path("{run_tag}/copy_complete.txt")
    params:
        # Source directories and files
        proc_dir = get_processing_path("{run_tag}"),
        # BAM file
        bam_file = get_picard_bam,
        bam_index = lambda wildcards: f"{get_picard_bam(wildcards)}.bai",
        # Coverage files
        all_bw = get_processing_path("{run_tag}/{run_tag}_all.bw"),
        unique_bw = get_processing_path("{run_tag}/{run_tag}_unique.bw"),
        # Merged benchmarks file
        merged_benchmarks = get_processing_path("{run_tag}/benchmarks/merged_benchmarks.txt"),
        # QC directory
        qc_dir = get_processing_path("{run_tag}/qc"),
        # Benchmark directory
        benchmark_dir = get_processing_path("{run_tag}/benchmarks"),
        # Logs directory
        logs_dir = get_processing_path("{run_tag}/logs"),
        # Strand check directory
        strand_dir = get_processing_path("{run_tag}/strand"),
        # Original samples in this run tag (for run tags)
        original_samples = lambda wildcards: RUN_TAG_SAMPLES.get(wildcards.run_tag, [wildcards.run_tag]),
        # Target directories
        results_sample_dir = get_results_path("{run_tag}"),
        results_qc_dir = get_results_path("{run_tag}/qc"),
        results_benchmark_dir = get_results_path("{run_tag}/benchmarks"),
        results_logs_dir = get_results_path("{run_tag}/logs"),
        results_strand_dir = get_results_path("{run_tag}/strand"),
        # Count tables of the strand check and their featureCounts summaries
        strand_tables = lambda wildcards: get_strand_table_names(wildcards.run_tag, get_count_kind(wildcards.run_tag)),

        # Strand settings used for counting
        strandedness = config["strandedness"],
        strand_check = str(config["strand_check"]).lower(),
        # paired or single, as the count tables are named
        count_kind = lambda wildcards: get_count_kind(wildcards.run_tag),
        # Script that reads the strandedness of the count tables
        count_test = os.path.join(workflow.basedir, "rules", "count_strandedness.py"),
        # The options of bowtie2 for this run tag, empty for nanopore reads, and the script that reads those of the alignment
        bowtie2_options = lambda wildcards: "" if is_nanopore(wildcards.run_tag) else config["bowtie2_options"],
        bowtie2_test = os.path.join(workflow.basedir, "rules", "bowtie2_options.py"),
        # The end of each message of a refused copy
        refused_copy_note = lambda wildcards, output: describe_refused_copy(wildcards.run_tag, output),

        # CRAM directory, and whether a CRAM is written
        cram_dir = get_processing_path("{run_tag}/cram"),
        write_cram = str(config["write_cram"]).lower(),
        # Script that reads the report and the md5 file of the CRAM file, and the FASTA file of the user.
        # The cleanup removes the copy of that FASTA file, and samtools needs it to read the CRAM file.
        cram_test = os.path.join(workflow.basedir, "rules", "cram_results.py"),
        cram_reference = get_cram_reference(),
        # The lines of the list of samples that follow from the sample sheet, only when write_cram is on
        sheet_lines = lambda wildcards: get_sample_lines(RUN_TAG_SAMPLES.get(wildcards.run_tag, [wildcards.run_tag]), SAMPLES_DF) if config["write_cram"] else [],
        stopped_copy_note = lambda wildcards: describe_stopped_copy(wildcards.run_tag),
        # What the user does when the BAM file is not the one that was checked
        bam_remedy = lambda wildcards: describe_bam_remedy(get_processing_path(f"{wildcards.run_tag}/cram"), get_picard_bam(wildcards)),
        
        # Config options for copying - convert to lowercase for consistency
        copy_bam = str(config.get("copy_bam", False)).lower(),
        copy_fastq = str(config.get("copy_fastq", False)).lower(),
        copy_benchmarks = str(config.get("copy_benchmarks", True)).lower(),
        copy_logs = str(config.get("copy_logs", True)).lower(),
        
        # Cleanup option
        cleanup_processing = str(config.get("cleanup_processing", False)).lower(),
        
        # Directories to clean up after copying
        sample_dirs_to_cleanup = lambda wildcards: [
            get_processing_path(sample) 
            for sample in RUN_TAG_SAMPLES.get(wildcards.run_tag, [wildcards.run_tag])
        ],
        merged_dir_to_cleanup = get_processing_path("merged/{run_tag}"),
        run_tag_dir_to_cleanup = get_processing_path("{run_tag}")
        
    log:
        # Log file in results directory (won't be cleaned up)
        get_results_path("{run_tag}/logs/copy_results.log")
    shell:
        """
        # Create target directories
        mkdir -p {params.results_sample_dir}
        mkdir -p {params.results_qc_dir}
        mkdir -p $(dirname {log})
        
        # Start logging
        echo "Copying results for {wildcards.run_tag} to {params.results_sample_dir}" > {log}
        echo "Timestamp: $(date)" >> {log}
        echo "Cleanup setting: {params.cleanup_processing}" >> {log}
        
        # Log original samples if this is a run tag group
        if [ "{wildcards.run_tag}" != "{params.original_samples}" ]; then
            echo "Run tag group containing samples: {params.original_samples}" >> {log}
        fi
        
        # Read from the BAM file with which options bowtie2 aligned the reads, before any result is replaced.
        # The record goes into the log now, because a copy that is stopped leaves no sample marker.
        bowtie2_record=""
        if [ -n "{params.bowtie2_options}" ]; then
            if ! bowtie2_record=$("{sys.executable}" "{params.bowtie2_test}" "{wildcards.run_tag}" "{params.bam_file}" "{params.bowtie2_options}" "{params.refused_copy_note}"); then
                echo "$bowtie2_record" | tee -a "{log}" >&2
                exit 1
            fi
            echo "$bowtie2_record" >> "{log}"
        fi

        # Test the count tables before any file in the results folder is replaced. The sample marker
        # records the requested strandedness, so the tables must have been made with it.
        "{sys.executable}" "{params.count_test}" "{wildcards.run_tag}" {params.count_kind} {params.strandedness} "{params.proc_dir}" "{params.refused_copy_note}" | tee -a "{log}" >&2

        # Test the strand files and their places in the results folder for the same reason
        if [ "{params.strand_check}" = "true" ]; then
            refuse_strand_copy() {{
                echo "ERROR: Cannot copy the strand check of {wildcards.run_tag}. $1 $2 and run the workflow again. {params.refused_copy_note}" | tee -a "{log}" >&2
                exit 1
            }}
            for name in {params.strand_tables} strand_summary.tsv; do
                file="{params.strand_dir}/$name"
                if [ ! -f "$file" ] || [ ! -s "$file" ]; then
                    refuse_strand_copy "The strand file $file in the processing folder is missing, empty or not a regular file." \
                        "Move the folder {params.strand_dir} aside"
                fi
            done
            # A link that leads nowhere does not count as an existing path, so it has a test of its own.
            if [ ! -d "{params.results_strand_dir}" ] && {{ [ -e "{params.results_strand_dir}" ] || [ -L "{params.results_strand_dir}" ]; }}; then
                refuse_strand_copy "{params.results_strand_dir} in the results folder is not a folder." \
                    "Move {params.results_strand_dir} aside"
            fi
            for name in {params.strand_tables} strand_summary.tsv; do
                file="{params.results_strand_dir}/$name"
                if [ -e "$file" ] && [ ! -f "$file" ]; then
                    refuse_strand_copy "$file in the results folder is not a regular file." \
                        "Move the folder {params.results_strand_dir} aside"
                fi
            done
            # The copy writes each strand file to <name>.part first and then renames it, so a stopped
            # copy leaves no half-written file under the final name.
            for name in {params.strand_tables} strand_summary.tsv; do
                file="{params.results_strand_dir}/$name.part"
                if [ -d "$file" ] && [ ! -L "$file" ]; then
                    refuse_strand_copy "$file in the results folder is a folder, and the copy needs this name for a temporary file." \
                        "Move $file aside"
                fi
            done
            mkdir -p "{params.results_strand_dir}"
        fi

        # A copy that fails removes its temporary files.
        temporary_files=()
        temporary_folder=""
        trap 'if [ "${{#temporary_files[@]}}" -gt 0 ]; then rm -f "${{temporary_files[@]}}"; fi; if [ -n "$temporary_folder" ]; then rm -rf "$temporary_folder"; fi' EXIT

        # Test the CRAM file, its index, its md5 file and its report, and copy them to a temporary folder in
        # the results folder. The copies are compared here, before any result is replaced. They get their
        # names after the main results. The cleanup runs only when cram_copy_verified is true.
        cram_copy_verified=false
        cram_name="{wildcards.run_tag}.cram"
        cram_md5() {{
            if command -v md5sum > /dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi
        }}
        # Compare the md5 sum of a file with the recorded one. The recorded sum is empty when no record exists, and no
        # file fits an empty sum. The path goes to no_md5 when md5sum gives no sum, because the file can then be right.
        no_md5=""
        has_md5() {{
            local sum
            sum=$(cram_md5 "$1" 2>> "{log}") || sum=""
            if [[ ! "$sum" =~ ^[0-9a-f]{{32}}$ ]]; then no_md5=$1; return 1; fi
            [ "$sum" = "$2" ]
        }}
        bam_file="{params.bam_file}"
        bam_name=$(basename "$bam_file")
        if [ "{params.write_cram}" = "true" ]; then
            refuse_cram_copy() {{
                echo "ERROR: Cannot copy the CRAM file of {wildcards.run_tag}. $1 $2 and run the workflow again. {params.refused_copy_note}" | tee -a "{log}" >&2
                exit 1
            }}
            refuse_without_md5() {{ refuse_cram_copy "The workflow cannot compute the md5 sum of $1." "Check that the command md5sum works"; }}
            refuse_unreadable() {{
                if [ ! -f "$1" ] || [ ! -r "$1" ]; then
                    refuse_cram_copy "The workflow cannot read $1." "Check that the file exists and that you can read it,"
                fi
            }}
            "{sys.executable}" "{params.cram_test}" "{params.cram_dir}" "{wildcards.run_tag}" "{params.cram_reference}" "$bam_file" "{params.refused_copy_note}" | tee -a "{log}" >&2
            names=(cram_samples.txt "$cram_name.md5" cram_check.tsv "$cram_name" "$cram_name.crai")
            if [ "{params.copy_bam}" = "true" ]; then names+=("$bam_name" "$bam_name.bai"); fi
            for name in "${{names[@]}}"; do
                file="{params.results_sample_dir}/$name"
                if [ -e "$file" ] && [ ! -f "$file" ]; then
                    refuse_cram_copy "$file in the results folder is not a regular file." "Move $file aside"
                fi
            done
            # Only this job knows the name of the folder, so another run with the same run tag cannot exchange the files.
            if ! answer=$("{sys.executable}" "{params.cram_test}" folder "{params.results_sample_dir}" "{wildcards.run_tag}" $$ "{log}" "{params.refused_copy_note}"); then
                echo "$answer" | tee -a "{log}" >&2
                exit 1
            fi
            temporary_folder=$answer
            echo "Copying CRAM file, index, list of samples, md5 file and check report to $temporary_folder" >> "{log}"
            # The md5 file comes first, because the copies of the other files must have the sums in it.
            cram_sums="$temporary_folder/$cram_name.md5"
            for name in "$cram_name.md5" cram_check.tsv cram_samples.txt "$cram_name" "$cram_name.crai"; do
                source_file="{params.cram_dir}/$name"
                part="$temporary_folder/$name"
                refuse_unreadable "$source_file"
                same=true
                set -o noclobber
                cat "$source_file" 2>> "{log}" > "$part" || same=false
                set +o noclobber
                # A copy that was not written whole is not read again.
                case "$same $name" in
                    "true $cram_name" | "true $cram_name.crai" | "true cram_samples.txt")
                        checked_md5=$(name="$name" awk '$2 == ENVIRON["name"] {{ print $1 }}' "$cram_sums")
                        if ! has_md5 "$part" "$checked_md5"; then
                            if [ -z "$no_md5" ] && ! has_md5 "$source_file" "$checked_md5" && [ -z "$no_md5" ]; then
                                refuse_cram_copy "$source_file does not have the md5 sum of the checked file." "Move the folder {params.cram_dir} aside"
                            fi
                            [ -z "$no_md5" ] || refuse_without_md5 "$no_md5"
                            same=false
                        fi
                        ;;
                    "true "*)
                        cmp -s "$source_file" "$part" || same=false
                        ;;
                esac
                if [ "$same" = "false" ]; then
                    refuse_cram_copy "The copy $part differs from $source_file." "Check the free space of the results folder"
                fi
            done
            # The marker records these two sums, and the next start compares them with the two files. So the copy
            # needs both before it replaces a result.
            sum_of_md5_file=$(cram_md5 "$cram_sums" 2>> "{log}") || sum_of_md5_file=""
            sum_of_report=$(cram_md5 "$temporary_folder/cram_check.tsv" 2>> "{log}") || sum_of_report=""
            [[ "$sum_of_md5_file" =~ ^[0-9a-f]{{32}}$ ]] ||
                refuse_without_md5 "$cram_sums"
            [[ "$sum_of_report" =~ ^[0-9a-f]{{32}}$ ]] ||
                refuse_without_md5 "$temporary_folder/cram_check.tsv"
            # The sums of the files that this job copied. The results must have them before the cleanup starts.
            sum_of_cram=$(name="$cram_name" awk '$2 == ENVIRON["name"] {{ print $1 }}' "$cram_sums")
            sum_of_index=$(name="$cram_name.crai" awk '$2 == ENVIRON["name"] {{ print $1 }}' "$cram_sums")
            sum_of_list=$(name="cram_samples.txt" awk '$2 == ENVIRON["name"] {{ print $1 }}' "$cram_sums")
            # The sum that the checks recorded for the BAM file. The copy of the BAM file must have it, and the
            # cleanup below removes the BAM file only while it has it.
            bam_md5=$(name="$bam_name" awk '$2 == ENVIRON["name"] {{ print $1 }}' "{params.cram_dir}/checked_bam.md5")
            if [ "{params.copy_bam}" = "true" ]; then
                echo "Copying BAM file and index to $temporary_folder" >> "{log}"
                for source_file in "$bam_file" "{params.bam_index}"; do
                    part="$temporary_folder/$(basename "$source_file")"
                    refuse_unreadable "$source_file"
                    same=true
                    set -o noclobber
                    cat "$source_file" 2>> "{log}" > "$part" || same=false
                    set +o noclobber
                    if [ "$same" = "true" ] && [ "$source_file" = "$bam_file" ]; then
                        if ! has_md5 "$part" "$bam_md5"; then
                            if [ -z "$no_md5" ] && ! has_md5 "$source_file" "$bam_md5" && [ -z "$no_md5" ]; then
                                refuse_cram_copy "$bam_file does not have the md5 sum of the BAM file that was checked." "{params.bam_remedy}"
                            fi
                            [ -z "$no_md5" ] || refuse_without_md5 "$no_md5"
                            same=false
                        fi
                    elif [ "$same" = "true" ]; then
                        cmp -s "$source_file" "$part" || same=false
                    fi
                    if [ "$same" = "false" ]; then
                        refuse_cram_copy "The copy $part differs from $source_file." "Check the free space of the results folder"
                    fi
                done
                sum_of_bam_index=$(cram_md5 "$temporary_folder/$bam_name.bai" 2>> "{log}") || sum_of_bam_index=""
                [[ "$sum_of_bam_index" =~ ^[0-9a-f]{{32}}$ ]] ||
                    refuse_without_md5 "$temporary_folder/$bam_name.bai"
            fi
            # Compare the list of samples in the temporary folder with the sample sheet and with a CRAM file in the results.
            # The start read the results before the first job, and kept processing files can hold other reads than the sheet
            # lists. The argument is the end of the message.
            compare_cram_samples() {{
                "{sys.executable}" "{params.cram_test}" compare "{params.cram_dir}" "{wildcards.run_tag}" "{params.results_sample_dir}" "$temporary_folder/cram_samples.txt" "$1" {params.sheet_lines:q} | tee -a "{log}" >&2
            }}
            compare_cram_samples "{params.refused_copy_note}"
        fi

        # Without the strand check this copy makes no strand files. Those of an earlier copy can belong to another alignment
        # than the new counts, so their folder gets another name. A later strand check then makes new files.
        old_strand="{params.results_strand_dir}"
        if [ "{params.strand_check}" != "true" ] && {{ [ -e "$old_strand/strand_summary.tsv" ] || [ -L "$old_strand/strand_summary.tsv" ]; }}; then
            moved_strand="$old_strand.earlier"
            number=2
            while [ -e "$moved_strand" ] || [ -L "$moved_strand" ]; do
                moved_strand="$old_strand.earlier.$number"
                number=$((number + 1))
            done
            if ! mv "$old_strand" "$moved_strand" 2>> "{log}"; then
                echo "ERROR: Cannot rename $old_strand, which belongs to an earlier alignment. Move this folder aside and run the workflow again. {params.refused_copy_note}" | tee -a "{log}" >&2
                exit 1
            fi
            echo "Note: The strand check in $old_strand belongs to an earlier alignment. It is now in $moved_strand. Set strand_check to true to make a new one." | tee -a "{log}" >&2
        fi

        # Copy QC directory
        echo "Copying QC directory" >> {log}
        cp -R {params.qc_dir}/* {params.results_qc_dir}/ 2>> {log}
        
        # Copy bigWig files
        echo "Copying bigWig files" >> {log}
        cp {params.all_bw} {params.results_sample_dir}/ 2>> {log}
        cp {params.unique_bw} {params.results_sample_dir}/ 2>> {log}
        
        # Copy the two count tables that were tested above. The processing folder can hold others.
        echo "Copying count files" >> {log}
        for reads in all unique; do
            cp "{params.proc_dir}/{wildcards.run_tag}_counts_{params.count_kind}_$reads.txt" "{params.results_sample_dir}/" 2>> "{log}"
        done

        # Copy the RPKM tables of these two count tables
        echo "Copying RPKM files" >> {log}
        for reads in all unique; do
            cp "{params.proc_dir}/{wildcards.run_tag}_rpkm_{params.count_kind}_$reads.txt" "{params.results_sample_dir}/" 2>> "{log}"
        done

        # Copy benchmark summary file
        echo "Copying benchmark summary" >> {log}
        cp {params.merged_benchmarks} {params.results_sample_dir}/ 2>> {log}
        
        # Copy BAM file if configured
        if [ "{params.copy_bam}" = "true" ] && [ "{params.write_cram}" = "true" ]; then
            echo "The BAM file and its index get their names together with the CRAM file" >> {log}
        elif [ "{params.copy_bam}" = "true" ]; then
            echo "Copying BAM file and index" >> {log}
            cp {params.bam_file} {params.results_sample_dir}/ 2>> {log}
            cp {params.bam_index} {params.results_sample_dir}/ 2>> {log}
        else
            echo "Skipping BAM file copy (disabled in config)" >> {log}
        fi

        # Copy FASTQ files if configured
        if [ "{params.copy_fastq}" = "true" ]; then
            if [ "{wildcards.run_tag}" != "{params.original_samples[0]}" ]; then
                # For run tag groups, create a subdirectory with original FASTQ files
                mkdir -p {params.results_sample_dir}/original_fastq
                echo "Copying original FASTQ files to subdirectory" >> {log}
                
                # Copy original FASTQ files for each sample in the run tag group
                for sample in {params.original_samples}; do
                    # Determine if paired or single end
                    if grep -q "paired" {params.proc_dir}/qc_paired_complete.flag 2>/dev/null; then
                        if [ -f $(dirname {params.proc_dir})/$sample/$sample.1.fastq.gz ]; then
                            echo "Copying paired-end FASTQ for $sample" >> {log}
                            cp $(dirname {params.proc_dir})/$sample/$sample.1.fastq.gz {params.results_sample_dir}/original_fastq/ 2>> {log}
                            cp $(dirname {params.proc_dir})/$sample/$sample.2.fastq.gz {params.results_sample_dir}/original_fastq/ 2>> {log}
                        fi
                    else
                        if [ -f $(dirname {params.proc_dir})/$sample/$sample.fastq.gz ]; then
                            echo "Copying single-end FASTQ for $sample" >> {log}
                            cp $(dirname {params.proc_dir})/$sample/$sample.fastq.gz {params.results_sample_dir}/original_fastq/ 2>> {log}
                        fi
                    fi
                done
            else
                # For standalone samples, copy FASTQ files directly
                echo "Copying FASTQ files" >> {log}
                if grep -q "paired" {params.proc_dir}/qc_paired_complete.flag 2>/dev/null; then
                    if [ -f $(dirname {params.proc_dir})/{wildcards.run_tag}/{wildcards.run_tag}.1.fastq.gz ]; then
                        cp $(dirname {params.proc_dir})/{wildcards.run_tag}/{wildcards.run_tag}.1.fastq.gz {params.results_sample_dir}/ 2>> {log}
                        cp $(dirname {params.proc_dir})/{wildcards.run_tag}/{wildcards.run_tag}.2.fastq.gz {params.results_sample_dir}/ 2>> {log}
                    fi
                else
                    if [ -f $(dirname {params.proc_dir})/{wildcards.run_tag}/{wildcards.run_tag}.fastq.gz ]; then
                        cp $(dirname {params.proc_dir})/{wildcards.run_tag}/{wildcards.run_tag}.fastq.gz {params.results_sample_dir}/ 2>> {log}
                    fi
                fi
            fi
        else
            echo "Skipping FASTQ file copy (disabled in config)" >> {log}
        fi
        
        # Copy benchmarks directory if configured
        if [ "{params.copy_benchmarks}" = "true" ]; then
            echo "Copying benchmarks directory" >> {log}
            mkdir -p {params.results_benchmark_dir}
            cp -R {params.benchmark_dir}/* {params.results_benchmark_dir}/ 2>> {log}
        else
            echo "Skipping benchmarks directory copy (disabled in config)" >> {log}
        fi
        
        # Copy logs directory if configured
        if [ "{params.copy_logs}" = "true" ]; then
            echo "Copying logs directory" >> {log}
            mkdir -p {params.results_logs_dir}
            cp -R {params.logs_dir}/* {params.results_logs_dir}/ 2>> {log}
        else
            echo "Skipping logs directory copy (disabled in config)" >> {log}
        fi
        
        # Copy the strand files if configured. The four tables get their names here. The summary waits
        # under its temporary name.
        if [ "{params.strand_check}" = "true" ]; then
            echo "Copying strand check directory" >> {log}
            for name in {params.strand_tables} strand_summary.tsv; do
                # An entry that a killed copy left at the temporary name is removed. With noclobber the
                # shell does not write through a link there.
                rm -f "{params.results_strand_dir}/$name.part" 2>> "{log}"
                strand_part="{params.results_strand_dir}/$name.part"
                temporary_files+=("$strand_part")
                set -o noclobber
                cat "{params.strand_dir}/$name" 2>> "{log}" > "$strand_part"
                set +o noclobber
                if [ "$name" != "strand_summary.tsv" ]; then
                    mv -f "$strand_part" "{params.results_strand_dir}/$name" 2>> "{log}"
                fi
            done
        fi

        # The tested copies get their names. The list of samples and the md5 file that records it come first, because
        # the start of the workflow needs both to tell which reads a CRAM file holds. The new list has the text of
        # the old one, so the two fit after a kill between the renames too. The list of an earlier version can name
        # the same samples in another order. After a kill between its two renames the next start stops and
        # keeps the old CRAM file. The report waits in the temporary folder.
        if [ "{params.write_cram}" = "true" ]; then
            # Another run can have finished the same results since the comparison above. Nothing comes between this
            # comparison and the first rename.
            compare_cram_samples "{params.stopped_copy_note}"
            names=(cram_samples.txt "$cram_name.md5" "$cram_name" "$cram_name.crai")
            if [ "{params.copy_bam}" = "true" ]; then names+=("$bam_name" "$bam_name.bai"); fi
            for name in "${{names[@]}}"; do
                mv -f "$temporary_folder/$name" "{params.results_sample_dir}/$name" 2>> "{log}"
            done
        fi

        # Create completion file BEFORE cleanup (so it exists even if cleanup fails)
        echo "Results copied successfully for {wildcards.run_tag}" > {output.complete}
        echo "Timestamp: $(date)" >> {output.complete}
        echo "----------------------------------------" >> {output.complete}
        
        # Add run tag info if applicable
        if [ "{wildcards.run_tag}" != "{params.original_samples}" ]; then
            echo "Run tag group containing samples: {params.original_samples}" >> {output.complete}
            echo "----------------------------------------" >> {output.complete}
        fi
        
        # Record how the reads were aligned and counted
        if [ -n "$bowtie2_record" ]; then
            echo "$bowtie2_record" >> {output.complete}
        fi
        echo "Strandedness used for counting (-s of featureCounts): {params.strandedness}" >> {output.complete}
        echo "----------------------------------------" >> {output.complete}

        echo "Copied:" >> {output.complete}
        echo "- QC results" >> {output.complete}
        echo "- Coverage tracks (bigWig)" >> {output.complete}
        echo "- Feature counts" >> {output.complete}
        echo "- RPKM values" >> {output.complete}
        echo "- Benchmark summary" >> {output.complete}

        if [ "{params.strand_check}" = "true" ]; then
            echo "- Strand check tables and summary" >> {output.complete}
        fi
        
        if [ "{params.copy_bam}" = "true" ]; then
            echo "- BAM file and index" >> {output.complete}
        fi

        if [ "{params.write_cram}" = "true" ]; then
            echo "- CRAM file, index, md5 sum and report of the CRAM checks" >> {output.complete}
            # The start of the workflow compares these sums with the two files.
            echo "- md5 sum of $cram_name.md5: $sum_of_md5_file" >> {output.complete}
            echo "- md5 sum of cram_check.tsv: $sum_of_report" >> {output.complete}
        fi
        
        if [ "{params.copy_fastq}" = "true" ]; then
            echo "- FASTQ files" >> {output.complete}
        fi
        
        if [ "{params.copy_benchmarks}" = "true" ]; then
            echo "- Benchmark files" >> {output.complete}
        fi
        
        if [ "{params.copy_logs}" = "true" ]; then
            echo "- Log files" >> {output.complete}
        fi
        
        # Publish the strand summary after everything else. When strand_summary.tsv exists in the
        # results, the other strand files, the main results and the completion file are there too.
        if [ "{params.strand_check}" = "true" ]; then
            mv -f "$strand_part" "{params.results_strand_dir}/strand_summary.tsv" 2>> "{log}"
        fi

        # Publish the report of the CRAM checks last. When cram_check.tsv exists in the results, the other
        # CRAM files, the main results and the completion file are there too.
        if [ "{params.write_cram}" = "true" ]; then
            mv -f "$temporary_folder/cram_check.tsv" "{params.results_sample_dir}/cram_check.tsv" 2>> "{log}"
            # The folder is empty now.
            rmdir "$temporary_folder" 2>> "{log}"
            temporary_folder=""
        fi

        # Another run can write the same results at the same time. So the files must have the md5 sums of the files that this
        # job copied, also after they got their names. Both arguments belong to one file: its name and its md5 sum.
        test_copied_file() {{
            local file="{params.results_sample_dir}/$1"
            local problem="$file is not the file that this run copied, or it is gone. Another run can have written the same results."
            local remedy="Let one run at a time write the results of {wildcards.run_tag}. Use a new results_dir, or, when no other run uses it, move the folder {params.results_sample_dir} aside, for example to {params.results_sample_dir}.previous,"
            if [ -f "$file" ] && [ -r "$file" ]; then
                if has_md5 "$file" "$2"; then return 0; fi
                if [ -n "$no_md5" ]; then
                    problem="The workflow cannot compute the md5 sum of $file." remedy="Check that the command md5sum works"
                fi
            fi
            echo "ERROR: The copy of {wildcards.run_tag} stopped after the results got their names. $problem No file of the processing folder was removed. $remedy and run the workflow again." | tee -a "{log}" >&2
            exit 1
        }}
        # The large files come first, because they take long to read. Another run gives its small files their names before its
        # CRAM file. So the test of the small files, which comes last, also finds a run that started to replace the
        # results in the meantime.
        test_large_copied_files() {{
            if [ "{params.copy_bam}" = "true" ]; then test_copied_file "$bam_name" "$bam_md5"; fi
            test_copied_file "$cram_name" "$sum_of_cram"
        }}
        test_small_copied_files() {{
            if [ "{params.copy_bam}" = "true" ]; then test_copied_file "$bam_name.bai" "$sum_of_bam_index"; fi
            test_copied_file "$cram_name.crai" "$sum_of_index"
            test_copied_file cram_check.tsv "$sum_of_report"
            test_copied_file "$cram_name.md5" "$sum_of_md5_file"
            test_copied_file cram_samples.txt "$sum_of_list"
            cram_copy_verified=true
            echo "The CRAM file and its index in the results have the md5 sums of the checked files" >> "{log}"
        }}

        # Clean up processing directories if configured (AFTER creating completion file)
        if [ "{params.cleanup_processing}" = "true" ]; then
            echo "----------------------------------------" >> {log}
            echo "Starting cleanup of processing directories..." >> {log}
            
            # Wait a moment to ensure all file operations are complete
            sleep 1

            # The commands below remove every BAM file of the run tag in the processing directory. With write_cram on
            # they run only after the CRAM file passed its checks and the results were tested here. The BAM file
            # can have changed since the tests at the start of the copy, so it is tested once more too.
            if [ "{params.write_cram}" = "true" ]; then
                test_large_copied_files
                if ! has_md5 "$bam_file" "$bam_md5"; then
                    if [ ! -f "$bam_file" ] || [ ! -r "$bam_file" ]; then
                        folders="{params.bam_remedy}"
                        problem="The workflow cannot read $bam_file." remedy="Check that the file exists and that you can read it. When it is gone, move ${{folders#Move }},"
                    elif [ -n "$no_md5" ]; then
                        problem="The workflow cannot compute the md5 sum of $bam_file." remedy="Check that the command md5sum works"
                    else
                        problem="$bam_file does not have the md5 sum of the BAM file that was checked." remedy="{params.bam_remedy}"
                    fi
                    echo "ERROR: The cleanup of {wildcards.run_tag} did not start. $problem No file of the processing folder was removed. $remedy and run the workflow again." | tee -a "{log}" >&2
                    exit 1
                fi
                test_small_copied_files
                # This is the last command before the first BAM file is removed.
                if [ "$cram_copy_verified" != "true" ]; then
                    echo "ERROR: The CRAM file of {wildcards.run_tag} was not verified. Nothing was removed." | tee -a "{log}" >&2
                    exit 1
                fi
            fi

            # Clean up individual sample directories
            for sample_dir in {params.sample_dirs_to_cleanup}; do
                if [ -d "$sample_dir" ]; then
                    echo "Removing sample directory: $sample_dir" >> {log}
                    
                    # First remove all contents recursively
                    rm -rf "$sample_dir"/* 2>> {log}
                    rm -rf "$sample_dir"/.[!.]* 2>> {log}  # Remove hidden files/dirs
                    
                    # Then remove the directory itself
                    rmdir "$sample_dir" 2>> {log}
                    
                    # Force removal if rmdir failed
                    if [ -d "$sample_dir" ]; then
                        echo "Directory still exists, forcing removal..." >> {log}
                        rm -rf "$sample_dir" 2>> {log}
                    fi
                    
                    if [ ! -d "$sample_dir" ]; then
                        echo "Successfully removed: $sample_dir" >> {log}
                    else
                        echo "WARNING: Failed to completely remove: $sample_dir" >> {log}
                        ls -la "$sample_dir" 2>> {log} || echo "Cannot list directory contents" >> {log}
                    fi
                else
                    echo "Sample directory does not exist: $sample_dir" >> {log}
                fi
            done
            
            # Clean up merged directory for this run tag
            if [ -d "{params.merged_dir_to_cleanup}" ]; then
                echo "Removing merged directory: {params.merged_dir_to_cleanup}" >> {log}
                
                # Remove contents first
                rm -rf "{params.merged_dir_to_cleanup}"/* 2>> {log}
                rm -rf "{params.merged_dir_to_cleanup}"/.[!.]* 2>> {log}
                
                # Then remove the directory
                rmdir "{params.merged_dir_to_cleanup}" 2>> {log}
                
                # Force removal if needed
                if [ -d "{params.merged_dir_to_cleanup}" ]; then
                    echo "Directory still exists, forcing removal..." >> {log}
                    rm -rf "{params.merged_dir_to_cleanup}" 2>> {log}
                fi
                
                if [ ! -d "{params.merged_dir_to_cleanup}" ]; then
                    echo "Successfully removed: {params.merged_dir_to_cleanup}" >> {log}
                else
                    echo "WARNING: Failed to completely remove: {params.merged_dir_to_cleanup}" >> {log}
                    ls -la "{params.merged_dir_to_cleanup}" 2>> {log} || echo "Cannot list directory contents" >> {log}
                fi
            else
                echo "Merged directory does not exist: {params.merged_dir_to_cleanup}" >> {log}
            fi
            
            # Clean up run tag directory
            if [ -d "{params.run_tag_dir_to_cleanup}" ]; then
                echo "Removing run tag directory: {params.run_tag_dir_to_cleanup}" >> {log}
                
                # Remove contents first
                rm -rf "{params.run_tag_dir_to_cleanup}"/* 2>> {log}
                rm -rf "{params.run_tag_dir_to_cleanup}"/.[!.]* 2>> {log}
                
                # Then remove the directory
                rmdir "{params.run_tag_dir_to_cleanup}" 2>> {log}
                
                # Force removal if needed
                if [ -d "{params.run_tag_dir_to_cleanup}" ]; then
                    echo "Directory still exists, forcing removal..." >> {log}
                    rm -rf "{params.run_tag_dir_to_cleanup}" 2>> {log}
                fi
                
                # Also try to remove the parent merged directory if it's empty
                merged_parent=$(dirname "{params.merged_dir_to_cleanup}")
                if [ -d "$merged_parent" ] && [ -z "$(ls -A "$merged_parent" 2>/dev/null)" ]; then
                    echo "Removing empty merged parent directory: $merged_parent" >> {log}
                    rmdir "$merged_parent" 2>> {log}
                fi
                
                if [ ! -d "{params.run_tag_dir_to_cleanup}" ]; then
                    echo "Successfully removed: {params.run_tag_dir_to_cleanup}" >> {log}
                else
                    echo "WARNING: Failed to completely remove: {params.run_tag_dir_to_cleanup}" >> {log}
                    ls -la "{params.run_tag_dir_to_cleanup}" 2>> {log} || echo "Cannot list directory contents" >> {log}
                fi
            else
                echo "Run tag directory does not exist: {params.run_tag_dir_to_cleanup}" >> {log}
            fi
            
            # Final verification and reporting
            echo "Cleanup verification:" >> {log}
            remaining_dirs=""
            for sample_dir in {params.sample_dirs_to_cleanup}; do
                if [ -d "$sample_dir" ]; then
                    remaining_dirs="$remaining_dirs $sample_dir"
                fi
            done
            if [ -d "{params.merged_dir_to_cleanup}" ]; then
                remaining_dirs="$remaining_dirs {params.merged_dir_to_cleanup}"
            fi
            if [ -d "{params.run_tag_dir_to_cleanup}" ]; then
                remaining_dirs="$remaining_dirs {params.run_tag_dir_to_cleanup}"
            fi
            
            if [ -z "$remaining_dirs" ]; then
                echo "All directories successfully removed" >> {log}
            else
                echo "WARNING: Some directories could not be removed:$remaining_dirs" >> {log}
            fi
            
            echo "Cleanup completed for {wildcards.run_tag}" >> {log}
            echo "----------------------------------------" >> {log}
            
            # Add cleanup info to completion file
            echo "----------------------------------------" >> {output.complete}
            echo "CLEANUP PERFORMED:" >> {output.complete}
            echo "Removed processing directories:" >> {output.complete}
            for sample_dir in {params.sample_dirs_to_cleanup}; do
                echo "- $sample_dir" >> {output.complete}
            done
            echo "- {params.merged_dir_to_cleanup}" >> {output.complete}
            echo "- {params.run_tag_dir_to_cleanup}" >> {output.complete}
        else
            if [ "{params.write_cram}" = "true" ]; then
                test_large_copied_files
                test_small_copied_files
            fi
            echo "Cleanup is disabled, preserving processing directories" >> {log}
        fi
        
        echo "Results copying and cleanup completed successfully" >> {log}
        """
        
# Rule to mark completion of copying results for all samples
rule copy_results_all:
    input:
        # As an input, the annotation is converted again when an earlier cleanup removed it.
        gtf = get_annotation_gtf,
        sample_copies = expand(get_results_path("{run_tag}/copy_complete.txt"), run_tag=EFFECTIVE_SAMPLES_TO_PROCESS),
        # The project marker records the strand check, so it needs the strand summary of each run tag
        strand_summaries = get_strand_summary_results(EFFECTIVE_SAMPLES_TO_PROCESS),
        # The project marker says that CRAM files were written, so it needs the CRAM report of each run tag
        cram_reports = get_cram_report_results(EFFECTIVE_SAMPLES_TO_PROCESS)
    output:
        project_complete = get_results_path("copy_complete_all.txt")
    params:
        num_samples = len(SAMPLES),
        num_run_tags = len(EFFECTIVE_SAMPLES_TO_PROCESS),
        copy_fastq = config.get("copy_fastq", False),
        copy_bam = config.get("copy_bam", False),
        strandedness = config["strandedness"],
        bowtie2_options = config["bowtie2_options"],
        strand_check = config["strand_check"],
        write_cram = str(config["write_cram"]).lower(),
        cleanup_processing = str(config.get("cleanup_processing", False)).lower(),
        reference_dir = get_processing_path("reference"),
        results_root = get_results_path()
    log:
        get_results_path("logs/copy_results_all.log")
    shell:
        """
        # Create log directory
        mkdir -p $(dirname {log})
        
        
        # Create completion file
        echo "All results have been copied to the results directory" > {output.project_complete}
        echo "Timestamp: $(date)" >> {output.project_complete}
        echo "Number of samples processed: {params.num_samples}" >> {output.project_complete}
        echo "Number of run tags/groups: {params.num_run_tags}" >> {output.project_complete}
        echo "Configuration used:" >> {output.project_complete}
        echo "- Copy FASTQ files: {params.copy_fastq}" >> {output.project_complete}
        echo "- Copy BAM files: {params.copy_bam}" >> {output.project_complete}
        echo "- Cleanup processing: {params.cleanup_processing}" >> {output.project_complete}
        echo "- Bowtie2 options: {params.bowtie2_options}" >> {output.project_complete}
        echo "- Strandedness (-s of featureCounts): {params.strandedness}" >> {output.project_complete}
        echo "- Strand check: {params.strand_check}" >> {output.project_complete}
        # The line is written only when a CRAM was written, so the file stays as it was
        # for runs without write_cram.
        if [ "{params.write_cram}" = "true" ]; then
            echo "- Write CRAM files: True" >> {output.project_complete}
        fi
        
        # Write to log
        echo "Completed copying all results" > {log}
        echo "Timestamp: $(date)" >> {log}
        echo "All individual copy operations completed successfully" >> {log}

        # Copy GTF file used for quantification to results root
        echo "Copying GTF file used for quantification" >> {log}
        # The copy of an earlier run is write-protected when the annotation is, so -f replaces it.
        cp -f {input.gtf} {params.results_root}/ 2>> {log}

        # Remove reference directory if cleanup is enabled
        if [ "{params.cleanup_processing}" = "true" ]; then
            if [ -d "{params.reference_dir}" ]; then
                echo "Removing reference directory: {params.reference_dir}" >> {log}

                # Remove contents first
                rm -rf "{params.reference_dir}"/* 2>> {log}
                rm -rf "{params.reference_dir}"/.[!.]* 2>> {log}

                # Then remove the directory itself
                rmdir "{params.reference_dir}" 2>> {log}

                # Force removal if needed
                if [ -d "{params.reference_dir}" ]; then
                    echo "Directory still exists, forcing removal..." >> {log}
                    rm -rf "{params.reference_dir}" 2>> {log}
                fi

                if [ ! -d "{params.reference_dir}" ]; then
                    echo "Successfully removed: {params.reference_dir}" >> {log}
                else
                    echo "WARNING: Failed to completely remove: {params.reference_dir}" >> {log}
                    ls -la "{params.reference_dir}" 2>> {log} || echo "Cannot list directory contents" >> {log}
                fi
            else
                echo "Reference directory does not exist: {params.reference_dir}" >> {log}
            fi
        fi
        """
