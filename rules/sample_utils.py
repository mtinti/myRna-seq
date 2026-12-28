"""
Utility functions for sample handling in the RNA-seq pipeline.
"""
import filecmp
import gzip
import os
import pandas as pd
import shlex
import shutil
import stat

from bowtie2_options import find_kept_alignments_of_other_options, find_results_of_other_options, get_folders_to_move, get_names
from count_annotation import AnnotationCheck, AnnotationNotRead, is_gff, read_annotation_genes, read_gtf_genes
from count_strandedness import (
    MISSING, UNCLEAR, describe_count_table, find_count_table_problems, get_main_count_tables, read_count_mapping_quality, read_main_count_tables,
    read_table_options,
)
from cram_results import (
    NO_SUM, SAMPLES_FILE, find_finished_cram_problems, find_results_cram_problem, find_samples_with_other_reads, get_cram_names, parse_samples, read_cram_samples,
)

def ensure_directories_exist(config):
    """Create the necessary directory structure for the pipeline"""
    # Processing directory
    os.makedirs(config['processing_dir'], exist_ok=True)
    
    # Results directory
    os.makedirs(config['results_dir'], exist_ok=True)
    
    # Reference directory in processing folder
    os.makedirs(os.path.join(config['processing_dir'], 'reference'), exist_ok=True)
    
    print(f"Created directory structure at {config['processing_dir']} and {config['results_dir']}")

class AnnotationNotCopied(Exception):
    """The annotation could not be copied to the processing folder"""

def replace_copy(source, target):
    """Copy a file with its time over an older copy, also when that copy is write-protected"""
    part = f"{target}.part"
    # A stopped copy can leave this file, write-protected as its source.
    if os.path.lexists(part):
        os.remove(part)
    shutil.copy2(source, part)
    os.replace(part, target)

def get_staged_annotation(config):
    """Return the paths in the processing folder of the copied annotation and of the GTF file that the rules read.

    Both are the same file for a GTF annotation. The converted copy of a GFF file lies in a folder with the name of
    the GFF file. So neither a supplied GTF file nor another GFF file can have the path of the converted copy.
    """
    folder = os.path.join(config["processing_dir"], "reference")
    name = os.path.basename(config["gtf_file"])
    source = os.path.join(folder, name)
    if not is_gff(name):
        return source, source
    stem = os.path.splitext(name)[0]
    if stem.endswith(".gff"):
        stem = os.path.splitext(stem)[0]
    return source, os.path.join(folder, "converted", name, f"{stem}.gtf")

def get_annotation_flag(gtf_path):
    """Return the path of the file that the rule prepare_annotation writes after its last check of the GTF file"""
    return os.path.join(os.path.dirname(gtf_path), ".annotation_validated")

def find_usable_conversion(config):
    """Return the converted copy of the GFF file in the settings, or None when nothing proves that it belongs to that file.

    The copied GFF file gets the current time whenever its content changes. So a conversion that is not older than
    the copy was made from it.
    """
    source, converted = get_staged_annotation(config)
    try:
        if not filecmp.cmp(os.path.expanduser(config["gtf_file"]), source, shallow=False):
            return None
        oldest = min(os.path.getmtime(path) for path in (converted, get_annotation_flag(converted)))
        return converted if oldest >= os.path.getmtime(source) else None
    except OSError:
        return None

def stage_annotation(config, make_again=False):
    """Copy the annotation in the settings to the processing folder when the folder does not hold the same content.

    A replaced copy gets the current time, whatever the file times are. Snakemake then makes everything again that was
    made from the annotation. make_again does this for the same content too. The first copy keeps the time of its source.
    """
    source, target = config["gtf_file"], config["processing_annotation_source"]
    try:
        is_new = not os.path.exists(target)
        if is_new or make_again or not filecmp.cmp(source, target, shallow=False):
            print(f"Copying annotation file from {source} to {target}")
            replace_copy(source, target)
            if not is_new:
                os.utime(target)
    except OSError as error:
        raise AnnotationNotCopied(
            f"ERROR: Cannot copy the annotation {source} to {target}: {error.strerror or error}. The workflow stopped before the first job. "
            f"Check that you can read the annotation and write to {os.path.dirname(target)}, and that the disk has free space. "
            "Then run the workflow again."
        ) from error

def copy_reference_files(config):
    """Copy reference FASTA and GTF files to the processing directory."""
    src_fasta = os.path.expanduser(config["reference_fasta"])
    src_gtf_file = os.path.expanduser(config["gtf_file"])

    # Persist expanded paths back into config so downstream rules use the resolved locations
    config["reference_fasta"] = src_fasta
    config["gtf_file"] = src_gtf_file

    target_dir = os.path.join(config["processing_dir"], "reference")

    fasta_basename = os.path.basename(src_fasta)
    fasta_stem, _ = os.path.splitext(fasta_basename)
    if fasta_stem.endswith((".fa", ".fasta", ".fna")):
        fasta_stem = os.path.splitext(fasta_stem)[0]
    target_fasta = os.path.join(target_dir, fasta_basename)
    target_genome_base = os.path.join(target_dir, fasta_stem)

    target_annotation_source, target_gtf_file = get_staged_annotation(config)

    config["processing_reference_fasta"] = target_fasta
    config["processing_genome_index"] = target_genome_base
    config["processing_annotation_source"] = target_annotation_source
    config["processing_gtf_file"] = target_gtf_file

    # Copy FASTA if it doesn't exist or if source is newer
    needs_fasta_copy = False
    if not os.path.exists(target_fasta):
        needs_fasta_copy = True
    elif os.path.getmtime(src_fasta) > os.path.getmtime(target_fasta):
        needs_fasta_copy = True
        print(f"Source FASTA is newer than cached copy, updating...")

    if needs_fasta_copy:
        print(f"Copying FASTA file from {src_fasta} to {target_fasta}")
        try:
            shutil.copy2(src_fasta, target_fasta)
        except Exception as e:
            print(f"Warning: Failed to copy FASTA file {src_fasta}: {e}")

    stage_annotation(config)

def create_sample_directories(config, sample_name):
    """Create the necessary directory structure for a specific sample"""
    if not sample_name or not isinstance(sample_name, str):
        print(f"Warning: Invalid sample name: {sample_name}, skipping directory creation")
        return
        
    base_dir = os.path.join(config['processing_dir'], sample_name)
    
    # Main directories
    os.makedirs(base_dir, exist_ok=True)
    
    # QC directory
    qc_path = os.path.join(base_dir, 'qc')
    os.makedirs(qc_path, exist_ok=True)
    
    # Logs directory
    logs_dir = os.path.join(base_dir, "logs")
    os.makedirs(logs_dir, exist_ok=True)
    
    # Benchmarks directory
    benchmark_dir = os.path.join(base_dir, "benchmarks")
    os.makedirs(benchmark_dir, exist_ok=True)

def create_run_tag_directories(config, run_tag):
    """Create the necessary directory structure for a run tag"""
    if not run_tag or not isinstance(run_tag, str):
        print(f"Warning: Invalid run tag: {run_tag}, skipping directory creation")
        return
        
    # Create merged directory for BAM merging
    merged_dir = os.path.join(config['processing_dir'], 'merged', run_tag)
    os.makedirs(merged_dir, exist_ok=True)
    os.makedirs(os.path.join(merged_dir, 'logs'), exist_ok=True)
    os.makedirs(os.path.join(merged_dir, 'benchmarks'), exist_ok=True)
    
    # Create main directory for downstream processing
    base_dir = os.path.join(config['processing_dir'], run_tag)
    os.makedirs(base_dir, exist_ok=True)
    
    # QC directory
    qc_path = os.path.join(base_dir, 'qc')
    os.makedirs(qc_path, exist_ok=True)
    os.makedirs(os.path.join(qc_path, 'markduplicates'), exist_ok=True)
    
    # Logs directory
    logs_dir = os.path.join(base_dir, "logs")
    os.makedirs(logs_dir, exist_ok=True)
    
    # Benchmarks directory
    benchmark_dir = os.path.join(base_dir, "benchmarks")
    os.makedirs(benchmark_dir, exist_ok=True)

def get_selected_samples(config):
    """Return the sample names in selected_samples as a list. An empty list means all samples.

    A config file gives a list. The command line can also give one text with commas.
    """
    selected = config.get('selected_samples')
    if not selected:
        return []
    if isinstance(selected, str):
        return [name.strip() for name in selected.split(',')]
    if isinstance(selected, (list, tuple, set)):
        return list(selected)
    return [selected]

def get_group_name(sample, run_tag):
    """Return the name under which a sample is merged: its run tag, or its own name without one"""
    if pd.isna(run_tag) or run_tag == '':
        return sample
    return run_tag

def find_partial_groups(config, run_tag_samples):
    """Return the merged groups that selected_samples holds in part.

    run_tag_samples are the groups that load_samples made from the selected samples. The
    result maps each run tag to two lists: the selected members and the members left out.
    """
    if not run_tag_samples or not get_selected_samples(config):
        return {}
    sheet = pd.read_csv(config['samples_csv'])
    if 'run_tag' not in sheet.columns:
        return {}
    left_out = {}
    for sample, run_tag in zip(sheet['sample_name'], sheet['run_tag']):
        group = get_group_name(sample, run_tag)
        if group in run_tag_samples and sample not in run_tag_samples[group]:
            left_out.setdefault(group, []).append(sample)
    return {group: (run_tag_samples[group], samples) for group, samples in left_out.items()}

def describe_partial_groups(partial_groups):
    """Return the message for the merged groups that selected_samples holds in part"""
    lines = [
        f"ERROR: Cannot process part of the merged group {group}. selected_samples holds "
        f"{join_names(selected)}, but not {join_names(left_out)}."
        for group, (selected, left_out) in partial_groups.items()
    ]
    lines.append("The workflow merges all members of a group into one result.")
    lines.append("Add the missing members to selected_samples, or take all members of the group out of it.")
    return "\n".join(lines)

def join_names(names):
    """Return sample names as text, separated by commas"""
    return ", ".join(str(name) for name in names)

def load_samples(config):
    """Load sample information from CSV file and organize run tags"""
    try:
        print(f"Loading samples from {config['samples_csv']}")
        
        if not os.path.exists(config['samples_csv']):
            error_msg = f"Sample file {config['samples_csv']} not found!"
            print(f"Error: {error_msg}")
            raise FileNotFoundError(error_msg)
        
        samples_df = pd.read_csv(config['samples_csv'])
        
        print(f"Columns in sample file: {', '.join(samples_df.columns)}")
        
        # Validate required columns
        required_columns = ['sample_name', 'read_type', 'source_type', 'file_path_1']
        missing_columns = [col for col in required_columns if col not in samples_df.columns]
        
        if missing_columns:
            error_msg = f"Missing required columns in sample CSV: {', '.join(missing_columns)}"
            print(f"\033[91mError: {error_msg}\033[0m")
            raise ValueError(error_msg)
        
        if samples_df['sample_name'].duplicated().any():
            duplicates = samples_df['sample_name'][samples_df['sample_name'].duplicated()].unique().tolist()
            error_msg = f"Duplicate sample names found in CSV: {', '.join(duplicates)}"
            print(f"\033[91mError: {error_msg}\033[0m")
            raise ValueError(error_msg)        
        
        # Validate read_type values
        valid_read_types = ['single', 'paired', 'nanopore']
        invalid_read_types = samples_df[~samples_df['read_type'].isin(valid_read_types)]['read_type'].unique()
        
        if len(invalid_read_types) > 0:
            print(f"Error: Invalid read_type values: {', '.join(map(str, invalid_read_types))}. Must be one of: {', '.join(valid_read_types)}")
            raise ValueError(f"Invalid read_type values: {', '.join(map(str, invalid_read_types))}. Must be one of: {', '.join(valid_read_types)}")
        
        # Validate source_type values
        valid_source_types = ['local', 'ftp', 'sra_paired']
        invalid_source_types = samples_df[~samples_df['source_type'].isin(valid_source_types)]['source_type'].unique()
        
        if len(invalid_source_types) > 0:
            print(f"Error: Invalid source_type values: {', '.join(map(str, invalid_source_types))}. Must be one of: {', '.join(valid_source_types)}")
            raise ValueError(f"Invalid source_type values: {', '.join(map(str, invalid_source_types))}. Must be one of: {', '.join(valid_source_types)}")
        
        # Validate file paths based on read type and source type
        for idx, row in samples_df.iterrows():
            if row['read_type'] == 'paired':
                if row['source_type'] == 'sra_paired':
                    if pd.isna(row.get('file_path_1', None)):
                        print(f"Error: Missing SRA accession for sample {row['sample_name']}")
                        raise ValueError(f"Missing SRA accession for sample {row['sample_name']}")
                else:
                    if pd.isna(row.get('file_path_1', None)) or pd.isna(row.get('file_path_2', None)):
                        print(f"Error: Missing file_path_1 or file_path_2 for paired-end sample {row['sample_name']}")
                        raise ValueError(f"Missing file_path_1 or file_path_2 for paired-end sample {row['sample_name']}")
            else:  # single-end or nanopore
                if pd.isna(row.get('file_path_1', None)):
                    print(f"Error: Missing file_path_1 for {row['read_type']} sample {row['sample_name']}")
                    raise ValueError(f"Missing file_path_1 for {row['read_type']} sample {row['sample_name']}")
        
        # Filter samples if specified
        selected = get_selected_samples(config)
        if selected:
            samples_df = samples_df[samples_df['sample_name'].isin(selected)]
            
            if samples_df.empty:
                print("Error: No samples match the selected_samples filter")
                raise ValueError("No samples match the selected_samples filter")
        
        # Process run tag information if available
        run_tag_samples = {}
        run_tags = []
        effective_samples = []
        
        # Set sample_name as index for easier lookup
        samples_df.set_index('sample_name', inplace=True)
        
        # Check if run_tag column exists
        has_run_tags = 'run_tag' in samples_df.columns
        
        if has_run_tags:
            print("Run tag column found, organizing samples by run tag...")
            
            # Group samples by run tag
            for sample, row in samples_df.iterrows():
                # If run tag is empty or NaN, use sample name as run tag
                run_tag = get_group_name(sample, row.get('run_tag', ''))
                
                # Add run tag to effective samples if not already there
                if run_tag not in effective_samples:
                    effective_samples.append(run_tag)
                    
                # Add run tag to list of run tags if it's different from the sample name
                if run_tag != sample and run_tag not in run_tags:
                    run_tags.append(run_tag)
                
                # Add sample to the run tag group
                if run_tag not in run_tag_samples:
                    run_tag_samples[run_tag] = []
                run_tag_samples[run_tag].append(sample)
            
            # Validate that all samples in a run tag group have the same read type
            for run_tag, samples in run_tag_samples.items():
                if len(samples) > 1:
                    read_types = set(samples_df.loc[samples, 'read_type'])
                    if len(read_types) > 1:
                        print(f"Error: Run tag '{run_tag}' contains samples with different read types: {read_types}")
                        raise ValueError(f"Run tag '{run_tag}' contains samples with different read types: {read_types}")
            
            # Report run tag information
            for run_tag in run_tags:
                print(f"  Run tag: {run_tag} - Contains {len(run_tag_samples[run_tag])} samples: {', '.join(run_tag_samples[run_tag])}")
        else:
            # If no run tag column, each sample is its own effective sample
            effective_samples = list(samples_df.index)
            for sample in effective_samples:
                run_tag_samples[sample] = [sample]
        
        # Print summary of loaded samples
        print(f"Loaded {len(samples_df)} samples:")
        for sample, row in samples_df.iterrows():
            sample_type = row['read_type']
            source_type = row['source_type']
            print(f"  {sample}: {sample_type}, {source_type} source")
        
        return samples_df, run_tag_samples, run_tags, effective_samples
    
    except Exception as e:
        print(f"Error loading samples: {str(e)}")
        # Create empty DataFrame for graceful failure
        print("Creating empty DataFrame as fallback")
        return pd.DataFrame(columns=['read_type', 'source_type', 'file_path_1', 'file_path_2']).set_index(pd.Index([])), {}, [], []

def validate_strand_settings(config):
    """Check the strandedness and strand_check settings and store them as an int and a bool.

    A missing key takes its default: strandedness 0 (unstranded) and strand_check False.
    """
    strandedness = config.get("strandedness", 0)
    # bool is a subclass of int in Python, so True would pass as 1 without this test.
    if isinstance(strandedness, bool):
        valid = False
    elif isinstance(strandedness, int):
        valid = strandedness in (0, 1, 2)
    elif isinstance(strandedness, str):
        valid = strandedness.strip() in ("0", "1", "2")
    else:
        valid = False
    if not valid:
        raise ValueError(
            f"ERROR: Cannot count reads with strandedness set to {strandedness!r}. "
            "The workflow passes this value to the -s option of featureCounts. "
            "Set strandedness to 0 (unstranded), 1 (the read, or the first read of a pair, "
            "is on the strand of the transcript) or 2 (it is on the opposite strand, as in "
            "dUTP libraries)."
        )
    config["strandedness"] = int(strandedness)

    strand_check = config.get("strand_check", False)
    if isinstance(strand_check, str) and strand_check.strip().lower() in ("true", "false"):
        strand_check = strand_check.strip().lower() == "true"
    if not isinstance(strand_check, bool):
        raise ValueError(
            f"ERROR: Cannot read strand_check set to {strand_check!r}. "
            "Set strand_check to true (also count with -s 1 and with -s 2 and write a "
            "strand summary) or to false."
        )
    config["strand_check"] = strand_check


def validate_cram_settings(config):
    """Check the write_cram setting and store it as a bool.

    A missing key takes its default, False. write_cram is refused together with
    remove_duplicates: a BAM without its duplicates does not hold every read, so its CRAM
    could not stand in for the reads.
    """
    write_cram = config.get("write_cram", False)
    if isinstance(write_cram, str) and write_cram.strip().lower() in ("true", "false"):
        write_cram = write_cram.strip().lower() == "true"
    if not isinstance(write_cram, bool):
        raise ValueError(
            f"ERROR: Cannot read write_cram set to {write_cram!r}. "
            "Set write_cram to true (write a CRAM file of each sample after duplicate "
            "marking and check it against the BAM file and the reads) or to false."
        )
    config["write_cram"] = write_cram

    # The rule mark_duplicates reads remove_duplicates in the same way.
    remove_duplicates = str(config.get("remove_duplicates", False)).lower() == "true"
    if write_cram and remove_duplicates:
        raise ValueError(
            "ERROR: Cannot write CRAM files with remove_duplicates set to true. "
            "The BAM file then lacks the removed reads, so the CRAM file could not hold "
            "every read that was aligned. Set remove_duplicates to false, or set "
            "write_cram to false."
        )


def validate_reference_inputs(config):
    """Validate that the reference FASTA and annotation files exist."""
    fasta_path = os.path.expanduser(config["reference_fasta"])
    config["reference_fasta"] = fasta_path
    if not fasta_path.lower().endswith(".fa"):
        raise ValueError(
            "ERROR: Reference FASTA must have a .fa extension. "
            f"Received: {config['reference_fasta']}"
        )
    if not os.path.exists(fasta_path):
        raise FileNotFoundError(
            "ERROR: Reference FASTA not found at "
            f"{fasta_path}\n"
            "Please set reference_fasta to an existing .fa file (or provide genome_index without the .fa extension)."
        )

    if os.path.getsize(fasta_path) == 0:
        raise FileNotFoundError(
            "ERROR: Reference FASTA is empty at "
            f"{fasta_path}\n"
            "Please provide a FASTA file with sequence data."
        )

    gtf_path = os.path.expanduser(config["gtf_file"])
    config["gtf_file"] = gtf_path
    if not os.path.exists(gtf_path):
        raise FileNotFoundError(
            "ERROR: GTF annotation not found at "
            f"{gtf_path}\n"
            "Please check that the gtf_file path in config.yaml is correct."
        )

    print(f"Found reference FASTA at {fasta_path} and GTF at {gtf_path}")


def validate_feature_attribute(gtf_path, feature_type, attribute_key):
    """Ensure the requested feature and attribute exist in a GTF/GFF3 file."""

    if not feature_type or not attribute_key:
        raise ValueError(
            "ERROR: feature_type and attribute_type must be set in the config to validate the annotation."
        )

    found_feature = False
    found_attribute = False
    open_func = gzip.open if gtf_path.endswith(".gz") else open

    with open_func(gtf_path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != feature_type:
                continue

            found_feature = True
            attributes = parts[8]

            for field in attributes.split(";"):
                field = field.strip()
                if not field:
                    continue

                if " " in field:
                    key, _ = field.split(" ", 1)
                elif "=" in field:
                    key, _ = field.split("=", 1)
                else:
                    continue

                if key == attribute_key:
                    found_attribute = True
                    break

            if found_attribute:
                break

    if not found_feature:
        raise ValueError(f"ERROR: Feature type '{feature_type}' not found in {gtf_path}.")

    if not found_attribute:
        raise ValueError(
            f"ERROR: Attribute '{attribute_key}' not found for feature type '{feature_type}' in {gtf_path}."
        )

def describe_unknown_run_tag(config, run_tag):
    """Return the message for a target name whose run tag has no selected samples.

    The workflow does not know the samples of such a run tag, so it cannot check its kept files.
    """
    message = f"ERROR: Cannot copy the results of {run_tag}. "
    if config.get("selected_samples"):
        return message + (
            f"None of the selected samples belongs to it. Add all samples of {run_tag} to selected_samples, "
            "or leave the target name out."
        )
    return message + (
        "No sample or merged group of the sample sheet has results with this name. The results of a merged "
        "group have the name of its run tag. Correct the target name, or leave it out."
    )

def get_count_table_kind(run_tag, samples_df, run_tag_samples):
    """Return 'paired' or 'single', as the count tables of a run tag are named.

    A target name can hold a run tag whose samples are not selected. The rules take such a run
    tag as paired (get_read_type in common.smk), so this function does the same.
    """
    first_member = run_tag_samples.get(run_tag, [run_tag])[0]
    if first_member not in samples_df.index:
        return "paired"
    return "paired" if samples_df.loc[first_member, 'read_type'] == 'paired' else "single"

def read_merged_samples(flag_path):
    """Return the set of samples that the rule merge_bams recorded, or None without a readable record"""
    try:
        with open(flag_path, encoding="utf-8", errors="replace") as handle:
            lines = [line.rstrip("\n") for line in handle if line.startswith("Merged samples: ")]
    except OSError:
        return None
    names = lines[0].split(": ", 1)[1] if len(lines) == 1 else ""
    if not names.strip():
        return None
    return set(names.split(", "))

def find_kept_merges_of_other_samples(config, run_tags, run_tag_samples):
    """Return the run tags whose kept alignments or counts come from other samples than the sheet lists.

    The result maps each run tag to the set of samples that the kept merge holds, or to None
    when no record says which samples it holds. A run tag without kept files is left out.
    """
    found = {}
    for run_tag in run_tags:
        merged_folder = os.path.join(config['processing_dir'], 'merged', str(run_tag))
        group_folder = os.path.join(config['processing_dir'], str(run_tag))
        try:
            group_files = os.listdir(group_folder)
        except OSError:
            group_files = []
        has_group_files = any(
            name == f"{run_tag}.picard.bam" or name.startswith(f"{run_tag}_counts_") for name in group_files
        )
        recorded = read_merged_samples(os.path.join(merged_folder, "merge_complete.flag"))
        # The names are compared as merge_bams writes them, so that a comma in a name does no harm.
        expected = set(", ".join(str(sample) for sample in run_tag_samples[run_tag]).split(", "))
        if recorded == expected:
            continue
        # Without its flag the merge runs again, so a merged BAM file alone is not a problem.
        has_merge = recorded is not None or os.path.exists(os.path.join(merged_folder, "merge_complete.flag"))
        if has_group_files or has_merge:
            found[run_tag] = recorded
    return found

def describe_kept_merges(config, kept_merges, run_tag_samples):
    """Return the message for kept alignments or counts of other samples than the sheet lists"""
    lines = ["ERROR: Cannot reuse the merged alignments of these run tags:"]
    folders = []
    for run_tag, recorded in kept_merges.items():
        if recorded is None:
            held = "The processing folder does not say which samples were merged."
        else:
            held = f"The processing folder holds a merge of {join_names(sorted(recorded))}."
        lines.append(f"  {run_tag}: {held} The sample sheet lists {join_names(run_tag_samples[run_tag])}.")
        for folder in (os.path.join(config['processing_dir'], 'merged', str(run_tag)),
                       os.path.join(config['processing_dir'], str(run_tag))):
            if os.path.exists(folder):
                folders.append(f"  {folder}")
    lines.append("Move these folders aside and run the workflow again:")
    lines.extend(folders)
    lines.append("The workflow then merges all listed samples again and repeats the steps after the merge.")
    # The files of a sample are in a folder with its name. That folder is also the one of the run
    # tag when a sample has no run tag, or when a group has the name of a member.
    from_the_reads = [str(run_tag) for run_tag in kept_merges if run_tag in run_tag_samples[run_tag]
                      and os.path.exists(os.path.join(config['processing_dir'], str(run_tag)))]
    if from_the_reads:
        lines.append(
            "The folder of a sample also holds its reads and its alignment. The workflow starts from the "
            f"reads for: {join_names(from_the_reads)}."
        )
    return "\n".join(lines)

def find_kept_counts_of_another_strandedness(config, run_tags, samples_df, run_tag_samples):
    """Return the run tags whose kept count tables were not made with the requested strandedness.

    The result maps each run tag to one sentence for each table that does not fit.
    """
    found = {}
    for run_tag in run_tags:
        problems = find_count_table_problems(
            os.path.join(config['processing_dir'], str(run_tag)), run_tag,
            get_count_table_kind(run_tag, samples_df, run_tag_samples),
            config["strandedness"], missing_is_a_problem=False,
        )
        if problems:
            found[run_tag] = problems
    return found

def describe_kept_counts(config, kept_counts, asked_for=None):
    """Return the message for kept count tables that were not made with the requested setting.

    asked_for names the setting with its value. Without it the setting is the strandedness.
    """
    lines = [f"ERROR: Cannot reuse the counts of these run tags: {join_names(kept_counts)}."]
    lines.append(f"This run asks for {asked_for or 'strandedness ' + str(config['strandedness'])}.")
    for problems in kept_counts.values():
        lines.extend(f"  {problem}" for problem in problems)
    lines.append("Move these folders aside and run the workflow again:")
    lines.extend(f"  {os.path.join(config['processing_dir'], str(run_tag))}" for run_tag in kept_counts)
    lines.append(
        "The workflow then counts again. It also repeats the other steps after the merge, such as "
        "duplicate marking, QC and coverage. When the merged alignments are gone too, it starts from the reads."
    )
    return "\n".join(lines)

def find_finished_counts_of_another_strandedness(config, run_tags, samples_df, run_tag_samples):
    """Return the run tags whose count tables in the results were not made with the requested strandedness.

    run_tags are the run tags whose results this run would replace. The result maps each run tag to {path: strandedness or UNCLEAR} of all its main count tables,
    also of one that fits, because two tables that disagree are a problem together.
    """
    found = {}
    for run_tag in run_tags:
        tables = read_main_count_tables(
            os.path.join(config['results_dir'], str(run_tag)), run_tag,
            get_count_table_kind(run_tag, samples_df, run_tag_samples),
        )
        tables = {path: value for path, value in tables.items() if value != MISSING}
        if any(value != config["strandedness"] for value in tables.values()):
            found[run_tag] = tables
    return found

def find_outputs_to_add(config, run_tag):
    """Return the outputs that the settings ask for and the results of a run tag lack, as the messages name them.

    The rule all asks for the two files below by name. So Snakemake makes the results of the run
    tag again when one of them is missing, although copy_complete.txt exists.
    """
    folder = os.path.join(config['results_dir'], str(run_tag))
    asked_for = []
    if config.get("strand_check"):
        asked_for.append(("strand check", os.path.join(folder, "strand", "strand_summary.tsv")))
    if config.get("write_cram"):
        asked_for.append(("CRAM file", os.path.join(folder, "cram_check.tsv")))
    return tuple(name for name, path in asked_for if not os.path.exists(path))

def describe_finished_counts(config, finished_counts, run_tags, samples_df, run_tag_samples, asked_by_name=False):
    """Return the message for count tables in the results that this run would replace with other counts.

    run_tags are all run tags whose samples are selected or whose results this run writes. A
    setting that helps one of them can be wrong for another one, so the message then also names
    the samples to select. asked_by_name says that the user named a target of the copy to the
    results. The start check stops the other runs.
    """
    def processing_folders_without_counts_of(strandedness, tags, missing_is_a_problem=False):
        folders = {tag: os.path.join(config['processing_dir'], str(tag)) for tag in tags}
        return [folder for tag, folder in folders.items() if find_count_table_problems(
            folder, tag, get_count_table_kind(tag, samples_df, run_tag_samples), strandedness, missing_is_a_problem)]

    old_values = {}
    without_a_value = []
    for run_tag, tables in finished_counts.items():
        values = set(tables.values())
        if len(values) == 1 and UNCLEAR not in values:
            old_values.setdefault((values.pop(), find_outputs_to_add(config, run_tag)), []).append(run_tag)
        else:
            without_a_value.append(run_tag)

    lines = [f"ERROR: Cannot replace the counts in the results of these run tags: {join_names(finished_counts)}."]
    lines.append(f"This run asks for strandedness {config['strandedness']}. The results hold these count tables:")
    for tables in finished_counts.values():
        lines.extend(f"  {describe_count_table(path, value)}" for path, value in tables.items())
    if asked_by_name:
        # The reference files are already in the processing folder at this moment.
        lines.append(
            "A target that you named lets the workflow copy new results over these tables. The workflow stopped "
            "before the first job, and the results stay as they are. You can go on in one of these ways:"
        )
    else:
        lines.append(
            "The workflow stopped before it changed the results or the processing folder. You can go on in one of these ways:"
        )
    for (value, outputs_to_add), tags in sorted(old_values.items()):
        way = f"Set strandedness to {value}"
        if len(tags) < len(run_tags):
            if all(tag in run_tag_samples for tag in tags):
                samples = ",".join(str(sample) for tag in tags for sample in run_tag_samples[tag])
            else:
                samples = f"the samples of {join_names(tags)}"
            way += f" and selected_samples to {samples}"
        if asked_by_name:
            # Without the target name the workflow skips a finished run tag. With it the run can only
            # copy: the Snakefile includes the counting rules for unfinished run tags only.
            folders = processing_folders_without_counts_of(value, tags, missing_is_a_problem=True)
            if folders:
                lines.append(
                    f"  - {way}. Leave the target name out, because {join_names(folders)} does not hold the two count "
                    f"tables with strandedness {value}. The counts in the results then keep strandedness {value}."
                )
                continue
            if len(tags) < len(run_tags):
                way += f". Name only targets of {join_names(tags)}"
            effect = "can then copy the results again"
        elif outputs_to_add:
            effect = f"then adds the {' and the '.join(outputs_to_add)} and writes the other results again"
        else:
            effect = "then makes the missing results"
            # The rule all asks only for copy_complete.txt, the strand summary and the CRAM report. When
            # they exist, Snakemake makes no other result of the run tag again.
            markers = [os.path.join(config['results_dir'], str(tag), "copy_complete.txt") for tag in tags]
            markers = [path for path in markers if os.path.exists(path)]
            if markers:
                way += (f". Move {join_names(markers)} aside, because the workflow does not make a missing result again "
                        "while copy_complete.txt exists")
        folders = processing_folders_without_counts_of(value, tags)
        if folders:
            way += f". Move {join_names(folders)} aside, because the counts there do not have strandedness {value}"
        lines.append(f"  - {way}. The run {effect}, and the counts keep strandedness {value}.")
    # A target name can hold a run tag whose samples are not selected. Then no rule makes its files.
    not_selected = [tag for tag in finished_counts if tag not in run_tag_samples]
    select = f"Select the samples of {join_names(not_selected)} too. " if not_selected else ""
    new_target = "Begin the target name with the new results_dir. " if asked_by_name else ""
    lines.append(
        "  - Use a new results_dir, and also a new processing_dir when you kept the processing files. "
        f"{new_target}{select}The old results then stay as they are."
    )
    if without_a_value:
        folders = [os.path.join(config['results_dir'], str(tag)) for tag in without_a_value]
        folders += processing_folders_without_counts_of(config["strandedness"], without_a_value)
        lines.append(
            f"No single strandedness fits the count tables of {join_names(without_a_value)}. Use a new results_dir "
            f"for these run tags, or move these folders aside and run the workflow again: {join_names(folders)}. "
            f"{select}The workflow then makes their results with strandedness {config['strandedness']}."
        )
    return "\n".join(lines)

def get_min_mapping_quality(config):
    """Return the setting min_mapping_quality as the counting rules read it"""
    return config.get("min_mapping_quality", 2)

def find_counts_of_another_quality(config, folder, run_tags, samples_df, run_tag_samples):
    """Return {run tag: (table, its threshold)} for tables of unique reads that were not made with min_mapping_quality.

    folder is results_dir or processing_dir. A table whose first line cannot be read is left out, because it can
    fit. The checks of the strandedness stop on it before the workflow uses or replaces it.
    """
    try:
        asked = float(get_min_mapping_quality(config))
    except (TypeError, ValueError):
        asked = None
    found = {}
    for run_tag in run_tags:
        kind = get_count_table_kind(run_tag, samples_df, run_tag_samples)
        _all_reads, table = get_main_count_tables(os.path.join(folder, str(run_tag)), run_tag, kind)
        try:
            quality = read_count_mapping_quality(table)
        except (OSError, ValueError):
            continue
        if quality != asked:
            found[run_tag] = (table, quality)
    return found

def describe_counts_of_another_quality(counts):
    """Return {run tag: [sentence]} that says with which threshold each table was made"""
    return {run_tag: [f"{table} was made with min_mapping_quality {quality}."] for run_tag, (table, quality) in counts.items()}

def find_kept_folders_that_do_not_fit(config, run_tags, samples_df, run_tag_samples):
    """Return {run tag: folders to move aside} for alignments and counts in processing_dir that do not fit the settings"""
    sheet = (samples_df, run_tag_samples)
    alignments = find_kept_alignments_of_other_options(config, run_tags, *sheet)
    found = {run_tag: get_folders_to_move(config, run_tag, problems) for run_tag, problems in alignments.items()}
    for run_tag in (*find_kept_counts_of_another_strandedness(config, run_tags, *sheet),
                    *find_counts_of_another_quality(config, config['processing_dir'], run_tags, *sheet)):
        found.setdefault(run_tag, []).append(os.path.join(config['processing_dir'], str(run_tag)))
    return found

def make_annotation_check(config, gtf_path=None):
    """Return the AnnotationCheck for the annotation in the settings, or for its converted copy gtf_path"""
    features = (config["feature_type"], config["attribute_type"])
    if gtf_path:
        return AnnotationCheck(lambda: read_gtf_genes(gtf_path, *features))
    return AnnotationCheck(lambda: read_annotation_genes(os.path.expanduser(config["gtf_file"]), *features, find_usable_conversion(config)))

def find_counts_of_another_annotation(check, tables):
    """Return {run tag: (table, a gene that differs, number of such genes)} for tables that do not fit the annotation.

    check comes from make_annotation_check. tables is {run tag: paths of count tables}.
    """
    found = {}
    for run_tag, paths in tables.items():
        for table in paths:
            difference = check.find_difference(table)
            if difference:
                found[run_tag] = (table, *difference)
                break
    return found

def get_result_tables(config, run_tags, samples_df, run_tag_samples):
    """Return {run tag: paths of the two main count tables in the results}"""
    return {run_tag: get_main_count_tables(os.path.join(config["results_dir"], str(run_tag)), run_tag,
                                           get_count_table_kind(run_tag, samples_df, run_tag_samples)) for run_tag in run_tags}

def get_kept_tables(config, run_tags, samples_df, run_tag_samples):
    """Return {run tag: paths of the count tables in the processing folder that this run can publish}"""
    tables = {}
    for run_tag in run_tags:
        folder = os.path.join(config["processing_dir"], str(run_tag))
        kind = get_count_table_kind(run_tag, samples_df, run_tag_samples)
        tables[run_tag] = get_main_count_tables(folder, run_tag, kind)
        if config["strand_check"]:
            tables[run_tag] += [os.path.join(folder, "strand", name) for name in get_strand_table_names(run_tag, kind) if name.endswith(".txt")]
    return tables

def make_kept_counts_again(config, check, run_tags, samples_df, run_tag_samples):
    """Let Snakemake make the kept counts of these run tags again when they do not fit the annotation or cannot be compared.

    Snakemake makes a table that is older than the copied annotation again in any case. So only newer tables count here,
    and the good counts of other samples are not made again at each start.
    """
    copied = os.path.getmtime(config["processing_annotation_source"])
    tables = {run_tag: [table for table in paths if os.path.exists(table) and os.path.getmtime(table) >= copied]
              for run_tag, paths in get_kept_tables(config, run_tags, samples_df, run_tag_samples).items()}
    try:
        make_again = bool(find_counts_of_another_annotation(check, tables))
    except AnnotationNotRead:
        make_again = True
    if make_again:
        stage_annotation(config, make_again=True)

def describe_kept_counts_of_finished_results(config, run_tag, reason):
    """Return the message for a finished run tag whose kept counts must not replace its results. reason is a sentence."""
    return "\n".join([
        f"ERROR: Cannot copy the results of {run_tag} again from the processing folder.",
        f"This run counts {config['feature_type']} by {config['attribute_type']} of {config['gtf_file']}. {reason}",
        f"The workflow stopped before the first job, and the finished results in {os.path.join(config['results_dir'], str(run_tag))} stay as they are. "
        "To make them again, move this folder aside and run the workflow again. The workflow then counts again.",
    ])

def describe_results_of_another_annotation(config, counts, run_tags, samples_df, run_tag_samples, started=False):
    """Return the message for results whose counts were made with another annotation than this run uses.

    counts comes from find_counts_of_another_annotation. run_tags are the run tags of all selected samples.
    started tells that the first jobs have run already.
    """
    sheet = (samples_df, run_tag_samples)
    sentences, old_annotations = [], []
    for run_tag, (table, gene, number) in counts.items():
        options = read_table_options(table)
        old = {"gtf_file": os.path.basename(options["-a"]), "feature_type": options.get("-t", "exon"), "attribute_type": options.get("-g", "gene_id")}
        if old not in old_annotations:
            old_annotations.append(old)
        sentences.append(f"  {table}: {number} {'gene differs' if number == 1 else 'genes differ'}, for example {gene}.")
    first, *other_ways = describe_ways_out(config, dict.fromkeys(counts), run_tags, *sheet)
    if started:
        first = "The workflow stopped before it counted reads, and the results stay as they are. You can go on in one of these ways:"
    ways = []
    for old in old_annotations:
        name = old.pop("gtf_file")
        changed = [f"{key} to {value}" for key, value in old.items() if str(config[key]) != value]
        # The table names the converted copy of a GFF file.
        ways.append(f"  - Set {' and '.join(['gtf_file to the annotation of these results', *changed])}. In the processing folder it had the name "
                    f"{name}. The workflow then keeps the results that fit it.")
    return "\n".join([
        f"ERROR: The counts in the results of these run tags were not made with the annotation of this run: {join_names(counts)}.",
        f"This run counts {config['feature_type']} by {config['attribute_type']} of {config['gtf_file']}. These count tables hold other genes or other positions:",
        *sentences, first, *ways, *other_ways,
    ])

def describe_ways_out(config, old_settings, run_tags, samples_df, run_tag_samples):
    """Return the lines that say how to go on when finished results do not fit the settings.

    old_settings maps each run tag with such results to the settings that fit them, or to None when nobody knows them.
    run_tags are the run tags of all selected samples. A way out must also fit the ones without results, because
    they can have kept processing files.
    """
    sheet = (samples_df, run_tag_samples)
    by_settings = {}
    for run_tag, settings in old_settings.items():
        if settings:
            by_settings.setdefault(tuple(settings.items()), []).append(run_tag)
    lines = ["The workflow stopped before the first job, and the results stay as they are. You can go on in one of these ways:"]
    for settings, tags in by_settings.items():
        old = {**config, **dict(settings)}
        do_not_fit = {*find_results_of_other_options(old, run_tags, *sheet), *find_kept_folders_that_do_not_fit(old, run_tags, *sheet),
                      *find_counts_of_another_quality(old, config['results_dir'], run_tags, *sheet)}
        way = f"Set {' and '.join(f'{name} to {value}' for name, value in settings)}"
        if do_not_fit.difference(tags):
            way += f" and selected_samples to {','.join(name for tag in tags for name in get_names(tag, run_tag_samples))}"
        lines.append(f"  - {way}. The workflow then keeps these results.")
    kept = find_kept_folders_that_do_not_fit(config, run_tags, *sheet)
    lines.append(f"  - Use a new results_dir{' and a new processing_dir' if kept else ''}. The workflow then makes new results with the settings "
                 "of this run, and the old results stay as they are.")
    # The results of another run tag can miss only the other setting. The next start would stop on them.
    results = [*old_settings, *find_results_of_other_options(config, run_tags, *sheet),
               *find_counts_of_another_quality(config, config['results_dir'], run_tags, *sheet)]
    folders = [os.path.join(config['results_dir'], str(run_tag)) for run_tag in results]
    folders += [folder for tag_folders in kept.values() for folder in tag_folders]
    lines.append(f"  - To go on with the same folders, move these folders aside and run the workflow again: {join_names(dict.fromkeys(folders))}. "
                 "Their files do not fit the settings of this run, and the workflow then makes them again.")
    return lines

def describe_results_of_other_options(config, results, run_tags, samples_df, run_tag_samples):
    """Return the message for results that come from an alignment with other options than bowtie2_options.

    results comes from find_results_of_other_options. run_tags are the run tags of all selected samples.
    """
    counts = find_counts_of_another_quality(config, config['results_dir'], results, samples_df, run_tag_samples)
    old_settings = {}
    for run_tag, (options, _sentence) in results.items():
        # Without the old threshold the next start would stop on the counts of the same results.
        quality = {"min_mapping_quality": counts[run_tag][1]} if run_tag in counts else {}
        old_settings[run_tag] = {"bowtie2_options": options, **quality} if options else None
    return "\n".join([
        f"ERROR: The results of these run tags do not come from an alignment with the bowtie2_options of this run: {join_names(results)}.",
        f"This run asks for {config['bowtie2_options']}. The results tell this:",
        *(f"  {sentence}" for _options, sentence in results.values()),
        *describe_ways_out(config, old_settings, run_tags, samples_df, run_tag_samples),
    ])

def describe_results_of_another_quality(config, counts, run_tags, samples_df, run_tag_samples):
    """Return the message for counts of unique reads in the results that were made with another min_mapping_quality.

    counts comes from find_counts_of_another_quality. run_tags are the run tags of all selected samples.
    """
    old_settings = {run_tag: {"min_mapping_quality": quality} for run_tag, (_table, quality) in counts.items()}
    return "\n".join([
        f"ERROR: The unique counts in the results of these run tags were not made with the min_mapping_quality of this run: {join_names(counts)}.",
        f"This run asks for min_mapping_quality {get_min_mapping_quality(config)}. The results hold these count tables:",
        *(f"  {sentence}" for sentences in describe_counts_of_another_quality(counts).values() for sentence in sentences),
        *describe_ways_out(config, old_settings, run_tags, samples_df, run_tag_samples),
    ])

def get_strand_table_names(run_tag, kind):
    """Return the names of the two count tables of the strand check and of their featureCounts summaries.

    kind is 'paired' or 'single', as the count tables of the run tag are named.
    """
    tables = [f"{run_tag}_counts_{kind}_all_s{strand_value}.txt" for strand_value in (1, 2)]
    return [name for table in tables for name in (table, f"{table}.summary")]

def is_whole_file(status):
    """Return True when the result of os.stat belongs to a regular file that is not empty"""
    return stat.S_ISREG(status.st_mode) and status.st_size > 0

def find_broken_strand_files(config, run_tag, kind):
    """Return the paths that make the strand folder of a run tag in the results unusable.

    A path is broken when it is missing, empty or not a regular file next to an existing
    strand summary. A strand folder that is not a folder is broken too. Without a strand
    summary the strand check is not made yet, and the result is an empty list.
    """
    strand_folder = os.path.join(config['results_dir'], str(run_tag), "strand")
    summary = os.path.join(strand_folder, "strand_summary.tsv")
    try:
        broken = [] if is_whole_file(os.stat(summary)) else [summary]
    except FileNotFoundError:
        # A link that leads nowhere is in the way of the strand folder.
        return [strand_folder] if os.path.islink(strand_folder) and not os.path.exists(strand_folder) else []
    except NotADirectoryError:
        # Either the strand folder is a file, or a folder above it is. The copy reports the second case.
        return [strand_folder] if os.path.lexists(strand_folder) else []
    except OSError:
        broken = [summary]
    for name in get_strand_table_names(run_tag, kind):
        path = os.path.join(strand_folder, name)
        try:
            whole = is_whole_file(os.stat(path))
        except OSError:
            whole = False
        if not whole:
            broken.append(path)
    return broken

def find_broken_strand_folders(config, samples_df, run_tag_samples):
    """Return the run tags with an unusable strand folder in the results, each with its broken paths"""
    found = {}
    for run_tag in run_tag_samples:
        broken = find_broken_strand_files(config, run_tag, get_count_table_kind(run_tag, samples_df, run_tag_samples))
        if broken:
            found[run_tag] = broken
    return found

def describe_broken_strand_folders(config, broken_folders):
    """Return the message for strand folders in the results that the workflow cannot use"""
    folders = {run_tag: os.path.join(config['results_dir'], str(run_tag), "strand") for run_tag in broken_folders}
    not_a_folder = [folder for run_tag, folder in folders.items() if folder in broken_folders[run_tag]]
    files = [path for paths in broken_folders.values() for path in paths if path not in not_a_folder]
    lines = [
        f"ERROR: Cannot use the strand check results of these run tags: {join_names(broken_folders)}.",
        "The workflow stopped for all selected samples.",
    ]
    if files:
        lines.append("These files belong to a strand_summary.tsv, but they are missing, empty or not a regular file:")
        lines.extend(f"  {path}" for path in files)
    if not_a_folder:
        lines.append("These paths must be folders, but they are not:")
        lines.extend(f"  {path}" for path in not_a_folder)
    lines.append("Move these paths out of the results folder and run the workflow again with the same selection:")
    lines.extend(f"  {folder}" for folder in folders.values())
    lines.append(
        "The workflow then processes these run tags again. When the processing folder was cleaned up, it "
        "starts from the reads and replaces their counts, RPKM tables and coverage tracks."
    )
    return "\n".join(lines)

def find_strand_folders_of_an_earlier_copy(config, run_tags):
    """Return the run tags whose strand files in the results were not made by the last copy.

    The sample marker lists what the last copy wrote. When it lists results but no strand check, the strand files are
    from a copy before it and can belong to another alignment than the count tables.
    """
    found = []
    for run_tag in run_tags:
        folder = os.path.join(config['results_dir'], str(run_tag))
        if not os.path.lexists(os.path.join(folder, "strand", "strand_summary.tsv")):
            continue
        try:
            with open(os.path.join(folder, "copy_complete.txt"), encoding="utf-8", errors="replace") as handle:
                lines = handle.read().splitlines()
        except OSError:
            continue
        if "Copied:" in lines and "- Strand check tables and summary" not in lines:
            found.append(run_tag)
    return found

def describe_strand_folders_of_an_earlier_copy(config, run_tags):
    """Return the message for strand files in the results that the last copy did not make"""
    return "\n".join([
        f"ERROR: Cannot use the strand check results of these run tags: {join_names(run_tags)}.",
        "The workflow copied the counts later without the strand check, so the strand files can belong to another alignment. "
        "The workflow stopped for all selected samples.",
        "Move these paths out of the results folder and run the workflow again with the same selection:",
        *(f"  {os.path.join(config['results_dir'], str(run_tag), 'strand')}" for run_tag in run_tags),
        "The workflow then processes these run tags again. When the processing folder was cleaned up, it "
        "starts from the reads and replaces their counts, RPKM tables and coverage tracks.",
    ])

def find_broken_cram_files(config, run_tag_samples):
    """Return the run tags whose CRAM files in the results are not one whole, checked copy, each with the problems.

    Without the report or the sample marker the copy is not done. The workflow then makes the
    results again, so such a run tag is left out.
    """
    found = {}
    for run_tag in run_tag_samples:
        folder = os.path.join(config['results_dir'], str(run_tag))
        if all(os.path.exists(os.path.join(folder, name)) for name in ("cram_check.tsv", "copy_complete.txt")):
            problems = find_finished_cram_problems(folder, run_tag)
            if problems:
                found[run_tag] = problems
    return found

def describe_broken_cram_files(config, broken_cram_files):
    """Return the message for CRAM files in the results that are not one whole, checked copy"""
    lines = [
        f"ERROR: Cannot use the CRAM files in the results of these run tags: {join_names(broken_cram_files)}.",
        "The workflow stopped for all selected samples.",
    ]
    for problems in broken_cram_files.values():
        lines.extend(f"  {problem}" for problem in problems)
    lines.append(
        "A CRAM file can be the only alignment that is left, so keep it. "
        "Move these files together to another folder and run the workflow again:"
    )
    for run_tag in broken_cram_files:
        paths = [os.path.join(config['results_dir'], str(run_tag), name)
                 for name in (*get_cram_names(run_tag), SAMPLES_FILE)]
        marker = os.path.join(config['results_dir'], str(run_tag), "copy_complete.txt")
        if not os.path.isfile(marker):
            paths.append(marker)
        lines.extend(f"  {path}" for path in paths if os.path.lexists(path))
    example = os.path.join(config['results_dir'], f"{next(iter(broken_cram_files))}.previous")
    lines.append(f"A new folder in results_dir is safe for the files of one run tag, for example {example}.")
    lines.append(
        "The workflow then processes these run tags again. When the processing folder was cleaned up, it "
        "starts from the reads and replaces their counts, RPKM tables and coverage tracks."
    )
    return "\n".join(lines)

def describe_one_folder_for_both(config):
    """Return the message when results_dir and processing_dir are one folder, otherwise None.

    Without write_cram and strand_check the copy to the results stops such a run, as it did before these settings existed.
    """
    if not (config.get("write_cram") or config.get("strand_check")):
        return None
    results, processing = config["results_dir"], config["processing_dir"]
    if os.path.realpath(results) != os.path.realpath(processing):
        return None
    return (f"ERROR: Cannot use one folder for the results and for the processing files. results_dir is {results} and processing_dir is "
            f"{processing}. The workflow stopped before it wrote a file. Set results_dir or processing_dir to another folder. processing_dir "
            f"can be a folder in results_dir, for example {os.path.join(results, 'processing')}.")

def get_paths_through_links(path):
    """Return every place that a path needs: each link and each folder left through ".." on the way, and the end of the way.

    The function follows the path from the left, as the operating system does. In link/../name the two dots
    stand for the folder above the target of the link, not for the folder that holds the link.
    """
    found, place, links = [], os.sep, 0
    waiting = os.path.join(os.getcwd(), path).split(os.sep)
    while waiting:
        part = waiting.pop(0)
        if part in ("", os.curdir):
            continue
        if part == os.pardir:
            found.append(place)
            place = os.path.dirname(place)
            continue
        place = os.path.join(place, part)
        # More links than this are a circle. The operating system gives up at 40 or fewer.
        if os.path.islink(place) and links < 40:
            links += 1
            found.append(place)
            target = os.readlink(place)
            waiting = target.split(os.sep) + waiting
            place = os.sep if os.path.isabs(target) else os.path.dirname(place)
    return list(dict.fromkeys([*found, place]))

def shorten_path(path):
    """Return an absolute path without the parts that lead nowhere, such as folder/../ and ./

    After a link the two dots stay, because link/.. is the folder above the target of the link.
    """
    parts = []
    for part in os.path.join(os.getcwd(), path).split(os.sep):
        if part in ("", os.curdir):
            continue
        if part == os.pardir and not parts:
            continue
        if part == os.pardir and parts[-1] != os.pardir and not os.path.islink(os.path.join(os.sep, *parts)):
            parts.pop()
        else:
            parts.append(part)
    return os.path.join(os.sep, *parts)

class CleanupFolders:
    """The folders that copy_results and copy_results_all remove, for a test whether a path leads into one of them.

    The results folder can hold many samples, and the sheet many run tags. So the object looks up each cleanup folder and each folder
    on the ways of the paths only once.
    """

    def __init__(self, config, run_tag_samples):
        # The run tags whose cleanup removes a folder. The end of the run removes the folder reference, which belongs to none.
        self.run_tags = {os.path.join(config["processing_dir"], "reference"): {None}}
        for run_tag, samples in run_tag_samples.items():
            for name in (*(str(sample) for sample in samples), os.path.join("merged", str(run_tag)), str(run_tag)):
                self.run_tags.setdefault(os.path.join(config["processing_dir"], name), set()).add(str(run_tag))
        self.by_path, self.by_id, self.answers = {}, {}, {}
        for folder in self.run_tags:
            for path in {os.path.abspath(folder), os.path.realpath(folder)}:
                self.by_path.setdefault(path, []).append(folder)
            if os.path.exists(folder):
                self.by_id.setdefault(self.get_id(folder), []).append(folder)

    @staticmethod
    def get_id(path):
        """Return the two numbers that all names of one file or folder have in common"""
        status = os.stat(path)
        return status.st_dev, status.st_ino

    def find_folders_that_hold(self, path):
        """Return the folders that are the path or hold it. Two names of one folder count as the same.

        A folder that does not exist yet is compared by its path after all links.
        """
        if path not in self.answers:
            found = [*self.by_path.get(path, ())]
            if os.path.exists(path):
                found += self.by_id.get(self.get_id(path), ())
            above = os.path.dirname(path)
            self.answers[path] = list(dict.fromkeys([*found, *(self.find_folders_that_hold(above) if above != path else ())]))
        return self.answers[path]

    def find_folder_on_the_way(self, path, replaced_by=None):
        """Return the folder that a path leads into, otherwise None.

        The file or folder at the end of the path is also lost when only a link on the way to it lies in one of the folders. A folder
        does not count when only the cleanup of the run tag replaced_by removes it.
        """
        for place in get_paths_through_links(path):
            for folder in self.find_folders_that_hold(place):
                if replaced_by is None or self.run_tags[folder] != {replaced_by}:
                    return folder
        return None

def read_folder(folder):
    """Return the entries of a folder, sorted by name, or an empty list when the path is no folder that can be read"""
    try:
        with os.scandir(folder) as entries:
            return sorted(entries, key=lambda entry: entry.name)
    except OSError:
        return []

def find_cram_files_in_results(config):
    """Return {name of a folder in results_dir: (names of its CRAM files, links to files that belong to them)}.

    A user can rename a results folder or a CRAM file, so any name of a folder and any file name with the ending .cram counts, also
    when the sample sheet does not list the sample. The links are those that lead to a file: a CRAM file, its index, its md5 file, the
    list of samples or the report. The function looks only into the folders directly in results_dir. processing_dir can be one
    of them, and the CRAM files of the processing folders lie deeper.
    """
    found = {}
    for folder in read_folder(config["results_dir"]):
        entries = read_folder(folder.path)
        crams = [entry.name for entry in entries if entry.name.endswith(".cram") and not os.path.isdir(entry.path)]
        if crams:
            belong = {name for cram in crams for name in (*get_cram_names(cram[:-len(".cram")]), SAMPLES_FILE)}
            found[folder.name] = crams, [entry.name for entry in entries
                                         if entry.name in belong and entry.is_symlink() and os.path.exists(entry.path)]
    return found

def find_paths_that_cram_files_need(config, run_tags):
    """Return (kind, path, folder in results_dir or None, run tag or None) for each path that must outlive the cleanup.

    The list is empty when the cleanup is off, and when the results hold no CRAM file and get none. CRAM files of an earlier run also
    count when this run writes none and does not list their samples. The kinds are:

    - "FASTA": reference_fasta. samtools needs it to read a CRAM file.
    - "index": the index next to it, with the path that samtools gets from get_cram_reference.
    - "results": results_dir, the results folder of each run tag of this run, each folder in results_dir that holds a CRAM file, and each
      link in such a folder that leads to a CRAM file or to a file that belongs to it. Any other file lies in its folder and has no line.

    The run tag is the one whose copy replaces the link before it removes the processing folders of that run tag.
    """
    if str(config.get("cleanup_processing", False)).lower() != "true":
        return []
    results, with_cram = config["results_dir"], find_cram_files_in_results(config)
    if not (config.get("write_cram") or with_cram):
        return []
    paths = []
    if config.get("reference_fasta"):
        fasta = os.path.expanduser(config["reference_fasta"])
        paths.append(("FASTA", fasta, None, None))
        index = f"{shorten_path(fasta)}.fai"
        # The workflow writes a missing index next to the FASTA file. It does not write through a link that leads nowhere.
        if os.path.exists(index):
            paths.append(("index", index, None, None))
    paths.append(("results", results, None, None))
    run_tags = [str(run_tag) for run_tag in run_tags]
    for name in dict.fromkeys([*run_tags, *with_cram]):
        folder = os.path.join(results, name)
        paths.append(("results", folder, results, None))
        crams, links = with_cram.get(name, ([], []))
        # A run without write_cram replaces no CRAM file. It also does not process a run tag whose results hold <run tag>.cram.
        replaced = {*get_cram_names(name), SAMPLES_FILE} if name in run_tags and (config.get("write_cram") or f"{name}.cram" in crams) else ()
        paths += [("results", os.path.join(folder, link), folder, name if link in replaced else None) for link in links]
    return paths

def find_paths_that_the_cleanup_removes(config, run_tag_samples, kinds):
    """Return {path: folder} for the paths of these kinds of find_paths_that_cram_files_need that lie in a folder that the cleanup removes.

    A path in a folder of the result has no line of its own. The cleanup of this run also reaches the CRAM files of
    samples that this run does not process.
    """
    paths = [entry for entry in find_paths_that_cram_files_need(config, run_tag_samples) if entry[0] in kinds]
    if not paths:
        return {}
    cleanup_folders, lost = CleanupFolders(config, run_tag_samples), {}
    for _kind, path, above, replaced_by in paths:
        if above in lost or config["results_dir"] in lost:
            continue
        folder = cleanup_folders.find_folder_on_the_way(path, replaced_by)
        if folder:
            lost[path] = folder
    return lost

def describe_fasta_that_the_cleanup_removes(config, run_tag_samples):
    """Return the message when the cleanup removes the FASTA file that the CRAM files need, or its index, otherwise None"""
    # The FASTA file comes first. A FASTA file that moved gets a new index.
    lost = find_paths_that_the_cleanup_removes(config, run_tag_samples, ("FASTA", "index"))
    if not lost:
        return None
    path, folder = next(iter(lost.items()))
    fasta = os.path.expanduser(config["reference_fasta"])
    start = "The workflow stopped before it wrote a file. You can go on in one of these ways:"
    if path == fasta:
        return "\n".join([
            f"ERROR: The cleanup would remove the FASTA file {fasta}, and samtools needs it to read the CRAM files.",
            f"  It lies in {folder}, which cleanup_processing removes.",
            f"  The path leads to {os.path.realpath(fasta)}.",
            start,
            "  - Move the FASTA file out of these folders and set reference_fasta to its new path.",
            "  - Set cleanup_processing to false.",
        ])
    # The folder of the FASTA file stays, so the index is a link.
    return "\n".join([
        f"ERROR: The cleanup would remove the index {path} of the FASTA file, and samtools needs it to read the CRAM files.",
        f"  This link leads to {os.path.realpath(path)}. The path needs {folder}, which cleanup_processing removes.",
        start,
        f"  - Remove the link {path} and copy {os.path.realpath(path)} to its place.",
        "  - Set cleanup_processing to false.",
    ])

def find_results_that_the_cleanup_removes(config, run_tag_samples):
    """Return {path: folder} for the results that lie in a folder that the cleanup removes"""
    return find_paths_that_the_cleanup_removes(config, run_tag_samples, ("results",))

def describe_results_that_the_cleanup_removes(config, run_tag_samples):
    """Return the message when the cleanup removes results that CRAM files need, otherwise None"""
    lost = find_results_that_the_cleanup_removes(config, run_tag_samples)
    if not lost:
        return None
    # A later run with another results_dir removes these folders too, so results that are there must leave them first.
    there = [os.path.realpath(path) for path in lost if os.path.exists(path)]
    links, broken = ([path for path in lost if os.path.islink(path) and os.path.exists(path) == exists] for exists in (True, False))
    kind = "folders" if all(os.path.isdir(path) for path in there) else "files and folders"
    move = f"Move these {kind} to a place that the cleanup leaves: {join_names(there)}. Then use" if there else "Use"
    # A link to a file has its folder in results_dir, and only the CRAM file ends with .cram.
    only_with = all(os.path.isfile(path) and not path.endswith(".cram") for path in lost)
    loss = "files that belong to a CRAM file" if only_with else "the CRAM files"
    # The copy cannot make a results folder at the place of a link that leads nowhere.
    remove = f"remove these links, which lead nowhere: {join_names(broken)}"
    ways = [f"{move} a results_dir that does not lead into a folder that the cleanup removes."]
    if len(links) + len(broken) == len(lost):  # Any other path needs another results_dir.
        ways.append(f"Move them in the same way, keep results_dir, and make these links lead to the new place: {join_names(links)}."
                    + (f" Also {remove}." if broken else "") if links else f"Keep results_dir, and {remove}.")
    ways.append(f"Set cleanup_processing to false{f', and {remove}' if broken else ''}.")
    return "\n".join([
        f"ERROR: The cleanup would remove the results in {join_names(lost)}, and with them {loss}.",
        *(f"  {path} leads to {os.path.realpath(path)}. This path needs {folder}, which cleanup_processing removes." for path, folder in lost.items()),
        "The workflow stopped before it wrote a file. You can go on in one of these ways:",
        *(f"  - {way}" for way in ways),
    ])

def describe_names_that_share_a_folder(config):
    """Return the message when the cleanup of one run tag removes processing files that others need, otherwise None.

    A sample and a run tag with one name share a folder in processing_dir. The folders merged and reference in it
    belong to all run tags. The end of the run needs the annotation in reference, also when the sheet has one run tag. The function reads the whole sheet, because kept files can belong to samples that are not selected.
    """
    if not config.get("write_cram") or str(config.get("cleanup_processing", False)).lower() != "true":
        return None
    sheet = pd.read_csv(config['samples_csv'])
    run_tags = sheet['run_tag'] if 'run_tag' in sheet.columns else [""] * len(sheet)
    groups = {str(sample): str(get_group_name(sample, run_tag)) for sample, run_tag in zip(sheet['sample_name'], run_tags)}
    all_groups = set(groups.values())
    lines = [
        f"  The sample {sample} of the run tag {group} has the name of another run tag. Rename the sample or the run tag {sample} in {config['samples_csv']}."
        for sample, group in groups.items() if sample != group and sample in all_groups
    ]
    lines += [
        f"  {name} is the name of a folder that all run tags share. Give the sample or run tag {name} another name in {config['samples_csv']}."
        for name in (("merged", "reference") if len(all_groups) > 1 else ("reference",)) if name in all_groups or name in groups
    ]
    if not lines:
        return None
    return "\n".join([
        "ERROR: Cannot clean up the processing files of these samples and run tags, because the cleanup would remove files that are still needed.",
        *lines,
        "The workflow stopped before it wrote a file. You can also set cleanup_processing to false.",
    ])

def get_sample_lines(samples, samples_df):
    """Return the lines that the list of samples of a CRAM file must have after the sample sheet: the name and the md5 sums of its reads.

    A sum that the sheet does not give is NO_SUM. The workflow does not use a sum in the sheet for reads from SRA.
    """
    lines = []
    for sample in samples:
        columns = ("checksum_1", "checksum_2") if samples_df.loc[sample, 'read_type'] == 'paired' else ("checksum_1",)
        values = [samples_df.loc[sample, column] if column in samples_df.columns else "" for column in columns]
        without_sums = samples_df.loc[sample, 'source_type'] == 'sra_paired'
        sums = ["" if without_sums or pd.isna(value) else str(value).strip().lower() for value in values]
        lines.append("\t".join([str(sample), *(value or NO_SUM for value in sums)]))
    return lines

def compare_cram_samples(config, run_tag, samples_df, run_tag_samples):
    """Return (problem, names) for the CRAM file in the results of a run tag.

    problem is a sentence when the file holds other samples or other reads than the sample sheet lists, or when
    no list tells what it holds. Otherwise it is None, and the names are those of the samples whose reads
    cannot be compared yet, because the sheet has no md5 sum of a read file.
    """
    # The names pass through the format of the list, so that both sides are read in the same way. copy_results makes the
    # same comparison with the same function before it replaces the file.
    listed = parse_samples("\n".join(get_sample_lines(run_tag_samples[run_tag], samples_df)))
    return find_results_cram_problem(os.path.join(config['results_dir'], str(run_tag)), run_tag, "the sample sheet", listed)

def find_cram_files_in_the_way(config, run_tags, samples_df, run_tag_samples):
    """Return {run tag: result of compare_cram_samples} for the run tags whose results hold a CRAM file"""
    return {run_tag: compare_cram_samples(config, run_tag, samples_df, run_tag_samples) for run_tag in run_tags
            if os.path.lexists(os.path.join(config['results_dir'], str(run_tag), f"{run_tag}.cram"))}

def find_cram_files_to_keep(config, run_tags, samples_df, run_tag_samples):
    """Return the run tags whose results hold a CRAM file that a copy must not replace or stand next to.

    The result maps each run tag to the result of compare_cram_samples. A CRAM file can be the only alignment
    that is left. So the copy may replace it only with a CRAM file of the same samples and reads. With
    write_cram off, the new counts and the old CRAM file would not come from the same alignment.
    """
    return {run_tag: (problem, not_compared) for run_tag, (problem, not_compared)
            in find_cram_files_in_the_way(config, run_tags, samples_df, run_tag_samples).items()
            if problem or not config.get("write_cram")}

def describe_reads_not_compared(config, run_tags, samples_df, run_tag_samples):
    """Return one line for each CRAM file in the results whose reads the workflow can compare only when it copies the new file"""
    lines = []
    for run_tag, (problem, names) in find_cram_files_in_the_way(config, run_tags, samples_df, run_tag_samples).items():
        if names and not problem:
            folder = os.path.join(config['results_dir'], str(run_tag))
            lines.append(f"Note: {describe_missing_sums(names)} The copy to the results replaces {os.path.join(folder, f'{run_tag}.cram')} only "
                         f"when the md5 sums of the read files are those in {os.path.join(folder, SAMPLES_FILE)}.")
    return lines

def describe_missing_sums(names):
    """Return the sentence that names the samples without an md5 sum of each read file in the sample sheet"""
    return f"The sample sheet has no md5 sum of the reads of {join_names(names)}."

def describe_cram_files_to_keep(config, cram_files, asked_by_name=False):
    """Return the message for CRAM files in the results that this run must not replace or stand next to.

    cram_files comes from find_cram_files_to_keep. asked_by_name says that the user named a target of the copy to the results.
    """
    lines = [f"ERROR: Cannot replace the results of these run tags, because they hold a CRAM file: {join_names(cram_files)}."]
    for run_tag, (problem, _not_compared) in cram_files.items():
        cram = os.path.join(config['results_dir'], str(run_tag), f"{run_tag}.cram")
        if problem:
            lines.append(f"  {problem}")
        if not config.get("write_cram"):
            lines.append(f"  write_cram is false, so the new results would be next to {cram} of an earlier run.")
    lines.append(
        "A CRAM file can be the only alignment that is left, so keep it. The workflow stopped for all selected "
        "samples, and the results stay as they are. You can go on in one of these ways:"
    )
    new_target = " Begin the target name with the new results_dir." if asked_by_name else ""
    lines.append(f"  - Use a new results_dir. The old results then stay as they are.{new_target}")
    folders = [os.path.join(config['results_dir'], str(run_tag)) for run_tag in cram_files]
    lines.append(f"  - Move these folders aside and run the workflow again: {join_names(folders)}. A new name in results_dir is safe, "
                 f"for example {folders[0]}.previous.")
    if not any(problem for problem, _not_compared in cram_files.values()):
        not_compared = [name for _problem, names in cram_files.values() for name in names]
        if not_compared:
            reads = (f"{describe_missing_sums(not_compared)} The run stops at the copy to the results when the read files have other md5 sums "
                     "than the list next to the CRAM file.")
        else:
            reads = "The sample sheet lists the same md5 sums of the reads."
        lines.append(f"  - Set write_cram to true. The run then replaces the CRAM file with a new one. {reads}")
    return "\n".join(lines)

def read_result_samples(config, run_tag):
    """Return the names of the samples in the results of a run tag, or None when no file names them"""
    folder = os.path.join(config['results_dir'], str(run_tag))
    if os.path.exists(os.path.join(folder, f"{run_tag}.cram")):
        held, _reason = read_cram_samples(folder, run_tag)
        if held is not None:
            return list(held)
    start = "Run tag group containing samples: "
    try:
        with open(os.path.join(folder, "copy_complete.txt"), encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(start):
                    return line[len(start):].split() or None
    except OSError:
        pass
    return None

def find_results_with_samples_not_listed(config, run_tags, run_tag_samples):
    """Return {run tag: (samples in its results, those that the sample sheet does not list for it)}.

    A copy would replace these results with those of fewer or other samples. Results that name no samples are left out.
    """
    found = {}
    for run_tag in run_tags:
        # The sample marker separates the names with spaces, so a name that holds a space is split here too.
        held = " ".join(read_result_samples(config, run_tag) or []).split()
        listed = " ".join(str(name) for name in run_tag_samples.get(run_tag, [])).split()
        missing = [name for name in held if name not in listed]
        if missing:
            found[run_tag] = (held, missing)
    return found

def describe_results_with_samples_not_listed(config, results, asked_by_name=False):
    """Return the message for results of samples that the sample sheet does not list.

    results comes from find_results_with_samples_not_listed. asked_by_name says that the user named a target of the copy to the results.
    """
    folders = {run_tag: os.path.join(config['results_dir'], str(run_tag)) for run_tag in results}
    new_target = " Begin the target name with the new results_dir." if asked_by_name else ""
    return "\n".join([
        "ERROR: Cannot replace the results of these run tags, because they hold samples that the sample sheet does not list: "
        f"{join_names(results)}.",
        *(f"  {folders[run_tag]} holds the samples {join_names(held)}. The sample sheet does not list {join_names(missing)} for {run_tag}."
          for run_tag, (held, missing) in results.items()),
        "The workflow stopped for all selected samples, and the results stay as they are. You can go on in one of these ways:",
        "  - Add the missing samples to the sample sheet. The run then makes the results of all samples again.",
        f"  - Use a new results_dir. The old results then stay as they are.{new_target}",
        f"  - Move these folders aside: {join_names(folders.values())}. A new name in results_dir is safe, "
        f"for example {next(iter(folders.values()))}.previous.",
    ])

def describe_index_that_cannot_be_written(config):
    """Return the message when samtools needs an index of the FASTA file that is missing and that the workflow cannot write.

    The result is None when the index exists or can be written. Without this test the run stops after the alignment.
    """
    fasta = shorten_path(os.path.expanduser(config["reference_fasta"]))
    folder = os.path.dirname(fasta)
    if os.path.lexists(f"{fasta}.fai") or os.access(folder, os.W_OK):
        return None
    return "\n".join([
        f"ERROR: samtools needs the index {fasta}.fai to write CRAM files. The file is missing, and you cannot write to {folder}.",
        "The workflow stopped before the first job. You can go on in one of these ways:",
        f"  - Make the index once with the command samtools faidx {shlex.quote(fasta)}, as a user who can write to that folder.",
        "  - Copy the FASTA file to a folder that you can write to and set reference_fasta to the copy.",
        "  - Set write_cram to false.",
    ])

def find_other_reads(config, run_tag, samples_df, run_tag_samples):
    """Return the samples whose md5 sums differ between the list next to the CRAM file of a run tag and the sample sheet"""
    held, _reason = read_cram_samples(os.path.join(config['results_dir'], str(run_tag)), run_tag)
    listed = parse_samples("\n".join(get_sample_lines(run_tag_samples[run_tag], samples_df)))
    return find_samples_with_other_reads(held, listed) if held is not None and set(held) == set(listed) else []

def describe_old_bam_files(config, run_tags):
    """Return one line for each BAM file in the results of these run tags when this run does not write one.

    The other results of the run tag are then new, and the BAM file can hold other reads.
    """
    if str(config.get("copy_bam", False)).lower() == "true":
        return []
    paths = [os.path.join(config['results_dir'], str(run_tag), f"{run_tag}{ending}") for run_tag in run_tags for ending in (".picard.bam", ".bam")]
    return [f"Note: {path} is from an earlier run. This run does not replace it, because copy_bam is false." for path in paths if os.path.lexists(path)]

def describe_finished_groups_of_other_samples(config, finished_run_tags, samples_df, run_tag_samples):
    """Return one line for each finished run tag whose results hold other samples or reads than the sample sheet lists.

    The workflow skips a finished run tag. Without this line a change of its rows in the sheet has no visible effect.
    """
    lines = []
    for run_tag in finished_run_tags:
        held = read_result_samples(config, run_tag)
        listed = [str(name) for name in run_tag_samples[run_tag]]
        # The sample marker separates the names with spaces, so a name that holds a space is split here too.
        if held is None or set(" ".join(held).split()) == set(" ".join(listed).split()):
            reads = find_other_reads(config, run_tag, samples_df, run_tag_samples)
            if reads:
                lines.append(f"Note: The finished results of {run_tag} hold other reads of {join_names(reads)} than the sample sheet lists. "
                             f"The md5 sums differ. The workflow skips {run_tag}.")
            continue
        lines.append(f"Note: The finished results of {run_tag} hold the samples {join_names(held)}. The sample sheet lists "
                     f"{join_names(listed)}. The workflow skips {run_tag}.")
    return lines

def is_sample_completed(config, sample, samples_df):
    """Check if a sample has already been processed"""
    try:
        # Get the effective name for this sample (sample itself or its run tag)
        effective_name = sample
        if 'run_tag' in samples_df.columns:
            run_tag = samples_df.loc[sample, 'run_tag']
            if not pd.isna(run_tag) and run_tag != '':
                effective_name = run_tag
        
        # Check for final results
        final_results_exist = True
        
        # For paired-end samples
        if samples_df.loc[sample, 'read_type'] == 'paired':
            # Check if counts files exist
            paired_counts_all = os.path.join(config['results_dir'], effective_name, f"{effective_name}_counts_paired_all.txt")
            paired_counts_unique = os.path.join(config['results_dir'], effective_name, f"{effective_name}_counts_paired_unique.txt")

            # Check if RPKM files exist
            paired_rpkm_all = os.path.join(config['results_dir'], effective_name, f"{effective_name}_rpkm_paired_all.txt")
            paired_rpkm_unique = os.path.join(config['results_dir'], effective_name, f"{effective_name}_rpkm_paired_unique.txt")
            
            # Check if coverage files exist
            all_bw = os.path.join(config['results_dir'], effective_name, f"{effective_name}_all.bw")
            unique_bw = os.path.join(config['results_dir'], effective_name, f"{effective_name}_unique.bw")
            
            # Check if all required output files exist
            final_results_exist = (
                os.path.exists(paired_counts_all) and 
                os.path.exists(paired_counts_unique) and
                os.path.exists(paired_rpkm_all) and
                os.path.exists(paired_rpkm_unique) and
                os.path.exists(all_bw) and 
                os.path.exists(unique_bw)
            )
        else:  # single-end samples
            # Check if counts files exist
            single_counts_all = os.path.join(config['results_dir'], effective_name, f"{effective_name}_counts_single_all.txt")
            single_counts_unique = os.path.join(config['results_dir'], effective_name, f"{effective_name}_counts_single_unique.txt")

            # Check if RPKM files exist
            single_rpkm_all = os.path.join(config['results_dir'], effective_name, f"{effective_name}_rpkm_single_all.txt")
            single_rpkm_unique = os.path.join(config['results_dir'], effective_name, f"{effective_name}_rpkm_single_unique.txt")
            
            # Check if coverage files exist
            all_bw = os.path.join(config['results_dir'], effective_name, f"{effective_name}_all.bw")
            unique_bw = os.path.join(config['results_dir'], effective_name, f"{effective_name}_unique.bw")
            
            # Check if all required output files exist
            final_results_exist = (
                os.path.exists(single_counts_all) and 
                os.path.exists(single_counts_unique) and
                os.path.exists(single_rpkm_all) and
                os.path.exists(single_rpkm_unique) and
                os.path.exists(all_bw) and 
                os.path.exists(unique_bw)
            )
        
        # With strand_check on, a sample is complete only when its strand summary exists.
        # Otherwise a sample that was counted before the check was turned on would be skipped.
        if config.get("strand_check", False):
            strand_summary = os.path.join(config['results_dir'], effective_name, "strand", "strand_summary.tsv")
            final_results_exist = final_results_exist and os.path.exists(strand_summary)

        # With write_cram on, a sample is complete only when its CRAM files are one whole, checked
        # copy. Otherwise a sample that was finished before write_cram was turned on, or whose copy
        # was stopped, would be skipped.
        if config.get("write_cram", False) and final_results_exist:
            folder = os.path.join(config['results_dir'], effective_name)
            final_results_exist = not find_finished_cram_problems(folder, effective_name)

        return final_results_exist
    except Exception as e:
        print(f"Error checking if sample {sample} is completed: {str(e)}")
        return False
