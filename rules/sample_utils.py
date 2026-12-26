"""
Utility functions for sample handling in the RNA-seq pipeline.
"""
import gzip
import os
import pandas as pd
import shutil
import stat

from count_strandedness import (
    MISSING, UNCLEAR, describe_count_table, find_count_table_problems, read_main_count_tables,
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

    annotation_basename = os.path.basename(src_gtf_file)
    annotation_stem, annotation_ext = os.path.splitext(annotation_basename)
    if annotation_stem.endswith(".gff"):
        annotation_stem = os.path.splitext(annotation_stem)[0]

    target_annotation_source = os.path.join(target_dir, annotation_basename)
    if annotation_ext.lower() in (".gff", ".gff3"):
        target_gtf_file = os.path.join(target_dir, f"{annotation_stem}.gtf")
    else:
        target_gtf_file = target_annotation_source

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

    # Copy annotation if it doesn't exist or if source is newer
    needs_annotation_copy = False
    if not os.path.exists(target_annotation_source):
        needs_annotation_copy = True
    elif os.path.getmtime(src_gtf_file) > os.path.getmtime(target_annotation_source):
        needs_annotation_copy = True
        print(f"Source annotation is newer than cached copy, updating...")

    if needs_annotation_copy:
        print(f"Copying annotation file from {src_gtf_file} to {target_annotation_source}")
        try:
            shutil.copy2(src_gtf_file, target_annotation_source)
        except Exception as e:
            print(f"Warning: Failed to copy annotation file: {e}")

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

def describe_kept_counts(config, kept_counts):
    """Return the message for kept count tables that were not made with the requested strandedness"""
    lines = [f"ERROR: Cannot reuse the counts of these run tags: {join_names(kept_counts)}."]
    lines.append(f"This run asks for strandedness {config['strandedness']}.")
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
            folder = os.path.join(config['results_dir'], str(run_tag))
            lacks_strand_check = config["strand_check"] and not os.path.exists(os.path.join(folder, "strand", "strand_summary.tsv"))
            old_values.setdefault((values.pop(), lacks_strand_check), []).append(run_tag)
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
    for (value, lacks_strand_check), tags in sorted(old_values.items()):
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
        elif lacks_strand_check:
            effect = "then adds the strand check and writes the other results again"
        else:
            effect = "then makes the missing results"
            # The rule all asks only for copy_complete.txt and the strand summary. When they exist,
            # Snakemake makes no other result of the run tag again.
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

        # With write_cram on, a sample is complete only when its CRAM, the index, the md5
        # sum and the report of the checks exist. Otherwise a sample that was finished
        # before write_cram was turned on would be skipped.
        if config.get("write_cram", False):
            for name in (f"{effective_name}.cram", f"{effective_name}.cram.crai",
                         f"{effective_name}.cram.md5", "cram_check.tsv"):
                cram_file = os.path.join(config['results_dir'], effective_name, name)
                final_results_exist = final_results_exist and os.path.exists(cram_file)

        return final_results_exist
    except Exception as e:
        print(f"Error checking if sample {sample} is completed: {str(e)}")
        return False
