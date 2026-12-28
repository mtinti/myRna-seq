"""
RNA-seq Snakemake Pipeline - Modular Implementation with Run Tag Support
Main workflow file that selectively includes rule modules based on sample types
"""
import os
import pandas as pd
import sys
from snakemake.workflow import workflow

# Import utility functions from lib directory
sys.path.insert(0, os.path.join(os.path.dirname(workflow.snakefile), "rules"))
from sample_utils import (
    ensure_directories_exist,
    copy_reference_files,
    load_samples,
    validate_reference_inputs,
    validate_strand_settings,
    validate_cram_settings,
    is_sample_completed,
    find_partial_groups,
    describe_partial_groups,
    describe_unknown_run_tag,
    find_kept_merges_of_other_samples,
    describe_kept_merges,
    find_kept_counts_of_another_strandedness,
    describe_kept_counts,
    find_finished_counts_of_another_strandedness,
    describe_finished_counts,
    get_min_mapping_quality,
    find_counts_of_another_quality,
    describe_counts_of_another_quality,
    describe_results_of_other_options,
    describe_results_of_another_annotation,
    describe_results_of_another_quality,
    get_strand_table_names,
    find_broken_strand_folders,
    describe_broken_strand_folders,
    find_strand_folders_of_an_earlier_copy,
    describe_strand_folders_of_an_earlier_copy,
    find_broken_cram_files,
    describe_broken_cram_files,
    find_cram_files_to_keep,
    describe_cram_files_to_keep,
    describe_old_bam_files,
    describe_reads_not_compared,
    find_results_with_samples_not_listed,
    describe_results_with_samples_not_listed,
    describe_index_that_cannot_be_written,
    describe_one_folder_for_both,
    describe_fasta_that_the_cleanup_removes,
    describe_results_that_the_cleanup_removes,
    describe_names_that_share_a_folder,
    get_sample_lines,
    shorten_path,
    describe_finished_groups_of_other_samples,
    find_counts_of_another_annotation,
    make_annotation_check,
    get_result_tables,
    get_kept_tables,
    make_kept_counts_again,
    describe_kept_counts_of_finished_results,
    get_staged_annotation,
    AnnotationNotCopied,
)
from count_annotation import AnnotationNotRead
from bowtie2_options import (
    validate_bowtie2_options,
    find_kept_alignments_of_other_options,
    describe_kept_alignments,
    find_results_of_other_options
)

# Import configuration
configfile: "config.yaml"

# Set defaults for critical config values if not set
if 'processing_dir' not in config or config['processing_dir'] is None:
    config['processing_dir'] = "processing"
    print(f"Warning: processing_dir not set in config, using default: {config['processing_dir']}")

if 'results_dir' not in config or config['results_dir'] is None:
    config['results_dir'] = "results"
    print(f"Warning: results_dir not set in config, using default: {config['results_dir']}")

if 'reference_fasta' not in config or config['reference_fasta'] in (None, ""):
    genome_index = config.get('genome_index')
    if genome_index:
        genome_index = os.path.expanduser(genome_index)
        if genome_index.lower().endswith('.fa'):
            derived_fasta = genome_index
        else:
            derived_fasta = f"{genome_index}.fa"

        config['reference_fasta'] = derived_fasta
        print(
            "reference_fasta not provided; using FASTA derived from genome_index: "
            f"{config['reference_fasta']}"
        )

    if 'reference_fasta' not in config or config['reference_fasta'] in (None, ""):
        raise ValueError(
            "reference_fasta must be set in config.yaml or provided via --config. "
            "You may also supply genome_index pointing to the FASTA prefix (without the .fa extension)."
        )

if not str(config['reference_fasta']).lower().endswith('.fa'):
    raise ValueError(
        "reference_fasta must point to a file ending in .fa. "
        f"Received: {config['reference_fasta']}"
    )

if 'gtf_file' not in config or config['gtf_file'] is None:
    raise ValueError("gtf_file must be set in config.yaml")

if 'samples_csv' not in config or config['samples_csv'] is None:
    raise ValueError("samples_csv must be set in config.yaml")

if 'selected_samples' not in config:
    config['selected_samples'] = []

# Set global resource limits
if "max_resources" in config:
    for resource, limit in config["max_resources"].items():
        workflow.global_resources[resource] = limit

# Expand environment variables in config
for key, value in config.items():
    if isinstance(value, str) and value.startswith('$'):
        env_var = value[1:]
        if env_var in os.environ:
            config[key] = os.environ[env_var]
            print(f"Expanded environment variable in config['{key}']: {value} -> {config[key]}")
        else:
            print(f"Warning: Environment variable '{env_var}' not found. Using '{value}' as literal value.")

# Validate reference inputs
try:
    validate_reference_inputs(config)
except (FileNotFoundError, ValueError) as e:
    print(e)
    sys.exit(1)  # Exit with an error code

# Validate the strand settings. Config files written before these keys existed keep
# working: a missing key means unstranded counting and no strand check.
try:
    validate_strand_settings(config)
except ValueError as e:
    print(e)
    sys.exit(1)  # Exit with an error code

# Validate write_cram. A config file without the key keeps working: no CRAM is written.
try:
    validate_cram_settings(config)
except ValueError as e:
    print(e)
    sys.exit(1)  # Exit with an error code

# Validate bowtie2_options. The value becomes a part of shell commands, so no rule reads it before this check.
# A config file without the key keeps working: bowtie2 aligns with --very-sensitive-local.
try:
    validate_bowtie2_options(config)
except ValueError as e:
    print(e)
    sys.exit(1)  # Exit with an error code

# Helper function to get results path (needed for is_sample_completed before including common.smk)
def get_results_path(*args):
    """Get a path within the results directory specified in config"""
    return os.path.join(config['results_dir'], *args)

def get_processing_path(*args):
    """Get a path within the processing directory specified in config"""
    return os.path.join(config['processing_dir'], *args)

# Load sample data - this must happen before rule parsing
SAMPLES_DF, RUN_TAG_SAMPLES, RUN_TAGS, EFFECTIVE_SAMPLES = load_samples(config)

def stop_workflow(message):
    """Print the message to the error stream and end the workflow with exit code 1"""
    print(message, file=sys.stderr)
    sys.exit(1)

PRINTED_NOTES = []

def stop_on_cram_files_to_keep(run_tags, asked_by_name=False):
    """Stop when the results of a run tag hold a CRAM file that this run must not replace or stand next to.

    When this run may replace the CRAM file and its reads could not be compared, the function prints one line that says so.
    It also prints one line for a BAM file of an earlier run that stays next to the new results.
    The start and check_results_to_replace call this function, as they call stop_on_kept_files.
    """
    cram_files = find_cram_files_to_keep(config, run_tags, SAMPLES_DF, RUN_TAG_SAMPLES)
    if cram_files:
        stop_workflow(describe_cram_files_to_keep(config, cram_files, asked_by_name))
    for line in [*describe_reads_not_compared(config, run_tags, SAMPLES_DF, RUN_TAG_SAMPLES), *describe_old_bam_files(config, run_tags)]:
        # Snakemake calls check_results_to_replace more than once.
        if line not in PRINTED_NOTES:
            print(line)
            PRINTED_NOTES.append(line)

def stop_on_results_of_more_samples(run_tags, asked_by_name=False):
    """Stop when the results of a run tag hold samples that the sample sheet does not list for it.

    The start and check_results_to_replace call this function, as they call stop_on_kept_files.
    """
    results = find_results_with_samples_not_listed(config, run_tags, RUN_TAG_SAMPLES)
    if results:
        stop_workflow(describe_results_with_samples_not_listed(config, results, asked_by_name))

def stop_on_results_of_other_options(run_tags):
    """Stop when the results of a run tag come from an alignment with other bowtie2_options than this run asks for.

    The start and check_results_to_replace call this function, as they call stop_on_kept_files. The start also
    gives it the finished run tags. The workflow skips those, so the results would mix alignments of both kinds.
    """
    results = find_results_of_other_options(config, run_tags, SAMPLES_DF, RUN_TAG_SAMPLES)
    if results:
        stop_workflow(describe_results_of_other_options(config, results, list(RUN_TAG_SAMPLES), SAMPLES_DF, RUN_TAG_SAMPLES))

def stop_on_results_of_another_quality(run_tags):
    """Stop when the unique counts in the results of a run tag were made with another min_mapping_quality than this run asks for.

    The start gives it the finished run tags too. The workflow skips those, so one set of results would mix two thresholds.
    """
    counts = find_counts_of_another_quality(config, config["results_dir"], run_tags, SAMPLES_DF, RUN_TAG_SAMPLES)
    if counts:
        stop_workflow(describe_results_of_another_quality(config, counts, list(RUN_TAG_SAMPLES), SAMPLES_DF, RUN_TAG_SAMPLES))

def stop_on_results_of_another_annotation(run_tags):
    """Stop when the counts in the results of a run tag were made with another annotation than this run uses.

    The start gives it the finished run tags too, as for the threshold. Without gffread the start reads a GFF
    file from the conversion that an earlier run kept. When nothing proves that this conversion belongs to the
    GFF file, Snakemake converts again, and the rule prepare_annotation then compares the results.
    """
    try:
        counts = find_counts_of_another_annotation(ANNOTATION_CHECK, get_result_tables(config, run_tags, SAMPLES_DF, RUN_TAG_SAMPLES))
    except AnnotationNotRead as error:
        print(f"Note: The start did not compare the finished results with the annotation, because {error}. "
              "If this run converts the annotation, it compares them after the conversion, before it counts reads or copies results. "
              "If it does not, for example because all samples are finished, they are not compared. "
              "To compare them at the start, make gffread available where you start Snakemake.")
        return
    if counts:
        stop_workflow(describe_results_of_another_annotation(config, counts, list(RUN_TAG_SAMPLES), SAMPLES_DF, RUN_TAG_SAMPLES))

def stop_on_kept_counts_for_finished_results(run_tag):
    """Stop when a copy would replace finished results with kept counts that do not fit the annotation of this run.

    check_results_to_replace in results.smk calls this function for a run tag that the user asks for by name. The
    counts of a run tag to process are made again. No rule makes those of a finished run tag again.
    """
    if run_tag in EFFECTIVE_SAMPLES_TO_PROCESS:
        return
    try:
        counts = find_counts_of_another_annotation(ANNOTATION_CHECK, get_kept_tables(config, [run_tag], SAMPLES_DF, RUN_TAG_SAMPLES))
    except AnnotationNotRead as error:
        folder = get_processing_path(run_tag)
        reason = f"The workflow cannot compare the count tables in {folder} with this annotation, because {error}."
    else:
        if not counts:
            return
        table, gene, _number = counts[run_tag]
        reason = f"The count table {table} was made with another annotation. For example, {gene} differs."
    stop_workflow(describe_kept_counts_of_finished_results(config, run_tag, reason))

def stop_on_kept_files(run_tags):
    """Stop when files of an earlier run in the processing folder do not fit the run tags.

    Without usable records Snakemake would copy these files as they are, and the sample marker would
    name other samples, another strandedness or other options of bowtie2, or the unique counts would have
    another threshold than the settings say. The start calls this function for the run tags to
    process. check_results_to_replace in results.smk calls it for a run tag that the user asks for by name.
    """
    kept_merges = find_kept_merges_of_other_samples(config, run_tags, RUN_TAG_SAMPLES)
    if kept_merges:
        stop_workflow(describe_kept_merges(config, kept_merges, RUN_TAG_SAMPLES))
    kept_counts = find_kept_counts_of_another_strandedness(config, run_tags, SAMPLES_DF, RUN_TAG_SAMPLES)
    if kept_counts:
        stop_workflow(describe_kept_counts(config, kept_counts))
    kept_alignments = find_kept_alignments_of_other_options(config, run_tags, SAMPLES_DF, RUN_TAG_SAMPLES)
    if kept_alignments:
        stop_workflow(describe_kept_alignments(config, kept_alignments))
    kept_quality = find_counts_of_another_quality(config, config["processing_dir"], run_tags, SAMPLES_DF, RUN_TAG_SAMPLES)
    if kept_quality:
        stop_workflow(describe_kept_counts(config, describe_counts_of_another_quality(kept_quality),
                                           f"min_mapping_quality {get_min_mapping_quality(config)}"))

ANNOTATION_CHECK = make_annotation_check(config)

# The checks of the samples and of earlier files run only in the main process. Snakemake reads this
# file again in the process of some jobs, while other jobs replace the files that the checks read.
if workflow.is_main_process:
    partial_groups = find_partial_groups(config, RUN_TAG_SAMPLES)
    if partial_groups:
        stop_workflow(describe_partial_groups(partial_groups))
    one_folder = describe_one_folder_for_both(config)
    if one_folder:
        stop_workflow(one_folder)
    for describe_loss in (describe_fasta_that_the_cleanup_removes, describe_results_that_the_cleanup_removes):
        loss = describe_loss(config, RUN_TAG_SAMPLES)
        if loss:
            stop_workflow(loss)
    shared_folders = describe_names_that_share_a_folder(config)
    if shared_folders:
        stop_workflow(shared_folders)

# Determine which samples to process
all_samples = list(SAMPLES_DF.index) if not SAMPLES_DF.empty else []
completed_samples = [s for s in all_samples if is_sample_completed(config, s, SAMPLES_DF)]

# Filter out completed samples
SAMPLES = [s for s in all_samples if s not in completed_samples]

# Create RUN_TAGS_TO_PROCESS - only run tags that have at least one sample to process
RUN_TAGS_TO_PROCESS = []
for run_tag in RUN_TAGS:
    samples = RUN_TAG_SAMPLES[run_tag]
    if any(s in SAMPLES for s in samples):
        RUN_TAGS_TO_PROCESS.append(run_tag)

# EFFECTIVE_SAMPLES_TO_PROCESS is the list of run tags and standalone samples to process
EFFECTIVE_SAMPLES_TO_PROCESS = []
for sample in SAMPLES:
    if 'run_tag' in SAMPLES_DF.columns:
        run_tag = SAMPLES_DF.loc[sample, 'run_tag']
        if pd.isna(run_tag) or run_tag == '':
            EFFECTIVE_SAMPLES_TO_PROCESS.append(sample)
        elif run_tag not in EFFECTIVE_SAMPLES_TO_PROCESS:
            EFFECTIVE_SAMPLES_TO_PROCESS.append(run_tag)
    else:
        EFFECTIVE_SAMPLES_TO_PROCESS.append(sample)

if workflow.is_main_process:
    # This check comes first. The ways out of the checks below then lead to no stop because of the annotation.
    stop_on_results_of_another_annotation(list(RUN_TAG_SAMPLES))
    # Results of an earlier run that this run would replace. The rule all takes its run tags from
    # the same list. A target name can add a finished run tag, and check_results_to_replace in results.smk
    # checks that one. This check comes before those of the processing folder, because the user may
    # go on with the old strandedness and then needs the kept files.
    finished_counts = find_finished_counts_of_another_strandedness(
        config, EFFECTIVE_SAMPLES_TO_PROCESS, SAMPLES_DF, RUN_TAG_SAMPLES
    )
    if finished_counts:
        stop_workflow(describe_finished_counts(
            config, finished_counts, EFFECTIVE_SAMPLES_TO_PROCESS, SAMPLES_DF, RUN_TAG_SAMPLES))
    stop_on_results_of_other_options(list(RUN_TAG_SAMPLES))
    stop_on_results_of_another_quality(list(RUN_TAG_SAMPLES))
    stop_on_kept_files(EFFECTIVE_SAMPLES_TO_PROCESS)
    # Snakemake sees that a strand summary exists and would not make the files next to it again.
    if config["strand_check"]:
        broken_folders = find_broken_strand_folders(config, SAMPLES_DF, RUN_TAG_SAMPLES)
        if broken_folders:
            stop_workflow(describe_broken_strand_folders(config, broken_folders))
        earlier_folders = find_strand_folders_of_an_earlier_copy(config, RUN_TAG_SAMPLES)
        if earlier_folders:
            stop_workflow(describe_strand_folders_of_an_earlier_copy(config, earlier_folders))
    # The report in the results exists, so Snakemake would not make the CRAM files next to it again.
    if config["write_cram"]:
        broken_cram_files = find_broken_cram_files(config, RUN_TAG_SAMPLES)
        if broken_cram_files:
            stop_workflow(describe_broken_cram_files(config, broken_cram_files))
    stop_on_cram_files_to_keep(EFFECTIVE_SAMPLES_TO_PROCESS)
    stop_on_results_of_more_samples(EFFECTIVE_SAMPLES_TO_PROCESS)
    if config["write_cram"] and EFFECTIVE_SAMPLES_TO_PROCESS:
        index_problem = describe_index_that_cannot_be_written(config)
        if index_problem:
            stop_workflow(index_problem)
    finished_run_tags = [run_tag for run_tag in RUN_TAG_SAMPLES if run_tag not in EFFECTIVE_SAMPLES_TO_PROCESS]
    for line in describe_finished_groups_of_other_samples(config, finished_run_tags, SAMPLES_DF, RUN_TAG_SAMPLES):
        print(line)

# Initialize the directory structure. The checks above come first, so a refused run writes nothing.
try:
    ensure_directories_exist(config)
    copy_reference_files(config)
    if workflow.is_main_process:
        make_kept_counts_again(config, ANNOTATION_CHECK, EFFECTIVE_SAMPLES_TO_PROCESS, SAMPLES_DF, RUN_TAG_SAMPLES)
except AnnotationNotCopied as e:
    # The processing folder can hold another annotation, and the rules would count with it.
    stop_workflow(str(e))
except Exception as e:
    print(f"Error during initialization: {str(e)}")
    # Set default paths if there was an error
    if "processing_genome_index" not in config:
        fasta_name = os.path.splitext(os.path.basename(config["reference_fasta"]))[0]
        config["processing_genome_index"] = os.path.join(config['processing_dir'], 'reference', fasta_name)
    if "processing_annotation_source" not in config:
        config["processing_annotation_source"] = get_staged_annotation(config)[0]
    if "processing_gtf_file" not in config:
        config["processing_gtf_file"] = get_staged_annotation(config)[1]
    if "processing_reference_fasta" not in config:
        config["processing_reference_fasta"] = os.path.join(
            config['processing_dir'], 'reference', os.path.basename(config["reference_fasta"]) or "reference.fa"
        )

# Categorize samples by type
PAIRED_LOCAL_SAMPLES = [s for s in SAMPLES if (SAMPLES_DF.loc[s, 'read_type'] == 'paired') and (SAMPLES_DF.loc[s, 'source_type'] == 'local')]
PAIRED_FTP_SAMPLES = [s for s in SAMPLES if (SAMPLES_DF.loc[s, 'read_type'] == 'paired') and (SAMPLES_DF.loc[s, 'source_type'] == 'ftp')]
SRA_PAIRED_SAMPLES = [s for s in SAMPLES if (SAMPLES_DF.loc[s, 'read_type'] == 'paired') and (SAMPLES_DF.loc[s, 'source_type'] == 'sra_paired')]
SINGLE_LOCAL_SAMPLES = [s for s in SAMPLES if (SAMPLES_DF.loc[s, 'read_type'] == 'single') and (SAMPLES_DF.loc[s, 'source_type'] == 'local')]
SINGLE_FTP_SAMPLES = [s for s in SAMPLES if (SAMPLES_DF.loc[s, 'read_type'] == 'single') and (SAMPLES_DF.loc[s, 'source_type'] == 'ftp')]
NANOPORE_LOCAL_SAMPLES = [s for s in SAMPLES if (SAMPLES_DF.loc[s, 'read_type'] == 'nanopore') and (SAMPLES_DF.loc[s, 'source_type'] == 'local')]
NANOPORE_FTP_SAMPLES = [s for s in SAMPLES if (SAMPLES_DF.loc[s, 'read_type'] == 'nanopore') and (SAMPLES_DF.loc[s, 'source_type'] == 'ftp')]

# Print sample categorization
print(f"Paired-end, local samples: {len(PAIRED_LOCAL_SAMPLES)}")
print(f"Paired-end, FTP samples: {len(PAIRED_FTP_SAMPLES)}")
print(f"Paired-end, SRA samples: {len(SRA_PAIRED_SAMPLES)}")
print(f"Single-end, local samples: {len(SINGLE_LOCAL_SAMPLES)}")
print(f"Single-end, FTP samples: {len(SINGLE_FTP_SAMPLES)}")
print(f"Nanopore, local samples: {len(NANOPORE_LOCAL_SAMPLES)}")
print(f"Nanopore, FTP samples: {len(NANOPORE_FTP_SAMPLES)}")
print(f"Run tags to process: {len(RUN_TAGS_TO_PROCESS)}")
print(f"Effective samples to process: {len(EFFECTIVE_SAMPLES_TO_PROCESS)}")

# Cache sample availability flags for conditional module includes
HAS_LOCAL_PAIRED = bool(PAIRED_LOCAL_SAMPLES)
HAS_FTP_PAIRED = bool(PAIRED_FTP_SAMPLES)
HAS_SRA_PAIRED = bool(SRA_PAIRED_SAMPLES)
HAS_SINGLE_LOCAL = bool(SINGLE_LOCAL_SAMPLES)
HAS_SINGLE_FTP = bool(SINGLE_FTP_SAMPLES)
HAS_NANOPORE_LOCAL = bool(NANOPORE_LOCAL_SAMPLES)
HAS_NANOPORE_FTP = bool(NANOPORE_FTP_SAMPLES)
HAS_SINGLE_SHORT = HAS_SINGLE_LOCAL or HAS_SINGLE_FTP
HAS_NANOPORE = HAS_NANOPORE_LOCAL or HAS_NANOPORE_FTP
HAS_REMOTE_PAIRED = HAS_FTP_PAIRED or HAS_SRA_PAIRED

# Create a logger function that only prints at startup but not during DAG building
verbose_logging_done = False

# The onstart handler will run once before execution, but after DAG building
onstart:
    global verbose_logging_done
    
    print("RNA-seq pipeline starting...")
    
    # Print information about samples
    if completed_samples:
        print(f"Skipping {len(completed_samples)} already completed samples: {', '.join(completed_samples)}")
    
    if SAMPLES:
        print(f"Processing {len(SAMPLES)} samples: {', '.join(SAMPLES)}")
    else:
        print("Warning: No samples to process!")
    
    # Print information about run tags
    if RUN_TAGS_TO_PROCESS:
        print(f"Processing {len(RUN_TAGS_TO_PROCESS)} run tags:")
        for run_tag in RUN_TAGS_TO_PROCESS:
            print(f"  {run_tag}: {len(RUN_TAG_SAMPLES[run_tag])} samples - {', '.join(RUN_TAG_SAMPLES[run_tag])}")
    
    verbose_logging_done = True

# Include common functions
include: "rules/common.smk"

# Prepare annotation for downstream steps (convert GFF->GTF, validate feature/attribute)
include: "rules/processing/prepare_annotation.smk"

# Build Bowtie2 indexes from the staged reference FASTA
include: "rules/processing/build_bowtie_index.smk"

# Determine which run tags are non-nanopore for certain steps
NON_NANOPORE_EFFECTIVE_SAMPLES = [rt for rt in EFFECTIVE_SAMPLES_TO_PROCESS if not is_nanopore(rt)]
HAS_NON_NANOPORE_EFFECTIVE = bool(NON_NANOPORE_EFFECTIVE_SAMPLES)
HAS_PAIRED_EFFECTIVE = any(is_paired_end(run_tag) for run_tag in EFFECTIVE_SAMPLES_TO_PROCESS)
HAS_SINGLE_NON_NANO_EFFECTIVE = any(
    is_single_end(run_tag) and not is_nanopore(run_tag) for run_tag in EFFECTIVE_SAMPLES_TO_PROCESS
)
HAS_SINGLE_OR_NANO_EFFECTIVE = any(
    is_single_end(run_tag) or is_nanopore(run_tag) for run_tag in EFFECTIVE_SAMPLES_TO_PROCESS
)
HAS_PAIRED_NON_NANO_EFFECTIVE = any(
    is_paired_end(run_tag) and not is_nanopore(run_tag) for run_tag in EFFECTIVE_SAMPLES_TO_PROCESS
)

# Conditionally include rules based on sample types using cached predicates
conditional_modules = [
    ("rules/acquisition/local_paired.smk", HAS_LOCAL_PAIRED),
    ("rules/acquisition/ftp_paired.smk", HAS_FTP_PAIRED),
    ("rules/acquisition/sra_paired.smk", HAS_SRA_PAIRED),
    (
        "rules/acquisition/local_single.smk",
        HAS_SINGLE_LOCAL or HAS_NANOPORE_LOCAL,
    ),
    (
        "rules/acquisition/ftp_single.smk",
        HAS_SINGLE_FTP or HAS_NANOPORE_FTP,
    ),
    ("rules/checksum/paired_checksum.smk", HAS_LOCAL_PAIRED or HAS_FTP_PAIRED),
    ("rules/checksum/single_checksum.smk", HAS_SINGLE_SHORT or HAS_NANOPORE),
    (
        "rules/fastp/paired_fastp.smk",
        HAS_LOCAL_PAIRED or HAS_REMOTE_PAIRED,
    ),
    ("rules/fastp/single_fastp.smk", HAS_SINGLE_SHORT),
    (
        "rules/alignment/paired_align.smk",
        HAS_LOCAL_PAIRED or HAS_REMOTE_PAIRED,
    ),
    ("rules/alignment/single_align.smk", HAS_SINGLE_SHORT),
    ("rules/alignment/nanopore_align.smk", HAS_NANOPORE),
    ("rules/processing/mark_duplicates.smk", HAS_NON_NANOPORE_EFFECTIVE),
    ("rules/qc/paired_rnaseq.smk", HAS_PAIRED_NON_NANO_EFFECTIVE),
    ("rules/qc/single_rnaseq.smk", HAS_SINGLE_NON_NANO_EFFECTIVE),
    ("rules/coverage/paired_coverage.smk", HAS_PAIRED_EFFECTIVE),
    ("rules/coverage/single_coverage.smk", HAS_SINGLE_OR_NANO_EFFECTIVE),
    ("rules/counting/paired_counts.smk", HAS_PAIRED_EFFECTIVE),
    ("rules/counting/single_counts.smk", HAS_SINGLE_OR_NANO_EFFECTIVE),
    ("rules/counting/rpkm.smk", HAS_PAIRED_EFFECTIVE or HAS_SINGLE_OR_NANO_EFFECTIVE),
    (
        "rules/counting/strand_check.smk",
        config["strand_check"] and (HAS_PAIRED_EFFECTIVE or HAS_SINGLE_OR_NANO_EFFECTIVE),
    ),
    (
        "rules/processing/write_cram.smk",
        config["write_cram"] and (HAS_PAIRED_EFFECTIVE or HAS_SINGLE_OR_NANO_EFFECTIVE),
    ),
]

for module, should_include in conditional_modules:
    if should_include:
        include: module

# Modules that are always required
include: "rules/processing/merge_bams.smk"
include: "rules/qc/bam_qc.smk"
include: "rules/benchmarks.smk"
include: "rules/results.smk"

# Define target files outside the rule
FINAL_RESULTS = get_results_path("copy_complete_all.txt") if EFFECTIVE_SAMPLES_TO_PROCESS else []
SAMPLE_CLEANUPS = expand(get_results_path("{run_tag}/sample_cleanup_complete.txt"), run_tag=EFFECTIVE_SAMPLES_TO_PROCESS) if EFFECTIVE_SAMPLES_TO_PROCESS else []

rule all:
    input:
        # Only need to wait for results copying completion
        # Cleanup happens as part of the copy_results rule now
        get_results_path("copy_complete_all.txt") if EFFECTIVE_SAMPLES_TO_PROCESS else [],
        # The marker of each run tag to process, so that an old project marker cannot hide a new sample
        expand(get_results_path("{run_tag}/copy_complete.txt"), run_tag=EFFECTIVE_SAMPLES_TO_PROCESS),
        # The strand summary of each run tag to process, so that old markers cannot hide a missing one
        get_strand_summary_results(EFFECTIVE_SAMPLES_TO_PROCESS),
        # The CRAM report of each run tag to process, for the same reason
        get_cram_report_results(EFFECTIVE_SAMPLES_TO_PROCESS)

# Define the complete workflow steps for logging
workflow_steps = [
    "01 - Input Handling",
    "02 - Checksum Verification",
    "03 - Quality Filtering",
    "04 - Genome Alignment",
    "05 - BAM Merging by Run Tag",
    "06 - Mark Duplicates",
    "07 - BAM Quality Control",
    "08 - Coverage Tracks",
    "09 - Feature Counting",
    "10 - RPKM Calculation",
    "11 - Benchmark Analysis",
    "12 - Copy Results"
]

onsuccess:
    print("RNA-seq pipeline completed successfully!")
    print(f"Completed steps: {', '.join(workflow_steps)}")
    print(f"Results are available in: {config['results_dir']}")
    
    # Check for cleanup configuration
    if config.get("cleanup_processing", False):
        print("Processing directories have been cleaned up")
    else:
        print("Processing directories were preserved (cleanup_processing=False)")
        print(f"Intermediate files are available in: {config['processing_dir']}")

onerror:
    print("RNA-seq pipeline encountered an error.")
    print("Check the log files in the processing directory for details.")
    print("You can resume the pipeline with --keep-going to continue from where it left off.")
