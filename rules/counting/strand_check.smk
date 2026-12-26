"""
Rule for the summary of the strand check.
The Snakefile includes this file only when strand_check is true.
The two count tables of the check come from the rules featurecounts_paired_strand_check
and featurecounts_single_strand_check.
"""


def get_strand_check_table_summary(wildcards, strand_value):
    """Return the featureCounts summary of the strand check table made with -s strand_value"""
    run_tag = wildcards.run_tag
    kind = get_count_kind(run_tag)
    return get_processing_path(
        f"{run_tag}/strand/{run_tag}_counts_{kind}_all_s{strand_value}.txt.summary"
    )


# Rule to write the strand summary of a run tag: reads assigned with -s 1 and with -s 2,
# the share assigned with -s 2, and a call for the library
rule strand_check_summary:
    input:
        sense = lambda wildcards: get_strand_check_table_summary(wildcards, 1),
        antisense = lambda wildcards: get_strand_check_table_summary(wildcards, 2)
    output:
        summary = get_processing_path("{run_tag}/strand/strand_summary.tsv")
    log:
        get_processing_path("{run_tag}/logs/strand_check_summary.log")
    script:
        "../scripts/strand_summary.py"
