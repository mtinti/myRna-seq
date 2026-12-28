"""
Prepare the annotation for downstream rules.

* If the user supplies a GFF/GFF3 annotation, convert it to GTF via gffread.
* Validate that the configured feature and attribute exist in the final GTF.
"""

import os
from pathlib import Path

from sample_utils import (
    describe_results_of_another_annotation, find_counts_of_another_annotation, get_annotation_flag, get_result_tables, make_annotation_check,
    validate_feature_attribute,
)

ANNOTATION_SOURCE = config["processing_annotation_source"]
ANNOTATION_GTF = config["processing_gtf_file"]
VALIDATION_FLAG = get_annotation_flag(ANNOTATION_GTF)
ANNOTATION_NEEDS_CONVERSION = ANNOTATION_SOURCE != ANNOTATION_GTF
# The start gives the copied annotation the current time when it must be converted again. Snakemake ignores a newer
# time when it knows the content of a small file, but it converts again when this parameter changes.
ANNOTATION_TIME = os.stat(ANNOTATION_SOURCE).st_mtime_ns if os.path.exists(ANNOTATION_SOURCE) else 0


def _validate(gtf_path, feature_type=None, attribute_type=None):
    validate_feature_attribute(
        gtf_path,
        feature_type or config.get("feature_type"),
        attribute_type or config.get("attribute_type"),
    )


def _check_results(gtf_path):
    """Stop when the results hold counts of another annotation. The start could not compare them without gffread."""
    run_tags = list(RUN_TAG_SAMPLES)
    sheet = (SAMPLES_DF, RUN_TAG_SAMPLES)
    counts = find_counts_of_another_annotation(make_annotation_check(config, gtf_path), get_result_tables(config, run_tags, *sheet))
    if counts:
        raise ValueError(describe_results_of_another_annotation(config, counts, run_tags, *sheet, started=True))


if ANNOTATION_NEEDS_CONVERSION:
    rule prepare_annotation:
        input:
            source=ANNOTATION_SOURCE,
        output:
            gtf=ANNOTATION_GTF,
            flag=VALIDATION_FLAG,
        params:
            feature_type=lambda wildcards: config.get("feature_type"),
            attribute_type=lambda wildcards: config.get("attribute_type"),
            copied_at=ANNOTATION_TIME,
        threads:
            1
        conda:
            "../../envs/gffread.yaml"
        singularity:
            config.get("singularity_image", "")
        run:
            shell("mkdir -p $(dirname {output.gtf})")
            shell("gffread {input.source} -T -o {output.gtf}")
            _validate(output.gtf, params.feature_type, params.attribute_type)
            _check_results(output.gtf)
            Path(output.flag).touch()
else:
    rule prepare_annotation:
        input:
            gtf=ANNOTATION_GTF,
        output:
            flag=VALIDATION_FLAG,
        params:
            feature_type=lambda wildcards: config.get("feature_type"),
            attribute_type=lambda wildcards: config.get("attribute_type"),
        threads:
            1
        run:
            _validate(input.gtf, params.feature_type, params.attribute_type)
            Path(output.flag).touch()
