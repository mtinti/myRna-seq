#!/bin/bash
# Strand test: runs the whole pipeline on the synthetic data of this folder with
# strandedness 0, 1 and 2 and compares every count table with expected_counts.tsv.
#
#   bash tests/test_strand/run_strand_test.sh [options for snakemake, for example --use-conda]
#
# The run with strandedness 0 has strand_check off, the runs with 1 and 2 have it on.
# A fourth run turns strand_check on for the results of the run with strandedness 0. After
# that, test_strand_tools.py checks partial selections and kept files of earlier runs.
# Before these runs the script checks the two settings without a pipeline run and
# checks that the workflow stops on a strandedness that featureCounts does not know.
#
# The output goes to tests/test_strand/test_out. The script empties that folder first. With
# STRAND_TEST_OUT the output goes to a new folder inside the folder that it names, and the
# script leaves everything else there as it is. A relative path starts at your folder.
# The pipeline runs in a copy of the workflow, so the .snakemake folder of the checkout stays
# as it is. With --use-conda the environments go to .snakemake/conda of the checkout, unless
# the options name another folder with --conda-prefix.
# Exit code 0: every check passed. 1: at least one check failed, or the test could not start.

set -uo pipefail
CALLER=$PWD
cd "$(dirname "$0")/../.." || exit 1
REPOSITORY=$PWD

if [[ -n "${STRAND_TEST_OUT:-}" ]]; then
    parent=$STRAND_TEST_OUT
    [[ "$parent" == /* ]] || parent=$CALLER/$parent
    mkdir -p "$parent" && OUT=$(mktemp -d "${parent%/}/strand_test.XXXXXX") && [[ -d "$OUT" ]] || {
        echo "Cannot make a folder for the output in $parent. Set STRAND_TEST_OUT to a folder that you can write to."
        exit 1
    }
else
    OUT=$REPOSITORY/tests/test_strand/test_out
    rm -rf "$OUT"
    mkdir -p "$OUT" || exit 1
fi
echo "Output folder: $OUT"

use_conda=0
own_prefix=0
for option in "$@"; do
    case "$option" in
        --use-conda) use_conda=1 ;;
        --conda-prefix | --conda-prefix=*) own_prefix=1 ;;
    esac
done
if (( use_conda && ! own_prefix )); then
    set -- --conda-prefix "$REPOSITORY/.snakemake/conda" "$@"
fi

# The output folders of this script and the work folders of run_probes.sh can be inside the
# checkout, also those of earlier runs. The copy leaves them out by their names.
mkdir "$OUT/workflow" || exit 1
tar --exclude='strand_test.??????' --exclude='strand_probes.??????' --exclude=test_out --exclude=__pycache__ \
    -cf - Snakefile config.yaml rules envs tests/test_strand | tar -C "$OUT/workflow" -xf - || exit 1
cd "$OUT/workflow" || exit 1

PYTHON=${PYTHON:-python3}
failed=0

run_pipeline() { # <strandedness> <strand_check> <snakemake options...>
    local strandedness=$1 strand_check=$2
    shift 2
    snakemake --cores 4 "$@" --config \
        processing_dir="../s$strandedness/processing" \
        results_dir="../s$strandedness/results" \
        benchmark_dir="../s$strandedness/benchmarks" \
        reference_fasta="tests/test_strand/genome/strand_genome.fa" \
        gtf_file="tests/test_strand/genome/strand_annotation.gtf" \
        samples_csv="tests/test_strand/samples_strand.csv" \
        strandedness="$strandedness" strand_check="$strand_check" \
        cleanup_processing='True' \
        cores_align=2 cores_coverage=2 cores_fastp=2 cores_featurecounts=2 \
        cores_flagstat=2 cores_nanopore_align=2 max_cores=2
}

echo "== Strand settings, without a pipeline run"
"$PYTHON" tests/test_strand/test_strand_settings.py || failed=1

echo "== The workflow stops at the start on strandedness 3"
if run_pipeline 3 False --dry-run "$@" > "$OUT/refused_strandedness.log" 2>&1; then
    echo "FAIL  the workflow accepted strandedness 3"
    failed=1
elif grep -q "Cannot count reads with strandedness set to 3" "$OUT/refused_strandedness.log"; then
    echo "PASS  the workflow stops and says which values strandedness takes"
else
    echo "FAIL  the workflow stopped on strandedness 3 without the message about strandedness"
    tail -n 20 "$OUT/refused_strandedness.log"
    failed=1
fi
if [[ -e "$OUT/s3" ]]; then
    echo "FAIL  the refused run left the folder $OUT/s3 behind"
    failed=1
else
    echo "PASS  the refused run made no output folder"
fi

for strandedness in 0 1 2; do
    strand_check=True
    check_option=--strand-check
    if [[ "$strandedness" == 0 ]]; then
        strand_check=False
        check_option=
    fi
    echo "== Pipeline run with strandedness $strandedness and strand_check $strand_check"
    if run_pipeline "$strandedness" "$strand_check" "$@" > "$OUT/snakemake_s$strandedness.log" 2>&1; then
        # shellcheck disable=SC2086
        "$PYTHON" tests/test_strand/check_strand_counts.py --results "$OUT/s$strandedness/results" \
            --strandedness "$strandedness" $check_option || failed=1
    else
        echo "FAIL  the pipeline run with strandedness $strandedness ended with an error"
        tail -n 40 "$OUT/snakemake_s$strandedness.log"
        failed=1
    fi
done

echo "== strand_check turned on for the finished results of the run with strandedness 0"
# With these triggers Snakemake decides as it does without records of the first run.
main_tables() { cat "$OUT"/s0/results/*/*_counts_*.txt; }
main_tables > "$OUT/main_tables_before.txt"
if run_pipeline 0 True --rerun-triggers mtime "$@" > "$OUT/snakemake_s0_strand_check.log" 2>&1; then
    "$PYTHON" tests/test_strand/check_strand_counts.py --results "$OUT/s0/results" --strandedness 0 --strand-check || failed=1
    if main_tables | cmp -s - "$OUT/main_tables_before.txt"; then
        echo "PASS  the main count tables stayed as they were"
    else
        echo "FAIL  the main count tables changed"
        failed=1
    fi
else
    echo "FAIL  the pipeline run that adds the strand check ended with an error"
    tail -n 40 "$OUT/snakemake_s0_strand_check.log"
    failed=1
fi
if ! run_pipeline 0 True --rerun-triggers mtime "$@" > "$OUT/snakemake_s0_third_run.log" 2>&1; then
    echo "FAIL  a third run with strand_check on ended with an error"
    tail -n 40 "$OUT/snakemake_s0_third_run.log"
    failed=1
elif grep -q "Effective samples to process: 0" "$OUT/snakemake_s0_third_run.log"; then
    echo "PASS  a third run with strand_check on has nothing to do"
else
    echo "FAIL  a third run with strand_check on processes finished samples again"
    failed=1
fi

echo "== Partial selections and kept files of earlier runs"
"$PYTHON" tests/test_strand/test_strand_tools.py "$@" || failed=1

if (( failed )); then
    echo "Strand test: FAILED"
    exit 1
fi
echo "Strand test: passed"
