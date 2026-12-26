#!/bin/bash
# Strand test: runs the whole pipeline on the synthetic data of this folder with
# strandedness 0, 1 and 2 and compares every count table with expected_counts.tsv.
#
#   bash tests/test_strand/run_strand_test.sh [options for snakemake, for example --use-conda]
#
# The run with strandedness 0 has strand_check off, the runs with 1 and 2 have it on.
# Before the three runs the script checks the two settings without a pipeline run and
# checks that the workflow stops on a strandedness that featureCounts does not know.
#
# The output goes to tests/test_strand/test_out, or to the folder in STRAND_TEST_OUT.
# Exit code 0: every check passed. 1: at least one check failed.

set -uo pipefail
cd "$(dirname "$0")/../.."

OUT=${STRAND_TEST_OUT:-tests/test_strand/test_out}
PYTHON=${PYTHON:-python3}
failed=0
rm -rf "$OUT"
mkdir -p "$OUT"

run_pipeline() { # <strandedness> <strand_check> <snakemake options...>
    local strandedness=$1 strand_check=$2
    shift 2
    snakemake --cores 4 "$@" --config \
        processing_dir="$OUT/s$strandedness/processing" \
        results_dir="$OUT/s$strandedness/results" \
        benchmark_dir="$OUT/s$strandedness/benchmarks" \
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

if (( failed )); then
    echo "Strand test: FAILED"
    exit 1
fi
echo "Strand test: passed"
