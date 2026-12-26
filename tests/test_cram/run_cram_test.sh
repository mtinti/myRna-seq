#!/bin/bash
# CRAM test: runs the whole pipeline on the synthetic data of this folder with write_cram
# off and on, and compares every CRAM file with the reads and places that the data were
# made with.
#
#   bash tests/test_cram/run_cram_test.sh [options for snakemake, for example --use-conda]
#
# Steps:
#   1. The setting write_cram, without a pipeline run.
#   2. The workflow stops at the start on a value that is not true or false, and on
#      write_cram together with remove_duplicates.
#   3. Run "off":     write_cram not given, cleanup_processing on. No CRAM anywhere.
#   4. Run "kept":    write_cram on, copy_bam on, cleanup_processing off. CRAM and BAM in
#                     the results, every BAM still in the processing folder.
#   5. Run "cleaned": write_cram on, copy_bam off, cleanup_processing on. The CRAM is what
#                     is left of the alignment, and it holds every read.
#   6. A failed check keeps the BAM: the CRAM of one sample of run "kept" is cut short,
#      and the workflow runs again with cleanup_processing on.
#   7. The remedy that the message gives: the folder of the damaged CRAM is removed and
#      the workflow runs again. It writes a new CRAM and finishes.
#
# The script needs samtools to read the CRAM files. It takes the one in SAMTOOLS, or on the
# PATH, or in the conda environments that Snakemake made in .snakemake/conda.
# The output goes to tests/test_cram/test_out, or to the folder in CRAM_TEST_OUT.
# Exit code 0: every check passed. 1: at least one check failed.

set -uo pipefail
cd "$(dirname "$0")/../.."

OUT=${CRAM_TEST_OUT:-tests/test_cram/test_out}
PYTHON=${PYTHON:-python3}
failed=0
rm -rf "$OUT"
mkdir -p "$OUT"

run_pipeline() { # <processing folder> <results folder> <config values, space separated> <snakemake options...>
    local processing=$1 results=$2 extra=$3
    shift 3
    # shellcheck disable=SC2086
    snakemake --cores 4 "$@" --config \
        processing_dir="$processing" \
        results_dir="$results" \
        benchmark_dir="$OUT/benchmarks" \
        reference_fasta="tests/test_cram/genome/cram_genome.fa" \
        gtf_file="tests/test_cram/genome/cram_annotation.gtf" \
        samples_csv="tests/test_cram/samples_cram.csv" \
        $extra \
        cores_align=2 cores_coverage=2 cores_fastp=2 cores_featurecounts=2 \
        cores_flagstat=2 cores_nanopore_align=2 max_cores=2
}

find_samtools() {
    local candidate
    if [[ -n "${SAMTOOLS:-}" ]]; then
        echo "$SAMTOOLS"
    elif command -v samtools > /dev/null 2>&1; then
        command -v samtools
    else
        for candidate in .snakemake/conda/*/bin/samtools; do
            if [[ -x "$candidate" ]]; then
                echo "$candidate"
                return
            fi
        done
    fi
}

refused() { # <label> <config values> <text that the message must hold> <snakemake options...>
    local label=$1 extra=$2 text=$3
    shift 3
    if run_pipeline "$OUT/$label/processing" "$OUT/$label/results" "$extra" --dry-run "$@" > "$OUT/refused_$label.log" 2>&1; then
        echo "FAIL  the workflow accepted $extra"
        failed=1
    elif grep -q "$text" "$OUT/refused_$label.log"; then
        echo "PASS  the workflow stops at the start on $extra and says why"
    else
        echo "FAIL  the workflow stopped on $extra without the expected message"
        tail -n 20 "$OUT/refused_$label.log"
        failed=1
    fi
    if [[ -e "$OUT/$label" ]]; then
        echo "FAIL  the refused run left the folder $OUT/$label behind"
        failed=1
    else
        echo "PASS  the refused run made no output folder"
    fi
}

echo "== The setting write_cram, without a pipeline run"
"$PYTHON" tests/test_cram/test_cram_settings.py || failed=1

echo "== The workflow stops at the start on a wrong setting"
refused not_a_boolean "write_cram=maybe" "Cannot read write_cram set to 'maybe'" "$@"
refused with_remove_duplicates "write_cram=True remove_duplicates=True" "Cannot write CRAM files with remove_duplicates set to true" "$@"

full_run() { # <label> <config values> <write_cram on|off> <copy_bam on|off> <cleanup on|off> <snakemake options...>
    local label=$1 extra=$2 write_cram=$3 copy_bam=$4 cleanup=$5 samtools_path
    shift 5
    echo "== Pipeline run \"$label\": $extra"
    if run_pipeline "$OUT/$label/processing" "$OUT/$label/results" "$extra" "$@" > "$OUT/snakemake_$label.log" 2>&1; then
        samtools_path=$(find_samtools)
        if [[ -z "$samtools_path" ]]; then
            echo "FAIL  no samtools to read the CRAM files with. Set SAMTOOLS to its path"
            failed=1
            return
        fi
        "$PYTHON" tests/test_cram/check_cram_results.py --results "$OUT/$label/results" \
            --processing "$OUT/$label/processing" --write-cram "$write_cram" --copy-bam "$copy_bam" \
            --cleanup "$cleanup" --samtools "$samtools_path" || failed=1
    else
        echo "FAIL  the pipeline run \"$label\" ended with an error"
        tail -n 40 "$OUT/snakemake_$label.log"
        failed=1
    fi
}

full_run off "cleanup_processing=True" off off on "$@"
full_run kept "write_cram=True copy_bam=True cleanup_processing=False" on on off "$@"
full_run cleaned "write_cram=True copy_bam=False cleanup_processing=True" on off on "$@"

echo "== A failed check keeps the BAM"
# The CRAM of CRAM_PAIRED in the processing folder of run "kept" loses its last 100 bytes.
# The workflow then runs on that folder with cleanup_processing on and a new results
# folder. It must stop at the check, and the BAM files of the sample must stay.
SAMPLE=CRAM_PAIRED
CRAM=$OUT/kept/processing/$SAMPLE/cram/$SAMPLE.cram
BAMS=("$OUT/kept/processing/$SAMPLE/$SAMPLE.picard.bam" "$OUT/kept/processing/merged/$SAMPLE/$SAMPLE.bam" "$OUT/kept/processing/$SAMPLE/$SAMPLE.bam")
if [[ ! -s "$CRAM" ]]; then
    echo "FAIL  run \"kept\" left no CRAM of $SAMPLE in the processing folder to damage"
    failed=1
else
    "$PYTHON" - "$CRAM" <<'PY'
import sys
path = sys.argv[1]
with open(path, "rb") as handle:
    content = handle.read()
with open(path, "wb") as handle:
    handle.write(content[:-100])
PY
    if run_pipeline "$OUT/kept/processing" "$OUT/failed_check/results" "write_cram=True copy_bam=False cleanup_processing=True" "$@" > "$OUT/snakemake_failed_check.log" 2>&1; then
        echo "FAIL  the workflow finished although the CRAM of $SAMPLE was cut short"
        failed=1
    else
        echo "PASS  the workflow stops when the CRAM of $SAMPLE is cut short"
    fi
    if grep -q "The CRAM file .*$SAMPLE.cram failed its checks: .*file_end" "$OUT/snakemake_failed_check.log"; then
        echo "PASS  the message names the failed check file_end"
    else
        echo "FAIL  the output of the workflow does not name the failed check file_end"
        tail -n 30 "$OUT/snakemake_failed_check.log"
        failed=1
    fi
    missing=0
    for bam in "${BAMS[@]}"; do
        [[ -s "$bam" && -s "$bam.bai" ]] || { echo "      missing: $bam"; missing=1; }
    done
    if (( missing )); then
        echo "FAIL  a BAM file of $SAMPLE was removed although its CRAM failed a check"
        failed=1
    else
        echo "PASS  the three BAM files of $SAMPLE and their indexes are still in the processing folder"
    fi
    if [[ -e "$OUT/failed_check/results/$SAMPLE/copy_complete.txt" || -e "$OUT/failed_check/results/$SAMPLE/$SAMPLE.cram" ]]; then
        echo "FAIL  the results of $SAMPLE were written although its CRAM failed a check"
        failed=1
    else
        echo "PASS  the results hold no CRAM of $SAMPLE and no copy_complete.txt"
    fi
    if [[ -s "$OUT/kept/processing/$SAMPLE/cram/cram_check.failed.tsv" ]]; then
        echo "PASS  the report of the failed checks is kept as cram_check.failed.tsv"
    else
        echo "FAIL  no cram_check.failed.tsv next to the CRAM of $SAMPLE"
        failed=1
    fi

    echo "== The remedy of the message: remove the folder of the CRAM and run again"
    if grep -q "To write the CRAM file again, remove the folder $OUT/kept/processing/$SAMPLE/cram and start the workflow again" "$OUT/snakemake_failed_check.log"; then
        echo "PASS  the message says how to write the CRAM again"
    else
        echo "FAIL  the message does not say how to write the CRAM again"
        failed=1
    fi
    rm -rf "$OUT/kept/processing/$SAMPLE/cram"
    if run_pipeline "$OUT/kept/processing" "$OUT/failed_check/results" "write_cram=True copy_bam=False cleanup_processing=True" "$@" > "$OUT/snakemake_after_the_remedy.log" 2>&1; then
        echo "PASS  the workflow finishes after the folder of the damaged CRAM was removed"
        "$PYTHON" tests/test_cram/check_cram_results.py --results "$OUT/failed_check/results" \
            --processing "$OUT/kept/processing" --write-cram on --copy-bam off --cleanup on \
            --samtools "$(find_samtools)" || failed=1
    else
        echo "FAIL  the workflow ended with an error after the folder of the damaged CRAM was removed"
        tail -n 40 "$OUT/snakemake_after_the_remedy.log"
        failed=1
    fi
fi

if (( failed )); then
    echo "CRAM test: FAILED"
    exit 1
fi
echo "CRAM test: passed"
