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
#   8. test_cram_tools.py: damaged files and stopped runs, each in a copy of a finished run,
#      and one run with strand_check and write_cram on the data of the strand test.
#
# TEST_PART runs a part of the test. GitHub runs the parts at the same time. 1/4 runs the steps 1
# to 7, and 2/4, 3/4 and 4/4 share the checks of step 8. Any number of parts from 2 on works.
#
# The script needs samtools to read the CRAM files. It takes the one in SAMTOOLS, or on the
# PATH, or one of version 1.24 or newer in the conda environments that Snakemake made.
#
# The output goes to tests/test_cram/test_out. The script empties that folder first. With
# CRAM_TEST_OUT the output goes to a new folder inside the folder that it names, and the
# script leaves everything else there as it is. A relative path starts at your folder.
# The pipeline runs in a copy of the workflow, so the .snakemake folder of the checkout stays
# as it is. With --use-conda the environments go to .snakemake/conda of the checkout, unless
# the options name another folder with --conda-prefix.
# Exit code 0: every check passed. 1: at least one check failed, or the test could not start.

set -uo pipefail
CALLER=$PWD
part=${TEST_PART:-}
unset TEST_PART
tools_part=
if [[ -n "$part" ]]; then
    if ! [[ "$part" =~ ^([1-9][0-9]*)/([1-9][0-9]*)$ ]] || (( BASH_REMATCH[2] < 2 || BASH_REMATCH[1] > BASH_REMATCH[2] )); then
        echo "Cannot read TEST_PART set to '$part'. Write the number of the part and the number of parts, for example 2/4."
        exit 1
    fi
    if (( BASH_REMATCH[1] > 1 )); then
        tools_part=$(( BASH_REMATCH[1] - 1 ))/$(( BASH_REMATCH[2] - 1 ))
    fi
fi
cd "$(dirname "$0")/../.." || exit 1
REPOSITORY=$PWD

if [[ -n "${CRAM_TEST_OUT:-}" ]]; then
    parent=$CRAM_TEST_OUT
    [[ "$parent" == /* ]] || parent=$CALLER/$parent
    mkdir -p "$parent" && OUT=$(mktemp -d "${parent%/}/cram_test.XXXXXX") && [[ -d "$OUT" ]] || {
        echo "Cannot make a folder for the output in $parent. Set CRAM_TEST_OUT to a folder that you can write to."
        exit 1
    }
else
    OUT=$REPOSITORY/tests/test_cram/test_out
    rm -rf "$OUT"
    mkdir -p "$OUT" || exit 1
fi
echo "Output folder: $OUT"

use_conda=0
conda_prefix=
previous=
for option in "$@"; do
    case "$option" in
        --use-conda) use_conda=1 ;;
        --conda-prefix=*) conda_prefix=${option#*=} ;;
    esac
    [[ "$previous" != --conda-prefix ]] || conda_prefix=$option
    previous=$option
done
if (( use_conda )) && [[ -z "$conda_prefix" ]]; then
    conda_prefix=$REPOSITORY/.snakemake/conda
    set -- --conda-prefix "$conda_prefix" "$@"
fi
if [[ "${SAMTOOLS:-}" == */* && "$SAMTOOLS" != /* ]]; then
    SAMTOOLS=$CALLER/$SAMTOOLS
fi

# The output folders of this script and the work folders of run_probes.sh can be inside the
# checkout, also those of earlier runs. The copy leaves them out by their names.
mkdir "$OUT/workflow" || exit 1
tar --exclude='cram_test.??????' --exclude='cram_probes.??????' --exclude=test_out --exclude=__pycache__ \
    -cf - Snakefile config.yaml rules envs tests/test_cram tests/test_strand | tar -C "$OUT/workflow" -xf - || exit 1
cd "$OUT/workflow" || exit 1

PYTHON=${PYTHON:-python3}
failed=0

run_pipeline() { # <processing folder> <results folder> <config values, space separated> <snakemake options...>
    local processing=$1 results=$2 extra=$3
    shift 3
    # shellcheck disable=SC2086
    snakemake --cores 4 "$@" --config \
        processing_dir="$processing" \
        results_dir="$results" \
        benchmark_dir="../benchmarks" \
        reference_fasta="tests/test_cram/genome/cram_genome.fa" \
        gtf_file="tests/test_cram/genome/cram_annotation.gtf" \
        samples_csv="tests/test_cram/samples_cram.csv" \
        $extra \
        cores_align=2 cores_coverage=2 cores_fastp=2 cores_featurecounts=2 \
        cores_flagstat=2 cores_nanopore_align=2 max_cores=2
}

# The other conda environments of the workflow can hold an older samtools.
is_new_samtools() { # <samtools>
    local version
    [[ -x "$1" ]] && version=$("$1" --version 2> /dev/null) && [[ "$version" =~ ^samtools\ ([0-9]+)\.([0-9]+) ]] &&
        (( BASH_REMATCH[1] > 1 || (BASH_REMATCH[1] == 1 && 10#${BASH_REMATCH[2]} >= 24) ))
}

find_samtools() {
    local candidate
    if [[ -n "${SAMTOOLS:-}" ]]; then
        echo "$SAMTOOLS"
    elif command -v samtools > /dev/null 2>&1; then
        command -v samtools
    else
        for candidate in "${conda_prefix:-$REPOSITORY/.snakemake/conda}"/*/bin/samtools; do
            if is_new_samtools "$candidate"; then
                echo "$candidate"
                return
            fi
        done
    fi
}

refused() { # <label> <config values> <text that the message must hold> <snakemake options...>
    local label=$1 extra=$2 text=$3
    shift 3
    if run_pipeline "../$label/processing" "../$label/results" "$extra" --dry-run "$@" > "$OUT/refused_$label.log" 2>&1; then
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

finish() {
    if (( failed )); then
        echo "CRAM test: FAILED"
        exit 1
    fi
    echo "CRAM test: passed${part:+ (part $part)}"
    exit 0
}

if [[ -n "$tools_part" ]]; then
    echo "== Damaged files and stopped runs, part $tools_part"
    if (( use_conda )); then
        # No pipeline run made the conda environments yet, and one of them holds samtools.
        run_pipeline ../environments/processing ../environments/results write_cram=True --conda-create-envs-only "$@" > "$OUT/snakemake_environments.log" 2>&1 || {
            echo "FAIL  Snakemake cannot make the conda environments"
            tail -n 40 "$OUT/snakemake_environments.log"
            failed=1
            finish
        }
    fi
    SAMTOOLS=$(find_samtools) TEST_PART=$tools_part "$PYTHON" tests/test_cram/test_cram_tools.py "$@" || failed=1
    finish
fi

echo "== The setting write_cram, without a pipeline run"
"$PYTHON" tests/test_cram/test_cram_settings.py || failed=1

echo "== The workflow stops at the start on a wrong setting"
refused not_a_boolean "write_cram=maybe" "Cannot read write_cram set to 'maybe'" "$@"
refused with_remove_duplicates "write_cram=True remove_duplicates=True" "Cannot write CRAM files with remove_duplicates set to true" "$@"

full_run() { # <label> <config values> <write_cram on|off> <copy_bam on|off> <cleanup on|off> <snakemake options...>
    local label=$1 extra=$2 write_cram=$3 copy_bam=$4 cleanup=$5 samtools_path
    shift 5
    echo "== Pipeline run \"$label\": $extra"
    if run_pipeline "../$label/processing" "../$label/results" "$extra" "$@" > "$OUT/snakemake_$label.log" 2>&1; then
        # Without write_cram no CRAM file is read. The conda environment of samtools can also be missing until a run writes one.
        samtools_path=
        if [[ "$write_cram" == on ]]; then samtools_path=$(find_samtools); fi
        if [[ "$write_cram" == on && -z "$samtools_path" ]]; then
            echo "FAIL  no samtools is on the PATH, and none of version 1.24 or newer is in ${conda_prefix:-$REPOSITORY/.snakemake/conda}. Set SAMTOOLS to the path of samtools and run the test again."
            echo "CRAM test: FAILED"
            exit 1
        fi
        "$PYTHON" tests/test_cram/check_cram_results.py --results "$OUT/$label/results" \
            --processing "$OUT/$label/processing" --write-cram "$write_cram" --copy-bam "$copy_bam" \
            --cleanup "$cleanup" ${samtools_path:+--samtools "$samtools_path"} || failed=1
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
    if run_pipeline "../kept/processing" "../failed_check/results" "write_cram=True copy_bam=False cleanup_processing=True" "$@" > "$OUT/snakemake_failed_check.log" 2>&1; then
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
    if grep -q "To write the CRAM file again, remove the folder ../kept/processing/$SAMPLE/cram and start the workflow again" "$OUT/snakemake_failed_check.log"; then
        echo "PASS  the message says how to write the CRAM again"
    else
        echo "FAIL  the message does not say how to write the CRAM again"
        failed=1
    fi
    rm -rf "$OUT/kept/processing/$SAMPLE/cram"
    if run_pipeline "../kept/processing" "../failed_check/results" "write_cram=True copy_bam=False cleanup_processing=True" "$@" > "$OUT/snakemake_after_the_remedy.log" 2>&1; then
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

if [[ -z "$part" ]]; then
    echo "== Damaged files and stopped runs"
    SAMTOOLS=$(find_samtools) "$PYTHON" tests/test_cram/test_cram_tools.py "$@" || failed=1
fi
finish
