#!/bin/bash
# Probes of the strand test: each probe changes a copy of the workflow in one place, runs
# the strand test on the copy and expects the test to fail. A last run on an unchanged
# copy must pass.
#
#   bash tests/test_strand/probes/run_probes.sh [options for snakemake, for example --use-conda]
#
# The copies go to a new temporary folder. With PROBE_WORK that folder is made inside the
# folder that it names, and the script leaves everything else there as it is. A relative path
# starts at your folder. The script removes the new folder at the end.
# With --use-conda the environments go to .snakemake/conda of the checkout, so that all probes
# share them, unless the options name another folder with --conda-prefix.
# The output of each probe goes to tests/test_strand/probes/output/<probe>.txt.
# Exit code 0: every probe gave the expected result. 1: at least one did not, the probes could
# not start, or an output or the summary could not be written.

set -uo pipefail
CALLER=$PWD
cd "$(dirname "$0")/../../.." || exit 1
REPOSITORY=$PWD
OUTPUT=$REPOSITORY/tests/test_strand/probes/output
PYTHON=${PYTHON:-python3}

parent=${PROBE_WORK:-${TMPDIR:-/tmp}}
[[ "$parent" == /* ]] || parent=$CALLER/$parent
mkdir -p "$parent" "$OUTPUT" && WORK=$(mktemp -d "${parent%/}/strand_probes.XXXXXX") && [[ -d "$WORK" ]] || {
    echo "Cannot make a folder for the copies in $parent. Set PROBE_WORK to a folder that you can write to."
    exit 1
}
trap 'rmdir "$WORK" 2>/dev/null || true' EXIT
unexpected=0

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

# replace <file> <old text> <new text> <expected number of places>
replace() {
    "$PYTHON" - "$@" <<'PY'
import sys
path, old, new, places = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
text = open(path).read()
if text.count(old) != places:
    sys.exit(f"probe: expected {places} places with '{old}' in {path}, found {text.count(old)}")
open(path, "w").write(text.replace(old, new))
PY
}

# The rule copy_results refuses count tables that were made with another strandedness than the
# requested one. The first three probes take that test out of the copy, so that the pipeline
# finishes and the checks of the counts must find the wrong tables on their own.
without_test_of_the_copy() {
    replace rules/results.smk '"{sys.executable}" "{params.count_test}"' 'true "{params.count_test}"' 1
}

change_strand_option_ignored() {
    without_test_of_the_copy &&
    replace rules/common.smk '    return f" -s {strandedness}"' '    return ""' 1
}

change_strand_values_exchanged() {
    without_test_of_the_copy &&
    replace rules/common.smk '    return f" -s {strandedness}"' '    return f" -s {3 - strandedness}"' 1
}

change_single_rule_without_option() {
    without_test_of_the_copy &&
    replace rules/counting/single_counts.smk 'SINGLE_COUNT_OPTIONS_ALL + get_strand_option()' 'SINGLE_COUNT_OPTIONS_ALL' 1 &&
    replace rules/counting/single_counts.smk 'SINGLE_COUNT_OPTIONS_UNIQUE + get_strand_option()' 'SINGLE_COUNT_OPTIONS_UNIQUE' 1
}

change_strand_check_tables_exchanged() {
    local file
    for file in rules/counting/paired_counts.smk rules/counting/single_counts.smk; do
        replace "$file" '            -s {wildcards.strand_value} ' '            -s $((3 - {wildcards.strand_value})) ' 1 || return 1
    done
}

# The workflow then neither asks for the strand summary nor declares it as an output.
change_strand_summary_not_requested() {
    replace rules/common.smk '    return [get_results_path(f"{run_tag}/strand/strand_summary.tsv") for run_tag in run_tags]' '    return []' 1
}

change_unchanged() { :; }

# probe <name> <expected: fail|pass> <snakemake options...>
probe() {
    local name=$1 expected=$2 copy=$WORK/$1 output=$WORK/$1.txt code result
    shift 2
    if ! mkdir "$copy"; then
        echo "UNEXPECTED  $name: the folder for the copy could not be made"
        unexpected=1
        return
    fi
    # The copy holds the workflow and the tests, without git data and earlier output. The work
    # folders of this script and the output folders of the strand test can be inside the checkout,
    # also those of earlier runs. The copy leaves them out by their names.
    tar -C "$REPOSITORY" --exclude='strand_probes.??????' --exclude='strand_test.??????' --exclude=.git --exclude=.snakemake --exclude=test_out --exclude=__pycache__ -cf - . | tar -C "$copy" -xf -
    if ! (cd "$copy" && "change_$name"); then
        echo "UNEXPECTED  $name: the change could not be applied"
        unexpected=1
        rm -rf "$copy"
        return
    fi
    # The output goes to the work folder first, and the result of the probe is read from that
    # new file. So the output file of an earlier run is never read in its place.
    (cd "$copy" && env -u STRAND_TEST_OUT bash tests/test_strand/run_strand_test.sh "$@") > "$output" 2>&1
    code=$?
    echo "exit code of the strand test: $code" >> "$output"
    if [[ "$expected" == fail ]]; then
        # The test must fail in its checks of the counts, not because the pipeline broke.
        if (( code == 1 )) && grep -q '^FAIL  STRAND_' "$output" && ! grep -q 'ended with an error' "$output"; then
            result="as expected: the strand test failed with $(grep -c '^FAIL' "$output") failed checks"
        else
            result="UNEXPECTED: the strand test did not fail in its checks of the counts (exit code $code)"
            unexpected=1
        fi
    else
        if (( code == 0 )) && ! grep -q '^FAIL' "$output"; then
            result="as expected: the strand test passed"
        else
            result="UNEXPECTED: the strand test failed on an unchanged copy (exit code $code)"
            unexpected=1
        fi
    fi
    echo "$name: $result"
    # mv would put the file into a folder that has the name of the output file.
    if [[ -d "$OUTPUT/$name.txt" ]] || ! mv -f "$output" "$OUTPUT/$name.txt"; then
        echo "UNEXPECTED  $name: cannot write the output of this probe to $OUTPUT/$name.txt. Check that you can write to the folder $OUTPUT and that $OUTPUT/$name.txt is not a folder, then run the probes again."
        unexpected=1
        rm -f "$output"
    fi
    rm -rf "$copy"
}

{
    probe strand_option_ignored fail "$@"
    probe strand_values_exchanged fail "$@"
    probe single_rule_without_option fail "$@"
    probe strand_check_tables_exchanged fail "$@"
    probe strand_summary_not_requested fail "$@"
    probe unchanged pass "$@"
    # The pipe runs this group in a shell of its own, so only its exit code reaches the lines below.
    (( ! unexpected ))
} | tee "$OUTPUT/summary.txt"
codes=("${PIPESTATUS[@]}")

if (( codes[1] )); then
    echo "Cannot write the summary of the probes to $OUTPUT/summary.txt. Move it aside and run the probes again."
fi
if (( codes[0] )); then
    echo "Probes: at least one probe gave an unexpected result"
fi
if (( codes[0] || codes[1] )); then
    exit 1
fi
echo "Probes: every probe gave the expected result"
