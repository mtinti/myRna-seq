#!/bin/bash
# Probes of the strand test: each probe changes a copy of the workflow in one place, runs
# the strand test on the copy and expects the test to fail. A last run on an unchanged
# copy must pass.
#
#   bash tests/test_strand/probes/run_probes.sh [options for snakemake, for example --use-conda]
#
# The copies go to a temporary folder, or to the folder in PROBE_WORK. The output of each
# probe goes to tests/test_strand/probes/output/<probe>.txt.
# Exit code 0: every probe gave the expected result. 1: at least one did not.

set -uo pipefail
cd "$(dirname "$0")/../../.."
REPOSITORY=$PWD
OUTPUT=$REPOSITORY/tests/test_strand/probes/output
WORK=${PROBE_WORK:-$(mktemp -d)}
PYTHON=${PYTHON:-python3}
mkdir -p "$OUTPUT" "$WORK"
unexpected=0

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

change_strand_option_ignored() {
    replace rules/common.smk '    return f" -s {strandedness}"' '    return ""' 1
}

change_strand_values_exchanged() {
    replace rules/common.smk '    return f" -s {strandedness}"' '    return f" -s {3 - strandedness}"' 1
}

change_single_rule_without_option() {
    replace rules/counting/single_counts.smk 'SINGLE_COUNT_OPTIONS_ALL + get_strand_option()' 'SINGLE_COUNT_OPTIONS_ALL' 1 &&
    replace rules/counting/single_counts.smk 'SINGLE_COUNT_OPTIONS_UNIQUE + get_strand_option()' 'SINGLE_COUNT_OPTIONS_UNIQUE' 1
}

change_strand_check_tables_exchanged() {
    local file
    for file in rules/counting/paired_counts.smk rules/counting/single_counts.smk; do
        replace "$file" '            -s {wildcards.strand_value} ' '            -s $((3 - {wildcards.strand_value})) ' 1 || return 1
    done
}

change_unchanged() { :; }

# probe <name> <expected: fail|pass> <snakemake options...>
probe() {
    local name=$1 expected=$2 copy=$WORK/$1 code result
    shift 2
    rm -rf "$copy"
    mkdir -p "$copy"
    # The copy holds the workflow and the tests, without git data and earlier output.
    tar -C "$REPOSITORY" --exclude=.git --exclude=.snakemake --exclude=test_out --exclude=__pycache__ -cf - . | tar -C "$copy" -xf -
    if ! (cd "$copy" && "change_$name"); then
        echo "UNEXPECTED  $name: the change could not be applied"
        unexpected=1
        return
    fi
    (cd "$copy" && bash tests/test_strand/run_strand_test.sh "$@") > "$OUTPUT/$name.txt" 2>&1
    code=$?
    echo "exit code of the strand test: $code" >> "$OUTPUT/$name.txt"
    if [[ "$expected" == fail ]]; then
        # The test must fail in its checks of the counts, not because the pipeline broke.
        if (( code == 1 )) && grep -q '^FAIL  STRAND_' "$OUTPUT/$name.txt" && ! grep -q 'ended with an error' "$OUTPUT/$name.txt"; then
            result="as expected: the strand test failed with $(grep -c '^FAIL' "$OUTPUT/$name.txt") failed checks"
        else
            result="UNEXPECTED: the strand test did not fail in its checks of the counts (exit code $code)"
            unexpected=1
        fi
    else
        if (( code == 0 )) && ! grep -q '^FAIL' "$OUTPUT/$name.txt"; then
            result="as expected: the strand test passed"
        else
            result="UNEXPECTED: the strand test failed on an unchanged copy (exit code $code)"
            unexpected=1
        fi
    fi
    echo "$name: $result"
    rm -rf "$copy"
}

{
    probe strand_option_ignored fail "$@"
    probe strand_values_exchanged fail "$@"
    probe single_rule_without_option fail "$@"
    probe strand_check_tables_exchanged fail "$@"
    probe unchanged pass "$@"
} | tee "$OUTPUT/summary.txt"

if (( unexpected )) || grep -q UNEXPECTED "$OUTPUT/summary.txt"; then
    echo "Probes: at least one probe gave an unexpected result"
    exit 1
fi
echo "Probes: every probe gave the expected result"
