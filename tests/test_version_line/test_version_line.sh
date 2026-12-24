#!/bin/bash
# Test of the lines that write a tool version to the log, for example in the alignment rules.
#
# Snakemake runs every shell block with `set -euo pipefail`. A version line that cuts the
# output with head, such as `bowtie2 --version | head -n 1 >> {log}`, can then fail the rule.
# head ends after the first line. When the tool writes again after that, it gets the signal
# SIGPIPE, the pipe returns exit code 141 (128 plus signal number 13), and the rule stops.
# A wrapper script around the tool can report the signal with another exit code. Where the
# signal is ignored, as on a GitHub Actions runner, the tool gets a write error instead and
# ends with exit code 1. So the test counts every non-zero exit code as a failure.
# A reader that takes all lines, such as `sed -n 1p`, cannot cause this.
#
# The test takes the version lines from the rule files and runs each one the way Snakemake
# does. It runs them against a stand-in tool that writes one version line and then 2 MiB of
# further lines. That is more than a pipe holds, so the stand-in is still writing when head
# ends. When bowtie2 and samtools are on PATH, the test runs the lines against them too.
#
# Usage, from any directory:
#   bash tests/test_version_line/test_version_line.sh [runs]
# runs is the number of calls for each line (default 2000). The exit code is 0 when every
# check passes and 1 otherwise.

set -u

runs=${1:-2000}
repo=$(cd "$(dirname "$0")/../.." && pwd)
bash_bin=$(command -v bash)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

failed_checks=0
report() {  # report <PASS|FAIL> <sentence>
    printf '%s  %s\n' "$1" "$2"
    if [[ $1 == FAIL ]]; then failed_checks=$((failed_checks + 1)); fi
}

# Runs one shell line the way Snakemake runs a shell block.
run_line() {  # run_line <PATH for the line> <line>
    PATH="$1" "$bash_bin" -c "set -euo pipefail; $2" 2>> "$work/stderr.txt"
}

# Runs a line many times. Sets n_fail (calls with a non-zero exit code), n_141 and codes.
run_many() {  # run_many <PATH for the line> <line>
    local i rc
    n_fail=0
    n_141=0
    codes=""
    for ((i = 0; i < runs; i++)); do
        run_line "$1" "$2"
        rc=$?
        if [[ $rc -ne 0 ]]; then
            n_fail=$((n_fail + 1))
            if [[ $rc -eq 141 ]]; then n_141=$((n_141 + 1)); fi
            if [[ " $codes " != *" $rc "* ]]; then codes="$codes $rc"; fi
        fi
    done
    codes=${codes# }
}

# The log must hold one line for each call, and each must be the first line the tool wrote.
log_holds_only() {  # log_holds_only <log file> <expected line>
    [[ $(wc -l < "$1" | tr -d ' ') -eq $runs ]] && [[ $(sort -u "$1") == "$2" ]]
}

# --- The version lines of the workflow -------------------------------------------------
# Each entry is "file:line number:shell line". A shell line that starts with # is a comment.
lines_file="$work/version_lines.txt"
(cd "$repo" && grep -nE -- '--version' Snakefile MultiqcOnly.smk $(find rules -name '*.smk' ! -name '._*' | sort)) |
    grep -vE '^[^:]+:[0-9]+:[[:space:]]*#' > "$lines_file"

if [[ ! -s $lines_file ]]; then
    report FAIL "The test found no line with --version in the rule files, so it checked nothing."
    exit 1
fi

# --- Stand-in tools ---------------------------------------------------------------------
# bin_standin: each tool writes a version line, then 2 MiB more, and ends with exit code 0.
# bin_failing: each tool writes a version line and ends with exit code 3.
# bin_missing: holds the usual text tools but none of the tools under test.
mkdir "$work/bin_standin" "$work/bin_failing" "$work/bin_missing"
head -c 2097152 /dev/zero | tr '\0' 'x' | fold -w 63 > "$work/body.txt"
for utility in head sed awk grep cat tail cut tr sort; do
    ln -s "$(command -v $utility)" "$work/bin_missing/$utility"
done

tools=$(sed -E 's/^[^:]+:[0-9]+://' "$lines_file" | grep -oE '[A-Za-z0-9_.-]+[[:space:]]+--version' |
    awk '{print $1}' | sort -u)
for tool in $tools; do
    printf '#!/bin/bash\necho "%s version 0.0 (stand-in)"\nexec cat "%s"\n' "$tool" "$work/body.txt" \
        > "$work/bin_standin/$tool"
    printf '#!/bin/bash\necho "%s version 0.0 (stand-in)"\nexit 3\n' "$tool" > "$work/bin_failing/$tool"
    chmod +x "$work/bin_standin/$tool" "$work/bin_failing/$tool"
done
first_tool=$(echo "$tools" | head -n 1)

echo "Calls for each line: $runs"

# --- Check 1: the stand-in tool shows the defect ------------------------------------------
# Without this check, a machine on which the stand-in cannot show the defect would pass
# every line, the faulty form included.
run_many "$work/bin_standin:$PATH" "$first_tool --version | head -n 1 >> $work/control.log"
if [[ $n_fail -gt 0 ]]; then
    report PASS "The stand-in tool shows the defect: a line that cuts with head failed in $n_fail of $runs calls (exit code 141 in $n_141 calls, exit codes seen: $codes)."
else
    report FAIL "The stand-in tool does not show the defect on this machine: a line that cuts with head returned exit code 0 in all $runs calls. The checks below prove nothing here."
fi

# --- Checks 2 to 5, for each version line of the workflow ----------------------------------
real_tools=yes
for tool in $tools; do
    command -v "$tool" > /dev/null 2>&1 || real_tools=no
done

while IFS= read -r entry; do
    where=$(echo "$entry" | cut -d: -f1,2)
    line=$(echo "$entry" | cut -d: -f3- | sed -E 's/^[[:space:]]+//')
    tool=$(echo "$line" | grep -oE '[A-Za-z0-9_.-]+[[:space:]]+--version' | awk '{print $1}' | head -n 1)
    log="$work/rule.log"

    # Snakemake fills {log} and turns {{ and }} into single braces before it runs the line.
    line=${line//\{log\}/$log}
    line=${line//\{\{/\{}
    line=${line//\}\}/\}}
    if echo "$line" | grep -qE '\{[a-z_.]+\}'; then
        report FAIL "$where: the test cannot run this line, because it holds a Snakemake placeholder other than {log}."
        continue
    fi

    # Check 2: the line never fails while the tool is still writing, and it logs one line.
    : > "$log"
    run_many "$work/bin_standin:$PATH" "$line"
    if [[ $n_fail -eq 0 ]] && log_holds_only "$log" "$tool version 0.0 (stand-in)"; then
        report PASS "$where: the line returned exit code 0 in all $runs calls against the stand-in $tool, and logged its first line each time."
    elif [[ $n_fail -gt 0 ]]; then
        report FAIL "$where: the line failed in $n_fail of $runs calls against the stand-in $tool (exit code 141 in $n_141 calls, exit codes seen: $codes)."
    else
        report FAIL "$where: the line did not log exactly the first line of the stand-in $tool in each of $runs calls."
    fi

    # Check 3: the line still fails when the tool is not installed.
    if run_line "$work/bin_missing" "$line"; then
        report FAIL "$where: the line returned exit code 0 although $tool is not on PATH."
    else
        report PASS "$where: the line fails when $tool is not on PATH."
    fi

    # Check 4: the line still fails when the tool itself ends with an error.
    if run_line "$work/bin_failing:$PATH" "$line"; then
        report FAIL "$where: the line returned exit code 0 although $tool ended with exit code 3."
    else
        report PASS "$where: the line fails when $tool ends with an error."
    fi

    # Check 5: the same as check 2, against the real tool.
    if [[ $real_tools == yes ]]; then
        expected=$("$tool" --version 2> /dev/null | sed -n 1p)
        : > "$log"
        run_many "$PATH" "$line"
        if [[ $n_fail -eq 0 ]] && log_holds_only "$log" "$expected"; then
            report PASS "$where: the line returned exit code 0 in all $runs calls against the real $tool, and logged its first line each time."
        elif [[ $n_fail -gt 0 ]]; then
            report FAIL "$where: the line failed in $n_fail of $runs calls against the real $tool (exit code 141 in $n_141 calls, exit codes seen: $codes)."
        else
            report FAIL "$where: the line did not log exactly the first line of the real $tool in each of $runs calls."
        fi
    fi
done < "$lines_file"

if [[ $real_tools == no ]]; then
    echo "NOTE  Not every tool is on PATH ($(echo $tools)), so the test used only the stand-in tools."
fi

if [[ $failed_checks -gt 0 ]]; then
    echo "$failed_checks checks failed."
    exit 1
fi
echo "All checks passed."
