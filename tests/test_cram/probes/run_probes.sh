#!/bin/bash
# Probes of the CRAM checks: each probe damages a copy of a CRAM file in one way and
# expects the checks to fail for that reason. Copies without damage must pass.
#
#   bash tests/test_cram/probes/run_probes.sh [options for snakemake]
#
# The script needs snakemake, samtools and python3 on the PATH, for example inside the
# container of the pipeline. It runs in three parts:
#
#   1. One pipeline run on the data of the CRAM test, with write_cram on and the
#      processing folder kept.
#   2. For each of the four run tags: the script cram_check.sh on damaged copies of the
#      CRAM, with the BAM, the reads and the reference of the run. Each probe names the
#      checks that must fail and the checks that may fail as well. Every other check
#      must pass.
#   3. The whole workflow with cleanup_processing on, on copies of the processing folder
#      that were changed after the run. The workflow must stop, and the BAM files must
#      still be there.
#
# The work files go to tests/test_cram/test_out/probes, or to the folder in PROBE_WORK.
# The output of the probes goes to tests/test_cram/probes/output.
# Exit code 0: every probe gave the expected result. 1: at least one did not.

set -uo pipefail
cd "$(dirname "$0")/../../.."
OUTPUT=tests/test_cram/probes/output
WORK=${PROBE_WORK:-tests/test_cram/test_out/probes}
PYTHON=${PYTHON:-python3}
GENOME=tests/test_cram/genome/cram_genome.fa
OTHER_GENOME=tests/test_cram/probes/other_reference.fa
DAMAGE=tests/test_cram/probes/damage_sam.py
ALL_CHECKS="file_end index read_count read_content reference alignments"
rm -rf "$WORK" "$OUTPUT"
mkdir -p "$WORK" "$OUTPUT"
: > "$OUTPUT/summary.txt"
unexpected=0

say() { echo "$1" | tee -a "$OUTPUT/summary.txt"; }

run_pipeline() { # <processing folder> <results folder> <config values> <snakemake options...>
    local processing=$1 results=$2 extra=$3
    shift 3
    # shellcheck disable=SC2086
    snakemake --cores 4 "$@" --config \
        processing_dir="$processing" results_dir="$results" benchmark_dir="$WORK/benchmarks" \
        reference_fasta="$GENOME" gtf_file="tests/test_cram/genome/cram_annotation.gtf" \
        samples_csv="tests/test_cram/samples_cram.csv" $extra \
        cores_align=2 cores_coverage=2 cores_fastp=2 cores_featurecounts=2 \
        cores_flagstat=2 cores_nanopore_align=2 max_cores=2
}

echo "== Part 1: pipeline run with write_cram on"
BASE=$WORK/base/processing
if ! run_pipeline "$BASE" "$WORK/base/results" "write_cram=True copy_bam=False cleanup_processing=False" "$@" > "$WORK/snakemake_base.log" 2>&1; then
    tail -n 40 "$WORK/snakemake_base.log"
    say "UNEXPECTED: the pipeline run that the probes start from ended with an error"
    exit 1
fi

# Sets BAM, LAYOUT and FASTQ_OPTIONS of a run tag, as the rule check_cram passes them.
describe_run_tag() { # <run tag> <processing folder>
    local tag=$1 processing=$2
    case "$tag" in
        CRAM_SINGLE)
            LAYOUT=single; BAM=$processing/$tag/$tag.picard.bam
            FASTQ_OPTIONS=(-1 "$processing/$tag/$tag.cleaned.fastq.gz") ;;
        CRAM_PAIRED)
            LAYOUT=paired; BAM=$processing/$tag/$tag.picard.bam
            FASTQ_OPTIONS=(-1 "$processing/$tag/$tag.1.cleaned.fastq.gz" -2 "$processing/$tag/$tag.2.cleaned.fastq.gz") ;;
        CRAM_NANOPORE)
            LAYOUT=nanopore; BAM=$processing/merged/$tag/$tag.bam
            FASTQ_OPTIONS=(-1 "$processing/$tag/$tag.fastq.gz") ;;
        CRAM_MERGED)
            LAYOUT=paired; BAM=$processing/$tag/$tag.picard.bam
            FASTQ_OPTIONS=(-1 "$processing/CRAM_MERGED_1/CRAM_MERGED_1.1.cleaned.fastq.gz" -1 "$processing/CRAM_MERGED_2/CRAM_MERGED_2.1.cleaned.fastq.gz"
                           -2 "$processing/CRAM_MERGED_1/CRAM_MERGED_1.2.cleaned.fastq.gz" -2 "$processing/CRAM_MERGED_2/CRAM_MERGED_2.2.cleaned.fastq.gz") ;;
    esac
}

# Makes the copy <folder>/<tag>.cram of the CRAM of a run tag with one damage.
make_copy() { # <run tag> <damage> <folder>
    local tag=$1 damage=$2 folder=$3
    local original=$BASE/$tag/cram/$tag.cram copy=$3/$1.cram
    mkdir -p "$folder"
    case "$damage" in
        original)
            cp "$original" "$copy" && cp "$original.crai" "$copy.crai" ;;
        truncated)
            "$PYTHON" -c 'import sys; data = open(sys.argv[1], "rb").read(); open(sys.argv[2], "wb").write(data[:-100])' "$original" "$copy" &&
            cp "$original.crai" "$copy.crai" ;;
        other_reference)
            # The CRAM is written again from the BAM, against a genome with the same
            # names and lengths and other bases.
            samtools view -C -T "$OTHER_GENOME" -o "$copy" "$BAM" 2> "$folder/write.err" && samtools index "$copy" ;;
        missing_index)
            cp "$original" "$copy" ;;
        stale_index)
            # The index of an earlier CRAM of the same run tag, which held one read more
            # on another sequence than the one that the check reads through the index.
            samtools view -h -T "$GENOME" "$original" | "$PYTHON" "$DAMAGE" read_removed > "$folder/damaged.sam" &&
            samtools view -C -T "$GENOME" -o "$folder/other.cram" "$folder/damaged.sam" && samtools index "$folder/other.cram" &&
            cp "$original" "$copy" && cp "$folder/other.cram.crai" "$copy.crai" &&
            rm -f "$folder/damaged.sam" "$folder/other.cram" "$folder/other.cram.crai" ;;
        index_of_another_file)
            local other=CRAM_NANOPORE
            [[ "$tag" == CRAM_NANOPORE ]] && other=CRAM_PAIRED
            cp "$original" "$copy" && cp "$BASE/$other/cram/$other.cram.crai" "$copy.crai" ;;
        *)
            samtools view -h -T "$GENOME" "$original" | "$PYTHON" "$DAMAGE" "$damage" > "$folder/damaged.sam" &&
            samtools view -C -T "$GENOME" -o "$copy" "$folder/damaged.sam" 2> "$folder/write.err" && samtools index "$copy" &&
            rm -f "$folder/damaged.sam" ;;
    esac
}

# probe <run tag> <damage> <checks that must fail, with commas, or none> <checks that may fail as well, or none>
probe() {
    local tag=$1 damage=$2 must=$3 may=$4 folder=$WORK/checks/$1/$2 code failed check verdict
    describe_run_tag "$tag" "$BASE"
    if ! make_copy "$tag" "$damage" "$folder"; then
        say "$tag $damage: UNEXPECTED: the damaged copy could not be made"
        unexpected=1
        return
    fi
    bash rules/scripts/cram_check.sh -c "$folder/$tag.cram" -a "$BAM" -r "$PWD/$GENOME" -r "$BASE/reference/cram_genome.fa" \
        -l "$LAYOUT" "${FASTQ_OPTIONS[@]}" -o "$folder/cram_check.tsv" -m "$folder/$tag.cram.md5" -t 2 2> "$folder/message.txt"
    code=$?
    failed=$(awk -F'\t' 'NR > 1 && $2 != "pass" && !seen[$1]++ { print $1 }' "$folder/cram_check.tsv" | paste -sd, -)
    [[ -n "$failed" ]] || failed=none
    verdict="as expected"
    for check in $ALL_CHECKS; do
        if [[ ",$must," == *",$check,"* ]]; then
            [[ ",$failed," == *",$check,"* ]] || verdict="UNEXPECTED: the check $check did not fail"
        elif [[ ",$may," != *",$check,"* ]]; then
            [[ ",$failed," != *",$check,"* ]] || verdict="UNEXPECTED: the check $check failed"
        fi
    done
    if [[ "$must" == none ]]; then
        (( code == 0 )) && [[ -s "$folder/$tag.cram.md5" ]] || verdict="UNEXPECTED: exit code $code on a copy without damage"
    else
        (( code == 1 )) || verdict="UNEXPECTED: exit code $code, expected 1"
        [[ ! -e "$folder/$tag.cram.md5" ]] || verdict="UNEXPECTED: an md5 file was written for a CRAM that failed"
        grep -q "failed its checks" "$folder/message.txt" || verdict="UNEXPECTED: no message that names the failed checks"
    fi
    [[ "$verdict" == "as expected" ]] || unexpected=1
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$damage" "$must" "$may" "$failed" "$code" "$verdict" >> "$OUTPUT/$tag.tsv"
    {
        echo "== $tag, $damage. Exit code $code"
        cat "$folder/message.txt" "$folder/cram_check.tsv"
        echo
    } >> "$OUTPUT/${tag}_reports.txt"
    say "$tag $damage: $verdict. Failed checks: $failed"
}

echo "== Part 2: cram_check.sh on damaged copies"
UNREADABLE="index,read_count,read_content,alignments"
for tag in CRAM_SINGLE CRAM_PAIRED CRAM_NANOPORE CRAM_MERGED; do
    printf 'damage\tmust_fail\tmay_fail\tfailed\texit_code\tverdict\n' > "$OUTPUT/$tag.tsv"
    : > "$OUTPUT/${tag}_reports.txt"
    probe "$tag" original none none
    probe "$tag" unchanged none none
    probe "$tag" truncated file_end "$UNREADABLE"
    probe "$tag" read_removed read_count,read_content,alignments none
    probe "$tag" unplaced_read_removed read_count,read_content,alignments none
    probe "$tag" unplaced_reads_removed read_count,read_content,alignments none
    probe "$tag" base_changed read_content,alignments none
    probe "$tag" quality_changed read_content,alignments none
    probe "$tag" name_changed read_content,alignments none
    probe "$tag" strand_flag_changed read_content,alignments none
    probe "$tag" other_reference reference "$UNREADABLE"
    probe "$tag" alignment_moved alignments none
    probe "$tag" cigar_changed alignments none
    probe "$tag" mapping_quality_changed alignments none
    # samtools checksum does not see the next four flags. The md5 sum of the first nine
    # fields in the check alignments does.
    probe "$tag" duplicate_flag_changed alignments none
    probe "$tag" quality_fail_flag_changed alignments none
    probe "$tag" read_made_secondary read_count,read_content,alignments none
    probe "$tag" read_made_supplementary read_count,read_content,alignments none
    probe "$tag" tag_changed alignments none
    probe "$tag" text_tag_changed alignments none
    probe "$tag" missing_index index none
    probe "$tag" index_of_another_file index none
    probe "$tag" stale_index index none
    if [[ "$tag" == CRAM_NANOPORE ]]; then
        # A secondary or supplementary record is not a read, so the sums over the reads stay.
        probe "$tag" secondary_removed read_count,alignments index
        probe "$tag" supplementary_removed read_count,alignments index
    elif [[ "$tag" != CRAM_SINGLE ]]; then
        probe "$tag" mate_flags_exchanged read_content,alignments none
        probe "$tag" mate_place_changed alignments none
        # samtools checksum does not see a changed template length either.
        probe "$tag" template_length_changed alignments none
    fi
done

echo "== Part 3: the workflow on changed copies of the processing folder"
bam_files() { # <processing folder> <run tag>: the BAM files of a standalone run tag that exist
    local file
    for file in "$1/$2/$2.picard.bam" "$1/merged/$2/$2.bam" "$1/$2/$2.bam"; do
        [[ -s "$file" ]] && echo "$file"
    done
}

# workflow_probe <name> <run tag> <number of BAM files of the run tag> <text that the output must hold, as a pattern for grep -E>
# The function change_<name> changes the copy of the processing folder.
workflow_probe() {
    local name=$1 tag=$2 bams=$3 text=$4 processing=$WORK/workflow/$1/processing results=$WORK/workflow/$1/results
    local log=$OUTPUT/workflow_$1.txt code verdict="as expected" before after
    mkdir -p "$WORK/workflow/$name"
    cp -Rp "$BASE" "$processing"
    describe_run_tag "$tag" "$processing"
    if ! "change_$name" "$tag" "$processing" > "$WORK/workflow/$name/change.log" 2>&1; then
        say "workflow $name: UNEXPECTED: the change could not be applied"
        unexpected=1
        return
    fi
    before=$(bam_files "$processing" "$tag")
    run_pipeline "$processing" "$results" "write_cram=True copy_bam=False cleanup_processing=True" "${SNAKEMAKE_OPTIONS[@]}" > "$WORK/workflow/$name/snakemake.log" 2>&1
    code=$?
    after=$(bam_files "$processing" "$tag")
    {
        echo "== workflow probe $name on $tag"
        echo "exit code of snakemake: $code"
        echo "lines of the output of snakemake that hold ERROR or the failed checks:"
        grep -E "^ERROR|failed its checks" "$WORK/workflow/$name/snakemake.log" | sort -u
        echo "BAM files of $tag before the run:"
        echo "$before"
        echo "BAM files of $tag after the run:"
        echo "$after"
        echo "results of $tag after the run:"
        ls "$results/$tag" 2> /dev/null || echo "(no folder)"
    } > "$log"
    if [[ "$text" == none ]]; then
        (( code == 0 )) || verdict="UNEXPECTED: the workflow failed on an unchanged copy (exit code $code)"
        [[ -z "$after" ]] || verdict="UNEXPECTED: BAM files are left although every check passed and cleanup_processing is on"
        [[ -s "$results/$tag/$tag.cram" && -s "$results/$tag/copy_complete.txt" ]] || verdict="UNEXPECTED: the results hold no CRAM"
    else
        (( code != 0 )) || verdict="UNEXPECTED: the workflow finished"
        grep -Eq "$text" "$WORK/workflow/$name/snakemake.log" || verdict="UNEXPECTED: the output does not hold '$text'"
        [[ "$(wc -l <<< "$before" | tr -d ' ')" == "$bams" && "$before" == "$after" ]] || verdict="UNEXPECTED: a BAM file of $tag was removed"
        [[ ! -e "$results/$tag/copy_complete.txt" ]] || verdict="UNEXPECTED: copy_complete.txt of $tag was written"
    fi
    [[ "$verdict" == "as expected" ]] || unexpected=1
    echo "verdict: $verdict" >> "$log"
    say "workflow $name ($tag): $verdict. Exit code of snakemake $code, BAM files of the run tag before $(grep -c . <<< "$before"), after $(grep -c . <<< "$after")"
}
SNAKEMAKE_OPTIONS=("$@")

# The CRAM in the processing folder holds one alignment at another place, and the report
# and the md5 file of the checks are not there, as after the rule write_cram. The rule
# check_cram runs and must fail.
change_alignment_moved() {
    local tag=$1 processing=$2 cram=$2/$1/cram/$1.cram
    samtools view -h -T "$GENOME" "$cram" | "$PYTHON" "$DAMAGE" alignment_moved > "$cram.sam" &&
    samtools view -C -T "$GENOME" -o "$cram" "$cram.sam" && samtools index "$cram" && rm "$cram.sam" &&
    rm "$processing/$tag/cram/cram_check.tsv" "$cram.md5"
}
# The same changed CRAM, with the old report and the old md5 file still there. The CRAM is
# newer than the report. Snakemake runs check_cram again or not: it does not when it has a
# record of this CRAM from an earlier run of the rule, also from a run that failed (seen
# with Snakemake 9.16.3). Then copy_results sees that the file does not have the recorded
# md5 sum. Either way the workflow must stop.
change_changed_cram_with_the_old_report() {
    local tag=$1 processing=$2 cram=$2/$1/cram/$1.cram
    samtools view -h -T "$GENOME" "$cram" | "$PYTHON" "$DAMAGE" alignment_moved > "$cram.sam" &&
    samtools view -C -T "$GENOME" -o "$cram" "$cram.sam" && samtools index "$cram" && rm "$cram.sam"
}
# One line of the report says fail. The report is newer than the CRAM, so check_cram does
# not run again and copy_results reads the changed report.
change_report_says_fail() {
    local report=$2/$1/cram/cram_check.tsv
    "$PYTHON" -c 'import sys; text = open(sys.argv[1]).read(); assert "read_content\tpass" in text; open(sys.argv[1], "w").write(text.replace("read_content\tpass", "read_content\tfail"))' "$report"
}
# The report lost the line of one check.
change_report_without_one_check() {
    local report=$2/$1/cram/cram_check.tsv
    "$PYTHON" -c 'import sys; lines = open(sys.argv[1]).read().splitlines(True); kept = [line for line in lines if not line.startswith("alignments\t")]; assert len(kept) == len(lines) - 1; open(sys.argv[1], "w").write("".join(kept))' "$report"
}
# The CRAM was replaced after its checks by a file without one read. It keeps the time of
# the old file, so check_cram does not run again. copy_results must see that the file
# does not have the md5 sum that the checks recorded.
change_cram_replaced_after_the_checks() {
    local tag=$1 processing=$2 cram=$2/$1/cram/$1.cram
    cp -p "$cram" "$cram.old" &&
    samtools view -h -T "$GENOME" "$cram" | "$PYTHON" "$DAMAGE" read_removed > "$cram.sam" &&
    samtools view -C -T "$GENOME" -o "$cram" "$cram.sam" && samtools index "$cram" &&
    touch -r "$cram.old" "$cram" "$cram.crai" && rm "$cram.sam" "$cram.old"
}
# The md5 file of the checks is empty, so nothing says which bytes were checked.
change_empty_md5_file() {
    local md5_file=$2/$1/cram/$1.cram.md5
    [[ -s "$md5_file" ]] && : > "$md5_file"
}
change_unchanged() { :; }

workflow_probe alignment_moved CRAM_PAIRED 3 "failed its checks: alignments"
workflow_probe changed_cram_with_the_old_report CRAM_PAIRED 3 "failed its checks: alignments|does not have the md5 sum of the checked file"
workflow_probe report_says_fail CRAM_SINGLE 3 "does not say pass for the check read_content"
workflow_probe report_without_one_check CRAM_PAIRED 3 "does not say pass for the check alignments"
workflow_probe cram_replaced_after_the_checks CRAM_NANOPORE 2 "does not have the md5 sum of the checked file"
workflow_probe empty_md5_file CRAM_SINGLE 3 "does not have the md5 sum of the checked file"
workflow_probe unchanged CRAM_PAIRED 3 none

if (( unexpected )) || grep -q UNEXPECTED "$OUTPUT/summary.txt"; then
    echo "Probes: at least one probe gave an unexpected result"
    exit 1
fi
echo "Probes: every probe gave the expected result"
