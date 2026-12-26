#!/bin/bash
# Checks the CRAM file of a run tag against the BAM file it was written from, against the
# reads that were aligned and against the reference. The workflow removes a BAM file only
# after this script ended with exit code 0 for its CRAM file.
#
#   cram_check.sh -c run.cram -a run.bam -r reference.fa [-r second_copy.fa] \
#                 -l single|paired|nanopore -1 reads.fastq.gz [-1 more.fastq.gz ...] \
#                 [-2 reads_2.fastq.gz ...] -o report.tsv [-m run.cram.md5] [-t threads]
#
# -r   the reference that the CRAM was written against. Give the option a second time for
#      another copy of the reference that must hold the same sequences.
# -1   the FASTQ files that the aligner read: after fastp for single and paired samples,
#      the input files for nanopore samples. For a paired sample -1 takes the files of the
#      first reads and -2 the files of the second reads. A run tag with several samples
#      has one file per sample.
# -m   file for the md5 sum of the CRAM file, in the format of md5sum. It is written only
#      when every check passed.
#
# The six checks:
#   file_end       samtools quickcheck finds the header and the end-of-file marker of the CRAM.
#   index          the index next to the CRAM has the content of a new index of the file,
#                  and one sequence, read through the index, holds as many records in the
#                  CRAM as in the BAM.
#   read_count     the CRAM holds as many records as the BAM, and as many reads as the
#                  FASTQ files. A read is a record that is neither secondary nor supplementary.
#   read_content   samtools checksum gives the same sums for the FASTQ files and for the
#                  reads of the CRAM. The sums cover the name, the bases, the qualities and
#                  the flags "paired", "first read" and "second read" of every read. They
#                  do not depend on the order of the reads, and a read aligned to the
#                  reverse strand is turned back first. The names are compared as the
#                  aligners write them: the name line up to the first space or tab and,
#                  for a pair, without /1 or /2 at its end.
#   reference      every sequence of the CRAM header has the name, the length and the md5
#                  sum (M5) of the sequence at the same place in each reference file.
#   alignments     samtools checksum over all fields, in file order, gives the same sums
#                  for the BAM and for the CRAM: flag, sequence, place, mapping quality,
#                  CIGAR, mate, qualities and tags, for every record. The options are the
#                  ones that "samtools checksum --all" stands for. The tags MD and NM are
#                  left out, because samtools computes them from the reference when it
#                  reads a CRAM.
#                  The sums of samtools checksum do not change when the template length
#                  changes, or when one of the flags "secondary", "fails quality checks",
#                  "duplicate" or "supplementary" is set or cleared (seen with samtools
#                  1.22 and 1.23). So the check also compares the md5 sum of the first
#                  nine fields of every record as samtools view prints them, in file
#                  order: name, flag, sequence name, position, mapping quality, CIGAR,
#                  and sequence name, position and template length of the mate.
#
# The report has a header line and one line per check: name, "pass" or "fail", detail.
# A check whose command fails counts as failed.
# Exit code 0: every check passed. 1: at least one check failed. 2: wrong call.

set -uo pipefail

CRAM="" BAM="" LAYOUT="" REPORT="" MD5_FILE="" THREADS=1
REFERENCES=() FASTQ_1=() FASTQ_2=()
while getopts "c:a:r:l:1:2:o:m:t:" option; do
    case "$option" in
        c) CRAM=$OPTARG ;; a) BAM=$OPTARG ;; r) REFERENCES+=("$OPTARG") ;; l) LAYOUT=$OPTARG ;;
        1) FASTQ_1+=("$OPTARG") ;; 2) FASTQ_2+=("$OPTARG") ;;
        o) REPORT=$OPTARG ;; m) MD5_FILE=$OPTARG ;; t) THREADS=$OPTARG ;;
        *) exit 2 ;;
    esac
done
wrong_call() { echo "cram_check.sh: $1" >&2; exit 2; }
[[ -n "$CRAM" && -n "$BAM" && -n "$LAYOUT" && -n "$REPORT" ]] || wrong_call "give -c, -a, -l and -o"
(( ${#REFERENCES[@]} > 0 )) || wrong_call "give the reference with -r"
(( ${#FASTQ_1[@]} > 0 )) || wrong_call "give the FASTQ files with -1"
case "$LAYOUT" in
    single|nanopore) (( ${#FASTQ_2[@]} == 0 )) || wrong_call "-2 is for paired samples only" ;;
    paired) (( ${#FASTQ_2[@]} == ${#FASTQ_1[@]} )) || wrong_call "a paired sample needs as many files with -2 as with -1" ;;
    *) wrong_call "the layout is single, paired or nanopore" ;;
esac
for file in "$CRAM" "$BAM" "${REFERENCES[@]}" "${FASTQ_1[@]}" ${FASTQ_2[@]+"${FASTQ_2[@]}"}; do
    [[ -s "$file" ]] || wrong_call "$file is missing or empty"
done
REF=${REFERENCES[0]}

WORK=$(mktemp -d "${TMPDIR:-/tmp}/cram_check.XXXXXX") || exit 2
trap 'rm -rf "$WORK"' EXIT
FAILED_COPY=$(dirname "$REPORT")/$(basename "$REPORT" .tsv).failed.tsv
rm -f "$FAILED_COPY"
printf 'check\tresult\tdetail\n' > "$REPORT"
failed_checks=()
note() { # <check> <pass|fail> <detail>
    printf '%s\t%s\t%s\n' "$1" "$2" "$3" >> "$REPORT"
    [[ "$2" == pass ]] || failed_checks+=("$1")
}
first_words() { head -c 300 "$1" 2>/dev/null | tr '\n\t' '  '; }
is_number() { [[ "$1" =~ ^[0-9]+$ ]]; }
# The line of samtools checksum for all reads of the file, without its first two columns.
sums_of() { awk -F'\t' '$1 == "all" && $2 == "all"' "$1" 2>/dev/null | cut -f"$2" | tr '\t' ' '; }
file_md5() {
    if command -v md5sum > /dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi
}
# md5 sum of the first nine fields of every record that samtools view prints, in file order.
#   alignment_fields <file for the messages of samtools> <options and file for samtools view>
alignment_fields() {
    local messages=$1
    shift
    samtools view -@ "$THREADS" "$@" 2> "$messages" | cut -f1-9 | if command -v md5sum > /dev/null 2>&1; then md5sum | cut -d' ' -f1; else md5 -q; fi
}

# Writes the reads of FASTQ files as unaligned SAM records, named as the aligners name them.
#   fastq_to_sam <flag> <remove /1 and /2: yes|no> <file>...
fastq_to_sam() {
    local flag=$1 without_mate_suffix=$2
    shift 2
    gzip -dcf -- "$@" | awk -v flag="$flag" -v without_mate_suffix="$without_mate_suffix" '
        BEGIN { OFS = "\t"; bad = 0 }
        NR % 4 == 1 {
            if (substr($0, 1, 1) != "@") { bad = NR; exit }
            name = substr($0, 2)
            sub(/[ \t].*$/, "", name)
            if (without_mate_suffix == "yes") sub(/\/[12]$/, "", name)
            next
        }
        NR % 4 == 2 { bases = $0; next }
        NR % 4 == 3 { if (substr($0, 1, 1) != "+") { bad = NR; exit } next }
        {
            if (name == "" || bases == "" || length($0) != length(bases)) { bad = NR; exit }
            print name, flag, "*", 0, 0, "*", "*", 0, 0, bases, $0
        }
        END {
            if (bad == 0 && NR % 4 != 0) bad = NR
            if (bad != 0) {
                print "line " bad " does not fit a FASTQ file with four lines per read" > "/dev/stderr"
                exit 1
            }
        }'
}

# The md5 sum is taken before the checks and again after them, so that it belongs to the
# bytes that the checks read.
md5_before=$(file_md5 "$CRAM")

# file_end
if samtools quickcheck "$CRAM" 2> "$WORK/quickcheck.err"; then
    note file_end pass "the CRAM has its header and its end-of-file marker"
else
    note file_end fail "samtools quickcheck refuses the file. $(first_words "$WORK/quickcheck.err")"
fi

# index: the index must belong to this file. A new index of the file must have the same
# content, and the last sequence of the BAM that holds reads is read through both indexes.
sequence=$(samtools idxstats "$BAM" 2> "$WORK/idxstats.err" | awk -F'\t' '$1 != "*" && $3 + $4 > 0 { name = $1 } END { print name }')
if [[ ! -s "$CRAM.crai" ]]; then
    note index fail "the index $CRAM.crai is missing or empty"
elif ! samtools index -@ "$THREADS" "$CRAM" "$WORK/new.crai" 2> "$WORK/index.err"; then
    note index fail "samtools index cannot make an index of the CRAM. $(first_words "$WORK/index.err")"
elif ! cmp -s <(gzip -dc "$CRAM.crai" 2> /dev/null) <(gzip -dc "$WORK/new.crai" 2> /dev/null); then
    note index fail "the index $CRAM.crai does not have the content of a new index of the CRAM"
elif [[ -z "$sequence" ]]; then
    note index pass "the index has the content of a new index of the CRAM. No read of the BAM has a place, so no sequence was read through it"
else
    in_cram=$(samtools view -@ "$THREADS" -c --input-fmt-option "reference=$REF" "$CRAM" "$sequence" 2> "$WORK/index_cram.err") || in_cram="not readable"
    in_bam=$(samtools view -@ "$THREADS" -c "$BAM" "$sequence" 2> "$WORK/index_bam.err") || in_bam="not readable"
    detail="the index has the content of a new index of the CRAM. Records on $sequence, read through the index: CRAM $in_cram, BAM $in_bam"
    if is_number "$in_cram" && [[ "$in_cram" == "$in_bam" ]]; then
        note index pass "$detail"
    else
        note index fail "$detail"
    fi
fi

# Sums of the reads in the FASTQ files. read_count and read_content use them.
{
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    if [[ "$LAYOUT" == paired ]]; then
        fastq_to_sam 77 yes "${FASTQ_1[@]}" && fastq_to_sam 141 yes "${FASTQ_2[@]}"
    else
        fastq_to_sam 4 no "${FASTQ_1[@]}"
    fi
} 2> "$WORK/fastq_to_sam.err" | samtools checksum -T -o "$WORK/fastq.chk" - 2> "$WORK/fastq_checksum.err"
fastq_status=$?
# columns: group, QC, count, flag+seq, +name, +qual, +aux, combined
fastq_reads=$(sums_of "$WORK/fastq.chk" 3)
fastq_sums=$(sums_of "$WORK/fastq.chk" 3-6)
if (( fastq_status != 0 )) || ! is_number "$fastq_reads"; then
    fastq_reads="not readable"
    fastq_sums="not readable ($(first_words "$WORK/fastq_to_sam.err")$(first_words "$WORK/fastq_checksum.err"))"
fi

# read_count
cram_records=$(samtools view -@ "$THREADS" -c --input-fmt-option "reference=$REF" "$CRAM" 2> "$WORK/count.err") || cram_records="not readable"
bam_records=$(samtools view -@ "$THREADS" -c "$BAM" 2>> "$WORK/count.err") || bam_records="not readable"
cram_reads=$(samtools view -@ "$THREADS" -c -F 0x900 --input-fmt-option "reference=$REF" "$CRAM" 2>> "$WORK/count.err") || cram_reads="not readable"
detail="records: CRAM $cram_records, BAM $bam_records. Reads: CRAM $cram_reads, FASTQ $fastq_reads"
if is_number "$cram_records" && (( cram_records > 0 )) && [[ "$cram_records" == "$bam_records" && "$cram_reads" == "$fastq_reads" ]]; then
    note read_count pass "$detail"
else
    note read_count fail "$detail"
fi

# read_content
samtools checksum -@ "$THREADS" -T --input-fmt-option "reference=$REF" -o "$WORK/cram.chk" "$CRAM" 2> "$WORK/cram_checksum.err"
cram_status=$?
cram_sums=$(sums_of "$WORK/cram.chk" 3-6)
(( cram_status == 0 )) && [[ -n "$cram_sums" ]] || cram_sums="not readable ($(first_words "$WORK/cram_checksum.err"))"
detail="count and sums over flag and bases, name, qualities. FASTQ [$fastq_sums], CRAM [$cram_sums]"
if (( fastq_status == 0 && cram_status == 0 )) && is_number "$fastq_reads" && [[ "$fastq_sums" == "$cram_sums" ]]; then
    note read_content pass "$detail"
else
    note read_content fail "$detail"
fi

# reference
sq_lines() {
    awk -F'\t' '$1 == "@SQ" {
        name = len = m5 = ""
        for (i = 2; i <= NF; i++) {
            if ($i ~ /^SN:/) name = substr($i, 4)
            if ($i ~ /^LN:/) len = substr($i, 4)
            if ($i ~ /^M5:/) m5 = substr($i, 4)
        }
        print name "\t" len "\t" m5
    }'
}
samtools view -H "$CRAM" 2> "$WORK/header.err" | sq_lines > "$WORK/header.sq"
header_status=$?
in_header=$(wc -l < "$WORK/header.sq" | tr -d ' ')
without_m5=$(awk -F'\t' '$3 == ""' "$WORK/header.sq" | wc -l | tr -d ' ')
reference_problem=""
if (( header_status != 0 || in_header == 0 )); then
    reference_problem="the header of the CRAM is not readable or names no sequence"
elif (( without_m5 > 0 )); then
    reference_problem="$without_m5 of $in_header sequences of the CRAM header have no md5 sum (M5)"
else
    for reference in "${REFERENCES[@]}"; do
        if ! samtools dict "$reference" 2> "$WORK/dict.err" | sq_lines > "$WORK/reference.sq"; then
            reference_problem="samtools dict cannot read $reference"
            break
        fi
        if ! cmp -s "$WORK/header.sq" "$WORK/reference.sq"; then
            differing=$(diff "$WORK/header.sq" "$WORK/reference.sq" | grep -c '^[<>]')
            reference_problem="the CRAM header names $in_header sequences, $reference holds $(wc -l < "$WORK/reference.sq" | tr -d ' '). $differing lines of name, length and md5 sum differ"
            break
        fi
    done
fi
if [[ -z "$reference_problem" ]]; then
    note reference pass "the $in_header sequences of the CRAM header have the name, the length and the md5 sum of the sequences in ${REFERENCES[*]}"
else
    note reference fail "$reference_problem"
fi

# alignments. The options are written out, so that the check does not change when a later
# samtools gives --all another meaning.
ALL_FIELDS=(-P -C -M -O -c -b 0xfff -f 0 -F 0 -z all,cigarx -t '*,cF,MD,NM')
samtools checksum -@ "$THREADS" "${ALL_FIELDS[@]}" -T -o "$WORK/bam_all.chk" "$BAM" 2> "$WORK/bam_all.err"
bam_status=$?
samtools checksum -@ "$THREADS" "${ALL_FIELDS[@]}" -T --input-fmt-option "reference=$REF" -o "$WORK/cram_all.chk" "$CRAM" 2> "$WORK/cram_all.err"
cram_all_status=$?
# columns: group, QC, count, flag+seq, +name, +qual, +aux, +chr/pos, +cigar, +mate, combined
bam_all=$(sums_of "$WORK/bam_all.chk" 3-11)
cram_all=$(sums_of "$WORK/cram_all.chk" 3-11)
(( bam_status == 0 )) && [[ -n "$bam_all" ]] || bam_all="not readable ($(first_words "$WORK/bam_all.err"))"
(( cram_all_status == 0 )) && [[ -n "$cram_all" ]] || cram_all="not readable ($(first_words "$WORK/cram_all.err"))"
bam_fields=$(alignment_fields "$WORK/bam_fields.err" "$BAM")
bam_fields_status=$?
cram_fields=$(alignment_fields "$WORK/cram_fields.err" --input-fmt-option "reference=$REF" "$CRAM")
cram_fields_status=$?
(( bam_fields_status == 0 )) && [[ -n "$bam_fields" ]] || bam_fields="not readable ($(first_words "$WORK/bam_fields.err"))"
(( cram_fields_status == 0 )) && [[ -n "$cram_fields" ]] || cram_fields="not readable ($(first_words "$WORK/cram_fields.err"))"
detail="count and sums over flag and bases, name, qualities, tags, place, mapping quality and CIGAR, mate, all. BAM [$bam_all], CRAM [$cram_all]. md5 sum of the first nine fields of all records in file order: BAM $bam_fields, CRAM $cram_fields"
if (( bam_status == 0 && cram_all_status == 0 && bam_fields_status == 0 && cram_fields_status == 0 )) \
        && [[ "$bam_all" == "$cram_all" && "$(wc -w <<< "$bam_all" | tr -d ' ')" == 9 && "$bam_fields" == "$cram_fields" ]]; then
    note alignments pass "$detail"
else
    note alignments fail "$detail"
fi

md5_after=$(file_md5 "$CRAM")
if [[ -z "$md5_before" || "$md5_before" != "$md5_after" ]]; then
    note file_end fail "the CRAM file changed while it was checked (md5 sum $md5_before before, $md5_after after)"
fi

if (( ${#failed_checks[@]} > 0 )); then
    cp "$REPORT" "$FAILED_COPY"
    names=$(printf '%s\n' "${failed_checks[@]}" | awk '!seen[$0]++' | paste -sd, - | sed 's/,/, /g')
    echo "The CRAM file $CRAM failed its checks: $names. The BAM file $BAM is kept. See $FAILED_COPY." >&2
    exit 1
fi
if [[ -n "$MD5_FILE" ]]; then
    printf '%s  %s\n' "$md5_after" "$(basename "$CRAM")" > "$MD5_FILE"
fi
exit 0
