#!/bin/bash
# Checks the CRAM file of a run tag against the BAM file it was written from, against the
# reads that were aligned and against the reference. The workflow removes a BAM file only
# after this script ended with exit code 0 for its CRAM file.
#
#   cram_check.sh -c run.cram -a run.bam -r reference.fa [-r second_copy.fa] \
#                 -l single|paired|nanopore -1 reads.fastq.gz [-1 more.fastq.gz ...] \
#                 [-2 reads_2.fastq.gz ...] -o report.tsv [-m run.cram.md5]
#                 [-s run_reference.tsv] [-b checked_bam.md5]
#                 [-n cram_samples.txt -i <sample> [-i <sample> ...]] [-t threads]
#
# -r   the reference that the CRAM was written against. Give the option a second time for
#      another copy of the reference that must hold the same sequences.
# -1   the FASTQ files that the aligner read: after fastp for single and paired samples,
#      the input files for nanopore samples. For a paired sample -1 takes the files of the
#      first reads and -2 the files of the second reads. A run tag with several samples
#      has one file per sample.
# -m   file for the md5 sums of the CRAM file and of its index, in the format of md5sum.
# -s   file for the name, the length and the md5 sum of each sequence that the CRAM was
#      checked against, one line per sequence. It holds no sequence without bases.
# -b   file for the md5 sums of the BAM file and of the CRAM file that was compared with it.
# -n   file for the list of samples. The file of -m then also gets the md5 sum of this list, so
#      the list belongs to this CRAM file. A line holds the name of a sample and the md5 sums of
#      its read files. The script computes these sums, so the list tells which reads were aligned.
# -i   one sample of this list: its name and, for each read file that the run fetched, two more
#      words, with tabs in between. The first word says what is known about the file, and the second
#      is its path:
#        <md5 sum>  the sum of the file in the sample sheet. Another sum stops the script.
#        -          the sample sheet has no sum of the file.
#        unpacked   the workflow packed the reads itself, as it does with reads from SRA. A second
#                   run packs the same reads into other bytes, so the sum is that of the reads
#                   without the packing.
#
# The six checks:
#   file_end       samtools quickcheck finds the header and the end-of-file marker of the CRAM,
#                  and the file did not change during the checks.
#   index          the index next to the CRAM has the content of a new index of the file,
#                  and one sequence, read through the index, holds as many records in the
#                  CRAM as in the BAM. The index did not change during the checks.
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
#                  sum (M5) of the sequence at the same place in each reference file. A
#                  sequence without bases does not count, in the header and in the files.
#                  bowtie2 leaves it out unless it is the last one, and samtools dict lists
#                  it with the length 0. The report names the sequences that were left out.
#   alignments     samtools checksum, in file order, gives the same sums for the BAM and for the
#                  CRAM: flag, bases, name, qualities, tags, place, mapping quality and CIGAR
#                  of every record. The options are the ones that "samtools checksum --all"
#                  stands for, without -M. The tags MD and NM are left out, because samtools
#                  computes them from the reference when it reads a CRAM.
#                  The first nine fields of every record, as samtools view prints them, are
#                  the same in file order: name, flag, sequence name, position, mapping
#                  quality, CIGAR, and sequence name, position and template length of the
#                  mate. Only this comparison covers the three fields of the mate and the
#                  flags "secondary", "fails quality checks", "duplicate" and
#                  "supplementary". The sums of samtools checksum do not change with these
#                  flags (seen with samtools 1.22, 1.23 and 1.25). Its option -M adds a sum
#                  over the mate fields. That sum includes the sign of the template length,
#                  and it is wrong before samtools 1.24, so the script does not use it.
#                  One difference is accepted: the template length has the other sign and
#                  the same number, and the mate is on the same sequence and at the same
#                  position. The CRAM does not store the sign of such a pair, and samtools
#                  with htslib 1.23 or later can give the plus sign to the other record. With
#                  an older htslib, which does not do this, the difference fails the check.
#                  The BAM file did not change during the checks.
#
# The report has a header line and one line per check: name, "pass" or "fail", detail.
# A check whose command fails counts as failed.
# The files of -o, -m, -s, -b and -n are written only when every check passed, the report last. So a
# report means that the checks were finished and that the other files are there. When a
# check fails, the report goes to a file next to it whose name ends with .failed.tsv.
# Exit code 0: every check passed. 1: at least one check failed. 2: the checks could not start,
# or their files could not be written. 3: a read file is not the one in the sample sheet, so the
# checks did not start.

set -uo pipefail

CRAM="" BAM="" LAYOUT="" REPORT="" MD5_FILE="" SEQUENCES="" BAM_MD5_FILE="" SAMPLES_FILE="" THREADS=1
REFERENCES=() FASTQ_1=() FASTQ_2=() SAMPLE_LINES=()
while getopts "c:a:r:l:1:2:o:m:s:b:n:i:t:" option; do
    case "$option" in
        c) CRAM=$OPTARG ;; a) BAM=$OPTARG ;; r) REFERENCES+=("$OPTARG") ;; l) LAYOUT=$OPTARG ;;
        1) FASTQ_1+=("$OPTARG") ;; 2) FASTQ_2+=("$OPTARG") ;;
        o) REPORT=$OPTARG ;; m) MD5_FILE=$OPTARG ;; s) SEQUENCES=$OPTARG ;; b) BAM_MD5_FILE=$OPTARG ;;
        n) SAMPLES_FILE=$OPTARG ;; i) SAMPLE_LINES+=("$OPTARG") ;; t) THREADS=$OPTARG ;;
        *) exit 2 ;;
    esac
done
wrong_call() { echo "cram_check.sh: $1" >&2; exit 2; }
cannot_check() { echo "Cannot check the CRAM file $CRAM. $1" >&2; exit 2; }
[[ -n "$CRAM" && -n "$BAM" && -n "$LAYOUT" && -n "$REPORT" ]] || wrong_call "give -c, -a, -l and -o"
(( ${#REFERENCES[@]} > 0 )) || wrong_call "give the reference with -r"
(( ${#FASTQ_1[@]} > 0 )) || wrong_call "give the FASTQ files with -1"
if [[ -n "$SAMPLES_FILE" ]]; then
    [[ -n "$MD5_FILE" ]] && (( ${#SAMPLE_LINES[@]} > 0 )) || wrong_call "-n needs -m and at least one sample with -i"
fi
case "$LAYOUT" in
    single|nanopore) (( ${#FASTQ_2[@]} == 0 )) || wrong_call "-2 is for paired samples only" ;;
    paired) (( ${#FASTQ_2[@]} == ${#FASTQ_1[@]} )) || wrong_call "a paired sample needs as many files with -2 as with -1" ;;
    *) wrong_call "the layout is single, paired or nanopore" ;;
esac
for file in "$CRAM" "$BAM" "${REFERENCES[@]}" "${FASTQ_1[@]}" ${FASTQ_2[@]+"${FASTQ_2[@]}"}; do
    [[ -s "$file" ]] || cannot_check "The file $file is missing or empty. Move it aside and start the workflow again."
done
REF=${REFERENCES[0]}

TEMPORARY=${TMPDIR:-/tmp}
WORK=$(mktemp -d "${TEMPORARY%/}/cram_check.XXXXXX") ||
    cannot_check "The script cannot make a folder in $TEMPORARY. Set TMPDIR to a folder that you can write to and start the workflow again."
trap 'rm -rf "$WORK"' EXIT
FAILED_COPY=$(dirname "$REPORT")/$(basename "$REPORT" .tsv).failed.tsv
# Files of an earlier check must not look like the result of this one.
rm -f "$FAILED_COPY" "$REPORT" "$REPORT.part" ${MD5_FILE:+"$MD5_FILE"} ${SEQUENCES:+"$SEQUENCES"} ${BAM_MD5_FILE:+"$BAM_MD5_FILE"} \
    ${SAMPLES_FILE:+"$SAMPLES_FILE"}
NEW_REPORT=$WORK/report.tsv
printf 'check\tresult\tdetail\n' > "$NEW_REPORT"
failed_checks=()
note() { # <check> <pass|fail> <detail>
    printf '%s\t%s\t%s\n' "$1" "$2" "$3" >> "$NEW_REPORT"
    [[ "$2" == pass ]] || failed_checks+=("$1")
}
first_words() { head -c 300 "$1" 2>/dev/null | tr '\n\t' '  ' | sed 's/ *$//'; }
is_number() { [[ "$1" =~ ^[0-9]+$ ]]; }
# The line of samtools checksum for all reads of the file, without its first two columns.
sums_of() { awk -F'\t' '$1 == "all" && $2 == "all"' "$1" 2>/dev/null | cut -f"$2" | tr '\t' ' '; }
file_md5() {
    if command -v md5sum > /dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi
}
# An md5 sum has 32 characters, and each is a digit or a letter from a to f.
is_md5() { [[ ${#1} == 32 && "$1" != *[!0-9a-f]* ]]; }
# md5 sum of the first nine fields of every record that samtools view prints, in file order.
#   alignment_fields <file for the messages of samtools> <options and file for samtools view>
alignment_fields() {
    local messages=$1
    shift
    samtools view -@ "$THREADS" "$@" 2> "$messages" | cut -f1-9 | if command -v md5sum > /dev/null 2>&1; then md5sum | cut -d' ' -f1; else md5 -q; fi
}

# Tells whether samtools uses htslib 1.23 or later. Its CRAM reader can exchange the signs of the two template
# lengths of a pair that starts at one position ("Correct TLEN assignment in CRAM decode" in the htslib release notes).
reader_exchanges_signs() {
    local version
    version=$(samtools --version 2> /dev/null | awk '$1 == "Using" && $2 == "htslib" { print $3 }')
    [[ "$version" =~ ^([0-9]+)\.([0-9]+) ]] || return 1
    (( 10#${BASH_REMATCH[1]} > 1 || (10#${BASH_REMATCH[1]} == 1 && 10#${BASH_REMATCH[2]} >= 23) ))
}
# Compares the first nine fields of the BAM and of the CRAM record by record. It prints the number of records with
# the other sign that is accepted, the number of all other records that differ, and the first of these.
#   compare_fields <accept the other sign: 1|0>
compare_fields() {
    paste <(samtools view -@ "$THREADS" "$BAM" 2> /dev/null | cut -f1-9 || : > "$WORK/fields_not_read") \
          <(samtools view -@ "$THREADS" --input-fmt-option "reference=$REF" "$CRAM" 2> /dev/null | cut -f1-9 || : > "$WORK/fields_not_read") |
        awk -F'\t' -v accept="$1" '
            function record(start,    text, i) {
                text = $start
                for (i = start + 1; i < start + 9; i++) text = text " " $i
                return text
            }
            # paste writes one empty column when a file has no more records.
            NF == 10 {
                if (++differing == 1) first = "record " sprintf("%.0f", NR) ": BAM [" ($1 == "" ? "no record" : record(1)) "], CRAM [" ($1 == "" ? record(2) : "no record") "]"
                next
            }
            {
                other = 0
                for (i = 1; i <= 8; i++) if (($i "") != ($(i + 9) "")) other = 1
                if (!other && ($9 "") == ($18 "")) next
                in_bam = $9; in_cram = $18
                sub(/^-/, "", in_bam); sub(/^-/, "", in_cram)
                if (accept && !other && $7 == "=" && ($8 "") == ($4 "") && (in_bam "") == (in_cram "")) { signs++; next }
                if (++differing == 1) first = "record " sprintf("%.0f", NR) ": BAM [" record(1) "], CRAM [" record(10) "]"
            }
            END { printf "%.0f\t%.0f\t%s\n", signs, differing, first }'
}

# md5 sum of the reads in a packed file, without the packing. It is empty when the file is damaged.
unpacked_md5() {
    gzip -dc -- "$1" 2> /dev/null | if command -v md5sum > /dev/null 2>&1; then md5sum | cut -d' ' -f1; else md5 -q; fi
}

# The list of samples. It comes first, because the other checks are of no use for the wrong reads.
other_reads=0
for sample in ${SAMPLE_LINES[@]+"${SAMPLE_LINES[@]}"}; do
    IFS=$'\t' read -r -a words <<< "$sample"
    line=${words[0]}
    for (( word = 1; word < ${#words[@]}; word += 2 )); do
        known=${words[word]} file=${words[word + 1]:-}
        [[ -s "$file" ]] || cannot_check "The file $file is missing or empty. Move it aside and start the workflow again."
        if [[ "$known" == unpacked ]]; then sum=$(unpacked_md5 "$file"); else sum=$(file_md5 "$file"); fi
        (( $? == 0 )) && is_md5 "$sum" ||
            cannot_check "The script cannot compute the md5 sum of the reads in $file. Move the file aside and start the workflow again."
        if is_md5 "$known" && [[ "$known" != "$sum" ]]; then
            echo "The read file $file of the sample ${words[0]} has the md5 sum $sum. The sample sheet lists $known." >&2
            other_reads=1
        fi
        line+=$'\t'$sum
    done
    printf '%s\n' "$line" >> "$WORK/samples.txt"
done
(( other_reads == 0 )) || exit 3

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

# The md5 sums are taken before the checks and again after them, so that they belong to the
# bytes that the checks read. A missing index has no md5 sum.
md5_before=$(file_md5 "$CRAM")
index_md5_before=$(file_md5 "$CRAM.crai" 2> /dev/null)
bam_md5_before=$(file_md5 "$BAM")

# file_end
if samtools quickcheck "$CRAM" 2> "$WORK/quickcheck.err"; then
    note file_end pass "the CRAM has its header and its end-of-file marker"
else
    note file_end fail "samtools quickcheck refuses the file. $(first_words "$WORK/quickcheck.err")"
fi

# index: the index must belong to this file. A new index of the file must have the same
# content, and the last sequence of the BAM that holds reads is read through both indexes.
index_of_bam=true
samtools idxstats "$BAM" > "$WORK/idxstats.tsv" 2> "$WORK/idxstats.err" || index_of_bam=false
# An empty output looks like a BAM file without a placed read, so the output must name every sequence of the header.
in_bam_header=$(samtools view -H "$BAM" 2>> "$WORK/idxstats.err" | awk '/^@SQ\t/ { number++ } END { print number + 0 }') || index_of_bam=false
in_idxstats=$(awk -F'\t' '$1 != "*"' "$WORK/idxstats.tsv" | wc -l | tr -d ' ')
sequence=$(awk -F'\t' '$1 != "*" && $3 + $4 > 0 { name = $1 } END { print name }' "$WORK/idxstats.tsv") || index_of_bam=false
if [[ ! -s "$CRAM.crai" ]]; then
    note index fail "the index $CRAM.crai is missing or empty"
elif ! samtools index -@ "$THREADS" "$CRAM" "$WORK/new.crai" 2> "$WORK/index.err"; then
    note index fail "samtools index cannot make an index of the CRAM. $(first_words "$WORK/index.err")"
# cmp cannot see that gzip failed, so both files are unpacked first. samtools does not read a cut index.
elif ! gzip -dc "$CRAM.crai" > "$WORK/index.txt" 2> "$WORK/index.err"; then
    note index fail "the index $CRAM.crai is damaged. $(first_words "$WORK/index.err")"
elif ! gzip -dc "$WORK/new.crai" > "$WORK/new_index.txt" 2> "$WORK/index.err"; then
    note index fail "the new index of the CRAM is damaged. $(first_words "$WORK/index.err")"
elif ! cmp -s "$WORK/index.txt" "$WORK/new_index.txt"; then
    note index fail "the index $CRAM.crai does not have the content of a new index of the CRAM"
elif [[ "$index_of_bam" == false ]]; then
    note index fail "samtools idxstats cannot read the BAM file. $(first_words "$WORK/idxstats.err")"
elif [[ "$in_idxstats" != "$in_bam_header" ]]; then
    note index fail "samtools idxstats lists $in_idxstats of the $in_bam_header sequences in the header of the BAM file. $(first_words "$WORK/idxstats.err")"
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
# Splits the lines of sq_lines: the sequences with bases stay in the file, and the names of the others are added to without_bases.txt.
leave_out_empty_sequences() {
    awk -F'\t' '$2 == "0" { print $1 }' "$1" >> "$WORK/without_bases.txt" &&
    awk -F'\t' '$2 != "0"' "$1" > "$1.part" && mv -f "$1.part" "$1"
}
# Names the first sequences of <file> that are not in <other file>, and tells how many more there are.
#   only_in <file> <other file>
only_in() {
    awk -F'\t' 'FILENAME == ARGV[1] { seen[$0] = 1; next }
        !($0 in seen) { if (++number <= 3) text = text (number > 1 ? ", " : "") $1 " (length " $2 ", md5 sum " $3 ")" }
        END { if (number > 3) text = text " and " number - 3 " more"; print text }' "$2" "$1"
}
# Says in words how the sequences of the CRAM header and of the FASTA file differ.
describe_other_sequences() {
    local in_cram in_fasta
    in_cram=$(only_in "$WORK/header.sq" "$WORK/reference.sq")
    in_fasta=$(only_in "$WORK/reference.sq" "$WORK/header.sq")
    if [[ -n "$in_cram" ]]; then printf '. Only in the CRAM header: %s' "$in_cram"; fi
    if [[ -n "$in_fasta" ]]; then printf '. Only in the FASTA file: %s' "$in_fasta"; fi
    # Both files hold the same sequences, so the order differs, or one file names a sequence more often.
    if [[ -z "$in_cram$in_fasta" ]]; then
        paste <(cut -f1 "$WORK/header.sq") <(cut -f1 "$WORK/reference.sq") | awk -F'\t' '
            !found && $1 "" != $2 "" {
                found = 1
                printf ". Sequence %d is %s in the CRAM header and %s in the FASTA file", NR, $1 == "" ? "missing" : $1, $2 == "" ? "missing" : $2
            }'
    fi
}
: > "$WORK/without_bases.txt"
samtools view -H "$CRAM" 2> "$WORK/header.err" | sq_lines > "$WORK/header.sq" && leave_out_empty_sequences "$WORK/header.sq"
header_status=$?
in_header=$(wc -l < "$WORK/header.sq" | tr -d ' ')
without_m5=$(awk -F'\t' '$3 == ""' "$WORK/header.sq" | wc -l | tr -d ' ')
reference_problem=""
if (( header_status != 0 || in_header == 0 )); then
    reference_problem="the header of the CRAM is not readable or names no sequence with bases"
elif (( without_m5 > 0 )); then
    reference_problem="$without_m5 of $in_header sequences of the CRAM header have no md5 sum (M5)"
else
    for reference in "${REFERENCES[@]}"; do
        if ! { samtools dict "$reference" 2> "$WORK/dict.err" | sq_lines > "$WORK/reference.sq" && leave_out_empty_sequences "$WORK/reference.sq"; }; then
            reference_problem="samtools dict cannot read $reference"
            break
        fi
        if ! cmp -s "$WORK/header.sq" "$WORK/reference.sq"; then
            reference_problem="the CRAM header names $in_header sequences with bases, $reference holds $(wc -l < "$WORK/reference.sq" | tr -d ' ')$(describe_other_sequences)"
            break
        fi
    done
fi
left_out=$(awk '!seen[$0]++ { text = text (text == "" ? "" : ", ") $0 } END { print text }' "$WORK/without_bases.txt")
[[ -z "$left_out" ]] || left_out=". These sequences have no bases and were left out: $left_out"
if [[ -z "$reference_problem" ]]; then
    note reference pass "the $in_header sequences of the CRAM header have the name, the length and the md5 sum of the sequences in ${REFERENCES[*]}$left_out"
else
    note reference fail "$reference_problem$left_out"
fi

# alignments. The options are written out, so that the check does not change when a later
# samtools gives --all another meaning. Without -M there is no sum over the mate fields.
ALL_FIELDS=(-P -C -O -c -b 0xfff -f 0 -F 0 -z all,cigarx -t '*,cF,MD,NM')
samtools checksum -@ "$THREADS" "${ALL_FIELDS[@]}" -T -o "$WORK/bam_all.chk" "$BAM" 2> "$WORK/bam_all.err"
bam_status=$?
samtools checksum -@ "$THREADS" "${ALL_FIELDS[@]}" -T --input-fmt-option "reference=$REF" -o "$WORK/cram_all.chk" "$CRAM" 2> "$WORK/cram_all.err"
cram_all_status=$?
# columns: group, QC, count, flag+seq, +name, +qual, +aux, +chr/pos, +cigar, combined
bam_all=$(sums_of "$WORK/bam_all.chk" 3-10)
cram_all=$(sums_of "$WORK/cram_all.chk" 3-10)
(( bam_status == 0 )) && [[ -n "$bam_all" ]] || bam_all="not readable ($(first_words "$WORK/bam_all.err"))"
(( cram_all_status == 0 )) && [[ -n "$cram_all" ]] || cram_all="not readable ($(first_words "$WORK/cram_all.err"))"
bam_fields=$(alignment_fields "$WORK/bam_fields.err" "$BAM")
bam_fields_status=$?
cram_fields=$(alignment_fields "$WORK/cram_fields.err" --input-fmt-option "reference=$REF" "$CRAM")
cram_fields_status=$?
(( bam_fields_status == 0 )) && [[ -n "$bam_fields" ]] || bam_fields="not readable ($(first_words "$WORK/bam_fields.err"))"
(( cram_fields_status == 0 )) && [[ -n "$cram_fields" ]] || cram_fields="not readable ($(first_words "$WORK/cram_fields.err"))"
detail="count and sums over flag and bases, name, qualities, tags, place, mapping quality and CIGAR, all. BAM [$bam_all], CRAM [$cram_all]. md5 sum of the first nine fields of all records in file order: BAM $bam_fields, CRAM $cram_fields"
same_fields=false
if (( bam_fields_status == 0 && cram_fields_status == 0 )); then
    if [[ "$bam_fields" == "$cram_fields" ]]; then
        same_fields=true
    else
        accept=0
        if reader_exchanges_signs; then accept=1; fi
        # The variables stay empty when the comparison fails, and the check then fails too.
        IFS=$'\t' read -r signs differing first < <(compare_fields "$accept" || : > "$WORK/fields_not_read")
        if [[ -e "$WORK/fields_not_read" ]] || ! is_number "$signs" || ! is_number "$differing"; then
            detail+=". The records could not be compared one by one"
        else
            if (( signs > 0 )); then
                detail+=". Records with the other sign of the template length in the CRAM: $signs. Their mates start at the same position, and samtools with htslib 1.23 or later can exchange the signs of such a pair"
            fi
            if (( differing > 0 )); then
                detail+=". Records that differ in these fields, compared one by one in file order: $differing. The first is $first"
            elif (( signs > 0 )); then
                same_fields=true
            fi
        fi
    fi
fi
if (( bam_status == 0 && cram_all_status == 0 )) \
        && [[ "$bam_all" == "$cram_all" && "$(wc -w <<< "$bam_all" | tr -d ' ')" == 8 && "$same_fields" == true ]]; then
    note alignments pass "$detail"
else
    note alignments fail "$detail"
fi

md5_after=$(file_md5 "$CRAM")
if ! is_md5 "$md5_before" || [[ "$md5_before" != "$md5_after" ]]; then
    note file_end fail "the CRAM file changed while it was checked, or it has no md5 sum (before '$md5_before', after '$md5_after')"
fi
index_md5_after=$(file_md5 "$CRAM.crai" 2> /dev/null)
if ! is_md5 "$index_md5_before" || [[ "$index_md5_before" != "$index_md5_after" ]]; then
    note index fail "the index changed while the CRAM file was checked, or it has no md5 sum (before '$index_md5_before', after '$index_md5_after')"
fi
bam_md5_after=$(file_md5 "$BAM")
if ! is_md5 "$bam_md5_before" || [[ "$bam_md5_before" != "$bam_md5_after" ]]; then
    note alignments fail "the BAM file changed while the CRAM file was checked, or it has no md5 sum (before '$bam_md5_before', after '$bam_md5_after')"
fi

if (( ${#failed_checks[@]} > 0 )); then
    cp "$NEW_REPORT" "$FAILED_COPY"
    names=$(printf '%s\n' "${failed_checks[@]}" | awk '!seen[$0]++' | paste -sd, - | sed 's/,/, /g')
    echo "The CRAM file $CRAM failed its checks: $names. The BAM file $BAM is kept. See $FAILED_COPY." >&2
    exit 1
fi
cannot_write() { cannot_check "The script cannot write $1. Check the free space of its folder and start the workflow again."; }
sums=("$md5_after" "$(basename "$CRAM")" "$index_md5_after" "$(basename "$CRAM").crai")
if [[ -n "$SAMPLES_FILE" ]]; then
    cp "$WORK/samples.txt" "$SAMPLES_FILE" || cannot_write "$SAMPLES_FILE"
    samples_md5=$(file_md5 "$WORK/samples.txt")
    is_md5 "$samples_md5" || cannot_check "The script cannot compute the md5 sum of $WORK/samples.txt. Start the workflow again."
    sums+=("$samples_md5" "$(basename "$SAMPLES_FILE")")
fi
if [[ -n "$MD5_FILE" ]]; then
    printf '%s  %s\n' "${sums[@]}" > "$MD5_FILE" || cannot_write "$MD5_FILE"
fi
if [[ -n "$BAM_MD5_FILE" ]]; then
    printf '%s  %s\n' "$bam_md5_after" "$(basename "$BAM")" "$md5_after" "$(basename "$CRAM")" > "$BAM_MD5_FILE" || cannot_write "$BAM_MD5_FILE"
fi
if [[ -n "$SEQUENCES" ]]; then
    cp "$WORK/header.sq" "$SEQUENCES" || cannot_write "$SEQUENCES"
fi
# The report gets its name in one step, so a stopped copy leaves no part of it under that name.
cp "$NEW_REPORT" "$REPORT.part" && mv -f "$REPORT.part" "$REPORT" || {
    rm -f "$REPORT.part"
    cannot_write "$REPORT"
}
exit 0
