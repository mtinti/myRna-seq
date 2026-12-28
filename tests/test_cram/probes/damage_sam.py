#!/usr/bin/env python3
"""Change one thing in an alignment, for the probes of the CRAM checks.

    samtools view -h in.bam | python damage_sam.py <damage> | samtools view -C -T reference.fa -o out.cram -

The script reads SAM with its header and writes SAM. It ends with exit code 3 when the
file holds no record that the damage fits, so that a probe cannot pass by doing nothing.

Damages:
  unchanged                 nothing
  read_removed              the first placed read is left out
  unplaced_read_removed     the first read without a place is left out
  unplaced_reads_removed    every read without a place is left out
  base_changed              one base of the first placed read is changed
  quality_changed           one quality of the first placed read is changed
  name_changed              the name of the first placed read gets one more letter
  strand_flag_changed       the first placed read is flagged as on the other strand
  mate_flags_exchanged      the first read of a pair is flagged as second read, or the reverse
  alignment_moved           the last placed read starts one base later
  cigar_changed             the first base of the first placed read becomes a soft clip
  mapping_quality_changed   the mapping quality of the first placed read is changed by one
  duplicate_flag_changed    the duplicate flag of the first placed read is turned over
  quality_fail_flag_changed the flag "fails quality checks" of the first placed read is turned over
  read_made_secondary       the first placed read is flagged as a secondary record
  read_made_supplementary   the first placed read is flagged as a supplementary record
  tag_changed               the alignment score (tag AS) of the first placed read is lowered by one
  text_tag_changed          the first tag with a letter or a text of the first placed read is changed
                            (not MD, RG, PG or SA)
  mate_place_changed        the mate of the first placed read with a placed mate starts one base later
  template_length_changed   the template length of the same read is one base longer
  secondary_removed         the first secondary record is left out
  supplementary_removed     the first supplementary record is left out
"""
import re
import sys

UNPLACED, MATE_UNPLACED, REVERSE, FIRST, SECOND, SECONDARY, QUALITY_FAIL, DUPLICATE, SUPPLEMENTARY = 0x4, 0x8, 0x10, 0x40, 0x80, 0x100, 0x200, 0x400, 0x800


def is_read(flag):
    return not flag & (SECONDARY | SUPPLEMENTARY)


def is_placed_read(flag):
    return is_read(flag) and not flag & UNPLACED


def main():
    damage = sys.argv[1]
    header, records = [], []
    for line in sys.stdin:
        (header if line.startswith("@") else records).append(line.rstrip("\n"))
    fields = [record.split("\t") for record in records]
    flags = [int(record[1]) for record in fields]

    def first(condition):
        for index, flag in enumerate(flags):
            if condition(index, flag):
                return index
        sys.stderr.write(f"damage_sam.py: no record fits the damage {damage}\n")
        sys.exit(3)

    placed = lambda index, flag: is_placed_read(flag)  # noqa: E731
    if damage == "unchanged":
        pass
    elif damage == "read_removed":
        del fields[first(placed)]
    elif damage == "unplaced_read_removed":
        del fields[first(lambda index, flag: is_read(flag) and flag & UNPLACED)]
    elif damage == "unplaced_reads_removed":
        first(lambda index, flag: is_read(flag) and flag & UNPLACED)
        fields = [record for record, flag in zip(fields, flags) if not (is_read(flag) and flag & UNPLACED)]
    elif damage == "base_changed":
        record = fields[first(placed)]
        record[9] = record[9][:10] + ("C" if record[9][10] != "C" else "G") + record[9][11:]
    elif damage == "quality_changed":
        record = fields[first(placed)]
        record[10] = record[10][:10] + ("5" if record[10][10] != "5" else "6") + record[10][11:]
    elif damage == "name_changed":
        fields[first(placed)][0] += "x"
    elif damage == "strand_flag_changed":
        record = fields[first(placed)]
        record[1] = str(int(record[1]) ^ REVERSE)
    elif damage == "mate_flags_exchanged":
        record = fields[first(lambda index, flag: is_read(flag) and flag & (FIRST | SECOND))]
        record[1] = str(int(record[1]) ^ (FIRST | SECOND))
    elif damage == "alignment_moved":
        first(placed)
        last = max(index for index, flag in enumerate(flags) if is_placed_read(flag))
        fields[last][3] = str(int(fields[last][3]) + 1)
    elif damage == "cigar_changed":
        index = first(lambda index, flag: is_placed_read(flag) and re.match(r"^\d+M", fields[index][5]))
        record = fields[index]
        length = int(re.match(r"^(\d+)M", record[5]).group(1))
        if length < 2:
            sys.exit(3)
        record[5] = f"1S{length - 1}M" + record[5][len(str(length)) + 1:]
        record[3] = str(int(record[3]) + 1)
    elif damage == "mapping_quality_changed":
        record = fields[first(placed)]
        quality = int(record[4])
        record[4] = str(quality - 1 if quality > 0 else 1)
    elif damage in ("duplicate_flag_changed", "quality_fail_flag_changed", "read_made_secondary", "read_made_supplementary"):
        bit = {"duplicate_flag_changed": DUPLICATE, "quality_fail_flag_changed": QUALITY_FAIL,
               "read_made_secondary": SECONDARY, "read_made_supplementary": SUPPLEMENTARY}[damage]
        record = fields[first(placed)]
        record[1] = str(int(record[1]) ^ bit)
    elif damage == "tag_changed":
        index = first(lambda index, flag: is_placed_read(flag) and any(tag.startswith("AS:i:") for tag in fields[index][11:]))
        record = fields[index]
        for position, tag in enumerate(record):
            if position >= 11 and tag.startswith("AS:i:"):
                record[position] = f"AS:i:{int(tag[5:]) - 1}"
    elif damage == "text_tag_changed":
        def text_tags(index):
            return [position for position, tag in enumerate(fields[index]) if position >= 11
                    and tag[:2] not in ("MD", "RG", "PG", "SA") and tag[3:5] in ("A:", "Z:")]
        index = first(lambda index, flag: is_placed_read(flag) and text_tags(index))
        record = fields[index]
        position = text_tags(index)[0]
        if record[position][3] == "A":
            record[position] = record[position][:5] + ("X" if record[position][5] != "X" else "Y")
        else:
            record[position] += "X"
    elif damage in ("mate_place_changed", "template_length_changed"):
        record = fields[first(lambda index, flag: is_placed_read(flag) and flag & 1 and not flag & MATE_UNPLACED)]
        field = 7 if damage == "mate_place_changed" else 8
        record[field] = str(int(record[field]) + 1)
    elif damage == "secondary_removed":
        del fields[first(lambda index, flag: flag & SECONDARY)]
    elif damage == "supplementary_removed":
        del fields[first(lambda index, flag: flag & SUPPLEMENTARY)]
    else:
        sys.stderr.write(f"damage_sam.py: unknown damage {damage}\n")
        sys.exit(2)

    out = sys.stdout
    for line in header:
        out.write(line + "\n")
    for record in fields:
        out.write("\t".join(record) + "\n")


if __name__ == "__main__":
    main()
