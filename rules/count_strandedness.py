"""Read from a count table with which strandedness and which mapping quality threshold featureCounts made it.

featureCounts writes its command into the first line of each count table. The Snakefile uses
this module for tables that an earlier run left in the processing folder or in the results
folder. The rule copy_results runs it as a script before it copies the tables of a run tag:

    python count_strandedness.py <run tag> <paired|single> <strandedness> <processing folder of the run tag> <note>

The script ends with exit code 1 and a message when it finds a table that does not fit. The
message ends with the note, which says what the refused copy leaves in the results folder.
"""
import os
import re
import sys

# The options of featureCounts 2.1.1, apart from -s and -o. The value of an option is skipped,
# so that an attribute with the name "-s" is not read as the option.
OPTIONS_WITH_A_VALUE = (
    "-a", "-F", "-t", "-g", "-A", "-Q", "-d", "-D", "-T", "-R", "-G", "--extraAttributes", "--minOverlap",
    "--fracOverlap", "--fracOverlapFeature", "--nonOverlap", "--nonOverlapFeature", "--readExtension5",
    "--readExtension3", "--read2pos", "--Rpath", "--tmpDir",
)
OPTIONS_WITHOUT_A_VALUE = (
    "-f", "-O", "-M", "-J", "-p", "-B", "-P", "-C", "-L", "--countReadPairs", "--largestOverlap", "--fraction",
    "--splitOnly", "--nonSplitOnly", "--primary", "--ignoreDup", "--donotsort", "--byReadGroup", "--verbose",
)

# What read_main_count_tables gives for a table without a strandedness
MISSING = "missing"
UNCLEAR = "unclear"

# featureCounts writes each argument in double quotes and one space after each of them.
FIRST_LINE = re.compile(r'# Program:featureCounts v[^\s;"]+; Command:((?:"[^"]+" )+)\n')


def read_count_strandedness(table_path):
    """Return the strandedness (0, 1 or 2) with which featureCounts made a count table.

    Without the option -s featureCounts counts unstranded, which is strandedness 0.
    """
    return read_option(table_path, "-s", ("0", "1", "2"))


def read_count_mapping_quality(table_path):
    """Return the lowest mapping quality that featureCounts counted for a table.

    Without the option -Q featureCounts counts every mapping quality, which is the threshold 0.
    """
    return read_option(table_path, "-Q", [str(value) for value in range(256)])


def read_option(table_path, option, known_values):
    """Return the value of an option in the first line of a count table as a number, or 0 when the option is not there.

    A missing option has a meaning, so the whole first line must be a command as the counting rules
    write it: the options, then -o with the table, then the alignments. Any other first line, and a
    value that is not one of known_values, gives a ValueError.
    """
    options = read_table_options(table_path)
    if options.get(option, "0") not in known_values:
        raise ValueError(f"The first line of {table_path} does not hold a whole featureCounts command.")
    return int(options.get(option, "0"))


def read_table_options(table_path):
    """Return {option: value} of the featureCounts command in the first line of a count table"""
    with open(table_path, encoding="utf-8", errors="replace", newline="\n") as handle:
        line = FIRST_LINE.fullmatch(handle.readline())
    options = parse_options(re.findall(r'"([^"]+)"', line.group(1))) if line else None
    if options is None:
        raise ValueError(f"The first line of {table_path} does not hold a whole featureCounts command.")
    return options


def parse_options(arguments):
    """Return {option: value} of a featureCounts command, or None when a part of it is missing or not known"""
    program, *left = arguments
    if os.path.basename(program) != "featureCounts":
        return None
    values = {}
    while left and "-o" not in values:
        option = left.pop(0)
        if option in ("-s0", "-s1", "-s2"):
            option, value = "-s", option[2:]
        elif option in ("-s", "-o") or option in OPTIONS_WITH_A_VALUE:
            if not left:
                return None
            value = left.pop(0)
        elif option in OPTIONS_WITHOUT_A_VALUE:
            continue
        else:
            return None
        if option in values:
            return None
        values[option] = value
    # The rules write -o as the last option. An alignment with a name like an option is refused,
    # because featureCounts itself reads such an argument as an option.
    if "-a" not in values or "-o" not in values or not left or any(name.startswith("-") for name in left):
        return None
    return values


def get_main_count_tables(folder, run_tag, kind):
    """Return the paths of the two main count tables of a run tag: all reads and unique reads.

    kind is 'paired' or 'single', as the count tables of the run tag are named.
    """
    return [os.path.join(folder, f"{run_tag}_counts_{kind}_{reads}.txt") for reads in ("all", "unique")]


def read_main_count_tables(folder, run_tag, kind):
    """Return {path: strandedness} for the two main count tables of a run tag.

    The value is MISSING for a table that does not exist, and UNCLEAR for a table whose
    first line cannot be read.
    """
    found = {}
    for path in get_main_count_tables(folder, run_tag, kind):
        try:
            found[path] = read_count_strandedness(path)
        except (FileNotFoundError, NotADirectoryError):
            found[path] = MISSING
        except (OSError, ValueError):
            found[path] = UNCLEAR
    return found


def describe_count_table(path, found):
    """Return one sentence that says with which strandedness a count table was made"""
    if found == MISSING:
        return f"{path} is missing."
    if found == UNCLEAR:
        return f"The first line of {path} does not say with which strandedness it was made."
    return f"{path} was made with strandedness {found}."


def find_count_table_problems(folder, run_tag, kind, strandedness, missing_is_a_problem):
    """Return one sentence for each main count table that does not fit the requested strandedness"""
    fitting = (strandedness,) if missing_is_a_problem else (strandedness, MISSING)
    tables = read_main_count_tables(folder, run_tag, kind)
    return [describe_count_table(path, found) for path, found in tables.items() if found not in fitting]


def main():
    if len(sys.argv) != 6:
        raise SystemExit(__doc__)
    run_tag, kind, strandedness, folder, note = sys.argv[1:]
    problems = find_count_table_problems(folder, run_tag, kind, int(strandedness), missing_is_a_problem=True)
    if problems:
        print(f"ERROR: Cannot copy the counts of {run_tag}. This run asks for strandedness {strandedness}.")
        print("\n".join(problems))
        print(f"Move the folder {folder} aside and run the workflow again.")
        print(note)
        sys.exit(1)


if __name__ == "__main__":
    main()
