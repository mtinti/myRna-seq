"""Compare count tables with the annotation of a run.

featureCounts writes the features of each gene into the count table: the sequence, start, end and strand.
So a table itself tells which annotation it was made with, also a table of an earlier version of the workflow.
A comment, or an attribute that featureCounts does not read, makes no difference here.
"""
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import tempfile

from count_strandedness import read_table_options

GFF_SUFFIXES = (".gff", ".gff3")
# featureCounts shortens longer gene names.
LONGEST_NAME = 250
# One attribute of the last column. A text in double quotes can hold a semicolon.
ATTRIBUTE = re.compile(r'\s*([^\s=;]+)(?:\s*=\s*|\s+)("[^"]*"|[^;]*)')


class AnnotationNotRead(Exception):
    """A GFF file could not be converted at the start of the workflow"""


def is_gff(path):
    """Tell whether the workflow converts the annotation to GTF"""
    return os.path.splitext(path)[1].lower() in GFF_SUFFIXES


def make_feature(sequence, start, end, strand):
    """Return a feature in the form that this module compares"""
    return sequence, start.lstrip("0"), end.lstrip("0"), strand


def read_gtf_genes(path, feature_type, attribute):
    """Return {gene: set of features} for the features of a GTF file that featureCounts counts"""
    feature_types = set(str(feature_type).split(","))
    genes = {}
    # Each byte is one character here, so any encoding of the file can be compared.
    with (gzip.open if path.endswith(".gz") else open)(path, "rt", encoding="latin-1", newline="\n") as handle:
        for line in handle:
            columns = line.rstrip("\r\n").split("\t")
            if line.startswith("#") or len(columns) < 9 or columns[2] not in feature_types:
                continue
            for name, value in ATTRIBUTE.findall(columns[8]):
                if name == attribute:
                    gene = value.strip().strip('"')[:LONGEST_NAME]
                    genes.setdefault(gene, set()).add(make_feature(columns[0], columns[3], columns[4], columns[6]))
                    break
    return genes


def read_annotation_genes(path, feature_type, attribute, kept_conversion=None):
    """Return {gene: set of features} for the annotation in the settings.

    gffread converts a GFF file in a temporary folder, as the rule prepare_annotation does. When gffread is not
    there or fails, the function reads kept_conversion, a GTF file that an earlier run made from the same GFF file.
    Without such a file it raises AnnotationNotRead.
    """
    if not is_gff(path):
        return read_gtf_genes(path, feature_type, attribute)
    try:
        return read_gff_genes(path, feature_type, attribute)
    except AnnotationNotRead:
        if kept_conversion:
            return read_gtf_genes(kept_conversion, feature_type, attribute)
        raise


def read_gff_genes(path, feature_type, attribute):
    """Convert a GFF file with gffread and return {gene: set of features}, or raise AnnotationNotRead"""
    if not shutil.which("gffread"):
        raise AnnotationNotRead("gffread is not available")
    with tempfile.TemporaryDirectory() as folder:
        converted = os.path.join(folder, "annotation.gtf")
        done = subprocess.run(["gffread", path, "-T", "-o", converted], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if done.returncode or not os.path.exists(converted):
            raise AnnotationNotRead(f"gffread cannot convert {path}")
        return read_gtf_genes(converted, feature_type, attribute)


def read_table_rows(path):
    """Return the first five columns of each gene of a count table: gene, sequences, starts, ends and strands"""
    with open(path, encoding="latin-1", newline="\n") as handle:
        handle.readline()
        if not handle.readline().startswith("Geneid\tChr\tStart\tEnd\tStrand\t"):
            raise ValueError(f"The second line of {path} does not hold the names of the columns.")
        rows = [line.split("\t", 5) for line in handle]
    # A line that was cut off can end inside a column. Text in the sixth column shows that the first five are whole.
    if any(len(row) < 6 or not row[5].strip() for row in rows):
        raise ValueError(f"A line of {path} is not whole.")
    return [row[:5] for row in rows]


def read_row_features(row):
    """Return the set of features in a row of read_table_rows"""
    return {make_feature(*feature) for feature in zip(*(column.split(";") for column in row[1:]))}


class AnnotationCheck:
    """Compares count tables with one annotation. It reads the annotation when the first table needs it.

    The tables of one annotation hold the same columns, so each different set of columns is compared once.
    """

    def __init__(self, read_genes):
        self.read_genes = read_genes
        self.genes = None
        self.known = {}

    def find_difference(self, table):
        """Return (name of a gene that differs, number of such genes), or None when the table fits.

        A table that cannot be read as an output of featureCounts gives None too, because it can fit.
        """
        try:
            read_table_options(table)
            rows = read_table_rows(table)
        except (OSError, ValueError):
            return None
        columns = hashlib.md5("\n".join("\t".join(row) for row in rows).encode("latin-1")).digest()
        if columns not in self.known:
            if self.genes is None:
                self.genes = self.read_genes()
            found = {row[0][:LONGEST_NAME]: read_row_features(row) for row in rows}
            differ = [gene for gene in {**found, **self.genes} if found.get(gene) != self.genes.get(gene)]
            self.known[columns] = (differ[0], len(differ)) if differ else None
        return self.known[columns]
