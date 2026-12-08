"""UCSC dbSNP tables, e.g. hg38 snp151.txt.gz (legacy; prefer ``dbsnp_vcf``).

https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz, schema
at https://genome.ucsc.edu/cgi-bin/hgTables. The table has no header, so
columns are addressed by their 0-based index.

Each row lists its alleles and their frequencies (mostly from 1000 Genomes
phase 3) on the row's reported strand, so ``-`` strand alleles are
complemented to get + strand alleles. ``refNCBI`` is the + strand reference
allele.
"""

import csv
import re
from collections.abc import Iterable

import pandas as pd

from var_utils.dbsnp import (
    AUTOSOME_PATTERN,
    build_output,
    dropped,
    parse_frequencies,
    top_two,
    zgrep_words,
)

# 0-based column indices
CHROM = 1
CHROM_START = 2  # 0-based position
NAME = 4  # rsID
STRAND = 6
REF_NCBI = 7
CLASS = 11
EXCEPTIONS = 18
ALLELE_FREQ_COUNT = 21
ALLELES = 22  # comma-separated, with trailing comma, on the reported strand
ALLELE_FREQS = 24  # comma-separated, same order as ALLELES
N_COLUMNS = 26

# Only these columns are read; the rest (e.g. submitters) are large and unused
USED_COLUMNS = [
    CHROM,
    CHROM_START,
    NAME,
    STRAND,
    REF_NCBI,
    CLASS,
    EXCEPTIONS,
    ALLELES,
    ALLELE_FREQS,
]

# Largest total frequency allowed for alleles other than the two kept ones
BIALLELIC_TOLERANCE = 1e-4

# Why a row is excluded by ``parse_snp151``, in the order the checks are
# applied. Each row gets the first check it fails.
DROP_REASONS = [
    "not_snv",  # class != "single" (indel, MNP, ...)
    "not_autosomal",  # chrX/Y/M, alt, random or unplaced contigs
    "ref_allele_mismatch",  # RefAlleleMismatch exception
    "no_frequencies",  # no allele frequency data
    "not_biallelic",  # the two most frequent alleles' frequencies don't sum to 1
    "ref_not_in_alleles",  # refNCBI is neither of them, on either strand
]

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
_AUTOSOME = re.compile(AUTOSOME_PATTERN)


def empty_raw() -> pd.DataFrame:
    """An empty frame shaped like the output of ``read_snp151``."""
    return pd.DataFrame({c: pd.Series(dtype=object) for c in USED_COLUMNS})


def read_snp151(source, chunksize=None):
    """Read the ``USED_COLUMNS`` of a snp151 table (path or stream).

    Columns are labeled by their original index. With ``chunksize``, returns an
    iterator of DataFrames. An empty ``source`` gives an empty frame (or a
    single empty chunk) instead of raising.
    """
    try:
        return pd.read_csv(
            source,
            sep="\t",
            header=None,
            usecols=USED_COLUMNS,
            dtype={c: str for c in USED_COLUMNS if c != CHROM_START},
            quoting=csv.QUOTE_NONE,
            chunksize=chunksize,
        )
    except pd.errors.EmptyDataError:
        return iter([empty_raw()]) if chunksize else empty_raw()


def _text(value) -> str:
    """A string field, with missing values (NaN) as ''."""
    return value if isinstance(value, str) else ""


def _parse_row(chrom, strand, ref, cls, exceptions, alleles, freqs):
    """Apply the snp151 rules to one row.

    Returns ``(reason, alt, alt_freq, ref_freq)``, where ``reason`` is the
    first failed check in ``DROP_REASONS`` or None if the row is kept.
    """
    if cls != "single":
        return dropped("not_snv")
    if not _AUTOSOME.match(str(chrom)):
        return dropped("not_autosomal")
    if "RefAlleleMismatch" in _text(exceptions):
        return dropped("ref_allele_mismatch")
    alleles = _text(alleles).rstrip(",")
    if not alleles:
        return dropped("no_frequencies")
    alleles = alleles.split(",")
    freqs = parse_frequencies(_text(freqs))
    top = top_two(freqs, len(alleles), BIALLELIC_TOLERANCE)
    if top is None:
        return dropped("not_biallelic")
    if strand not in ("+", "-"):
        raise ValueError(f"Invalid strand: {strand}")

    # The two alleles on the + strand. Some rows list their alleles on the
    # opposite strand from the strand column (refNCBI then matches neither),
    # so if needed the other orientation is used.
    i, j = top
    listed = (alleles[i], alleles[j])
    complemented = (COMPLEMENT.get(alleles[i]), COMPLEMENT.get(alleles[j]))
    expected, other = (
        (listed, complemented) if strand == "+" else (complemented, listed)
    )
    a, b = expected if ref in expected else other
    if ref == a:
        return None, b, freqs[j], freqs[i]
    if ref == b:
        return None, a, freqs[i], freqs[j]
    return dropped("ref_not_in_alleles")


def parse_snp151(df: pd.DataFrame) -> pd.DataFrame:
    """Convert raw snp151 rows (from ``read_snp151``) into the standard table of
    biallelic autosomal SNPs (``dbsnp.OUTPUT_COLUMNS``).

    Keeps rows on autosomes with ``class == "single"`` and no
    ``RefAlleleMismatch`` exception, whose two most frequent alleles have
    frequencies summing to 1 within ``BIALLELIC_TOLERANCE``, with ``refNCBI``
    one of them (on either strand; see ``_parse_row``). ``alt`` is the other.
    ``pos`` is ``chromStart`` (0-based) and ``strand`` the row's strand.
    """
    return parse_snp151_with_reasons(df)[0]


def parse_snp151_with_reasons(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Like ``parse_snp151``, but also return why each row was dropped: a Series
    with ``df``'s index holding one of ``DROP_REASONS``, or ``<NA>`` for kept
    rows.
    """
    parsed = [
        _parse_row(*row)
        for row in zip(
            df[CHROM],
            df[STRAND],
            df[REF_NCBI],
            df[CLASS],
            df[EXCEPTIONS],
            df[ALLELES],
            df[ALLELE_FREQS],
            strict=True,
        )
    ]
    return build_output(
        parsed,
        df.index,
        chrom=df[CHROM],
        pos=df[CHROM_START],
        rsid=df[NAME],
        ref=df[REF_NCBI],
        strand=df[STRAND],
    )


def grep_rsids(rsids: Iterable[str], dbsnp_path: str, tmp_dir=None) -> pd.DataFrame:
    """The raw snp151 rows (as from ``read_snp151``) whose rsID is in ``rsids``.

    Scans the gzipped table with ``zgrep -wFf``, which is much faster than
    parsing it in Python, then keeps exact rsID matches.
    """
    rsids = [r for r in dict.fromkeys(rsids) if r]
    if not rsids:
        return empty_raw()
    df = zgrep_words(rsids, dbsnp_path, read_snp151, tmp_dir=tmp_dir)
    return df[df[NAME].isin(set(rsids))].reset_index(drop=True)
