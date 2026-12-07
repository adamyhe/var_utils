"""Parsing of UCSC dbSNP tables (e.g. snp151.txt.gz).

See https://genome.ucsc.edu/cgi-bin/hgTables (table schema for snp151). The
table has no header, so columns are addressed by position.
"""

import csv
import os
import subprocess
import tempfile
from collections.abc import Iterable

import numpy as np
import pandas as pd

# 0-based column indices in the UCSC snp151 table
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

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

OUTPUT_COLUMNS = [
    "chrom",
    "pos",
    "rsid",
    "ref",
    "strand",
    "alt",
    "alt_freq",
    "ref_freq",
]

AUTOSOME_PATTERN = r"^chr[0-9]+$"

# Only these columns are read; the rest (e.g. submitters) are large and unused
USED_COLUMNS = [
    CHROM,
    CHROM_START,
    NAME,
    STRAND,
    REF_NCBI,
    CLASS,
    ALLELES,
    ALLELE_FREQS,
]


def empty_output() -> pd.DataFrame:
    """An empty frame with the standard output columns."""
    return pd.DataFrame(columns=OUTPUT_COLUMNS)


def empty_raw() -> pd.DataFrame:
    """An empty frame shaped like the output of ``read_snp151``."""
    return pd.DataFrame({c: pd.Series(dtype=object) for c in USED_COLUMNS})


def read_snp151(source, chunksize=None):
    """Read the columns in ``USED_COLUMNS`` from a headerless snp151 table.

    Column labels are the original 0-based column indices. With ``chunksize``,
    returns an iterator of DataFrames. An empty ``source`` gives an empty frame
    (or a single empty chunk) instead of raising.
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


def _split_two(series: pd.Series) -> tuple[pd.Series, pd.Series]:
    """Split a comma-separated column and return its first two fields."""
    parts = series.astype("string").str.split(",", expand=True)
    parts = parts.reindex(columns=[0, 1])
    return parts[0], parts[1]


def parse_snp151(df: pd.DataFrame) -> pd.DataFrame:
    """Convert raw snp151 rows into a tidy table of biallelic autosomal SNPs.

    Keeps rows on autosomes with ``class == "single"``, orients the alleles to
    the reference (+) strand, assigns ``alt`` as the allele that does not match
    ``refNCBI``, and keeps only rows whose two allele frequencies sum to 1.
    If ``refNCBI`` matches neither allele, the opposite strand orientation is
    tried (some records list frequency alleles on the other strand); rows
    where it matches neither orientation are dropped.

    Returns a frame with columns ``OUTPUT_COLUMNS`` and a fresh RangeIndex.
    """
    df = df[
        (df[CLASS] == "single") & df[CHROM].astype(str).str.match(AUTOSOME_PATTERN)
    ].reset_index(drop=True)
    if df.empty:
        return empty_output()

    strand = df[STRAND]
    bad = ~strand.isin(["+", "-"])
    if bad.any():
        raise ValueError(f"Invalid strand: {strand[bad].iloc[0]}")
    plus = strand == "+"

    raw0, raw1 = _split_two(df[ALLELES])
    f0, f1 = _split_two(df[ALLELE_FREQS])
    ref = df[REF_NCBI]

    # Orient alleles to the + strand. For some records the frequency alleles
    # are on the opposite strand from what the strand column says, so refNCBI
    # matches neither allele. For those, use the opposite orientation; rows
    # where refNCBI matches neither orientation are dropped.
    comp0, comp1 = raw0.map(COMPLEMENT), raw1.map(COMPLEMENT)
    a0, a1 = raw0.where(plus, comp0), raw1.where(plus, comp1)
    flip0, flip1 = comp0.where(plus, raw0), comp1.where(plus, raw1)

    def contains_ref(x0, x1):
        return ((ref == x0) | (ref == x1)).fillna(False).astype(bool)

    flip = ~contains_ref(a0, a1) & contains_ref(flip0, flip1)
    a0, a1 = a0.where(~flip, flip0), a1.where(~flip, flip1)
    ref_found = contains_ref(a0, a1)

    first_is_alt = (ref != a0).fillna(True).astype(bool)

    out = pd.DataFrame(
        {
            "chrom": df[CHROM],
            "pos": df[CHROM_START],
            "rsid": df[NAME],
            "ref": ref,
            "strand": strand,
            "alt": a0.where(first_is_alt, a1),
            "alt_freq": pd.to_numeric(f0.where(first_is_alt, f1), errors="coerce"),
            "ref_freq": pd.to_numeric(f1.where(first_is_alt, f0), errors="coerce"),
        }
    )
    is_biallelic = np.isclose(out["ref_freq"] + out["alt_freq"], 1.0, atol=1e-4, rtol=0)
    out = out[is_biallelic & ref_found].dropna()
    out["alt"] = out["alt"].astype(object)
    return out.reset_index(drop=True)


def grep_rsids(rsids: Iterable[str], dbsnp_path: str, tmp_dir=None) -> pd.DataFrame:
    """Return the raw snp151 rows whose rsID is in ``rsids``.

    Uses ``zgrep -wFf`` to scan the gzipped table, which is much faster than
    parsing it in Python. ``zgrep`` matches anywhere in the line, so results are
    filtered to exact rsID matches afterwards.
    """
    rsids = [r for r in dict.fromkeys(rsids) if r]
    if not rsids:
        return empty_raw()

    with tempfile.NamedTemporaryFile(
        "w", suffix=".txt", prefix="var_utils_rsids_", dir=tmp_dir, delete=False
    ) as f:
        f.write("\n".join(rsids) + "\n")
        pattern_file = f.name
    try:
        proc = subprocess.Popen(
            ["zgrep", "-wFf", pattern_file, dbsnp_path],
            stdout=subprocess.PIPE,
        )
        df = read_snp151(proc.stdout)
        proc.stdout.close()
        returncode = proc.wait()
    finally:
        os.remove(pattern_file)
    # grep exits 1 when nothing matched; anything higher is an error
    if returncode > 1:
        raise RuntimeError(f"zgrep failed with exit code {returncode}")
    return df[df[NAME].isin(set(rsids))].reset_index(drop=True)
