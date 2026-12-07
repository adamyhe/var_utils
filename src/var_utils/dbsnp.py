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

# Why a raw snp151 row is excluded by ``parse_snp151``, in the order the checks
# are applied. Each row gets the first check it fails.
DROP_REASONS = [
    "not_snv",  # class != "single" (indel, MNP, ...)
    "not_autosomal",  # chrX/Y/M, alt, random or unplaced contigs
    "ref_allele_mismatch",  # RefAlleleMismatch exception
    "no_frequencies",  # no allele frequency data
    "not_biallelic",  # the two most frequent alleles' frequencies don't sum to 1
    "ref_not_in_alleles",  # refNCBI is neither of them, on either strand
]
# rsIDs with no row at all in the table (e.g. merged into another rsID)
NOT_IN_DBSNP = "not_in_dbsnp"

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


def _split(series: pd.Series) -> pd.DataFrame:
    """Split a comma-separated column (trailing comma optional) into columns."""
    parts = series.fillna("").astype(str).str.rstrip(",").str.split(",", expand=True)
    return parts.reindex(columns=range(max(2, parts.shape[1])))


def _top_two(alleles: pd.Series, freqs: pd.Series):
    """The two most frequent alleles of each row and their frequencies.

    Returns ``(a0, a1, f0, f1)``, with the two alleles kept in their listed
    order. Missing or unparseable frequencies count as lowest.
    """
    a = _split(alleles)
    f = _split(freqs).reindex(columns=a.columns)
    f = f.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    top = np.argsort(-np.nan_to_num(f, nan=-np.inf), axis=1, kind="stable")[:, :2]
    top = np.sort(top, axis=1)
    rows = np.arange(len(a))[:, None]
    picked_a = a.to_numpy(dtype=object)[rows, top]
    picked_f = f[rows, top]

    def col(x, i):
        return pd.Series(x[:, i], index=alleles.index)

    return col(picked_a, 0), col(picked_a, 1), col(picked_f, 0), col(picked_f, 1)


def parse_snp151(df: pd.DataFrame) -> pd.DataFrame:
    """Convert raw snp151 rows into a tidy table of biallelic autosomal SNPs.

    Keeps rows on autosomes with ``class == "single"`` and no
    ``RefAlleleMismatch`` exception, whose two most frequent alleles have
    frequencies summing to 1 (within 1e-4; other listed alleles must be rarer
    than that). Orients those two alleles to the reference (+) strand and
    assigns ``alt`` as the one that does not match ``refNCBI``. If ``refNCBI``
    matches neither, the opposite strand orientation is tried (some records
    list frequency alleles on the other strand); rows where it matches neither
    orientation are dropped.

    Returns a frame with columns ``OUTPUT_COLUMNS`` and a fresh RangeIndex.
    """
    return parse_snp151_with_reasons(df)[0]


def parse_snp151_with_reasons(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Like ``parse_snp151``, but also return why each input row was dropped.

    The second value is aligned to ``df``'s rows (same index): one of
    ``DROP_REASONS``, or ``<NA>`` for rows that were kept.
    """
    reason = pd.Series(pd.NA, index=df.index, dtype="string")

    def drop(name, mask):
        reason[reason.isna() & mask] = name

    drop("not_snv", df[CLASS] != "single")
    drop("not_autosomal", ~df[CHROM].astype(str).str.match(AUTOSOME_PATTERN))
    exceptions = df[EXCEPTIONS].fillna("").astype(str)
    drop("ref_allele_mismatch", exceptions.str.contains("RefAlleleMismatch"))
    drop("no_frequencies", df[ALLELES].fillna("").astype(str).str.rstrip(",") == "")
    raw0, raw1, f0, f1 = _top_two(df[ALLELES], df[ALLELE_FREQS])
    is_biallelic = np.isclose(
        f0.astype(float) + f1.astype(float), 1.0, atol=1e-4, rtol=0
    )
    drop("not_biallelic", ~is_biallelic)

    candidates = reason.isna()
    strand = df[STRAND]
    bad = candidates & ~strand.isin(["+", "-"])
    if bad.any():
        raise ValueError(f"Invalid strand: {strand[bad].iloc[0]}")
    plus = strand == "+"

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
    drop("ref_not_in_alleles", ~contains_ref(a0, a1))

    first_is_alt = (ref != a0).fillna(True).astype(bool)
    out = pd.DataFrame(
        {
            "chrom": df[CHROM],
            "pos": df[CHROM_START],
            "rsid": df[NAME],
            "ref": ref,
            "strand": strand,
            "alt": a0.where(first_is_alt, a1),
            "alt_freq": f0.where(first_is_alt, f1).astype(float),
            "ref_freq": f1.where(first_is_alt, f0).astype(float),
        }
    )

    out = out[reason.isna()]
    if out.empty:
        return empty_output(), reason
    out["alt"] = out["alt"].astype(object)
    return out.reset_index(drop=True), reason


def summarize_dropped(
    rsids: Iterable[str], raw, reason: pd.Series, reasons=DROP_REASONS
) -> pd.DataFrame:
    """One row per requested rsID that produced no output, with the reason.

    ``raw`` is the raw rows' rsIDs (a Series), or the raw snp151 frame, and
    ``reason`` the matching per-row reasons, as returned by
    ``parse_snp151_with_reasons`` (or ``dbsnp_vcf.parse_dbsnp_vcf_with_reasons``,
    passing its ``DROP_REASONS`` as ``reasons``). An rsID with several rows
    (e.g. on a chromosome and an alt contig) gets the reason of the row that
    passed the most checks, i.e. the latest in ``reasons``. rsIDs with no row
    at all get ``NOT_IN_DBSNP``.
    """
    row_rsids = raw[NAME] if isinstance(raw, pd.DataFrame) else raw
    rank = {r: i for i, r in enumerate(reasons)}
    per_row = pd.DataFrame({"rsid": row_rsids.to_numpy(), "reason": reason.to_numpy()})
    kept = set(per_row.loc[per_row["reason"].isna(), "rsid"])
    dropped = per_row[per_row["reason"].notna() & ~per_row["rsid"].isin(kept)].copy()
    dropped["rank"] = dropped["reason"].map(rank)
    best = dropped.sort_values("rank").groupby("rsid")["reason"].last()
    rows = []
    for r in dict.fromkeys(rsids):
        if not r or r in kept:
            continue
        rows.append((r, best.get(r, NOT_IN_DBSNP)))
    return pd.DataFrame(rows, columns=["rsid", "reason"])


def grep_rsids(rsids: Iterable[str], dbsnp_path: str, tmp_dir=None) -> pd.DataFrame:
    """Return the raw snp151 rows whose rsID is in ``rsids``.

    Uses ``zgrep -wFf`` to scan the gzipped table, which is much faster than
    parsing it in Python. ``zgrep`` matches anywhere in the line, so results are
    filtered to exact rsID matches afterwards.
    """
    rsids = [r for r in dict.fromkeys(rsids) if r]
    if not rsids:
        return empty_raw()
    df = zgrep_words(rsids, dbsnp_path, read_snp151, tmp_dir=tmp_dir)
    return df[df[NAME].isin(set(rsids))].reset_index(drop=True)


def zgrep_words(words: list[str], path: str, parse, tmp_dir=None):
    """Run ``zgrep -wFf`` for ``words`` over gzipped ``path`` and return
    ``parse(stdout)``. Matches are whole-word anywhere in the line, so callers
    should filter the parsed rows to exact matches.
    """
    with tempfile.NamedTemporaryFile(
        "w", suffix=".txt", prefix="var_utils_rsids_", dir=tmp_dir, delete=False
    ) as f:
        f.write("\n".join(words) + "\n")
        pattern_file = f.name
    try:
        proc = subprocess.Popen(
            ["zgrep", "-wFf", pattern_file, path], stdout=subprocess.PIPE
        )
        result = parse(proc.stdout)
        proc.stdout.close()
        returncode = proc.wait()
    finally:
        os.remove(pattern_file)
    # grep exits 1 when nothing matched; anything higher is an error
    if returncode > 1:
        raise RuntimeError(f"zgrep failed with exit code {returncode}")
    return result
