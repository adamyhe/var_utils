"""Parsing and rsID lookup for dbSNP VCFs.

These are NCBI's per-build VCFs, e.g.
https://ftp.ncbi.nlm.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz, with
chromosomes renamed to UCSC style (``chr1``...) so output matches snp151.

Records can be found either by scanning the whole VCF with ``zgrep`` (slow:
the b156/b157 VCFs are ~30 GB) or with an rsidx index
(https://github.com/bioforensics/rsidx), which maps rsIDs to positions that
are then fetched with ``tabix``.

Unlike snp151, VCF alleles are always on the + strand, and allele frequencies
are given per study in ``INFO/FREQ``, e.g.
``FREQ=1000Genomes:0.9,0.1|GnomAD:0.88,0.12``, in REF, ALT1, ALT2... order.
One study (``freq_source``) is used for all SNPs. ``1000Genomes`` is the default
because snp151's frequencies mostly come from 1000 Genomes phase 3.
"""

import csv
import io
import math
import os
import re
import sqlite3
import subprocess
import tempfile
from collections.abc import Iterable

import pandas as pd

from var_utils.dbsnp import AUTOSOME_PATTERN, OUTPUT_COLUMNS, empty_output, zgrep_words

DEFAULT_FREQ_SOURCE = "1000Genomes"
# Largest total frequency allowed for alleles other than the two kept ones.
# Looser than snp151 parsing (1e-4) because studies with many samples report
# rare third alleles, e.g. b156's 1000Genomes (30x, 3,202 samples) at 2/6404 =
# 0.0003. With 0.001, VCF mode keeps nearly all SNPs snp151 mode keeps.
DEFAULT_BIALLELIC_TOLERANCE = 1e-3

# VCF columns read (0-based) and the names used for them
VCF_COLUMNS = {0: "chrom", 1: "pos", 2: "id", 3: "ref", 4: "alt", 7: "info"}

# Why a VCF record is excluded by ``parse_dbsnp_vcf``, in the order the checks
# are applied (see ``dbsnp.summarize_dropped``).
DROP_REASONS = [
    "not_snv",  # not VC=SNV, or alleles other than single A/C/G/T bases
    "not_autosomal",  # chrX/Y/M, alt, random or unplaced contigs
    "no_frequencies",  # no INFO/FREQ entry for the chosen frequency source
    "not_biallelic",  # the two most frequent alleles' frequencies don't sum to 1
    "ref_not_in_alleles",  # REF is not one of the two most frequent alleles
]

_VC = re.compile(r"(?:^|;)VC=([^;]*)")
_FREQ = re.compile(r"(?:^|;)FREQ=([^;]*)")
_BASES = set("ACGT")


def empty_records() -> pd.DataFrame:
    """An empty frame shaped like the output of ``read_vcf_records``."""
    return pd.DataFrame({c: pd.Series(dtype=object) for c in VCF_COLUMNS.values()})


def read_vcf_records(source) -> pd.DataFrame:
    """Read VCF data lines (header lines are skipped) from a text or binary stream.

    Returns columns ``chrom, pos, id, ref, alt, info``; ``pos`` is VCF's 1-based
    POS.
    """
    lines = []
    for line in source:
        if isinstance(line, bytes):
            line = line.decode()
        if line and not line.startswith("#"):
            lines.append(line)
    if not lines:
        return empty_records()
    df = pd.read_csv(
        io.StringIO("".join(lines)),
        sep="\t",
        header=None,
        usecols=list(VCF_COLUMNS),
        dtype={c: str for c in VCF_COLUMNS if c != 1},
        quoting=csv.QUOTE_NONE,
    )
    return df.rename(columns=VCF_COLUMNS)


def read_vcf_records_chunked(source, chunksize: int):
    """Iterate over VCF data lines from ``source`` in DataFrames of ``chunksize``
    records (same columns as ``read_vcf_records``). ``source`` must not contain
    header lines, e.g. a pre-filtered stream.
    """
    try:
        reader = pd.read_csv(
            source,
            sep="\t",
            header=None,
            usecols=list(VCF_COLUMNS),
            dtype={c: str for c in VCF_COLUMNS if c != 1},
            quoting=csv.QUOTE_NONE,
            chunksize=chunksize,
        )
        for chunk in reader:
            yield chunk.rename(columns=VCF_COLUMNS)
    except pd.errors.EmptyDataError:
        return


def frequencies(info: str, source: str) -> list[float] | None:
    """The ``source`` study's allele frequencies from an INFO string, or None.

    Missing values (``.``) become NaN.
    """
    m = _FREQ.search(info)
    if not m:
        return None
    prefix = source + ":"
    for entry in m.group(1).split("|"):
        if entry.startswith(prefix):
            return [
                float(v) if v not in (".", "") else _NAN
                for v in entry[len(prefix) :].split(",")
            ]
    return None


_NAN = float("nan")
_AUTOSOME = re.compile(AUTOSOME_PATTERN)


def _parse_record(chrom, ref, alt, info, source, tolerance):
    """Return (reason, alt, alt_freq, ref_freq) for one record.

    Plain Python rather than numpy: this runs once per record (~10^8 for a
    full VCF in preprocess_dbsnp_vcf), and numpy is slow on 2-4 element arrays.
    """
    vc = _VC.search(info)
    alleles = [ref, *alt.split(",")]
    if (vc and vc.group(1) != "SNV") or not all(
        len(a) == 1 and a in _BASES for a in alleles
    ):
        return "not_snv", None, _NAN, _NAN
    if not _AUTOSOME.match(chrom):
        return "not_autosomal", None, _NAN, _NAN
    freqs = frequencies(info, source)
    if freqs is None:
        return "no_frequencies", None, _NAN, _NAN
    n = len(alleles)
    # One value per allele; missing (NaN or absent) values rank lowest
    f = [-math.inf if math.isnan(v) else v for v in freqs[:n]]
    f += [-math.inf] * (n - len(f))
    # The two most frequent alleles; ties go to the allele listed first
    first = max(range(n), key=f.__getitem__)
    second = max((i for i in range(n) if i != first), key=f.__getitem__)
    if not abs(f[first] + f[second] - 1.0) <= tolerance:
        return "not_biallelic", None, _NAN, _NAN
    if 0 not in (first, second):  # REF is allele 0
        return "ref_not_in_alleles", None, _NAN, _NAN
    alt_i = second if first == 0 else first
    return None, alleles[alt_i], f[alt_i], f[0]


def parse_dbsnp_vcf(
    records: pd.DataFrame,
    freq_source=DEFAULT_FREQ_SOURCE,
    biallelic_tolerance=DEFAULT_BIALLELIC_TOLERANCE,
):
    """Convert dbSNP VCF records into the standard table of biallelic autosomal
    SNPs (``dbsnp.OUTPUT_COLUMNS``).

    Keeps single-base SNVs on autosomes whose two most frequent alleles in
    ``freq_source`` have frequencies summing to 1 within
    ``biallelic_tolerance`` (so all other alleles together are at most that
    frequent), one of them being REF. Frequencies are reported as given, not
    renormalized. ``pos`` is 0-based
    (VCF POS - 1), like snp151's ``chromStart``, and ``strand`` is always ``+``.
    """
    return parse_dbsnp_vcf_with_reasons(records, freq_source, biallelic_tolerance)[0]


def parse_dbsnp_vcf_with_reasons(
    records: pd.DataFrame,
    freq_source=DEFAULT_FREQ_SOURCE,
    biallelic_tolerance=DEFAULT_BIALLELIC_TOLERANCE,
) -> tuple[pd.DataFrame, pd.Series]:
    """Like ``parse_dbsnp_vcf``, but also return why each record was dropped:
    a Series aligned to ``records`` holding one of ``DROP_REASONS``, or
    ``<NA>`` for kept records.
    """
    parsed = [
        _parse_record(str(c), str(r), str(a), str(i), freq_source, biallelic_tolerance)
        for c, r, a, i in zip(
            records["chrom"],
            records["ref"],
            records["alt"],
            records["info"],
            strict=True,
        )
    ]
    reason = pd.Series([p[0] for p in parsed], index=records.index, dtype="string")
    kept = reason.isna().to_numpy()
    if not kept.any():
        return empty_output(), reason
    out = pd.DataFrame(
        {
            "chrom": records["chrom"].to_numpy()[kept],
            "pos": records["pos"].to_numpy()[kept].astype(int) - 1,
            "rsid": records["id"].to_numpy()[kept],
            "ref": records["ref"].to_numpy()[kept],
            "strand": "+",
            "alt": [p[1] for p, k in zip(parsed, kept, strict=True) if k],
            "alt_freq": [p[2] for p, k in zip(parsed, kept, strict=True) if k],
            "ref_freq": [p[3] for p, k in zip(parsed, kept, strict=True) if k],
        },
        columns=OUTPUT_COLUMNS,
    )
    return out, reason


def _exact(records: pd.DataFrame, rsids: Iterable[str]) -> pd.DataFrame:
    """Records whose ID is exactly one of ``rsids``, without duplicates."""
    records = records[records["id"].isin(set(rsids))]
    return records.drop_duplicates().reset_index(drop=True)


def grep_vcf_rsids(rsids: Iterable[str], vcf_path: str, tmp_dir=None):
    """Find VCF records for ``rsids`` by scanning the whole file with zgrep."""
    rsids = [r for r in dict.fromkeys(rsids) if r]
    if not rsids:
        return empty_records()
    records = zgrep_words(rsids, vcf_path, read_vcf_records, tmp_dir=tmp_dir)
    return _exact(records, rsids)


def rsidx_positions(rsids: Iterable[str], index_path: str) -> pd.DataFrame:
    """Look up ``rsids`` in an rsidx SQLite index.

    Returns columns ``rsid, chrom, pos`` (1-based) for the rsIDs it contains.
    rsidx stores one position per rsID (the first one in the indexed VCF).
    """
    nums = {int(r[2:]) for r in rsids if r[:2] == "rs" and r[2:].isdigit()}
    conn = sqlite3.connect(f"file:{index_path}?mode=ro", uri=True)
    try:
        c = conn.cursor()
        c.execute("CREATE TEMP TABLE query (rsid INTEGER PRIMARY KEY)")
        c.executemany("INSERT INTO query VALUES (?)", ((n,) for n in nums))
        rows = c.execute(
            "SELECT r.rsid, r.chrom, r.coord FROM rsid_to_coord r "
            "JOIN query USING (rsid)"
        ).fetchall()
    finally:
        conn.close()
    return pd.DataFrame(
        [(f"rs{n}", chrom, pos) for n, chrom, pos in rows],
        columns=["rsid", "chrom", "pos"],
    )


def fetch_vcf_rsids_indexed(
    rsids: Iterable[str], vcf_path: str, index_path: str, tmp_dir=None
):
    """Find VCF records for ``rsids`` using an rsidx index and ``tabix``.

    ``vcf_path`` must be the bgzipped, tabix-indexed VCF the rsidx index was
    built from. Positions are fetched with ``tabix -R`` and filtered to exact
    rsID matches; ``rsidx search`` is not used because it matches rsIDs by
    substring and passes every region on the command line.
    """
    rsids = [r for r in dict.fromkeys(rsids) if r]
    positions = rsidx_positions(rsids, index_path) if rsids else None
    if positions is None or positions.empty:
        return empty_records()
    regions = (
        positions[["chrom", "pos"]].drop_duplicates().sort_values(["chrom", "pos"])
    )
    with tempfile.NamedTemporaryFile(
        "w", suffix=".tsv", prefix="var_utils_regions_", dir=tmp_dir, delete=False
    ) as f:
        for chrom, pos in regions.itertuples(index=False):
            f.write(f"{chrom}\t{pos}\t{pos}\n")
        regions_file = f.name
    try:
        proc = subprocess.run(
            ["tabix", "-R", regions_file, vcf_path],
            stdout=subprocess.PIPE,
            check=True,
        )
    finally:
        os.remove(regions_file)
    records = read_vcf_records(io.BytesIO(proc.stdout))
    return _exact(records, positions["rsid"])
