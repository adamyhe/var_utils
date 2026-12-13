"""NCBI dbSNP VCFs, e.g. b157:
https://ftp.ncbi.nlm.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz

NCBI names chromosomes by RefSeq accession (``NC_000001.11``); these functions
expect them renamed to UCSC style (``chr1``...), so output matches the snp151
tools and the hg38 FASTA.

VCF alleles are on the + strand. Allele frequencies are given per study in
``INFO/FREQ``, in REF, ALT1, ALT2... order, e.g.
``FREQ=1000Genomes:0.9,0.1|GnomAD:0.88,0.12``; one study (``freq_source``) is
used for all SNPs.

Records for a list of rsIDs are found either by scanning the whole VCF (~30 GB)
with ``zgrep``, or with an rsidx index (https://github.com/bioforensics/rsidx),
which maps rsIDs to positions that are then fetched with ``tabix``.
"""

import csv
import io
import os
import re
import sqlite3
import subprocess
import tempfile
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

# 1000 Genomes is the closest to snp151, whose frequencies mostly come from
# 1000 Genomes phase 3
DEFAULT_FREQ_SOURCE = "1000Genomes"

# Largest total frequency allowed for alleles other than the two kept ones.
# Looser than snp151's 1e-4 because studies with many samples report rare
# third alleles, e.g. b156's 1000Genomes (30x, 3,202 samples) at 2/6404 =
# 0.0003. With 0.001, VCF mode keeps nearly all SNPs snp151 mode keeps.
DEFAULT_BIALLELIC_TOLERANCE = 1e-3

# Why a record is excluded by ``parse_dbsnp_vcf``, in the order the checks are
# applied. Each record gets the first check it fails.
DROP_REASONS = [
    "not_snv",  # not VC=SNV, or alleles other than single A/C/G/T bases
    "not_autosomal",  # chrX/Y/M, alt, random or unplaced contigs
    "no_frequencies",  # no INFO/FREQ entry for the chosen frequency source
    "not_biallelic",  # the two most frequent alleles' frequencies don't sum to 1
    "ref_not_in_alleles",  # REF is not one of the two most frequent alleles
]

# VCF columns read (0-based) and the names used for them
VCF_COLUMNS = {0: "chrom", 1: "pos", 2: "id", 3: "ref", 4: "alt", 7: "info"}
_READ_CSV_OPTIONS = {
    "sep": "\t",
    "header": None,
    "usecols": list(VCF_COLUMNS),
    "dtype": {c: str for c in VCF_COLUMNS if c != 1},  # POS stays an integer
    "quoting": csv.QUOTE_NONE,
}

_VC = re.compile(r"(?:^|;)VC=([^;]*)")
_FREQ = re.compile(r"(?:^|;)FREQ=([^;]*)")
_AUTOSOME = re.compile(AUTOSOME_PATTERN)
_BASES = {"A", "C", "G", "T"}


# ---------------------------------------------------------------------------
# Reading records
# ---------------------------------------------------------------------------


def empty_records() -> pd.DataFrame:
    """An empty frame shaped like the output of ``read_vcf_records``."""
    return pd.DataFrame({c: pd.Series(dtype=object) for c in VCF_COLUMNS.values()})


def read_vcf_records(source) -> pd.DataFrame:
    """Read VCF records from a text or binary stream, skipping header lines.

    Returns columns ``chrom, pos, id, ref, alt, info``, with ``pos`` the 1-based
    VCF POS.
    """
    lines = []
    for line in source:
        if isinstance(line, bytes):
            line = line.decode()
        if line and not line.startswith("#"):
            lines.append(line)
    if not lines:
        return empty_records()
    df = pd.read_csv(io.StringIO("".join(lines)), **_READ_CSV_OPTIONS)
    return df.rename(columns=VCF_COLUMNS)


def read_vcf_records_chunked(source, chunksize: int):
    """Like ``read_vcf_records``, but yield DataFrames of up to ``chunksize``
    records. ``source`` must not contain header lines (e.g. a filtered stream).
    """
    try:
        for chunk in pd.read_csv(source, chunksize=chunksize, **_READ_CSV_OPTIONS):
            yield chunk.rename(columns=VCF_COLUMNS)
    except pd.errors.EmptyDataError:
        return


# ---------------------------------------------------------------------------
# Parsing records
# ---------------------------------------------------------------------------


def frequencies(info: str, source: str) -> list[float] | None:
    """The ``source`` study's allele frequencies in an INFO string, or None if
    it has none. Missing values (``.``) become NaN."""
    m = _FREQ.search(info)
    if not m:
        return None
    prefix = source + ":"
    for entry in m.group(1).split("|"):
        if entry.startswith(prefix):
            return parse_frequencies(entry[len(prefix) :])
    return None


def _parse_record(chrom, ref, alt, info, freq_source, tolerance):
    """Apply the VCF rules to one record.

    Returns ``(reason, alt, alt_freq, ref_freq)``, where ``reason`` is the
    first failed check in ``DROP_REASONS`` or None if the record is kept.
    """
    alleles = [ref, *alt.split(",")]
    vc = _VC.search(info)
    if (vc and vc.group(1) != "SNV") or not all(a in _BASES for a in alleles):
        return dropped("not_snv")
    if not _AUTOSOME.match(chrom):
        return dropped("not_autosomal")
    freqs = frequencies(info, freq_source)
    if freqs is None:
        return dropped("no_frequencies")
    top = top_two(freqs, len(alleles), tolerance)
    if top is None:
        return dropped("not_biallelic")
    first, second = top
    if first != 0:  # REF is allele 0, and top_two lists alleles in order
        return dropped("ref_not_in_alleles")
    return None, alleles[second], freqs[second], freqs[0]


def parse_dbsnp_vcf(
    records: pd.DataFrame,
    freq_source=DEFAULT_FREQ_SOURCE,
    biallelic_tolerance=DEFAULT_BIALLELIC_TOLERANCE,
) -> pd.DataFrame:
    """Convert VCF records (from ``read_vcf_records``) into the standard table
    of biallelic autosomal SNPs (``dbsnp.OUTPUT_COLUMNS``).

    Keeps single-base SNVs on autosomes whose two most frequent alleles in
    ``freq_source`` have frequencies summing to 1 within
    ``biallelic_tolerance``, with REF one of them; ``alt`` is the other.
    Frequencies are reported as given, not renormalized. ``pos`` is 0-based
    (POS - 1), like snp151's ``chromStart``, and ``strand`` is always ``+``.
    """
    return parse_dbsnp_vcf_with_reasons(records, freq_source, biallelic_tolerance)[0]


def parse_dbsnp_vcf_with_reasons(
    records: pd.DataFrame,
    freq_source=DEFAULT_FREQ_SOURCE,
    biallelic_tolerance=DEFAULT_BIALLELIC_TOLERANCE,
) -> tuple[pd.DataFrame, pd.Series]:
    """Like ``parse_dbsnp_vcf``, but also return why each record was dropped:
    a Series with ``records``' index holding one of ``DROP_REASONS``, or
    ``<NA>`` for kept records.
    """
    parsed = [
        _parse_record(
            str(chrom), str(ref), str(alt), str(info), freq_source, biallelic_tolerance
        )
        for chrom, ref, alt, info in zip(
            records["chrom"],
            records["ref"],
            records["alt"],
            records["info"],
            strict=True,
        )
    ]
    return build_output(
        parsed,
        records.index,
        chrom=records["chrom"],
        pos=records["pos"].to_numpy().astype(int) - 1,
        rsid=records["id"],
        ref=records["ref"],
        strand="+",
    )


# ---------------------------------------------------------------------------
# Finding records by rsID
# ---------------------------------------------------------------------------


def _exact(records: pd.DataFrame, rsids: Iterable[str]) -> pd.DataFrame:
    """Records whose ID is exactly one of ``rsids``, without duplicates."""
    records = records[records["id"].isin(set(rsids))]
    return records.drop_duplicates().reset_index(drop=True)


def grep_vcf_rsids(rsids: Iterable[str], vcf_path: str, tmp_dir=None):
    """Find the VCF records for ``rsids`` by scanning the whole file with zgrep."""
    rsids = [r for r in dict.fromkeys(rsids) if r]
    if not rsids:
        return empty_records()
    records = zgrep_words(rsids, vcf_path, read_vcf_records, tmp_dir=tmp_dir)
    return _exact(records, rsids)


# The query table drives the join, so each requested rsID is one primary-key lookup in
# rsid_to_coord. With a plain JOIN, SQLite (no table statistics) scans rsid_to_coord
# instead: the whole index, ~26 GB for dbSNP 157, for any number of rsIDs.
RSIDX_QUERY = (
    "SELECT r.rsid, r.chrom, r.coord FROM query q "
    "CROSS JOIN rsid_to_coord r ON r.rsid = q.rsid"
)


def rsidx_positions(rsids: Iterable[str], index_path: str) -> pd.DataFrame:
    """Look up ``rsids`` in an rsidx SQLite index.

    Returns columns ``rsid, chrom, pos`` (1-based) for the rsIDs it contains.
    rsidx stores one position per rsID: the first one in the indexed VCF.
    """
    nums = {int(r[2:]) for r in rsids if r[:2] == "rs" and r[2:].isdigit()}
    conn = sqlite3.connect(f"file:{index_path}?mode=ro", uri=True)
    try:
        conn.execute("CREATE TEMP TABLE query (rsid INTEGER PRIMARY KEY)")
        conn.executemany("INSERT INTO query VALUES (?)", ((n,) for n in nums))
        rows = conn.execute(RSIDX_QUERY).fetchall()
    finally:
        conn.close()
    return pd.DataFrame(
        [(f"rs{n}", chrom, pos) for n, chrom, pos in rows],
        columns=["rsid", "chrom", "pos"],
    )


def fetch_vcf_rsids_indexed(
    rsids: Iterable[str], vcf_path: str, index_path: str, tmp_dir=None
):
    """Find the VCF records for ``rsids`` using an rsidx index and ``tabix``.

    ``vcf_path`` must be the bgzipped, tabix-indexed VCF the index was built
    from. ``rsidx search`` isn't used because it matches rsIDs by substring and
    passes every region on the command line (too long for big lists).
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
    try:
        proc = subprocess.run(
            ["tabix", "-R", f.name, vcf_path], stdout=subprocess.PIPE, check=True
        )
    finally:
        os.remove(f.name)
    records = read_vcf_records(io.BytesIO(proc.stdout))
    return _exact(records, positions["rsid"])
