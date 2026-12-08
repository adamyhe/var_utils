"""Code shared by the dbSNP formats: the output table, the biallelic SNP rule,
drop-reason summaries, and running shell pipelines.

Each format has its own module:

- ``dbsnp_vcf``: NCBI's dbSNP VCFs (b156, b157...).
- ``snp151``: UCSC's snp151 table (legacy).

Both produce the same table, one row per biallelic autosomal SNP, with columns
``OUTPUT_COLUMNS``. ``pos`` is 0-based, and ``alt_freq``/``ref_freq`` are the
frequencies of ``alt`` and ``ref`` in the chosen frequency data.
"""

import contextlib
import math
import os
import shutil
import subprocess
import tempfile
from collections.abc import Iterable, Sequence

import numpy as np
import pandas as pd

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

# Drop reason for requested rsIDs with no record at all (e.g. merged into
# another rsID). Each format lists its other reasons in its DROP_REASONS.
NOT_IN_DBSNP = "not_in_dbsnp"


def empty_output() -> pd.DataFrame:
    """An empty frame with the standard output columns."""
    return pd.DataFrame(columns=OUTPUT_COLUMNS)


# ---------------------------------------------------------------------------
# The biallelic SNP rule
# ---------------------------------------------------------------------------


def parse_frequencies(text: str) -> list[float]:
    """Parse comma-separated frequencies; missing or malformed values (``.``,
    empty) become NaN. A trailing comma is ignored."""
    values = []
    for v in text.rstrip(",").split(","):
        try:
            values.append(float(v))
        except ValueError:
            values.append(math.nan)
    return values


def dropped(reason: str):
    """A record parser's result for a record dropped for ``reason``."""
    return reason, None, math.nan, math.nan


def top_two(freqs: Sequence[float], n_alleles: int, tolerance: float):
    """The two most frequent alleles, if the SNP counts as biallelic.

    ``freqs`` holds one frequency per allele, in allele order. Missing values
    (NaN, or a list shorter than ``n_alleles``) rank lowest, and extra values
    are ignored. Ties go to the allele listed first.

    Returns the two alleles' indices in listed order, or None unless their
    frequencies sum to 1 within ``tolerance``. Every allele not returned is
    then at most ``tolerance`` frequent, e.g. a trace third allele.
    """
    if n_alleles < 2:
        return None
    f = [-math.inf if math.isnan(x) else x for x in freqs[:n_alleles]]
    f += [-math.inf] * (n_alleles - len(f))
    first = max(range(n_alleles), key=f.__getitem__)
    second = max((i for i in range(n_alleles) if i != first), key=f.__getitem__)
    if not abs(f[first] + f[second] - 1.0) <= tolerance:
        return None
    return min(first, second), max(first, second)


# ---------------------------------------------------------------------------
# Building the output from parsed records
# ---------------------------------------------------------------------------


def build_output(parsed, index, **columns) -> tuple[pd.DataFrame, pd.Series]:
    """Turn per-record parse results into the output table and drop reasons.

    ``parsed`` holds one ``(reason, alt, alt_freq, ref_freq)`` tuple per input
    record, with ``reason`` None for records that are kept. ``columns`` gives
    the remaining output columns (``chrom``, ``pos``, ``rsid``, ``ref``,
    ``strand``), each a sequence aligned with ``parsed`` or a single string.

    Returns the kept records (columns ``OUTPUT_COLUMNS``, fresh RangeIndex) and
    a Series of drop reasons with ``index`` (``<NA>`` for kept records).
    """
    reason = pd.Series([p[0] for p in parsed], index=index, dtype="string")
    kept = reason.isna().to_numpy()
    if not kept.any():
        return empty_output(), reason
    # Plain arrays, not Series: pandas would align Series by index, which once
    # silently matched frequencies to the wrong rows.
    data = {
        name: values if isinstance(values, str) else np.asarray(values)
        for name, values in columns.items()
    }
    data["alt"] = [p[1] for p in parsed]
    data["alt_freq"] = [p[2] for p in parsed]
    data["ref_freq"] = [p[3] for p in parsed]
    table = pd.DataFrame(data, columns=OUTPUT_COLUMNS)
    return table[kept].reset_index(drop=True), reason


def summarize_dropped(
    rsids: Iterable[str], record_rsids, reason: pd.Series, reasons: Sequence[str]
) -> pd.DataFrame:
    """One row per requested rsID that produced no output, with the reason.

    ``record_rsids`` and ``reason`` are the rsID and drop reason (or ``<NA>``)
    of each record found, and ``reasons`` the format's ``DROP_REASONS``. An rsID
    with several records (e.g. on a chromosome and an alt contig) gets the
    reason of the record that passed the most checks, i.e. the latest in
    ``reasons``. rsIDs with no record at all get ``NOT_IN_DBSNP``.
    """
    records = pd.DataFrame(
        {"rsid": np.asarray(record_rsids), "reason": reason.to_numpy()}
    )
    kept = set(records.loc[records["reason"].isna(), "rsid"])
    dropped = records[records["reason"].notna() & ~records["rsid"].isin(kept)]
    rank = {r: i for i, r in enumerate(reasons)}
    best = (
        dropped.assign(rank=dropped["reason"].map(rank))
        .sort_values("rank")
        .groupby("rsid")["reason"]
        .last()
    )
    rows = [
        (r, best.get(r, NOT_IN_DBSNP))
        for r in dict.fromkeys(rsids)
        if r and r not in kept
    ]
    return pd.DataFrame(rows, columns=["rsid", "reason"])


# ---------------------------------------------------------------------------
# Shell pipelines (zgrep, awk... are much faster than pandas on dbSNP files)
# ---------------------------------------------------------------------------

# Exit codes meaning success, by program; grep exits 1 when nothing matched
_OK_EXIT_CODES = {"grep": {0, 1}, "zgrep": {0, 1}}


def decompress_command(path: str) -> list[str]:
    """Command writing gzipped ``path`` to stdout (pigz if installed, else gzip)."""
    return ["pigz" if shutil.which("pigz") else "gzip", "-dc", path]


@contextlib.contextmanager
def pipeline(*commands: list[str]):
    """Run ``commands`` connected by pipes, like ``cmd1 | cmd2 | ...``, and
    yield the last command's stdout (binary).

    Read the output to the end inside the ``with`` block. On leaving it, raises
    ``RuntimeError`` if any command failed. If the block raises, the commands
    are killed.
    """
    procs = []
    try:
        for cmd in commands:
            stdin = procs[-1].stdout if procs else None
            procs.append(subprocess.Popen(cmd, stdin=stdin, stdout=subprocess.PIPE))
            if stdin is not None:
                stdin.close()  # so the upstream command gets SIGPIPE if this exits
        yield procs[-1].stdout
    except BaseException:
        for p in procs:
            p.kill()
        raise
    finally:
        if procs:
            procs[-1].stdout.close()
        for p in procs:
            p.wait()
    for cmd, p in zip(commands, procs, strict=True):
        program = os.path.basename(cmd[0])
        if p.returncode not in _OK_EXIT_CODES.get(program, {0}):
            raise RuntimeError(f"{program} failed with exit code {p.returncode}")


def zgrep_words(words: list[str], path: str, parse, tmp_dir=None):
    """Return ``parse(stream)`` for the lines of gzipped ``path`` containing any
    of ``words`` as a whole word (``zgrep -wFf``).

    Words can match anywhere in a line, so callers should filter the parsed
    records to exact matches.
    """
    with tempfile.NamedTemporaryFile(
        "w", suffix=".txt", prefix="var_utils_rsids_", dir=tmp_dir, delete=False
    ) as f:
        f.write("\n".join(words) + "\n")
    try:
        with pipeline(["zgrep", "-wFf", f.name, path]) as stream:
            return parse(stream)
    finally:
        os.remove(f.name)
