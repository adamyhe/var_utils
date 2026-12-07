# cleanup_snps.py
# Adam He <adamyhe@gmail.com>

"""
Tool to clean up a tsv containing SNPs of interest (such as one produced by
lookup_dbsnp). Excludes all SNPs that contain non-ACGT characters nearby
(default = 2114 bases).
"""

import argparse
import logging

import pandas as pd
import pyfastx
import tqdm

from var_utils._utils import setup_logging

logger = logging.getLogger(__name__)


def is_clean(seq: str, window: int, allowed_chars: str = "ACGT") -> bool:
    """True if ``seq`` has length ``window`` and only ``allowed_chars`` (any case)."""
    return len(seq) == window and set(seq.upper()) <= set(allowed_chars)


def filter_clean_snps(
    snps: pd.DataFrame,
    fasta,
    window: int = 2114,
    allowed_chars: str = "ACGT",
    verbose: bool = False,
) -> pd.DataFrame:
    """Keep SNPs whose ``window``-bp context in ``fasta`` is entirely ``allowed_chars``.

    ``snps`` needs columns ``chrom`` and ``pos`` (0-based, as from lookup_dbsnp).
    The window is ``chrom_seq[s : s + window]`` with ``s = pos - window // 2``,
    so the SNP sits at offset ``window // 2`` (the usual centered model input).
    ``fasta`` is a path or a ``pyfastx.Fasta``. Returns the kept rows, sorted by
    (chrom, pos).

    SNPs on chromosomes missing from ``fasta`` are dropped with a warning. If
    none of the SNPs' chromosomes are in ``fasta`` (e.g. "chr1" vs "1"), a
    ``ValueError`` is raised instead.
    """
    if not isinstance(fasta, pyfastx.Fasta):
        fasta = pyfastx.Fasta(fasta)
    in_fasta = snps["chrom"].astype(str).isin(set(fasta.keys()))
    if len(snps) and not in_fasta.any():
        raise ValueError(
            "None of the SNP chromosomes are in the FASTA (e.g. "
            f"{snps['chrom'].iloc[0]!r} vs {next(iter(fasta.keys()))!r}); "
            "check that the chromosome names match."
        )
    if not in_fasta.all():
        missing = sorted(snps.loc[~in_fasta, "chrom"].astype(str).unique())
        logger.warning(
            f"Dropping {(~in_fasta).sum()} SNPs on chromosomes not in the FASTA: "
            f"{', '.join(missing[:10])}{' ...' if len(missing) > 10 else ''}"
        )
        snps = snps[in_fasta]
    snps = snps.sort_values(["chrom", "pos"])
    keep = []
    for row in tqdm.tqdm(snps.itertuples(), total=snps.shape[0], disable=not verbose):
        # 0-based half-open window [start, start + window) with the SNP at
        # offset window // 2, i.e. seq[pos - window // 2 : pos + window // 2]
        start = int(row.pos) - window // 2
        if start < 0:
            keep.append(False)
            continue
        # pyfastx takes 1-based inclusive coordinates
        seq = fasta.fetch(str(row.chrom), (start + 1, start + window))
        keep.append(is_clean(seq, window, allowed_chars))
    return snps[keep].reset_index(drop=True)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "-i",
        "--input",
        type=str,
        required=True,
        help="Input SNPs tsv. Required columns: chrom, pos",
    )
    parser.add_argument("-f", "--fasta", type=str, required=True)
    parser.add_argument("-o", "--output", type=str, required=True)
    parser.add_argument(
        "-w", "--in_window", type=int, default=2114, help="Window size to check"
    )
    parser.add_argument(
        "-a", "--allowed_chars", type=str, default="ACGT", help="Allowed characters"
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Whether to print progress bar"
    )
    args = parser.parse_args(argv)
    setup_logging(args.verbose)

    snps = pd.read_csv(args.input, sep="\t")
    clean = filter_clean_snps(
        snps, args.fasta, args.in_window, args.allowed_chars, args.verbose
    )
    print(
        f"Filtered out {len(snps) - len(clean)} due to disallowed characters "
        f"or length != {args.in_window}"
    )
    clean.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
