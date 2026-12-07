# match_allele_frequency.py
# Adam He <adamyhe@gmail.com>

"""
Tool to sample a background variant set to match the allele frequency distribution
of a target set of SNPs.
"""

import argparse
import logging

import numpy as np
import pandas as pd
import tqdm

from var_utils._utils import setup_logging

logger = logging.getLogger(__name__)


MATCH_ON = ("maf", "ref_freq")


def frequency_bins(bin_size: float, upper: float = 1.0) -> np.ndarray:
    """Bin edges from 0 to ``upper`` in steps of ``bin_size``.

    If ``bin_size`` does not divide ``upper`` evenly, the last bin is narrower.
    """
    edges = np.arange(0, upper, bin_size)
    edges = edges[edges < upper - bin_size * 1e-6]  # avoid a sliver bin from rounding
    return np.append(edges, upper)


def matching_frequency(ref_freq: pd.Series, match_on: str = "maf") -> pd.Series:
    """The frequency SNPs are binned by: the minor allele frequency
    ``min(ref_freq, 1 - ref_freq)`` (assumes biallelic SNPs), or ``ref_freq``.
    """
    if match_on == "maf":
        return np.minimum(ref_freq, 1 - ref_freq)
    if match_on == "ref_freq":
        return ref_freq
    raise ValueError(f"match_on must be one of {MATCH_ON}, not {match_on!r}")


def match_allele_frequency(
    df_target: pd.DataFrame,
    df_background: pd.DataFrame,
    frequency_bin_size: float = 0.01,
    ratio: int = 1,
    random_state=None,
    verbose: bool = False,
    match_on: str = "maf",
) -> pd.DataFrame:
    """Sample background SNPs so their allele frequency histogram matches the
    target's.

    Both frames need columns ``rsid`` and ``ref_freq``; background SNPs whose
    rsID is in the target are excluded. SNPs are binned by minor allele
    frequency (``match_on="maf"``, bins span [0, 0.5]) or by reference allele
    frequency (``match_on="ref_freq"``, bins span [0, 1]; the pre-0.3 behavior).
    Each target bin gets ``ratio`` times as many background SNPs, sampled
    without replacement.

    ``random_state`` may be an int seed or a ``np.random.RandomState``.
    Returns the sampled background rows, sorted by (chrom, pos) if present.
    """
    if not 0 < frequency_bin_size < 1:
        raise ValueError("Bin size must be between 0 and 1.")
    if not isinstance(random_state, np.random.RandomState):
        random_state = np.random.RandomState(random_state)

    df_bg = df_background[~df_background["rsid"].isin(df_target["rsid"])]

    bins = frequency_bins(frequency_bin_size, 0.5 if match_on == "maf" else 1.0)
    target_freq = matching_frequency(df_target["ref_freq"], match_on)
    target_bins = pd.cut(target_freq, bins=bins, include_lowest=True)
    unbinned = target_bins.isna()
    if unbinned.any():
        raise ValueError(
            f"{unbinned.sum()} target SNPs have a missing ref_freq or one outside "
            "[0, 1], e.g. rsid "
            f"{df_target.loc[unbinned, 'rsid'].iloc[0]}"
        )
    bg_freq = matching_frequency(df_bg["ref_freq"], match_on)
    bg_bins = pd.cut(bg_freq, bins=bins, include_lowest=True)
    # Row positions of background SNPs in each bin (original order kept)
    bg_groups = bg_bins.groupby(bg_bins, observed=True).indices

    matched = []
    for b in tqdm.tqdm(
        target_bins.unique(),
        disable=not verbose,
        desc=f"Sampling in {match_on} bins of {frequency_bin_size}",
    ):
        n = int((target_bins == b).sum()) * ratio
        pool = df_bg.iloc[bg_groups.get(b, [])]
        if len(pool) < n:
            raise ValueError(
                f"Frequency bin {b} needs {n} background SNPs but only {len(pool)} "
                "are available; use a larger background set, a larger bin size, "
                "or a smaller ratio."
            )
        matched.append(pool.sample(n, replace=False, random_state=random_state))

    df_matched = pd.concat(matched) if matched else df_bg.iloc[:0]
    sort_cols = [c for c in ("chrom", "pos") if c in df_matched.columns]
    if sort_cols:
        df_matched = df_matched.sort_values(sort_cols)
    return df_matched


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "-t",
        "--df_target",
        type=str,
        required=True,
        help="Tab separated file with target SNPs to match "
        "(must have column 'ref_freq').",
    )
    parser.add_argument(
        "-b",
        "--df_background",
        type=str,
        required=True,
        help="Tab separated file with background SNPs that will be sampled "
        "(must have column 'ref_freq').",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=str,
        required=True,
        help="Output file path to save matched SNPs.",
    )
    parser.add_argument(
        "-f",
        "--frequency_bin_size",
        type=float,
        default=0.01,
        help="Size of bins to group SNP frequencies by.",
    )
    parser.add_argument(
        "-m",
        "--match_on",
        choices=MATCH_ON,
        default="maf",
        help="Bin SNPs by minor allele frequency, min(ref_freq, 1 - ref_freq), or "
        "by ref_freq (the behavior before v0.3.0).",
    )
    parser.add_argument(
        "-r",
        "--ratio",
        type=int,
        default=1,
        help="Ratio of background SNPs to target SNPs.",
    )
    parser.add_argument(
        "-s",
        "--random_seed",
        type=int,
        default=None,
        help="Seed for random number generator.",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Whether to print progress bar."
    )
    args = parser.parse_args(argv)
    setup_logging(args.verbose)

    df_target = pd.read_csv(args.df_target, sep="\t")
    logger.info(f"Loaded {len(df_target)} target SNPs")
    df_bg = pd.read_csv(args.df_background, sep="\t")
    logger.info(f"Loaded {len(df_bg)} background SNPs")

    df_matched = match_allele_frequency(
        df_target,
        df_bg,
        frequency_bin_size=args.frequency_bin_size,
        ratio=args.ratio,
        random_state=args.random_seed,
        verbose=args.verbose,
        match_on=args.match_on,
    )
    df_matched.to_csv(args.output, sep="\t", index=False)
    logger.info(f"Saved {df_matched.shape[0]} matched SNPs to {args.output}")


if __name__ == "__main__":
    main()
