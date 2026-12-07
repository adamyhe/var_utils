# cleanup_snps.py
# Adam He <adamyhe@gmail.com>

"""
Tool to clean up a tsv containing SNPs of interest (such as one produced by
lookup_dbsnp). Excludes all SNPs that contain non-ACGT characters nearby
(default = 2114 bases).
"""

import argparse

import pandas as pd
import pyfastx
import tqdm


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

    ``snps`` needs columns ``chrom`` and ``pos``; ``fasta`` is a path or a
    ``pyfastx.Fasta``. Returns the kept rows, sorted by (chrom, pos).
    """
    if not isinstance(fasta, pyfastx.Fasta):
        fasta = pyfastx.Fasta(fasta)
    snps = snps.sort_values(["chrom", "pos"])
    keep = []
    for row in tqdm.tqdm(snps.itertuples(), total=snps.shape[0], disable=not verbose):
        start = max(0, int(row.pos) - window // 2)
        end = int(row.pos) + window // 2 - 1  # pyfastx includes the end
        seq = fasta.fetch(str(row.chrom), (start, end))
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
