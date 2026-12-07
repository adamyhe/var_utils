# preprocess_snp151.py
# Author: Adam Youlin He <adamyhe@gmail.com>

"""
Convert a full UCSC dbSNP table (e.g.
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz) into a
table of biallelic autosomal SNPs with allele frequencies, for use as the
background set in match_allele_frequency.
"""

import argparse
import logging
import subprocess

import pandas as pd

from var_utils._utils import setup_logging
from var_utils.dbsnp import ALLELES, parse_snp151, read_snp151

logger = logging.getLogger(__name__)

# Pre-filter with awk (much faster than pandas on the full table): autosomes,
# alleleFreqCount > 0, and no RefAlleleMismatch exception.
AWK_FILTER = r"$2 ~ /^chr[0-9]+$/ && $22 && !/RefAlleleMismatch/"


def filter_snp151(df: pd.DataFrame) -> pd.DataFrame:
    """Parse raw snp151 rows, keeping SNPs with exactly two listed alleles."""
    has_two_alleles = df[ALLELES].astype(str).str.len() == 4  # e.g. "A,G,"
    return parse_snp151(df[has_two_alleles])


def preprocess_snp151(dbsnp_path: str, chunksize: int = 1_000_000) -> pd.DataFrame:
    gunzip = subprocess.Popen(["gzip", "-dc", dbsnp_path], stdout=subprocess.PIPE)
    awk = subprocess.Popen(
        ["awk", "-F", "\t", AWK_FILTER], stdin=gunzip.stdout, stdout=subprocess.PIPE
    )
    gunzip.stdout.close()  # let gzip get SIGPIPE if awk exits early
    # Parse in chunks so only the (much smaller) parsed output is held in memory
    chunks = read_snp151(awk.stdout, chunksize=chunksize)
    out = pd.concat([filter_snp151(c) for c in chunks], ignore_index=True)
    awk.stdout.close()
    for name, proc in (("awk", awk), ("gzip", gunzip)):
        if proc.wait() != 0:
            raise RuntimeError(f"{name} failed with exit code {proc.returncode}")
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "-d",
        "--dbsnp",
        type=str,
        required=True,
        help="Path to gzipped UCSC dbSNP file.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=str,
        default="snp151.wfreqs.biallelic.tsv.gz",
        help="Output file path (compressed if it ends in .gz).",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Print logging messages."
    )
    args = parser.parse_args(argv)
    setup_logging(args.verbose)

    logger.info(f"Filtering {args.dbsnp}...")
    out_df = preprocess_snp151(args.dbsnp)
    out_df.to_csv(args.output, sep="\t", index=False)
    logger.info(f"Saved {len(out_df)} SNPs to {args.output}")


if __name__ == "__main__":
    main()
