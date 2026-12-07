# preprocess_snp151.py
# Author: Adam Youlin He <adamyhe@gmail.com>

"""
Convert a full UCSC dbSNP table (e.g.
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz) into a
table of biallelic autosomal SNPs with allele frequencies, for use as the
background set in match_allele_frequency. Legacy: prefer preprocess_dbsnp_vcf.
"""

import logging

import pandas as pd

from var_utils._utils import cli_parser, setup_logging
from var_utils.dbsnp import decompress_command, pipeline
from var_utils.snp151 import parse_snp151, read_snp151

logger = logging.getLogger(__name__)

# awk pre-filter (much faster than pandas on the ~700M-row table): autosomes,
# alleleFreqCount > 0 and no RefAlleleMismatch exception. parse_snp151 applies
# the same checks and the rest, so this only saves time.
AWK_FILTER = r"$2 ~ /^chr[0-9]+$/ && $22 && !/RefAlleleMismatch/"


def preprocess_snp151(dbsnp_path: str, chunksize: int = 1_000_000) -> pd.DataFrame:
    """Every biallelic autosomal SNP in a snp151 table, as from ``parse_snp151``."""
    with pipeline(
        decompress_command(dbsnp_path), ["awk", "-F", "\t", AWK_FILTER]
    ) as stream:
        # Parsed in chunks, so only the (much smaller) output is held in memory
        chunks = read_snp151(stream, chunksize=chunksize)
        return pd.concat([parse_snp151(c) for c in chunks], ignore_index=True)


def main(argv=None):
    parser = cli_parser(__doc__)
    parser.add_argument(
        "-d", "--dbsnp", required=True, help="Path to gzipped UCSC dbSNP table."
    )
    parser.add_argument(
        "-o",
        "--output",
        default="snp151.wfreqs.biallelic.tsv.gz",
        help="Output file path (compressed if it ends in .gz).",
    )
    args = parser.parse_args(argv)
    setup_logging(args.verbose)

    logger.info(f"Filtering {args.dbsnp}...")
    out = preprocess_snp151(args.dbsnp)
    out.to_csv(args.output, sep="\t", index=False)
    logger.info(f"Saved {len(out)} SNPs to {args.output}")


if __name__ == "__main__":
    main()
