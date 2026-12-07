# lookup_dbsnp.py
# Author: Adam Youlin He <adamyhe@gmail.com>

"""
Script to fetch coordinates and allele information from a UCSC dbSNP file for
a given list of rsIDs. For hg38, download from
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz
"""

import argparse
import logging
import os

from var_utils._utils import read_rsids, setup_logging
from var_utils.dbsnp import grep_rsids, parse_snp151_with_reasons, summarize_dropped

logger = logging.getLogger(__name__)


def lookup_dbsnp(rsids, dbsnp_path, tmp_dir=None, return_dropped=False):
    """Look up biallelic autosomal SNP records for ``rsids`` in a snp151 table.

    With ``return_dropped``, also returns a frame (columns ``rsid``,
    ``reason``) of the requested rsIDs that produced no output; see
    ``var_utils.dbsnp.DROP_REASONS`` and ``NOT_IN_DBSNP``.
    """
    rsids = list(rsids)
    raw = grep_rsids(rsids, dbsnp_path, tmp_dir=tmp_dir)
    out, reason = parse_snp151_with_reasons(raw)
    if not return_dropped:
        return out
    return out, summarize_dropped(rsids, raw, reason)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "-i",
        "--input",
        type=str,
        required=True,
        help="Text file with rsIDs to look up.",
    )
    parser.add_argument(
        "-d",
        "--dbsnp",
        type=str,
        required=True,
        help="Path to gzipped UCSC dbSNP file.",
    )
    parser.add_argument(
        "-o", "--output", type=str, required=True, help="Output file path."
    )
    parser.add_argument(
        "-t",
        "--tmp",
        type=str,
        default=None,
        help="Directory for the temporary rsID pattern file "
        "(default: system temp dir). "
        "If a file path is given, its directory is used.",
    )
    parser.add_argument(
        "--dropped",
        type=str,
        default=None,
        help="Optional output TSV listing each input rsID that was not reported "
        "(columns: rsid, reason).",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Print logging messages."
    )
    args = parser.parse_args(argv)
    setup_logging(args.verbose)

    tmp_dir = args.tmp
    if tmp_dir is not None and not os.path.isdir(tmp_dir):
        tmp_dir = os.path.dirname(os.path.abspath(tmp_dir))

    rsids = read_rsids(args.input)
    logger.info(f"Looking up {len(rsids)} rsIDs in {args.dbsnp}...")
    out_df, dropped = lookup_dbsnp(
        rsids, args.dbsnp, tmp_dir=tmp_dir, return_dropped=True
    )
    out_df.to_csv(args.output, sep="\t", index=False)
    logger.info(f"Saved {len(out_df)} SNPs to {args.output}")
    if len(dropped):
        counts = ", ".join(
            f"{n} {reason}" for reason, n in dropped["reason"].value_counts().items()
        )
        hint = "" if args.dropped else " (use --dropped to list them)"
        logger.warning(
            f"{len(dropped)} of {len(rsids)} rsIDs not reported: {counts}{hint}"
        )
    if args.dropped:
        dropped.to_csv(args.dropped, sep="\t", index=False)
        logger.info(f"Saved {len(dropped)} dropped rsIDs to {args.dropped}")


if __name__ == "__main__":
    main()
