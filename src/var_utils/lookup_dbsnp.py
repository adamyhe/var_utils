# lookup_dbsnp.py
# Author: Adam Youlin He <adamyhe@gmail.com>

"""
Fetch coordinates, alleles and allele frequencies of biallelic autosomal SNPs
for a list of rsIDs, from either:

  --dbsnp: a UCSC dbSNP table, e.g. for hg38
      https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz
  --vcf: an NCBI dbSNP VCF with UCSC chromosome names, e.g. b156/b157
      https://ftp.ncbi.nlm.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz
      (chromosomes renamed with bcftools annotate --rename-chrs). Add --index
      with an rsidx index of the same VCF to avoid scanning the whole file.
"""

import argparse
import logging
import os

from var_utils import dbsnp_vcf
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


def lookup_dbsnp_vcf(
    rsids,
    vcf_path,
    index_path=None,
    freq_source=dbsnp_vcf.DEFAULT_FREQ_SOURCE,
    biallelic_tolerance=dbsnp_vcf.DEFAULT_BIALLELIC_TOLERANCE,
    tmp_dir=None,
    return_dropped=False,
):
    """Look up biallelic autosomal SNP records for ``rsids`` in a dbSNP VCF.

    With ``index_path`` (an rsidx index of ``vcf_path``), records are fetched
    with tabix; otherwise the whole VCF is scanned with zgrep. Frequencies come
    from the ``freq_source`` study in ``INFO/FREQ``; see
    ``dbsnp_vcf.parse_dbsnp_vcf`` for ``biallelic_tolerance``. ``return_dropped``
    works as in ``lookup_dbsnp``, with reasons from
    ``var_utils.dbsnp_vcf.DROP_REASONS``.
    """
    rsids = list(rsids)
    if index_path:
        records = dbsnp_vcf.fetch_vcf_rsids_indexed(
            rsids, vcf_path, index_path, tmp_dir=tmp_dir
        )
    else:
        records = dbsnp_vcf.grep_vcf_rsids(rsids, vcf_path, tmp_dir=tmp_dir)
    out, reason = dbsnp_vcf.parse_dbsnp_vcf_with_reasons(
        records, freq_source, biallelic_tolerance
    )
    if not return_dropped:
        return out
    dropped = summarize_dropped(
        rsids, records["id"], reason, reasons=dbsnp_vcf.DROP_REASONS
    )
    return out, dropped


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
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "-d",
        "--dbsnp",
        type=str,
        help="Path to gzipped UCSC dbSNP table (e.g. snp151.txt.gz).",
    )
    source.add_argument(
        "--vcf",
        type=str,
        help="Path to an NCBI dbSNP VCF with UCSC chromosome names "
        "(bgzipped and tabix-indexed if --index is used).",
    )
    parser.add_argument(
        "--index",
        type=str,
        default=None,
        help="rsidx index of the --vcf file. Without it the whole VCF is scanned.",
    )
    parser.add_argument(
        "--freq_source",
        type=str,
        default=dbsnp_vcf.DEFAULT_FREQ_SOURCE,
        help="Study in the VCF's INFO/FREQ to take allele frequencies from "
        "(e.g. 1000Genomes, GnomAD, TOPMED, dbGaP_PopFreq). Only with --vcf.",
    )
    parser.add_argument(
        "--biallelic_tolerance",
        type=float,
        default=dbsnp_vcf.DEFAULT_BIALLELIC_TOLERANCE,
        help="Largest total frequency allowed for alleles other than REF and ALT. "
        "Large studies report rare third alleles (e.g. 2/6404 = 0.0003 in "
        "1000Genomes 30x), so a looser value (e.g. 0.001) keeps more SNPs. "
        "Only with --vcf.",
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
    if args.index and not args.vcf:
        parser.error("--index requires --vcf")

    tmp_dir = args.tmp
    if tmp_dir is not None and not os.path.isdir(tmp_dir):
        tmp_dir = os.path.dirname(os.path.abspath(tmp_dir))

    rsids = read_rsids(args.input)
    if args.vcf:
        logger.info(
            f"Looking up {len(rsids)} rsIDs in {args.vcf} "
            f"({'rsidx index ' + args.index if args.index else 'full scan'}, "
            f"frequencies from {args.freq_source})..."
        )
        out_df, dropped = lookup_dbsnp_vcf(
            rsids,
            args.vcf,
            index_path=args.index,
            freq_source=args.freq_source,
            biallelic_tolerance=args.biallelic_tolerance,
            tmp_dir=tmp_dir,
            return_dropped=True,
        )
    else:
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
