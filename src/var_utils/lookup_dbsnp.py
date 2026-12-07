# lookup_dbsnp.py
# Author: Adam Youlin He <adamyhe@gmail.com>

"""
Fetch coordinates, alleles and allele frequencies of biallelic autosomal SNPs
for a list of rsIDs, from either:

  --vcf: an NCBI dbSNP VCF with UCSC chromosome names, e.g. b157
      https://ftp.ncbi.nlm.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz
      with chromosomes renamed. Add --index with an rsidx index of the same
      VCF to avoid scanning the whole file.
  --dbsnp: a UCSC dbSNP table (legacy), e.g. for hg38
      https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz
"""

import logging
import os

from var_utils import dbsnp_vcf, snp151
from var_utils._utils import cli_parser, read_rsids, setup_logging
from var_utils.dbsnp import summarize_dropped

logger = logging.getLogger(__name__)


def lookup_dbsnp_vcf(
    rsids,
    vcf_path,
    index_path=None,
    freq_source=dbsnp_vcf.DEFAULT_FREQ_SOURCE,
    biallelic_tolerance=dbsnp_vcf.DEFAULT_BIALLELIC_TOLERANCE,
    tmp_dir=None,
    return_dropped=False,
):
    """Look up biallelic autosomal SNPs for ``rsids`` in a dbSNP VCF.

    With ``index_path`` (an rsidx index of ``vcf_path``), records are fetched
    with tabix; otherwise the whole VCF is scanned with zgrep. See
    ``dbsnp_vcf.parse_dbsnp_vcf`` for ``freq_source`` and
    ``biallelic_tolerance``.

    With ``return_dropped``, also returns a frame (columns ``rsid``,
    ``reason``) of the requested rsIDs that produced no output; reasons are
    ``dbsnp_vcf.DROP_REASONS`` or ``dbsnp.NOT_IN_DBSNP``.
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
    dropped = summarize_dropped(rsids, records["id"], reason, dbsnp_vcf.DROP_REASONS)
    return out, dropped


def lookup_dbsnp(rsids, dbsnp_path, tmp_dir=None, return_dropped=False):
    """Look up biallelic autosomal SNPs for ``rsids`` in a snp151 table (legacy).

    ``return_dropped`` works as in ``lookup_dbsnp_vcf``, with reasons from
    ``snp151.DROP_REASONS``.
    """
    rsids = list(rsids)
    rows = snp151.grep_rsids(rsids, dbsnp_path, tmp_dir=tmp_dir)
    out, reason = snp151.parse_snp151_with_reasons(rows)
    if not return_dropped:
        return out
    dropped = summarize_dropped(rsids, rows[snp151.NAME], reason, snp151.DROP_REASONS)
    return out, dropped


def main(argv=None):
    parser = cli_parser(__doc__)
    parser.add_argument(
        "-i", "--input", required=True, help="File of rsIDs, one per line."
    )
    parser.add_argument("-o", "--output", required=True, help="Output file path.")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--vcf",
        help="Path to an NCBI dbSNP VCF with UCSC chromosome names "
        "(bgzipped and tabix-indexed if --index is used).",
    )
    source.add_argument(
        "-d", "--dbsnp", help="Path to a gzipped UCSC dbSNP table (e.g. snp151.txt.gz)."
    )
    vcf = parser.add_argument_group("VCF options (only with --vcf)")
    vcf.add_argument(
        "--index",
        help="rsidx index of the --vcf file. Without it the whole VCF is scanned.",
    )
    vcf.add_argument(
        "--freq_source",
        default=dbsnp_vcf.DEFAULT_FREQ_SOURCE,
        help="Study in the VCF's INFO/FREQ to take allele frequencies from "
        "(e.g. 1000Genomes, GnomAD, TOPMED, dbGaP_PopFreq).",
    )
    vcf.add_argument(
        "--biallelic_tolerance",
        type=float,
        default=dbsnp_vcf.DEFAULT_BIALLELIC_TOLERANCE,
        help="Largest total frequency allowed for alleles other than REF and ALT. "
        "Looser than snp151 mode (1e-4) because large studies report rare third "
        "alleles (e.g. 2/6404 = 0.0003 in 1000Genomes 30x).",
    )
    parser.add_argument(
        "-t",
        "--tmp",
        help="Directory for temporary files (default: system temp dir). "
        "If a file path is given, its directory is used.",
    )
    parser.add_argument(
        "--dropped",
        help="Optional output TSV listing each input rsID that was not reported "
        "(columns: rsid, reason).",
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
        method = f"rsidx index {args.index}" if args.index else "full scan"
        logger.info(
            f"Looking up {len(rsids)} rsIDs in {args.vcf} ({method}, "
            f"frequencies from {args.freq_source})..."
        )
        out, dropped = lookup_dbsnp_vcf(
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
        out, dropped = lookup_dbsnp(
            rsids, args.dbsnp, tmp_dir=tmp_dir, return_dropped=True
        )

    out.to_csv(args.output, sep="\t", index=False)
    logger.info(f"Saved {len(out)} SNPs to {args.output}")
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
