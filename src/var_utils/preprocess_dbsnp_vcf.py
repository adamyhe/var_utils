# preprocess_dbsnp_vcf.py
# Author: Adam Youlin He <adamyhe@gmail.com>

"""
Convert a full NCBI dbSNP VCF with UCSC chromosome names (e.g. b156/b157,
https://ftp.ncbi.nlm.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz with
chromosomes renamed) into a table of biallelic autosomal SNPs with allele
frequencies from one INFO/FREQ study, for use as the background set in
match_allele_frequency. Uses the same rules as lookup_dbsnp --vcf, so targets
looked up that way and this background are selected identically.
"""

import logging
import re

import pandas as pd

from var_utils import dbsnp_vcf
from var_utils._utils import cli_parser, setup_logging
from var_utils.dbsnp import decompress_command, empty_output, pipeline

logger = logging.getLogger(__name__)

# Pre-filter for the ~1 billion records, far faster than pandas:
# 1. grep -F for "<study>:" (most records have no frequencies from any one
#    study, and grep -F skips them very quickly);
# 2. awk: autosomes, single-base REF and ALT alleles, and an INFO/FREQ entry
#    for the study. Each kept record is cut down to CHROM, POS, ID, REF, ALT
#    and an INFO holding only VC and that study's FREQ entry.
# parse_dbsnp_vcf applies the same checks and the rest, so this only saves time
# and memory.
AWK_PROGRAM = r"""
BEGIN { FS = OFS = "\t"; prefix = source ":" }
$1 !~ /^chr[0-9]+$/ { next }
length($4) != 1 || $4 !~ /^[ACGT]$/ || $5 !~ /^[ACGT](,[ACGT])*$/ { next }
{
    info = ";" $8
    i = index(info, ";FREQ=")
    if (!i) next
    freq = substr(info, i + 6)
    j = index(freq, ";")
    if (j) freq = substr(freq, 1, j - 1)
    n = split(freq, entries, "|")
    keep = ""
    for (k = 1; k <= n; k++)
        if (index(entries[k], prefix) == 1) { keep = entries[k]; break }
    if (keep == "") next
    vc = "SNV"
    if (match(info, /;VC=[^;]*/)) vc = substr(info, RSTART + 4, RLENGTH - 4)
    print $1, $2, $3, $4, $5, ".", ".", "VC=" vc ";FREQ=" keep
}
"""


def preprocess_dbsnp_vcf(
    vcf_path: str,
    freq_source: str = dbsnp_vcf.DEFAULT_FREQ_SOURCE,
    biallelic_tolerance: float = dbsnp_vcf.DEFAULT_BIALLELIC_TOLERANCE,
    chunksize: int = 1_000_000,
) -> pd.DataFrame:
    """Every biallelic autosomal SNP in a dbSNP VCF, as from ``parse_dbsnp_vcf``."""
    # The name is passed to grep and awk, so only allow plain study names
    if not re.fullmatch(r"[A-Za-z0-9_.\-]+", freq_source):
        raise ValueError(f"Invalid frequency source name: {freq_source!r}")
    parsed = []
    n_records = 0
    with pipeline(
        decompress_command(vcf_path),
        ["grep", "-F", f"{freq_source}:"],
        ["awk", "-v", f"source={freq_source}", AWK_PROGRAM],
    ) as stream:
        for chunk in dbsnp_vcf.read_vcf_records_chunked(stream, chunksize):
            parsed.append(
                dbsnp_vcf.parse_dbsnp_vcf(chunk, freq_source, biallelic_tolerance)
            )
            n_records += len(chunk)
            logger.info(f"Parsed {n_records} prefiltered records...")
    if not parsed:
        return empty_output()
    return pd.concat(parsed, ignore_index=True)


def main(argv=None):
    parser = cli_parser(__doc__)
    parser.add_argument(
        "--vcf",
        required=True,
        help="Path to a gzipped NCBI dbSNP VCF with UCSC chromosome names.",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="dbsnp_vcf.biallelic.tsv.gz",
        help="Output file path (compressed if it ends in .gz).",
    )
    parser.add_argument(
        "--freq_source",
        default=dbsnp_vcf.DEFAULT_FREQ_SOURCE,
        help="Study in INFO/FREQ to take allele frequencies from "
        "(e.g. 1000Genomes, GnomAD, TOPMED, dbGaP_PopFreq). Use the same value "
        "as for lookup_dbsnp --vcf.",
    )
    parser.add_argument(
        "--biallelic_tolerance",
        type=float,
        default=dbsnp_vcf.DEFAULT_BIALLELIC_TOLERANCE,
        help="Largest total frequency allowed for alleles other than REF and ALT. "
        "Use the same value as for lookup_dbsnp --vcf.",
    )
    args = parser.parse_args(argv)
    setup_logging(args.verbose)

    logger.info(f"Filtering {args.vcf} (frequencies from {args.freq_source})...")
    out = preprocess_dbsnp_vcf(args.vcf, args.freq_source, args.biallelic_tolerance)
    out.to_csv(args.output, sep="\t", index=False)
    logger.info(f"Saved {len(out)} SNPs to {args.output}")


if __name__ == "__main__":
    main()
