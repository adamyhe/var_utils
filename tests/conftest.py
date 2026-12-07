import gzip

import pytest

from var_utils import dbsnp


def snp151_row(
    rsid,
    chrom="chr1",
    pos=100,
    strand="+",
    ref="A",
    cls="single",
    alleles="A,G,",
    freqs="0.700000,0.300000,",
    exceptions="",
    freq_count=2,
):
    """One raw UCSC snp151 line (tab-separated, no newline)."""
    row = [""] * dbsnp.N_COLUMNS
    row[0] = "585"
    row[dbsnp.CHROM] = chrom
    row[dbsnp.CHROM_START] = str(pos)
    row[3] = str(pos + 1)
    row[dbsnp.NAME] = rsid
    row[5] = "0"
    row[dbsnp.STRAND] = strand
    row[dbsnp.REF_NCBI] = ref
    row[8] = ref
    row[9] = "/".join(a for a in alleles.split(",") if a)
    row[dbsnp.CLASS] = cls
    row[dbsnp.EXCEPTIONS] = exceptions
    row[dbsnp.ALLELE_FREQ_COUNT] = str(freq_count)
    row[dbsnp.ALLELES] = alleles
    row[dbsnp.ALLELE_FREQS] = freqs
    return "\t".join(row)


@pytest.fixture
def make_row():
    return snp151_row


@pytest.fixture
def write_snp151(tmp_path):
    """Write raw snp151 lines to a gzipped file and return its path."""

    def _write(lines, name="snp151.txt.gz"):
        path = tmp_path / name
        with gzip.open(path, "wt") as f:
            f.write("".join(line + "\n" for line in lines))
        return str(path)

    return _write
