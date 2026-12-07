import gzip
import sqlite3
import subprocess

import pytest

from var_utils import snp151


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
    row = [""] * snp151.N_COLUMNS
    row[0] = "585"
    row[snp151.CHROM] = chrom
    row[snp151.CHROM_START] = str(pos)
    row[3] = str(pos + 1)
    row[snp151.NAME] = rsid
    row[5] = "0"
    row[snp151.STRAND] = strand
    row[snp151.REF_NCBI] = ref
    row[8] = ref
    row[9] = "/".join(a for a in alleles.split(",") if a)
    row[snp151.CLASS] = cls
    row[snp151.EXCEPTIONS] = exceptions
    row[snp151.ALLELE_FREQ_COUNT] = str(freq_count)
    row[snp151.ALLELES] = alleles
    row[snp151.ALLELE_FREQS] = freqs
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


def vcf_row(
    rsid,
    chrom="chr1",
    pos=101,
    ref="A",
    alt="G",
    freq="1000Genomes:0.7,0.3",
    vc="SNV",
):
    """One dbSNP VCF data line (tab-separated, no newline). ``pos`` is 1-based."""
    info = [f"RS={rsid[2:]}", "dbSNPBuildID=156", f"VC={vc}"]
    if freq:
        info.append(f"FREQ={freq}")
    return "\t".join([chrom, str(pos), rsid, ref, alt, ".", ".", ";".join(info)])


@pytest.fixture
def make_vcf_row():
    return vcf_row


@pytest.fixture
def write_vcf(tmp_path):
    """Write VCF data lines to a bgzipped, tabix-indexed file and return its path.

    Lines are sorted by position, as tabix requires. Needs bgzip and tabix.
    """

    def _write(lines, name="dbsnp.vcf"):
        path = tmp_path / name
        key = {
            c: i for i, c in enumerate(dict.fromkeys(ln.split("\t")[0] for ln in lines))
        }
        lines = sorted(
            lines, key=lambda ln: (key[ln.split("\t")[0]], int(ln.split("\t")[1]))
        )
        header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        path.write_text(header + "".join(line + "\n" for line in lines))
        subprocess.run(["bgzip", "-f", str(path)], check=True)
        subprocess.run(["tabix", "-p", "vcf", f"{path}.gz"], check=True)
        return f"{path}.gz"

    return _write


@pytest.fixture
def write_rsidx(tmp_path):
    """Write an rsidx-format SQLite index for VCF data lines (as rsidx index does:
    first position per rsID wins)."""

    def _write(lines, name="dbsnp.rsidx.db"):
        path = tmp_path / name
        conn = sqlite3.connect(path)
        conn.execute(
            "CREATE TABLE rsid_to_coord (rsid INTEGER PRIMARY KEY, "
            "chrom TEXT NULL DEFAULT NULL, coord INTEGER NOT NULL DEFAULT 0)"
        )
        for line in lines:
            chrom, pos, rsid = line.split("\t")[:3]
            conn.execute(
                "INSERT OR IGNORE INTO rsid_to_coord VALUES (?, ?, ?)",
                (int(rsid[2:]), chrom, int(pos)),
            )
        conn.commit()
        conn.close()
        return str(path)

    return _write
