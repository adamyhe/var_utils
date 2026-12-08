import gzip

import pandas as pd
import pytest

from var_utils import dbsnp, lookup_dbsnp, preprocess_dbsnp_vcf

HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


@pytest.fixture
def write_gz_vcf(tmp_path):
    def _write(lines, name="dbsnp.vcf.gz"):
        path = tmp_path / name
        with gzip.open(path, "wt") as f:
            f.write(HEADER + "".join(line + "\n" for line in lines))
        return str(path)

    return _write


@pytest.fixture
def lines(make_vcf_row):
    return [
        make_vcf_row("rs1", pos=11),
        make_vcf_row("rs2", pos=21, ref="C", alt="T", freq="1000Genomes:0.25,0.75"),
        make_vcf_row("rs3", pos=31, ref="AT", alt="A", vc="DEL"),
        make_vcf_row("rs4", pos=41, ref="AC", alt="GT", vc="MNV"),
        make_vcf_row("rs5", chrom="chrX", pos=51),
        make_vcf_row("rs6", chrom="chr1_KI270706v1_random", pos=61),
        # only a different study, including one whose name starts with ours
        make_vcf_row("rs7", pos=71, freq="GnomAD:0.5,0.5|1000Genomes_30x:0.5,0.5"),
        make_vcf_row("rs8", pos=81, alt="C,T", freq="1000Genomes:0.5,0.3,0.2"),
        # trace third allele (2/6404) is allowed by the default tolerance
        make_vcf_row(
            "rs9",
            pos=91,
            ref="T",
            alt="C,G",
            freq="GnomAD:.,.,.|1000Genomes:0.3741,0.6255,0.0003123",
        ),
        make_vcf_row("rs10", pos=101, freq=""),
        make_vcf_row(
            "rs11",
            chrom="chr2",
            pos=5,
            ref="G",
            alt="A,C",
            freq="1000Genomes:0.1,0.9,.",
        ),
    ]


def test_preprocess_dbsnp_vcf(lines, write_gz_vcf):
    out = preprocess_dbsnp_vcf.preprocess_dbsnp_vcf(write_gz_vcf(lines))
    assert list(out.columns) == dbsnp.OUTPUT_COLUMNS
    assert out[["rsid", "pos", "ref", "alt", "ref_freq", "alt_freq"]].to_dict(
        "records"
    ) == [
        {
            "rsid": "rs1",
            "pos": 10,
            "ref": "A",
            "alt": "G",
            "ref_freq": 0.7,
            "alt_freq": 0.3,
        },
        {
            "rsid": "rs2",
            "pos": 20,
            "ref": "C",
            "alt": "T",
            "ref_freq": 0.25,
            "alt_freq": 0.75,
        },
        {
            "rsid": "rs9",
            "pos": 90,
            "ref": "T",
            "alt": "C",
            "ref_freq": 0.3741,
            "alt_freq": 0.6255,
        },
        {
            "rsid": "rs11",
            "pos": 4,
            "ref": "G",
            "alt": "A",
            "ref_freq": 0.1,
            "alt_freq": 0.9,
        },
    ]


def test_freq_source_and_tolerance(lines, write_gz_vcf):
    path = write_gz_vcf(lines)
    out = preprocess_dbsnp_vcf.preprocess_dbsnp_vcf(path, freq_source="GnomAD")
    assert out["rsid"].tolist() == ["rs7"]
    out = preprocess_dbsnp_vcf.preprocess_dbsnp_vcf(path, biallelic_tolerance=1e-4)
    assert "rs9" not in out["rsid"].tolist()
    with pytest.raises(ValueError, match="Invalid frequency source"):
        preprocess_dbsnp_vcf.preprocess_dbsnp_vcf(path, freq_source="a b")


def test_matches_lookup_dbsnp_vcf(lines, write_gz_vcf, tmp_path):
    """Background and lookup_dbsnp --vcf targets must be selected identically."""
    path = write_gz_vcf(lines)
    background = preprocess_dbsnp_vcf.preprocess_dbsnp_vcf(path, chunksize=3)
    rsids = [line.split("\t")[2] for line in lines]
    looked_up = lookup_dbsnp.lookup_dbsnp_vcf(rsids, path, tmp_dir=tmp_path)
    pd.testing.assert_frame_equal(background, looked_up)


def test_no_matches(make_vcf_row, write_gz_vcf):
    out = preprocess_dbsnp_vcf.preprocess_dbsnp_vcf(
        write_gz_vcf([make_vcf_row("rs1", chrom="chrX")])
    )
    assert out.empty and list(out.columns) == dbsnp.OUTPUT_COLUMNS


def test_cli(lines, write_gz_vcf, tmp_path):
    out = tmp_path / "bg.tsv.gz"
    preprocess_dbsnp_vcf.main(["--vcf", write_gz_vcf(lines), "-o", str(out)])
    assert pd.read_csv(out, sep="\t")["rsid"].tolist() == ["rs1", "rs2", "rs9", "rs11"]
