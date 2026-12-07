import pandas as pd

from var_utils import dbsnp, lookup_dbsnp, preprocess_snp151


def test_lookup_dbsnp_cli(make_row, write_snp151, tmp_path):
    db = write_snp151(
        [
            make_row("rs1", pos=10),
            make_row("rs2", pos=20, strand="-", ref="C", alleles="G,A,"),
            make_row("rs3", pos=30),
        ]
    )
    rsids = tmp_path / "rsids.txt"
    rsids.write_text("rs1\n\nrs2\n")
    out = tmp_path / "out.tsv"
    lookup_dbsnp.main(["-i", str(rsids), "-d", db, "-o", str(out)])
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns) == dbsnp.OUTPUT_COLUMNS
    assert df["rsid"].tolist() == ["rs1", "rs2"]
    assert df["alt"].tolist() == ["G", "T"]


def test_preprocess_snp151_cli(make_row, write_snp151, tmp_path):
    db = write_snp151(
        [
            make_row("rs1"),
            make_row("rs2", exceptions="RefAlleleMismatch"),
            make_row("rs3", freq_count=0, alleles="", freqs=""),
            make_row("rs4", alleles="A,G,T,", freqs="1.0,0.0,0.0,"),
            make_row("rs5", chrom="chrY"),
            make_row("rs6", ref="T", alleles="C,T,", freqs="0.1,0.9,"),
        ]
    )
    out = tmp_path / "bg.tsv.gz"
    preprocess_snp151.main(["-d", db, "-o", str(out)])
    df = pd.read_csv(out, sep="\t")
    assert df["rsid"].tolist() == ["rs1", "rs6"]
    assert df["ref_freq"].tolist() == [0.7, 0.9]


def test_preprocess_parses_in_chunks(make_row, write_snp151):
    db = write_snp151([make_row(f"rs{i}", pos=i) for i in range(7)])
    out = preprocess_snp151.preprocess_snp151(db, chunksize=2)
    assert out["rsid"].tolist() == [f"rs{i}" for i in range(7)]
    assert out.index.tolist() == list(range(7))
