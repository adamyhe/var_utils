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


def test_lookup_dbsnp_cli_dropped(make_row, write_snp151, tmp_path, capsys):
    db = write_snp151(
        [
            make_row("rs1"),
            make_row("rs2", cls="deletion"),
            make_row("rs3", exceptions="RefAlleleMismatch"),
        ]
    )
    rsids = tmp_path / "rsids.txt"
    rsids.write_text("rs1\nrs2\nrs3\nrs4\n")
    out, dropped = tmp_path / "out.tsv", tmp_path / "dropped.tsv"
    lookup_dbsnp.main(
        ["-i", str(rsids), "-d", db, "-o", str(out), "--dropped", str(dropped)]
    )
    assert pd.read_csv(out, sep="\t")["rsid"].tolist() == ["rs1"]
    assert pd.read_csv(dropped, sep="\t").to_dict("records") == [
        {"rsid": "rs2", "reason": "not_snv"},
        {"rsid": "rs3", "reason": "ref_allele_mismatch"},
        {"rsid": "rs4", "reason": "not_in_dbsnp"},
    ]
    assert "3 of 4 rsIDs not reported" in capsys.readouterr().err


def test_lookup_and_preprocess_filter_the_same(make_row, write_snp151, tmp_path):
    lines = [
        make_row("rs1"),
        make_row("rs2", exceptions="RefAlleleMismatch"),
        make_row("rs3", alleles="A,G,T,", freqs="0.5,0.3,0.2,"),
        make_row("rs4", ref="T", alleles="C,G,T,", freqs="0.1,0.0,0.9,"),
    ]
    db = write_snp151(lines)
    rsids = [f"rs{i}" for i in range(1, 5)]
    looked_up = lookup_dbsnp.lookup_dbsnp(rsids, db, tmp_dir=tmp_path)
    background = preprocess_snp151.preprocess_snp151(db)
    pd.testing.assert_frame_equal(looked_up, background)
    assert looked_up["rsid"].tolist() == ["rs1", "rs4"]


def test_preprocess_snp151_cli(make_row, write_snp151, tmp_path):
    db = write_snp151(
        [
            make_row("rs1"),
            make_row("rs2", exceptions="RefAlleleMismatch"),
            make_row("rs3", freq_count=0, alleles="", freqs=""),
            make_row("rs4", alleles="A,G,T,", freqs="0.6,0.3,0.1,"),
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
