import pandas as pd
import pytest

from var_utils import cleanup_snps


@pytest.mark.parametrize(
    "seq, expected",
    [("ACGT", True), ("acgt", True), ("ACNT", False), ("ACG", False)],
)
def test_is_clean(seq, expected):
    assert cleanup_snps.is_clean(seq, 4) is expected


@pytest.fixture
def fasta(tmp_path):
    path = tmp_path / "genome.fa"
    # chr1: 40 bases, N at 1-based position 31
    chr1 = "ACGT" * 7 + "AC" + "N" + "GTACGTACG"
    path.write_text(f">chr1\n{chr1}\n>chr2\n{'ACGT' * 10}\n")
    return str(path)


def test_filter_clean_snps(fasta):
    snps = pd.DataFrame(
        {
            "chrom": ["chr2", "chr1", "chr1", "chr1"],
            "pos": [20, 10, 30, 39],
            "rsid": ["rs_ok2", "rs_ok", "rs_n", "rs_edge"],
        }
    )
    out = cleanup_snps.filter_clean_snps(snps, fasta, window=10)
    # rs_n has an N in its window; rs_edge's window runs off the chromosome end
    assert out["rsid"].tolist() == ["rs_ok", "rs_ok2"]


def test_cleanup_snps_cli(fasta, tmp_path, capsys):
    inp = tmp_path / "snps.tsv"
    out = tmp_path / "out.tsv"
    pd.DataFrame({"chrom": ["chr1", "chr1"], "pos": [10, 30]}).to_csv(
        inp, sep="\t", index=False
    )
    cleanup_snps.main(["-i", str(inp), "-f", fasta, "-o", str(out), "-w", "10"])
    assert pd.read_csv(out, sep="\t")["pos"].tolist() == [10]
    assert "Filtered out 1" in capsys.readouterr().out
