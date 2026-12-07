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


@pytest.mark.parametrize("window", [10, 11])
def test_window_is_centered_on_snp(tmp_path, window):
    """The window is chrom_seq[pos - window//2 : pos - window//2 + window]
    (pos 0-based), so the SNP is at offset window // 2."""
    seq = "A" * 50
    path = tmp_path / "g.fa"
    pos = 20
    # Ns just outside the window on both sides keep it; one base further in drops it
    s = pos - window // 2
    for n_at, kept in [
        (s - 1, True),
        (s + window, True),
        (s, False),
        (s + window - 1, False),
    ]:
        g = seq[:n_at] + "N" + seq[n_at + 1 :]
        path.write_text(f">chr1\n{g}\n")
        for idx in tmp_path.glob("g.fa.fxi"):
            idx.unlink()
        out = cleanup_snps.filter_clean_snps(
            pd.DataFrame({"chrom": ["chr1"], "pos": [pos]}), str(path), window=window
        )
        assert (len(out) == 1) is kept, (n_at, kept)


def test_window_before_chromosome_start(fasta):
    snps = pd.DataFrame({"chrom": ["chr2", "chr2"], "pos": [4, 5]})
    out = cleanup_snps.filter_clean_snps(snps, fasta, window=10)
    assert out["pos"].tolist() == [5]


def test_missing_chromosome_is_dropped(fasta, caplog):
    snps = pd.DataFrame({"chrom": ["chr1", "chrUn_x"], "pos": [10, 10]})
    out = cleanup_snps.filter_clean_snps(snps, fasta, window=10)
    assert out["chrom"].tolist() == ["chr1"]
    assert "Dropping 1 SNPs on chromosomes not in the FASTA: chrUn_x" in caplog.text


def test_no_matching_chromosomes_raises(fasta):
    snps = pd.DataFrame({"chrom": ["1", "2"], "pos": [10, 10]})
    with pytest.raises(ValueError, match="chromosome names match"):
        cleanup_snps.filter_clean_snps(snps, fasta, window=10)
