import numpy as np
import pandas as pd
import pytest

from var_utils.match_allele_frequency import main, match_allele_frequency


@pytest.fixture
def target():
    return pd.DataFrame(
        {
            "chrom": ["chr1"] * 4,
            "pos": [1, 2, 3, 4],
            "rsid": ["t1", "t2", "t3", "shared"],
            "ref_freq": [0.05, 0.05, 0.55, 0.95],
        }
    )


@pytest.fixture
def background():
    rng = np.random.RandomState(0)
    n = 300
    return pd.DataFrame(
        {
            "chrom": ["chr2"] * n + ["chr1"],
            "pos": list(range(n)) + [4],
            "rsid": [f"b{i}" for i in range(n)] + ["shared"],
            "ref_freq": list(rng.uniform(0, 1, n).round(4)) + [0.95],
        }
    )


def bin_counts(df, size=0.1):
    bins = np.arange(0, 1 + size / 10, size)
    return pd.cut(df["ref_freq"], bins, include_lowest=True).value_counts()


@pytest.mark.parametrize("ratio", [1, 3])
def test_matches_bin_counts(target, background, ratio):
    out = match_allele_frequency(
        target, background, frequency_bin_size=0.1, ratio=ratio, random_state=1
    )
    expected = bin_counts(target) * ratio
    pd.testing.assert_series_equal(bin_counts(out), expected)
    assert "shared" not in set(out["rsid"])
    assert out["rsid"].is_unique


def test_seed_is_reproducible(target, background):
    a = match_allele_frequency(target, background, 0.1, random_state=7)
    b = match_allele_frequency(target, background, 0.1, random_state=7)
    pd.testing.assert_frame_equal(a, b)


def test_seed_matches_legacy_global_seeding(target, background):
    """Same --random_seed gives the same sample as the pre-refactor tool,
    which seeded numpy's global RNG and sampled bin by bin."""
    out = match_allele_frequency(target, background, 0.1, random_state=7)
    np.random.seed(7)
    bins = np.arange(0, 1.01, 0.1)
    bg = background[~background["rsid"].isin(target["rsid"])]
    tb = pd.cut(target["ref_freq"], bins, include_lowest=True)
    bb = pd.cut(bg["ref_freq"], bins, include_lowest=True)
    legacy = pd.concat([bg[bb == b].sample(int((tb == b).sum())) for b in tb.unique()])
    pd.testing.assert_frame_equal(out, legacy.sort_values(["chrom", "pos"]))


def test_inputs_not_mutated(target, background):
    before = target.copy()
    match_allele_frequency(target, background, 0.1, random_state=0)
    pd.testing.assert_frame_equal(target, before)


def test_insufficient_background_raises(target, background):
    with pytest.raises(ValueError, match="needs 200 background SNPs"):
        match_allele_frequency(target, background, 0.1, ratio=100, random_state=0)


@pytest.mark.parametrize("size", [0, 1, -0.1])
def test_bad_bin_size(target, background, size):
    with pytest.raises(ValueError, match="Bin size"):
        match_allele_frequency(target, background, size)


def test_cli(target, background, tmp_path):
    t, b, o = tmp_path / "t.tsv", tmp_path / "b.tsv", tmp_path / "o.tsv"
    target.to_csv(t, sep="\t", index=False)
    background.to_csv(b, sep="\t", index=False)
    main(["-t", str(t), "-b", str(b), "-o", str(o), "-f", "0.1", "-s", "3"])
    assert len(pd.read_csv(o, sep="\t")) == len(target)
