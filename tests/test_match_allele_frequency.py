import numpy as np
import pandas as pd
import pytest

from var_utils.match_allele_frequency import (
    frequency_bins,
    main,
    match_allele_frequency,
)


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


def bin_counts(df, match_on, size=0.1):
    freq = df["ref_freq"]
    if match_on == "maf":
        freq = np.minimum(freq, 1 - freq)
    bins = frequency_bins(size, 0.5 if match_on == "maf" else 1.0)
    return pd.cut(freq, bins, include_lowest=True).value_counts()


@pytest.mark.parametrize("match_on", ["maf", "ref_freq"])
@pytest.mark.parametrize("ratio", [1, 3])
def test_matches_bin_counts(target, background, ratio, match_on):
    out = match_allele_frequency(
        target,
        background,
        frequency_bin_size=0.1,
        ratio=ratio,
        random_state=1,
        match_on=match_on,
    )
    expected = bin_counts(target, match_on) * ratio
    pd.testing.assert_series_equal(bin_counts(out, match_on), expected)
    assert "shared" not in set(out["rsid"])
    assert out["rsid"].is_unique


def test_seed_is_reproducible(target, background):
    a = match_allele_frequency(target, background, 0.1, random_state=7)
    b = match_allele_frequency(target, background, 0.1, random_state=7)
    pd.testing.assert_frame_equal(a, b)


def test_seed_matches_legacy_global_seeding(target, background):
    """Same --random_seed gives the same sample as the pre-refactor tool,
    which seeded numpy's global RNG and sampled bin by bin."""
    out = match_allele_frequency(
        target, background, 0.1, random_state=7, match_on="ref_freq"
    )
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
    with pytest.raises(ValueError, match="needs 300 background SNPs"):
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


@pytest.mark.parametrize("size", [0.01, 0.03, 0.07, 0.1, 0.3])
def test_frequency_bins_cover_zero_to_one(size):
    bins = frequency_bins(size)
    assert bins[0] == 0 and bins[-1] == 1.0
    widths = np.diff(bins)
    np.testing.assert_allclose(widths[:-1], size)  # equal bins...
    assert size * 1e-6 < widths[-1] <= size + 1e-12  # ...last may be narrower


def test_bin_size_not_dividing_one_keeps_high_freq_targets(target, background):
    """Regression: with bin size 0.03 the last edge was 0.99, so targets with
    ref_freq > 0.99 were silently left unmatched."""
    target = target.assign(ref_freq=[0.05, 0.5, 0.995, 1.0])
    background = background.assign(
        ref_freq=list(background["ref_freq"].iloc[:-20]) + [0.999] * 20
    )
    out = match_allele_frequency(target, background, 0.03, random_state=0)
    assert len(out) == len(target)


def test_missing_target_frequency_raises(target, background):
    target = target.assign(ref_freq=[0.1, np.nan, 0.5, 0.9])
    with pytest.raises(ValueError, match="1 target SNPs have a missing ref_freq"):
        match_allele_frequency(target, background, 0.1)


def test_maf_pools_complementary_frequencies():
    """ref_freq 0.02 and 0.98 have the same MAF, so they share a bin."""
    target = pd.DataFrame({"rsid": ["t1", "t2"], "ref_freq": [0.02, 0.98]})
    background = pd.DataFrame({"rsid": ["b1", "b2"], "ref_freq": [0.97, 0.99]})
    out = match_allele_frequency(target, background, 0.05, random_state=0)
    assert sorted(out["rsid"]) == ["b1", "b2"]
    with pytest.raises(ValueError, match="needs 1 background SNPs but only 0"):
        match_allele_frequency(
            target, background, 0.05, random_state=0, match_on="ref_freq"
        )


def test_bad_match_on(target, background):
    with pytest.raises(ValueError, match="match_on must be one of"):
        match_allele_frequency(target, background, 0.1, match_on="alt_freq")


def test_cli_match_on_ref_freq(target, background, tmp_path):
    t, b = tmp_path / "t.tsv", tmp_path / "b.tsv"
    target.to_csv(t, sep="\t", index=False)
    background.to_csv(b, sep="\t", index=False)
    outs = {}
    for m in ["maf", "ref_freq"]:
        o = tmp_path / f"{m}.tsv"
        main(
            ["-t", str(t), "-b", str(b), "-o", str(o), "-f", "0.1", "-s", "3", "-m", m]
        )
        outs[m] = pd.read_csv(o, sep="\t")
    expected = match_allele_frequency(
        target, background, 0.1, random_state=3, match_on="ref_freq"
    )
    assert outs["ref_freq"]["rsid"].tolist() == expected["rsid"].tolist()
