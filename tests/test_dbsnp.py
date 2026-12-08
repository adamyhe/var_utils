"""Tests for the code shared by the dbSNP formats (var_utils.dbsnp)."""

import math

import pandas as pd
import pytest

from var_utils import dbsnp


def test_parse_frequencies():
    f = dbsnp.parse_frequencies("0.7,.,0.3,")
    assert f[0] == 0.7 and math.isnan(f[1]) and f[2] == 0.3 and len(f) == 3
    assert math.isnan(dbsnp.parse_frequencies("")[0])


@pytest.mark.parametrize(
    "freqs, n, expected",
    [
        ([0.7, 0.3], 2, (0, 1)),
        ([0.3, 0.7], 2, (0, 1)),  # returned in listed order
        ([0.0002, 0.3, 0.6998], 3, (1, 2)),  # trace allele listed first
        ([0.5, 0.3, 0.2], 3, None),  # truly multiallelic
        ([1.0], 1, None),  # monomorphic
        ([0.7], 2, None),  # missing frequency
        ([0.7, math.nan], 2, None),
        ([0.5, 0.5, 0.0], 3, (0, 1)),
        ([0.0, 0.5, 0.5], 3, (1, 2)),
        ([0.7, 0.3, 0.9], 2, (0, 1)),  # extra values ignored
    ],
)
def test_top_two(freqs, n, expected):
    assert dbsnp.top_two(freqs, n, 1e-3) == expected


def test_top_two_tolerance():
    assert dbsnp.top_two([0.6, 0.3999, 0.0001], 3, 1e-4) == (0, 1)
    assert dbsnp.top_two([0.6, 0.3998, 0.0002], 3, 1e-4) is None
    assert dbsnp.top_two([0.6, 0.3998, 0.0002], 3, 1e-3) == (0, 1)


def test_top_two_ties_go_to_first_listed():
    assert dbsnp.top_two([0.4, 0.4, 0.4], 3, 0.5) == (0, 1)


def test_build_output_keeps_rows_aligned():
    parsed = [
        dbsnp.dropped("not_snv"),
        (None, "G", 0.4, 0.6),
        (None, "T", 0.75, 0.25),
    ]
    # A non-default index must not misalign columns (pandas aligns Series)
    chrom = pd.Series(["chr1", "chr2", "chr3"], index=[10, 11, 12])
    out, reason = dbsnp.build_output(
        parsed,
        chrom.index,
        chrom=chrom,
        pos=[1, 2, 3],
        rsid=["rs1", "rs2", "rs3"],
        ref=["A", "A", "C"],
        strand="+",
    )
    assert out.to_dict("list") == {
        "chrom": ["chr2", "chr3"],
        "pos": [2, 3],
        "rsid": ["rs2", "rs3"],
        "ref": ["A", "C"],
        "strand": ["+", "+"],
        "alt": ["G", "T"],
        "alt_freq": [0.4, 0.75],
        "ref_freq": [0.6, 0.25],
    }
    assert reason.index.tolist() == [10, 11, 12]
    assert reason.tolist() == ["not_snv", pd.NA, pd.NA]


def test_build_output_nothing_kept():
    out, reason = dbsnp.build_output(
        [dbsnp.dropped("not_snv")],
        [0],
        chrom=["chr1"],
        pos=[1],
        rsid=["rs1"],
        ref=["A"],
        strand="+",
    )
    assert out.empty and list(out.columns) == dbsnp.OUTPUT_COLUMNS
    assert reason.tolist() == ["not_snv"]


def test_pipeline():
    with dbsnp.pipeline(["printf", "b\\na\\nb\\n"], ["sort", "-u"]) as stream:
        assert stream.read() == b"a\nb\n"


def test_pipeline_grep_without_matches_is_ok():
    with dbsnp.pipeline(["printf", "a\\n"], ["grep", "zzz"]) as stream:
        assert stream.read() == b""


def test_pipeline_raises_on_failure(tmp_path):
    with pytest.raises(RuntimeError, match="gzip failed"):
        with dbsnp.pipeline(["gzip", "-dc", str(tmp_path / "missing.gz")]) as stream:
            stream.read()


def test_pipeline_kills_commands_if_block_raises():
    with pytest.raises(KeyError):
        with dbsnp.pipeline(["yes"], ["cat"]) as stream:
            stream.read(10)
            raise KeyError("stop")
