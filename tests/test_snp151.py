import io

import pandas as pd
import pytest

from var_utils import dbsnp, snp151


def parse_with_reasons(lines):
    raw = snp151.read_snp151(io.StringIO("\n".join(lines) + "\n"))
    return snp151.parse_snp151_with_reasons(raw)


def parse(lines):
    return parse_with_reasons(lines)[0]


def test_plus_strand_alt_is_second_allele(make_row):
    out = parse([make_row("rs1", ref="A", alleles="A,G,", freqs="0.7,0.3,")])
    assert out.to_dict("records") == [
        {
            "chrom": "chr1",
            "pos": 100,
            "rsid": "rs1",
            "ref": "A",
            "strand": "+",
            "alt": "G",
            "alt_freq": 0.3,
            "ref_freq": 0.7,
        }
    ]


def test_plus_strand_alt_is_first_allele(make_row):
    out = parse([make_row("rs1", ref="G", alleles="A,G,", freqs="0.2,0.8,")])
    row = out.iloc[0]
    assert (row.alt, row.alt_freq, row.ref_freq) == ("A", 0.2, 0.8)


def test_minus_strand_alleles_are_complemented(make_row):
    # Alleles listed on the - strand: T,C -> A,G on the + strand
    out = parse(
        [make_row("rs1", strand="-", ref="A", alleles="T,C,", freqs="0.9,0.1,")]
    )
    row = out.iloc[0]
    assert (row.alt, row.alt_freq, row.ref_freq) == ("G", 0.1, 0.9)


def test_minus_strand_flag_with_plus_strand_alleles(make_row):
    """Regression: some snp151 records (e.g. rs72704277) say strand '-' but list
    frequency alleles on the + strand, so refNCBI matches neither complemented
    allele. Previously the wrong allele was called alt with the other allele's
    frequency."""
    out = parse(
        [
            make_row(
                "rs1", strand="-", ref="A", alleles="A,G,", freqs="0.978834,0.021166,"
            )
        ]
    )
    row = out.iloc[0]
    assert (row.alt, row.alt_freq, row.ref_freq) == ("G", 0.021166, 0.978834)


def test_plus_strand_flag_with_minus_strand_alleles(make_row):
    # e.g. rs4956949: strand '+', ref G, frequency alleles C,T (= G,A on +)
    out = parse([make_row("rs1", ref="G", alleles="C,T,", freqs="0.319289,0.680711,")])
    row = out.iloc[0]
    assert (row.alt, row.alt_freq, row.ref_freq) == ("A", 0.680711, 0.319289)


def test_ref_matching_neither_orientation_is_dropped(make_row):
    out = parse(
        [
            make_row("rs1", ref="A", alleles="C,G,", freqs="0.6,0.4,"),
            make_row("rs2", ref="A", alleles="A,G,", freqs="0.6,0.4,"),
        ]
    )
    assert out["rsid"].tolist() == ["rs2"]


def test_filters_non_single_non_autosomal_and_non_biallelic(make_row):
    out = parse(
        [
            make_row("rs1"),
            make_row("rs2", cls="deletion"),
            make_row("rs3", chrom="chrX"),
            make_row("rs4", chrom="chr1_KI270706v1_random"),
            make_row("rs5", alleles="A,G,T,", freqs="0.5,0.3,0.2,"),
            make_row("rs6", alleles="", freqs="", freq_count=0),
        ]
    )
    assert out["rsid"].tolist() == ["rs1"]


def test_frequencies_align_after_filtering(make_row):
    """Regression: frequencies must stay with their row when earlier rows are
    dropped (previously misaligned by index and silently dropped)."""
    out = parse(
        [
            make_row("rs0", cls="deletion"),
            make_row("rs1", ref="A", alleles="A,G,", freqs="0.6,0.4,"),
            make_row("rs2", ref="C", alleles="C,T,", freqs="0.25,0.75,"),
        ]
    )
    assert out["rsid"].tolist() == ["rs1", "rs2"]
    assert out["ref_freq"].tolist() == [0.6, 0.25]
    assert out["alt_freq"].tolist() == [0.4, 0.75]
    assert out.index.tolist() == [0, 1]


def test_invalid_strand_raises(make_row):
    with pytest.raises(ValueError, match="Invalid strand"):
        parse([make_row("rs1", strand="?")])


def test_empty_input():
    out = snp151.parse_snp151(snp151.read_snp151(io.StringIO("")))
    assert out.empty
    assert list(out.columns) == dbsnp.OUTPUT_COLUMNS


def test_grep_rsids_exact_match(make_row, write_snp151, tmp_path):
    path = write_snp151([make_row("rs1"), make_row("rs12"), make_row("rs2")])
    df = snp151.grep_rsids(["rs1", "", "rs2", "rs1"], path, tmp_dir=tmp_path)
    assert sorted(df[snp151.NAME]) == ["rs1", "rs2"]
    assert not list(tmp_path.glob("var_utils_rsids_*"))  # temp file cleaned up


def test_grep_rsids_no_matches(make_row, write_snp151):
    path = write_snp151([make_row("rs1")])
    assert snp151.grep_rsids(["rs999"], path).empty
    assert isinstance(snp151.grep_rsids([], path), pd.DataFrame)


def test_drop_reasons(make_row):
    lines = [
        make_row("rs1"),
        make_row("rs2", cls="deletion"),
        make_row("rs3", chrom="chrX"),
        make_row("rs4", exceptions="RefAlleleMismatch"),
        make_row("rs5", alleles="", freqs="", freq_count=0),
        make_row("rs6", alleles="A,G,T,", freqs="0.5,0.3,0.2,"),
        make_row("rs7", ref="A", alleles="C,G,", freqs="0.6,0.4,"),
    ]
    raw = snp151.read_snp151(io.StringIO("\n".join(lines) + "\n"))
    out, reason = snp151.parse_snp151_with_reasons(raw)
    assert out["rsid"].tolist() == ["rs1"]
    assert reason.tolist() == [pd.NA, *snp151.DROP_REASONS]


def test_trace_third_allele_is_biallelic(make_row):
    """A third allele rarer than 1e-4 doesn't make a SNP multiallelic, even if
    it is listed first (e.g. rs9657966: C,G,T 0.981388,0.018563,0.000049)."""
    out = parse(
        [
            make_row(
                "rs1", ref="G", alleles="C,G,T,", freqs="0.981388,0.018563,0.000049,"
            ),
            make_row("rs2", ref="G", alleles="T,C,G,", freqs="0.00005,0.3,0.69995,"),
        ]
    )
    assert out["rsid"].tolist() == ["rs1", "rs2"]
    assert out["alt"].tolist() == ["C", "C"]
    assert out["alt_freq"].tolist() == [0.981388, 0.3]
    assert out["ref_freq"].tolist() == [0.018563, 0.69995]


def test_summarize_dropped(make_row):
    lines = [
        make_row("rs1"),
        # rs2 is on an alt contig and, on the autosome, has no frequencies:
        # report the row that got further
        make_row("rs2", chrom="chr5_KI270793v1_alt"),
        make_row("rs2", alleles="", freqs="", freq_count=0),
        # rs3 has one good row and one dropped row: not reported as dropped
        make_row("rs3", pos=1),
        make_row("rs3", chrom="chrX"),
        make_row("rs4", cls="deletion"),
    ]
    raw = snp151.read_snp151(io.StringIO("\n".join(lines) + "\n"))
    _, reason = snp151.parse_snp151_with_reasons(raw)
    dropped = dbsnp.summarize_dropped(
        ["rs1", "rs2", "rs3", "rs4", "rs9"],
        raw[snp151.NAME],
        reason,
        snp151.DROP_REASONS,
    )
    assert dropped.to_dict("records") == [
        {"rsid": "rs2", "reason": "no_frequencies"},
        {"rsid": "rs4", "reason": "not_snv"},
        {"rsid": "rs9", "reason": dbsnp.NOT_IN_DBSNP},
    ]


def test_extra_frequency_values_are_ignored(make_row):
    """Frequencies beyond the row's own alleles are ignored. Previously rows
    were padded to the widest allele list in the chunk, so with a wider
    neighbor the extra value could be picked as an allele (with alt NaN)."""
    out, reason = parse_with_reasons(
        [
            make_row("rs1", ref="T", alleles="T,A,", freqs="0.75,0.00005,0.25,"),
            make_row("rs2", alleles="A,G,T,", freqs="0.7,0.3,0,"),
        ]
    )
    assert reason.tolist() == ["not_biallelic", pd.NA]
    assert out["rsid"].tolist() == ["rs2"]
