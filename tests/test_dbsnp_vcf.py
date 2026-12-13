import io
import shutil
import sqlite3

import pandas as pd
import pytest

from var_utils import dbsnp, dbsnp_vcf, lookup_dbsnp

requires_htslib = pytest.mark.skipif(
    not (shutil.which("tabix") and shutil.which("bgzip")),
    reason="needs tabix and bgzip (htslib)",
)


def records(lines):
    return dbsnp_vcf.read_vcf_records(io.StringIO("\n".join(lines) + "\n"))


def parse(lines, **kwargs):
    return dbsnp_vcf.parse_dbsnp_vcf_with_reasons(records(lines), **kwargs)


def test_parse_basic(make_vcf_row):
    out, reason = parse([make_vcf_row("rs1", pos=101, ref="A", alt="G")])
    assert out.to_dict("records") == [
        {
            "chrom": "chr1",
            "pos": 100,  # 0-based, like snp151 chromStart
            "rsid": "rs1",
            "ref": "A",
            "strand": "+",
            "alt": "G",
            "alt_freq": 0.3,
            "ref_freq": 0.7,
        }
    ]
    assert list(out.columns) == dbsnp.OUTPUT_COLUMNS
    assert reason.isna().all()


def test_frequency_source_is_selected(make_vcf_row):
    row = make_vcf_row("rs1", freq="GnomAD:0.6,0.4|1000Genomes:0.9,0.1|TOPMED:.,.")
    out, _ = parse([row])
    assert (out.ref_freq[0], out.alt_freq[0]) == (0.9, 0.1)
    out, _ = parse([row], freq_source="GnomAD")
    assert (out.ref_freq[0], out.alt_freq[0]) == (0.6, 0.4)
    out, reason = parse([row], freq_source="TOPMED")  # all missing
    assert out.empty and reason[0] == "not_biallelic"
    out, reason = parse([row], freq_source="ALSPAC")
    assert out.empty and reason[0] == "no_frequencies"


def test_multiallelic_alt_uses_two_most_frequent(make_vcf_row):
    # ALT lists three alleles; only C is common, T is a trace allele, G missing
    out, _ = parse(
        [
            make_vcf_row(
                "rs1", ref="A", alt="G,C,T", freq="1000Genomes:0.8,.,0.19995,0.00005"
            )
        ]
    )
    assert (out.alt[0], out.alt_freq[0], out.ref_freq[0]) == ("C", 0.19995, 0.8)


def test_biallelic_tolerance(make_vcf_row):
    # third allele seen twice in 1000 Genomes 30x (2/6404)
    row = make_vcf_row(
        "rs1", ref="T", alt="C,G", freq="1000Genomes:0.3741,0.6255,0.0003123"
    )
    out, _ = parse([row])  # default 0.001
    assert (out.alt[0], out.alt_freq[0], out.ref_freq[0]) == ("C", 0.6255, 0.3741)
    _, reason = parse([row], biallelic_tolerance=1e-4)  # snp151 mode's rule
    assert reason[0] == "not_biallelic"
    _, reason = parse(
        [make_vcf_row("rs2", ref="T", alt="C,G", freq="1000Genomes:0.37,0.628,0.002")]
    )
    assert reason[0] == "not_biallelic"


def test_drop_reasons(make_vcf_row):
    lines = [
        make_vcf_row("rs1"),
        make_vcf_row("rs2", ref="AT", alt="A", vc="DEL"),
        make_vcf_row("rs3", chrom="chrX"),
        make_vcf_row("rs4", freq="GnomAD:0.7,0.3"),
        make_vcf_row("rs5", alt="G,C", freq="1000Genomes:0.5,0.3,0.2"),
        make_vcf_row("rs6", alt="G,C", freq="1000Genomes:0,0.6,0.4"),
    ]
    out, reason = parse(lines)
    assert out["rsid"].tolist() == ["rs1"]
    assert reason.tolist() == [pd.NA, *dbsnp_vcf.DROP_REASONS]


def test_mnv_with_snv_tag_is_not_snv(make_vcf_row):
    out, reason = parse([make_vcf_row("rs1", ref="AC", alt="GT", vc="MNV")])
    assert reason[0] == "not_snv"


def test_empty():
    out, reason = dbsnp_vcf.parse_dbsnp_vcf_with_reasons(dbsnp_vcf.empty_records())
    assert out.empty and list(out.columns) == dbsnp.OUTPUT_COLUMNS
    assert reason.empty
    assert dbsnp_vcf.read_vcf_records(io.StringIO("##header\n#CHROM\n")).empty


def test_grep_vcf_rsids_exact_match(make_vcf_row, write_snp151, tmp_path):
    lines = [
        make_vcf_row("rs1", pos=1),
        make_vcf_row("rs12", pos=2),
        make_vcf_row("rs2", pos=3),
    ]
    path = write_snp151(lines, name="dbsnp.vcf.gz")  # plain gzip is enough for zgrep
    recs = dbsnp_vcf.grep_vcf_rsids(["rs1", "rs2", "rs1", ""], path, tmp_dir=tmp_path)
    assert recs["id"].tolist() == ["rs1", "rs2"]
    assert not list(tmp_path.glob("var_utils_rsids_*"))


@requires_htslib
def test_fetch_indexed(make_vcf_row, write_vcf, write_rsidx, tmp_path):
    lines = [
        make_vcf_row("rs1", pos=10),
        # three rsIDs at one position: only the requested ones come back
        make_vcf_row("rs2", pos=20),
        make_vcf_row("rs22", pos=20, ref="A", alt="C"),
        make_vcf_row("rs222", pos=20, ref="AT", alt="A", vc="DEL"),
        make_vcf_row("rs3", chrom="chr2", pos=5),
    ]
    vcf, idx = write_vcf(lines), write_rsidx(lines)
    recs = dbsnp_vcf.fetch_vcf_rsids_indexed(
        ["rs3", "rs2", "rs222", "rs999"], vcf, idx, tmp_dir=tmp_path
    )
    assert sorted(recs["id"]) == ["rs2", "rs222", "rs3"]
    assert not list(tmp_path.glob("var_utils_regions_*"))
    assert dbsnp_vcf.fetch_vcf_rsids_indexed(["rs999"], vcf, idx).empty


def test_rsidx_positions(make_vcf_row, write_rsidx):
    lines = [make_vcf_row("rs1", pos=10), make_vcf_row("rs1", chrom="chr1_alt", pos=5)]
    pos = dbsnp_vcf.rsidx_positions(["rs1", "rs2", "bad"], write_rsidx(lines))
    assert pos.to_dict("records") == [{"rsid": "rs1", "chrom": "chr1", "pos": 10}]


def test_rsidx_query_uses_primary_key(make_vcf_row, write_rsidx):
    # rsid_to_coord must be searched by rsID, not scanned: a scan reads the whole
    # index (tens of GB for a full dbSNP build) however few rsIDs are requested.
    lines = [make_vcf_row(f"rs{i}", pos=i + 1) for i in range(1000)]
    conn = sqlite3.connect(write_rsidx(lines))
    try:
        conn.execute("CREATE TEMP TABLE query (rsid INTEGER PRIMARY KEY)")
        conn.executemany("INSERT INTO query VALUES (?)", [(1,), (500,)])
        explain = conn.execute(f"EXPLAIN QUERY PLAN {dbsnp_vcf.RSIDX_QUERY}")
        plan = [row[-1] for row in explain]
    finally:
        conn.close()
    assert any(s.startswith("SEARCH r USING INTEGER PRIMARY KEY") for s in plan), plan
    assert not any(s.startswith("SCAN r") for s in plan), plan


@requires_htslib
@pytest.mark.parametrize("indexed", [False, True])
def test_lookup_dbsnp_cli_vcf(make_vcf_row, write_vcf, write_rsidx, tmp_path, indexed):
    lines = [
        make_vcf_row("rs1", pos=11),
        make_vcf_row("rs2", pos=21, ref="C", alt="T", freq="1000Genomes:0.25,0.75"),
        make_vcf_row("rs3", pos=31, ref="AT", alt="A", vc="DEL"),
        make_vcf_row("rs4", pos=41, freq="GnomAD:0.5,0.5"),
    ]
    vcf = write_vcf(lines)
    rsids = tmp_path / "rsids.txt"
    rsids.write_text("rs1\nrs2\nrs3\nrs4\nrs5\n")
    out, dropped = tmp_path / "out.tsv", tmp_path / "dropped.tsv"
    argv = ["-i", str(rsids), "--vcf", vcf, "-o", str(out), "--dropped", str(dropped)]
    if indexed:
        argv += ["--index", write_rsidx(lines)]
    lookup_dbsnp.main(argv)
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns) == dbsnp.OUTPUT_COLUMNS
    assert df[["rsid", "pos", "alt", "ref_freq"]].to_dict("records") == [
        {"rsid": "rs1", "pos": 10, "alt": "G", "ref_freq": 0.7},
        {"rsid": "rs2", "pos": 20, "alt": "T", "ref_freq": 0.25},
    ]
    assert pd.read_csv(dropped, sep="\t").to_dict("records") == [
        {"rsid": "rs3", "reason": "not_snv"},
        {"rsid": "rs4", "reason": "no_frequencies"},
        {"rsid": "rs5", "reason": "not_in_dbsnp"},
    ]


def test_index_requires_vcf(tmp_path):
    with pytest.raises(SystemExit):
        lookup_dbsnp.main(
            ["-i", "x", "-d", "snp151.txt.gz", "-o", "y", "--index", "z.db"]
        )


def test_dbsnp_and_vcf_are_exclusive():
    with pytest.raises(SystemExit):
        lookup_dbsnp.main(["-i", "x", "-d", "a", "--vcf", "b", "-o", "y"])
