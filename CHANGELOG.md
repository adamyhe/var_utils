# Changelog

## Unreleased

### Added
- `lookup_dbsnp --vcf`: look up rsIDs in an NCBI dbSNP VCF (e.g. b156/b157, with UCSC chromosome names) instead of the UCSC snp151 table. Frequencies come from one `INFO/FREQ` study (`--freq_source`, default `1000Genomes`). With `--index`, records are fetched through an rsidx index and `tabix` instead of scanning the whole VCF. Output columns, filters and `--dropped` reasons match snp151 mode; `--biallelic_tolerance` sets how much frequency other alleles may have (default 0.001, looser than snp151 mode's 1e-4 because large studies report rare third alleles).
- `preprocess_dbsnp_vcf`: builds a genome-wide background set for `match_allele_frequency` from a dbSNP VCF, with the same rules and options as `lookup_dbsnp --vcf`.

### Changed
- snp151 support is now legacy (kept working; NCBI dbSNP VCFs are preferred). The snp151 code moved from `var_utils.dbsnp` to `var_utils.snp151`; `var_utils.dbsnp` now holds what both formats share. `summarize_dropped` takes the records' rsIDs and the format's `DROP_REASONS` explicitly. Command line options are unchanged, and output is byte-identical on real data.
- `preprocess_snp151` uses `pigz` when it is installed.

### Fixed
- **`lookup_dbsnp --index` read the whole rsidx index.** The rsID lookup joined the index table to the requested rsIDs in an order that made SQLite scan every row of the index (~26 GB for dbSNP 157) rather than look each rsID up by its key, so a lookup of even a few rsIDs could run for a very long time. The requested rsIDs now drive the join, and each is one indexed lookup: 3,227 rsIDs against dbSNP 157 take about 5 seconds. Output is unchanged.
- snp151 rows listing more frequency values than alleles could, depending on other rows in the same chunk, have an extra value picked as an allele (output with `alt` missing). Only the row's own alleles are now considered. Real snp151 rows always have matching counts, so real outputs are unaffected.

## v0.3.0

### Fixed
- **`lookup_dbsnp` dropped SNPs and mismatched allele frequencies.** Rows at the end of the dbSNP file, typically all of chr8 and chr9, were silently dropped. Most of the SNPs it did return carried another SNP's `ref_freq`/`alt_freq`. The cause was a pandas index misalignment after non-SNV rows were filtered out. The old `preprocess/preprocess_snp151.py` script had the same bug. **Regenerate any outputs made with v0.2.x**, plus anything downstream of them (e.g. `match_allele_frequency` results).
- `lookup_dbsnp`/`preprocess_snp151`: some snp151 records list their frequency alleles on the opposite strand from the strand column (e.g. rs72704277), so `refNCBI` matched neither allele. The wrong allele was called `alt` and given the other allele's frequency. The opposite orientation is now tried; rows where `refNCBI` matches neither orientation are dropped. Strand-ambiguous (A/T, C/G) SNPs can't be detected this way. This affected about 0.1% of SNPs in real data.
- `lookup_dbsnp`/`preprocess_snp151`: SNPs with a trace third allele (frequency < 1e-4, e.g. rs9657966) were dropped, or kept with the wrong `alt` when the trace allele was listed first. The two most frequent alleles are now used. This adds about 0.2% more SNPs on real data.
- `match_allele_frequency`: bin sizes that don't divide 1 evenly (e.g. 0.03) silently left high-frequency target SNPs unmatched. Targets with a missing or out-of-range `ref_freq` now raise an error instead of being skipped.
- `cleanup_snps`: the sequence window is now centered on the SNP. It was one base to the left, and odd window sizes rejected every SNP.
- `ld_fetch`: an rsID unknown to Ensembl no longer aborts the whole run; it is skipped with a warning. Rate-limit (429) and server errors are retried with backoff.
- `ld_fetch`: a request that still fails after retries no longer aborts the run and discards every result. The rsID is logged and listed in `<output>.failed.txt` (or `--failed`); everything else is written, and the command exits with status 1.
- `ld_fetch`: an unknown `--pop` used to give an empty output with one warning per rsID. It is now rejected before any LD request, with the list of valid populations. `--metric` only accepts `d_prime` or `r2`.
- `cleanup_snps`: a SNP on a chromosome missing from the FASTA crashed the run. These SNPs are now dropped with a warning; if no SNP's chromosome is in the FASTA (e.g. `chr1` vs `1`), it raises an error up front.

### Changed
- `match_allele_frequency` bins by **minor allele frequency** by default. Use `--match_on ref_freq` for the old behavior; with the same `--random_seed` it reproduces old samples exactly.
- `ld_fetch` output includes the lead (input) rsIDs. Use `--exclude_lead` for the old behavior. Output is now sorted.
- `lookup_dbsnp` warns how many input rsIDs were not reported and why (not a SNV, not in dbSNP, not biallelic, ...). The new `--dropped` option writes them to a TSV.
- `lookup_dbsnp` now applies the same filters as `preprocess_snp151`, so target and background SNPs are selected the same way. Rows with a `RefAlleleMismatch` exception are now excluded.
- `lookup_dbsnp`: rsIDs are matched exactly, and blank input lines are ignored. `--tmp` is now a directory for the temporary rsID file.
- `preprocess/preprocess_snp151.py` is now the installed `preprocess_snp151` command, with `--dbsnp`/`--output` arguments. It needs `gzip` and `awk` instead of `pigz`, and uses much less memory.
- The Python package is now `var_utils` (it was `src`). Command names are unchanged.
- Requires Python ≥ 3.10.
- The build backend is now hatchling (was setuptools). `MANIFEST.in` is replaced by `[tool.hatch.build.targets.sdist]` in `pyproject.toml`; the sdist still includes the tests.

- The distribution is renamed **`variant-utils`** (was `var_utils`) and published on PyPI: `pip install variant-utils`. The import name (`var_utils`) and command names are unchanged. If you have v0.2.x installed from git, run `pip uninstall var_utils` first.

### Added
- Test suite (pytest), lint/format config (ruff), and GitHub Actions CI on Python 3.10–3.14.
- A GitHub Actions workflow that publishes to PyPI when a GitHub release is published, using trusted publishing.
