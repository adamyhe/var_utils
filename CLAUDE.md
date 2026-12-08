# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

Small CLI tools for handling human genetic variants (SNPs). The PyPI distribution is `variant-utils`, but the import package is `var_utils` (src layout: `src/var_utils/`). `importlib.metadata` lookups must use the distribution name (see `__init__.py`). Releases go to PyPI through `.github/workflows/publish.yml` when a GitHub release `vX.Y.Z` is published; the tag must match `pyproject.toml`'s version. Each tool is a module with importable core functions plus a `main(argv=None)` CLI, registered under `[project.scripts]` in `pyproject.toml`.

## Commands

```bash
pip install -e '.[dev]'                     # or: uv venv && uv pip install -e '.[dev]'
pytest                                      # all tests
pytest tests/test_snp151.py::test_empty_input  # single test
ruff check . && ruff format .               # lint + format (config in pyproject.toml)
```

## Architecture

- **Shared code** (tool modules stay thin wrappers over these plus their own core function):
  - `dbsnp.py`: what both dbSNP formats share. The output schema (`OUTPUT_COLUMNS`), the biallelic rule (`top_two`: the two most frequent alleles must sum to 1 within a tolerance), `build_output` (per-record parse results -> output table + drop reasons), `summarize_dropped`, and shell helpers (`pipeline` for `cmd1 | cmd2 | ...` with exit-code checks, `decompress_command`, `zgrep_words`).
  - `dbsnp_vcf.py`: NCBI dbSNP VCFs (the current source). `snp151.py`: UCSC snp151 tables (legacy, kept working). Each has column definitions, a reader, a pure-Python per-record parser (`_parse_record` / `_parse_row`, returning `(reason, alt, alt_freq, ref_freq)`), its `DROP_REASONS`, and rsID lookup.
  - `_utils.py`: `cli_parser` (argparse with defaults shown and `-v`), `setup_logging`, `read_rsids`.
- **Tools form an implicit pipeline** connected by TSV files with a shared schema (`dbsnp.OUTPUT_COLUMNS`: `chrom, pos, rsid, ref, strand, alt, alt_freq, ref_freq`):
  1. `ld_fetch`: takes rsIDs and returns the rsIDs in LD with them, via the Ensembl REST API (1000 Genomes phase 3). Its output includes the lead rsIDs unless `--exclude_lead` is passed. Keep `--nthreads` ≤8 because of Ensembl rate limits.
  2. `lookup_dbsnp`: takes rsIDs and returns the schema above. With `--vcf` it reads an NCBI dbSNP VCF (UCSC chrom names), by `zgrep -wFf` or, with `--index`, an rsidx SQLite index (`rsid_to_coord` table) plus `tabix -R`; `rsidx search` itself is avoided (substring matching, regions on the command line). With `--dbsnp` (legacy) it greps `snp151.txt.gz`, because parsing the whole table in Python is too slow.
  3. `cleanup_snps`: drops SNPs whose FASTA window (read with `pyfastx`) has non-ACGT bases or runs off either end of the chromosome. The window is 0-based `seq[pos - w//2 : pos - w//2 + w]`, putting the SNP at offset `w//2` as in centered model inputs. pyfastx `fetch` takes 1-based inclusive coordinates.
  4. `match_allele_frequency`: samples a background set whose binned MAF distribution (`min(ref_freq, 1 - ref_freq)`, bins over [0, 0.5]) matches the target. `--match_on ref_freq` keeps the old binning by `ref_freq` over [0, 1]. The background comes from `preprocess_dbsnp_vcf` (dbSNP VCF: `pigz -dc | grep -F <source>: | awk` prefilter that also trims INFO to VC and the chosen FREQ entry, then `parse_dbsnp_vcf` in chunks) or, for snp151, `preprocess_snp151` (`pigz -dc | awk` prefilter, then `parse_snp151` in chunks). Targets and background should come from the same source and options; `test_matches_lookup_dbsnp_vcf` checks that preprocessing and `lookup_dbsnp --vcf` agree.
- **snp151 semantics** (`snp151.parse_snp151`): the table has no header, so columns are addressed by position. `pos` is UCSC's 0-based `chromStart`. Alleles and frequencies are listed on the reported strand, so `-` strand alleles are complemented; if `refNCBI` then matches neither allele, the opposite orientation is tried (some records list frequency alleles on the wrong strand). The two most frequent alleles are used, and `alt` is the one that is not `refNCBI`. Rows are kept only if they are on an autosome, have `class == single`, no `RefAlleleMismatch`, and those two frequencies sum to 1 (within `BIALLELIC_TOLERANCE`, 1e-4). Only the row's own alleles count; extra frequency values are ignored. `parse_snp151_with_reasons` records why each row is dropped (`DROP_REASONS`).
- **dbSNP VCF semantics** (`dbsnp_vcf.parse_dbsnp_vcf`): VCF alleles are on the + strand; frequencies come from one `INFO/FREQ` study (`freq_source`, default `1000Genomes`) in REF, ALT1, ALT2... order. Same rules as snp151 otherwise (two most frequent alleles summing to 1, REF one of them), except the tolerance defaults to 0.001 (`biallelic_tolerance`) instead of 1e-4, because b156/b157's 1000Genomes (30x) reports many rare third alleles. `pos` is converted to 0-based (POS - 1) to match snp151 output.
- Pandas pitfall: pandas aligns Series by index when building frames, which once silently mismatched frequencies to rows. `build_output` therefore builds the table from plain arrays and resets the index (see `test_frequencies_align_after_filtering`, `test_build_output_keeps_rows_aligned`).
- `match_allele_frequency` raises an error instead of silently returning fewer SNPs when a target can't be binned or a bin has too few background SNPs. It seeds a `np.random.RandomState`, which reproduces samples from the older global-`np.random.seed` version for the same `--random_seed` when run with `match_on="ref_freq"`. Keep this property (`test_seed_matches_legacy_global_seeding`).
- Tests build synthetic snp151 rows with the `make_row`/`write_snp151` fixtures in `tests/conftest.py` (and VCF rows, bgzipped/tabix-indexed VCFs and rsidx indexes with `make_vcf_row`/`write_vcf`/`write_rsidx`), and replace `ld_fetch._session` with a fake for `ld_fetch`. No network or real dbSNP file is needed, but `zgrep`, `gzip` and `awk` must be on PATH; tests using `write_vcf` are skipped without `tabix`/`bgzip` (CI installs them).
