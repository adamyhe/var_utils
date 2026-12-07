# var_utils

A collection of small command line tools for handling genetic variants.

## Installation

```bash
pip install variant-utils                                     # latest release, from PyPI
pip install git+https://github.com/adamyhe/var_utils.git      # development version
```

The package installs as `variant-utils` but is imported as `var_utils`; the command names below are unchanged.

## ld_fetch

This tool uses the Ensembl REST API to fetch variants in LD with a provided
list of variants based on 1K Genomes populations. It can launch multiple API calls at once to reduce runtime. NOTE: you should probably use a relatively small number still (e.g., <=8) to avoid getting in trouble with Ensembl sysadmins.

```bash
ld_fetch -h
ld_fetch --input rsids.txt --output rsids_ld.txt [--failed failed.txt --pop CEU --threshold 0.8 --metric d_prime/r2 --wsize 200 --nthreads 1 --haplotype haplotypes.json --exclude_lead --verbose]
```

The output includes the input (lead) rsIDs as well as the variants in LD with them; pass `--exclude_lead` to list only the LD variants (the behavior before v0.3.0). rsIDs that Ensembl doesn't recognize are skipped with a warning.

## lookup_dbsnp

This tool looks up coordinates, alleles, and allele frequency data from the UCSC dbSNP tables (e.g., https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz) for a given list of rsIDs.

```bash
lookup_dbsnp -h
lookup_dbsnp --input rsids.txt --dbsnp snp151.txt.gz --output snp_data.tsv.gz [--dropped dropped.tsv --tmp tmp_dir/ --verbose]
```

Only biallelic SNPs on autosomes are reported, using the same filters as `preprocess_snp151`. The number of input rsIDs that were not reported, and why, is printed as a warning; `--dropped` writes each one with its reason (`not_snv`, `not_autosomal`, `ref_allele_mismatch`, `no_frequencies`, `not_biallelic`, `ref_not_in_alleles`, `not_in_dbsnp`). rsIDs that are `not_in_dbsnp` are often older IDs that were merged into another rsID. Requires `zgrep` on your PATH.

## cleanup_snps

This tool cleans up a tsv containing variants of interest (excludes all variants that contain non-ACGT characters nearby and will cause edge run-over).

```bash
cleanup_snps -h
cleanup_snps --input snps.tsv --fasta genome.fna --output snps_ACGT.tsv [--in_window 2114 --allowed_chars ACGT --verbose]
```

## match_allele_frequency

This tool samples a background variant set to match the allele frequency distribution of a target set of variants. Specifically, it bins the variants by minor allele frequency, `min(ref_freq, 1 - ref_freq)`, then randomly samples matching counts of background variants. Pass `--match_on ref_freq` to bin by reference allele frequency instead (the behavior before v0.3.0).

```bash
match_allele_frequency -h
match_allele_frequency --df_target target_snps.tsv --df_background background_snps.tsv --output matched_snps.tsv [--frequency_bin_size 0.01 --match_on maf --ratio 1 --random_seed 47 --verbose]
```

## preprocess_snp151

This tool converts a full UCSC dbSNP table into a genome-wide table of biallelic autosomal SNPs with allele frequencies (same columns as `lookup_dbsnp` output), for use as the background set in `match_allele_frequency`. Requires `gzip` and `awk` on your PATH.

```bash
preprocess_snp151 -h
preprocess_snp151 --dbsnp snp151.txt.gz --output snp151.wfreqs.biallelic.tsv.gz [--verbose]
```

## Development

```bash
pip install -e '.[dev]'
pytest                      # run tests
ruff check . && ruff format .   # lint and format
```

### Releasing

1. Bump `version` in `pyproject.toml` and add a section to `CHANGELOG.md`.
2. Optionally, run the **Publish** workflow by hand from the Actions tab to upload to [TestPyPI](https://test.pypi.org/project/variant-utils/) and check the result.
3. Publish a GitHub release with tag `vX.Y.Z` matching the version. The **Publish** workflow runs CI, builds and checks the package, and uploads it to PyPI.
