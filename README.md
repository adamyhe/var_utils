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

This tool looks up coordinates, alleles, and allele frequency data for a given list of rsIDs, from either an NCBI dbSNP VCF (e.g., b157: https://ftp.ncbi.nlm.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz) or, legacy, a UCSC dbSNP table (e.g., https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz).

```bash
lookup_dbsnp -h
# NCBI dbSNP VCF (UCSC chromosome names), optionally with an rsidx index
lookup_dbsnp --input rsids.txt --vcf dbsnp_UCSCchr.vcf.gz --output snp_data.tsv.gz [--index dbsnp.rsidx.db --freq_source 1000Genomes --biallelic_tolerance 0.001 --dropped dropped.tsv]
# UCSC snp151 table (legacy)
lookup_dbsnp --input rsids.txt --dbsnp snp151.txt.gz --output snp_data.tsv.gz [--dropped dropped.tsv --tmp tmp_dir/ --verbose]
```

Only biallelic SNPs on autosomes are reported, using the same filters as `preprocess_dbsnp_vcf` (VCF mode) or `preprocess_snp151` (snp151 mode). The number of input rsIDs that were not reported, and why, is printed as a warning; `--dropped` writes each one with its reason (`not_snv`, `not_autosomal`, `ref_allele_mismatch`, `no_frequencies`, `not_biallelic`, `ref_not_in_alleles`, `not_in_dbsnp`). rsIDs that are `not_in_dbsnp` are often older IDs that were merged into another rsID. `pos` is 0-based in both modes. Requires `zgrep` on your PATH.

**VCF mode.** NCBI's VCFs use RefSeq chromosome names (`NC_000001.11`); rename them to UCSC style first, with a map built from the NCBI assembly report (columns 7 and 10; the report has Windows line endings):

```bash
wget -qO- https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_report.txt \
    | tr -d '\r' | awk -F'\t' '!/^#/ && $7 != "na" && $10 != "na" {print $7 "\t" $10}' > RefSeq2UCSC.txt
gzip -dc GCF_000001405.40.gz \
    | awk -F'\t' -v OFS='\t' 'NR == FNR {map[$1] = $2; next} /^#/ {print; next} {if ($1 in map) $1 = map[$1]; print}' RefSeq2UCSC.txt - \
    | bgzip > dbsnp_UCSCchr.vcf.gz
tabix -p vcf dbsnp_UCSCchr.vcf.gz
```

Don't use `bcftools annotate --rename-chrs`: b157's header has no `##contig` lines, which bcftools requires, and bcftools blanks `INFO/RS` for rsIDs above 2^31 - 1.

Allele frequencies come from one study in the VCF's `INFO/FREQ` field, chosen with `--freq_source` (default `1000Genomes`, the closest to snp151; others include `GnomAD`, `TOPMED` and `dbGaP_PopFreq` (ALFA)). SNPs without frequencies from that study are reported as `no_frequencies`. VCF alleles are always on the + strand, so `strand` is `+`, and strand-ambiguous (A/T, C/G) SNPs can't get reversed frequencies the way they occasionally do in snp151.

In b156/b157, `1000Genomes` is the high-coverage release (3,202 samples), which reports many rare third alleles (e.g. 2/6404 = 0.0003). So VCF mode allows other alleles a total frequency of up to 0.001 (`--biallelic_tolerance`), instead of snp151 mode's 1e-4; with 1e-4, about 2% of SNPs that are biallelic in snp151 would be dropped as `not_biallelic`.

Without `--index`, the whole VCF (~30 GB) is scanned with `zgrep`. For repeated lookups, build an [rsidx](https://github.com/bioforensics/rsidx) index once (`rsidx index dbsnp_UCSCchr.vcf.gz dbsnp.rsidx.db`; available from bioconda) and pass it with `--index`. Records are then fetched with `tabix` (needs `tabix` on your PATH). rsidx stores one position per rsID, the first one in the VCF, which is the primary-assembly position for rsIDs that also map to alt contigs.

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

## preprocess_snp151 (legacy)

This tool converts a full UCSC dbSNP table into a genome-wide table of biallelic autosomal SNPs with allele frequencies (same columns as `lookup_dbsnp` output), for use as the background set in `match_allele_frequency`. Requires `gzip` (or `pigz`) and `awk` on your PATH.

```bash
preprocess_snp151 -h
preprocess_snp151 --dbsnp snp151.txt.gz --output snp151.wfreqs.biallelic.tsv.gz [--verbose]
```

## preprocess_dbsnp_vcf

The VCF counterpart of `preprocess_snp151`: converts a full NCBI dbSNP VCF (UCSC chromosome names) into a genome-wide table of biallelic autosomal SNPs, with frequencies from one `INFO/FREQ` study, using the same rules as `lookup_dbsnp --vcf`. Use the same `--freq_source` and `--biallelic_tolerance` for both, so targets and background are selected and annotated identically. A b156/b157 VCF takes roughly 30-40 minutes with the default `1000Genomes` source (longer for studies covering more variants, e.g. `dbGaP_PopFreq`). Requires `gzip` (or `pigz`), `grep` and `awk` on your PATH.

```bash
preprocess_dbsnp_vcf -h
preprocess_dbsnp_vcf --vcf dbsnp_UCSCchr.vcf.gz --output dbsnp_b157.1000Genomes.biallelic.tsv.gz [--freq_source 1000Genomes --biallelic_tolerance 0.001 --verbose]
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
