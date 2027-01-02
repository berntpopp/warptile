# Warptile

[![CI](https://github.com/berntpopp/warptile/actions/workflows/ci.yml/badge.svg)](https://github.com/berntpopp/warptile/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![MSRV 1.95](https://img.shields.io/badge/MSRV-1.95-orange.svg)](docs/getting-started.md#build-from-source)
[![Version v0.7.0](https://img.shields.io/badge/version-v0.7.0-informational)](https://github.com/berntpopp/warptile/releases/tag/v0.7.0)
![Research use only](https://img.shields.io/badge/use-research%20only-lightgrey.svg)

Warptile stores genotypes from VCF, gVCF, BCF, PGEN, BGEN, and pangenome files in a compact cohort
store that can be updated one sample at a time. It filters, counts, annotates, and exports variants,
and runs association, family, and quality-control analyses directly on the store.

## Quick start

Warptile is written in pure safe Rust and requires Rust 1.95 or later to build.

```bash
git clone https://github.com/berntpopp/warptile.git
cd warptile
cargo install --path crates/warptile-cli
```

```bash
STORE=/tmp/warptile-demo

# Create a store and import a cohort
warptile init --store "$STORE" --profile biobank-dual
warptile ingest --store "$STORE" --input cohort.vcf.gz --reference GRCh38.fa.gz --bulk-load

# Annotate alleles with Ensembl VEP
warptile annotate --store "$STORE" --vep vep --fields gnomADe_AF -- --cache --offline --af_gnomade

# Count variants and run sample QC
warptile stats --store "$STORE" --by-contig --by-consequence --format tsv
warptile qc --store "$STORE" --out qc.tsv

# Run single-variant and gene-based association tests
warptile gwas --store "$STORE" --phenotypes traits.tsv --covariates cov.tsv \
  --case-control --loco --spa --out gwas.tsv
warptile gene-test --store "$STORE" --phenotypes traits.tsv --covariates cov.tsv --case-control \
  --mask lof=HIGH --control-mask syn=synonymous_variant --out genes.tsv

# Query variants with read-only SQL
warptile sql --store "$STORE" \
  "SELECT contig, pos_1based, ref, alt, ac, an_non_star, af FROM variants WHERE contig = 'chr1' LIMIT 20"
```

## Benchmarks

Measured on the public 1000 Genomes 30× GRCh38 `chr22` phased panel (`N = 3,202` samples,
`1,066,557` records, `425.1 MiB` `.vcf.gz`) using a **Warptile build just before v0.7.0** (2027-01-01), `bcftools 1.21`, and
`PLINK v2.0.0-a.7.13` with 16 threads on an x86-64 Linux compute node (Intel Xeon E5-2667 v4). Each time is the median
of three runs; the tools of a row ran on the same node in turn. Full tables, dataset SHA-256, and runnable commands are in the [benchmark report](docs/benchmarks/current-release.md).

| Task | **Warptile** (`locus-bcf`) | Comparator | Notes |
| --- | ---: | ---: | --- |
| **Disk footprint** | **100.3 MiB** | 323.1 MiB (`.bcf`) · 205.6 MiB (`pgen vzs`) | The other files also hold `INFO`, which a bulk import drops. Without it: `.bcf` 173.8 MiB, `pgen vzs` 134.1 MiB. `biobank-dual` with encrypted per-sample capsules is 1.08 GiB |
| **Cohort import** | **11.1 s** (1.21 GiB) | 78.4 s (`bcftools`) · 13.1 s (1.79 GiB, `plink2 vzs`) | **7.1× faster** than `bcftools view -Ob` + `index`; `biobank-dual` takes 1m48s |
| **Variant / allele stats** | 0.60 s (194 MiB) | 3.91 s (`bcftools` `.bcf`) · **0.42 s** (132 MiB, `plink2 --freq`) | Warptile reads summaries made at import, the others read all genotypes |
| **PCA with LD pruning (10 PCs, MAF >= 0.01)** | **5.6 s** (233 MiB) | 7.1 s (225 MiB, `plink2 --indep-pairwise` + `--pca`) | PC1/PC2 `\|r\|` = 0.9992 / 0.9989 |
| **PCA without pruning** | **3.3 s** (528 MiB) | 19.5 s (**217 MiB**, `plink2 --pca`) | 5.9× faster with 2.4× the memory; PC1/PC2 `\|r\|` = 1.0000 / 0.9999 |
| **1-Mb region export to VCF** | 1.09 s (1.18 GiB) | **0.38 s** (107 MiB, `plink2`) · 1.89 s (20 MiB, `bcftools` `.bcf`) | `chr22:20000000-21000000` (29,874 variants, 3,202 samples); the allele summary alone takes 0.03 s |
| **GWAS (MAF >= 0.01)** | **0.75 s** (260 MiB) | 0.95 s (134 MiB, `plink2 --glm`) | 50 traits: 7.9 s, `plink2` 7.8 s. 241,935/241,935 alleles matched; `BETA` & `-log10(P)` `r = 1.000000` |
| **Sample QC** | 12.0 s (`--kinship false`) | **0.99 s** (`plink2 --missing --het`) | `warptile qc` also computes Ti/Tv, Het/Hom, sex check, and `F_ROH` |

## What it does

| Task | Commands |
| --- | --- |
| Import, replace, and version callsets | `ingest`, `replace`, `callsets`, `delete` |
| Annotate, filter, and count | `annotate`, `query`, `an`, `stats`, `sql` |
| Check sample quality, kinship, and ancestry | `qc`, `relatedness`, `sex-check`, `pca`, `ancestry` |
| Run association tests and polygenic scores | `gwas`, `gene-test`, `meta-gene`, `prs` |
| Analyze families and rare disease | `compound-het`, `de-novo`, `upd`, `roh`, `diagnose` |
| Export to VCF, BCF, PGEN, VCF Zarr, Parquet, Arrow, or VRS | `export` |

The [CLI guide](docs/cli-guide.md) lists every subcommand, including somatic analysis, tandem
repeats, methylation, pangenome graphs, and GA4GH Beacon v2 serving. Stores can live on local
storage, shared cluster filesystems, or Google Cloud Storage (`gs://`).

## Data protection

Per-sample capsules (`.warp`) and repeat or methylation tracks are encrypted by default, and
coverage, dosages, and `--share-names` metadata are encrypted when uploaded to `gs://`. Cohort
genotype tiles (`.wtl`), the local sample table, and local coverage and dosage files are not
encrypted, so restrict access to the whole store. See
[Encryption and cloud stores](docs/getting-started.md#encryption-and-cloud-stores).

## Documentation

- [Getting started](docs/getting-started.md): build, storage profiles, import, versioning, and encryption
- [CLI guide](docs/cli-guide.md): filtering, annotation, SQL, export, erasure, and Beacon v2
- [Analytics guide](docs/analytics-guide.md): association, population, family, somatic, repeat, and methylation analyses
- [Gene tests and standard formats](docs/gene-tests-and-standards.md): masks, GWAS-SSF, VRS 2.0, and RO-Crate
- [Cluster filesystems and SLURM](docs/CLUSTER_FILESYSTEMS.md)
- [Benchmark report](docs/benchmarks/current-release.md) and [Criterion / GCS tests](docs/benchmarks-and-gcs.md)
- [Architecture](docs/architecture.md) and [file format specifications](docs/README.md#open-specifications)

## Stores of older releases

Older stores remain readable, but some homozygous-reference calls without `GQ` or `DP` were saved as
uncalled. Re-import the source files into a new store if you need exact `AN`, `prs`, or `gwas`
results. Stores of version 0.6.2 and before can also hold wrong genotypes from files with `FORMAT/CN` and from
PGEN and BGEN files; see [Stores of older releases](docs/getting-started.md#stores-of-older-releases).

## Disclaimer

Warptile is research software. It is not a medical device and is not certified for clinical
diagnostic use. Its outputs must not be used for patient care without independent validation in an
accredited setting.

## Community, citation, and license

See [CONTRIBUTING.md](CONTRIBUTING.md), the [Code of Conduct](CODE_OF_CONDUCT.md), the
[security policy](SECURITY.md), and the [changelog](CHANGELOG.md). To cite Warptile, use
[CITATION.cff](CITATION.cff). Warptile is distributed under the [MIT License](LICENSE).
