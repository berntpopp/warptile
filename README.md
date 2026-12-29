# Warptile

[![CI](https://github.com/berntpopp/warptile/actions/workflows/ci.yml/badge.svg)](https://github.com/berntpopp/warptile/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![MSRV 1.95](https://img.shields.io/badge/MSRV-1.95-orange.svg)](docs/getting-started.md#build-from-source)
[![Release](https://img.shields.io/github/v/release/berntpopp/warptile)](https://github.com/berntpopp/warptile/releases)

**Warptile** (`warptile`) is an open-standards Rust (`#![forbid(unsafe_code)]`) storage, query,
and analytics engine for genomic variant (`VCFv4.2`–`v4.5`, `GVCF`, `BCFv2.2`, `PGEN`, `BGEN`)
and pangenome (`rGFA`, `GAF`, VG `.gbz`, `PAF+FASTA`) cohorts—from clinical trios to
billion-sample biobanks.

## Quick start

Requires Rust `1.95+` (Edition 2024).

```bash
git clone https://github.com/berntpopp/warptile.git
cd warptile
cargo install --path crates/warptile-cli   # or cargo build --release (./target/release/warptile)
```

End-to-end cohort workflow (encrypted by default with `0600` `warptile_meta/keyring.wkey`):

```bash
STORE=/tmp/warptile-demo

# 1. Initialize store and bulk-ingest normalized VCF/gVCF/BCF cohorts
warptile init --store "$STORE" --profile biobank-dual
warptile ingest --store "$STORE" --input cohort.vcf.gz --reference GRCh38.fa.gz --bulk-load

# 2. Annotate alleles via VEP / vep-rs without rewriting genotypes
warptile annotate --store "$STORE" --vep vep --fields gnomADe_AF -- --cache --offline --af_gnomade

# 3. Run filtered variant counts and single-pass cohort QC
warptile stats --store "$STORE" --by-contig --by-consequence --format tsv
warptile qc --store "$STORE" --out qc.tsv

# 4. Run biobank association tests (REGENIE Step-1 LOCO + SPA/Firth) and gene-level tests
warptile gwas --store "$STORE" --phenotypes traits.tsv --covariates cov.tsv --case-control --loco --spa --out gwas.tsv
warptile gene-test --store "$STORE" --phenotypes traits.tsv --covariates cov.tsv --case-control \
  --mask lof=HIGH --control-mask syn=synonymous_variant --out genes.tsv

# 5. Query directly with Apache DataFusion SQL (window & consequence-bitmap pushdown)
warptile sql --store "$STORE" \
  "SELECT contig, pos_1based, ref, alt, ac, an_non_star, af FROM variants WHERE contig = 'chr1' LIMIT 20"
```

## Design Highlights

- **Memory-safe Rust & pure-Rust Roaring**: `#![forbid(unsafe_code)]` across all 10 workspace
  crates, pure-Rust Portable Roaring bitmaps (zero C/C++ `croaring` FFI) with 15:4 Harley-Seal CSA
  SIMD (`fearless_simd`), and release `overflow-checks = true` so counts never silently wrap.
- **Zero vendor lock-in**: Every binary wire format and statistical method is documented under
  [`docs/spec/`](docs/README.md#open-specifications), with lossless per-callset `VCF`/`BCF`
  round-trip (`clinical-dual`, without `--bulk-load`) plus cohort export to `VCF`, `BCF`, `VCZ`,
  `PGEN`, `Parquet`, `Arrow`, and GA4GH `VRS 2.0` identifiers.
- **Encrypted by default**: Per-subject `WARPENC1` `ChaCha20-Poly1305` AEAD envelopes (`0600`
  local keyring; `Crypt4GH` hooks and KMS-wrapped `WKEYENC1` per-stripe keyrings available via
  `warptile-capsule` library traits) with irreversible GDPR `--shred-subject` crypto-shredding.
- **Reference-checked parity**: Differential suites verify `gwas` against `plink2 --glm`,
  `relatedness` against `plink2 --make-king-table`, `gene-test` against `SKAT`, `export --format
  vrs` against `ga4gh.vrs`, and `gs://` multi-machine stores under fault injection.

## Capabilities

| Area | Highlights (v0.5.0) |
| --- | --- |
| **Storage & Catalog** | Three-Axis MVCC (`.warp`/`.blob` capsules + `65,536`-subject `.wtl` Super-Tiles + Complement-BSI `AN`/`*` cascade), 4 storage profiles (`clinical-dual`, `biobank-dual`, `locus-bcf`, `locus-gt`), V9 `WMDR`/`WALP`/`WCSP` lazy million-sample catalog (`migrate --to-v9`). |
| **Compression & Indexing** | Pure-Rust Portable Roaring (`RoaringStripeView`, 15:4 CSA SIMD), `WSYL` 64-site haplotype syllables with $O(W + U)$ Mailman matmul, columnar `RareMiniBlock` v2 (`~2.78 B/singleton`), L1d-resident `FSST`. |
| **Ingest & Export** | Streaming `VCF`/`GVCF`/`BCF` (`--input-list`, `--bulk-load`), streaming `PGEN` & `BGEN v1.2`, `PAF+FASTA`, `rGFA`/`GAF`/VG `.gbz`; export to `vcf`, `bcf`, `pgen`, `vcz`, `parquet`, `arrow-ipc`, `arrow-json`, `vrs`. |
| **Annotation, Filtering & SQL** | VEP / [vep-rs](https://github.com/natera-open-source/vep-rs) (`--vep`), SnpEff, `--transcripts-with CANONICAL`, `--merge`, `--gene-table`; unified `--where`, `--include-bed`/`--exclude-bed`, `--assume-hom-ref`; filtered `stats`, single-pass `qc`, read-only DataFusion `sql`. |
| **Biobank & Clinical Analytics** | `gwas` (linear, logistic/Firth/`--spa`, `--related`, `--loco` + `--save-loco`/`--load-loco`, `--condition`, `SPACox`, GxE), `gene-test` (Burden, SKAT, SKAT-O, ACAT-V, SBAT, STAAR-O, `--collapse-copies`, `--control-mask`, `--gene-priors` wBH), `meta-gene`, `prs`, `pca` + OADP, `ld` + `--export-matrix`/`--clump`, `relatedness`, `sex-check`, `roh`, `upd`, `compound-het`, `de-novo`, `heteroplasmy`, `diagnose`, `tr`, `meth`, `somatic`/`pon`. |
| **Cloud & Standards** | Multi-machine `gs://` CAS stores, cluster-aware Lustre/NFS/BeeGFS locking, stateless GA4GH Beacon v2 (`serve --beacon-v2` + DUO RBAC), `GWAS-SSF`, GA4GH `VRS 2.0`, and `RO-Crate` (`--run-record`). |

## Documentation

- [Documentation Hub](docs/README.md) — complete index of guides, operations docs, and all 32 specifications (`docs/spec/`).
- [Getting Started & Ingestion](docs/getting-started.md) — build, storage profiles, ingest formats, callset versions, encryption, `gs://`, and V9 migration.
- [CLI, Filtering & Operations](docs/cli-guide.md) — subcommands, `--where`, `stats`, `qc`, `sql`, `annotate`, `samples`/`coverage`/`regions`, `export`, GDPR erasure, and Beacon v2.
- [Biobank & Clinical Analytics](docs/analytics-guide.md) — `gwas`, `gene-test`, `meta-gene`, `prs`, `relatedness`, `pca` + OADP, `ld`, `ancestry`, `sex-check`, `roh`, trios, `diagnose`, `somatic`, `tr`, and `meth`.
- [Architecture & Workspace](docs/architecture.md) — Three-Axis MVCC, 10-crate map, pure-Rust Roaring + `WSYL`, V9 catalog, and verification contract.
- [Gene Tests & Standard Formats](docs/gene-tests-and-standards.md) · [Cluster Filesystems & SLURM](docs/CLUSTER_FILESYSTEMS.md) · [Benchmarks & Cloud (`gs://`)](docs/benchmarks-and-gcs.md)

## Stores of older releases

Stores created before ingest rules were recorded remain readable (`ingest_rules_version: 0`), but
hom-ref calls lacking `GQ`/`DP` were stored as uncalled and legacy `GQ < 20` / spanning-deletion
policies apply. Re-ingest source files into a fresh store for exact `AN`, `prs`, and `gwas`; see
[Stores of Older Releases](docs/getting-started.md#stores-of-older-releases) for details.

## Community, Citation & License

- **Contributing**: [CONTRIBUTING.md](CONTRIBUTING.md) · **Code of Conduct**: [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) · **Security**: [SECURITY.md](SECURITY.md) · **Changelog**: [CHANGELOG.md](CHANGELOG.md) · **Citation**: [CITATION.cff](CITATION.cff)
- **License**: [MIT License](LICENSE).
- **Research Use**: Warptile is intended for research and bioinformatic data-management use; it is
  not cleared or approved as a clinical diagnostic device.
