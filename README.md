# Warptile

[![CI](https://github.com/berntpopp/warptile/actions/workflows/ci.yml/badge.svg)](https://github.com/berntpopp/warptile/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![MSRV 1.95](https://img.shields.io/badge/MSRV-1.95-orange.svg)](docs/getting-started.md#build-from-source)
[![Release](https://img.shields.io/github/v/release/berntpopp/warptile)](https://github.com/berntpopp/warptile/releases)

**Warptile** (`warptile`) is an open-standards, pure-Rust (`#![forbid(unsafe_code)]`) storage,
query, and analytics engine for genomic variant (`VCFv4.2`–`v4.5`, `GVCF`, `BCFv2.2`, `PGEN`,
`BGEN`) and pangenome (`rGFA`, `GAF`, VG `.gbz`, `PAF+FASTA`) cohorts—from clinical trios to
billion-sample biobanks.

## Quick start

Requires Rust `1.95+` (Edition 2024).

```bash
git clone https://github.com/berntpopp/warptile.git
cd warptile
cargo build --release
# Binary at target/release/warptile
```

End-to-end cohort workflow (encrypted by default with `0600` `warptile_meta/keyring.wkey`):

```bash
STORE=/tmp/warptile-demo

# 1. Initialize store and bulk-ingest normalized VCF/gVCF/BCF cohorts
warptile init --store "$STORE" --profile biobank-dual
warptile ingest --store "$STORE" --input cohort.vcf.gz --reference GRCh38.fa.gz --bulk-load

# 2. Annotate alleles via VEP / vep-rs without rewriting genotypes
warptile annotate --store "$STORE" --vep vep --fields gnomADe_AF,CADD_PHRED -- --cache --offline

# 3. Run filtered variant counts and single-pass cohort QC
warptile stats --store "$STORE" --by-contig --by-consequence --format tsv
warptile qc --store "$STORE" --out qc.tsv

# 4. Run biobank association tests (REGENIE Step-1 LOCO + SPA/Firth) and gene-level tests
warptile gwas --store "$STORE" --phenotypes traits.tsv --covariates cov.tsv --case-control --loco --spa --out gwas.tsv
warptile gene-test --store "$STORE" --phenotypes traits.tsv --covariates cov.tsv --case-control \
  --mask lof=HC --control-mask syn=synonymous_variant --out genes.tsv

# 5. Query directly with Apache DataFusion SQL (window & consequence-bitmap pushdown)
warptile sql --store "$STORE" \
  "SELECT contig, pos_1based, ref, alt, ac, an_non_star, af FROM variants WHERE contig = 'chr1' LIMIT 20"
```

## Design Highlights

- **Pure safe Rust, zero FFI**: `#![forbid(unsafe_code)]` across all 10 workspace crates, pure-Rust
  Portable Roaring bitmaps with 15:4 Harley-Seal CSA SIMD (`fearless_simd`), and release-mode
  `overflow-checks = true` so allele counts never silently wrap.
- **Zero vendor lock-in**: Every binary wire format and statistical method is documented in an open
  specification under [`docs/spec/`](docs/README.md#open-binary-specifications), with lossless
  round-trip export to `VCF`, `BCF`, `PGEN`, `VCZ`, `Parquet`, `Arrow`, and GA4GH `VRS 2.0`.
- **Encrypted by default**: Per-subject `WARPENC1` `ChaCha20-Poly1305` AEAD envelopes (`0600`
  local keyring or KMS-wrapped `WKEYENC1` per-stripe keyrings) with irreversible GDPR
  `--shred-subject` crypto-shredding.
- **Reference-checked parity**: Differential tests verify `gwas` against `plink2 --glm`,
  `relatedness` against `plink2 --make-king-table`, `gene-test` against `SKAT`, `export --format
  vrs` against `ga4gh.vrs`, and `gs://` multi-machine stores under fault injection.

## Capabilities

| Area | Highlights (v0.5.0) |
| --- | --- |
| **Three-Axis MVCC Storage** | Immutable `.warp`/`.blob` capsules (Axis 1), locus-major `65,536`-subject `.wtl` Super-Tiles (Axis 2), and complement-polarity 4-band BSI `AN` / spanning-deletion `*` cascade (Axis 3); four profiles (`clinical-dual`, `biobank-dual`, `locus-bcf`, `locus-gt`). |
| **Zero-FFI Compression & V9 Catalog** | Pure-Rust Portable Roaring bitmaps (`RoaringStripeView`, 15:4 Harley-Seal CSA SIMD), `WSYL` 64-site haplotype syllable dictionary with $O(W + U)$ Mailman matmul, columnar `RareMiniBlock` v2 (`~2.78 B/singleton`), and V9 `WMDR`/`WALP`/`WCSP` lazy million-sample catalog (`migrate --to-v9`). |
| **Open Ingest & Export** | Streaming `VCF`/`GVCF`/`BCF` (`--input-list`, `--bulk-load`), streaming `PGEN` & `BGEN v1.2`, `PAF+FASTA` *de novo* assemblies, `rGFA`/`GAF`/VG `.gbz`; export to `vcf`, `bcf`, `pgen`, `vcz`, `parquet`, `arrow-ipc`, `arrow-json`, and GA4GH `vrs` 2.0. |
| **Annotation & Filtering** | VEP / [vep-rs](https://github.com/natera-open-source/vep-rs) (`--vep`), SnpEff, TSV/Parquet, `--transcripts-with CANONICAL`, additive `--merge`, and in-place `--gene-table`; unified `--where` filter language, `--include-bed`/`--exclude-bed`, and opt-in `--assume-hom-ref`. |
| **Summaries, QC & SQL** | Filtered `warptile stats`, single-pass `warptile qc` (call rate, Ti/Tv, Het/Hom, `F_ROH`, sex-check, KING kinship, OADP ancestry, trio Mendelian), and read-only Apache `DataFusion` `warptile sql`. |
| **Biobank & Clinical Analytics** | `gwas` (linear, logistic/Firth/`--spa`, `--related`, `--loco` + `--save-loco`/`--load-loco`, `--condition`, `SPACox` `--survival-time`, GxE `--interaction`), `gene-test` (Burden, SKAT, SKAT-O, ACAT-V, SBAT, STAAR-O, `--collapse-copies`, `--control-mask`, `--gene-priors` wBH), `meta-gene`, `prs`, `pca` + OADP, `ld` + `--export-matrix`/`--clump`, `relatedness`, `sex-check`, `roh`, `upd`, `compound-het`, `de-novo`, `heteroplasmy`, `diagnose`, `tr`, `meth`, `somatic`/`pon`. |
| **Security, Cloud & Standards** | Default `WARPENC1` `ChaCha20-Poly1305` envelope encryption, `Crypt4GH`-compatible hooks, KMS-wrapped per-stripe keyrings (`WKEYENC1`), irreversible GDPR `--shred-subject`, multi-machine `gs://` CAS stores, stateless GA4GH Beacon v2 (`serve --beacon-v2` + DUO RBAC), `GWAS-SSF`, and `RO-Crate` (`--run-record`). |

## Documentation

| Guide | Contents |
| --- | --- |
| [Documentation Hub](docs/README.md) | Complete index of guides, operations docs, and all 32 open binary specifications (`docs/spec/`). |
| [Getting Started & Ingestion](docs/getting-started.md) | Build, storage profiles, `VCF`/`GVCF`/`BCF`/`PGEN`/`BGEN`/`PAF`/`rGFA`/`.gbz` ingest, versioning, encryption, `gs://` shared state, and V9 migration. |
| [CLI, Filtering & Operations](docs/cli-guide.md) | Subcommand map, `--where` filters, `stats`, `qc`, `sql`, `annotate`, `samples`/`coverage`/`regions`, `export`, GDPR erasure, compaction, and Beacon v2. |
| [Biobank & Clinical Analytics](docs/analytics-guide.md) | `gwas`, `gene-test`, `meta-gene`, `prs`, `relatedness`, `pca` + OADP, `ld`, `ancestry`, `sex-check`, `roh`, trios, `diagnose`, `somatic`, `tr`, and `meth`. |
| [Architecture & Workspace](docs/architecture.md) | Three-Axis MVCC design, 10-crate workspace map, pure-Rust Roaring + `WSYL`, V9 `WMDR`/`WALP`/`WCSP`, and verification contract. |
| [Gene Tests & Standards](docs/gene-tests-and-standards.md) | Deep dive on `gene-test` mask calibration, `GWAS-SSF`, GA4GH `VRS 2.0`, and `RO-Crate` run records. |
| [Cluster Filesystems & SLURM](docs/CLUSTER_FILESYSTEMS.md) | Lustre/NFSv4/BeeGFS/CephFS/GPFS mount verification, coherent locking, and SLURM deployment. |
| [Benchmarks & Cloud (`gs://`)](docs/benchmarks-and-gcs.md) | Criterion benchmark suites, Spot VM validation, and `make gcs-check` fault-injection parity tests. |

## Community & Contributing

- **Contributing & Development**: See [CONTRIBUTING.md](CONTRIBUTING.md) and the verification targets (`make quality`, `make ci-check`) in [docs/architecture.md](docs/architecture.md#verification-contract).
- **Code of Conduct**: All participation follows [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).
- **Security**: Report vulnerabilities privately per [SECURITY.md](SECURITY.md) rather than opening a public issue.
- **Release History**: See [CHANGELOG.md](CHANGELOG.md).
- **Citation**: Machine-readable citation metadata is provided in [CITATION.cff](CITATION.cff).

## License & Research Use

Licensed under the [MIT License](LICENSE).

Warptile is intended for research and bioinformatic data-management use. It has not been cleared
or approved by any regulatory authority as a clinical diagnostic device; users are responsible for
validating any downstream clinical or diagnostic workflow.
