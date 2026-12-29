# Changelog

All notable changes to Warptile are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.5.0] - 2026-12-29

### Added

- **Workspace modularization**: Extracted `warptile-analytics` as a dedicated
  crate from `warptile-catalog` and split oversized modules to keep every file
  within the 649-line budget.
- **Pure-Rust Roaring & WSYL compression (#6, #22)**: Replaced the `croaring`
  C/FFI dependency with a pure-Rust Roaring bitmap implementation
  (`#![forbid(unsafe_code)]`), added production `WSYL` haplotype encoding inside
  `.wtl` super-tiles, and added $O(U)$ `WSYL` Mailman matrix multiplication with
  persistent `WHPG` haplotype graphs.
- **Analytics, QC, and pangenome workflows**:
  - Filtered `warptile stats` and single-pass `warptile qc`.
  - Online Augmentation, Decomposition, and Procrustes (OADP) ancestry
    projection and sparse LD matrix computation.
  - Native VG `.gbz` graph support and `PAF` + `FASTA` assembly ingestion.
- **V9 lazy reads, REGENIE Step-1, and SQL (#41, #67)**:
  - Wired V9 lazy catalog reads (`WMDR\x01`) and `warptile migrate --to-v9`.
  - Added out-of-core REGENIE Step-1 with `WLOC` (`wloc-v1`) binary storage and
    parallel `meta-gene` execution.
  - Added DataFusion-powered read-only `warptile sql` querying (`warptile-sql`).
- **Gene-test priors & ergonomics (#75, #76)**:
  - Added gene-level annotation tables, additive score merge, weighted
    Benjamini-Hochberg (`wBH`) gene priors, and `--genes @FILE`.
  - Added `gene-test` `--collapse-copies`, `--control-mask`,
    `--include-bed`/`--exclude-bed`, and Blom `--rank-normalize` for skewed
    quantitative traits.
- **Reproducibility & community standards**:
  - Added `scripts/export_bundle.py` (`results-bundle/v1` exporter).
  - Standardized community, governance, citation, and GitHub issue/PR template
    files (`LICENSE`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `SECURITY.md`,
    `CITATION.cff`, `CHANGELOG.md`, `.github/`).

### Changed

- **Gene-test singleton collapsing default (#76)**: Changed the default
  `--collapse-copies` threshold for `warptile gene-test` (and `meta-gene`) from
  `10` to `1` (collapsing singletons only so bidirectional `MAC >= 2` signals
  are preserved in clinical WES cohorts; pass `--collapse-copies 10` for legacy
  biobank collapsing).
- **Licensing**: Standardized repository license metadata to the **MIT License**.
- **Ingest & selection performance (#69, #74)**:
  - Added streaming columnar `PGEN` and `BGEN` ingestion, lossless capsule size
    reduction (witness AD filtering, faster BGZF/text parsing, and inline allele
    IDs), and `locus-bcf` fast-path improvements.
  - Batched capsule reads across contigs during variant selection to avoid
    per-chromosome capsule re-reads (`#74`).
- **CI/CD & supply-chain updates**: Added a dedicated `test-analytics` CI split,
  faster workspace test execution (`cargo-nextest`), and updated `deny.toml`
  supply-chain policy rules.

### Fixed

- **Clinical WES & analytics fixes (#67–#73)**:
  - `#67`: Skipped unnecessary callset opens on locus-only `sex-check`,
    supported strong haploid non-PAR chrX male classification without depth/Y,
    reduced per-variant overhead and bounded refit caching in `SPACox`, and
    streamed dense kinship with lazy Cholesky deferral.
  - `#68`: Fixed `CSQ` trailing-comma splitting, preserved VCF `Number=`
    metadata, allowed sites-only numeric annotation VCFs, exposed `VCF_QUAL` /
    `VCF_FILTER`, and hardened incremental VEP (`.vep_seen` tracking and
    disabled `.vep_cache` on shared stores).
  - `#69`: Fixed `locus-bcf` fast-path decoding, missing-quality
    canonicalization on locus-only profiles, and header/format fidelity edge
    cases.
  - `#70`: Added variant-only store detection/warnings (including `stats`/`sql`)
    and explicit opt-in `--assume-hom-ref` (genome-wide or target-BED) across
    `gene-test`, `sex-check`, and `relatedness`.
  - `#71`: Fixed `gene-test` phased haplotype loading, exact recessive
    missingness, biallelic carrier counts, pre-collapse STAAR-O weighting,
    noncoding `--mask-bed` fallback, and SPA Firth escalation guard.
  - `#72`: Hardened merged-0 WES `relatedness` (canonical autosomes default,
    `--all-contigs`, `--where`/`--bed`/`--alleles`) and `sex-check` (`Y_ALT`,
    quantile thresholds, common-site `X_F`, grey-zone `het_ratio`).
  - `#73`: Fixed `gwas --survival-time` (SPACox) and `--interaction` (GxE)
    ignoring `--where` on empty windows (and added `--max-p` support), fixed
    `ld --clump` crashing on `.tsv.gz` inputs, and changed `gene-test --genes`
    to warn on missing symbols and fail only when zero requested genes exist.
- **Run-record path redaction**: Redacted export index/state/backup and
  summary/loadings paths in emitted run records.

## [0.4.0] - 2026-12-29

### Added

- **Multi-cloud storage, encryption, and RBAC (#30)**: Support for
  S3/MinIO/R2/ADLS/HTTP store URIs, local NVMe disk cache, 2-RTT hoisted range
  reads, GA4GH Crypt4GH (`.c4gh`), KMS-wrapped per-stripe keyrings, DUO RBAC,
  and crash-/race-safe shard staging.
- **GA4GH Beacon v2 server**: Stateless `warptile serve --beacon-v2` with
  RefSeq GRCh38 VRS 2.0 digests, DUO bearer authentication, and k-anonymity
  suppression.
- **Billion-scale V9 catalog (#29)**: 2-level manifest directory (`WMDR\x01`),
  lazy zero-shard-GET open, unified in-catalog metadata with encrypted GDPR
  shredding, and LSM delta-summaries (`WSMD\x01`).
- **Indexing & remote slicing (#34)**: Native Tabix (`.tbi`) and CSI (`.csi`,
  `> 512 Mb`) export indexing, bounded-RAM remote HTTP/`gs://` range slicing,
  and Tan et al. (2015) FASTA indel normalization.
- **Somatic oncology engine (#35)**: Matched tumor-normal and ctDNA workflows
  with `WPON\x01` Panel of Normals, OxoG/FFPE orientation bias, TMB, BAF/log2R
  CBS CNA/LOH, and COSMIC v3.4 GRCh38 SBS96 NNLS.
- **Pangenome graphs (#6, #33)**: HPRC GFA v1.1 W/P-line snarl decomposition,
  `WGBZ\x01` binary graphs, dark-gene SV-QTL, and phased haplotype graph support.
- **Cluster hardening & release CI (#42, #51)**: Cluster filesystem lock
  validation (CephFS/Lustre/BeeGFS/NFSv4), 2-node SLURM lock stress harness,
  incremental VEP per-gene refresh, and release-mode CI verification.

## [0.3.0] - 2026-12-29

### Added

- **Zero-FFI SIMD & WSYL prototype (#21, #22)**: Zero-copy Roaring stripe views,
  compact inline rare-variant postings, SIMD bitplane population counts,
  bit-sliced projections, and the WSYL 64-site haplotype prototype.
- **Statistical genetics & federated meta-analysis (#26, #27, #48)**:
  Close-path logistic CGF SPA, Woodbury downdate, sparse GRM PCG + SLQ + BKS
  Hutchinson, genotypic 2-df, GxE HC3, `SPACox`, `STAAR-O` + BED masks,
  mixed/related gene-test calibration, and federated `gene-test --export-summary`
  + `meta-gene`.
- **Ecosystem I/O & Python bindings (#24, #31, #40)**: Streaming Parquet and
  Arrow IPC export, `#![forbid(unsafe_code)]` `warptile-py` PyO3
  `__arrow_c_stream__` bindings, BGEN v1.2 zlib and PLINK 2 PGEN ingestion,
  per-chromosome/stdin/`--region` ingest, and dosage-orphan guard.
- **Clinical long-read & diagnostics (#33, #43, #45, #46)**: Per-motif
  TRGT/EH/GangSTR `.wtr`, `(contig, subject)` sharded `WTCE` `.wmeth`,
  `warptile diagnose` (Phenopacket/HPO DAG Resnik, `.wtl.ann` + `.wann`,
  trans phase-set verification), ROH `F_ROH`/LD, pedigree calibration, and
  GRCh37 exome/array + LOO hierarchical ancestry.
- **Biobank-scale multi-wave ingest (#60–#65)**: Shared 2 MiB FASTA cache,
  encrypted `TMPDIR` wave tile-part spooling, single-pass compress-then-encrypt
  capsule spill, on-the-fly SHA-256 verification, site-index preservation,
  two-tier tile handover, and locus-only `GQ` parity.

## [0.2.0] - 2026-12-28

### Added

- **Cluster filesystem safety & MVCC (#38, #39, #51, #52)**: Lock-free
  read-only keyring, atomic `O_CREAT|O_EXCL` write lease with monotonic TTL and
  heartbeat, network-FS deferred GC detection, NFSv4 negative-dentry fix, MVCC
  pending-sites digest binding, GDPR header scrubbing, and encrypted
  coverage/dosages on `gs://`.
- **gVCF coalescing & parallel `--input-list` cohort ingest (#56, #57, #59)**:
  Adjacent same-band `<NON_REF>`/uncallable reference-block coalescing, native
  streaming `--input-list` (VCF/gVCF/BCF) with 64-FD parallel header checks,
  adaptive waves, fused parallel k-way sweep, 64-capsule `.blob` packs, and
  lossless clinical `FILTER`/`INFO`/`0/0` + `--reference` parity.
- **Multithreading & RSS scaling**: Faster PCA eigensolver, contig-/chunk-parallel
  LD pruning, intra-window GWAS parallelism, parallel 5-fold LOCO ridge,
  wave-parallel dual-axis ingest, and pipelined PGEN/BCF export.

### Fixed

- **Clinical & statistical correctness (#20, #53, #54, #55, #58)**: Shared site
  metadata encoding for clinical-dual import, float-declared `FORMAT` coercion
  in BCF export, multi-allelic `PL >= 362` overflow, PGEN tail-bit guard,
  symbolic/breakend `ALT` parsing, LOCO quantitative-trait scale restoration,
  multiallelic ROH het-preservation, gene-test `*` and `Beta(<1)` `NaN`, SBAT
  collinear exclusion, cgroup page-cache accounting, and all-`./.`
  `CombineGVCFs` guard with `--allow-empty-genotypes`.

[Unreleased]: https://github.com/berntpopp/warptile/compare/v0.5.0...HEAD
[0.5.0]: https://github.com/berntpopp/warptile/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/berntpopp/warptile/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/berntpopp/warptile/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/berntpopp/warptile/releases/tag/v0.2.0
