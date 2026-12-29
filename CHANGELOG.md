# Changelog

All notable changes to Warptile are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.5.0] - 2026-12-29

### Added

- **Workspace modularization**: Extracted `warptile-analytics` as a dedicated
  crate from `warptile-catalog` and enforced the `< 650`-line file size budget
  across the 10-crate workspace.
- **Pure-Rust Roaring & WSYL compression (#6, #22)**: Replaced the `croaring`
  C/FFI dependency with a pure-Rust `RoaringBitmap` implementation (`#![forbid(unsafe_code)]`),
  added production `WSYL` haplotype encoding inside `.wtl` super-tiles, and
  added $O(U)$ `WSYL` Mailman matrix multiplication with persistent `WHPG`
  haplotype graphs.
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

- **Licensing**: Standardized repository license metadata to the **MIT License**.
- **Ingest & selection performance (#69, #74)**:
  - Added streaming columnar `PGEN` and `BGEN` ingestion, lossless capsule size
    reduction (`min_witness_ad` wiring, SWAR/BGZF/inline-UID optimizations), and
    `locus-bcf` fast-path improvements.
  - Accumulated `OpenCalls` across contigs during selection to eliminate
    per-chromosome capsule re-reads (`#74`).
- **CI/CD modernization**: Streamlined build, test, and supply-chain CI
  workflows for faster workspace feedback and MSRV verification.

### Fixed

- **Clinical WES & analytics fixes (#67–#73)**:
  - `#67`: Skipped unnecessary callset opens on locus-only `sex-check`,
    supported strong haploid non-PAR chrX male classification without depth/Y,
    hoisted `SubjectIndex` with bounded LRU `CoxRefitCache` in `SPACox`, and
    streamed dense kinship with lazy `Clan` Cholesky deferral.
  - `#68`: Fixed `CSQ` trailing-comma splitting, preserved VCF `Number=`
    metadata, allowed sites-only numeric annotation VCFs, exposed `VCF_QUAL` /
    `VCF_FILTER`, and hardened incremental VEP (`.vep_seen` tracking and
    disabled `.vep_cache` on shared stores).
  - `#69`: Fixed `locus-bcf` fast-path decoding, `MissingQuality`
    canonicalization on `LocusGt`, and header/format fidelity edge cases.
  - `#70`: Added variant-only store detection/warnings (including `stats`/`sql`)
    and explicit opt-in `AssumeHomRef` (genome-wide or target-BED) across
    `gene-test`, `sex-check`, and `relatedness`.
  - `#71`: Fixed `gene-test` phased haplotype loading, exact recessive
    missingness, biallelic carrier counts, pre-collapse STAAR-O weighting,
    noncoding `--mask-bed` fallback, and SPA Firth escalation guard.
  - `#72`: Hardened merged-0 WES `relatedness` (canonical autosomes default,
    `--all-contigs`, `--where`/`--bed`/`--alleles`) and `sex-check` (`Y_ALT`,
    quantile thresholds, common-site `X_F`, grey-zone `het_ratio`).
  - `#73`: Hardened run-record path redaction (export index/state/backup and
    summary/loadings paths) and resolved cross-crate audit findings.

## [0.4.0] - 2026-12-29

### Added

- **Multi-cloud storage, encryption, and RBAC (#30)**: `StoreUri` support for
  S3/MinIO/R2/ADLS/HTTP, NVMe `DiskCache`, 2-RTT hoisted `GetRange`, GA4GH
  Crypt4GH (`.c4gh`), KMS-wrapped per-stripe keyrings, DUO RBAC, and
  crash-/race-safe shard staging.
- **GA4GH Beacon v2 server**: Stateless `warptile serve --beacon-v2` with
  RefSeq GRCh38 VRS 2.0 digests, DUO bearer authentication, k-anonymity
  suppression, and sub-millisecond p95 latency.
- **Billion-scale V9 catalog (#29)**: 2-level manifest directory (`WMDR\x01`),
  lazy 0-L1-GET open, unified in-catalog `WALP`/`WCSP` metadata with encrypted
  GDPR shred, and LSM delta-summaries (`WSMD\x01`).
- **Indexing & remote slicing (#34)**: Native Tabix (`.tbi`) and CSI (`.csi`,
  `> 512 Mb`) export indexing, bounded-RAM remote HTTP/`gs://` Range slicing,
  and Tan et al. (2015) FASTA indel normalization.
- **Somatic oncology engine (#35)**: Matched tumor-normal and ctDNA workflows
  with `WPON\x01` Panel of Normals, OxoG/FFPE orientation bias, TMB, BAF/log2R
  CBS CNA/LOH, and COSMIC v3.4 GRCh38 SBS96 NNLS.
- **Pangenome graphs (#6, #33)**: HPRC GFA v1.1 W/P-line snarl decomposition,
  `WGBZ\x01` binary graphs, dark-gene SV-QTL, and `PhasedHaplotypeGraph`.
- **Cluster hardening & release CI (#42, #51)**: Cluster filesystem lock
  validation (CephFS/Lustre/BeeGFS/NFSv4), 2-node SLURM lock stress harness,
  incremental VEP per-gene refresh, and release-mode CI verification.

## [0.3.0] - 2026-12-29

### Added

- **Zero-FFI SIMD & WSYL prototype (#21, #22)**: Zero-copy `RoaringStripeView`,
  `InlineRareList`/`RareSiteBacking`, Harley-Seal 15:4 CSA, `NibbleLut`,
  `BitSlicedProjection`, and WSYL 64-site haplotype prototype.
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
  sub-200ms `warptile diagnose` (Phenopacket/HPO DAG Resnik, `.wtl.ann` +
  `.wann`, trans phase-set verification), ROH `F_ROH`/LD, pedigree calibration,
  and GRCh37 exome/array + LOO hierarchical ancestry.
- **Biobank-scale multi-wave ingest (#60–#65)**: Shared 2 MiB FASTA cache,
  $O(W)$ encrypted `TMPDIR` wave tile-part spool, single-pass
  compress-then-encrypt `HeldCapsules` spill, on-the-fly SHA-256, `SiteIndex`
  preservation, two-tier `CountedTiles` handover, and `LocusGt` `gq` parity.

## [0.2.0] - 2026-12-28

### Added

- **Cluster filesystem safety & MVCC (#38, #39, #51, #52)**: Lock-free
  read-only keyring, atomic `O_CREAT|O_EXCL` write lease with monotonic TTL and
  heartbeat, network-FS deferred GC detection, NFSv4 negative-dentry fix, MVCC
  `pending_sites` digest binding, GDPR header scrub, and encrypted
  coverage/dosages on `gs://`.
- **gVCF coalescing & parallel `--input-list` cohort ingest (#56, #57, #59)**:
  Touching same-band `<NON_REF>`/`Band0Uncallable` reference block coalescing,
  native streaming `--input-list` (VCF/gVCF/BCF) with 64-FD parallel header
  checks, adaptive waves, fused parallel k-way sweep, 64-capsule `.blob` packs,
  and lossless clinical `FILTER`/`INFO`/`0/0` + `--reference` parity.
- **Multithreading & RSS scaling**: Householder + implicit QL PCA eigensolver,
  contig-/chunk-parallel LD pruning, intra-window GWAS parallelism, parallel
  5-fold LOCO ridge, wave-parallel dual-axis ingest, and pipelined PGEN/BCF
  export.

### Fixed

- **Clinical & statistical correctness (#20, #53, #54, #55, #58)**: Shared
  `SiteInfo`/`SharedTags` encoding for clinical-dual import, float-declared
  `FORMAT` coercion in BCF export, multi-allelic `PL >= 362` overflow, PGEN
  tail-bit guard, symbolic/breakend `ALT` parsing, LOCO quantitative trait
  `cohort.scales` restoration, multiallelic ROH het-preservation, gene-test `*`
  and `Beta(<1)` `NaN`, SBAT collinear exclusion, cgroup page-cache accounting,
  and all-`./.` `CombineGVCFs` guard with `--allow-empty-genotypes`.

[Unreleased]: https://github.com/berntpopp/warptile/compare/v0.5.0...HEAD
[0.5.0]: https://github.com/berntpopp/warptile/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/berntpopp/warptile/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/berntpopp/warptile/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/berntpopp/warptile/releases/tag/v0.2.0
