# Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.6.0] - 2026-12-30

### Added

- Native `tralala` tandem-repeat ingest and `WTRG\x02` binary format (`docs/spec/wtr-v2.md`) with
  typed `REPCN`, `REPCI`, `AP`, `METH`/`AM`, `GQ`, call flags, `<VNTRMUT>` attachment via
  `VMUT_TRID`, per-chunk AEAD encryption, `O(1)` locus directory lookup, `WTRG\x01` read
  compatibility, batched `tr ingest --input-list`, and CI-aware `warptile tr trios`.
- Indexed per-person methylation format `WMTH\x02` (`docs/spec/wmeth-v2.md`) with `64 kb` block
  index, exact `(n, k)` SoA encoding (`<= 1.5 B/site`), per-block subject-key AEAD encryption,
  `WMTH\x01` read fallback, batched `meth ingest --input-list`, 11-column `bedMethyl` export
  (`meth query --format bedmethyl`), and `warptile meth assoc` (FWL OLS with HC3 robust SEs,
  `lambda_gc`, and `.wtl` CpG-SNP masking).
- Read-only `warptile sql` tables `repeats`, `methylation`, and `methylation_sites` with keyring
  wiring for encrypted stores, bounded predicate enforcement, and GDPR live-subject filtering.
- Multi-omic `warptile diagnose` unscored `findings` section: proband non-benign `.wtr` calls with
  cis `AM`/`METH`, GRCh38 germline ICR methylation checks (catching unphaseable isodisomy),
  cross-modality `second_hit` flagging, and full UPD segment coordinates in JSON.
- GA4GH `seqcol` RFC-8785 Level-1 reference metadata persisted on `--reference` ingest, surfaced in
  `warptile inspect` (alias `info`), and verified on `warptile serve --reference` with NCBI `chrY`
  PAR-masking warnings.
- GA4GH VRS 2.0 SV export: `--precise-symbolic` (`<DEL>` -> `ga4gh:VA.*`) and `--format vrs-jsonl`
  paired breakend `Adjacency` (`ga4gh:AJ.*`) with canonical inversion endpoint ordering.
- Tier 0 golden micro-fixtures (`< 4 KB`) and checksummed real-data Tier 1 streaming script
  (`scripts/gcp/run_tiers_a_to_d.sh`).

### Changed

- `warptile ingest` now rejects multi-sample `.gbz` graphs explicitly rather than collapsing all
  walks into a single subject with `AN = 0`.
- `warptile meth` removes `meth/` from eager `gs://` `SHARED_DIRS` syncing while accepting and
  skipping legacy v0.5.1 `HEAD` entries on read.

### Fixed

- `SV × SNV` compound-het and gene-test rules: `1/*` calls under spanning deletions are preserved
  as biallelic, `1/1` under het `<DEL>` reports cleanly as trans, `0/1` inside het `<DEL>` flags a
  contradiction, duplicate same-type SVs (`>= 80%` reciprocal overlap) deduplicate without merging
  trans pairs, `in_bed` uses `symbolic_span()`, `transcript_amplification` is classified as
  `Structural` rather than LoF, and `Change::of` handles symbolic alleles.
- `diagnose` evaluates structural variants under `VariantClass::StructuralVariant` precedence and
  reads both plaintext and encrypted `WTRG\x02` / `WMTH\x02` sidecars.
- `.wmeth` ingest rejects non-CpG contexts (`CHH`/`CHG`), collapses `-`-strand CpGs onto canonical
  `+` coordinates, separates `combined` from `unassigned` tracks, and writes a fail-closed
  `c0.wmeth` v2 sentinel before ingest so legacy binaries cannot silently skip GDPR erasure.
- Beacon v2 returns HTTP `400` for symbolic and structural `variantType` queries instead of false
  negative `exists: false`, while preserving linear `variantType=SNP` queries.
- `Makefile` passes `--no-tests=pass` to `cargo nextest run` and includes `tr_tralala_tests` and
  `meth_v2_tests` in `test-sql`.

## [0.5.1] - 2026-12-29

### Changed

- Pure-Rust Roaring bitmaps perform `and`, `or`, `andnot`, and `xor` in place with `(Bitmap, Array)`
  fast paths and `65_536`-aligned key-shift offsets; tile cover extraction coalesces sub-block
  ranges directly (#79).
- `gene-test` hoists Householder scratch buffers, reuses `share == 0.0` SKAT-O kernels when
  unscaled, shares identical mask member sets across masks/`--max-af`, parallelizes `(gene, trait)`
  scoring in deterministic order, and skips contig-wide phase decodes for empty subject sets (#79).
- `pca --alleles` filters the requested allele list before scanning the store; `qc --bed` and
  `stats` stream windows with length-aware 64 kb boundary admission, unified allele-span matching
  (including symbolic `<DEL>` and `relatedness --bed`), `O(log n)` window lookup, and chunked
  running `WindowAcc` folds (#81).
- `clinical-dual` read-depth filters (`dp`/`ad`/`ab`) decouple settled rows from open rows so
  already-decided alleles do not trigger redundant capsule flushes and decrypts (#80).
- CI rotates cache keys (`v2-*`, `cache-on-failure: false`), splits `warptile-sql` into a dedicated
  shard, builds lean CLI/parity shards (`--no-default-features --features mimalloc`), and adds a
  `warptile-py` wheel and PyArrow round-trip check; documented the lean build in
  `docs/getting-started.md` (#77, #78).

### Fixed

- `locus-gt` import normalizes missing quality fields consistently across both fast-path and
  fallback record parsers (including `dp`, `alt_depth`, witnesses, and no-call blocks), and catalog
  manifest loading retries cleanly on strictly newer snapshots (#77).
- `.bed.gz` inputs now work uniformly across `relatedness --bed`, `sex-check --bed`,
  `--assume-hom-ref-bed`, `gene-test --mask-bed`, and `--regions` (#78).
- `gene-test --prior-power 0` assigns uniform weights (`Q_WBH == Q_BH`), temporary spool files
  handle bare filenames and `-`/`/dev`/`/proc` outputs safely, and `--exclude-from-gene-p`
  validates mask names upfront when `--set-list`/`--mask-def` are absent (#78).
- `homref_issue70_tests` gates its `warptile sql` assertion behind `#[cfg(feature = "sql")]`.

## [0.5.0] - 2026-12-29

### Added

- `warptile stats` for filtered variant counts and `warptile qc` for sample, site, and trio QC (#28).
- `warptile sql` for read-only Apache DataFusion SQL queries (#31).
- `warptile migrate --to-v9`, which lets commands load only the catalog parts they need, and
  `--rollback-to-flat` to undo it (#29).
- REGENIE step 1 with bounded memory (`--loco-memory`) and reusable predictions
  (`--save-loco`, `--load-loco`) (#25).
- PCA projection with shrinkage correction (`pca --project --oadp`) and sparse LD matrix export
  (`ld --export-matrix`) (#28).
- `relatedness` and `pca` accept `--where`; `relatedness` also accepts `--bed` and `--alleles` (#72).
- `--max-p` works with `gwas --survival-time` and `--interaction` (#73).
- Import of VG `.gbz` graphs and of assemblies as `PAF` and `FASTA` (#33).
- `annotate --gene-table` and `annotate --merge`, plus `gene-test --gene-priors` (weighted
  Benjamini-Hochberg FDR) and `--genes @FILE` (#75).
- `gene-test` options `--collapse-copies`, `--control-mask`, `--exclude-from-gene-p`,
  `--include-bed`, and `--exclude-bed` (#76).
- `--assume-hom-ref` and `--assume-hom-ref-bed` for stores without reference blocks, and a warning
  when a store has none (#70).
- Haplotype-based compression (`WSYL`) in `.wtl` tiles (#22) and persistent haplotype graphs (#6).
- `scripts/export_bundle.py`, which writes `results-bundle/v1` files.
- Community and governance files (`LICENSE`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `SECURITY.md`,
  `CITATION.cff`, `CHANGELOG.md`, and `.github/` templates).

### Changed

- **`gene-test` and `meta-gene` now default to `--collapse-copies 1` instead of `10`** (#76). Pass
  `--collapse-copies 10` for the previous behavior.
- `gene-test --genes` warns about unknown symbols and fails only if none is found (#73).
- `relatedness` uses only autosomes unless `--all-contigs` is given (#72).
- `PGEN` and `BGEN` files are streamed during import, and the 64M-cell `PGEN` limit is removed (#23).
- Default imports write smaller capsules and parse text faster (#50); `locus-bcf` bulk imports use
  less memory (#69).
- Filters on read depth (`dp`/`ad`/`ab`) no longer re-read the same capsules once per chromosome (#74).
- The bitmap implementation is now written in Rust, removing the C/C++ CRoaring dependency (#21).
- The project is now released under the MIT License.

### Fixed

- `gwas --survival-time` and `--interaction` ignored `--where` in windows without matching variants (#73).
- `ld --clump` failed on `.tsv.gz` inputs (#73).
- `gene-test`: phase in recessive tests, missing genotypes, carrier counts, STAAR-O weights,
  noncoding `--mask-bed` fallback, and the switch from SPA to Firth (#71).
- `relatedness` and `sex-check` on merged exome cohorts padded with `0/0` calls (#72).
- `sex-check` recognizes males from haploid non-PAR `chrX` calls without depth or `chrY` data, and
  skips unneeded callset opens on locus-only stores (#67).
- `--loco` on exome cohorts selected far fewer step-1 sites than `--loco-sites` allowed (#67).
- `gwas --survival-time` uses less CPU time and bounded cache memory (#67).
- `annotate`: `CSQ` values with trailing commas, VCF `Number=` metadata, sites-only numeric
  annotation VCFs, `.vep_seen` incremental tracking, and `VCF_QUAL`/`VCF_FILTER` fields (#68).
- `locus-bcf` import: fast-path decoding, missing `GQ` handling, and header/format edge cases (#69).
- Run records no longer contain paths of export indexes, backups, summaries, or loadings.

### Internal

- Extracted analytics into the `warptile-analytics` crate, split oversized modules to stay within
  the 649-line limit, and switched CI test runs to `cargo-nextest`.

## [0.4.0] - 2026-12-29

### Added

- S3, MinIO, R2, ADLS, and HTTP store URIs, an encrypted local NVMe cache, 2-RTT hoisted cloud
  reads, Crypt4GH (`.c4gh`), KMS-wrapped per-stripe keyrings, DUO access control, and crash-safe
  shard staging (#30).
- `warptile serve --beacon-v2`, a GA4GH Beacon v2 server with RefSeq GRCh38 VRS 2.0 digests, DUO
  token authentication, and small-count suppression.
- V9 catalog format with a two-level manifest directory, encrypted sample metadata, and incremental
  summaries (#29).
- Native Tabix (`.tbi`) and CSI (`.csi`, `> 512 Mb`) export indexing, remote HTTP/`gs://` region
  slicing, and FASTA-backed indel left-alignment (Tan et al. 2015) (#34).
- Somatic analysis for tumor-normal and ctDNA data: panel of normals, orientation-bias filters, TMB,
  copy number, LOH, and COSMIC v3.4 SBS96 signatures (#35).
- Pangenome graphs: HPRC GFA v1.1 W/P-line snarl decomposition, binary `.wgbz` graphs, SV-QTL, and
  phased haplotype graph support (#6, #33).
- Cluster filesystem lock tests (CephFS, Lustre, BeeGFS, NFSv4), 2-node SLURM lock stress harness,
  incremental VEP per-gene refresh, and release-mode CI checks (#42, #51).

## [0.3.0] - 2026-12-29

### Added

- Faster bitmap and rare-variant decoding (#21), and a prototype of `WSYL` haplotype compression (#22).
- Saddlepoint logistic tests, sparse mixed models, 2-df genotypic, GxE, and survival GWAS, STAAR-O
  with BED masks, mixed-model gene-test calibration, and federated `meta-gene` (#26, #27, #48).
- Streaming Parquet and Arrow IPC export, Python bindings (`warptile-py`) sharing Arrow data without
  copying, `BGEN v1.2` and `PGEN` import, per-chromosome/stdin/`--region` import, and dosage-orphan
  checks (#24, #31, #40).
- Tandem repeat queries (`TRGT`/`ExpansionHunter`/`GangSTR`), haplotype-resolved `bedMethyl`
  methylation, `warptile diagnose` (Phenopacket/HPO Resnik scoring and phased compound-het), ROH
  `F_ROH` and LD weighting, and GRCh37/exome/array hierarchical ancestry (#33, #43, #45, #46).
- Lower memory use, fewer FASTA reads, and encrypted temporary spools for multi-wave `--input-list`
  imports (#60–#65).

## [0.2.0] - 2026-12-28

### Added

- Safer locking on network filesystems (atomic write leases with heartbeat, lock-free read-only
  keyring, NFSv4 negative-dentry fix), GDPR header scrubbing, and encrypted bucket copies of
  coverage and dosages on `gs://` (#38, #39, #51, #52).
- Reference-block coalescing for gVCFs and parallel `--input-list` cohort imports with 64-capsule
  `.blob` packs (#56, #57, #59).
- Parallel PCA eigensolver, contig-parallel LD pruning, intra-window GWAS threading, parallel 5-fold
  LOCO ridge, wave-parallel dual-axis ingest, and pipelined `PGEN`/`BCF` export.

### Fixed

These fixes address #20, #53, #54, #55, and #58.

- Shared site metadata encoding for `clinical-dual` import and float-declared `FORMAT` coercion in
  BCF export.
- Multi-allelic `PL >= 362` overflow, `PGEN` tail-bit handling, and symbolic/breakend `ALT` parsing.
- LOCO quantitative-trait scale restoration, multiallelic ROH heterozygote preservation, gene-test
  `*` and `Beta(<1)` `NaN` handling, and SBAT collinear exclusion.
- Cgroup page-cache accounting and all-`./.` `CombineGVCFs` guard with `--allow-empty-genotypes`.

[Unreleased]: https://github.com/berntpopp/warptile/compare/v0.6.0...HEAD
[0.6.0]: https://github.com/berntpopp/warptile/compare/v0.5.1...v0.6.0
[0.5.1]: https://github.com/berntpopp/warptile/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/berntpopp/warptile/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/berntpopp/warptile/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/berntpopp/warptile/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/berntpopp/warptile/releases/tag/v0.2.0
