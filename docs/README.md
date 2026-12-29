# Warptile Documentation

Master index for Warptile's user guides, operations runbooks, architecture reference, and open
binary wire-format specifications.

## Guides

| Document | Audience & Scope |
| --- | --- |
| [Getting Started & Ingestion](getting-started.md) | Installing and building Warptile, choosing a storage profile, ingesting `VCF`/`GVCF`/`BCF`/`PGEN`/`BGEN`/`PAF+FASTA`/`rGFA`/`GAF`/VG `.gbz`, managing callset versions, encryption/KMS, cloud shared state, and migrating to V9. |
| [CLI, Filtering & Operations](cli-guide.md) | Complete subcommand map, `--where` filter language, `stats`, single-pass `qc`, DataFusion `sql`, `annotate` (VEP/`vep-rs`/SnpEff/`--merge`/`--gene-table`), `samples`/`coverage`/`regions`, `export`, GDPR `--shred-subject`, `compact`/`cleanup`, and GA4GH Beacon v2 (`serve`). |
| [Biobank & Clinical Analytics](analytics-guide.md) | `gwas` (linear, logistic/Firth/SPA, `--related`, `--loco`, `SPACox`, GxE), `gene-test` & `meta-gene`, `prs`, `relatedness`, `pca` + OADP, `ld` + `--export-matrix`/`--clump`, `ancestry`, `sex-check`, `roh`, trios (`compound-het`, `de-novo`, `upd`, `heteroplasmy`), `diagnose`, `somatic`/`pon`, `tr`, and `meth`. |
| [Gene Tests & Standard Formats](gene-tests-and-standards.md) | Detailed `gene-test` mask calibration (`--collapse-copies`, `--control-mask`, `--rank-normalize`), `GWAS-SSF`, GA4GH `VRS 2.0`, and `RO-Crate` (`--run-record`). |

## Architecture & Operations

| Document | Audience & Scope |
| --- | --- |
| [Architecture & Workspace](architecture.md) | Three-Axis MVCC overview, 10-crate workspace map, pure-Rust Roaring + `WSYL` haplotype syllables, V9 `WMDR`/`WALP`/`WCSP` catalog, and verification contract. |
| [Cluster Filesystems & SLURM](CLUSTER_FILESYSTEMS.md) | Mount-option pre-flight checks (`/proc/self/mountinfo`), Lustre/NFS/BeeGFS/CephFS/GPFS locking, and SLURM deployment. |
| [Benchmarks & Cloud (`gs://`)](benchmarks-and-gcs.md) | Criterion benchmark suites (`sfs_postings`, `capsule_differ`, `billion_subject_cascade`), GCE Spot VM scripts, and `make gcs-check` fault-injection parity tests. |

## Open Specifications

Warptile enforces zero vendor lock-in: every on-disk binary wire format, filter grammar, and
statistical method has an open specification under `docs/spec/` (32 specifications total).

### Storage, Capsules, Super-Tiles & Catalog

| Specification | Format / Scope |
| --- | --- |
| [`.warp` Capsule Format v1](spec/warp-capsule-v1.md) | Axis-1 `.warp` capsules, `WARPENC1` AEAD envelopes, header templates, and wire framing. |
| [Phase Sets in Capsules](spec/warp-phase-sets.md) | Lossless `PS` / `PGT`+`PID` phase-set storage in `.warp` capsules. |
| [`.blob` Packs & Sharded WAL v1](spec/blob-pack-and-wal-v1.md) | Content-addressed `WPBL\x01` packs (64 capsules/pack) and durable `WWAL` WAL segments. |
| [`.wtl` Super-Tile Format v1](spec/wtl-supertile-v1.md) | Axis-2/3 locus-major Super-Tiles, `WTOC`, `coitrees` boundary index, Common/Rare planes, and `.wtl.col`/`.wtl.ann`. |
| [Packed Allele Directory, `WSD2` & `WBS5`](spec/wtl-packed-v1.md) | Compact allele directory, `WSD2` spanning-deletion plane, and `WBS5` callability bitplanes. |
| [`WPHS` Phase Block v1](spec/wtl-phase-v1.md) | Phased genotype bitplanes inside `.wtl` sections. |
| [Tiles Divided into Parts v1](spec/tile-parts-v1.md) | Multi-part `.wtl` tiles for incremental appends without full rewrites. |
| [Packed Objects v1 (`WMNF\x07`)](spec/packed-objects-v1.md) | Packing `.wtl`, `.wtl.col`, `.wsum`, and `.wtl.ann` into shared range-addressed objects. |
| [Partitioned KV Catalog & `.wsum` v1](spec/catalog-manifest-v1.md) | CAS manifest snapshots, partitioned KV namespaces, and window summaries v1–v3. |
| [Compact Catalog Pages (`WKVP\x02`)](spec/catalog-pages-v2.md) | Binary catalog pages (`cs/`, `subj/`, `pack/`) across manifests `WMNF\x04`–`WMNF\x08`. |
| [Window Count Summaries (`.wsum`) v4](spec/wsum-v4.md) | Pre-aggregated per-window allele count summaries. |
| [Kept Callsets v1](spec/callset-versions-v1.md) | Manifest, WAL, and pending records for multi-version callsets (`--keep-current`). |
| [Cleanup of Outdated Files v1](spec/cleanup-v1.md) | Unreferenced object GC and 24-hour `gs://` retention policy. |
| [Shared State of a Bucket Store v1](spec/shared-state-v1.md) | Multi-machine `gs://` coordination, writer leases, and `--share-names` metadata sync. |
| [Wave 2 Open Wire Formats](spec/wave2-wire-formats.md) | `WCON\x01` (DUO consent), `WKEYENC1` (KMS per-stripe keyring), `WHMD\x01` (2-RTT hoisted tiles), `WGBZ\x01` (pangenome graph), and `WPON\x01` (Panel of Normals). |

### Sidecar Layers & Metadata

| Specification | Format / Scope |
| --- | --- |
| [Sample Table (`WSMP\x01`)](spec/sample-table-v2.md) | Unencrypted sample attributes, tags, and saved groups (`samples.json` v2). |
| [Annotation Layer (`.wann` v1–v3)](spec/wann-layer-v1.md) | Per-allele/per-gene consequences, numeric scores, text fields, and gene-table overlays. |
| [VEP Seen-Allele Sidecar (`.vep_seen`)](spec/wvep-seen-v1.md) | Local cache sidecar enabling incremental `--vep` annotation runs. |
| [Coverage Layer (`.wcov` v1)](spec/wcov-layer-v1.md) | Banded sequencing-depth and capture-kit target tracks for `--min-depth`. |
| [Dosage Layer (`.wdos` v1)](spec/wdos-layer-v1.md) | Quantized imputed dosage (`FORMAT/DS` / `GP`) storage for `gwas` and `prs`. |
| [Region Set (`.wreg` v1)](spec/wreg-regions-v1.md) | Named merged BED interval sets referenced by `in_bed(NAME)`. |
| [`WLOC` v1 (REGENIE Step-1 LOCO)](spec/wloc-v1.md) | Zstd + CRC32 persisted Step-1 ridge predictions for `--save-loco` / `--load-loco`. |
| [`WHPG` v1 (`PhasedHaplotypeGraph`)](spec/whpg-v1.md) | Window-scoped persistent haplotype graph wire format. |

### Query & Analytics Methods

| Specification | Method / Scope |
| --- | --- |
| [Filter Language v1](spec/filter-language.md) | Full grammar, types, missingness logic, and group quantifiers for `--where`. |
| [LD Pruning & Clumping](spec/ld-pruning.md) | `warptile ld --indep-pairwise` and `--clump` algorithms. |
| [PCA Loadings & Projection](spec/pca-loadings-v1.md) | Randomized/iterative PCA, loadings export, and projection bias correction. |
| [Genetic Similarity (`ancestry`)](spec/ancestry.md) | Reference projection, posterior group probabilities, and typicality guards. |
| [Compound Heterozygotes (`compound-het`)](spec/compound-het.md) | `trans`, `possible`, `hom`, `hemi`, and `cis` classification rules. |
| [De Novo Variants (`de-novo`)](spec/de-novo.md) | Multi-trio `new`, `possible_mosaic`, and `reads_unknown` definitions. |
| [Runs of Homozygosity (`roh`)](spec/roh.md) | HMM/likelihood ROH detection, presets, and LD weighting. |
| [Uniparental Disomy (`upd`)](spec/upd.md) | Trio isodisomy and heterodisomy segmentation and informative-site evidence. |
| [Mitochondrial Heteroplasmy (`heteroplasmy`)](spec/heteroplasmy.md) | Mother–child mitochondrial allele fraction comparison. |
