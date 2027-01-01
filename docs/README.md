# Warptile Documentation

User guides, operations notes, architecture reference, and file format specifications.

## Guides

| Document | Contents |
| --- | --- |
| [Getting started](getting-started.md) | Build Warptile, choose a storage profile, import data, manage callset versions, configure encryption or cloud storage, and migrate to V9. |
| [CLI guide](cli-guide.md) | Subcommands, `--where` filtering, `stats`, `qc`, read-only SQL, annotation, metadata tracks, export, erasure, maintenance, and Beacon v2. |
| [Analytics guide](analytics-guide.md) | Association tests, polygenic scores, kinship, LD, PCA, ancestry, sex check, ROH, family analyses, somatic variants, repeats, and methylation. |
| [Compatibility](compatibility.md) | What equals `bcftools` and PLINK 2, what does not and why, and how to pipe an export into them. |
| [Gene tests and standard formats](gene-tests-and-standards.md) | Gene-test masks and calibration, GWAS-SSF, VRS 2.0, and RO-Crate run records. |

## Architecture and operations

| Document | Contents |
| --- | --- |
| [Architecture](architecture.md) | Storage layout, crate map, bitmap and haplotype compression, V9 catalog, and verification checks. |
| [Cluster filesystems and SLURM](CLUSTER_FILESYSTEMS.md) | Mount checks, file locking, and SLURM jobs on shared filesystems. |
| [Benchmark report (v0.6.2)](benchmarks/current-release.md) | 1000 Genomes `chr22` (`N = 3,202`) benchmarks against `bcftools` and `PLINK 2`, with dataset provenance and reproducible commands. |
| [Benchmarks and cloud tests](benchmarks-and-gcs.md) | Criterion benchmarks, GCE Spot VM scripts, and Google Cloud Storage parity tests. |

## Open specifications

Every binary file format, filter grammar, and statistical method used by Warptile is specified in
32 documents under `docs/spec/`.

### Storage, capsules, tiles, and catalog

| Specification | Scope |
| --- | --- |
| [`.warp` Capsule Format v1](spec/warp-capsule-v1.md) | Per-sample capsule layout, encryption, and VCF header storage. |
| [Phase Sets in Capsules](spec/warp-phase-sets.md) | Lossless `PS` and `PGT`/`PID` phase-set storage in `.warp` capsules. |
| [`.blob` Packs & Sharded WAL v1](spec/blob-pack-and-wal-v1.md) | Packs of up to 64 capsules and the write-ahead log. |
| [`.wtl` Super-Tile Format v1](spec/wtl-supertile-v1.md) | Cohort tile layout, boundary index, and common and rare variant storage. |
| [Packed Allele Directory, `WSD2` & `WBS5`](spec/wtl-packed-v1.md) | Compact allele directory, spanning deletions, and callability bitplanes. |
| [`WPHS` Phase Block v1](spec/wtl-phase-v1.md) | Phased genotypes in `.wtl` tiles. |
| [Tiles Divided into Parts v1](spec/tile-parts-v1.md) | Multi-part `.wtl` tiles so samples can be added without a full rewrite. |
| [Packed Objects v1 (`WMNF\x07`)](spec/packed-objects-v1.md) | Several store files packed into one range-addressed object. |
| [Partitioned KV Catalog & `.wsum` v1](spec/catalog-manifest-v1.md) | Store snapshots, catalog partitions, and window summaries v1–v3. |
| [Compact Catalog Pages (`WKVP\x02`)](spec/catalog-pages-v2.md) | Binary catalog pages across manifest versions 4–8. |
| [Window Count Summaries (`.wsum`) v4](spec/wsum-v4.md) | Pre-aggregated per-window allele count summaries. |
| [Kept Callsets v1](spec/callset-versions-v1.md) | Manifest, WAL, and pending records for multiple callset versions (`--keep-current`). |
| [Cleanup of Outdated Files v1](spec/cleanup-v1.md) | Removal of unreferenced files and the 24-hour retention rule on `gs://`. |
| [Shared State of a Bucket Store v1](spec/shared-state-v1.md) | Multi-machine coordination, writer leases, and `--share-names` on `gs://`. |
| [Extension Open Wire Formats](spec/wave2-wire-formats.md) | DUO consent registry, KMS-wrapped keyrings, cloud tile layout, pangenome graphs, and panels of normals. |

### Sidecar layers and metadata

| Specification | Scope |
| --- | --- |
| [Sample Table (`WSMP\x01`)](spec/sample-table-v2.md) | Unencrypted sample attributes, tags, and saved groups. |
| [Annotation Layer (`.wann` v1–v3)](spec/wann-layer-v1.md) | Per-allele and per-gene consequences, numeric scores, text fields, and gene tables. |
| [VEP Seen-Allele Sidecar (`.vep_seen`)](spec/wvep-seen-v1.md) | Record of alleles already annotated by VEP for incremental runs. |
| [Coverage Layer (`.wcov` v1)](spec/wcov-layer-v1.md) | Banded sequencing-depth and capture-kit target tracks for `--min-depth`. |
| [Dosage Layer (`.wdos` v1)](spec/wdos-layer-v1.md) | Imputed dosage (`FORMAT/DS` or `GP`) storage for `gwas` and `prs`. |
| [Structural Variant `FORMAT` Values (`sv_format.wsv` v2)](spec/sv-format-v2.md) | `CN`, `QS`, `NP`, `PE`, and `SR` of carriers for `--where`. |
| [Region Set (`.wreg` v1)](spec/wreg-regions-v1.md) | Named merged BED interval sets referenced by `in_bed(NAME)`. |
| [`WLOC` v1 (REGENIE Step-1 LOCO)](spec/wloc-v1.md) | Saved REGENIE step-1 ridge predictions for `--save-loco` and `--load-loco`. |
| [`WHPG` v1 (`PhasedHaplotypeGraph`)](spec/whpg-v1.md) | Persistent haplotype graph for one genomic window. |

### Query and analysis methods

| Specification | Scope |
| --- | --- |
| [Filter Language v1](spec/filter-language.md) | Grammar, types, missingness logic, and group quantifiers for `--where`. |
| [LD Pruning & Clumping](spec/ld-pruning.md) | `warptile ld --indep-pairwise` and `--clump` algorithms. |
| [PCA Loadings & Projection](spec/pca-loadings-v1.md) | Randomized and iterative PCA, loadings export, and projection bias correction. |
| [Genetic Similarity (`ancestry`)](spec/ancestry.md) | Reference projection, posterior group probabilities, and typicality guards. |
| [Compound Heterozygotes (`compound-het`)](spec/compound-het.md) | `trans`, `possible`, `hom`, `hemi`, and `cis` classification rules. |
| [De Novo Variants (`de-novo`)](spec/de-novo.md) | Multi-trio `new`, `possible_mosaic`, and `reads_unknown` definitions. |
| [Runs of Homozygosity (`roh`)](spec/roh.md) | HMM/likelihood ROH detection, presets, and LD weighting. |
| [Uniparental Disomy (`upd`)](spec/upd.md) | Trio isodisomy and heterodisomy segmentation and informative-site evidence. |
| [Mitochondrial Heteroplasmy (`heteroplasmy`)](spec/heteroplasmy.md) | Mother–child mitochondrial allele fraction comparison. |
