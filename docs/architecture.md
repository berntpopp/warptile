# Architecture and Workspace Map

Warptile keeps per-sample archives, cohort genotypes, and callability accounting in separate
structures, called axes 1, 2, and 3. Each can be read and updated on its own. The codebase contains
no unsafe Rust, and every on-disk format has an open specification under `docs/spec/`.

## Three-axis MVCC architecture

```mermaid
flowchart TB
    subgraph Ingest["Ingest (warptile-io)"]
        VCF["VCF / gVCF / BCF / PGEN / BGEN"]
        ASM["PAF + FASTA / GAF assemblies"]
        RGFA["rGFA / GFA v1.1 / VG .gbz"]
    end

    subgraph Axis1["Axis 1 — Per-sample capsules (.warp / .blob)"]
        WARP["Callset capsules"]
        HDR["Header templates"]
        ENC["Encryption"]
        PACK[".blob packs (64 capsules)"]
        DIFF["Streaming CapsuleDiffer"]
    end

    subgraph Catalog["V9 catalog and compaction (warptile-catalog)"]
        MNF["V9 root manifest & WMDR directory"]
        WAL["Sharded WAL"]
        DV["MVCC deletion vectors"]
        COMP["Stripe compactor & GC"]
    end

    subgraph Axis2["Axis 2 — Cohort super-tiles (.wtl)"]
        WTL[".wtl super-tiles"]
        COI["coitrees boundary index"]
        PLANES["Common and rare variants"]
        COL["Call details (.wtl.col)"]
        ANN["Annotations (.wtl.ann / .wann)"]
    end

    subgraph Axis3["Axis 3 — Callability and allele counts (warptile-stripe)"]
        BSI["4-band callability bitplanes"]
        STAR["Spanning deletions & ploidy"]
        L1["Allele counting"]
        SOM["Somatic partition"]
    end

    subgraph Query["Query, SQL, analytics, and export"]
        ANOUT["AC / AN / stats / QC"]
        STAT["GWAS / gene-test / PCA / trios"]
        SQL["DataFusion SQL & Python Arrow"]
        OUT["VCF / BCF / PGEN / VCZ / Parquet / VRS / Beacon v2"]
    end

    VCF --> WARP
    ASM --> WARP
    RGFA --> WARP
    WARP --- HDR
    WARP --- ENC
    WARP --> PACK
    WARP --> DIFF
    DIFF --> WAL
    PACK --> MNF
    WAL --> MNF
    DV --> MNF
    DV --> COMP
    COMP --> WTL
    WTL --- COI
    WTL --- PLANES
    WTL --- COL
    WTL --- ANN
    WTL --> BSI
    BSI --> L1
    STAR --> L1
    DV --> L1
    WTL -. "Isolated" .-> SOM
    L1 --> ANOUT
    PLANES --> STAT
    PLANES --> SQL
    ANN --> SQL
    PLANES --> OUT
    WARP --> OUT
```

### Axis 1 — Immutable callset and assembly capsules (`.warp` / `.blob`)

- Self-contained `CallsetId(u64)` capsules are packed up to 64 per content-addressed `.blob` pack
  for single-range reads ([spec](spec/blob-pack-and-wal-v1.md)).
- Contig sections use bounded streaming Zstd (`128 MiB` cap) and SHA-256 deduplicated VCF header
  templates ([spec](spec/warp-capsule-v1.md)).
- Capsules are encrypted by default with 64-KiB segmented ChaCha20-Poly1305 (`WARPENC1`) binding
  `(callset_id, section_id)` in AAD, using a `0600` local keyring. Crypt4GH hooks and KMS-wrapped
  per-stripe keyrings (`WKEYENC1`) are exposed in `warptile-capsule`.
- Supports lossless clinical and quantized biobank modes, `PAF`/`GAF` assembly capsules, and an
  $O(|E_{v1}| + |E_{v2}|)$ streaming `CapsuleDiffer`.

### Axis 2 — Locus-major `SubjectStripe` super-tiles (`.wtl`)

- Subjects are partitioned into stripes of `65,536` (`SubjectStripeId = GlobalSubjectId >> 16`,
  `LocalSubjectId(u16)`) with sparse modality slots (`0..=7`) that write zero bytes outside a
  modality's assay scope ([spec](spec/wtl-supertile-v1.md)).
- Genomic `64 kb` windows (or `rGFA` snarl windows) are packed across up to `256` stripes per
  super-tile with a `WTOC` directory, structure-of-arrays allele tables, and `16 B`-node `coitrees`
  boundary-crossing surrogates.
- Alleles are split by stripe carrier count into common (`>= 512` carriers: `WSYL` haplotype
  syllables, PBWT, LD-difflist, or Portable Roaring) and rare (`< 512` carriers: columnar
  `RareMiniBlock` v2 with 32-site checkpoints at ~2.78 B/singleton).
- Per-call quality and depth sub-columns live in detached `.wtl.col` files alongside co-partitioned
  `.wtl.ann` consequence tables. Finished `.wtl` and `.wtl.col` tiles are not encrypted on disk.

### Axis 3 — Callability bitplanes, spanning deletions (`*`), and allele counting

- Window-clipped 4-band callability is stored as complement-polarity Roaring bitplanes with
  per-subblock polarity flips, `16 × 4 kb` checkpoints, and sparse XOR deltas
  ([spec](spec/wtl-packed-v1.md)).
- Spanning-deletion (`*`) bitplanes, `PAR`/`non-PAR` sex-karyotype ploidy masks, `chrM`
  heteroplasmy, and an isolated somatic partition (`WSOM\x01`) are stored separately.
- Allele counts combine these masks without allocating memory. A CPU micro-benchmark evaluates one
  synthetic stripe 15,259 times (`1,000,013,824` slots, 4 modalities) in about 103 ms on 4 vCPUs
  (9.67 Gelem/s). It reads no store and no distinct subjects, so it does not measure query time on
  a cohort of that size; see [Benchmarks](benchmarks-and-gcs.md).

## Roaring bitmaps and `WSYL` haplotype compression

- **Portable Roaring bitmaps**: `warptile-codec` implements the portable Roaring format in Rust
  (no C/C++ `croaring` dependency; wire-compatible with `CRoaring`), with inline rare lists for
  `<= 8` carriers, `FSST` string compression, and portable 15:4 Harley-Seal CSA SIMD popcount
  kernels for AVX-512, AVX2, and NEON.
- **`WSYL` haplotype syllables**: Groups up to 64 consecutive phased sites in a window/stripe
  section (adaptively splitting to 32 when unique patterns exceed 4,096) and stores each distinct
  haplotype pattern once in a compressed dictionary. Samples refer to a pattern by ID, enabling
  $O(1)$ sample lookup, $O(W + U)$ GDPR scrubbing, and Mailman matrix products that scale with the
  number of unique patterns.

## V9 catalog and cloud reads

- **Two-level manifest directory (`WMDR\x01`)**: Replaces flat pointer maps in root manifests with
  an L0 root (`< 4 KiB`) pointing to Zstd-compressed L1 shards and L2 leaf pages so commands load
  only the shards intersecting their query or dirty windows.
- **Catalog metadata (`WALP` / `WCSP`)**: Sharded allele pages (`WALP`) and AEAD-encrypted sample
  pages (`WCSP`) commit under the same MVCC snapshot and are enabled with `warptile migrate --to-v9`.
- **Cloud reads (`WHMD\x01`)**: Hoists tile prefix indexes ahead of `.wtl` payloads so cold
  object-store queries finish in at most two round trips (one round trip for absent alleles).

## Workspace map

| Crate | Responsibility |
| --- | --- |
| `warptile-core` | Shared wire types, internal allele IDs (not GA4GH VRS IDs; use `export --format vrs` for VRS 2.0), 9-class consequences, and binary read/write helpers. |
| `warptile-codec` | Pure-Rust Portable Roaring bitmaps, SIMD popcount kernels, `WSYL` haplotype syllables, `FSST`, rare/common variant blocks, and callability bitplanes. |
| `warptile-capsule` | `.warp` capsule I/O, VCF header templates, `WARPENC1` AEAD encryption, Crypt4GH and KMS hooks, assembly capsules, and `CapsuleDiffer`. |
| `warptile-stripe` | `.wtl` super-tiles, `WHMD\x01` hoisted envelopes, `coitrees` boundary index, `.wtl.col`/`.wtl.ann` layers, somatic plane, and allele-counting kernels. |
| `warptile-catalog` | MVCC manifests, V9 `WMDR`/`WALP`/`WCSP` catalog, `.blob` packs, sharded WAL, compaction, Beacon v2 engine, and GDPR erasure/GC. |
| `warptile-analytics` | GWAS (linear, logistic/Firth/SPA/LOCO/SPACox/GxE), PRS, gene tests and meta-analysis, PCA/OADP, KING kinship, LD, ROH, UPD, trios, sex-check, TR, methylation, somatic, and `diagnose`. |
| `warptile-io` | VCF/gVCF/BCF, streaming PGEN and BGEN, PAF+FASTA, rGFA/GAF/VG `.gbz`, Tabix/CSI indexing, Arrow/Parquet export, and `.pgen` writing. |
| `warptile-sql` | Read-only Apache DataFusion SQL over `variants`, `annotations`, `subjects`, and `genotypes`. |
| `warptile-cli` | `warptile` CLI binary, cluster filesystem locking, annotation and filter pipelines, RO-Crate run records, and HTTP Beacon v2 server. |
| `warptile-py` | Zero-copy PyO3 Arrow C Stream (`__arrow_c_stream__`) bindings for Polars, DuckDB, and PyArrow (`--features python`). |

## Verification

Repository invariants (no `unsafe` code, strict Clippy lints, `<= 649` lines per file, fixed-width
wire types, and open specs) are defined in the
[Engineering contract](../CONTRIBUTING.md#engineering-contract). Run `make ci-check` to verify
formatting, lints, the file-size gate, workspace tests, and rustdoc.

For all 32 open specifications, see the [Documentation hub](README.md#open-specifications).
