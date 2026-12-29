# Architecture & Workspace Map

Warptile separates lossless per-sample archival from locus-major biobank analytics and exact
callability accounting across three orthogonal axes, implemented in pure safe Rust
(`#![forbid(unsafe_code)]`) with open binary specifications.

## Three-Axis MVCC Architecture

```mermaid
flowchart TB
    subgraph Ingest["Open-Standards Ingest (warptile-io)"]
        VCF["VCFv4.2-v4.5 / GVCF / BCFv2.2 / PGEN / BGEN"]
        ASM["PAF + FASTA / GAF de novo Assemblies"]
        RGFA["rGFA / HPRC GFA v1.1 / VG .gbz Snarls"]
    end

    subgraph Axis1["Axis 1 — Immutable Capsules (.warp / .blob, WiscKey Tier)"]
        WARP[".warp v1 Capsules (Lossless Clinical & Quantized Biobank)"]
        HDR["SHA-256 HeaderTemplateStore & Provenance Diff"]
        ENC["WARPENC1 AEAD + Crypt4GH Hooks & WKEYENC1 KMS Keyrings"]
        PACK["Content-Addressed .blob Packs (64 Capsules, PutMode::Create)"]
        DIFF["Streaming CapsuleDiffer O(|Ev1| + |Ev2|)"]
    end

    subgraph Catalog["V9 Lazy MVCC Catalog & Compaction (warptile-catalog)"]
        MNF["V9 CAS Root Manifest (<4 KiB) + WMDR 2-Level Directory + WALP/WCSP"]
        WAL["Durable ShardedMemWal (WWAL Segments + Bounded L0 Backpressure)"]
        DV["StripeMvccVector (Inline <1 KiB / Puffin PFA1)"]
        COMP["5%-Tombstone Batched StripeCompactor + Unreferenced Object GC"]
    end

    subgraph Axis2["Axis 2 — Locus-Major Super-Tiles (.wtl / WHMD, Unified Query Tier)"]
        WTL[".wtl Super-Tiles + Zero-Copy SuperTileView (WTOC + SoA AlleleUid)"]
        COI["Slim 16B-Node coitrees BoundaryIndex (Zero Lookback)"]
        PLANES["Common (WSYL / 2W PBWT / 16-Hop LD) vs RareMiniBlock v2 (~2.78B/singleton)"]
        COL["Detached .wtl.col Sub-Columns & RankCellOverlay"]
        ANN["Co-Partitioned .wtl.ann & .wann Annotations"]
    end

    subgraph Axis3["Axis 3 — Complement-BSI AN & Register-Fused Cascade (warptile-stripe)"]
        BSI["Complement-Polarity 4-Band BSI (16 x 4 kb + XOR Deltas)"]
        STAR["SpanningDeletion (*) & PAR/non-PAR Vectorized Ploidy"]
        L1["Register-Fused 15:4 CSA + rayon Billion-Subject ANDNOT Cascade"]
        SOM["Physically Disjoint Somatic Partition (WSOM)"]
    end

    subgraph Query["Query, SQL, Analytics & Export Surface"]
        ANOUT["Exact AC / AN_NON_STAR / STAR_AC / Concordance / Stats / QC"]
        STAT["Biobank Analytics (GWAS / LOCO / Gene-Test / PCA / ROH / Trios)"]
        SQL["Apache DataFusion SQL (warptile-sql) & PyO3 Arrow C Stream (warptile-py)"]
        OUT["Lossless VCF/BCF, PLINK 2 PGEN, VCZ, Parquet/Arrow, VRS 2.0 & Beacon v2"]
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

### Axis 1 — Immutable Callset & Assembly Capsules (`.warp` / `.blob`)

- Self-contained `CallsetId(u64)` capsules packed up to `64` per content-addressed `.blob` pack
  (`WPBL\x01`, `PutMode::Create`) for single-IOP `GetRange` reads.
- Bounded streaming Zstd contig groups (`MAX_SECTION_BYTES = 128 MiB`) and SHA-256 deduplicated
  `VcfHeaderTemplate`s.
- Default-on `WARPENC1` 64-KiB segmented `ChaCha20-Poly1305` AEAD envelopes binding
  `(callset_id, section_id)` in AAD (including encrypted contig directories), `Crypt4GH`-compatible
  envelope DEK hooks, zeroizing `0600` `FileEnvelopeKeyring`, and KMS-wrapped per-stripe keyrings
  (`WKEYENC1`) for irreversible GDPR crypto-shredding.
- `LosslessClinical` and `QuantizedBiobank` modes, `PafGafAssemblyCapsule`, and an
  $O(|E_{v1}| + |E_{v2}|)$ streaming `CapsuleDiffer`.

### Axis 2 — Locus-Major `SubjectStripe` Super-Tiles (`.wtl`)

- Partitions subjects by `SubjectStripeId = GlobalSubjectId >> 16` ($W = 65{,}536$ humans/stripe,
  `LocalSubjectId(u16)`) and sparse `ModalitySlot(0..=7)` writing `0` bytes outside `AssayScope`.
- Packs `64 kb` genomic / `rGFA`-snarl windows across up to `256` stripes per Super-Tile with
  zero-copy `SuperTileView<Bytes>`, `WTOC` section directories, 6-column SoA `AlleleUid` tables
  (`~66 µs` point query at `32,768` alleles), and slim `16 B`-node `coitrees` boundary-crossing
  surrogates.
- Splits alleles by stripe carrier count into **Common** (`k_stripe >= 512`: `WSYL` haplotype
  syllables, `2W = 131,072` PBWT, 16-hop complement LD-difflist, or Portable Roaring +
  `carriers \ pass` deficit) and columnar **Rare** (`k_stripe < 512`: `RareMiniBlock` v2 with
  `32`-site checkpoints, FoR deltas, flat `u16` carriers, and cross-site bit/nibble planes at
  **`~2.78 B/singleton`**).
- Detached `.wtl.col` `FieldId(u32)` sub-columns, `SubthresholdAltWitness`, and co-partitioned
  `.wtl.ann` `AlleleAnnotationTable`s using a canonical 9-class `ConsequenceClass`/`ConsequenceSet`.

### Axis 3 — Complement-Polarity BSI `AN`, Spanning Deletions (`*`) & Cascade

- Encodes window-clipped 4-band callability as complement-polarity Portable Roaring bitplanes with
  per-subblock `is_complement` polarity flips, `16 × 4 kb` checkpoints, and sparse XOR deltas.
- Combines `SpanningDeletion (*)` bitplanes (`star_het`, `star_hom`), vectorized `LocusPloidyMasks`
  (`PAR`/`non-PAR` sex karyotypes + `PloidyException`), `chrM` `LogHeteroplasmy`, and a physically
  disjoint Somatic partition (`WSOM\x01`).
- Evaluates cohort allele counts via a zero-allocation register-fused `ANDNOT` precedence cascade
  across `rayon` threads (**`~103 ms`** for `15,259` synthetic stripes = `1,000,013,824` slots at 4
  modalities on 4 vCPUs; **`9.67 Gelem/s`**; see [Benchmarks](benchmarks-and-gcs.md)).

## Pure-Rust Roaring Compression & `WSYL`

- **Pure-Rust Portable Roaring**: `warptile-codec` implements a zero-unsafe Portable Roaring bitmap
  (zero C/C++ `croaring` FFI; `Array`, `Bitmap`, and `Run` containers, 100% wire-compatible with
  `CRoaring`) alongside zero-copy `RoaringStripeView`, stack-inline `InlineRareList` (`<= 8`
  carriers with zero heap allocation), L1d-resident `14.5 KiB` `FsstSymbolTable` (`> 1.1 GiB/s`
  decompress), and portable 15:4 Harley-Seal Carry-Save Adder (CSA) popcount kernels via
  `fearless_simd` (AVX-512, AVX2, NEON).
- **`WSYL` Haplotype Syllable Dictionary**: Groups up to 64 consecutive phased sites in a
  `(WindowId, SubjectStripeId)` section into `u64` biological haplotype syllables (adaptively
  splitting `64 -> 32` when unique patterns exceed `4,096`) with a Gray-rank XOR-delta Zstd
  dictionary `D`, bit-packed `ceil(log2 U)` syllable IDs, $O(1)$ point/subset lookup without PBWT
  prefix scans, $O(W + U)$ GDPR scrubbing, and L1d-factored $O((2W + \text{popcnt}(D)) \cdot T)$
  Mailman matrix multiplication ($\mathbf{X}^T\mathbf{Y}$).

## V9 Million-Sample Lazy Catalog & Cloud Hoisting

- **2-Level Binary Directory (`WMDR\x01`)**: Replaces flat pointer maps in root manifests with an
  L0 root (`< 4 KiB`; `60` L1 tile shards at `15,259` stripes = $10^9$ subjects) pointing to
  Zstd-compressed L1 shards and content-addressed L2 leaf pages. Readers and writers load only the
  shards intersecting their query or dirty windows.
- **Unified In-Catalog Metadata (`WALP` / `WCSP`)**: Sharded allele pages (`WALP`) and AEAD-sealed
  sample metadata pages (`WCSP`) commit atomically under the single MVCC root snapshot, upgraded
  in place with `warptile migrate --to-v9`.
- **2-RTT Cloud Envelopes (`WHMD\x01`)**: Hoists tile prefix indexes and `WSTP` directories in
  front of `.wtl` payloads so cold object-store queries complete in `<= 2` RTTs (`1` RTT on absent
  alleles).

## 10-Crate Workspace Map

| Crate | Responsibility |
| --- | --- |
| `warptile-core` | Fixed-width wire newtypes (`ByteOffset`, `ByteLen`, `CohortCount`, `LocalSubjectId`, `SubjectStripeId`), `AlleleUid` (hashed with GA4GH `sha512t24u`—Warptile's internal identifier, **not** a GA4GH VRS ID; use `export --format vrs` for VRS 2.0 IDs), unified 9-class `ConsequenceClass`/`ConsequenceSet`, `VCFv4.5` `LAA`/`LAD`/`LPL`, `Crypt4GH` & DUO consent primitives, panic-free `WireWriter`/`WireCursor`. |
| `warptile-codec` | Pure-Rust Portable Roaring & `RoaringStripeView`, 15:4 Harley-Seal CSA SIMD, `WSYL` haplotype syllables & Mailman matmul, `AlleleSnvCodec`, `EpochDeltaStream`, `FsstSymbolTable`, `CommonPlaneBlock`, `RareMiniBlock` v2, `ComplementBsiWindow`, and `SpanningDeletionPlane`. |
| `warptile-capsule` | `.warp` v1 reader/writer, `HeaderTemplateStore`, `WARPENC1` AEAD envelopes, `FileEnvelopeKeyring`, `Crypt4GH` streaming hooks, `WKEYENC1` KMS per-stripe keyrings, bounded Zstd decoder, `PafGafAssemblyCapsule`, and `CapsuleDiffer`. |
| `warptile-stripe` | `.wtl` `SuperTile` & `SuperTileView<B>`, `WHMD\x01` hoisted envelopes, `coitrees` `BoundaryIndex`, `.wtl.col` `DetachedColumn` + `RankCellOverlay`, `.wtl.ann` `AlleleAnnotationTable`, `SomaticPlane`, `WSYL` matmul, and `rayon` cascade kernels. |
| `warptile-catalog` | CAS `ManifestSnapshot`, V9 `WMDR` 2-level directory + `WALP`/`WCSP` metadata, `PutMode::Create` `.blob`/`.wtl` objects, durable `WWAL` `ShardedMemWal`, batched `StripeCompactor`, lazy LRU `SuperTileView` cache, Beacon v2 engine, GDPR shred scrub & GC. |
| `warptile-analytics` | Native analytics over `.wtl` tiles (`AnalyticsEngine`): linear/logistic/Firth/SPA/LOCO/SPACox/GxE GWAS, PRS, gene burden/SKAT/SKAT-O/ACAT-V/SBAT/STAAR-O/meta-analysis, PCA + OADP, KING relatedness, LD clump/prune/matrix, ROH, UPD, trios, sex-check, TR, methylation, somatic/CNA/COSMIC/PoN/SV-QTL, proband diagnostics. |
| `warptile-io` | `noodles` `VCFv4.2`–`v4.5` / `GVCF` / `BCFv2.2`, streaming `PGEN` & `BGEN v1.2`, `PAF+FASTA`, `rGFA`/`GAF`/native VG `.gbz`/`WGBZ\x01`, `8,192`-row streaming Arrow `RecordBatchReader`, and `plink2`-conformant `.pgen` writer. |
| `warptile-sql` | Read-only Apache `DataFusion` SQL `TableProvider` (`variants`, `annotations`, `subjects`, `genotypes`) with window/region pruning and `.wtl.ann` consequence-bitmap pushdown. |
| `warptile-cli` | `warptile` CLI binary (`clap`), cluster-aware mount/flock/lease locking, annotation & filter pipelines, `RO-Crate` run records, HTTP Beacon v2 server, and store orchestration. |
| `warptile-py` | Zero-copy PyO3 Arrow C Stream (`__arrow_c_stream__`) bindings for Polars, DuckDB, and PyArrow (`--features python`). |

## Verification Contract

Warptile enforces `#![forbid(unsafe_code)]`, strict Clippy lints (`all`, `pedantic`, `unwrap_used`,
`expect_used`, `panic`, `cast_possible_truncation`, `indexing_slicing` denied outside tests),
release `overflow-checks = true`, and a `< 650`-line file size gate (`scripts/check_file_size.sh`).

```bash
make dev        # Verify toolchain and fetch locked dependencies
make quality    # rustfmt check, clippy --all-targets -D warnings, <=649-line gate
make test-fast  # Unit tests for libraries and binaries
make ci-check   # quality + full workspace tests (proptest & differential oracle) + rustdoc -D warnings
make bench      # Quick Criterion smoke run across all benchmark suites
```

For all 32 open specifications (binary wire formats, filter grammar, and statistical methods), see
the [Documentation Hub](README.md#open-specifications).
