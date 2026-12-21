# Warptile

**Warptile** (`warptile`) is an open-standards Rust storage and query engine
designed for billion-sample genomic variant (VCF/GVCF/BCF) and pangenome data
($N = 10^9$ subjects, $C = 3\text{–}5 \times 10^9$ multi-technology callsets and
*de novo* assemblies).

## Three-Axis MVCC Architecture

```mermaid
flowchart TB
    subgraph Ingest["Open-Standards Ingest (warptile-io)"]
        VCF["VCFv4.2-v4.5 / GVCF / BCFv2.2 (noodles)"]
        ASM["PAF / GAF de novo Assemblies (cg:Z: CIGAR)"]
        RGFA["rGFA / GBZ Pangenome Walks & Novel Seq (VRS)"]
    end

    subgraph Axis1["Axis 1 — Immutable Capsules (.warp / .blob, WiscKey Tier)"]
        WARP[".warp v1 Capsules (Lossless Clinical & Quantized Biobank)"]
        HDR["SHA-256 HeaderTemplateStore & Provenance Diff"]
        C4GH["Crypt4GH-Compatible ChaCha20-Poly1305 (GDPR Shred)"]
        PACK[".blob Packs (64 Capsules / Single-IOP GetRange)"]
        DIFF["Streaming CapsuleDiffer O(|Ev1| + |Ev2|)"]
    end

    subgraph Catalog["Atomic MVCC Catalog & Compaction (warptile-catalog)"]
        MNF["ManifestSnapshot (WMNF CAS via object_store)"]
        WAL["ShardedMemWal (WWAL per Window x Stripe)"]
        DV["StripeMvccVector (Inline <1 KiB / Puffin PFA1)"]
        COMP["5%-Tombstone StripeCompactor (Single-Stripe Rewrite)"]
    end

    subgraph Axis2["Axis 2 — Locus-Major Super-Tiles (.wtl, Hot Query Tier)"]
        WTL[".wtl v1 Super-Tiles (64 kb Window x <=256 Stripes)"]
        COI["coitrees BoundarySurrogate Directory (Zero Lookback)"]
        PLANES["Common (>=512: PBWT/LD/Roaring) vs Rare (<512: MiniBlocks)"]
        COL["Detached .wtl.col Sub-Columns & RankCellOverlay"]
        ANN["Co-Partitioned .wtl.ann AlleleAnnotationTable"]
    end

    subgraph Axis3["Axis 3 — Complement-BSI AN & L1 Cascade (warptile-stripe)"]
        BSI["Complement-Polarity 4-Band BSI (16 x 4 kb + XOR Deltas)"]
        STAR["SpanningDeletion (*) & PAR/non-PAR Ploidy"]
        L1["8-KiB L1 StripeBitset ANDNOT Precedence Cascade"]
        SOM["Physically Disjoint Somatic Partition (WSOM)"]
    end

    subgraph Export["Query & Export Surface"]
        ANOUT["Exact AC / AN_NON_STAR / STAR_AC / Concordance"]
        ARROW["Apache Arrow RecordBatch (Consequence Pushdown)"]
        PGEN["PLINK 2 .pgen Sparse Difflist + .pvar / .psam"]
        VCFOUT["Lossless VCFv4.5 / BCFv2.2 & Cohort Summary"]
    end

    VCF --> WARP
    ASM --> WARP
    RGFA --> WARP
    WARP --- HDR
    WARP --- C4GH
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
    PLANES --> ARROW
    ANN --> ARROW
    PLANES --> PGEN
    WARP --> VCFOUT
    ANOUT --> VCFOUT
```

- **Axis 1 — Immutable Callset & Assembly Capsules (`.warp`, WiscKey Blob Tier)**:
  Self-contained `CallsetId(u64)` capsules packed up to `64` per `.blob` pack
  (`WPBL\x01`) for single-IOP `GetRange` reads, seekable Zstd contig groups,
  SHA-256 deduplicated `VcfHeaderTemplate`s, `Crypt4GH`-compatible 64-KiB
  segmented `ChaCha20-Poly1305` envelopes for instant GDPR crypto-shredding,
  `LosslessClinical` & `QuantizedBiobank` modes, `PafGafAssemblyCapsule`
  (`AssemblyCapsule`), and an $O(|E_{v1}| + |E_{v2}|)$ streaming `CapsuleDiffer`.
- **Axis 2 — Locus-Major `SubjectStripe` Super-Tiles (`.wtl`, Hot Query Tier)**:
  `SubjectStripeId = GlobalSubjectId >> 16` ($W = 65{,}536$ humans/stripe,
  `LocalSubjectId(u16)`), sparse `ModalitySlot(0..=7)` writing `0` bytes outside
  `AssayScope`, `64 kb` genomic / `rGFA`-snarl windows × up to `256` stripes,
  `coitrees` boundary-crossing surrogates (zero leftward lookback), Super-Tile-local
  Common (`k_stripe >= 512`: PBWT RLE / single-hop LD-difflist / Roaring) vs.
  Rare (`k_stripe < 512`: `< 32 KiB` offset-indexed mini-blocks) split,
  `SubthresholdAltWitness`, detached `FieldId(u32)` `.wtl.col` sub-columns and
  `RankCellOverlay`s, and co-partitioned `.wtl.ann` `AlleleAnnotationTable`s.
- **Axis 3 — Complement-Polarity BSI `AN`, Spanning Deletions (`*`) & Ploidy**:
  Window-clipped 4-band callability stored as complement-polarity Roaring
  bitplanes with per-subblock `is_complement` polarity flips, `16 × 4 kb`
  checkpoints + sparse XOR deltas, `SpanningDeletion (*)` planes (`star_het`,
  `star_hom`), `PAR`/`non-PAR` sex-karyotype rules, sparse `PloidyException`,
  `chrM` `LogHeteroplasmy`, a physically disjoint Somatic partition (`WSOM\x01`),
  and an 8-KiB L1-cache `StripeBitset` bitwise `ANDNOT` precedence cascade.

## Workspace Crates

| Crate | Responsibility |
| --- | --- |
| `warptile-core` | Fixed-width wire newtypes, GA4GH VRS `sha512t24u` `AlleleUid`, `VCFv4.5` `LAA`/`LAD`/`LPL`, panic-free `WireWriter`/`WireCursor`, core traits |
| `warptile-codec` | 3-byte `AlleleSnvCodec`, `EpochDeltaStream`, pure-Rust FSST + `IndelDictionaryCodec`, PBWT/LD-difflist/Roaring Common Plane, Rare `< 32 KiB` mini-blocks + `WitnessPlane`, `ComplementBsiWindow`, `SpanningDeletionPlane` |
| `warptile-capsule` | `.warp` v1 reader/writer (`LosslessClinical` & `QuantizedBiobank`), `HeaderTemplateStore`, `ChaCha20EnvelopeCryptor`, `PafGafAssemblyCapsule`, streaming `CapsuleDiffer` |
| `warptile-stripe` | `.wtl` v1 `SuperTile`, `coitrees` `BoundaryIndex`, detached `FieldId` `.wtl.col` + `RankCellOverlay`, `.wtl.ann` `AlleleAnnotationTable`, `SomaticPlane`, 8-KiB L1 `ANDNOT` cascade & `StripeCascadeBenchUnit` |
| `warptile-catalog` | Atomic CAS `ManifestSnapshot` (`object_store` / `SlateDB`-ready `CatalogKvStore`), `.blob` packs, inline/Puffin `StripeMvccVector`, `ShardedMemWal`, 5%-tombstone `StripeCompactor`, `WarptileEngine` |
| `warptile-io` | `noodles` VCFv4.2–v4.5 / GVCF / BCFv2.2 ingest & lossless/cohort export, `rGFA`/`GAF` snarl/walk mapper, Apache Arrow `RecordBatch` projection, PLINK 2 `.pgen` sparse `difflist` writer |
| `warptile-cli` | `warptile` CLI binary implementing all 11 operational subcommands |

## CLI Quickstart (11 Subcommands)

Run `cargo run -p warptile-cli -- <subcommand> --help` for full option details.

| Subcommand | Purpose |
| --- | --- |
| `init` | Bootstrap a local Warptile MVCC store directory |
| `ingest` | Ingest VCF/GVCF/BCF (or `rGFA`/`GAF`) into `.warp`/`.blob` and `WarptileEngine` |
| `replace` | Atomically replace callset `v1 -> v2` via streaming `CapsuleDiffer` |
| `delete` | GDPR tombstone deletion of a callset or subject (`--shred-subject`) |
| `query` | Query allele carriers, sub-threshold `0/0` mosaicism witnesses, or consequence-filtered alleles |
| `an` | Compute Three-Factor `AC` / `AN_NON_STAR` / `STAR_AC` summary and cross-tech concordance |
| `annotate` | Attach or update `ConsequenceClass` annotations on `AlleleUid`s |
| `export` | Export `vcf`, `bcf`, `arrow-json`, or PLINK 2 `pgen` (`.pgen`/`.pvar`/`.psam`) |
| `compact` | Run single-stripe compaction for eligible (`>= 5%` tombstone) or targeted stripes |
| `inspect` | Print MVCC manifest snapshot sequence, stripe statistics, callset count, and `.blob` packs |
| `bench` | Execute an in-process `StripeCascadeBenchUnit` multi-stripe cascade micro-summary |

Example workflow:

```bash
STORE=/tmp/warptile-demo

# 1. Initialize store and inspect initial MVCC manifest
warptile init --store "$STORE"
warptile inspect --store "$STORE"

# 2. Ingest a callset, replace v1 -> v2, annotate, and query AN / carriers
warptile ingest --store "$STORE" --input sample_v1.vcf --subject 1 --modality hifi-wgs
warptile replace --store "$STORE" --old-callset 1 --input sample_v2.vcf
warptile annotate --store "$STORE" --allele-uid <64-byte-hex> --consequence missense
warptile an --store "$STORE" --contig 1 --pos 100000 --allele-uid <64-byte-hex>
warptile query --store "$STORE" --contig 1 --pos 100000 --allele-uid <64-byte-hex>

# 3. Export cohort views (VCF, BCF, Arrow JSON, PLINK 2 .pgen)
warptile export --store "$STORE" --format vcf --output cohort.vcf
warptile export --store "$STORE" --format bcf --output cohort.bcf
warptile export --store "$STORE" --format arrow-json --output cohort.arrow.json
warptile export --store "$STORE" --format pgen --output cohort_plink

# 4. GDPR delete/shred, 5%-threshold single-stripe compaction, and cascade bench
warptile delete --store "$STORE" --callset 2 --shred-subject
warptile compact --store "$STORE"
warptile bench --stripes 15259 --modalities 4
```

## Verification Contract

All workspace crates target **Rust Edition 2024** with `#![forbid(unsafe_code)]`,
strict `clippy::all` + `clippy::pedantic` + denied `unwrap`/`expect`/`panic`/
indexing/truncation in non-test code, explicit fixed-width wire types, IEEE
CRC32 framing, and a `< 650` physical-line gate (`scripts/check_file_size.sh`).

```bash
make dev        # Verify toolchain and fetch locked dependencies
make quality    # rustfmt check, clippy --all-targets -D warnings, <=649-line gate
make test-fast  # Unit tests for libraries and binaries
make ci-check   # quality + full workspace tests (incl. proptest & differential oracle) + rustdoc -D warnings
make bench      # Quick Criterion smoke run across all benchmark suites
```

## Criterion Benchmark Suites

```bash
# Quick smoke run across codec, capsule, and billion-subject cascade suites
cargo bench -p warptile-codec --bench sfs_postings -- --quick
cargo bench -p warptile-capsule --bench capsule_differ -- --quick
cargo bench -p warptile-stripe --bench billion_subject_cascade -- --quick

# Full Criterion statistical sampling (omit -- --quick)
cargo bench -p warptile-codec --bench sfs_postings
cargo bench -p warptile-capsule --bench capsule_differ
cargo bench -p warptile-stripe --bench billion_subject_cascade
```

- `sfs_postings`: SFS compression ratios (`bytes/carrier`) and encode/decode
  throughput across Singleton (`k=1`), Ultra-Rare (`k=10`), Rare (`k=250`),
  Common LD-correlated (`k=2,000`), and Common dense (`k≈20,000`, PBWT/LD/Roaring);
  3-byte `AlleleSnvCodec`; `EpochDeltaStream`; pure-Rust FSST DNA indels; and
  `ComplementBsiWindow::callable_bitmap_at` (`is_complement` polarity flip).
- `capsule_differ`: $O(|E_{v1}| + |E_{v2}|)$ `CapsuleDiffer::diff_replace`,
  `diff_delete`, and streaming `diff_readers` at `1,000` and `10,000` records
  (`1%` mutated) plus `.warp` v1 `LosslessClinical` vs `QuantizedBiobank` I/O.
- `billion_subject_cascade`: single-stripe (`65,536` humans) L1 cascade,
  `SuperTile::query_locus_an` Complement-BSI + cascade, and full `15,259`-stripe
  (**`1,000,013,824` humans**, $N = 10^9$) multi-tech `ANDNOT` cascade runs.

## Binary Format Specifications

- [`.warp` Capsule & `.blob` Pack Format v1](docs/spec/warp-capsule-v1.md)
- [`.wtl` Super-Tile & Sidecar Format v1](docs/spec/wtl-supertile-v1.md)
