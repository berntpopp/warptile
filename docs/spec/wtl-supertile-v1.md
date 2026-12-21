# `.wtl` Super-Tile & Sidecar Binary Format Specification (v1)

All multi-byte wire integers are **little-endian**. Every embedded `croaring::Bitmap`
is serialized in the cross-platform **portable Roaring** format preceded by a
`u32` byte length (`warptile-stripe/src/wirefmt.rs`). Every file and standalone
sidecar is verified with IEEE CRC32 (`crc32fast`) checksums and uses explicit
fixed-width integers (`u16`/`u32`/`u64`) — never `usize` or signed `i32`.

Each `.wtl` Super-Tile covers one `64 kb` genomic / `rGFA`-snarl window
(`WindowId`, `WINDOW_SIZE_BP = 65_536`) and up to `MAX_STRIPES_PER_SUPERTILE = 256`
consecutive horizontal subject stripes (`SubjectStripeId = GlobalSubjectId >> 16`,
`STRIPE_WIDTH = 65_536` humans/stripe, `LocalSubjectId(u16)`).

## 1. Magic Headers & Wire Tags Registry

| Artifact / Codec | Magic / Tag | Crate & Module |
| --- | --- | --- |
| `.wtl` Super-Tile | `WTL1\x01\x00\x00\x00` (`MAGIC_WTL_V1`) | `warptile-stripe/src/supertile.rs` |
| Disjoint Somatic Partition | `WSOM\x01\x00\x00\x00` (`MAGIC_SOMATIC_V1`) | `warptile-stripe/src/somatic.rs` |
| Detached Sub-Column (`.wtl.col`) | `WCOL\x01\x00\x00\x00` (`MAGIC_COLUMN_V1`) | `warptile-stripe/src/columns.rs` |
| Sparse Cell Overlay | `WOVL\x01\x00\x00\x00` (`MAGIC_OVERLAY_V1`) | `warptile-stripe/src/columns.rs` |
| Annotation Table (`.wtl.ann`) | `WANN\x01\x00\x00\x00` (`MAGIC_ANNOTATION_V1`) | `warptile-stripe/src/annotation.rs` |
| Catalog MVCC Manifest | `WMNF\x01\x00\x00\x00` (`MAGIC_MANIFEST_V1`) | `warptile-catalog/src/manifest.rs` |
| Puffin Deletion Vector | `PFA1` (`MAGIC_PUFFIN_V1`) | `warptile-catalog/src/deletion_vectors.rs` |
| Standalone Codec Blocks | `WCMP` / `WRAR` / `WBSI` / `WSDP` / `WIDX` | `warptile-codec/src/{common_plane,rare_plane,callability_bsi,fsst}` |

## 2. Overall `.wtl` Super-Tile Layout

```text
+---------------------------------------------------------------+
| SuperTileHeader (64 bytes, magic "WTL1\x01\x00\x00\x00")      |
+---------------------------------------------------------------+
| BoundaryIndex (coitrees window-crossing surrogate directory)  |
+---------------------------------------------------------------+
| Allele Directory: allele_count x (AlleleUid 64 B, pos u32)    |
+---------------------------------------------------------------+
| Germline Sections: count (u32) + count x u32-len-prefixed     |
|   sparse (SubjectStripeId, ModalitySlot) ModalitySections     |
+---------------------------------------------------------------+
| Optional Disjoint Somatic Partition (iff FLAG_SOMATIC set):   |
|   "WSOM\x01\x00\x00\x00" | count (u32) | SomaticPlane*        |
+---------------------------------------------------------------+
| body_crc32 (u32 LE, IEEE CRC32 over bytes 64..file_len-4)     |
+---------------------------------------------------------------+
```

### Fixed 64-Byte `SuperTileHeader` (`WTL_HEADER_LEN = 64`)

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `MAGIC_WTL_V1` (`WTL1\x01\x00\x00\x00`) |
| `8` | `2` | `contig_id` | `ContigId(u16)` |
| `10` | `2` | `flags` | bit `0`: `FLAG_SOMATIC` (`0x0001`); bit `1`: `FLAG_HETEROPLASMY` (`0x0002`); other bits `0` |
| `12` | `4` | `window_idx` | `64 kb` window index (`start = window_idx * 65536`) |
| `16` | `4` | `stripe_group` | `SubjectStripeId / 256` |
| `20` | `2` | `stripe_count` | Distinct active stripes in this tile (`<= 256`) |
| `22` | `2` | `boundary_surrogate_count` | Number of entries in `BoundaryIndex` |
| `24` | `4` | `allele_count` | Unique `AlleleUid`s indexed in this window |
| `28` | `4` | `header_crc32` | IEEE CRC32 over header bytes `0..28` |
| `32` | `32` | `reserved` | Strictly zero-filled (`[0; 32]`, verified on decode) |

## 3. Boundary-Crossing Surrogate Directory (`BoundaryIndex`)

Multi-base variants or deletions spanning multiple `64 kb` windows register a
surrogate in **every** overlapped window via `register_spanning_variant`,
eliminating leftward lookback scans (`crates/warptile-stripe/src/boundary.rs`).

Wire form: `window (contig: u16, window_idx: u32) | count: u32 | count × BoundarySurrogate`
(`SURROGATE_WIRE_LEN = 77` bytes each; standalone `BoundaryIndex::encode`
appends a trailing `u32` CRC32):

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `4` | `start_0based` | Inclusive 0-based start of full allele span |
| `4` | `4` | `end_0based_excl` | Exclusive 0-based end of full allele span |
| `8` | `4` | `origin_window_idx` | Origin `window_idx` on host contig |
| `12` | `64` | `allele_uid` | Fixed 64-byte `AlleleUid` (`coord_system \| sort_key \| vrs_digest`) |
| `76` | `1` | `is_spanning_del` | `0` or `1` (`true` if upstream deletion producing `*`) |

On decode, entries are indexed into `coitrees::COITree<BoundarySurrogate, u32>`
for fast `query_point` / `query_interval` overlap lookup.

## 4. Allele Directory & Sparse Germline `ModalitySection`s

The allele directory stores `header.allele_count` entries of
`TileAllele { uid: [u8; 64], pos_0based: u32 }` (`68` bytes each).

Germline sections follow as `section_count (u32)` followed by `u32`-length-prefixed
`ModalitySection` payloads ordered by `(SubjectStripeId, ModalitySlot)`.
**Zero bytes** are emitted for any `(stripe, modality)` whose `AssayScope` does
not intersect `WindowId`. Each `ModalitySection` (`section.rs`) encodes:

1. **Identity & Scope**: `stripe (u32) | modality (u8, 0..=7) | scope_count (u32) | scope_count × (start: u32, end: u32) | site_qc_fail (Roaring bitmap of failing window offsets)`.
2. **Complement-Polarity BSI `CallabilityPlane`** (`callability.rs`):
   - `window (6 B) | active (Roaring) | 16 × CallabilitySubBlock` (`SUBBLOCK_BP = 4096`).
   - Each 2-bit `CallabilityBand` (`0..=3`) splits into `slice0` and `slice1`.
     Each sub-block stores both checkpoints as `PolarBitmap (is_complement: u8, stored: Roaring)`
     — flipping `is_complement = 1` whenever `slice.popcnt() > active.popcnt() / 2`
     so both high-coverage (`95%+`) and low-mappability (`<5%`) regions store
     only sparse bitmaps — followed by `delta_count (u32) | delta_count × (offset_in_block: u16, slice0_xor: Roaring, slice1_xor: Roaring)`.
   - Standalone `warptile-codec` provides the companion `ComplementBsiWindow`
     (`WBSI`) and `SpanningDeletionPlane` (`WSDP`) wire codecs.
3. **Offset-Indexed `SitePlane` Directory & Payloads** (`planes.rs`):
   - `site_count (u32) | site_count × (allele_idx: u32, kind: u8, encoding: u8, offset: u32, len: u32) | payload_bytes (u32-prefixed)`.
   - **Common Plane (`kind = 0`, `k_stripe >= 512`)**: auto-selects minimum wire
     size per site among `0 = Roaring` (portable Roaring), `1 = LdDiffList`
     (varint-gap XOR against the previous in-block common site; `warptile-codec`
     `WCMP` searches a 16-site anchor window), and `2 = PbwtRunLength`
     (block-resetting every `PBWT_BLOCK_SITES = 32` sites), followed by portable
     Roaring `HOM_ALT`, `PHASE`, and `PASS` bitmaps.
   - **Rare Plane (`kind = 1`, `k_stripe < 512`, `encoding = 0xFF`)**:
     `n (u16) | n × LocalSubjectId (u16) | ceil(n/8) HOM_ALT | ceil(n/8) PHASE | ceil(n/8) PASS | has_gq (u8) | optional ceil(n/2) packed 4-bit GQ nibbles`.
     (Standalone `warptile-codec` `RarePlaneCodec` packs rare sites into
     `< 32 KiB` offset-indexed mini-blocks tagged `WRAR`.)
4. **Spanning Deletions (`*`)**: `star_count (u32) | star_count × (pos_0based: u32, star_het: Roaring, star_hom: Roaring)`.
5. **Ploidy Exceptions**: `ploidy_count (u32) | ploidy_count × (local: u16, start: u32, end: u32, copy_count: u8 ∈ {0, 1, 2})`.
6. **Sub-Threshold `ALT` Witnesses** (`GT == 0/0`, `AD_alt >= 2 || VAF >= 300 bps`):
   `witness_count (u32) | witness_count × (local: u16, allele_uid: 64 B, contig: u16, pos: u32, ad_alt: u16, dp: u16, vaf_bps: u16)` (`78` bytes each).
7. **Targeted Resolution Masks**: `targeted_count (u32) | targeted_count × (pos: u32, resolved: Roaring)`.
8. **Optional `chrM` Heteroplasmy** (present iff `FLAG_HETEROPLASMY` is set):
   `count (u32) | count × (allele_idx: u32, local: u16, LogHeteroplasmy: u8)`.

## 5. Physically Disjoint Somatic Partition (`WSOM\x01`)

Present iff `FLAG_SOMATIC` is set; never consulted during germline `AC`/`AN`
aggregation (`crates/warptile-stripe/src/somatic.rs`):

`MAGIC_SOMATIC_V1 (8 B) | plane_count (u32) | plane_count × SomaticPlane`

Each `SomaticPlane` encodes:
`stripe (u32) | modality (u8) | allele_idx (u32) | entry_count (u32) | entry_count × (local: u16, LogMicroVaf: u8 ∈ 1..=255)`
with strictly ascending `LocalSubjectId`s (`LogMicroVaf` covers `[0.01%, 100%]`).

## 6. Detached `.wtl.col` Sub-Columns & `RankCellOverlay`

Implemented in `crates/warptile-stripe/src/columns.rs`. Cells use canonical
offset `cell_offset(allele_row, local) = (allele_row << 16) | local` and resolve
values in `O(1)`/`O(log n)` via `values[coverage.rank(offset) - 1]`, enabling
zero-copy column swaps without rewriting `GT`/`LAD`/`LPL`:

- **`DetachedColumn` (`.wtl.col`)**:
  `MAGIC_COLUMN_V1 (8 B) | field_id (u32) | kind (u8 ∈ 1..=7) | generation (u64) | window (6 B) | stripe (u32) | coverage (Roaring) | values (tag u8, count u32, dense typed data) | crc32 (u32)`.
  Kinds: `1 = Filter (Bytes)`, `2 = Gq (U8)`, `3 = Dp (U32)`, `4 = Vaf (F32)`,
  `5 = M5mC (U8)`, `6 = M5hmC (U8)`, `7 = CustomBytes (Bytes)`.
- **`RankCellOverlay`**:
  `MAGIC_OVERLAY_V1 (8 B) | field_id (u32) | generation (u64) | coverage (Roaring) | count (u32) | count × (u32-len-prefixed bytes) | crc32 (u32)`.

## 7. Co-Partitioned `AlleleAnnotationTable` (`.wtl.ann`)

Implemented in `crates/warptile-stripe/src/annotation.rs`. Stores one row per
unique `AlleleUid` in a `64 kb` window, nine `ConsequenceClass` Roaring bitmaps
(`Missense`, `LossOfFunction`, `Synonymous`, `Splice`, `Intronic`, `Intergenic`,
`Regulatory`, `Structural`, `RepeatExpansion`), and swappable detached string
columns (`field_id >= FieldId::ANNOTATION_BASE = 1024`):

`MAGIC_ANNOTATION_V1 (8 B) | window (6 B) | row_count (u32) | row_count × (allele_uid: 64 B, consequence_bits: u16) | 9 × Roaring consequence_bitmap | col_count (u32) | col_count × (field_id: u32, generation: u64, row_count × u32-len-prefixed UTF-8) | crc32 (u32)`.

## 8. Three-Factor Callability & 8-KiB L1 `ANDNOT` Cascade

Implemented in `crates/warptile-stripe/src/{bitset,cascade}.rs`. Each stripe
mask is `StripeBitset([u64; 1024])` (`8,192` bytes, fitting directly in L1 data
cache). For each modality $m$ in `PrecedenceOrder`:

$$\text{Callable}(m) = \text{AssayScope}_m \land \text{SampleRefPass}_m \land \text{TechMappabilityAndSitePass}_m \land \text{TargetedResolutionPass}_m$$

$$\text{effective}_m = (\text{Callable}(m) \land \text{cohort\_mask}) \land \neg\text{claimed}, \qquad \text{claimed} \leftarrow \text{claimed} \lor \text{effective}_m$$

This guarantees $\le 1$ genotype per human, automatic per-locus dropout
fallback, `PAR`/`non-PAR` sex-karyotype + `PloidyException` ploidy accounting,
exact `an_non_star + star_ac == an_total_with_star`, and pairwise cross-modality
concordance matrices.

## 9. Catalog MVCC Companion Objects

- **Manifest (`WMNF\x01`)** (`warptile-catalog/src/manifest.rs`):
  `MAGIC_MANIFEST_V1 (8 B) | seq (u64) | epoch (u16) | reserved (u16) | created_at_epoch_ms (u64) | body_len (u64) | canonical JSON body | crc32 (u32)`.
- **Stripe MVCC Vectors (`StripeMvccVector`)** (`warptile-catalog/src/deletion_vectors.rs`):
  bodies `< 1024` bytes embed inline (`'I' | body | crc32`); bodies `>= 1024`
  bytes write standalone Puffin blobs (`PFA1 | body | body_len (u32) | crc32 (u32) | flags (u32) | PFA1`).
  When `tombstoned / registered >= 0.05`, `StripeCompactor` rewrites only the
  target stripe, purges tombstones, and re-splits Common (`>= 512`) vs Rare
  (`< 512`) alleles.
