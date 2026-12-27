# `.wtl` Super-Tile, Sidecar & Partitioned Catalog Binary Format Specification (v1)

All multi-byte wire integers are **little-endian** (except `LocusAnchor::sort_key`
inside 64-byte `AlleleUid`s and standalone `warptile-codec` `AlleleSnvCodec`
keys). Wire layouts use explicit fixed-width types (`u16`/`u32`/`u64`) — never
`usize` or signed `i32`. Every `croaring::Bitmap` is serialized in the
cross-platform **portable Roaring** format:

- **Container & sidecar fields** (`warptile-stripe/src/wirefmt.rs`,
  `warptile-catalog/src/deletion_vectors.rs`) prefix each portable Roaring
  payload with a **`u32` LE byte length**.
- **Embedded `warptile-codec` bitplanes** (`WBS*`, `WSDP`, `WCMP` subset planes;
  `warptile-codec/src/wire_ext.rs`) run-optimize and prefix each portable
  Roaring payload with an **unsigned LEB128 varint byte length**.

Every `.wtl` Super-Tile covers one `64 kb` linear or `GRAPH_CONTIG` (`0xFFFF`)
window (`WindowId { contig: ContigId(u16), window_idx: u32 }`,
`WINDOW_SIZE_BP = 65_536`) and up to `MAX_STRIPES_PER_SUPERTILE = 256`
consecutive horizontal subject stripes (`SubjectStripeId = GlobalSubjectId >> 16`,
`STRIPE_WIDTH = 65_536` humans/stripe, `LocalSubjectId(u16)`).

## 1. Magic Headers & Wire Tags Registry

| Artifact / Codec | Magic / Tag | Width | Crate & Module |
| --- | --- | --- | --- |
| `.wtl` Super-Tile Header | `WTL1\x01\x00\x00\x00` (`MAGIC_WTL_V1`) | `8 B` | `warptile-stripe/src/supertile.rs` |
| `.wtl` Section-Offset TOC | `WTOC` (`TOC_TAG`) | `4 B` | `warptile-stripe/src/supertile_toc.rs` |
| Modality Site-Planes Container | `WSTP` (`SITES_WIRE_TAG`) | `4 B` | `warptile-stripe/src/planes.rs` |
| Disjoint Somatic Partition | `WSOM\x01\x00\x00\x00` (`MAGIC_SOMATIC_V1`) | `8 B` | `warptile-stripe/src/somatic.rs` |
| Detached Sub-Column (`.wtl.col`) | `WCOL\x01\x00\x00\x00` (`MAGIC_COLUMN_V1`) | `8 B` | `warptile-stripe/src/columns.rs` |
| Sparse Rank Cell Overlay | `WOVL\x01\x00\x00\x00` (`MAGIC_OVERLAY_V1`) | `8 B` | `warptile-stripe/src/columns.rs` |
| Tile Auxiliary Fidelity Cell | `WAUX\x04\x00\x00\x00` (`MAGIC_TILE_AUX_V4`; `\x01`..`\x03` read only) | `8 B` | `warptile-catalog/src/{tile_aux,tile_aux_wire,tile_aux_wire_v4}.rs` |
| Detached Dosage Column | `WDSG\x01\x00\x00\x00` (`MAGIC_DOSAGE_COL_V1`) | `8 B` | `warptile-stripe/src/dosage_column.rs` |
| Phase Block | `WPHS` ([separate document](wtl-phase-v1.md)) | `4 B` | `warptile-codec/src/phase_plane.rs` |
| Section Sub-TOC | `WSEC` (`SECTION_SUBTOC_TAG`) | `4 B` | `warptile-stripe/src/range_read.rs` |
| Compressed Plane Block | `WZB\x01` (`PLANE_BLOCK_ZSTD_MAGIC` + version) | `4 B` | `warptile-codec/src/zstd_block.rs` |
| Annotation Table (`.wtl.ann`) | `WANN\x01\x00\x00\x00` (`MAGIC_ANNOTATION_V1`) | `8 B` | `warptile-stripe/src/annotation.rs` |
| Root MVCC Catalog Manifest | `WMNF\x01\x00\x00\x00` (`MAGIC_MANIFEST_V1`) | `8 B` | `warptile-catalog/src/manifest.rs` |
| Catalog KV Partition (`.kvp`) | `WKVP\x01\x00\x00\x00` (`MAGIC_KV_PARTITION_V1`) | `8 B` | `warptile-catalog/src/{frame,partitions}.rs` |
| Window Count Summary (`.wsum`) | `WSUM\x04\x00\x00\x00` ([separate document](wsum-v4.md)); `\x01`..`\x03` read only | `8 B` | `warptile-catalog/src/window_summary_wire.rs` |
| CLI Site Table (`alleles.wmeta`) | `WMTA\x04\x00\x00\x00`, a list of files `alleles/*.wmeta` with `WMTA\x03\x00\x00\x00` (`\x01` to `\x03` read only in its place) | `8 B` | `warptile-cli/src/store_sites.rs`, `store_sites/parts.rs` |
| Object-Store KV Value Frame | `WKV1` (`MAGIC_KV_VALUE_V1`) | `4 B` | `warptile-catalog/src/kv.rs` |
| Puffin / Inline MVCC Vector | `PFA1` (`MAGIC_PUFFIN_V1`) / `'I'` (`0x49`) | `4 B` / `1 B` | `warptile-catalog/src/deletion_vectors.rs` |
| Codec Plane Blocks | `WCMP` / `WRAR` / `WWIT` / `WBS3` / `WBS4` / `WBS5` (`WBS2`, `WBSI` read only) / `WSD2` (`WSDP` read only) / `WIDX` | `4 B` | `warptile-codec/src/{common_plane,rare_plane,callability_bsi,fsst}` |

## 2. `.wtl` Layout, `WTOC` Directory & Zero-Copy `SuperTileView<B>`

```text
+-------------------------------------------------------------------+
| SuperTileHeader (64 B, magic "WTL1\x01\x00\x00\x00", header_crc32)|
+-------------------------------------------------------------------+
| WTOC Section-Offset Table of Contents (32 B, tag "WTOC")          |
+-------------------------------------------------------------------+
| BoundaryIndex (window-crossing surrogate records, 77 B/entry)     |
+-------------------------------------------------------------------+
| SoA AlleleUid Directory (hoisted CoordSystemDigest + columns)     |
+-------------------------------------------------------------------+
| Section-Offset Directory: section_count x SectionDirEntry (16 B)  |
+-------------------------------------------------------------------+
| Contiguous Sparse (SubjectStripeId, ModalitySlot) Section Payloads|
+-------------------------------------------------------------------+
| Optional Disjoint Somatic Partition (iff FLAG_SOMATIC = 0x0001):  |
|   "WSOM\x01\x00\x00\x00" | plane_count (u32) | SomaticPlane*      |
+-------------------------------------------------------------------+
| body_crc32 (u32 LE, IEEE CRC32 over bytes 64..file_len-4)         |
+-------------------------------------------------------------------+
```

### 2.1 Fixed 64-Byte `SuperTileHeader` (`WTL_HEADER_LEN = 64`)

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `MAGIC_WTL_V1` (`WTL1\x01\x00\x00\x00`) |
| `8` | `2` | `contig_id` | `ContigId(u16)` (`0xFFFF` for `GRAPH_CONTIG`) |
| `10` | `2` | `flags` | `FLAG_SOMATIC` (`0x0001`), `FLAG_HETEROPLASMY` (`0x0002`), `FLAG_SECTION_SUBTOC` (`0x0004`), `FLAG_PHASE` (`0x0008`, see [phase](wtl-phase-v1.md)), `FLAG_STAR_PLOIDY` (`0x0010`), `FLAG_OWN_CALLS` (`0x0020`), `FLAG_HAPLOTYPES` (`0x0040`, some `WCMP` blocks have encoding 3); bits `7..16` must be `0` |
| `12` | `4` | `window_idx` | `64 kb` window index (`start = window_idx * 65536`) |
| `16` | `4` | `stripe_group` | `SubjectStripeId / 256` (`u32`) |
| `20` | `2` | `stripe_count` | Distinct active stripes in this tile (`u16`, `<= 256`) |
| `22` | `2` | `boundary_surrogate_count` | Surrogate count in `BoundaryIndex` (`u16`) |
| `24` | `4` | `allele_count` | Unique `AlleleUid`s indexed in this window (`u32`) |
| `28` | `4` | `header_crc32` | IEEE CRC32 over header bytes `0..28` |
| `32` | `32` | `reserved` | Strictly zero-filled (`[0_u8; 32]`, non-zero rejected) |

### 2.2 32-Byte `WTOC` Body Table of Contents (`TOC_WIRE_LEN = 32`, file bytes `64..96`)

| Rel. Offset | File Offset | Size | Field | Description |
| --- | --- | --- | --- | --- |
| `0` | `64` | `4` | `toc_tag` | `WTOC` (`TOC_TAG`) |
| `4` | `68` | `2` | `toc_flags` | `TOC_UNIFORM_COORD` (`0x0001`), `TOC_POS_SORTED` (`0x0002`), `TOC_VRS_SORTED` (`0x0004`), `TOC_PACKED_ALLELES` (`0x0008`); bits `4..16` must be `0` |
| `6` | `70` | `2` | `section_count` | Number of sparse `(stripe, modality)` germline sections (`u16`) |
| `8` | `72` | `4` | `boundary_offset` | Absolute file offset of `BoundaryIndex` (`96_u32`) |
| `12` | `76` | `4` | `boundary_len` | Byte length of `BoundaryIndex` (`u32`) |
| `16` | `80` | `4` | `allele_dir_offset` | Absolute file offset of `SoA` allele directory (`== boundary_offset + boundary_len`) |
| `20` | `84` | `4` | `allele_dir_len` | Byte length of `SoA` allele directory (`u32`) |
| `24` | `88` | `4` | `section_dir_offset` | Absolute file offset of section directory (`== allele_dir_offset + allele_dir_len`) |
| `28` | `92` | `4` | `somatic_offset` | Absolute file offset of `WSOM` partition if `FLAG_SOMATIC` is set; strictly `0` otherwise |

### 2.3 Fixed-Stride Section-Offset Directory & `SuperTileView<B>`

At `section_dir_offset`, `section_count` fixed 16-byte `SectionDirEntry` records
(`SECTION_DIR_ENTRY_LEN = 16`) index every present germline `ModalitySection` in
strictly ascending `(stripe.0, modality.as_u8())` order:

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `4` | `stripe` | `SubjectStripeId(u32)` (must belong to `header.stripe_group`) |
| `4` | `1` | `modality` | `ModalitySlot(u8)` (`0..=7`) |
| `5` | `3` | `reserved` | `[0_u8; 3]` (verified zero) |
| `8` | `4` | `file_offset` | Absolute byte offset from `.wtl` byte `0` (`u32`) |
| `12` | `4` | `byte_len` | Serialized `ModalitySection` byte length (`u32`) |

Section payloads begin contiguously at
`sections_data_start = section_dir_offset + section_count * 16` and end at
`somatic_offset` (when `FLAG_SOMATIC` is set) or `body_end = file_len - 4`.
**Zero bytes** are emitted for any `(stripe, modality)` whose `AssayScope` misses
`WindowId`.

`SuperTileView<B>` (`supertile_view.rs`, generic over `&[u8]`, `Vec<u8>`,
`Arc<[u8]>`, or `bytes::Bytes`) validates `SuperTileHeader` + `WTOC` in $O(1)$
(`open_trusted` skips re-hashing `body_crc32` on cached/verified `Bytes` pages)
without allocating directory vectors. Single-locus queries (`query_locus_counts`,
`query_locus_an`) binary-search the on-wire `SoA` columns in $O(\log A)$ and the
16-byte section directory in $O(\log S)$, slicing only the queried stripe's
modalities and lazily decoding only the touched `4 kb` callability sub-block and
target `WCMP`/`WRAR` genotype block.

### 2.4 Section Sub-TOC (`WSEC`)

When `FLAG_SECTION_SUBTOC` is set, which the writer always does, every germline
section starts with these 32 bytes, so that a range reader can fetch single parts.
Offsets are relative to the start of the section, sub-TOC included. Tiles without
the flag have no sub-TOC and start directly with Section 5.

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `4` | `tag` | `WSEC` |
| `4` | `1` | `version` | `1` |
| `5` | `3` | `reserved` | `0` |
| `8` | `8` | `callability_off`, `callability_len` | Item 3 of Section 5; `callability_off >= 32` |
| `16` | `8` | `sites_off`, `sites_len` | Item 4 of Section 5, length prefix included |
| `24` | `8` | `tail_off`, `tail_len` | Items 5 to 8 of Section 5; a [phase block](wtl-phase-v1.md) may follow |

All fields are `u32`. The three parts are contiguous in this order; items 1 and 2 of
Section 5 lie between the sub-TOC and `callability_off`. If `FLAG_PHASE` is set, the bytes
of the section after `tail_off + tail_len`, if any, are a [`WPHS` block](wtl-phase-v1.md);
without the flag there must be none. `byte_len` of the section directory includes them.

## 3. Slim `16 B` `COITree` Boundary Surrogate Directory (`BoundaryIndex`)

Multi-base alleles and deletions spanning multiple `64 kb` windows register a
`BoundarySurrogate` in **every** overlapped window via
`register_spanning_variant` (`crates/warptile-stripe/src/boundary.rs`),
eliminating leftward lookback scans.

Wire layout inside `.wtl`:
`window (contig: u16, window_idx: u32) | count: u32 | count × BoundarySurrogate`
(`SURROGATE_WIRE_LEN = 77` bytes each, sorted and deduplicated; standalone
`BoundaryIndex::encode` appends a trailing `u32` CRC32):

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `4` | `start_0based` | Inclusive 0-based start of full allele span (`u32`) |
| `4` | `4` | `end_0based_excl` | Exclusive 0-based end (`u32`, `end - 1 <= i32::MAX`) |
| `8` | `4` | `origin_window_idx` | Origin `window_idx` on host `contig` (`u32`) |
| `12` | `64` | `allele_uid` | Fixed 64-byte `AlleleUid` (`coord_system \| anchor_sort_key \| vrs_digest`) |
| `76` | `1` | `is_spanning_del` | `0` or `1` (`1` for upstream deletions producing `*`) |

**Slim `16 B` `COITree` layout**: On decode, `BoundaryIndex` keeps the 77-byte
`BoundarySurrogate` records in a side `Vec<BoundarySurrogate>` and builds a
`coitrees::COITree<u32, u32>` storing only compact `u32` side-array indices as
interval metadata, keeping each implicit van Emde Boas tree node at **`16` bytes**
(`4` nodes per 64-byte cache line) instead of duplicating 80-byte structs.

## 4. Structure-of-Arrays (`SoA`) `AlleleUid` Directory

Implemented in `crates/warptile-stripe/src/{supertile_builder,supertile_toc,supertile_view}.rs`.
When `allele_count == 0`, `allele_dir_len == 0` and
`toc_flags = 0x0007` (`TOC_UNIFORM_COORD | TOC_POS_SORTED | TOC_VRS_SORTED`).
With `TOC_PACKED_ALLELES` it has the [packed form](wtl-packed-v1.md). Otherwise,
for `A = header.allele_count > 0`, the directory stores up to six contiguous
columnar arrays (no per-column headers; offsets are derived deterministically
from `(A, toc_flags)`):

| Order | Column | Byte Length | Description |
| --- | --- | --- | --- |
| `1` | `coord_col` | `24` if `TOC_UNIFORM_COORD`, else `24 * A` | Hoisted single 24-byte `CoordSystemDigest` when uniform across the tile, or per-allele `[u8; 24]` |
| `2` | `pos_col` | `4 * A` | `pos_0based` (`u32 LE`) per allele index `0..A` |
| `3` | `vrs_col` | `24 * A` | `digest` part of the `AlleleUid` (`[u8; 24]`) per allele. Uses the GA4GH `sha512t24u` function on Warptile's own preimage, so it is not a VRS identifier (`warp-capsule-v1.md`, Section 5.2) |
| `4` | `skey_col` | `16 * A` | Big-endian `LocusAnchor::sort_key` (`[u8; 16]`) per allele |
| `5` | `pos_perm` | `0` if `TOC_POS_SORTED`, else `4 * A` | `u32 LE` allele indices sorted by `(pos_0based, allele_idx)` for `alleles_at_pos` |
| `6` | `vrs_perm` | `0` if `TOC_VRS_SORTED`, else `4 * A` | `u32 LE` allele indices sorted by `(vrs_digest, anchor_sort_key, coord_system)` for `allele_index` |

## 5. Sparse Germline `ModalitySection` Wire Layout

Each `ModalitySection` (`section_wire.rs`) serializes the following fields in
exact sequence:

1. **Identity, Clipped `AssayScope` & Site QC**:
   `stripe: u32 | modality: u8 (0..=7) | scope_count: u32 | scope_count × (start_0based: u32, end_0based_excl: u32) | site_qc_fail: u32-len Portable Roaring`
   (window-relative offsets `0..65536` failing mappability or site QC).
2. **Targeted Resolution Masks**:
   `targeted_count: u32 | targeted_count × (pos_0based: u32, resolved: u32-len Portable Roaring)`.
3. **Complement-Polarity BSI `CallabilityPlane` (`WBS3`, `WBS4`)**:
   `window (contig: u16, window_idx: u32) | u32-len WBS4, WBS3, WBS2 or WBSI payload`
   (see Section 6.1).
4. **Site Planes Container (`WSTP`)**: `u32-len` payload, see Section 5.1.
5. **Spanning Deletions (`WSDP` + Point `StarEntry`s)**:
   `u32-len WSDP payload` (Section 6.2) followed by
   `star_count: u32 | star_count × (pos_0based: u32, star_het: u32-len Portable Roaring, star_hom: u32-len Portable Roaring)`.
6. **Ploidy Exceptions**:
   `ploidy_count: u32 | ploidy_count × (local: u16, start_0based: u32, end_0based_excl: u32, copies: u8)` (`11 B` each).
   `copies` is `0`, `1` or `2`. With bit `0x10` added, which only tiles with
   `FLAG_STAR_PLOIDY` have, the entry gives the number of alleles called in the
   genotype of an upstream deletion and applies only where the subject is an
   inferred `*`; it does not change the ploidy of other calls. Without such an
   entry the karyotype decides, as in tiles written before the flag existed.
   With bit `0x20`, which only tiles with `FLAG_OWN_CALLS` have, the entry is
   `0: u16 | allele_idx: u32 | 0: u32 | 0x20 + copies: u8 | subjects: u32-len Portable Roaring`:
   the records of the allele call these subjects on `copies` (`0` or `1`) alleles, fewer
   than another record at the position. For this allele the entry replaces their call.
7. **Compact `allele_idx: u32` `WitnessPlane` (`WWIT`) & Fallback Stream**:
   `is_canonical_compact: u8 (0|1) | u32-len WWIT payload | fallback_count: u32 | fallback_count × 78 B raw witness | [if !is_canonical_compact: (compact_count + fallback_count) × orig_rank: u32]`
   (see Section 6.5).
8. **Optional `chrM` Heteroplasmy** (present **iff** `FLAG_HETEROPLASMY` is set
   in `SuperTileHeader`):
   `count: u32 | count × (allele_idx: u32, local: u16, LogHeteroplasmy: u8)` (`7 B` each).

### 5.1 Site Planes Container (`WSTP`)

`"WSTP" | flags: u8 | dir_len: u32 | dir | common_payload | rare_payload`, where
`flags` has these bits and all others must be `0`:

- `0x01` (`FLAG_ORDER_ASCENDING`): sites are in ascending `allele_idx` order.
- `0x02` (`FLAG_SPLIT_DIR`): the layout above. Always written now.
- `0x04` (`FLAG_BLOCK_ZSTD`, needs `0x02`): blocks may use the `WZB` envelope, and
  rare `GQ` nibbles use the bin table of Section 6.4. Without it no block may be
  compressed and nibbles use the older linear scale.

The writer sets `0x04`, except when it rewrites a section read from a tile without
it: the old `GQ` values have no exact bin in the new table, so the section stays in
the old scale. One section never mixes both.

`dir` holds, in order (a block entry is `first_key: u32, last_key: u32, offset: u32,
len: u32`, with offsets relative to the payload and keys being `allele_idx`):

1. If not `0x01`: `site_order_count: u32 | count × allele_idx: u32`.
2. `empty_count: u32 | count × allele_idx: u32`: sites without carriers, ascending.
3. `common_block_count: u32 | count × block entry | common_payload_len: u32`. Each
   block is a `WCMP` `CommonPlaneBlock` (Section 6.3) of at most
   `PBWT_BLOCK_SITES = 32` sites. Its `universe` is the highest active or carrier
   local ID of the section plus one (at least `1`); older files use `65536`. Readers
   take it from the block.
4. `rare_site_count: u32`. If it is not `0`: `ceil(rare_site_count / 8)` bytes of
   `gq_presence` (bit `i % 8` of byte `i / 8` is set when rare site `i` has `GQ`),
   `rare_block_count: u32 | count × block entry | rare_payload_len: u32`. Each block
   is one bare `RareMiniBlock` (Section 6.4) without the `WRAR` wrapper.

**`WZB` envelope** (`zstd_block.rs`): `"WZB" | 1: u8 | raw_len: u32 | Zstd frame`,
used per block only when it is smaller than the plain block. `raw_len` is at most
`16 MiB` for a common block and `32 KiB` for a rare one. A plain block cannot start
with `WZB`: a common block starts with `WCMP`, and a rare block with a `u16` site
count far below `WZ`.

**Without `FLAG_SPLIT_DIR`** (first version, read only) the payload is
`"WSTP" | flags: u8`, item 1 if needed, item 2, `common_block_count: u32 | block
entries | u32-len common_payload`, then `rare_site_count: u32` and, if not `0`,
`gq_presence` and a `u32-len` `WRAR` stream.

## 6. Embedded `warptile-codec` Plane Formats

### 6.1 `ComplementBsiWindow` (`WBS5`, `WBS4`, `WBS3`, `WBS2`, `WBSI`, `callability_bsi/`)

Encodes 2-bit `CallabilityBand` (`0..=3`, `plane0 = band & 1`, `plane1 = band >> 1`)
across `SUBBLOCKS_PER_WINDOW = 16` sub-blocks of `SUBBLOCK_SIZE_BP = 4096` bp.
Out-of-scope windows encode to **`0` bytes**. In-scope windows encode as below,
where `N = popcnt(present_mask)`:

| Tag | Layout | Status |
| --- | --- | --- |
| `WBS5` | as `WBS4`, with [packed bodies](wtl-packed-v1.md) | written if that is smaller |
| `WBS4` | as `WBS3`, each body starting with its covered positions (below) | written if a sub-block is partly covered |
| `WBS3` | `"WBS3" \| active \| present_mask \| N × len: u32 \| N × enveloped body` | written otherwise |
| `WBS2` | `"WBS2" \| active \| present_mask \| N × len: u32 \| N × body` | read only |
| `WBSI` | `"WBSI" \| active \| present_mask \| N × (len: u32 \| body)` | read only |

`active` is a varint-len Portable Roaring bitmap and `present_mask` a nonzero `u16`
whose bit `i` says that sub-block `i` is in scope. A `WBS3` or `WBS4` body is wrapped in
`0: u8 | raw` or, when smaller, `1: u8 | raw_len: u32 | Zstd frame` (`raw_len` at
most `64 MiB`).

A body has the same three items in every version, after the coverage of `WBS4`. `WBSI` and `WBS2` store each
subject set as varint-len Portable Roaring; `WBS3` and `WBS4` store it as a tagged set:
`0` empty; `1 | varint count | count × varint gap` (first absolute, others `> 0`,
used below `512` subjects); `2 | varint-len Portable Roaring`.

1. `polarity_flags: u8` (`0..=3`; bit `0` = `is_complement[0]`, bit `1` = `is_complement[1]`):
   - Checkpoints default to **uncallable deficit polarity** (`bit k == 0`):
     `stored[k] = active \ plane_k`.
   - Whenever `(active \ plane_k).cardinality() * 2 > active.cardinality()`,
     `is_complement[k]` flips to `1` (`bit k == 1`) and `stored[k] = plane_k` is
     written directly (`raw_k = stored[k]` if `bit k == 1`, else
     `active XOR stored[k]`), keeping both high-coverage and low-mappability
     regions sparse.
2. `stored[0] | stored[1]` (subject sets), each verified `⊆ active`.
3. `transitions` (`timeline.rs`):
   `transition_count: varint | transition_count × (gap: varint > 0, plane_mask: u8 ∈ 1..=3, [delta0: subject set if mask & 1], [delta1: subject set if mask & 2])`,
   where offsets accumulate from `subblock_idx * 4096` and lie strictly inside
   `(subblock_start, subblock_start + 4096)`. A delta is XORed onto the plane from
   that position on, and is `⊆ active`.

#### Covered positions (`WBS4`)

A cohort `VCF` says nothing about the bases between its records, yet storing one callable interval
per record and subject is very large. Bulk ingest therefore stores bridged runs plus the positions
that carry a record. `WBS4` is `WBS3` in which every sub-block body starts with one byte:

- `0`: the timeline applies to every position of the sub-block;
- `1`: a tagged set of ascending in-block offsets (`0..4096`) follows. At any other offset every subject is
  uncallable (`Band0`), whatever the timeline says.

Writers use `WBS4` only when at least one sub-block is partly covered. Older readers reject the tag.

### 6.2 `SpanningDeletionPlane` (`WSDP`, `callability_bsi/spanning.rs`)

Empty planes encode to **`0` bytes**. Others are written as [`WSD2`](wtl-packed-v1.md); older tiles have:

`"WSDP" (4 B) | 16 × (star_het_checkpoint: varint-len Portable Roaring, star_hom_checkpoint: varint-len Portable Roaring, transitions)`

using the Section 6.1 `transitions` encoding with Portable Roaring sets (as in
`WBSI`). `star_het ∩ star_hom == ∅` must hold for every checkpoint and after every
transition; decoding fails otherwise, since `AN` would count a subject twice (two overlapping heterozygous deletions on distinct haplotypes coalesce to `star_hom` `*/*`).

### 6.3 `CommonPlaneBlock` (`WCMP`, `k_stripe >= 512`, `common_plane.rs`)

`"WCMP" (4 B) | universe: u32 (1..=65536) | site_count: varint | site_count × CommonSiteRecord`

Each `CommonSiteRecord` (strictly increasing `site_key`) encodes:
`site_key_gap: varint (site 0 absolute, subsequent > 0) | encoding: u8 | payload_len: varint | payload (payload_len B) | [HOM_ALT subset plane iff not inlined] | PHASE subset plane | PASS subset plane`.

Carrier `PostingEncoding` (`encoding: u8`, minimum total wire size auto-selected):

- **`0 = PbwtRle` (`2W` Phased-Haplotype PBWT)**: Maintains a permutation of
  `2 × universe` (up to `2W = 131,072`) haplotype columns resetting every
  `PBWT_BLOCK_SITES = 32` sites: columns `0..universe` track primary carrier
  haplotypes (`s ∈ carriers`) and columns `universe..2*universe` track secondary
  homozygous-ALT haplotypes (`s ∈ hom_alt`), advancing all `2W` columns via a
  stable `0`-before-`1` partition after every site. Payload:
  `tagged_runs: varint = (run_count << 1) | u8::from(inline_hom_alt)` followed by
  `run_count - 1` varint run lengths starting from bit `0` (final run inferred
  from `span - sum`, where `span = 2 * universe` if `inline_hom_alt == 1` else
  `universe`). When `inline_hom_alt == 1`, `hom_alt` is decoded directly from
  columns `universe..2*universe` (`hom_alt ⊆ carriers` verified) and the
  detached `HOM_ALT` subset plane is omitted.
- **`1 = LdDifflist` (`LD_ANCHOR_WINDOW = 16` + 1-Bit Complement LD)**:
  Single-hop symmetric difference against the best non-difflist anchor within
  the preceding `16` sites, comparing direct `anchor ⊕ carriers` against
  complement `([0..universe) \ anchor) ⊕ carriers` (yin-yang negative LD).
  Payload: `anchor_tag: varint = (back_distance << 1) | u8::from(is_complement)`
  (`1 <= back_distance <= 16`) followed by
  `diff_count: varint | diff_count × varint u16 gaps` (first absolute, rest `> 0`).
- **`2 = Roaring`**: Run-optimized portable Roaring bitmap (`payload_len` bytes).
- **`3 = Haplotypes`**: All sites of a block or none, see [phase](wtl-phase-v1.md#6-sites-stored-as-haplotypes).

Each **Subset Attribute Plane** (`HOM_ALT`, `PHASE`, `PASS`; `pbwt.rs`) begins
with a 1-byte mode tag choosing the smallest representation:

| Mode | Tag | Wire Payload | Semantics |
| --- | --- | --- | --- |
| `SUBSET_EMPTY` | `0` | `0 B` | `plane == ∅` |
| `SUBSET_FULL` | `1` | `0 B` | `plane == carriers` (`100% PASS` costs `1 B`) |
| `SUBSET_DEFICIT` | `2` | `varint_len \| Portable Roaring` | `deficit = carriers \ plane` (e.g. `fail = carriers \ pass` when `\|fail\| <= \|plane\|`) |
| `SUBSET_DIRECT` | `3` | `varint_len \| Portable Roaring` | `plane` stored directly (`\|plane\| < \|carriers \ plane\|`) |
| `SUBSET_RANK_BITS` | `4` | `ceil(k_stripe / 8) B` | `1 bit/carrier` rank-aligned bitslice (unused high bits `0`) |

### 6.4 `RarePlaneCodec` (`WRAR`) & Columnar `RareMiniBlock` v2 (`k_stripe < 512`)

Implemented in `crates/warptile-codec/src/rare_plane/{mod,miniblock_v2,planes_v2}.rs`.
Top-level container:

(first `WSTP` version only; the split layout stores the mini-blocks directly)

`"WRAR" (4 B) | block_count: varint | block_count × (first_key: u32, last_key: u32, offset: u32, len: u32) (16 B) | concatenated RareMiniBlock v2 payloads`

Each `RareMiniBlock` v2 is strictly `< 32 KiB` (`MAX_RARE_MINIBLOCK_BYTES = 32_768`;
an empty block encodes as `[0x00, 0x00]`). Non-empty blocks start with a fixed
**9-byte header** (`HEADER_BYTES = 9`):

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `2` | `site_count` | Number of rare sites `N >= 1` (`u16`) |
| `2` | `2` | `total_carriers` | Sum of `k_stripe` across all `N` sites (`u16`, `>= N`) |
| `4` | `2` | `meta_len` | Byte length of `meta` stream (`u16`) |
| `6` | `2` | `carriers_len` | Byte length of `carriers` stream (`u16`) |
| `8` | `1` | `attr_flags` | bits `0..2`: `hom_mode`; bits `2..4`: `phased_mode`; bits `4..6`: `pass_mode`; bits `6..8`: `gq_mode` (`0` or `1`) |

Followed contiguously by eight columnar sections (zero per-site byte-alignment
padding across attribute planes):

1. **`checkpoints`** (`ceil(N / 32) × 10` bytes, `RARE_CHECKPOINT_STRIDE = 32`,
   `CHECKPOINT_BYTES = 10`): `first_key: u32 | meta_off: u16 | carrier_off: u16 | rank_base: u16`
   (checkpoint `0` requires `meta_off == carrier_off == rank_base == 0`),
   enabling $O(\log(N/32))$ binary search + single-chunk scan on lookup.
2. **`card2`** (`ceil(N / 4)` bytes, unused high bits `0`): 2-bit cardinality
   code `(card2[i / 4] >> ((i % 4) * 2)) & 0x03` per site:
   `0 -> k = 1`, `1 -> k = 2`, `2 -> k ∈ 3..=15` (`1` byte `k - 3 ∈ 0..=12` in
   `meta`), `3 -> k ∈ 16..=511` (`varint(k - 16)` in `meta`).
3. **`meta`** (`meta_len` bytes): for each `32`-site chunk (`m <= 32` sites):
   - **Frame-of-Reference (`FoR`) delta site keys** (omitted when `m == 1`):
     `mode_bw: u8`. When `mode_bw <= 32`, followed by `varint(min_gap - 1)` and
     `ceil((m - 1) * mode_bw / 8)` LSB-first bit-packed residuals
     (`gap_j = min_gap + res_j`, trailing bits `0`); when `mode_bw == 0xFF`
     (`KEY_MODE_VARINT`), followed by `m - 1` varints of `gap_j - 1`.
   - Extra cardinality values (`u8` for `card2 == 2`, `varint` for `card2 == 3`)
     for sites in the chunk.
4. **`carriers`** (`carriers_len` bytes): concatenated strictly ascending
   `LocalSubjectId`s per site — **flat raw `u16 LE` (`2 * k` bytes) when
   `k < 16`** (`RAW_U16_K_LIMIT = 16`, avoiding 3-byte LEB128 expansion on IDs
   `>= 16,384`), and `k` unsigned LEB128 `u16` gaps (first absolute, rest `> 0`)
   when `k >= 16`.
5. **`hom_alt`**, **`phased`**, **`pass`** cross-site bitstreams (indexed by
   global carrier rank `0..total_carriers`): per 2-bit mode in `attr_flags`,
   `0 = AllFalse` (`0 B`), `1 = AllTrue` (`0 B`), `2 = Packed`
   (`ceil(total_carriers / 8) B`, trailing bits `0`).
6. **`gq`** cross-site nibble stream. With `FLAG_BLOCK_ZSTD` (Section 5.1) nibble
   `i` means `GQ_BIN_FLOORS[i]` of `[0, 1, 3, 5, 8, 10, 13, 15, 20, 25, 30, 40, 50,
   60, 80, 99]`, the largest floor not above `GQ`. Without the flag it means `5 * i`
   (written as `min(GQ / 5, 15)`). `gq_mode == 1` writes `1` constant nibble byte `0..=15`
   (used when `total_carriers >= 3` and uniform); `gq_mode == 0` writes
   `ceil(total_carriers / 2)` packed bytes (low nibble = even rank, high nibble
   = odd rank, odd padding nibble `0`).

### 6.5 Compact `WitnessPlane` (`WWIT`, `rare_plane/witness.rs`)

Qualifications require a genotype without the allele, `AD_alt >= 2 || VAF >= 300 bps`,
and `vaf_bps <= VAF_BPS_SCALE` (`10_000`). Inside `.wtl` `ModalitySection`s,
`site_key` is the `u32` Super-Tile `allele_idx` (replacing 64-byte `AlleleUid`s):

`"WWIT" (4 B) | count: varint | count × (site_gap: varint, subject_or_gap: varint u16, ad_alt: varint u16, dp: varint u16, vaf_bps: varint u16)`

Entries are strictly sorted by `(site_key, subject)`. Entry `0` writes absolute
`(site_key, subject)`; subsequent entries write `site_gap = site_key - prev_site`
followed by `subject - prev_subject > 0` when `site_gap == 0`, or absolute
`subject` when `site_gap > 0`. Cross-contig or duplicate-key witnesses fall back
to the 78-byte raw stream (`local: u16 | allele_uid: 64 B | contig: u16 | pos: u32 | ad_alt: u16 | dp: u16 | vaf_bps: u16`).

## 7. Physically Disjoint Somatic Partition (`WSOM\x01\x00\x00\x00`)

Present at `WTOC.somatic_offset` iff `FLAG_SOMATIC` (`0x0001`) is set; never
consulted by germline `AC`/`AN` cascades (`warptile-stripe/src/somatic.rs`):

`MAGIC_SOMATIC_V1 (8 B) | plane_count: u32 | plane_count × (stripe: u32 | modality: u8 | allele_idx: u32 | entry_count: u32 | entry_count × (local: u16, LogMicroVaf: u8 ∈ 1..=255))`

Entries are strictly ascending by `LocalSubjectId` (`LogMicroVaf` log-scales
`[0.01%, 100%]`; `0` is rejected).

## 8. Single-Framed `.wtl.col` `DetachedColumn`, `WAUX` & `RankCellOverlay`

Implemented in `crates/warptile-stripe/src/columns.rs` and
`crates/warptile-catalog/src/{engine_compact,tile_codec}.rs`. Canonical cell offset
is `cell_offset(allele_row, local) = (allele_row << 16) | u32::from(local.0)`
(`allele_row <= 65_535`), resolved via `values[coverage.rank(offset) - 1]`:

- **`DetachedColumn` (`.wtl.col`)**:
  `MAGIC_COLUMN_V1 (8 B) | field_id: u32 | kind: u8 (1..=7) | generation: u64 | window: 6 B | stripe: u32 | coverage: u32-len Portable Roaring | value_tag: u8 (1..=4) | count: u32 | dense_values | crc32: u32`.
  - `DetachedColumnKind`: `1 = Filter` (`tag 4`), `2 = Gq` (`tag 1`),
    `3 = Dp` (`tag 2`), `4 = Vaf` (`tag 3`), `5 = M5mC` (`tag 1`),
    `6 = M5hmC` (`tag 1`), `7 = CustomBytes` (`tag 4`).
  - `value_tag`: `1 = U8` (`count` bytes), `2 = U32` (`count × u32`),
    `3 = F32` (`count × f32`), `4 = Bytes` (`count × u32-len-prefixed bytes`).
  - **Single-framing invariant**: `DetachedColumn::is_framed` and
    `DetachedColumn::decode` reject double-framed `MAGIC_COLUMN_V1` envelopes
    (`bytes[8..16] == MAGIC_COLUMN_V1 || bytes[16..24] == MAGIC_COLUMN_V1`).
    `WarptileEngine::swap_detached_column` validates pre-framed `.wtl.col`
    payloads and writes them directly (`raw_passthrough = true`, `PutMode::Create`)
    without re-wrapping; raw cell bytes are wrapped once in `CustomBytes`.
- **`TileAuxData` (`WAUX`)**: exact values that the tile itself quantizes or drops,
  stored at offset `0` of a `.wtl.col` with `field_id = 1024` and
  `kind = CustomBytes`. See Section 8.1.
- **`DosageColumn` (`WDSG`)**: imputed `DS`/`GP`. See Section 8.2.
- **`RankCellOverlay`**:
  `MAGIC_OVERLAY_V1 (8 B) | field_id: u32 | generation: u64 | coverage: u32-len Portable Roaring | count: u32 | count × u32-len-prefixed bytes | crc32: u32`.

### 8.1 `TileAuxData` Versions

The cell is `"WAUX" | version: u8 | 0 0 0 | body_len: u64 | body | crc32(body): u32`.
Version 4 is written; versions 1 to 3 are read. In versions 2 to 4 the body is one
Zstd frame of the content below, in version 1 it is JSON. `shuffled` means that all
first bytes of the elements come first, then all second bytes, and so on.

**Version 4** (`tile_aux_wire_v4.rs`):

1. `flags: u8` (`0x01` = multi-byte lanes are shuffled; always set by the writer;
   `0x02` = item 9 is present; readers from before reject it)
   `| group_count: u32 | total_calls: u32`.
2. `group_count ×` header, ascending by `(modality, allele_uid)`:
   `modality: u8 | allele_uid: 64 B | count: u32 | gflags: u8 | [gq: u8 if 0x01]`.
   `gflags`: `0x01` all calls share `gq`, `0x02` all heterozygous, `0x04` all
   homozygous ALT.
3. `total_calls × u16` shuffled `local` deltas; each group starts again from `0`.
4. `u32-len` bytes of `gq`, one per call of the groups without `0x01`.
5. `u32-len` homozygous bits of the groups without `0x02` and `0x04`: bit `i % 8` of
   byte `i / 8`, each group starting at a new byte.
6. Uncallable intervals: `count: u32 | count × modality: u8`, then lanes `local: u16`,
   `start: u32`, `end: u32`, all shuffled.
7. Spanning deletion facts: `count: u32`, and if not `0`:
   `dict_count: u32 | dict_count × allele_uid: 64 B`, then lanes `subject: u64`
   (shuffled), `modality | (called ploidy + 1) << 3 | hom << 7: u8` (ploidy bits `0` if not recorded), `start: u32`, `end: u32`, `dict index: u32`
   (shuffled).
8. `u32-len` JSON object `{zero_dosage_calls, extra_somatic}`, length `0` if both are
   empty.
9. If `0x02`, the calls whose source gives `GQ` as `0`: `count: u32 | count ×
   (modality: u8 | allele_uid: 64 B | n: u32 | n × ascending local: u16)`. Any other
   call with `GQ` `0` has no quality, or comes from a store that did not record it.

**Version 3** has items 1 and 2 without `gflags` and `gq`, item 3, `total_calls`
bytes `gq`, `total_calls` bytes `hom`, item 6, and a JSON tail that also has
`star_facts`. **Version 2** is unshuffled: `group_count: u32`, per group
`modality: u8 | allele_uid | count: u32 | count × (varint local delta, gq: u8, hom:
u8)`, then `count: u32 | count × (modality: u8, local: u16, start: u32, end: u32)`,
and the tail of version 3.

### 8.2 `DosageColumn`

`MAGIC_DOSAGE_COL_V1 (8 B) | raw_len: u32 (<= 128 MiB) | Zstd frame | crc32: u32`,
the checksum covering everything before it. The content is `window: 6 B | stripe: u32
| field_id: u32 | generation: u64 | allele_count: u32`, then per allele
`allele_idx: u32 | mode: u8 | has_gp: u8 | count: u32` and:

- `mode = 0x80` (sparse): `count × local: u16` (shuffled), `count × ds: u8`, and if
  `has_gp` a `ceil(count / 8)`-byte mask of the entries with `GP`, followed by their
  `GP` triples `3 × u8` (shuffled);
- `mode = 0x81` (dense): `count × ds: u8` for local IDs `0..count`, and if `has_gp`
  `count` triples (shuffled); a triple of zeros is missing.

`ds` is `DS * 100` (`0..=200`) or `255` for missing; a triple sums to `255`. Modes
`0` and `1` are older unshuffled forms: sparse entries are
`local: u16 | ds: u8 | [has: u8 if has_gp] | [3 × u8 if has]`, and dense ones
equal `0x81` with plain triples. They are read only.

## 9. Co-Partitioned `AlleleAnnotationTable` (`.wtl.ann`, `WANN\x01`)

Implemented in `crates/warptile-core/src/consequence.rs` and
`crates/warptile-stripe/src/annotation.rs`. Uses the unified 9-class
`ConsequenceClass` (`CONSEQUENCE_CLASS_COUNT = 9`, `#[repr(u8)]`) and
`ConsequenceSet(u16)` (`VALID_MASK = 0x01FF`, bits `9..16` rejected):

`0 = Missense`, `1 = LossOfFunction`, `2 = Synonymous`, `3 = Splice`,
`4 = Intronic`, `5 = Intergenic`, `6 = Regulatory`, `7 = Structural`,
`8 = RepeatExpansion`.

Wire layout:

`MAGIC_ANNOTATION_V1 (8 B) | window (contig: u16, window_idx: u32) | row_count: u32 | row_count × (allele_uid: 64 B, consequence_bits: u16) | 9 × (u32-len Portable Roaring consequence_bitmap in order 0..=8) | col_count: u32 | col_count × (field_id: u32 >= 1024, generation: u64, row_count × u32-len-prefixed UTF-8) | crc32: u32`

Decoders reject duplicate `AlleleUid` rows, `field_id < 1024`, and any mismatch
between row `consequence_bits` and the 9 serialized Roaring bitmaps.

## 10. Three-Factor Callability, 8-KiB L1 Cascade & Vectorized Roaring `AN`

Implemented in `crates/warptile-stripe/src/{bitset,cascade,cascade_kernel,cascade_full}.rs`
and `crates/warptile-codec/src/callability_bsi/spanning.rs`. Each stripe bitset
is `StripeBitset([u64; 1024])` (`8,192` bytes in L1d). Across modalities $m$ in
`PrecedenceOrder`:

$$\text{Callable}(m) = \text{AssayScope}_m \land \text{SampleRefPass}_m \land \text{TechMappabilityAndSitePass}_m \land \text{TargetedResolutionPass}_m$$

$$\text{effective}_m = (\text{Callable}(m) \land \text{cohort\_mask}) \land \neg\text{claimed}, \qquad \text{claimed} \leftarrow \text{claimed} \lor \text{effective}_m$$

Standalone callability + `WSDP` queries (`locus_an_summary_masked`) evaluate `AN` and
`*` allele counts via vectorized Roaring `Bitmap::and_cardinality` intersections
against precompiled `LocusPloidyMasks` (`UniformDiploid`, `UniformHaploid`, or
`Masked { haploid, diploid, extra }`), guaranteeing $\le 1$ genotype per human
and `an_non_star + star_ac == an_total_with_star`.

## 11. Partitioned KV Catalog Manifest (`WMNF`, `WKVP`, `WKV1` & `PFA1`)

Implemented in `crates/warptile-catalog/src/{kv,kv_object_store,frame,manifest,manifest_manager,partitions,deletion_vectors}.rs`.

1. **Object-Store KV Value Frame (`WKV1`)**: `ObjectStoreCatalogKv` persists
   every KV entry as `MAGIC_KV_VALUE_V1 ("WKV1", 4 B) | seq: u64 | payload_crc32: u32 | payload`,
   using conditional `PutMode::Create` / `PutMode::Update` (`ETag` CAS) writes.
2. **Numbered Snapshots & Head Pointer**: Commits linearize by atomically
   creating `{prefix}/manifest/snap/{seq:020}` (`put_if_not_exists`), then
   CAS-advancing `{prefix}/manifest/head` (`8 B` `seq: u64 LE`); readers probe
   forward via `HEAD` (`exists`) so a lagging pointer never hides commits.
3. **Compact Root Manifest (`MAGIC_MANIFEST_V2` = `WMNF\x02\x00\x00\x00`)**:
   `MAGIC_MANIFEST_V2 (8 B) | seq: u64 | epoch: u16 | reserved: u16 (0) | created_at_epoch_ms: u64 | body_len: u64 | UTF-8 JSON ManifestSnapshot (body_len B) | crc32: u32`
   (CRC32 covers bytes `0..len-4`; header `(seq, epoch, created_at_epoch_ms)`
   must match the JSON body). The root JSON holds only $O(\text{partitions})$
   `ManifestCounts`, `PartitionPointers`, `columns`, `shredded_subjects`,
   `assay_scopes`, `qc_states`, `[u8; 32]`-keyed `header_templates`, `par`,
   `contig_kinds`, `wal_segments`, LSN watermarks, `QueryPolicy`, and the
   writer fence `writer_epoch`, `writer_id`, `wal_open`, `wal_floor_epoch`
   (`.planning/ADR-0002-single-writer-fencing.md`). `WMNF\x01` manifests have the
   same layout without the fence and are read as `wal_open = true`, epochs `0`. `WMNF\x03`: see [kept callsets](callset-versions-v1.md). `WMNF\x04`: [compact pages](catalog-pages-v2.md) for `cs/`, `subj/`, `pack/`. `WMNF\x05`: with an index of the subjects (same page). `WMNF\x06`: [tiles in parts](tile-parts-v1.md). `WMNF\x07`: [packed objects](packed-objects-v1.md) and pages of many windows. `WMNF\x08`: [vectors of 256 stripes in a page](catalog-pages-v2.md#vectors-of-subject-stripes-kind-7).
4. **Six Content-Addressed CoW KV Partitions (`WKVP\x01\x00\x00\x00`)**: Each
   partition record is framed as
   `MAGIC_KV_PARTITION_V1 (8 B) | body_len: u64 | UTF-8 JSON payload | body_crc32: u32`
   and written via `put_if_not_exists` under `{prefix}/{namespace}/{sha256_hex}.kvp`, or `{sha256_hex}-{uid}.kvp` if an [outdated](cleanup-v1.md) page has that key
   (rewriting only dirty buckets on commit):
   - `cs/b{bucket:08}/{sha256}.kvp`: `CallsetDescriptor` buckets
     (`bucket = callset_id >> 10`, `CS_BUCKET_SHIFT = 10`, `1,024`/page; raw
     `Option<[u8; 32]>` `header_template_sha256`).
   - `subj/s{stripe:010}/{sha256}.kvp`: per-stripe non-`Unknown`
     `LocalSubjectId -> SexKaryotype` map (scrubbed on GDPR crypto-shredding).
   - `pack/b{bucket:08}/{sha256}.kvp`: `BlobPackDescriptor` buckets
     (`bucket = pack_id >> 8`, `PACK_BUCKET_SHIFT = 8`, `256`/page).
   - `tile/c{contig:05}_w{window_idx:010}_g{stripe_group:010}/{sha256}.kvp`:
     `SuperTileDescriptor` mapping stripe offsets `0..256` to `.wtl`
     `StripeStateRef`s (`object_key`, optional `aux_column_key`, `generation`,
     `folded_lsn`, `byte_len`). The lowest stripe of a window may carry
     `window_summary` (`object_key`, `byte_len`), see section 12.
   - `vec/s{stripe:010}/{sha256}.kvp` (up to `WMNF\x07`): `StripeVectorRecord` (`stripe`,
     `generation`, `folded_lsn`, `VectorRef`).
   - `ann/c{contig:05}_w{window_idx:010}/{sha256}.kvp`: `AnnotationTableRef`
     (`window`, `.wtl.ann` `object_key`, `byte_len`, `allele_count`).
5. **`StripeMvccVector` Inline (`'I'`) & Puffin (`PFA1`) Framing**:
   Vector `body` encodes
   `stripe: u32 | total_registered_slots: u64 | 10 × u32-len Portable Roaring`
   (`registered_subjects`, `tombstoned_subjects`, `active_by_modality[0..8]`,
   all `⊆ registered_subjects` and `< 65,536`). Bodies `< 1024` bytes
   (`INLINE_VECTOR_LIMIT = 1024`) embed inline as
   `'I' (0x49) | body | body_crc32: u32`; bodies `>= 1024` bytes write immutable
   Puffin blobs (`PutMode::Create`) as
   `"PFA1" (4 B) | body | body_len: u32 | body_crc32: u32 | flags: u32 (0) | "PFA1" (4 B)`
   (`PUFFIN_FOOTER_LEN = 16`). When `tombstoned * 100 >= registered * 5`
   (`COMPACTION_TOMBSTONE_THRESHOLD = 0.05`), `StripeCompactor` rewrites only
   the target stripe, purges tombstones, and re-classifies Common (`>= 512`) vs.
   Rare (`< 512`) alleles.

## 12. Window Count Summaries (`.wsum`)

Releases now write [version 4](wsum-v4.md). In versions 1 to 3, `data/summaries/c{contig:05}_w{window_idx:010}/{uid}.wsum` stores what the region
summary query returned for one compacted window:
`magic (8 B) | body_len: u64 | body | body_crc32: u32`, where `body` is
`raw_len: u64 | Zstd frame` of
`inputs: [u8; 32] | alleles: [u8; 32] | listed: [u8; 32] | modalities: u8 | varint n × (stripe: u32 | varint m × subject_mask: u64) | varint d × (10 × varint count | hwe_mid_p: f64 bits) | varint a × varint index into the d counts`.

- `inputs` is a SHA-256 over every input of that query (evaluation version, query
  policy, precedence order, contig kind, `PAR`, assay scope, site QC, tile object
  keys, WAL records of the window, active subjects, karyotypes on sex chromosomes), without subjects
  not in `subjects`: a reader adds their counts. If `inputs` differs, it evaluates the genotypes.
- Version 1 (`WSUM\x01`) can have a wrong `hwe_mid_p`. Readers compute it from the counts. Version 3
  appends `varint u × (varint index | crc32(AlleleUid): u32)` for the rows that no tile mentions.
- `alleles` is the SHA-256 of the rows' `AlleleUid`s, `listed` of those that need no carrier.
- A commit that rewrites a tile of the window drops the reference; garbage collection, which a GDPR
  shred runs at once, then deletes the object.

How a deleted callset stays hidden until then: [`wtl-packed-v1.md`](wtl-packed-v1.md).
