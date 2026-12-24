# `.warp` Capsule, `.blob` Pack & `.wal` Segment Binary Format Specification (v1)

All multi-byte wire integers are **little-endian** (except `warptile-codec`'s
standalone big-endian `AlleleSnvCodec` sort key noted in Section 5 and
`LocusAnchor::sort_key` inside `AlleleUid`). No wire field uses pointer-sized
(`usize`) or signed `i32` offsets/counts; wire layouts use explicit fixed-width
types (`ByteOffset(u64)`, `ByteLen(u32)`, `CallsetId(u64)`,
`GlobalSubjectId(u64)`, `CatalogEpochId(u16)`, `ContigId(u16)`,
`ModalitySlot(u8)`, `BlobPackId(u64)`, `PackSlot(u8)`). Every section, keyring,
pack, and WAL segment is protected by IEEE CRC32 (`crc32fast`) checksums and,
when encrypted, `ChaCha20-Poly1305` AEAD authentication tags.

## 1. Overall `.warp` File Layout

Implemented in `crates/warptile-capsule/src/{format,writer,reader,section,group,record_codec,quantize,crypto,keyring_file,assembly,differ,header_store}.rs`:

```text
+-------------------------------------------------------------------+
| CapsuleHeader (64 B, magic "WARP\x01\x00\x00\x00")                |
|   (contig_count == 0 when MODE_FLAG_ENCRYPTED = 0x04 is set)      |
+-------------------------------------------------------------------+
| Sealed Metadata Section (METADATA_SECTION_ID = 0xFFFF_FFFF,       |
|   12 B prefix + Zstd level 9 + optional WARPENC1 AEAD envelope)   |
+-------------------------------------------------------------------+
| Sealed Contig Group 0 (section_id = u32::from(contig.0),          |
|   strictly ascending ContigId, Zstd level 9 + optional WARPENC1)  |
| ...                                                               |
| Sealed Contig Group N-1 (GRAPH_CONTIG = 0xFFFF for graph snarls)  |
+-------------------------------------------------------------------+
| Contig Directory:                                                 |
|   - Unencrypted: MetadataSection (20 B) | contig_count (4 B) |    |
|                  N x ContigDirectoryEntry (38 B each)             |
|   - Encrypted:   WARPENC1(raw_len: u32 || Zstd(12 B prefix ||     |
|                  raw_dir)), bound to DIRECTORY_SECTION_ID         |
+-------------------------------------------------------------------+
| WarpFooter (32 B, payload_crc32 + magic "WARPEND1")               |
+-------------------------------------------------------------------+
```

## 2. File Header (`WARP_HEADER_LEN = 64` bytes)

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `MAGIC_WARP_V1` (`WARP\x01\x00\x00\x00`) |
| `8` | `8` | `callset_id` | Immutable `CallsetId(u64)` |
| `16` | `8` | `subject_id` | Pseudonymized `GlobalSubjectId(u64)` |
| `24` | `2` | `catalog_epoch` | Append-only `CatalogEpochId(u16)` |
| `26` | `1` | `modality` | `ModalitySlot(u8)` (`0..=7`, see discriminants below) |
| `27` | `1` | `mode_flags` | `MODE_FLAG_QUANTIZED` (`0x01`), `MODE_FLAG_SOMATIC` (`0x02`), `MODE_FLAG_ENCRYPTED` (`0x04`); bits `3..=7` must be `0` |
| `28` | `4` | `contig_count` | Seekable contig group count (`u32`), or **`0` when `MODE_FLAG_ENCRYPTED` is set** |
| `32` | `32` | `header_template_sha256` | Raw 32-byte SHA-256 of canonical deduplicated `VcfHeaderTemplate` |

- **`ModalitySlot` discriminants**: `0 = HiFiWgs`, `1 = OntWgs`, `2 = SrsWgs`,
  `3 = SrsWes`, `4 = TargetedAmplicon`, `5 = SnpArray`, `6 = DeNovoAssembly`,
  `7 = GraphGiraffe`. Unknown `mode_flags` bits (`mode_flags & !0x07 != 0`) or
  `modality > 7` fail header decoding immediately.
- **Karyotype concealment**: When `MODE_FLAG_ENCRYPTED` (`0x04`) is set,
  `WarpCapsuleWriter` writes `contig_count = 0` in the cleartext 64-byte header
  so `XX` (`23` contigs) vs. `XY` (`24` contigs, `chrY` present) is concealed
  inside the AEAD-encrypted directory. `WarpCapsuleReader::open` populates the
  in-memory `header.contig_count` from the authenticated directory upon open
  (if a non-zero `contig_count` is present, it must still match the directory).

## 3. Section Framing, Streaming Zstd Limits & `WARPENC1` AEAD Envelope

### 3.1 Section Identifiers & Splice-Protection Framing

Every stored section carries a `u32` section identifier:

- **Contig group**: `section_id = u32::from(contig.0)` (`0..=0xFFFF`;
  `GRAPH_CONTIG = ContigId(0xFFFF)`).
- **Encrypted contig directory**: `DIRECTORY_SECTION_ID = u32::MAX - 1`
  (`0xFFFF_FFFE`).
- **Capsule metadata section**: `METADATA_SECTION_ID = u32::MAX` (`0xFFFF_FFFF`).

Metadata and contig group sections are sealed (`section.rs`) in four steps:

1. **12-byte splice-protection prefix**:
   `plain = callset_id (u64 LE) || section_id (u32 LE) || payload`.
   `raw_len` (`u32`) records `plain.len()` (must satisfy `raw_len <= MAX_SECTION_BYTES`).
   Plaintext buffers are wrapped in `Zeroizing<Vec<u8>>` so sensitive genomic
   bytes are wiped on drop.
2. **Zstd compression**: `compressed = zstd::bulk::compress(&plain, ZSTD_LEVEL)`
   with `ZSTD_LEVEL = 9`.
3. **Optional `WARPENC1` AEAD envelope** (iff `mode_flags & 0x04 != 0`):
   `stored = cryptor.encrypt_with_aad(subject_id, &compressed, &section_aad)`,
   where `section_aad = callset_id (u64 LE) || section_id (u32 LE)` (`12` bytes).
4. **Checksum**: `crc32 = crc32fast::hash(&stored)`, recorded in
   `MetadataSection` / `ContigDirectoryEntry` and verified before decryption.

### 3.2 Streaming Bounded Zstd Decompression (`decompress_zstd_bounded`)

To prevent Zstd decompression bombs and untrusted `raw_len` preallocation OOMs,
all Zstd decompression uses a streaming `zstd::stream::read::Decoder` capped by
hard byte ceilings (`format.rs`, `section.rs`, `assembly.rs`):

- **`MAX_SECTION_BYTES = 128 MiB` (`134,217,728` bytes)**: maximum uncompressed
  prefixed byte length of any `.warp` metadata section, contig group, or
  encrypted contig directory.
- **`MAX_ASSEMBLY_CONTIG_BYTES = 512 MiB` (`536,870,912` bytes)**: maximum
  uncompressed byte length of any `PafGafAssemblyCapsule` contig sequence block
  (accommodating full T2T `chr1` haplotypes).

Decompression rejects `expected_raw_len > max_bytes` upfront, caps the initial
output allocation at `min(compressed.len() * 4, 64 KiB, expected_raw_len)`
(`INIT_DECOMPRESS_CAP_MAX = 65_536`), streams through
`decoder.take(min(expected_raw_len, max_bytes) + 1)`, rejects outputs exceeding
`max_bytes` or differing from `expected_raw_len`, and finally strips and verifies
the 12-byte `(callset_id, section_id)` prefix.

### 3.3 `WARPENC1` Segmented ChaCha20-Poly1305 Envelope (`ENVELOPE_HEADER_LEN = 108`)

Implemented in `crates/warptile-capsule/src/crypto.rs`. Inspired by GA4GH
`Crypt4GH`'s `64 KiB` segmented framing, Warptile wraps a fresh per-envelope
random 32-byte DEK directly under a per-subject symmetric 32-byte KEK (for
$O(1)$ biobank GDPR crypto-shredding) and uses the distinct magic
`MAGIC_WARPENC_V1` (`*b"WARPENC1"`) so envelopes never collide with external
`crypt4gh` X25519 recipient-packet tools.

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `MAGIC_WARPENC_V1` (`WARPENC1`) |
| `8` | `4` | `version` | `ENVELOPE_VERSION` (`1_u32`) |
| `12` | `8` | `subject_id` | `GlobalSubjectId(u64)` (verified against caller's `subject`) |
| `20` | `12` | `wrap_nonce` | Random 96-bit nonce for DEK wrapping |
| `32` | `48` | `wrapped_dek` | `ChaCha20-Poly1305(kek, wrap_nonce, dek, wrap_aad)` (`32 B` ciphertext + `16 B` tag) |
| `80` | `12` | `base_nonce` | Random 96-bit segment base nonce |
| `92` | `8` | `plain_len` | Plaintext byte length (`u64`) |
| `100` | `4` | `segment_size` | `ENVELOPE_SEGMENT_SIZE` (`65536_u32`, `64 KiB`) |
| `104` | `4` | `segment_count` | `max(1, ceil(plain_len / 65536))` (`u32`) |

The 108-byte header is followed by `segment_count` segments of
`ciphertext || 16-byte Poly1305 tag` (`AEAD_TAG_LEN = 16`, total body length
strictly `plain_len + segment_count * 16`; even `plain_len == 0` emits `1`
authenticated empty segment of `16` bytes):

- **DEK-wrap AAD** (`build_wrap_aad`, `WRAP_PREFIX_LEN = 20`):
  `header[0..20] || u64_le(caller_aad.len()) || caller_aad`.
- **Segment `segment_idx` nonce** (`0 <= segment_idx < segment_count`):
  `base_nonce` with its first `8` bytes XORed by
  `u64::from(segment_idx).to_le_bytes()` (bytes `8..12` unchanged).
- **Segment `segment_idx` AAD** (`build_segment_aad`):
  `header[0..108] || segment_idx (u32 LE) || last (u8) || u64_le(caller_aad.len()) || caller_aad`,
  where `last = 1` iff `segment_idx + 1 == segment_count` (else `0`).
- **Capsule binding**: For `.warp` sections and directories, `caller_aad` is
  `callset_id (u64 LE) || section_id (u32 LE)` (`12` bytes), cryptographically
  binding `(callset_id, section_id, segment_idx, last)` into every Poly1305 tag
  to prevent segment reordering, truncation, and cross-contig or cross-callset
  ciphertext splicing. (Standalone `seal_envelope` passes empty `caller_aad`
  with `aad_len = 0_u64`.)

### 3.4 Keyrings, Heap-Pinned Zeroization & Persistent `FileEnvelopeKeyring` (`WKEY\x01`)

Both `InMemoryEnvelopeKeyring` (`crypto.rs`) and persistent
`FileEnvelopeKeyring` (`keyring_file.rs`) store active 32-byte KEKs in
heap-pinned `Box<Zeroizing<[u8; 32]>>` allocations so `HashMap` resizes move
only 8-byte pointers and never leave unzeroed key copies in old buckets.

`FileEnvelopeKeyring` persists active KEKs and irreversible GDPR shred
tombstones in a CRC32-verified binary file (`MAGIC_KEYRING_V1`):

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `MAGIC_KEYRING_V1` (`WKEY\x01\x00\x00\x00`) |
| `8` | `8` | `entry_count` | Number of subject slots (`u64`, sorted ascending on write) |
| `16` | `var` | `entries` | `entry_count` variable-length slot records (see below) |
| `end-4` | `4` | `crc32` | IEEE CRC32 over bytes `0..(file_len - 4)` |

Each slot record begins with `subject_id: u64` (`8 B`) + `slot_state: u8` (`1 B`,
`MIN_ENTRY_BYTES = 9`):

- `slot_state = 1` (`SLOT_ACTIVE`): followed by `32` raw KEK bytes (`41 B` total).
- `slot_state = 2` (`SLOT_SHREDDED`): permanent shred tombstone (`0` key bytes,
  `9 B` total).

Every mutation (`provision_subject`, `import_kek`, `shred`, or lazy first-write
auto-provisioning inside `FileEnvelopeKeyring::encrypt_with_aad`) serializes
into a `Zeroizing<Vec<u8>>`, writes a sibling `.{name}.tmp.{nonce64_hex}` file
created with `O_CREAT | O_EXCL` and Unix permissions `0600`, `sync_all()`s the
temp file, atomically `rename`s it over the target path, enforces `0600`, and
`sync_all()`s the parent directory. Shredding immediately drops/zeroizes the KEK
and commits `SLOT_SHREDDED`, causing all future `encrypt`/`decrypt` calls for
that subject to fail closed with `CoreError::CryptoShredded`.

## 4. Metadata Section & Header Deduplication

After stripping the 12-byte `(callset_id, METADATA_SECTION_ID)` prefix, the
metadata plaintext holds (`METADATA_VERSION = 1`):

`version: u8 (1) | mode: u8 (0=LosslessClinical, 1=QuantizedBiobank) | partition: u8 (0=GermlineDiploid, 1=SomaticDisjoint) | CallsetProvenanceDiff | spanning_total: varint u64 | witness_total: varint u64`

Shared VCF header templates (`VcfHeaderTemplate`) are deduplicated across
callsets by 32-byte SHA-256 in `HeaderTemplateStore` (`header_store.rs`,
persisted with `MAGIC_HEADER_STORE_V1` = `WHDR\x01\x00\x00\x00` + trailing
CRC32). `reconstruct_header` merges the template with `CallsetProvenanceDiff`
(sample name, header version, line patches, caller metadata) for lossless VCF
export.

## 5. Seekable Contig Group Payloads & `GT_FLAG_OTHER_ALT`

Groups are stored in strictly ascending `ContigId` order (`GRAPH_CONTIG = 0xFFFF`
groups `LocusAnchor::GraphSnarl` records). Single-chromosome reads decrypt and
decompress only the target contig (`WarpCapsuleReader::read_contig`).

Plaintext layout inside each contig group (`group.rs`, `record_codec.rs`,
`quantize.rs`):

1. **Header & Counts**: `group_version: u8 (1)`, `mode: u8 (0 or 1)`, unsigned
   LEB128 varint counts (`n_records`, `n_ref_blocks`, `n_spanning`, `n_witnesses`).
2. **Interning Tables**:
   - `n_coords` (varint) × 24-byte `CoordSystemDigest` (`seqcol` / `pggname`).
   - `n_payloads` (varint) × `AllelePayload` dictionary entries (`1 = LinearAlt`,
     `2 = GraphWalk`, `3 = NovelAssemblySeq`, `4 = StructuralClaim`,
     `5 = RepeatDiplotype`).
3. **Three `u32`-Length-Prefixed Columnar Record Streams**:
   - `blocks`: ZigZag LEB128 delta `1-Mbp` block indices (`pos >> 20`,
     `SNV_OFFSET_BITS = 20`).
   - `tags`: `n_records × 3` bytes, packed `((offset & 0xFFFFF) << 4) | code`
     (little-endian inside `.warp` groups; standalone `warptile-codec`
     `AlleleSnvCodec` packs the same 24 bits big-endian for lexicographic sort
     and decodes via a division-free 24-byte `DEC_LUT`). Codes `0..12` encode
     the 12 canonical `(REF, ALT)` SNVs; escape codes inside `.warp` are
     `12 = LinearIndel`, `13 = LinearOther`, `14 = RegionRepeat`,
     `15 = GraphSnarl` (standalone `warptile-codec` `EscapeTag` maps
     `12 = MultiBaseIndel` paired with `WIDX` FSST `IndelDictionaryCodec`,
     `13 = StructuralVariant`, `14 = GraphWalk`, `15 = NovelAssemblySeq`).
   - `body`: per-record `coord_idx` (varint), escape anchor fields (`ref_len`
     varint for `12|13`; ZigZag `end - start` + `8 B` `motif_digest` for `14`;
     `start_node_id` varint + `end_node_id` varint + `2-bit` orientation byte
     for `15`), `payload_idx` varint (for `code >= 12`), `AlleleUid` override
     byte (`0` recomputes 64-byte VRS `AlleleUid`; `1` stores literal 64 bytes),
     `AlleleFlags` (`u16` as varint), and mode-specific fields:
     - **Lossless Clinical (`CapsuleMode::LosslessClinical`)**: `partition (u8)`,
       `GT` (`ploidy` varint, `allele + 1` varints with `0 = missing`,
       `phased: u8`), `PhaseInfo` (`2-bit` flags, optional `PS` varint, `PSL`
       and `PSO` `u32` varint lists), `FILTER` string list, `gq (u8)`,
       `dp (varint u32)`, 9-bit `presence` varint (`bit 0: alt_depth`,
       `bit 1: somatic_vaf`, `bit 2: heteroplasmy`, `bit 3: LocalAlleleProjection`
       `LAA`/`LAD`/`LPL` + `residual_pl`, `bit 4: record_id`,
       `bit 5: qual (f32)`, `bit 6: m5mc (u8)`, `bit 7: m5hmc (u8)`,
       `bit 8: ploidy_override (u8 ∈ 0..=2)`), `source_alt_index (varint u16)`,
       and typed `ext_tags` sidecar.
     - **Quantized Biobank (`CapsuleMode::QuantizedBiobank`)**: fixed 7-byte
       `PackedQuality` (`PACKED_QUALITY_BYTES = 7`, `QUALITY_BYTES = 6`):

| Byte | Content |
| --- | --- |
| `0` | bits `4..8`: `gq_bin (0..=15)` into `GQ_BIN_FLOORS = [0,1,3,5,8,10,13,15,20,25,30,40,50,60,80,99]`; bits `0..4`: reserved (`0`, non-zero rejected) |
| `1` | saturating read depth `dp (0..=255)` |
| `2..4` | `vaf` scaled to `0..=65535` (`u16 LE`, from `alt_depth` or `LAD[1]` over `dp`) |
| `4..6` | hom-ref local likelihood `LPL[0]` (`u16 LE`, `0` if absent) |
| `6` | bits `0..4`: `gt_code` (`0..=8` diploid `c(a)*3 + c(b)` relative to `alt = max(source_alt_index, 1)` where `c == 1` for `alt`, `0` for any other called allele, `2` for `.`; `9..=11` haploid `9 + c(a)`; `12` empty; `13` polyploid); bit `4` (`0x10`): `GT_FLAG_PHASED`; bit `5` (`0x20`): `GT_FLAG_PASS`; bit `6` (`0x40`): `GT_FLAG_OTHER_ALT`; bit `7` (`0x80`): reserved (`0`, non-zero rejected) |

When **`GT_FLAG_OTHER_ALT` (`0x40`)** is set (`has_secondary_alt`: at least one
called allele in `GT` is `>= 1` and `!= alt`), non-target allele class `0` on
the companion haplotype decodes to secondary alternate allele `Some(2)` rather
than `REF` `Some(0)` (`gt_code 1 -> 2|1`, `3 -> 1|2`, `2 -> 2/.`, `6 -> ./2`,
`0 -> 0/2`, haploid `9 -> 2`), preserving multi-allelic heterozygous `1/2` calls.

4. **Delta-Coded Interval & Witness Streams**:
   - `ReferenceBlockInterval`s: ZigZag delta `start` (from previous `end`, init
     `0`), ZigZag delta `end` (from `start`), `band: u8 (0..=3)`,
     `min_dp: varint u32`, `min_gq: u8`.
   - `SpanningDeletionInterval`s: ZigZag delta `start` (from previous `start`,
     init `0`), ZigZag delta `end` (from `start`), `is_hom: u8 (0|1)`,
     `origin_allele` (varint `1`-based back-reference into group records, or
     `0` + literal 64-byte `AlleleUid`).
   - `SubthresholdWitness`es (`GT == 0/0`, `AD_alt >= 2 || VAF >= 300 bps`):
     `allele_uid` back-ref (`1`-based varint or `0` + 64 B), ZigZag delta `pos`
     (from previous `pos`, init `0`), `ad_alt: varint u16`, `dp: varint u16`,
     `vaf_bps: varint u16`.

## 6. Contig Directory (Cleartext & `DIRECTORY_SECTION_ID` Encrypted) & Footer

The raw directory plaintext (`raw_dir`) consists of:

1. `MetadataSection` (`20` bytes):
   `offset: u64 | stored_len: u32 | raw_len: u32 | crc32: u32`.
2. `contig_count: u32` (`N`, authoritative when `MODE_FLAG_ENCRYPTED` zeroes the
   cleartext file header's `contig_count`).
3. `N × ContigDirectoryEntry` (`DIRECTORY_ENTRY_LEN = 38` bytes each, strictly
   ascending `contig`):

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `2` | `contig` | Strictly ascending `ContigId(u16)` |
| `2` | `4` | `record_count` | Variant records in group (`u32`) |
| `6` | `4` | `ref_block_count` | Reference block intervals in group (`u32`) |
| `10` | `4` | `spanning_count` | Spanning deletion intervals in group (`u32`) |
| `14` | `4` | `witness_count` | Sub-threshold witnesses in group (`u32`) |
| `18` | `8` | `offset` | Absolute file `ByteOffset(u64)` |
| `26` | `4` | `stored_len` | Stored section `ByteLen(u32)` |
| `30` | `4` | `raw_len` | Uncompressed prefixed section `ByteLen(u32)` |
| `34` | `4` | `crc32` | IEEE CRC32 of stored section bytes (`u32`) |

- **Unencrypted directory** (`mode_flags & 0x04 == 0`): `stored_dir = raw_dir`.
- **Encrypted directory** (`mode_flags & 0x04 != 0`, `seal_directory`):
  `plain = callset_id (u64 LE) || DIRECTORY_SECTION_ID (0xFFFF_FFFE, u32 LE) || raw_dir`
  (`raw_len = plain.len() as u32`), compressed with Zstd level `9`, framed as
  `framed = raw_len (u32 LE) || compressed`, and wrapped in a `WARPENC1`
  envelope with `caller_aad = callset_id (u64 LE) || DIRECTORY_SECTION_ID (u32 LE)`.
  `open_directory` decrypts the envelope, reads `raw_len`, runs
  `decompress_zstd_bounded(..., MAX_SECTION_BYTES)`, and verifies the 12-byte
  `(callset_id, DIRECTORY_SECTION_ID)` prefix.

The directory occupies `[directory_offset, file_len - 32)` and is immediately
followed by the fixed 32-byte `WarpFooter` (`WARP_FOOTER_LEN = 32`):

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `directory_offset` | `ByteOffset(u64)` to stored directory start |
| `8` | `4` | `directory_len` | `ByteLen(u32)` of stored directory (cleartext or `WARPENC1`) |
| `12` | `4` | `record_count` | Total variant records in capsule (`u32`) |
| `16` | `4` | `ref_block_count` | Total reference block intervals in capsule (`u32`) |
| `20` | `4` | `payload_crc32` | IEEE CRC32 over bytes `0..(file_len - 32)` |
| `24` | `8` | `magic_end` | `MAGIC_WARP_END_V1` (`WARPEND1`) |

## 7. Assembly Capsules & Streaming `CapsuleDiffer`

- **`PafGafAssemblyCapsule`** (`warptile-capsule/src/assembly.rs`): implements
  `warptile_core::AssemblyCapsule` with `ragc`-style Zstd level-9 contig blocks
  decompressed via `decompress_zstd_bounded(..., MAX_ASSEMBLY_CONTIG_BYTES)`
  (`512 MiB` ceiling), `PAF`/`GAF` `cg:Z:` extended CIGAR projection (`SNV`s,
  indels, content-addressed `NovelAssemblySeq` VRS `sha512t24u` digests with
  16-bp inline preview for insertions `>= 50 bp`, `<DEL>` + homozygous
  `SpanningDeletionInterval`s for deletions `>= 2 bp`), and `Flagger`/`Merqury`
  `HaploidQvInterval` → 4-band `ReferenceBlockInterval` mapping.
- **`CapsuleDiffer`** (`warptile-capsule/src/differ.rs`): emits deterministically
  sorted, `64 kb` window-clipped `CapsuleDeltaEvent` streams for `diff_insert`,
  `diff_delete`, `diff_replace`, and contig-streaming `diff_readers` in
  $O(|E_{v1}| + |E_{v2}|)$ time, cancelling unchanged calls pairwise.

## 8. Immutable `PutMode::Create` `.blob` Packs (`WPBL\x01\x00\x00\x00`)

Implemented in `crates/warptile-catalog/src/{blob_pack,blob_pack_manager}.rs`.
Up to `CAPSULES_PER_BLOB_PACK = 64` immutable `.warp` capsules (`WARP\x01`, or
whole-capsule `WARPENC1` bound to `caller_aad = callset_id (u64 LE)`) are packed
into one `.blob` object for single-IOP `object_store::GetRange` reads
(`BLOB_PACK_HEADER_LEN = 24`, `BLOB_SLOT_ENTRY_LEN = 24`,
`BLOB_SLOT_TABLE_LEN = 1536`, `BLOB_DATA_START = 1560`):

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `MAGIC_BLOB_PACK_V1` (`WPBL\x01\x00\x00\x00`) |
| `8` | `8` | `pack_id` | `BlobPackId(u64)` |
| `16` | `4` | `capsule_count` | Occupied slots (`u32`, `0..=64`) |
| `20` | `4` | `slot_table_crc32` | IEEE CRC32 over bytes `24..1560` |
| `24` | `1536` | `slot_table` | `64 × BlobSlotEntry` (`24 B` each, unused trailing slots zeroed) |
| `1560` | `var` | `payloads` | Concatenated capsule payloads (`offset[0] == 1560`, strictly contiguous) |

Each 24-byte `BlobSlotEntry` encodes
`callset_id: u64 | offset: u64 | length: u32 | crc32: u32`.

- **Collision-free `PutMode::Create` persistence**: `BlobPackManager` names every
  sealed pack `{prefix}/packs/{pack_id:020}_{uid128_hex}.blob`, where
  `uid128_hex` is a 32-char lowercase hex token from 128 bits of OS CSPRNG
  (`fresh_object_uid`), and uploads exclusively with `PutMode::Create`
  (`put_if_absent`). Open packs seal in two phases (`stage_seal_open` uploads
  the immutable `.blob` object before the manifest CAS commit;
  `commit_staged_seal` clears the in-memory builder only after CAS succeeds; on
  concurrent multi-writer `pack_id` contention during CAS rebase,
  `rebind_pack_id` re-stamps a fresh `{new_pack_id:020}_{uid128_hex}.blob` via
  `PutMode::Create`).

## 9. Durable Sharded WAL Segments (`MAGIC_WAL_V2` / `WWAL\x02\x00\x00\x00`)

Implemented in `crates/warptile-catalog/src/{memwal,memwal_segment,frame}.rs`.
`ShardedMemWal` shards in-flight mutations by `WalShardKey { window, stripe }`
and persists LSN-ordered batches strictly via `PutMode::Create` under
`{prefix}/wal/`. The key says when a segment is live:

| Key | Live if |
| --- | --- |
| `seg_{segment_id:020}_e{writer_epoch:010}_{uid128_hex}.wal` | referenced by the manifest, or `writer_epoch >= wal_floor_epoch` and `last_lsn > manifest.last_lsn` |
| `seg_{segment_id:020}_flush_{uid128_hex}.wal` | referenced by the manifest |
| `seg_{segment_id:020}_{uid128_hex}.wal` (written before V2) | as in the first row, with epoch `0` |

Every segment starts with the same header:

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `WWAL\x02\x00\x00\x00`, or `WWAL\x01\x00\x00\x00` for V1 |
| `8` | `8` | `segment_id` | Monotonic WAL segment identifier (`u64`) |
| `16` | `8` | `first_lsn` | Lowest `WalEntry.lsn` in segment (`u64`, `0` if empty) |
| `24` | `8` | `last_lsn` | Highest `WalEntry.lsn` in segment (`u64`, `0` if empty) |
| `32` | `4` | `entry_count` | Number of serialized `WalEntry` records (`u32`) |
| `36` | `8` | `body_len` | Length of the decompressed body (`u64`, V2 only) |
| `44` | `var` | `body` | V2: Zstd frame of `entry_count × (json_len: u32 \| WalEntry JSON \| has_capsule: u8 \| [capsule_len: u32 \| capsule bytes])` |
| `36` | `var` | `entries` | V1: `entry_count × (json_len: u32 \| WalEntry JSON \| entry_crc32: u32)`, with capsules as JSON number arrays |
| `end-4` | `4` | `segment_crc32` | IEEE CRC32 over all preceding bytes `0..(file_len - 4)` |

On decode the `segment_crc32` (and in V1 every `entry_crc32`) is verified, and an
entry with `lsn < first_lsn || lsn > last_lsn` is rejected. Both versions are
read; only V2 is written.

A capsule in a pack that is not sealed yet travels inline with its registration.
When a registration fills the open pack, the pack is uploaded first and the same
segment carries a `SealPack` record with its descriptor. `CatalogMeta` records
carry contig kinds, `PAR`, assay scopes, QC states, the storage profile, and the
query policy.

On startup, live unreferenced segments are listed and replayed in LSN order, so
mutations acknowledged with `durable_wal = true` survive crashes before
`flush()`. The writer epochs that make this safe with two processes are described
in `.planning/ADR-0002-single-writer-fencing.md`.
