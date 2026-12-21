# `.warp` Capsule & `.blob` Pack Binary Format Specification (v1)

All multi-byte wire integers are **little-endian** (except `warptile-codec`'s
standalone big-endian `AlleleSnvCodec` sort key noted in Section 5). No wire
field uses pointer-sized (`usize`) or signed `i32` offsets/counts; wire layouts
use explicit fixed-width types (`ByteOffset(u64)`, `ByteLen(u32)`,
`CallsetId(u64)`, `GlobalSubjectId(u64)`, `CatalogEpochId(u16)`,
`ContigId(u16)`, `ModalitySlot(u8)`). Every section and container is protected
by IEEE CRC32 (`crc32fast`) checksums.

## 1. Overall `.warp` File Layout

Implemented in `crates/warptile-capsule/src/{format,writer,reader,section,group,record_codec,quantize,crypto}.rs`:

```text
+---------------------------------------------------------------+
| CapsuleHeader (64 bytes, magic "WARP\x01\x00\x00\x00")        |
+---------------------------------------------------------------+
| Sealed Metadata Section (Zstd level 9, optional Crypt4GH)     |
+---------------------------------------------------------------+
| Sealed Contig Group 0 (ascending ContigId, Zstd + opt. AEAD)  |
| ...                                                           |
| Sealed Contig Group N-1 (GRAPH_CONTIG = 0xFFFF for snarls)    |
+---------------------------------------------------------------+
| Directory: MetadataSection (20 B) | contig_count (4 B) |      |
|            N x ContigDirectoryEntry (38 B each)               |
+---------------------------------------------------------------+
| WarpFooter (32 bytes, payload_crc32 + magic "WARPEND1")       |
+---------------------------------------------------------------+
```

## 2. File Header (`WARP_HEADER_LEN = 64` bytes)

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `MAGIC_WARP_V1` (`WARP\x01\x00\x00\x00`) |
| `8` | `8` | `callset_id` | Immutable `CallsetId(u64)` |
| `16` | `8` | `subject_id` | Pseudonymized `GlobalSubjectId(u64)` |
| `24` | `2` | `catalog_epoch` | Append-only `CatalogEpochId(u16)` |
| `26` | `1` | `modality` | `ModalitySlot(u8)` (`0..=7`, see table below) |
| `27` | `1` | `mode_flags` | bit `0` (`0x01`): Quantized Biobank (`1`) vs Lossless Clinical (`0`); bit `1` (`0x02`): Somatic partition; bit `2` (`0x04`): Encrypted; bits `3..=7`: reserved (`0`) |
| `28` | `4` | `contig_count` | Number of seekable contig groups (`u32`) |
| `32` | `32` | `header_template_sha256` | SHA-256 of canonical deduplicated `VcfHeaderTemplate` |

`ModalitySlot` discriminants: `0 = HiFiWgs`, `1 = OntWgs`, `2 = SrsWgs`,
`3 = SrsWes`, `4 = TargetedAmplicon`, `5 = SnpArray`, `6 = DeNovoAssembly`,
`7 = GraphGiraffe`. Unknown `mode_flags` bits or `modality > 7` are rejected.

## 3. Section Framing & Optional `Crypt4GH`-Compatible Envelope

Each stored section (metadata with `section_id = u32::MAX` and each contig
group with `section_id = u32::from(contig.0)`) is framed as:

1. **Splice-protection prefix**: `callset_id (u64 LE) | section_id (u32 LE) | payload`.
   Readers verify both values after decompression so a section cannot be
   spliced across capsules or contigs.
2. **Compression**: Zstd bulk compression at `ZSTD_LEVEL = 9`.
3. **Optional AEAD envelope** (when `mode_flags & 0x04 != 0`): wrapped via
   `EnvelopeCryptor::encrypt(subject, &compressed)`.
4. **Checksum**: IEEE CRC32 computed over the stored (compressed, optionally
   encrypted) bytes and recorded in `MetadataSection` / `ContigDirectoryEntry`.

### `ChaCha20EnvelopeCryptor` Wire Layout (`ENVELOPE_HEADER_LEN = 108` bytes)

Implemented in `crates/warptile-capsule/src/crypto.rs`. Each envelope generates
a fresh random 32-byte DEK wrapped under the subject's 32-byte KEK with
`ChaCha20-Poly1305`, then encrypts the plaintext in independent `64 KiB`
(`ENVELOPE_SEGMENT_SIZE = 65_536`) segments:

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `CRYPT4GH_MAGIC` (`crypt4gh`) |
| `8` | `4` | `version` | `ENVELOPE_VERSION` (`1_u32`) |
| `12` | `8` | `subject_id` | `GlobalSubjectId(u64)` |
| `20` | `12` | `wrap_nonce` | Random 96-bit nonce for DEK wrapping |
| `32` | `48` | `wrapped_dek` | `ChaCha20-Poly1305(kek, wrap_nonce, dek, aad=header[0..20])` (`32 B` + `16 B` tag) |
| `80` | `12` | `base_nonce` | Random 96-bit segment base nonce |
| `92` | `8` | `plain_len` | Plaintext byte length (`u64`) |
| `100` | `4` | `segment_size` | `65536_u32` (`64 KiB`) |
| `104` | `4` | `segment_count` | `max(1, ceil(plain_len / 65536))` |

Followed by `segment_count` segments of `ciphertext || 16-byte Poly1305 tag`.
Segment `i` uses nonce `base_nonce XOR le_bytes(u64::from(i))` and associated
data `header (108 B) || i (u32 LE) || is_last (u8)`. Calling
`InMemoryEnvelopeKeyring::shred(subject)` / `EnvelopeCryptor::shred_subject`
zeroes the subject KEK and records a permanent tombstone so every subsequent
`encrypt`/`decrypt` returns `CoreError::CryptoShredded` (instant GDPR erasure).

## 4. Metadata Section & Header Deduplication

After stripping the 12-byte section binding, the metadata plaintext holds:

`version: u8 (1) | mode: u8 (0=Lossless, 1=Quantized) | partition: u8 (0=Germline, 1=Somatic) | CallsetProvenanceDiff | spanning_total: varint u64 | witness_total: varint u64`

Shared VCF header templates (`VcfHeaderTemplate`) are deduplicated across
callsets by SHA-256 in `HeaderTemplateStore`. `reconstruct_header` merges the
stored template with `CallsetProvenanceDiff` (sample name, header version,
line patches, caller metadata) for lossless VCF reconstruction.

## 5. Seekable Contig Group Payloads

Groups are ordered by strictly ascending `ContigId` (`GRAPH_CONTIG = u16::MAX`
groups `LocusAnchor::GraphSnarl` records). Single-chromosome reads decompress
only the requested contig group (`WarpCapsuleReader::read_contig`).

Plaintext layout inside each contig group (`crates/warptile-capsule/src/group.rs`):

1. **Header & Counts**: `group_version: u8 (1)`, `mode: u8`, unsigned LEB128
   varint counts (`n_records`, `n_ref_blocks`, `n_spanning`, `n_witnesses`).
2. **Interning Tables**:
   - `n_coords` × 24-byte `CoordSystemDigest` (`seqcol` / `pggname`).
   - `n_payloads` × `AllelePayload` entries (`1 = LinearAlt`, `2 = GraphWalk`,
     `3 = NovelAssemblySeq`, `4 = StructuralClaim`, `5 = RepeatDiplotype`).
3. **Three `u32`-Length-Prefixed Columnar Record Streams**:
   - `blocks`: ZigZag LEB128 delta `1-Mbp` block indices (`pos >> 20`).
   - `tags`: `n_records × 3` bytes, packed `((offset & 0xFFFFF) << 4) | code`
     (little-endian inside `.warp` groups; standalone `warptile-codec`
     `AlleleSnvCodec` packs the same 24 bits big-endian for lexicographic sort).
     Codes `0..12` encode canonical `(REF, ALT)` SNVs; escape codes are
     `12 = LinearIndel`, `13 = LinearOther`, `14 = RegionRepeat`, `15 = GraphSnarl`.
     (In `warptile-codec`, escape codes `12..=15` pair with the pure-Rust FSST
     `IndelDictionaryCodec` tagged `WIDX`.)
   - `body`: per-record coordinate-system index, anchor/payload fields for
     escapes, `AlleleUid` override flag (`0` recomputes 64-byte VRS `AlleleUid`;
     `1` stores literal 64 bytes), `AlleleFlags` varint, and mode-specific body:
     - **Lossless Clinical (`CapsuleMode::LosslessClinical`)**: `partition`,
       `GT`, `PhaseInfo` (`PS`/`PSL`/`PSO`), `FILTER`, `GQ`, `DP`, 9-bit
       optional-field presence mask (`alt_depth`, `somatic_vaf`, `heteroplasmy`,
       `VCFv4.5` `LocalAlleleProjection` `LAA`/`LAD`/`LPL` + `residual_pl`,
       `record_id`, `qual`, `m5mc`, `m5hmc`, `ploidy_override`),
       `source_alt_index`, and lossless `ext_tags` passthrough sidecar.
     - **Quantized Biobank (`CapsuleMode::QuantizedBiobank`)**: fixed 7-byte
       `PackedQuality` (`6` quality/likelihood bytes + `1` GT/phase/`PASS` byte):

| Byte | Content |
| --- | --- |
| `0` | high nibble: `gq_bin (0..=15)` into `GQ_BIN_FLOORS = [0,1,3,5,8,10,13,15,20,25,30,40,50,60,80,99]`; low nibble: `0` |
| `1` | saturating read depth `dp (0..=255)` |
| `2..4` | `vaf` scaled to `0..=65535` (`u16 LE`) |
| `4..6` | hom-ref local likelihood `LPL[0]` (`u16 LE`) |
| `6` | bits `0..4`: `gt_code` (`0..=8` diploid, `9..=11` haploid, `12` empty, `13` polyploid); bit `4`: `phased`; bit `5`: `PASS`; bits `6..8`: `0` |

4. **Delta-Coded Interval & Witness Streams**:
   - `ReferenceBlockInterval`s: ZigZag delta `start`/`end`, `CallabilityBand (0..=3)`, `min_dp`, `min_gq`.
   - `SpanningDeletionInterval`s: ZigZag delta `start`/`end`, `is_hom`, `origin_allele` (varint `1`-based back-reference into group records, or `0` + literal 64-byte `AlleleUid`).
   - `SubthresholdWitness`es (`GT == 0/0`, `AD_alt >= 2 || VAF >= 300 bps`): `allele_uid` ref, delta `pos`, `ad_alt`, `dp`, `vaf_bps`.

## 6. Directory & Footer (`WARP_FOOTER_LEN = 32` bytes)

The directory occupies `[directory_offset, file_len - 32)` and contains:

1. `MetadataSection` (20 bytes): `offset (u64) | stored_len (u32) | raw_len (u32) | crc32 (u32)`.
2. `contig_count (u32)` (cross-checked against the file header).
3. `contig_count × ContigDirectoryEntry` (`DIRECTORY_ENTRY_LEN = 38` bytes each):

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `2` | `contig` | Strictly ascending `ContigId(u16)` |
| `2` | `4` | `record_count` | Variant records in group |
| `6` | `4` | `ref_block_count` | Reference block intervals in group |
| `10` | `4` | `spanning_count` | Spanning deletion intervals in group |
| `14` | `4` | `witness_count` | Sub-threshold witnesses in group |
| `18` | `8` | `offset` | Absolute file `ByteOffset(u64)` |
| `26` | `4` | `stored_len` | Stored section `ByteLen(u32)` |
| `30` | `4` | `raw_len` | Uncompressed prefixed section `ByteLen(u32)` |
| `34` | `4` | `crc32` | IEEE CRC32 of stored section bytes |

The fixed 32-byte `WarpFooter` terminates the file:

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `directory_offset` | `ByteOffset(u64)` to directory start |
| `8` | `4` | `directory_len` | `ByteLen(u32)` of directory |
| `12` | `4` | `record_count` | Total variant records in capsule |
| `16` | `4` | `ref_block_count` | Total reference block intervals in capsule |
| `20` | `4` | `payload_crc32` | IEEE CRC32 over bytes `0..(file_len - 32)` |
| `24` | `8` | `magic_end` | `MAGIC_WARP_END_V1` (`WARPEND1`) |

## 7. Assembly Capsules & Streaming `CapsuleDiffer`

- **`PafGafAssemblyCapsule`** (`warptile-capsule/src/assembly.rs`): implements
  `warptile_core::AssemblyCapsule` with `ragc`-style Zstd contig blocks,
  `PAF`/`GAF` `cg:Z:` extended CIGAR projection (`SNV`, small indels,
  content-addressed `NovelAssemblySeq` VRS `sha512t24u` digests for insertions
  `>= 50 bp`, `SpanningDeletionInterval`s for deletions `>= 2 bp`), and
  `Flagger`/`Merqury` `HaploidQvInterval` → `ReferenceBlockInterval` mapping.
- **`CapsuleDiffer`** (`warptile-capsule/src/differ.rs`): emits deterministically
  sorted, `64 kb` window-clipped `CapsuleDeltaEvent` streams for `diff_insert`,
  `diff_delete`, `diff_replace`, and contig-streaming `diff_readers` in
  $O(|E_{v1}| + |E_{v2}|)$ time, cancelling unchanged calls pairwise.

## 8. `.blob` Pack Container (`WPBL\x01\x00\x00\x00`)

Implemented in `crates/warptile-catalog/src/blob_pack.rs`. Up to
`CAPSULES_PER_BLOB_PACK = 64` immutable `.warp` capsules are packed
sequentially into a single `.blob` object for single-IOP `object_store::GetRange`
reads:

| Offset | Size | Field | Description |
| --- | --- | --- | --- |
| `0` | `8` | `magic` | `MAGIC_BLOB_PACK_V1` (`WPBL\x01\x00\x00\x00`) |
| `8` | `8` | `pack_id` | `BlobPackId(u64)` |
| `16` | `4` | `capsule_count` | Occupied slots (`u32`, `<= 64`) |
| `20` | `4` | `slot_table_crc32` | IEEE CRC32 over bytes `24..1560` |
| `24` | `1536` | `slot_table` | `64 × BlobSlotEntry` (`24 B` each, unused slots zeroed) |
| `1560` | `...` | `payloads` | Concatenated `.warp` capsule payloads (`BLOB_DATA_START = 1560`) |

Each 24-byte `BlobSlotEntry` stores:
`callset_id (u64) | offset (u64) | length (u32) | crc32 (u32)`. Offsets are
absolute within the `.blob` object (`offset[0] = 1560`, contiguous thereafter)
and verified on both header parse and slot read.
