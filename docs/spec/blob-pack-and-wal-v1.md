# Warptile `.blob` Packs & Durable Sharded WAL Segments (v1)

Companion to [`.warp` Capsule Format v1](warp-capsule-v1.md).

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

**Dictionary packs (`WPBL\x02\x00\x00\x00`, `blob_pack_dict.rs`)** have the same
header and slot table, followed by a shared Zstd dictionary:

| Offset | Size | Field |
| --- | --- | --- |
| `1560` | `4` | `dict_len` (`u32`, at most `1 MiB`) |
| `1564` | `4` | `dict_crc32` (`u32`, over the dictionary bytes) |
| `1568` | `dict_len` | Zstd dictionary: any bytes as plain content, or a trained one |
| `1568 + dict_len` | `var` | Per slot: `raw_len: u32` + one Zstd frame using the dictionary |

Slot `offset`, `length` and `crc32` describe the stored slot, `raw_len` prefix included.
The writer uses this layout only for `8` or more capsules that are all unencrypted with `MODE_FLAG_RAW_SECTIONS`,
and only if it saves at least 5%. Otherwise it writes `WPBL\x01`. The dictionary comes from the same pack only, so
other packs have nothing of a subject. It is the first `64 KiB` of the first and of the middle capsule that is not empty. Older versions trained it for packs of up to `1 MiB`.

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
| `0` | `8` | `magic` | `WWAL\x02\x00\x00\x00`, `WWAL\x01\x00\x00\x00` for V1, or `WWAL\x03\x00\x00\x00` for the layout of V2 with [records of kept callsets](callset-versions-v1.md) |
| `8` | `8` | `segment_id` | Monotonic WAL segment identifier (`u64`) |
| `16` | `8` | `first_lsn` | Lowest `WalEntry.lsn` in segment (`u64`, `0` if empty) |
| `24` | `8` | `last_lsn` | Highest `WalEntry.lsn` in segment (`u64`, `0` if empty) |
| `32` | `4` | `entry_count` | Number of serialized `WalEntry` records (`u32`) |
| `36` | `8` | `body_len` | Length of the decompressed body (`u64`, V2 only) |
| `44` | `var` | `body` | V2: Zstd frame of `entry_count × (json_len: u32 \| WalEntry JSON \| has_capsule: u8 \| [capsule_len: u32 \| capsule bytes])` |
| `36` | `var` | `entries` | V1: `entry_count × (json_len: u32 \| WalEntry JSON \| entry_crc32: u32)`, with capsules as JSON number arrays |
| `end-4` | `4` | `segment_crc32` | IEEE CRC32 over all preceding bytes `0..(file_len - 4)` |

A `json_len` over 256 MiB or a `capsule_len` over 1 GiB is an error for writers
and readers. On decode the `segment_crc32` (and in V1 every `entry_crc32`) is verified, and an
entry with `lsn < first_lsn || lsn > last_lsn` is rejected. All versions are
read; V2 is written, or V3 if a record needs it.

A capsule in a pack that is not sealed yet travels inline with its registration.
When a registration fills the open pack, the pack is uploaded first and the same
segment carries a `SealPack` record with its descriptor. `CatalogMeta` records
carry contig kinds, `PAR`, assay scopes, QC states, the storage profile, and the
query policy.

On startup, live unreferenced segments are listed and replayed in LSN order, so
mutations acknowledged with `durable_wal = true` survive crashes before
`flush()`. The writer epochs that make this safe with two processes are described
in `.planning/ADR-0002-single-writer-fencing.md`.
