# Warptile Partitioned KV Catalog Manifest & Window Summaries (v1)

Companion to [`.wtl` Super-Tile Format v1](wtl-supertile-v1.md).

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
   (single-writer fencing; see `docs/spec/shared-state-v1.md`). `WMNF\x01` manifests have the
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
