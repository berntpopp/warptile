# Warptile Wave 2 Open Binary Wire Formats

This document specifies the five Wave 2 binary wire formats introduced across cloud storage,
encryption, DUO RBAC, pangenome archival, and somatic oncology. All multi-byte integers are
**little-endian**, all counts/offsets are fixed-width (`u16`/`u32`/`u64`), and every format carries
explicit magic bytes and integrity verification (`CRC32` or `AEAD` MAC).

---

## 1. `WCON\x01` — GA4GH DUO Consent Registry

| Offset | Field | Type | Description |
|---:|---|---|---|
| 0 | `magic` | `[u8; 8]` | `b"WCON\x01\x00\x00\x00"` |
| 8 | `json_len` | `u32` | Byte length of UTF-8 JSON `ConsentRegistry` payload |
| 12 | `json_bytes` | `[u8; json_len]` | Validated JSON map `entries: { GlobalSubjectId -> SubjectConsent }` |
| end-4 | `crc32` | `u32` | IEEE CRC32 over bytes `0..end-4` |

Every decoded entry is validated via `ConsentRegistry::validate()` (primary code in
`{GRU, HMB, DS, NRES, POA}`; modifiers strictly non-primary with non-empty qualifiers).

---

## 2. `WKEYENC1` — KMS-Wrapped Per-Stripe Keyring

Stored at `keys/s{stripe:05}.wkeyenc`. Never cached on local NVMe disk.

| Offset | Field | Type | Description |
|---:|---|---|---|
| 0 | `magic` | `[u8; 8]` | `b"WKEYENC1"` |
| 8 | `stripe_id` | `u32` | `SubjectStripeId` |
| 12 | `wrapped_len` | `u32` | Length of KMS-wrapped 32-byte stripe DEK |
| 16 | `wrapped_dek` | `[u8; wrapped_len]` | KMS ciphertext bound to AAD `b"WKEYENC1" \|\| stripe_id_le \|\| store_fingerprint` |
| +0 | `body_nonce` | `[u8; 12]` | Random 96-bit `ChaCha20-Poly1305` nonce |
| +12 | `body_len` | `u32` | Length of AEAD-sealed body (`plaintext + 16B Poly1305 tag`) |
| +16 | `sealed_body` | `[u8; body_len]` | `ChaCha20-Poly1305` ciphertext under `stripe_dek` and same AAD |

Decrypted `plaintext` layout:
- `epoch: u64` — strictly monotonic per-stripe epoch (rollbacks rejected on load)
- `slot_count: u32`
- Repeated `(subject_id: u64, state: u8, [kek: [u8; 32] if state == 1])` where `state == 0` is an irreversible GDPR `Shredded` tombstone (resurrection rejected on load) and `state == 1` is an `Active` 256-bit subject KEK.

---

## 3. `WHMD\x01` — 2-RTT Hoisted Super-Tile Envelope

Prepends hoisted per-section metadata (`TilePrefixIndex`, `SectionSubToc`, `header_prefix`,
`WSTP` directory, and section tail) in front of a verbatim `.wtl` Super-Tile so cold cloud
queries complete in `<= 2` RTTs (`1` RTT for absent alleles).

| Offset | Field | Type | Description |
|---:|---|---|---|
| 0 | `magic` | `[u8; 8]` | `b"WHMD\x01\x00\x00\x00"` |
| 8 | `body_len` | `u32` | Byte length of `body_bytes` |
| 12 | `body_crc32` | `u32` | IEEE CRC32 over `body_bytes` |
| 16 | `body_bytes` | `[u8; body_len]` | Hoisted metadata table (below) |
| `16 + body_len` | `raw_wtl` | `[u8; wtl_len]` | Verbatim `.wtl` (`WTL1\x01`) payload |

`body_bytes` layout:
- `wtl_len: u64` (verified against `object_total_bytes - (16 + body_len)`)
- `prefix_len: u32`, `prefix_bytes: [u8; prefix_len]`
- `section_count: u32` (bounded by `remaining / 53` before allocation)
- Repeated section record: `stripe: u32`, `modality: u8`, `section_file_offset: u32`, `subtoc: [u8; 32]`, `header_prefix: u32+bytes`, `wstp_dir: u32+bytes`, `tail: u32+bytes`.

---

## 4. `WGBZ\x01` — Warptile Compact Binary Pangenome Graph

Distinct from upstream VG/GBWTGraph `.gbz` (`0x205A4247`, which is detected on magic check with
an explicit conversion error). Optional outer gzip stream is bounded to `256 MiB`.

| Offset | Field | Type | Description |
|---:|---|---|---|
| 0 | `magic` | `[u8; 8]` | `b"WGBZ\x01\x00\x00\x00"` |
| 8 | `version` | `u32` | `1` |
| 12 | `flags` | `u64` | Reserved (`0`) |
| 20 | `coord_system` | `[u8; 24]` | `CoordSystemDigest` |
| 44 | `comp_len` | `u32` | Byte length of Zstd-compressed payload |
| 48 | `compressed` | `[u8; comp_len]` | Zstd payload (bounded to `256 MiB` decompressed) |
| end-4 | `crc32` | `u32` | IEEE CRC32 over bytes `0..end-4` |

Decompressed payload layout:
1. Metadata tags: `tag_count: u32`, repeated `(key: u32+utf8, value: u32+utf8)` (including `reference_samples`).
2. `GRPH` section (`b"GRPH"`):
   - `node_count: u32` (`<= 10_000_000`), repeated `(id: u64, seq: u32+bytes, name: u32+utf8, has_sn: u8 [+ u32+utf8], has_so: u8 [+ u64], has_sr: u8 [+ u32])`
   - `link_count: u32`, repeated `(from_node: u64, from_rev: u8, to_node: u64, to_rev: u8, overlap: u32+utf8)` (all node IDs verified present in `nodes`)
3. `GBWT` section (`b"GBWT"`):
   - `walk_count: u32` (`<= 1_000_000`), repeated `(sample: u32+utf8, hap_index: u8, seq_id: u32+utf8, seq_start: u64, seq_end: u64, step_count: u32, steps[])`
   - Each step encodes `(node_id: varint_u64, reverse: u8)` preserving all 64 bits of hashed node IDs.

---

## 5. `WPON\x01` — Compact Roaring Panel of Normals

| Offset | Field | Type | Description |
|---:|---|---|---|
| 0 | `magic` | `[u8; 8]` | `b"WPON\x01\x00\x00\x00"` |
| 8 | `name` | `u32+utf8` | Panel name |
| +0 | `normal_sample_count` | `u32` | Distinct normal subjects scanned |
| +4 | `window_count` | `u32` | Position-only artifact windows (`allele_uid == None` observations only) |
| +8 | `windows[]` | var | Repeated `(contig: u16, window_idx: u32, roaring_len: u32, portable_roaring_bytes)` |
| +0 | `allele_count` | `u32` | Exact allele-specific artifact count |
| +4 | `alleles[]` | `[u8; 40]` each | Repeated `AlleleUid` wire encodings |
| end-4 | `crc32` | `u32` | IEEE CRC32 over bytes `0..end-4` |
