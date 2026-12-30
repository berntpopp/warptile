# `WMTH` v2 Binary Specification (`wmeth-v2`)

Status: **Implemented (`v0.6.0`)**  
Magic: `WMTH\x02\x00\x00\x00` (8 bytes)  
Trailer: `WM2E` (4 bytes at EOF)  
Location: `warptile_meta/meth/s<subject_id>.wmeth` (one file per subject, `0600` permissions)

---

## 1. Design Goals

1. **One file per person (`s<sid>.wmeth`)**: Eliminates per-`(contig, subject)` file proliferation
   (`24 × N` files) while keeping GDPR erasure `O(1)` (`unlink(s<sid>.wmeth)` + KEK shred).
2. **`O(1)` region seeks**: `64 kb` genomic blocks (`WINDOW_SIZE_BP = 65_536`) indexed in a sorted
   trailing directory so region queries seek directly to overlapping blocks without decoding the
   rest of the genome.
3. **Exact `(n, k)` counts at `<= 1.5 B/site` (~0.9–1.1 B/site)**: Structure-of-Arrays (SoA)
   encoding of `(pos_delta, n, min(k, n - k), side_bitset)` compressed with Zstd level 3.
4. **Per-block AEAD encryption**: When the store keyring is active, each `64 kb` block is sealed
   with `EnvelopeCryptor::encrypt_with_aad(subject_id, compressed, aad)` under the subject's KEK.
   Zero patient names are stored anywhere in the file.
5. **Fail-closed v0.5 GDPR erasure guard**: Writing any `s<sid>.wmeth` file also writes a 16-byte
   `c0.wmeth` sentinel (`WMTH\x02\x00\x00\x00SENTINEL`). Legacy v0.5 binaries open `c0.wmeth`
   during `erase_subjects` and fail closed via `CoreError::reject_newer(MAGIC_METH_V1, ...)` rather
   than silently skipping `s<sid>.wmeth`.
6. **Legacy `WMTH\x01` compatibility**: Readers transparently open legacy `c<cid>_s<sid>.wmeth` and
   `c<cid>.wmeth` files alongside `s<sid>.wmeth`.

---

## 2. Wire Layout

All integers are little-endian fixed-width (`u8`, `u16`, `u32`, `u64`) or unsigned LEB128 varints.

### 2.1 File Header

| Offset | Field | Type | Description |
|---|---|---|---|
| `0` | `magic` | `[u8; 8]` | `b"WMTH\x02\x00\x00\x00"` |
| `8` | `flags` | `u32` | Bit `0`: `1` = per-block AEAD encrypted; bits `1..31` = `0` |
| `12` | `subject_id` | `u64` | `GlobalSubjectId` |
| `20` | `meta_len` | `u32` | Byte length of `header_meta` |
| `24` | `header_meta` | `[u8; meta_len]` | Caller, model, chemistry, strand flag, contig table |
| `24+meta_len` | `header_crc32` | `u32` | IEEE CRC32 over bytes `0..(24 + meta_len)` |

`header_meta` fields:
- `caller`: `u32` len + UTF-8 (e.g. `"modkit"`, `"pb-CpG-tools"`)
- `model`: `u32` len + UTF-8 (e.g. `"dna_r10.4.1_e8.2_400bps_sup@v5.0.0"`)
- `chemistry`: `u32` len + UTF-8 (e.g. `"R10.4.1"`, `"Revio"`)
- `strand_normalized`: `u8` (`1` = `+`/`-` CpG strands collapsed to canonical `+` coordinate)
- `contig_count`: `u32`
- `contigs`: `contig_count` length-prefixed UTF-8 contig names (0-indexed local `contig_idx`)

### 2.2 `64 kb` SoA Data Blocks

Blocks are stored sequentially immediately after `header_crc32`. Each block covers one
`(contig_idx, mod_kind, haplotype, window_idx)` where `window_idx = pos_0based / 65_536`.

Uncompressed SoA block payload:
1. `site_count: u32`
2. `pos_deltas`: `site_count` unsigned LEB128 varints (`pos_0 - window_idx * 65536`, then
   `pos_i - pos_{i-1} > 0`)
3. `valid_cov` (`n`): `site_count` unsigned LEB128 varints (`u16`)
4. `minor_count` (`min(k, n - k)`): `site_count` unsigned LEB128 varints (`u16`)
5. `side_bits`: `ceil(site_count / 8)` bytes; bit `i` is `1` iff `k > n - k` (so `k = n - minor`),
   else `0` (`k = minor`).

The SoA payload is Zstd-compressed (level 3). When `flags & 1 != 0`, the Zstd bytes are sealed
with `EnvelopeCryptor::encrypt_with_aad(subject_id, zstd_bytes, aad)` where:
```text
aad = "WMTH2:{subject_id}:{contig}:{mod_kind_u8}:{haplotype_u8}:{window_idx}"
```

### 2.3 Sorted Block Index

Starts at `index_offset` (from the EOF trailer):
- `entry_count: u32`
- `entries`: `entry_count` fixed `32`-byte records sorted by
  `(contig_idx, mod_kind, haplotype, window_idx)`:

| Field | Type | Description |
|---|---|---|
| `contig_idx` | `u32` | Index into `header_meta.contigs` |
| `mod_kind` | `u8` | `0` = `5mC`, `1` = `5hmC` |
| `haplotype` | `u8` | `0` = `combined`, `1` = `hap1`, `2` = `hap2`, `3` = `unassigned` |
| `reserved` | `u16` | `0` |
| `window_idx` | `u32` | `pos_0based / 65_536` |
| `site_count` | `u32` | Number of CpG sites in block |
| `byte_offset` | `u64` | Absolute byte offset of block payload |
| `byte_len` | `u32` | On-disk byte length of block payload |
| `block_crc32` | `u32` | IEEE CRC32 of on-disk block payload |

### 2.4 Fixed 24-Byte EOF Trailer

| Field | Type | Description |
|---|---|---|
| `index_offset` | `u64` | Byte offset of Block Index |
| `index_len` | `u64` | Byte length of Block Index |
| `index_crc32` | `u32` | IEEE CRC32 of Block Index |
| `trailer_magic` | `[u8; 4]` | `b"WM2E"` |

---

## 3. Shared-State Sync Policy

`meth/` is excluded from `SHARED_DIRS` in `crates/warptile-cli/src/shared_files.rs` so remote
`gs://` / S3 metadata sync never eagerly downloads full-cohort methylation files.
