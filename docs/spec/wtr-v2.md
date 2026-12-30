# `.wtr` v2 (`WTRG\x02`) Tandem-Repeat Catalog Binary Specification

This document specifies the open binary format for Warptile per-contig tandem-repeat
catalog shards (`warptile_meta/tr/c<contig_id>.wtr`), version 2 (`WTRG\x02`).

All multi-byte integers are **little-endian**, fixed-width (`u8`/`u16`/`u32`/`u64`).
Length-prefixed strings (`str_u32`) and byte slices (`bytes_u32`) carry a `u32` byte
length followed by raw UTF-8 or opaque bytes.

---

## 1. File Framing

```text
+------------------------------------------------------------------+
| Header (28 bytes, plaintext)                                     |
|   magic:       [u8; 8] = b"WTRG\x02\x00\x00\x00"                 |
|   chunk_count: u32     (number of locus chunks N)                |
|   flags:       u32     (bit 0 = 1 => per-chunk AEAD encrypted)   |
|   locus_count: u32     (total loci across all chunks)            |
|   call_count:  u64     (total sample calls across all chunks)    |
+------------------------------------------------------------------+
| Chunks 0 .. N-1                                                  |
|   payload_len: u32                                               |
|   payload:     [u8; payload_len]                                 |
+------------------------------------------------------------------+
| Trailing Directory                                               |
|   dir_payload_len: u32                                           |
|   dir_payload:     [u8; dir_payload_len]                         |
+------------------------------------------------------------------+
| Footer (12 bytes)                                                |
|   dir_offset: u64  (byte offset of dir_payload_len from byte 0)  |
|   crc32:      u32  (IEEE CRC32 of bytes[0..file_len - 4])        |
+------------------------------------------------------------------+
```

### Encryption & Compression

- Each chunk `i` is Zstd-compressed (level 3) with a strict uncompressed cap of
  `64 MiB` (`67,108,864` bytes) enforced on both encode and decode.
- When `flags & 1 == 1`, each compressed chunk `i` is independently sealed with
  `EnvelopeCryptor::encrypt_with_aad` under the shared store-keyring scope
  (`GlobalSubjectId(u64::MAX)`) using AAD `<shard_aad>:c<i>` (e.g., `tr/c4.wtr:c0`).
- The trailing directory is likewise Zstd-compressed and, when `flags & 1 == 1`,
  sealed with AAD `<shard_aad>:dir`. Readers MUST fail closed if `flags & 1 == 1`
  and no keyring/cryptor is provided.
- No patient names are persisted in `.wtr` shards (`sample_name` is cleared to `""`
  before encoding and hydrated from the store's sample catalog at query time).

---

## 2. Trailing Directory (`O(1)` Locus Lookup)

Decompressing (and decrypting when `flags & 1 == 1`) `dir_payload` yields:

```text
chunk_offsets: [u64; chunk_count]  // byte offset of each chunk's payload_len
entry_count:   u32                 // number of loci L
entries[0..L] (sorted ascending by UTF-8 trid):
  trid:      str_u32
  chunk_idx: u32                   // 0 <= chunk_idx < chunk_count
```

To look up a single locus by exact `trid`, a reader verifies the trailing CRC32,
seeks to `dir_offset`, decodes only the directory, binary-searches `entries` for
`trid`, seeks to `chunk_offsets[chunk_idx]`, and decrypts/decompresses only that
single chunk.

---

## 3. Uncompressed Chunk Payload

```text
locus_count: u32
loci[0..locus_count]:
  trid:             str_u32
  contig:           str_u32
  contig_id:        u16
  start_0based:     u32
  end_0based_excl:  u32            // MUST satisfy end_0based_excl >= start_0based
  pathogenic_units: u32            // u32::MAX => None
  motif_count:      u16
  motifs[0..motif_count]: str_u32

  call_count:       u32
  calls[0..call_count] (sorted ascending by subject_id):
    subject_id:     u64
    sample_name:    str_u32        // "" on disk
    phased:         u8             // 0 = unphased, 1 = phased
    gq:             u16            // u16::MAX => None
    flags:          u16            // TrCallFlags bitmask
    tralala_meta:   str_u32        // verbatim FILTER/FT/CLASS/RUS metadata
    ploidy:         u8
    alleles[0..ploidy]:
      present:      u8             // 0 => missing allele (no further fields), 1 => called
      [if present == 1]:
        length_bp:        u32
        motif_count_len:  u16
        motif_counts:     [u32; motif_count_len]  // u32::MAX => unmeasured motif
        repcn:            u32      // u32::MAX => None (FORMAT/REPCN)
        ci_lo:            u32      // u32::MAX => None (FORMAT/REPCI low)
        ci_hi:            u32      // u32::MAX => None (FORMAT/REPCI high)
        ap_bps:           u16      // u16::MAX => None, else 0..=10_000 (FORMAT/AP)
        span_reads:       u16      // u16::MAX => None (FORMAT/SD or FORMAT/ADSP)
        meth_bps:         u16      // u16::MAX => None, else 0..=10_000 (FORMAT/AM or FORMAT/METH)

  vntr_mut_count:   u32
  vntr_muts[0..vntr_mut_count] (sorted by (subject_id, pos_0based)):
    subject_id:     u64
    pos_0based:     u32
    gt:             str_u32
    filter:         str_u32
    info:           str_u32
```

### `TrCallFlags` Bitmask (`u16`)

| Bit | Mask | Name | Meaning |
|---|---|---|---|
| 0 | `0x0001` | `PASS` | VCF `FILTER` and optional `FORMAT/FT` are `PASS` or `.` |
| 1 | `0x0002` | `SECOND_COPY_UNSEEN` | `tralala` `SECOND_COPY_UNSEEN` flag present |
| 2 | `0x0004` | `MOTIF_SWITCH` | `tralala` `RUS` indicates a non-reference repeat motif |
| 3 | `0x0008` | `HAS_VNTR_MUT` | Sample has at least one attached `<VNTRMUT>` at this locus |

---

## 4. Backwards Compatibility (`WTRG\x01`)

Readers MUST transparently accept:
1. Plaintext `WTRG\x01\x00\x00\x00` files (defaulting `repcn`/`ci_lo`/`ci_hi`/`ap_bps`/`gq`
   to `None`, `flags` to `PASS`, `tralala_meta` to `""`, and `vntr_muts` to empty).
2. Legacy `WTCE\x01\x00\x00\x00` whole-file AEAD envelopes wrapping `WTRG\x01`.
3. Any higher `WTRG` major version (`>= \x03`) MUST be rejected with a clear upgrade error.
