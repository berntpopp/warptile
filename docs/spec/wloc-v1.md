# WLOC v1 Binary Format Specification (`warptile --save-loco` / `--load-loco`)

Open binary specification for persisted REGENIE Step-1 Leave-One-Chromosome-Out (LOCO)
predictions produced by `warptile gwas --loco --save-loco <PATH>` and consumed via
`--load-loco <PATH>`.

All multi-byte integers and IEEE-754 bit patterns are encoded in **little-endian** byte order
using explicit fixed-width wire types (`u8`, `u16`, `u32`, `u64`). Platform-dependent types
(`usize`, `isize`) are never serialized.

## File Layout

| Byte Offset | Size | Type | Field | Description |
|-------------|------|------|-------|-------------|
| `0` | `8` | `[u8; 8]` | `magic` | ASCII `WLOC` followed by `\x01\x00\x00\x00` |
| `8` | `4` | `u32` | `version` | Format version (`1`) |
| `12` | `4` | `u32` | `flags` | Reserved bitflags (must be `0`) |
| `16` | `8` | `u64` | `raw_len` | Exact uncompressed payload byte length (`<= 536_870_912`) |
| `24` | `32` | `[u8; 32]` | `context_digest` | SHA-256 fingerprint binding phenotypes, covariates, LOCO options, modality, depth filter, and store snapshot |
| `56` | `4` | `u32` | `crc32` | IEEE CRC32 computed over header bytes `[0..56]` concatenated with compressed body `[60..]` |
| `60` | variable | `[u8]` | `zstd_payload` | Standard Zstd frame decompressing to exactly `raw_len` bytes |

### Integrity & Safety Rules

1. **Header-inclusive CRC32**: Readers MUST compute CRC32 over bytes `[0..56]` followed by
   `[60..]` and reject any mismatch before decompressing.
2. **Bounded streaming decompression**: Readers MUST reject `raw_len > 536_870_912` (512 MiB)
   and stream-decompress with a hard byte limit rather than pre-allocating untrusted `raw_len`,
   verifying that the decompressed byte count equals `raw_len` exactly with zero trailing bytes.
3. **Atomic private creation**: Writers MUST write to a sibling temporary file with `0600`
   permissions (on Unix), `fsync`, and atomically rename into place.

## Uncompressed Binary Payload

Sequentially packed with zero padding:

1. `sites: u64` — number of predictor sites used in Step 1.
2. `has_usable_sites: u8` (`0` = absent / thinned, `1` = present).
3. `usable_sites: u64` — exact usable-site count when `has_usable_sites == 1`, else `0`.
4. `total_usable_sites: u64` — total usable autosomal predictor sites discovered before thinning.
5. `block_size: u64` — Level-0 ridge block size used (`<= 1000`).
6. `n_traits: u32` — number of traits (`T`).
7. `n_contigs: u32` — number of autosome contigs (`C`).
8. `n_subjects: u32` — number of live subjects (`N`).
9. **Trait descriptors** (repeated `T` times):
   - `name_len: u32` + `name_bytes: [u8; name_len]` (valid UTF-8)
   - `explained_bits: u64` (`f64::to_bits()`)
10. **Contig IDs** (repeated `C` times):
    - `contig_id: u16`
11. **Subject IDs** (repeated `N` times):
    - `subject_id: u64` (`GlobalSubjectId`)
12. **Per-contig prediction tensor** (repeated `T * C * N` times, trait-major, then contig-major,
    then subject-major):
    - `value_bits: u32` (`f32::to_bits()`, preserving `NaN` bit patterns exactly for non-participating
      subjects).

## Context Binding & GDPR Erasure Invalidation

`context_digest` is the SHA-256 hash of domain tag `warptile-wloc-v1-context`, followed by:
- Store snapshot sequence (`seq`), `last_lsn`, counts summary, and sorted shredded subject IDs.
- Modality slot tag, `LocoOptions` (`max_sites`, `min_maf`, `min_call_rate`), and depth filter
  thresholds (`min_depth`, `min_fraction`, `min_ratio`, `min_gq`).
- Every trait name and exact per-subject phenotype `Option<f64>` value (`to_bits()`).
- Every covariate name and exact per-subject covariate `Option<f64>` value (`to_bits()`).

Because the store snapshot and shredded subject set are bound into `context_digest`, **any
subsequent store commit or GDPR subject erasure automatically invalidates previously saved
`.wloc` files** on `--load-loco`. Operators performing GDPR erasure MUST also delete any
exported `.wloc` files on disk because Step-1 predictions are derived from cohort genotypes and
phenotypes.
