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
| `16` | `8` | `u64` | `raw_len` | Exact uncompressed payload byte length |
| `24` | `32` | `[u8; 32]` | `context_digest` | SHA-256 fingerprint binding phenotypes, covariates, LOCO options, modality, filters, and store snapshot |
| `56` | `4` | `u32` | `crc32` | IEEE CRC32 computed over header bytes `[0..56]` concatenated with compressed body `[60..]` |
| `60` | variable | `[u8]` | `zstd_payload` | Standard Zstd frame decompressing to exactly `raw_len` bytes |

### Integrity & Safety Rules

1. **Header-inclusive CRC32**: Readers MUST compute CRC32 over bytes `[0..56]` followed by
   `[60..]` and reject any mismatch before decompressing.
2. **Dynamic geometry-bounded streaming decompression**: Writers MUST reject contig counts above
   `1,024` (`MAX_WLOC_CONTIGS`). Readers MUST compute the maximum plausible payload length for
   the expected `(trait_names, subjects)` at up to `1,024` contigs before decompressing,
   stream-decompress with a hard `raw_len + 1` byte limit, verify
   `raw_len == exact_expected_bytes(trait_names, n_contigs, n_subjects)`, and confirm zero
   trailing bytes.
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

`context_digest` is the SHA-256 hash of domain tag `warptile-wloc-v1-context`, followed in exact
order by:

1. Store snapshot & policy identity:
   - `snap.seq: u64`, `snap.last_lsn: u64`
   - `shredded_count: u64` + sorted `shredded_subject_id: u64` entries
   - `effective_query_policy.min_ref_band: u8` (captures `--min-gq` / store policy)
   - `storage_profile: u8`
2. LOCO options & modality:
   - `options.max_sites: u64`, `options.min_maf.to_bits(): u64`, `options.min_call_rate.to_bits(): u64`
   - `modality: u8` (`0xFF` when `None`, else `ModalitySlot::as_u8()`)
   - `has_depth_filter: u8` (`0` or `1`)
3. CLI filter `extra_tag` (`len: u64` + bytes), encoding:
   - `trait_kind: u8` (`0` = quantitative, `1` = case-control)
   - `has_min_depth: u8` + `min_depth: u32` (`0` when absent), followed when `has_min_depth == 1`
     by a 32-byte `coverage_sidecar_digest` = `SHA-256("warptile-wloc-v1-coverage" || n_subjects: u64 || for each sorted subject: subject_id: u64 || sha256_len: u64 || track.sha256 || targets: u8 || levels_len: u64 || levels: [u32] || bases_len: u64 || bases: [u64])`
   - `has_genotypes_expr: u8` + (`len: u64` + UTF-8 `--genotypes` expression)
   - `define_count: u64` + each `--define` entry (`len: u64` + UTF-8 bytes)
   - `definition_file_count: u64` + each `--definitions` file's raw contents (`len: u64` + bytes)
   - Optional trailing `--assume-hom-ref` suffix (omitted when inactive, preserving legacy digests):
     literal `b"assume-hom-ref-v1"` followed by `1_u8` (genome-wide) or `2_u8` + `n_contigs: u64`
     + per sorted contig `(contig_id: u32, n_spans: u64, [(start_0based: u32, end_0based_excl: u32)])`.
4. Named trait columns: `n_traits: u64`, then per trait: `name_len: u64`, UTF-8 `name`,
   `n_subjects: u64`, then per subject: `0_u8` (`None`) or `1_u8` + `value.to_bits(): u64`.
5. Named covariate columns: same layout as trait columns.

Because the store snapshot and shredded subject set are bound into `context_digest`, **any
subsequent store commit or GDPR subject erasure automatically invalidates previously saved
`.wloc` files** on `--load-loco`. Operators performing GDPR erasure MUST also delete any
exported `.wloc` files on disk because Step-1 predictions are derived from cohort genotypes and
phenotypes.
