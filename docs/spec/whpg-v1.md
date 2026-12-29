# `WHPG` v1 — Persistent `PhasedHaplotypeGraph` Binary Specification

Versioned, CRC32-verified binary wire format for persisting a window-scoped
`PhasedHaplotypeGraph` (`crates/warptile-analytics/src/analytics_svqtl_graph_wire.rs`),
enabling sublinear $O(U)$ Mailman `X^T Y` GWAS, `X · W` PRS scoring, and diploid LD $r^2$
queries across runs without rebuilding the haplotype graph from `.wtl` tiles.

All multi-byte integers are **little-endian** and use explicit fixed-width wire types
(`u8`, `u16`, `u32`, `u64`; never `usize`).

## 1. File Envelope

```text
+----------------------------------------------------------------------+
| magic (4 B): "WHPG"                                                  |
| version (u8): 1                                                      |
| backing_kind (u8): 0 = Clades, 1 = WSYL                              |
| has_window (u8): 0 or 1                                              |
| reserved (u8): must be 0                                             |
| n_samples (u32): live cohort subject count (<= 1,048,576)            |
| cohort_digest ([u8; 32]): SHA-256 cohort/window/policy digest        |
| [if has_window == 1]: contig_id (u16) | window_idx (u32)             |
| backing_payload (variable, see Section 2)                            |
| allele_uid_count (u32): 0 or equal to variant_count                  |
| allele_uids (allele_uid_count × [u8; 64]): exact AlleleUid bytes     |
| body_crc32 (u32): IEEE CRC32 over all preceding bytes                |
+----------------------------------------------------------------------+
```

## 2. Backing Payloads

### 2.1 `backing_kind = 1` (`WSYL`)

- `block_count: u32` (`<= 1,048,576`)
- Repeated `block_count` times:
  - `block_len: u32 | block_bytes: [u8; block_len]` — one encoded `WSYL` v1 block
    (see [wtl-supertile-v1.md](wtl-supertile-v1.md) Section 5.1 item 5) with
    `block.universe() >= n_samples`.

### 2.2 `backing_kind = 0` (`Clades`)

- `clade_count: u32` (`<= 1,048,576`)
- Repeated `clade_count` times:
  - `member_count: u32` (`<= n_samples`) `| members: member_count × u32` (each `< n_samples`)
- `variant_count: u32` (`<= 1,048,576`)
- Repeated `variant_count` times:
  - `posting_count: u32` (`<= 2 * clade_count`) `| postings: posting_count × (clade_id: u32, dosage: u8)`
    where `clade_id < clade_count` and `dosage ∈ {1, 2}`.

## 3. Validation, GDPR Compaction & Invalidation Contract

1. Decoders MUST verify `body_crc32` over the entire header + payload BEFORE allocating
   backing vectors.
2. Unknown `version`, unknown `backing_kind`, `has_window > 1`, `reserved != 0`,
   `n_samples > 1,048,576`, `n_samples > block.universe()` (for `WSYL`), cumulative
   decoded memory `sum(block.universe() * 4 + block.dict_len * 8) > 128 MiB` across
   `WSYL` blocks (peeked from each block's header bytes `6..10` and `11..13` before
   decoding to bound both syllable-ID and dictionary RAM), out-of-range or
   non-ascending sample/clade/posting entries, invalid dosage weights, mismatched
   `allele_uid_count`, and trailing bytes MUST be rejected.
3. Allocation capacities MUST be bounded by remaining payload bytes to prevent hostile-input
   OOM.
4. Window graphs built by `build_window_haplotype_graph` compact `WSYL` blocks strictly onto
   live cohort subjects (`0..live_count`), purging every erased or non-cohort subject's
   haplotypes and unreferenced dictionary syllables before serialization (zero GDPR residual).
   Rare heterozygotes preserve `1|0` vs `0|1` order from `WPHS` (or are marked unphased when
   no `WPHS` block is present).
5. `cohort_digest` (computed by `window_graph_digest` and verified by
   `load_validated_window_haplotype_graph`) hashes window ID, contig ploidy kind, modality,
   assay scopes, `min_ref_band`, call-filter presence, WAL state, site QC state, active
   cohort subjects, stripe generations/LSNs, and `.wtl` tile object/part/aux keys so any
   erasure, replacement, compaction, or policy change invalidates stale sidecars.
