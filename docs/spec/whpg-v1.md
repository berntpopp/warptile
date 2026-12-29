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
| n_samples (u32): cohort subject count                                |
| cohort_digest ([u8; 32]): SHA-256 cohort/window validity digest      |
| [if has_window == 1]: contig_id (u16) | window_idx (u32)             |
| backing_payload (variable, see Section 2)                            |
| body_crc32 (u32): IEEE CRC32 over all preceding bytes                |
+----------------------------------------------------------------------+
```

## 2. Backing Payloads

### 2.1 `backing_kind = 1` (`WSYL`)

- `block_count: u32`
- Repeated `block_count` times:
  - `block_len: u32 | block_bytes: [u8; block_len]` — one encoded `WSYL` v1 block
    (see [wtl-supertile-v1.md](wtl-supertile-v1.md) Section 5.1 item 5).

### 2.2 `backing_kind = 0` (`Clades`)

- `clade_count: u32`
- Repeated `clade_count` times:
  - `member_count: u32 | members: member_count × u32` (each `< n_samples`)
- `variant_count: u32`
- Repeated `variant_count` times:
  - `posting_count: u32 | postings: posting_count × (clade_id: u32, dosage: u8)`
    where `clade_id < clade_count` and `dosage ∈ {1, 2}`.

## 3. Validation & Invalidation Contract

1. Decoders MUST verify `body_crc32` over the entire header + payload BEFORE allocating
   backing vectors.
2. Unknown `version`, unknown `backing_kind`, `has_window > 1`, `reserved != 0`, out-of-range
   sample/clade indices, invalid dosage weights, and trailing bytes MUST be rejected.
3. Allocation capacities MUST be bounded by remaining payload bytes to prevent hostile-input
   OOM.
4. `cohort_digest` binds the graph to the window's active cohort state (window ID, active
   subject bitmaps, and tile object/version identities); any erasure, callset replacement,
   or compaction produces a different digest so stale graphs are rejected via
   `PhasedHaplotypeGraph::is_valid_for_digest`.
