# VEP seen-allele sidecar (`.vep_seen`), version 1

A `.vep_seen` file is a local-only cache sidecar beside an annotation layer
(`docs/spec/wann-layer-v1.md`) that records alleles already sent to an external VEP / `vep-rs`
process during `warptile annotate --vep` for which VEP returned no annotation row in any window
written to `<name>.wann`.

Without this sidecar, windows with zero annotated alleles are omitted from `<name>.wann`, so
subsequent incremental `annotate --vep` runs would repeatedly re-query those same alleles forever.

## Location and Sharing

Sidecar files live at:

```text
warptile_meta/annotations/.vep_cache/<name>.vep_seen
```

They are **strictly local** to local (non-shared) stores:

- `warptile_meta/annotations/.vep_cache/` is a hidden subdirectory, so `shared_files()` (which
  enumerates only regular files directly inside `warptile_meta/annotations/`) never uploads or
  replicates `.vep_seen` files to remote buckets.
- On **shared (`gs://`) stores** (detected via `warptile_meta/.shared.json`), Warptile keeps **no**
  `.vep_cache/` or `.vep_seen` sidecar at all, returns an empty set from `load_vep_seen`, and
  removes any pre-existing `.vep_cache/` directory so local caches can never retain `AlleleUid`s
  erased remotely on another host (and remote publishing strips `vep.program`/`vep.arguments` from
  `.wann` regardless).
- No raw program paths or command-line arguments are stored in `.vep_seen`; only a 32-byte
  SHA-256 fingerprint is written.

## Binary Layout

Integers are little-endian. `varint` is unsigned LEB128. `AlleleUid` is the fixed 64-byte wire
encoding (`coord_system[24] || anchor_sort_key[16] || vrs_digest[24]`).

| Offset / Order | Type | Content |
|---|---|---|
| 0..8 | `[u8; 8]` | Magic: `WVEP\x01\x00\x00\x00` |
| 8..12 | `u32` | IEEE CRC32 checksum of the body (bytes `12..`) |
| body 0..32 | `[u8; 32]` | SHA-256 VEP fingerprint (see below) |
| body 32.. | `varint` | `count`: number of `AlleleUid` entries |
| body ... | `[u8; 64] * count` | Sorted, deduplicated `AlleleUid`s absent from `<name>.wann` |

No trailing bytes are permitted after the final `AlleleUid`.

### VEP Fingerprint (`[u8; 32]`)

Computed as `SHA-256` over:

```text
program_utf8 || (0x00 || normalized_arg_utf8)* || 0x00 || parser_version_u64_le
```

where `normalized_arg_utf8` excludes only verified execution-only flags (`--fork`, `--buffer_size`,
`--buffer-size`, `--threads`, `--stats_file`, `--warning_file`, `--compress_output`, `--quiet`,
`-q`, `--verbose`, `-v`, `--no_progress`, `--no-progress`, `--no_stats`, `--no-stats`,
`--force_overwrite`). Semantic flags (including `-t` / `--terms`, `--plugin`, `--custom`,
`--assembly`, `--dir`, `--cache`, and any unrecognized flag) are preserved in order.

## Content Invariant & Commit Order

1. **Minimal set**: Only alleles absent from every window of the committed `<name>.wann` are
   stored: `(prev_seen ∪ newly_sent) \ uids_in_written_windows`. Annotated alleles (and unannotated
   alleles in windows that contain at least one annotated allele) are already recorded in the
   `SiteBlock`s of `<name>.wann`. If the resulting set is empty, `<name>.vep_seen` is removed.
2. **Post-`write_layer` commit**: Sent allele UIDs are staged in memory only after the VEP child
   exits with status 0, and committed to `<name>.vep_seen` only **after** `write_layer()`
   atomically writes `<name>.wann`. A failure or crash before `write_layer()` leaves the previous
   `.vep_seen` untouched so unsaved alleles are queried again on the next run.
3. **Non-fatal sidecar I/O**: A failure writing `<name>.vep_seen` after `<name>.wann` has been
   committed logs a warning rather than failing the import.
4. **Non-VEP overwrite**: Overwriting `<name>.wann` from `--input` files deletes
   `<name>.vep_seen`.
5. **Load validation**: Readers verify magic, CRC32, trailing EOF, and exact 32-byte fingerprint
   match; absent, mismatched, or corrupt sidecars are ignored safely during `annotate --vep`.

## Erasure (`delete --shred-subject`)

During `erase_alleles`:

- On shared stores (`warptile_meta/.shared.json` present), any pre-existing
  `warptile_meta/annotations/.vep_cache/` directory is removed (propagating `CoreError::Storage`
  on failure).
- On local stores, Warptile enumerates every `*.vep_seen` entry directly inside
  `warptile_meta/annotations/.vep_cache/` (including orphaned sidecars without a `.wann` file):
  - Decodable sidecars have erased `AlleleUid`s removed and are atomically rewritten (or deleted if
    empty).
  - Unreadable or corrupt sidecars are deleted so erased alleles cannot survive; failure to delete
    fails the erasure with `CoreError::Storage`.
