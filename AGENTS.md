# Warptile Repository Guidance

Shared instruction source for all coding agents working in `warptile`.
Keep vendor entry files (`CLAUDE.md`, `GEMINI.md`) as thin `@AGENTS.md` pointers.

## Architecture (Three-Axis MVCC)

1. **Axis 1 — Immutable Callset & Assembly Capsules (`.warp`, WiscKey Blob Tier)**:
   Immutable `CallsetId(u64)` capsules packed up to 64 per `.blob` pack, seekable
   Zstd contig groups, SHA-256 deduplicated VCF header templates, optional
   `Crypt4GH`-compatible envelope DEK hooks, Lossless Clinical & Quantized Biobank
   modes, `AssemblyCapsule` trait boundary, and $O(|E_{v1}| + |E_{v2}|)$ streaming
   `CapsuleDiffer`.
2. **Axis 2 — Locus-Major `SubjectStripe` Super-Tiles (`.wtl`, Hot Query Tier)**:
   `SubjectStripeId = GlobalSubjectId >> 16` ($W = 65{,}536$ humans/stripe,
   `LocalSubjectId(u16)`), sparse `ModalitySlot(0..=7)`, `64 kb` window × up to
   256 stripes per Super-Tile, `coitrees`-indexed boundary-crossing surrogates,
   Super-Tile-local Common (`k_stripe >= 512`) vs. Rare (`k_stripe < 512`) plane
   split, `SubthresholdAltWitness`, detached `FieldId(u32)` sub-columns, rank
   cell overlays, `AlleleUid` pangenome/VRS generalization, and co-partitioned
   `AlleleAnnotationTable`.
3. **Axis 3 — Complement-Polarity BSI `AN`, Spanning Deletions (`*`) & Ploidy**:
   Window-clipped 4-band callability encoded as complement `Uncallable` Roaring
   bitplanes with `is_complement` polarity flip + `4 kb` checkpoints + XOR deltas,
   `SpanningDeletion (*)` bitplanes, `PAR`/`non-PAR` sex-karyotype masks,
   `PloidyException`, `chrM` `LogHeteroplasmy`, physically disjoint Somatic
   partition, and Three-Factor Callability + 8-KiB L1-cache bitwise `ANDNOT`
   precedence cascade.

## Engineering Contract

```bash
make dev        # Check toolchain and fetch locked dependencies
make quality    # rustfmt check, clippy --all-targets -D warnings, <650-line gate
make test-fast  # Unit tests for libs and bins
make ci-check   # quality + full workspace tests + rustdoc -D warnings
make bench      # Quick criterion benchmark smoke run
```

- **Edition 2024**, stable Rust, 10-crate workspace under `crates/`.
- **`#![forbid(unsafe_code)]`** across all crates.
- **Strict Clippy lints** (`all`, `pedantic`, `unwrap_used`, `expect_used`,
  `panic`, `cast_possible_truncation`, `indexing_slicing` denied in non-test code).
  Never use slice indexing `s[i]`, truncating `as` casts, `.unwrap()`,
  `.expect()`, or `panic!()` outside tests/benches.
- **File size budget**: Every authored source, config, script, and doc file MUST
  contain **fewer than 650 physical lines** (`<= 649`), enforced by
  `scripts/check_file_size.sh` (`Cargo.lock` excluded).
- **Wire types**: Use explicit `u16`/`u32`/`u64` (`ByteOffset`, `ByteLen`,
  `CohortCount`, `LocalSubjectId`, `SubjectStripeId`) — never `usize` or `i32`
  for wire offsets or cohort counts.
- **Zero lock-in**: Open binary specs live in `docs/spec/`. Put substantial
  implementation plans and ADRs in `.planning/`.

## Cloud Test Limits (Google Compute Engine)

Current quotas; check the usage before every launch, since they cover all running VMs of the project:

- `CPU_QUOTA` 512 in total; `GPU_QUOTA` 1 (queue GPU jobs one after another).
- `cloud-region`: `SSD_TOTAL_GB` 2,000 (`pd-balanced` counts too), 200 N2, 100 C2D and 16 N2D CPUs, 16 addresses.
- Use N2 or C2D for CPU jobs. Avoid C2 (limit 8) and C3 (limit 24) for large batches.
- State the cost and get the user's OK before starting VMs. On a quota error, wait a few minutes and retry.
