# Contributing to Warptile

Thank you for your interest in contributing to **Warptile**. This guide covers
the local development workflow, engineering contract, data-privacy rules, and
pull request process.

All participation in this repository is governed by our
[Code of Conduct](CODE_OF_CONDUCT.md). To report a security vulnerability, use
the private workflow in [SECURITY.md](SECURITY.md) rather than a public issue.

## Local Development Workflow

Warptile is a 10-crate Rust workspace under `crates/` targeting **Rust Edition
2024** with an MSRV of **1.95** (the workspace development toolchain is pinned
in `rust-toolchain.toml`).

```bash
make dev        # Verify toolchain versions and fetch locked dependencies
make quality    # cargo fmt --check, clippy --all-targets -D warnings, <= 649 line gate
make test-fast  # Fast unit tests for workspace libraries and binaries
make ci-check   # Full quality gate, workspace tests, and rustdoc -D warnings
make docs       # Build workspace API documentation with warnings denied
```

Additional targeted targets in the `Makefile`:

```bash
make bench         # Quick Criterion benchmark smoke run
make test-release  # Optimized build + release-mode verification suite
make parity        # Synthetic parity suite (requires bcftools + fill-tags)
```

For crate-scoped iteration, prefer `cargo test --locked -p <crate>` before
running `make ci-check`.

## Workspace Layout

| Crate | Responsibility |
| --- | --- |
| `crates/warptile-core` | Core domain types, fixed-width wire IDs, and shared error/trait boundaries |
| `crates/warptile-codec` | Pure-Rust `RoaringBitmap`, `WSYL` haplotype compression, and SIMD bitplane codecs |
| `crates/warptile-capsule` | Axis 1 immutable `.warp` capsules, `.blob` packs, `WARPENC1` AEAD, and `CapsuleDiffer` |
| `crates/warptile-stripe` | Axis 2/3 `.wtl` super-tiles, `coitrees` boundary index, BSI `AN`, and `ANDNOT` cascade |
| `crates/warptile-catalog` | Partitioned MVCC catalog (V9 `WMDR\x01`), WAL, compaction, cloud/KMS, and `WarptileEngine` |
| `crates/warptile-analytics` | GWAS, SPA, REGENIE/LOCO, `gene-test`, PCA/OADP, sparse LD, clinical `diagnose`, somatic |
| `crates/warptile-io` | VCF/gVCF/BCF, PGEN, BGEN, VG `.gbz`/rGFA/GAF/PAF, Tabix/CSI, and Arrow/Parquet I/O |
| `crates/warptile-sql` | DataFusion-powered read-only `warptile sql` query engine |
| `crates/warptile-cli` | `warptile` CLI binary and GA4GH Beacon v2 HTTP server (`warptile serve --beacon-v2`) |
| `crates/warptile-py` | Zero-copy PyO3 `__arrow_c_stream__` Python bindings for Polars, DuckDB, and PyArrow |

## Engineering Contract

Every code, script, config, and documentation change must uphold these
repository invariants (CI enforces items 1–3 automatically; items 4–6 are
enforced in code review):

1. **Zero `unsafe` code**: `#![forbid(unsafe_code)]` is enabled workspace-wide.
   Do not introduce `unsafe` blocks, FFI shortcuts, or crates that require
   bypassing this guarantee without prior architectural discussion.
2. **Strict Clippy lints**: Workspace lints deny `all`, `pedantic`,
   `unwrap_used`, `expect_used`, `panic`, `cast_possible_truncation`, and
   `indexing_slicing` in non-test code.
   - Avoid slice indexing `s[i]` — use `.get(i)` or iterators.
   - Avoid truncating `as` casts — use `TryFrom`/`TryInto` or checked helpers.
   - Never call `.unwrap()`, `.expect()`, or `panic!()` outside tests and
     benchmarks; propagate structured errors (such as `CoreError`, defined with
     `thiserror` in `warptile-core`).
3. **File size budget (`<= 649` physical lines)**: Every authored source,
   configuration, script, and documentation file must contain **fewer than 650
   physical lines** (`<= 649`, `Cargo.lock` excluded), enforced by
   `./scripts/check_file_size.sh`. Split cohesive modules rather than letting a
   file drift past the limit.
4. **Explicit fixed-width wire types**: All on-disk, network, and binary codec
   types must use explicit width types (`u16`, `u32`, `u64`, such as
   `ByteOffset`, `ByteLen`, `CohortCount`, `LocalSubjectId`, `SubjectStripeId`).
   Never serialize `usize` or `i32` for wire offsets or cohort counts.
5. **Open binary specifications (zero lock-in)**: Every wire or on-disk format
   is documented under [`docs/spec/`](docs/spec/). Any change that adds or
   modifies a binary format, magic header, manifest version, or sidecar layout
   must update the corresponding spec before or alongside the implementation.
6. **Zero patient data**: Never commit, paste, or upload real patient
   genotypes, VCF/BCF/PGEN/BGEN files, sample identifiers, pedigrees, or
   clinical phenotypes in code, test fixtures, benchmarks, issues, or pull
   requests. All tests and reproducers must use minimal synthetic data.

## Reporting Bugs and Proposing Features

- **Bug reports**: Open an issue using the
  [Bug report](.github/ISSUE_TEMPLATE/bug_report.yml) form. Include your
  `warptile --version` output, OS/cluster environment, exact command line, logs,
  and a minimal synthetic reproducer. Confirm that no patient data is attached.
- **Feature requests**: Open an issue using the
  [Feature request](.github/ISSUE_TEMPLATE/feature_request.yml) form describing
  the genomic or analytical use case, proposed CLI/API behavior, and
  alternatives considered. For substantial format or architectural proposals,
  discuss the design on an issue before opening a large PR.

## Submitting Pull Requests

1. Fork the repository and branch from `main`.
2. Keep pull requests focused on one logical change with clear, imperative
   commit messages (e.g. `Fix sparse LD window boundary check`).
3. Add or update unit/integration tests covering new behavior or bug fixes.
   Regression fixes should include a synthetic test that fails before the fix
   and passes after.
4. Update relevant documentation:
   - Update [`docs/spec/`](docs/spec/) for any wire or storage format changes.
   - Update user-facing CLI/API docs when flags, outputs, or defaults change.
   - Add a concise entry under `## [Unreleased]` in [CHANGELOG.md](CHANGELOG.md)
     for user-visible changes.
5. Run `make ci-check` locally and verify that formatting, Clippy, the
   `<= 649`-line file size gate, all tests, and rustdoc pass cleanly.
6. Complete the [pull request template](.github/PULL_REQUEST_TEMPLATE.md) when
   opening your PR, noting the checks you ran and any upgrade or format impact.

## License

Warptile is licensed under the [MIT License](LICENSE). By submitting a
contribution to this repository, you agree that your work will be licensed under
the MIT License as stated in `LICENSE`, without any additional terms or
conditions.
