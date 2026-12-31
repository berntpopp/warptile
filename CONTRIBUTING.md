# Contributing to Warptile

By taking part in this project, you agree to the [Code of Conduct](CODE_OF_CONDUCT.md). Report
security vulnerabilities privately as described in [SECURITY.md](SECURITY.md), not in a public
issue.

## Local development workflow

Warptile is a 10-crate Rust workspace under `crates/` targeting **Rust Edition 2024** with an MSRV
of **1.95** (pinned in `rust-toolchain.toml`).

```bash
make dev        # Fetch dependencies, enable the pre-push hook, list missing tools
make hygiene    # Seconds: format, file size, privacy, workflows, scripts, spelling, unused deps
make quality    # hygiene + clippy with and without default features
make test-fast  # Fast unit tests for workspace libraries and binaries
make ci-check   # Everything that CI runs for a pull request
make docs       # Build workspace API documentation with warnings denied
```

The checks need a few tools: `cargo install --locked typos-cli zizmor cargo-deny cargo-shear
cargo-nextest`, [actionlint](https://github.com/rhysd/actionlint) and
[ShellCheck](https://www.shellcheck.net). The pre-push hook runs `hygiene`, `deny`, `lint` and `docs`.
The comparison with bcftools is skipped, with a message, if bcftools is not installed.

Other targets in the `Makefile`:

```bash
make bench         # Quick Criterion benchmark smoke run
make test-release  # Optimized build + release-mode verification suite
make parity        # Synthetic parity suite (requires bcftools + fill-tags)
```

For crate-scoped iteration, run `cargo test --locked -p <crate>` before running `make ci-check`.

In `warptile-catalog`, `warptile-analytics` and `warptile-io`, declare a new integration test file in
`tests/all.rs`.

CI runs `hygiene` for every pull request, then `lint` and `test` if more than documentation changed. Release-mode tests, `gs://` fault injection and the
Python wheel run only after the merge to `main`. When a change affects them, run `make release-check`
before merging: it is the same command as in CI (needs `tabix`, Python 3 and network access for pip).

## Workspace layout

| Crate | Responsibility |
| --- | --- |
| `crates/warptile-core` | Core domain types, fixed-width wire IDs, and shared error/trait boundaries |
| `crates/warptile-codec` | Pure-Rust `RoaringBitmap`, `WSYL` haplotype compression, and SIMD bitplane codecs |
| `crates/warptile-capsule` | Per-sample `.warp` capsules, `.blob` packs, encryption, and callset comparison |
| `crates/warptile-stripe` | Cohort `.wtl` super-tiles, `coitrees` boundary index, and allele counting |
| `crates/warptile-catalog` | Store catalog (V9 `WMDR\x01`), write-ahead log, compaction, and cloud storage |
| `crates/warptile-analytics` | GWAS, SPA, REGENIE/LOCO, `gene-test`, PCA/OADP, sparse LD, clinical `diagnose`, somatic |
| `crates/warptile-io` | VCF/gVCF/BCF, PGEN, BGEN, VG `.gbz`/rGFA/GAF/PAF, Tabix/CSI, and Arrow/Parquet I/O |
| `crates/warptile-sql` | DataFusion-powered read-only `warptile sql` query engine |
| `crates/warptile-cli` | `warptile` CLI binary and GA4GH Beacon v2 HTTP server (`warptile serve --beacon-v2`) |
| `crates/warptile-py` | Zero-copy PyO3 `__arrow_c_stream__` Python bindings for Polars, DuckDB, and PyArrow |

## Engineering contract

All changes must follow these rules. CI enforces items 1–3 automatically; reviewers check items 4–6.

1. **No `unsafe` code**: `#![forbid(unsafe_code)]` is enabled workspace-wide. Do not add `unsafe`
   blocks or FFI; open an issue first if a dependency needs either.
2. **Strict Clippy lints**: Workspace lints deny `all`, `pedantic`, `unwrap_used`, `expect_used`,
   `panic`, `cast_possible_truncation`, and `indexing_slicing` in non-test code.
   - Avoid slice indexing `s[i]` — use `.get(i)` or iterators.
   - Avoid truncating `as` casts — use `TryFrom`/`TryInto` or checked helpers.
   - Never call `.unwrap()`, `.expect()`, or `panic!()` outside tests and benchmarks; propagate
     structured errors (such as `CoreError`, defined with `thiserror` in `warptile-core`).
3. **File size limit (`<= 649` lines)**: Every authored source, configuration, script, and
   documentation file must have at most 649 physical lines (`Cargo.lock` excluded), checked by
   `./scripts/check_file_size.sh`. Split cohesive modules rather than growing a file past the limit.
4. **Fixed-width wire types**: All on-disk, network, and binary codec types must use explicit width
   types (`u16`, `u32`, `u64`, such as `ByteOffset`, `ByteLen`, `CohortCount`, `LocalSubjectId`,
   `SubjectStripeId`). Never serialize `usize` or `i32` for wire offsets or cohort counts.
5. **Open binary specifications**: Every wire or on-disk format is specified under
   [`docs/spec/`](docs/spec/). Any change that adds or modifies a binary format, magic header,
   manifest version, or sidecar layout must update the corresponding spec alongside the code.
6. **No patient data**: Never commit, paste, or upload real patient genotypes, VCF/BCF/PGEN/BGEN
   files, sample identifiers, pedigrees, or clinical phenotypes in code, test fixtures, benchmarks,
   issues, or pull requests. All tests and reproducers must use minimal synthetic data.

## Reporting bugs and proposing features

- **Bug reports**: Use the [Bug report](.github/ISSUE_TEMPLATE/bug_report.yml) form with minimal
  synthetic inputs and no patient data.
- **Feature requests**: Use the [Feature request](.github/ISSUE_TEMPLATE/feature_request.yml) form.
  For substantial format or architectural changes, discuss the design in an issue before opening a
  large pull request.

## Submitting pull requests

1. Fork the repository and branch from `main`.
2. Keep pull requests focused on one logical change with clear, imperative commit messages (for
   example, `Fix sparse LD window boundary check`).
3. Add or update unit or integration tests covering new behavior or bug fixes. Regression fixes
   should include a synthetic test that fails before the fix and passes after.
4. Update relevant documentation:
   - Update [`docs/spec/`](docs/spec/) for any wire or storage format changes.
   - Update user-facing CLI or API docs when flags, outputs, or defaults change.
   - Add a short entry under `## [Unreleased]` in [CHANGELOG.md](CHANGELOG.md) for user-visible
     changes.
5. Run `make ci-check`.
6. Complete the [pull request template](.github/PULL_REQUEST_TEMPLATE.md), noting the checks run
   and any upgrade or format impact.

## License

By contributing, you agree that your work is licensed under the [MIT License](LICENSE), without
additional terms or conditions.
