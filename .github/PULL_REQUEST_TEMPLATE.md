## Summary

<!-- Describe what this pull request changes and why. Link related issues with `Closes #N`. -->

## Verification

<!-- Summarize the checks run locally (e.g., `make ci-check`, targeted tests, benchmarks). -->

## Checklist

- [ ] `make quality` passes (`cargo fmt --all -- --check`, `cargo clippy --locked --workspace --all-targets -- -D warnings`, and `./scripts/check_file_size.sh` `<= 649` lines/file).
- [ ] `make ci-check` passes (workspace tests + `rustdoc -D warnings`), or any skipped check is explained above.
- [ ] Code upholds `#![forbid(unsafe_code)]`, avoids slice indexing/truncating casts/panics in non-test code, and uses fixed-width wire types (`u16`/`u32`/`u64`).
- [ ] Synthetic tests cover new features or bug fixes.
- [ ] Open binary specs under `docs/spec/` and `CHANGELOG.md` are updated where applicable.
- [ ] Zero real patient data, sample identifiers, or clinical phenotypes are included anywhere in this PR.
- [ ] Contributions are submitted under the repository's [MIT License](https://github.com/berntpopp/warptile/blob/main/LICENSE).
