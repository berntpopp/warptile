.PHONY: dev quality test-fast ci-check bench

dev:
	rustc --version
	cargo --version
	cargo fetch --locked || cargo fetch

quality:
	cargo fmt --all -- --check
	cargo clippy --workspace --all-targets -- -D warnings
	./scripts/check_file_size.sh

test-fast:
	cargo test --workspace --lib --bins

ci-check: quality
	cargo test --workspace
	RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps

bench:
	cargo bench -p warptile-codec --bench sfs_postings -- --quick
	cargo bench -p warptile-capsule --bench capsule_differ -- --quick
	cargo bench -p warptile-stripe --bench billion_subject_cascade -- --quick
