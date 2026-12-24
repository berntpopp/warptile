.PHONY: dev quality test-fast ci-check parity gcs-check bench

dev:
	rustc --version
	cargo --version
	cargo fetch --locked

quality:
	cargo fmt --all -- --check
	cargo clippy --locked --workspace --all-targets -- -D warnings
	./scripts/check_file_size.sh

test-fast:
	cargo test --locked --workspace --lib --bins

ci-check: quality
	cargo test --locked --workspace
	RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps

# Needs bcftools with the fill-tags plugin.
parity:
	cargo build --locked --release -p warptile-cli
	./scripts/parity/run_synthetic.sh "$${CARGO_TARGET_DIR:-target}/release/warptile" "$${CARGO_TARGET_DIR:-target}/parity"

gcs-check:
	cargo build --locked --release -p warptile-cli
	./scripts/gcs/run.sh "$${CARGO_TARGET_DIR:-target}/release/warptile"

bench:
	cargo bench --locked -p warptile-codec --bench sfs_postings -- --quick
	cargo bench --locked -p warptile-capsule --bench capsule_differ -- --quick
	cargo bench --locked -p warptile-stripe --bench billion_subject_cascade -- --quick
