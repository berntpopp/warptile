.PHONY: dev quality test-fast ci-check docs test-base test-catalog test-cli test-cli-versions parity gcs-check bench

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

# The parts of `ci-check` that CI runs at the same time; together they run every test. A new test
# file of the CLI belongs to `test-cli` unless it is named here.
CLI_VERSION_TESTS := versions versions_locus versions_many
CLI_TESTS := $(filter-out $(CLI_VERSION_TESTS),$(basename $(notdir $(wildcard crates/warptile-cli/tests/*.rs))))

docs:
	RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps

test-base:
	cargo test --locked --workspace --exclude warptile-catalog --exclude warptile-cli

test-catalog:
	cargo test --locked -p warptile-catalog

test-cli:
	cargo test --locked -p warptile-cli --bins $(addprefix --test ,$(CLI_TESTS))

test-cli-versions:
	cargo test --locked -p warptile-cli $(addprefix --test ,$(CLI_VERSION_TESTS))

# Needs bcftools with the fill-tags plugin.
parity:
	cargo build --locked --release -p warptile-cli
	./scripts/parity/run_synthetic.sh "$${CARGO_TARGET_DIR:-target}/release/warptile" "$${CARGO_TARGET_DIR:-target}/parity"

gcs-check:
	cargo build --locked --release -p warptile-cli
	./scripts/gcs/run.sh "$${CARGO_TARGET_DIR:-target}/release/warptile"
	./scripts/gcs/machines.sh "$${CARGO_TARGET_DIR:-target}/release/warptile"

bench:
	cargo bench --locked -p warptile-codec --bench sfs_postings -- --quick
	cargo bench --locked -p warptile-capsule --bench capsule_differ -- --quick
	cargo bench --locked -p warptile-stripe --bench billion_subject_cascade -- --quick
