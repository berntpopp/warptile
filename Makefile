.PHONY: dev quality test-fast ci-check docs test-base test-catalog test-analytics test-cli test-cli-versions test-release parity gcs-check bench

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
	cargo test --locked --workspace --exclude warptile-catalog --exclude warptile-analytics --exclude warptile-cli

test-catalog:
	cargo test --locked -p warptile-catalog

test-analytics:
	cargo test --locked -p warptile-analytics

test-cli:
	cargo test --locked -p warptile-cli --bins $(addprefix --test ,$(CLI_TESTS))

test-cli-versions:
	cargo test --locked -p warptile-cli $(addprefix --test ,$(CLI_VERSION_TESTS))

# Release-build verification (#42): builds optimized binary + runs release-mode unit & integration smoke tests.
test-release:
	cargo build --locked --release -p warptile-cli
	cargo test --locked --release -p warptile-core -p warptile-codec -p warptile-capsule -p warptile-stripe -p warptile-io --lib
	cargo test --locked --release -p warptile-cli --bins --test million_scale_catalog_tests --test v9_catalog_hardening_tests --test tabix_csi_tests --test tabix_remote_tests --test cluster_lock_stress_tests
	./scripts/cluster/stress_cluster_locks.sh "$${CARGO_TARGET_DIR:-target}/release/warptile" "" 4 2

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
