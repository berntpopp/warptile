.PHONY: dev check-fast check-features quality test-fast ci-check docs test-base test-catalog test-analytics test-catalog-analytics test-sql test-cli-1 test-cli-2 test-cli-versions test-release ci-sim-release parity gcs-check bench

# Auto-detect cargo-nextest (set USE_NEXTEST=0 to force plain `cargo test`).
USE_NEXTEST ?= $(if $(shell cargo nextest --version >/dev/null 2>&1 && echo 1),1,0)
NEXTEST_FLAGS ?=

# Use /dev/shm for test tempdirs on Linux when TMPDIR is unset and >= 2 GiB is free, matching CI
# so fsync-heavy durability and oracle tests do not stall on physical disk flushes.
# Set USE_SHM_TMPDIR=0 (or export TMPDIR) to disable.
USE_SHM_TMPDIR ?= 1
ifeq ($(origin TMPDIR),undefined)
ifeq ($(USE_SHM_TMPDIR),1)
SHM_OK := $(shell [ -d /dev/shm ] && [ -w /dev/shm ] && df -Pk /dev/shm 2>/dev/null | awk 'NR==2 && $$4 >= 2097152 { print 1 }')
endif
endif
TEST_ENV := $(if $(SHM_OK),TMPDIR=/dev/shm,)

# Run tests with cargo-nextest when available, falling back to `cargo test`.
# $(1) = cargo test/nextest target selector flags.
# $(2) = non-empty to also run doc-tests under nextest (nextest does not run `--doc`).
define run-tests
	@set -e; \
	if [ "$(USE_NEXTEST)" = "1" ]; then \
		$(TEST_ENV) cargo nextest run --no-tests=pass $(NEXTEST_FLAGS) --locked $(1); \
		if [ -n "$(2)" ]; then $(TEST_ENV) cargo test --locked --doc $(1); fi; \
	else \
		$(TEST_ENV) cargo test --locked $(1); \
	fi
endef

dev:
	rustc --version
	cargo --version
	cargo fetch --locked

check-fast:
	cargo check --locked --workspace --all-targets
	cargo check --locked -p warptile-cli --no-default-features --all-targets

check-features:
	cargo clippy --locked -p warptile-cli --no-default-features --all-targets -- -D warnings

quality:
	cargo fmt --all -- --check
	cargo clippy --locked --workspace --all-targets -- -D warnings
	./scripts/check_file_size.sh
	./scripts/check_ci_local.sh

test-fast:
	$(call run-tests,--workspace --lib --bins,)

ci-check: quality
	$(call run-tests,--workspace,doc)
	RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps

# The parts of `ci-check` that CI runs at the same time; together they run every test across all
# 10 workspace crates with zero overlap. A new CLI test file belongs to `test-cli-1`/`test-cli-2`
# unless listed here.
CLI_VERSION_TESTS := versions versions_locus versions_many
CLI_SQL_TESTS := sql_provider_tests homref_issue70_tests tr_tralala_tests meth_v2_tests
CLI_TESTS := $(sort $(filter-out $(CLI_VERSION_TESTS) $(CLI_SQL_TESTS),$(basename $(notdir $(wildcard crates/warptile-cli/tests/*.rs)))))
CLI_TESTS_1 := $(shell printf '%s\n' $(CLI_TESTS) | awk 'NR % 2 == 1')
CLI_TESTS_2 := $(shell printf '%s\n' $(CLI_TESTS) | awk 'NR % 2 == 0')
CLI_LEAN_FLAGS := --no-default-features --features mimalloc

docs:
	RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps

test-base:
	$(call run-tests,--workspace --exclude warptile-catalog --exclude warptile-analytics --exclude warptile-sql --exclude warptile-cli,doc)

test-catalog:
	$(call run-tests,-p warptile-catalog,doc)

test-analytics:
	$(call run-tests,-p warptile-analytics,doc)

# Run catalog and analytics in a single Cargo invocation in CI so their shared dependency graph
# (warptile-core/codec/capsule/stripe/io/arrow/parquet/object_store/noodles) compiles once.
test-catalog-analytics:
	$(call run-tests,-p warptile-catalog -p warptile-analytics,doc)

# Unify feature resolution across warptile-sql and warptile-cli in a single Cargo invocation so
# DataFusion/Arrow/regex-automata are compiled once instead of twice with different feature hashes.
test-sql:
	$(call run-tests,-p warptile-sql -p warptile-cli --features warptile-cli/sql --lib $(addprefix --test ,$(CLI_SQL_TESTS)),)

test-cli-1:
	$(call run-tests,-p warptile-cli $(CLI_LEAN_FLAGS) --bins $(addprefix --test ,$(CLI_TESTS_1)),)

test-cli-2:
	$(call run-tests,-p warptile-cli $(CLI_LEAN_FLAGS) $(addprefix --test ,$(CLI_TESTS_2)),)

test-cli-versions:
	$(call run-tests,-p warptile-cli $(CLI_LEAN_FLAGS) $(addprefix --test ,$(CLI_VERSION_TESTS)),)

# Release-build verification (#42): builds the full-feature (`mimalloc` + `sql`) optimized binary
# and runs release-mode unit & integration smoke tests in ONE unified Cargo invocation so dev-dep
# feature unification never recompiles DataFusion/Arrow/Parquet/warptile-* a second time.
# Cargo materializes `target/release/warptile` automatically for the CLI integration tests.
test-release:
	$(call run-tests,--release -p warptile-core -p warptile-codec -p warptile-capsule -p warptile-stripe -p warptile-io -p warptile-cli --lib --bins --test million_scale_catalog_tests --test v9_catalog_hardening_tests --test tabix_csi_tests --test tabix_remote_tests --test cluster_lock_stress_tests,)
	./scripts/cluster/stress_cluster_locks.sh "$${CARGO_TARGET_DIR:-target}/release/warptile" "" 4 2

# Cold 4-vCPU CI simulator for `release-check` (ubuntu-latest parity). Uses an isolated temp
# CARGO_TARGET_DIR and deletes it automatically on exit.
ci-sim-release:
	@set -euo pipefail; \
	SIM_TARGET="$$(mktemp -d "$${TMPDIR:-/tmp}/warptile-ci-sim-release.XXXXXX")"; \
	trap 'rm -rf "$$SIM_TARGET"' EXIT; \
	echo "[ci-sim-release] Simulating 4-vCPU cold CI runner in $$SIM_TARGET"; \
	START=$$(date +%s); \
	CARGO_TARGET_DIR="$$SIM_TARGET" \
	CARGO_BUILD_JOBS=4 \
	CARGO_INCREMENTAL=0 \
	CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 \
	CARGO_PROFILE_RELEASE_LTO=off \
	NEXTEST_PROFILE=ci \
	$(MAKE) test-release; \
	END=$$(date +%s); \
	echo "[ci-sim-release] PASS in $$((END - START))s (cold 4-vCPU release-check)"

# Needs bcftools with the fill-tags plugin.
parity:
	cargo build --locked --release -p warptile-cli $(CLI_LEAN_FLAGS)
	./scripts/parity/run_synthetic.sh "$${CARGO_TARGET_DIR:-target}/release/warptile" "$${CARGO_TARGET_DIR:-target}/parity"

gcs-check:
	cargo build --locked --release -p warptile-cli $(CLI_LEAN_FLAGS)
	./scripts/gcs/run.sh "$${CARGO_TARGET_DIR:-target}/release/warptile"
	./scripts/gcs/machines.sh "$${CARGO_TARGET_DIR:-target}/release/warptile"

bench:
	cargo bench --locked -p warptile-codec --bench sfs_postings -- --quick
	cargo bench --locked -p warptile-capsule --bench capsule_differ -- --quick
	cargo bench --locked -p warptile-stripe --bench billion_subject_cascade -- --quick
