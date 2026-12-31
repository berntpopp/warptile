.PHONY: dev check-fast check-features quality test-fast test-libs test-cli ci-check docs test-release release-check ci-sim-release parity gcs-check bench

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
	./scripts/check_privacy.sh
	./scripts/check_ci_local.sh

test-fast:
	$(call run-tests,--workspace --lib --bins,)

ci-check: quality docs
	$(call run-tests,--workspace,doc)

# The two halves of the tests in `ci-check`, which CI runs at the same time. Each is ONE Cargo
# invocation: another selection of packages compiles the workspace crates again.
test-libs:
	$(call run-tests,--workspace --exclude warptile-cli,doc)

test-cli:
	$(call run-tests,-p warptile-cli,)

CLI_LEAN_FLAGS := --no-default-features --features mimalloc

docs:
	RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps

# Release-build verification (#42): builds the full-feature (`mimalloc` + `sql`) optimized binary
# and runs release-mode unit & integration smoke tests in ONE unified Cargo invocation so dev-dep
# feature unification never recompiles DataFusion/Arrow/Parquet/warptile-* a second time.
# Cargo materializes `target/release/warptile` automatically for the CLI integration tests.
test-release:
	$(call run-tests,--release -p warptile-core -p warptile-codec -p warptile-capsule -p warptile-stripe -p warptile-io -p warptile-cli --lib --bins --test million_scale_catalog_tests --test v9_catalog_hardening_tests --test tabix_csi_tests --test tabix_remote_tests --test cluster_lock_stress_tests,)
	./scripts/cluster/stress_cluster_locks.sh "$${CARGO_TARGET_DIR:-target}/release/warptile" "" 4 2

# The CI job `release`, which does not run on pull requests: run this before merging a change that
# affects it. CI's codegen settings; `[profile.release]` keeps ThinLTO for shipping builds.
release-check: export CARGO_PROFILE_RELEASE_CODEGEN_UNITS = 16
release-check: export CARGO_PROFILE_RELEASE_LTO = off
release-check: test-release
	./scripts/gcs/run.sh "$${CARGO_TARGET_DIR:-target}/release/warptile"
	./scripts/gcs/machines.sh "$${CARGO_TARGET_DIR:-target}/release/warptile"
	./scripts/python/wheel_check.sh "$${CARGO_TARGET_DIR:-target}/release/warptile"

# Cold 2-vCPU simulator for the CI job `release` (ubuntu-latest in a private repository). Uses an
# isolated temp CARGO_TARGET_DIR and deletes it automatically on exit.
ci-sim-release:
	@set -euo pipefail; \
	SIM_TARGET="$$(mktemp -d "$${TMPDIR:-/tmp}/warptile-ci-sim-release.XXXXXX")"; \
	trap 'rm -rf "$$SIM_TARGET"' EXIT; \
	echo "[ci-sim-release] Simulating 2-vCPU cold CI runner in $$SIM_TARGET"; \
	START=$$(date +%s); \
	CARGO_TARGET_DIR="$$SIM_TARGET" \
	CARGO_BUILD_JOBS=2 \
	CARGO_INCREMENTAL=0 \
	CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 \
	CARGO_PROFILE_RELEASE_LTO=off \
	NEXTEST_PROFILE=ci \
	$(MAKE) test-release; \
	END=$$(date +%s); \
	echo "[ci-sim-release] PASS in $$((END - START))s (cold 2-vCPU release job)"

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
