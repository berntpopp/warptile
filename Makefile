.PHONY: dev check-fast fmt-check file-size privacy ci-guard typos shellcheck actionlint zizmor shear hygiene deny lint quality docs msrv test-fast test-libs test-cli parity-debug ci-check test-release release-check ci-sim-release parity gcs-check bench

# Cargo reports only warnings and errors when nobody watches (CI, scripts, agents).
ifneq ($(shell [ -t 2 ] && echo tty),tty)
export CARGO_TERM_QUIET ?= true
endif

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
# Many tests start the CLI hundreds of times. With one thread per core each, 32 tests on 32 cores
# are 1000 threads that mostly wait for each other; 4 is what a CI runner has.
TEST_THREADS ?= $(or $(RAYON_NUM_THREADS),4)
# The durability tests abort a command at each of its writes. Ubuntu hands every abort to its crash
# reporter, which takes up to a second; the kernel does not call it at a core size limit of 1 byte.
NO_CRASH_REPORTS := $(if $(shell command -v prlimit),prlimit --core=1)
TEST_ENV := $(if $(SHM_OK),TMPDIR=/dev/shm) RAYON_NUM_THREADS=$(TEST_THREADS) $(NO_CRASH_REPORTS)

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

TOOLS := typos actionlint zizmor shellcheck cargo-deny cargo-nextest cargo-shear

dev:
	rustc --version
	cargo --version
	cargo fetch --locked
	git config core.hooksPath .githooks
	@for t in $(TOOLS); do command -v $$t >/dev/null || echo "missing: $$t (CONTRIBUTING.md says how to install it)"; done

check-fast:
	cargo check --locked --workspace --all-targets
	cargo check --locked -p warptile-cli --no-default-features --all-targets

# Checks that compile nothing: seconds, all at once, and every failure is shown.
fmt-check:
	@cargo fmt --all -- --check
file-size:
	@./scripts/check_file_size.sh
privacy:
	@./scripts/check_privacy.sh
ci-guard:
	@./scripts/check_ci_local.sh
	@./scripts/code_changed.sh --selftest
typos:
	@typos
shellcheck:
	@git ls-files -z '*.sh' '*.sbatch' .githooks | xargs -0 shellcheck --severity=warning
actionlint:
	@actionlint
zizmor:
	@zizmor --offline --quiet .github/workflows
shear:
	@cargo shear --locked

hygiene:
	@$(MAKE) --no-print-directory --jobs --keep-going --output-sync=target \
		fmt-check file-size privacy ci-guard typos shellcheck actionlint zizmor shear

# Licenses, advisories and sources of the dependencies; fetches the advisory database.
deny:
	@cargo deny --locked check

lint:
	cargo clippy --locked --workspace --all-targets -- -D warnings
	cargo clippy --locked -p warptile-cli --no-default-features --all-targets -- -D warnings

quality: hygiene lint

MSRV := $(shell sed -n 's/^rust-version = "\(.*\)"$$/\1/p' Cargo.toml)

msrv:
	@rustup toolchain list | grep -q '^$(MSRV)' || rustup toolchain install $(MSRV) --profile minimal --no-self-update
	cargo +$(MSRV) check --locked --workspace --all-targets

test-fast:
	$(call run-tests,--workspace --lib --bins,)

# Everything that CI runs for a pull request, with the same commands (`ci-guard` compares them).
ci-check: hygiene deny lint docs msrv test-libs test-cli parity-debug

# The two halves of the tests, which CI runs at the same time. Each is ONE Cargo
# invocation: another selection of packages compiles the workspace crates again.
test-libs:
	$(call run-tests,--workspace --exclude warptile-cli,doc)

test-cli:
	$(call run-tests,-p warptile-cli,)

# With the binary that `test-cli` has built; `make parity` compiles a release build.
parity-debug:
	@if command -v bcftools >/dev/null; then \
		./scripts/parity/run_synthetic.sh "$${CARGO_TARGET_DIR:-target}/debug/warptile" "$${CARGO_TARGET_DIR:-target}/parity"; \
	elif [ -n "$$CI" ]; then echo "bcftools is missing" >&2; exit 1; \
	else echo "SKIPPED: comparison with bcftools, which is not installed (CI runs it)"; fi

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
