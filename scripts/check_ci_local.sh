#!/usr/bin/env bash
# Offline pre-flight CI guard for Warptile.
# Catches workflow/Makefile drift, uncovered CLI tests, missing --locked flags,
# cache misconfiguration, feature-unification double-compiles, and single-threaded
# release LTO regressions locally in <2s before pushing.

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

python3 - <<'PY'
import pathlib
import re
import subprocess
import sys

root = pathlib.Path(".")
makefile = (root / "Makefile").read_text(encoding="utf-8")
workflows = sorted((root / ".github" / "workflows").glob("*.yml"))
ci_yml = (root / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
errors: list[str] = []


def err(msg: str) -> None:
    errors.append(msg)


# 1. Every `make <target>` invoked by `.github/workflows/*.yml` exists in `Makefile`.
make_targets = set(re.findall(r"^([A-Za-z0-9_.-]+)\s*:", makefile, re.MULTILINE))
matrix_targets = set(re.findall(r"^\s*target:\s*([A-Za-z0-9_.-]+)\s*$", ci_yml, re.MULTILINE))
for wf in workflows:
    text = wf.read_text(encoding="utf-8")
    for line_no, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if stripped.startswith("#"):
            continue
        cleaned = re.sub(r"\$\{\{[^}]*\}\}", "", stripped)
        m = re.search(r"\bmake\s+(.+)$", cleaned)
        if not m:
            continue
        for tok in m.group(1).split():
            if tok.startswith(("-", "$", "#")) or "=" in tok:
                continue
            if tok not in make_targets:
                err(f"[1] {wf}:{line_no}: `make {tok}` not defined in Makefile")
for target in sorted(matrix_targets):
    if target not in make_targets:
        err(f"[1] ci.yml matrix target `{target}` not defined in Makefile")

# 2. Every `crates/warptile-cli/tests/*.rs` is covered by exactly ONE of
#    CLI_TESTS_1, CLI_TESTS_2, CLI_VERSION_TESTS, CLI_SQL_TESTS.
cli_test_files = sorted(p.stem for p in (root / "crates/warptile-cli/tests").glob("*.rs"))
var_out = subprocess.check_output(
    [
        "make",
        "-s",
        "-f",
        "Makefile",
        "-f",
        "-",
        "__print_cli_tests",
    ],
    input=(
        "__print_cli_tests:\n"
        "\t@printf 'V:%s\\n' $(CLI_VERSION_TESTS)\n"
        "\t@printf 'S:%s\\n' $(CLI_SQL_TESTS)\n"
        "\t@printf '1:%s\\n' $(CLI_TESTS_1)\n"
        "\t@printf '2:%s\\n' $(CLI_TESTS_2)\n"
    ),
    text=True,
)
buckets: dict[str, list[str]] = {"V": [], "S": [], "1": [], "2": []}
for line in var_out.splitlines():
    if ":" in line:
        k, v = line.split(":", 1)
        if v.strip():
            buckets[k].append(v.strip())
counts: dict[str, list[str]] = {}
for bname, items in buckets.items():
    for item in items:
        counts.setdefault(item, []).append(bname)
for stem in cli_test_files:
    seen = counts.get(stem, [])
    if len(seen) == 0:
        err(f"[2] crates/warptile-cli/tests/{stem}.rs is not covered by any CLI test shard")
    elif len(seen) > 1:
        err(f"[2] crates/warptile-cli/tests/{stem}.rs is duplicated across shards {seen}")
for stem in sorted(set(counts) - set(cli_test_files)):
    err(f"[2] Makefile references missing CLI test `{stem}` (shards {counts[stem]})")

# 3. Every `Swatinem/rust-cache` entry sets `cache-on-failure: false` and has a valid/unique key.
lines = ci_yml.splitlines()
top_jobs: dict[str, int] = {}
current_job = "<root>"
seen_job_keys: dict[str, str] = {}
i = 0
while i < len(lines):
    jm = re.match(r"^  ([A-Za-z0-9_-]+):\s*$", lines[i])
    if jm and lines[i] != "  push:" and lines[i] != "  pull_request:":
        current_job = jm.group(1)
    if "Swatinem/rust-cache@" in lines[i]:
        block = []
        j = i + 1
        while j < len(lines) and (lines[j].startswith("        ") or lines[j].strip() == ""):
            block.append(lines[j])
            j += 1
        btxt = "\n".join(block)
        if "cache-on-failure: false" not in btxt:
            err(f"[3] ci.yml:{i+1} ({current_job}): Swatinem/rust-cache missing `cache-on-failure: false`")
        if "save-if:" not in btxt or "refs/heads/main" not in btxt:
            err(f"[3] ci.yml:{i+1} ({current_job}): Swatinem/rust-cache missing `save-if:` main-branch guard")
        km = re.search(r"shared-key:\s*(\S+)", btxt)
        if not km:
            err(f"[3] ci.yml:{i+1} ({current_job}): Swatinem/rust-cache missing `shared-key`")
        else:
            key = km.group(1)
            if not key.startswith("${{"):
                if key in seen_job_keys:
                    err(f"[3] ci.yml:{i+1} ({current_job}): duplicate rust-cache shared-key `{key}` (also in {seen_job_keys[key]})")
                seen_job_keys[key] = current_job
    i += 1
matrix_sec = re.search(r"^\s*matrix:\n(.*?)(?=^\s*steps:)", ci_yml, re.MULTILINE | re.DOTALL)
matrix_blocks = (
    re.findall(
        r"^\s*- name:\s*(.+?)\n(.*?)(?=^\s*- name:|\Z)",
        matrix_sec.group(1),
        re.MULTILINE | re.DOTALL,
    )
    if matrix_sec
    else []
)
if not matrix_blocks:
    err("[3] ci.yml: no matrix entries found")
matrix_savers: dict[str, list[str]] = {}
for mname, mbody in matrix_blocks:
    km = re.search(r"cache_key:\s*(\S+)", mbody)
    sm = re.search(r"save_cache:\s*(true|false)", mbody)
    if not km or not sm:
        err(f"[3] ci.yml matrix `{mname.strip()}` must define both `cache_key` and `save_cache`")
    elif sm.group(1) == "true":
        matrix_savers.setdefault(km.group(1), []).append(mname.strip())
for k, savers in matrix_savers.items():
    if len(savers) > 1:
        err(f"[3] ci.yml matrix cache_key `{k}` has multiple save_cache=true jobs: {savers}")

# 4. Every cargo invocation in Makefile and ci.yml passes `--locked` (except fmt / version checks).
exempt_subcmds = {"fmt", "--version", "-V"}
for path, text in [("Makefile", makefile), (".github/workflows/ci.yml", ci_yml)]:
    for line_no, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if stripped.startswith("#"):
            continue
        for m in re.finditer(r"\bcargo\s+([A-Za-z0-9_-]+)(.*)$", stripped):
            sub, rest = m.group(1), m.group(2)
            if sub in exempt_subcmds or "--version" in rest:
                continue
            if sub == "nextest" and "--locked" not in rest:
                err(f"[4] {path}:{line_no}: `cargo nextest` missing `--locked`: {stripped}")
            elif sub != "nextest" and "--locked" not in rest:
                err(f"[4] {path}:{line_no}: `cargo {sub}` missing `--locked`: {stripped}")

# 5. Feature-unification / double-compile guard.
def recipe_lines(target: str) -> list[str]:
    out = []
    in_t = False
    for line in makefile.splitlines():
        if re.match(rf"^{re.escape(target)}\s*:", line):
            in_t = True
            continue
        if in_t:
            if line.startswith("\t"):
                out.append(line.strip())
            elif line.strip() == "" or line.startswith("#"):
                continue
            else:
                break
    return out


for target in ("test-release", "test-sql", "test-catalog-analytics"):
    rec = recipe_lines(target)
    cargo_calls = [l for l in rec if re.search(r"\bcargo\b|run-tests", l)]
    if len(cargo_calls) != 1:
        err(
            f"[5] Makefile `{target}` has {len(cargo_calls)} Cargo/run-tests invocations "
            "(must be exactly 1 to prevent dev-dep feature-unification double compiles)"
        )

for target in ("parity", "gcs-check"):
    rec = recipe_lines(target)
    if not any("$(CLI_LEAN_FLAGS)" in l for l in rec):
        err(f"[5] Makefile `{target}` must build warptile-cli with $(CLI_LEAN_FLAGS)")

# Offline cargo tree check: lean CLI must NOT depend on datafusion; default CLI MUST include it.
lean_tree = subprocess.run(
    [
        "cargo", "tree", "--locked", "--offline",
        "-p", "warptile-cli", "--no-default-features", "--features", "mimalloc",
        "-e", "normal", "-i", "datafusion",
    ],
    capture_output=True,
    text=True,
)
if lean_tree.returncode == 0 and "datafusion" in lean_tree.stdout:
    err("[5] lean warptile-cli (`--no-default-features --features mimalloc`) unexpectedly pulls datafusion")

full_tree = subprocess.run(
    [
        "cargo", "tree", "--locked", "--offline",
        "-p", "warptile-cli", "-e", "normal", "-i", "datafusion", "--depth", "1",
    ],
    capture_output=True,
    text=True,
)
if full_tree.returncode != 0 or "datafusion" not in full_tree.stdout:
    err("[5] default warptile-cli must depend on datafusion so `test-release` verifies full SQL build")

# 6. Release CI parallelism guard: release-check and parity must override codegen-units >= 8
#    and disable cross-crate LTO (avoiding 30m+ multi-binary ThinLTO link storms on 4-core runners).
for job in ("release-check", "parity"):
    jm = re.search(rf"^  {job}:\n(.*?)(?=^  [A-Za-z0-9_-]+:|\Z)", ci_yml, re.MULTILINE | re.DOTALL)
    if not jm:
        err(f"[6] ci.yml missing `{job}` job")
        continue
    cg = re.search(r'CARGO_PROFILE_RELEASE_CODEGEN_UNITS:\s*"?(\d+)"?', jm.group(1))
    if not cg or int(cg.group(1)) < 8:
        err(f"[6] ci.yml `{job}` must set CARGO_PROFILE_RELEASE_CODEGEN_UNITS >= 8 to avoid 4-core LTO timeouts")
    if not re.search(r'CARGO_PROFILE_RELEASE_LTO:\s*"?off"?', jm.group(1)):
        err(f"[6] ci.yml `{job}` must set CARGO_PROFILE_RELEASE_LTO: \"off\" to avoid multi-binary ThinLTO storms")

if errors:
    print("CI pre-flight guard FAILED:", file=sys.stderr)
    for e in errors:
        print(f"  - {e}", file=sys.stderr)
    sys.exit(1)

print(
    f"CI pre-flight guard PASSED "
    f"({len(cli_test_files)} CLI tests sharded cleanly, 0 double-compile targets, release CGU>=8)."
)
PY
