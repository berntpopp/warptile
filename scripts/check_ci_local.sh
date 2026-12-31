#!/usr/bin/env bash
# Offline pre-flight CI guard for Warptile.
# Catches workflow/Makefile drift, test files that never run, missing --locked flags,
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
matrix_targets = set(re.findall(r"^\s*(?:- )?target:\s*([A-Za-z0-9_.-]+)\s*$", ci_yml, re.MULTILINE))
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

# 2. A crate that merges its integration tests into `tests/all.rs` (`autotests = false`) declares
#    every test file there; Cargo does not run a forgotten one and says nothing.
merged = 0
for manifest in sorted((root / "crates").glob("*/Cargo.toml")):
    if not re.search(r"^autotests = false$", manifest.read_text(encoding="utf-8"), re.MULTILINE):
        continue
    tests = manifest.parent / "tests"
    declared = set(re.findall(r"^mod (\w+);$", (tests / "all.rs").read_text(encoding="utf-8"), re.MULTILINE))
    for path in sorted(tests.glob("*.rs")):
        if path.stem != "all":
            merged += 1
            if path.stem not in declared:
                err(f"[2] {path} is not declared in {tests}/all.rs, so its tests never run")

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


for target in ("test-libs", "test-cli", "test-release"):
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

# 6. Release CI parallelism guard: the job `release` must override codegen-units >= 8
#    and disable cross-crate LTO (avoiding 30m+ multi-binary ThinLTO link storms on 2-core runners).
for job in ("release",):
    jm = re.search(rf"^  {job}:\n(.*?)(?=^  [A-Za-z0-9_-]+:|\Z)", ci_yml, re.MULTILINE | re.DOTALL)
    if not jm:
        err(f"[6] ci.yml missing `{job}` job")
        continue
    cg = re.search(r'CARGO_PROFILE_RELEASE_CODEGEN_UNITS:\s*"?(\d+)"?', jm.group(1))
    if not cg or int(cg.group(1)) < 8:
        err(f"[6] ci.yml `{job}` must set CARGO_PROFILE_RELEASE_CODEGEN_UNITS >= 8 to avoid LTO timeouts")
    if not re.search(r'CARGO_PROFILE_RELEASE_LTO:\s*"?off"?', jm.group(1)):
        err(f"[6] ci.yml `{job}` must set CARGO_PROFILE_RELEASE_LTO: \"off\" to avoid multi-binary ThinLTO storms")

# 7. `make ci-check` runs every target that CI runs for a pull request.
ci_check = re.search(r"^ci-check:(.*)$", makefile, re.MULTILINE)
local_targets = set(ci_check.group(1).split()) if ci_check else set()
ci_targets = set(matrix_targets) - {"release-check"}
for m in re.finditer(r"^\s*(?:run: )?make ([a-z][a-z -]*)$", ci_yml, re.MULTILINE):
    ci_targets |= set(m.group(1).split()) - {"release-check"}
for target in sorted(ci_targets - local_targets):
    err(f"[7] ci.yml runs `make {target}`, but `make ci-check` does not")

# 8. Release metadata consistency across Cargo.toml, CITATION.cff, pyproject.toml, README.md, and LICENSE.
cargo_toml = (root / "Cargo.toml").read_text(encoding="utf-8")
wp_block = re.search(r"^\[workspace\.package\]\n(.*?)(?=^\[|\Z)", cargo_toml, re.MULTILINE | re.DOTALL)
cargo_ver = re.search(r'^version\s*=\s*"([^"]+)"', wp_block.group(1), re.MULTILINE).group(1) if wp_block else ""
cargo_lic = re.search(r'^license\s*=\s*"([^"]+)"', wp_block.group(1), re.MULTILINE).group(1) if wp_block else ""

cff_text = (root / "CITATION.cff").read_text(encoding="utf-8")
cff_ver_m = re.search(r'^version:\s*["\']?([^"\'\s]+)["\']?', cff_text, re.MULTILINE)
cff_lic_m = re.search(r'^license:\s*["\']?([^"\'\s]+)["\']?', cff_text, re.MULTILINE)
cff_ver = cff_ver_m.group(1) if cff_ver_m else ""
cff_lic = cff_lic_m.group(1) if cff_lic_m else ""

py_toml = (root / "crates" / "warptile-py" / "pyproject.toml").read_text(encoding="utf-8")
py_proj = re.search(r"^\[project\]\n(.*?)(?=^\[|\Z)", py_toml, re.MULTILINE | re.DOTALL)
py_ver_m = re.search(r'^version\s*=\s*"([^"]+)"', py_proj.group(1), re.MULTILINE) if py_proj else None
py_ver = py_ver_m.group(1) if py_ver_m else ""

readme_text = (root / "README.md").read_text(encoding="utf-8")

if not cargo_ver or cargo_ver != cff_ver:
    err(f"[8] version mismatch: Cargo.toml ({cargo_ver}) != CITATION.cff ({cff_ver})")
if not cargo_ver or cargo_ver != py_ver:
    err(f"[8] version mismatch: Cargo.toml ({cargo_ver}) != crates/warptile-py/pyproject.toml ({py_ver})")
if cargo_ver and f"releases/tag/v{cargo_ver}" not in readme_text:
    err(f"[8] version mismatch: README.md release badge does not reference releases/tag/v{cargo_ver}")
if cargo_lic != "MIT" or cff_lic != "MIT":
    err(f"[8] license mismatch: Cargo.toml ({cargo_lic}) / CITATION.cff ({cff_lic}) must both be MIT")
if not (root / "LICENSE").is_file():
    err("[8] missing required root license file: LICENSE")
for legacy in ("LICENSE-MIT", "LICENSE-APACHE"):
    if (root / legacy).exists():
        err(f"[8] unexpected legacy license file: {legacy} (use single root LICENSE)")

if errors:
    print("CI pre-flight guard FAILED:", file=sys.stderr)
    for e in errors:
        print(f"  - {e}", file=sys.stderr)
    sys.exit(1)

print(
    f"CI pre-flight guard PASSED "
    f"({merged} merged test files declared, 0 double-compile targets, release CGU>=8, metadata v{cargo_ver})."
)
PY
