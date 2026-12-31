#!/usr/bin/env bash
# Prints `code=false` if only documentation changed between BASE and HEAD, otherwise `code=true`,
# also when BASE is empty or unknown (manual run, new branch, force push).
# Usage: code_changed.sh BASE | code_changed.sh --selftest
set -euo pipefail
cd "$(dirname "$0")/.."

docs='^(docs/|[^/]+\.md$|CITATION\.cff$|LICENSE$|\.zenodo\.json$|\.github/(ISSUE_TEMPLATE/|PULL_REQUEST_TEMPLATE\.md$))'
classify() { # names of the changed files, one per line
    if [[ -z $1 ]] || grep -qvE "$docs" <<<"$1"; then echo code=true; else echo code=false; fi
}

if [[ ${1:-} = --selftest ]]; then
    [[ $(classify $'README.md\ndocs/spec/a.md') = code=false ]]
    [[ $(classify $'README.md\nMakefile') = code=true ]]
    [[ $(classify crates/x/README.md) = code=true ]]
    [[ $(classify .github/workflows/ci.yml) = code=true ]]
    [[ $(classify "") = code=true ]]
    exit
fi
classify "$(git diff --no-renames --name-only "${1:-}...HEAD" 2>/dev/null || true)"
