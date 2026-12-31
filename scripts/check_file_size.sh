#!/usr/bin/env bash
set -euo pipefail

MAX_LINES=649
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# A deleted file that is not staged yet has no lines to count.
TOO_LONG="$(git ls-files -z --cached --others --exclude-standard -- ':!Cargo.lock' \
    | { xargs -0 wc -l 2>/dev/null || true; } \
    | awk -v max="$MAX_LINES" '$2 != "total" { n++ } $2 != "total" && $1 > max
        END { if (!n) print "no files found: nothing was checked" }')"

if [[ -n "$TOO_LONG" ]]; then
    printf 'File size gate FAILED (limit: %s physical lines):\n%s\n' "$MAX_LINES" "$TOO_LONG" >&2
    exit 1
fi
echo "File size gate PASSED."
