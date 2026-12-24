#!/usr/bin/env bash
set -euo pipefail

MAX_LINES=649
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

FAILED=0
TMP_REPORT="$(mktemp)"
trap 'rm -f "$TMP_REPORT"' EXIT

while IFS= read -r -d '' file; do
    case "$file" in
        Cargo.lock) continue ;;
    esac
    if [[ -f "$file" ]]; then
        lines=$(wc -l < "$file" | tr -d ' ')
        printf "%6d %s\n" "$lines" "$file" >> "$TMP_REPORT"
        if (( lines > MAX_LINES )); then
            echo "ERROR: $file has $lines physical lines (limit: $MAX_LINES)" >&2
            FAILED=1
        fi
    fi
done < <(git ls-files -z --cached --others --exclude-standard)

echo "=== File size gate (max ${MAX_LINES} physical lines) — Top 10 largest files ==="
sort -rn "$TMP_REPORT" | sed -n "1,10p"

if (( FAILED != 0 )); then
    echo "File size gate FAILED." >&2
    exit 1
fi
echo "File size gate PASSED."
