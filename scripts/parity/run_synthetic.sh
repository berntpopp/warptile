#!/usr/bin/env bash
# Run parity.py on every synthetic case in both ingest modes and report all failures.
# Usage: run_synthetic.sh WARPTILE_BIN WORK_DIR
set -euo pipefail

bin=$1
work=$2
here=$(cd "$(dirname "$0")" && pwd)
rm -rf "$work/vcf" "$work/runs"
mkdir -p "$work/runs"
python3 "$here/make_synthetic.py" "$work/vcf"

failed=()
total=0
for vcf in "$work"/vcf/*.vcf; do
    bcftools view --no-version -Oz -o "$vcf.gz" "$vcf"
    for mode in bulk default; do
        name="$(basename "$vcf" .vcf)/$mode"
        total=$((total + 1))
        echo "== $name"
        python3 "$here/parity.py" --warptile "$bin" --vcf "$vcf.gz" --mode "$mode" \
            --work "$work/runs" || failed+=("$name")
    done
done
if ((${#failed[@]})); then
    echo "PARITY FAILED in ${#failed[@]} of $total runs: ${failed[*]}"
    exit 1
fi
echo "PARITY OK in all $total runs"
