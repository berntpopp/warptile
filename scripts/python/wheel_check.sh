#!/usr/bin/env bash
# Builds the warptile-py wheel, installs it in a temporary environment and reads a store through the
# Arrow C Stream with PyArrow. Needs network access for pip.
#
# usage: scripts/python/wheel_check.sh path/to/warptile
set -euo pipefail

WARPTILE_BIN=$(realpath "$1")
export WARPTILE_BIN
cd "$(dirname "$0")/../.."
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

python3 -m venv "$work/venv"
# --release shares the dependencies with the binary; a dev build would compile them all again.
"$work/venv/bin/pip" install --quiet --upgrade pip "maturin>=1.7,<2.0" pyarrow
"$work/venv/bin/maturin" build --release --manifest-path crates/warptile-py/Cargo.toml --locked --out "$work/wheels"
"$work/venv/bin/pip" install --quiet --force-reinstall "$work/wheels/"warptile-*.whl
"$work/venv/bin/python" - <<'PY'
import os, subprocess, tempfile
import pyarrow as pa
import warptile

cli = os.environ["WARPTILE_BIN"]
vcf = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=248956422>\n"
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    "chr1\t100\trs1\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:45:28\n"
    "chr1\t70000\trs2\tC\tT\t55\tPASS\t.\tGT:GQ:DP\t1/1:60:32\t0/1:55:29\n"
)
with tempfile.TemporaryDirectory() as tmp:
    store_dir = os.path.join(tmp, "store")
    vcf_path = os.path.join(tmp, "cohort.vcf")
    with open(vcf_path, "w", encoding="utf-8") as fh:
        fh.write(vcf)
    subprocess.run([cli, "init", "--store", store_dir, "--plaintext"], check=True)
    subprocess.run([cli, "ingest", "--store", store_dir, "--plaintext", "--input", vcf_path], check=True)
    store = warptile.open(store_dir, plaintext=True)
    summary = store.summary()
    assert summary["callset_count"] == 2, summary
    assert summary["window_count"] == 2, summary

    # Zero-copy Arrow C Stream (__arrow_c_stream__) via PyArrow RecordBatchReader.
    tbl = pa.RecordBatchReader.from_stream(store.scan(batch_size=1)).read_all()
    assert tbl.num_rows == 2, tbl
    assert set(tbl.column_names) >= {"contig", "pos_0based", "ac", "an_non_star"}

    # Region-pruned projection via to_pyarrow().
    reg = store.scan(
        region="chr1:65537-80000",
        fields=["contig", "pos_0based", "ac"],
    ).to_pyarrow().read_all()
    assert reg.num_rows == 1, reg
    assert reg.column("contig").to_pylist() == ["chr1"]
    assert reg.column("pos_0based").to_pylist() == [69999]
    assert reg.column("ac").to_pylist() == [3]

    # Single-callset capsule scan.
    cap = store.scan_callset(1).to_pyarrow().read_all()
    assert cap.num_rows == 2, cap
PY
echo "PYTHON WHEEL OK"
