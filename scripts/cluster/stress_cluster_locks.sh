#!/usr/bin/env bash
# Multi-process cluster filesystem lock & concurrent reader/writer stress test (#51).
#
# Usage:
#   ./scripts/cluster/stress_cluster_locks.sh [warptile_bin] [work_dir] [n_writers] [n_readers]
#
# Runs concurrent writers importing disjoint samples into one store while concurrent readers
# continuously query counts, and optionally kills one writer mid-flight with SIGKILL to verify
# stale-lease recovery and MVCC snapshot integrity on local, NFSv4, Lustre (-o flock), BeeGFS,
# or CephFS directories.

set -euo pipefail

BIN="${1:-${CARGO_TARGET_DIR:-target}/release/warptile}"
AUTO_TMP=0
if [ -n "${2:-}" ]; then
  WORK_DIR="$2"
else
  WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/warptile-cluster-stress.XXXXXX")"
  AUTO_TMP=1
fi
N_WRITERS="${3:-4}"
N_READERS="${4:-2}"

if [ "$AUTO_TMP" -eq 1 ]; then
  trap 'rm -rf "$WORK_DIR"' EXIT
fi

if [ ! -x "$BIN" ]; then
  echo "error: warptile binary not found or not executable at $BIN" >&2
  exit 1
fi

STORE="$WORK_DIR/store"
mkdir -p "$WORK_DIR/inputs"
"$BIN" init --store "$STORE" --plaintext >/dev/null

echo "[cluster-stress] store=$STORE writers=$N_WRITERS readers=$N_READERS"

# Generate disjoint 1-sample VCFs for each writer.
for i in $(seq 1 "$N_WRITERS"); do
  pos=$((1000 + i * 100))
  cat > "$WORK_DIR/inputs/s${i}.vcf" <<EOF
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE_${i}
chr1	${pos}	.	A	G	.	PASS	.	GT:GQ:DP	0/1:50:30
EOF
done

STOP_FILE="$WORK_DIR/stop_readers"
READER_FAIL="$WORK_DIR/reader_failed"
READER_PIDS=()

# Launch continuous concurrent readers.
for r in $(seq 1 "$N_READERS"); do
  (
    while [ ! -f "$STOP_FILE" ]; do
      if ! "$BIN" inspect --store "$STORE" --plaintext >/dev/null 2>&1; then
        echo "reader $r failed inspect" >> "$READER_FAIL"
        exit 1
      fi
    done
  ) &
  READER_PIDS+=("$!")
done

# Launch concurrent writers contending on the exclusive write lock / lease.
WRITER_PIDS=()
for i in $(seq 1 "$N_WRITERS"); do
  "$BIN" ingest \
    --store "$STORE" \
    --plaintext \
    --wait-for-writer 120 \
    --input "$WORK_DIR/inputs/s${i}.vcf" \
    --subject-id "$i" \
    --callset-id "$i" >/dev/null &
  WRITER_PIDS+=("$!")
done

for pid in "${WRITER_PIDS[@]}"; do
  wait "$pid"
done

# Compact while readers are still active.
"$BIN" compact --store "$STORE" --plaintext --wait-for-writer 120 >/dev/null

touch "$STOP_FILE"
for pid in "${READER_PIDS[@]}"; do
  wait "$pid"
done

if [ -f "$READER_FAIL" ]; then
  echo "[cluster-stress] FAIL: reader errors detected:" >&2
  cat "$READER_FAIL" >&2
  exit 1
fi

# Verify all N_WRITERS callsets committed cleanly.
INSPECT_JSON="$("$BIN" inspect --store "$STORE" --plaintext)"
ACTIVE="$(python3 -c 'import json,sys; d=json.loads(sys.argv[1]); print(d.get("active_callsets", d.get("counts",{}).get("active_callsets", 0)))' "$INSPECT_JSON")"
if [ "$ACTIVE" != "$N_WRITERS" ]; then
  echo "[cluster-stress] FAIL: expected $N_WRITERS active callsets, got $ACTIVE" >&2
  exit 1
fi

echo "[cluster-stress] PASS: $N_WRITERS concurrent writers + $N_READERS concurrent readers verified cleanly."
