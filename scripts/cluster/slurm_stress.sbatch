#!/usr/bin/env bash
#SBATCH --job-name=warptile-cluster-stress
#SBATCH --nodes=2
#SBATCH --ntasks=2
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=warptile-cluster-stress-%j.out
#
# Multi-node SLURM cluster harness (#51):
# - Allocates >= 2 distinct compute nodes and pins each concurrent writer/reader step to separate
#   nodes via `--relative=0` and `--relative=1` so cross-kernel flock/lease contention is exercised
#   on Lustre (-o flock) / BeeGFS (tuneUseGlobalFileLocks=true) / NFSv4 / CephFS.
# - Checks every step's exit code individually and verifies final `active_callsets == 2`.

set -euo pipefail

BIN="${WARPTILE_BIN:-${CARGO_TARGET_DIR:-target}/release/warptile}"
CLUSTER_DIR="${WARPTILE_CLUSTER_DIR:?Set WARPTILE_CLUSTER_DIR to a directory on Lustre/BeeGFS/NFSv4/CephFS}"
RUN_DIR="$CLUSTER_DIR/stress-${SLURM_JOB_ID:-$$}"
STORE="$RUN_DIR/store"

export RAYON_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"

echo "[slurm] nodes=${SLURM_JOB_NUM_NODES:-1} cpus=${SLURM_CPUS_PER_TASK:-unset} RAYON_NUM_THREADS=$RAYON_NUM_THREADS"
mkdir -p "$RUN_DIR/inputs"
trap 'rm -rf "$RUN_DIR"' EXIT

"$BIN" init --store "$STORE" --plaintext >/dev/null
for i in 1 2; do
  pos=$((1000 + i * 100))
  cat > "$RUN_DIR/inputs/s${i}.vcf" <<EOF
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE_${i}
chr1	${pos}	.	A	G	.	PASS	.	GT	0/1
EOF
done

echo "[slurm] Launching cross-node concurrent writers across 2 distinct nodes..."
T0=$(date +%s%3N)
srun --nodes=1 --ntasks=1 --relative=0 --exclusive "$BIN" ingest --store "$STORE" --plaintext --wait-for-writer 120 --input "$RUN_DIR/inputs/s1.vcf" --subject-id 1 --callset-id 1 >/dev/null &
P1=$!
srun --nodes=1 --ntasks=1 --relative=1 --exclusive "$BIN" ingest --store "$STORE" --plaintext --wait-for-writer 120 --input "$RUN_DIR/inputs/s2.vcf" --subject-id 2 --callset-id 2 >/dev/null &
P2=$!
wait "$P1"
wait "$P2"

srun --nodes=1 --ntasks=1 --relative=0 --exclusive "$BIN" compact --store "$STORE" --plaintext --wait-for-writer 120 >/dev/null &
PC=$!
srun --nodes=1 --ntasks=1 --relative=1 --exclusive "$BIN" inspect --store "$STORE" --plaintext >/dev/null &
PR=$!
wait "$PC"
wait "$PR"

INSPECT_JSON="$("$BIN" inspect --store "$STORE" --plaintext)"
ACTIVE="$(python3 -c 'import json,sys; d=json.loads(sys.argv[1]); print(d.get("active_callsets", d.get("counts",{}).get("active_callsets", 0)))' "$INSPECT_JSON")"
if [ "$ACTIVE" != "2" ]; then
  echo "[slurm] FAIL: expected 2 active callsets after cross-node stress, got $ACTIVE" >&2
  exit 1
fi
T1=$(date +%s%3N)
echo "[slurm] PASS: cross-node lock/compact/read verified (active_callsets=2) in $((T1 - T0)) ms."
