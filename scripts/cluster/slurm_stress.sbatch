#!/usr/bin/env bash
#SBATCH --job-name=warptile-cluster-stress
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=warptile-cluster-stress-%j.out
#
# SLURM cluster harness (#51):
# - Pins RAYON_NUM_THREADS to SLURM_CPUS_PER_TASK (avoiding oversubscription).
# - Checks memory ceiling and TMPDIR (preferring node-local NVMe / scratch over network FS).
# - Benchmarks local node disk vs shared cluster filesystem (Lustre / BeeGFS / NFSv4 / CephFS)
#   and runs concurrent multi-writer/reader lock stress verification.

set -euo pipefail

BIN="${WARPTILE_BIN:-${CARGO_TARGET_DIR:-target}/release/warptile}"
CLUSTER_DIR="${WARPTILE_CLUSTER_DIR:?Set WARPTILE_CLUSTER_DIR to a directory on Lustre/BeeGFS/NFSv4/CephFS}"
LOCAL_DIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/warptile-local-${SLURM_JOB_ID:-$$}"

export RAYON_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"

echo "[slurm] host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-unset} RAYON_NUM_THREADS=$RAYON_NUM_THREADS"
echo "[slurm] mem_per_node=${SLURM_MEM_PER_NODE:-unset} TMPDIR=$TMPDIR"
echo "[slurm] cluster_dir=$CLUSTER_DIR local_dir=$LOCAL_DIR"

mkdir -p "$LOCAL_DIR" "$CLUSTER_DIR/stress-${SLURM_JOB_ID:-$$}"
trap 'rm -rf "$LOCAL_DIR" "$CLUSTER_DIR/stress-${SLURM_JOB_ID:-$$}"' EXIT

echo "[slurm] 1/2: Running lock & reader stress on node-local disk..."
T0=$(date +%s%3N)
./scripts/cluster/stress_cluster_locks.sh "$BIN" "$LOCAL_DIR" 6 2
T1=$(date +%s%3N)
echo "[slurm] local_disk_ms=$((T1 - T0))"

echo "[slurm] 2/2: Running lock & reader stress on cluster filesystem..."
T2=$(date +%s%3N)
./scripts/cluster/stress_cluster_locks.sh "$BIN" "$CLUSTER_DIR/stress-${SLURM_JOB_ID:-$$}" 6 2
T3=$(date +%s%3N)
echo "[slurm] cluster_fs_ms=$((T3 - T2))"
