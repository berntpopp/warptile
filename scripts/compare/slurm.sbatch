#!/usr/bin/env bash
#SBATCH --job-name=warptile-compare
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.log
# usage: sbatch scripts/compare/slurm.sbatch WARPTILE HAPLOTYPES PEOPLE NEW_SITES
# Works on the local disk of the node, since network disks distort the times. Adapt the lines above.
set -euo pipefail
work=${TMPDIR:-/tmp}/warptile-$SLURM_JOB_ID
cleanup() {
  local rc=$?
  if (( rc != 0 )) && [[ -d "$work" ]]; then
    mkdir -p "$SLURM_SUBMIT_DIR/logs-$SLURM_JOB_ID"
    cp "$work"/*.log "$SLURM_SUBMIT_DIR/logs-$SLURM_JOB_ID/" 2>/dev/null || true
  fi
  rm -rf "$work"
}
trap cleanup EXIT
bash "$SLURM_SUBMIT_DIR/scripts/compare/run.sh" "$1" "$2" "$3" "$4" "$work" "$SLURM_CPUS_PER_TASK"
cp "$work/times.tsv" "$SLURM_SUBMIT_DIR/times-$SLURM_JOB_ID.tsv"
