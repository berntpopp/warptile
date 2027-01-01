# Cluster Filesystems, Locking & SLURM Deployment

Warptile coordinates exclusive store writes across local and HPC compute nodes using a layered
lock:

1. **Mount-option pre-flight check (`/proc/self/mountinfo`)**: On Linux, Warptile inspects the
   backing mount of `<store>` as raw bytes before opening the write lock and **refuses writes
   fail-closed** when the mount is read-only (`ro`), Lustre without coherent flock
   (`noflock`/`localflock`), NFSv3 with `nolock`, `local_lock=flock`, or `local_lock=all`, or
   BeeGFS with `tuneUseGlobalFileLocks=false`.
2. **Coherent OS `flock` (`warptile_meta/.write.lock`)**: Blocks concurrent local and cross-node
   writers on `NFSv4`, `Lustre (-o flock)`, `CephFS`, `GPFS`, and `BeeGFS`
   (`tuneUseGlobalFileLocks=true`).
3. **Atomic Lease + Heartbeat (`warptile_meta/.write.lease`)**: Protects against crashed remote
   writers and supports opt-in lease-only operation (`WARPTILE_ALLOW_LEASE_LOCK=1`) on filesystems
   without global `flock`.
4. **Lock-free Concurrent Readers**: Readers read immutable snapshots and catalog pages without
   acquiring the write lock. During GDPR `--shred-subject` erasure, concurrent readers fail closed
   until erasure finishes, so that none of them reads what is being erased. What stays is listed in the
   [CLI guide](cli-guide.md#files-with-several-people).

## Recommended Mount Options

| Filesystem | Required Mount / Client Option | Notes |
| --- | --- | --- |
| **Lustre** | `-o flock` | `noflock` and `localflock` are refused unless `WARPTILE_ALLOW_LEASE_LOCK=1`. |
| **NFSv4** | `vers=4.1` / `vers=4.2` | Native server-side locking and atomic rename supported. |
| **NFSv3** | NLM `lockd` enabled | `nolock`, `local_lock=flock`, and `local_lock=all` are refused unless `WARPTILE_ALLOW_LEASE_LOCK=1`. |
| **BeeGFS** | `tuneUseGlobalFileLocks=true` | Required in `beegfs-client.conf` for cross-node `flock`. Because BeeGFS does not expose this option in `mountinfo`, Warptile checks `cfgFile=` / `/proc/fs/beegfs/*/config` and **refuses writes fail-closed** unless `tuneUseGlobalFileLocks=true` is verified or `WARPTILE_ALLOW_LEASE_LOCK=1` is set. |
| **CephFS** | default kernel or `ceph-fuse` | Supports POSIX `flock` and atomic rename. |
| **GPFS / Spectrum Scale** | default | Supports cluster-wide `flock`. |

## SLURM & Local Validation

```bash
# Run multi-process lock, compaction, and concurrent reader stress test locally:
./scripts/cluster/stress_cluster_locks.sh target/release/warptile

# Submit 2-node cross-kernel SLURM stress job targeting a shared cluster filesystem:
WARPTILE_CLUSTER_DIR=/mnt/lustre/warptile-test sbatch scripts/cluster/slurm_stress.sbatch
```

Pin `RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK` and point `TMPDIR=$SLURM_TMPDIR` at node-local NVMe
scratch for bulk-ingest tile spooling.
