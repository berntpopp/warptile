# Cluster Filesystems, Locking & SLURM Guidance

Warptile coordinates exclusive writes across cluster nodes using a two-layer lock under
`<store>/warptile_meta/`:

1. **OS advisory `flock`** on `.write.lock` (immediate conflict detection and instant kernel cleanup on crash).
2. **Atomic cross-node `.write.lease`** (`O_CREAT | O_EXCL`) with monotonic renewal heartbeats and
   content-observed stale-lease reclamation (no cross-node wall-clock comparison).
3. **Fail-closed mount verification** (`store_lock_cluster.rs`): before writing, Warptile inspects
   `/proc/self/mountinfo` and refuses to write when coherent cross-node locking is disabled.

## Filesystem Safety Matrix

| Filesystem | Safe for Multi-Node Writes? | Required Mount Options / Notes |
| --- | --- | --- |
| Local `ext4` / `xfs` / `zfs` / `tmpfs` | Yes (single node) | Recommended for highest small-file throughput (`TMPDIR` / node-local NVMe). |
| `NFSv4` (`vers=4.1` / `4.2`) | Yes | Coherent server-side locking + atomic rename. Warptile avoids negative dentry lookup races via directory scans (`local_exists`). |
| `Lustre` (`-o flock`) | Yes | **Must** be mounted with `-o flock`. Warptile refuses to write on `noflock` or `localflock` mounts unless `WARPTILE_ALLOW_LEASE_LOCK=1` is explicitly set. |
| `BeeGFS` | Yes | Supports `flock` + atomic `O_CREAT \| O_EXCL` lease files. |
| `CephFS` | Yes | Supports POSIX `flock` + atomic rename + `O_CREAT \| O_EXCL`. |
| `NFSv3` with `nolock` | **No (refused)** | Warptile detects `nolock` and refuses to write (upgrade to `NFSv4` or remove `nolock`). |
| Read-only (`ro`) mounts | **No (refused)** | Readers work cleanly; writers fail closed immediately. |

## Concurrent Readers During Writes, Compaction & GDPR Erasure

- Readers open immutable MVCC manifest snapshots (`manifest/snap/{seq:020}`) and never acquire the
  write lock.
- Concurrent `inspect`, `query`, and `export` commands on other cluster nodes see a consistent
  pre-commit or post-commit snapshot during `ingest`, `compact`, and `delete --shred-subject`.
- On network filesystems with attribute/dentry caches, Warptile probes snapshot existence via
  parent-directory reads rather than direct `stat(seq + 1)` so `NFSv4` negative dentries cannot
  hide newly committed snapshots.

## SLURM & Cluster Stress Scripts

- [`scripts/cluster/stress_cluster_locks.sh`](../scripts/cluster/stress_cluster_locks.sh): runs
  concurrent multi-process writers (`--wait-for-writer 120`) alongside continuous readers and live
  compaction on any target directory.
- [`scripts/cluster/slurm_stress.sbatch`](../scripts/cluster/slurm_stress.sbatch): SLURM job
  template that pins `RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK`, stages scratch files in
  `$SLURM_TMPDIR`, and compares node-local disk vs shared cluster filesystem throughput.
