//! Distributed cluster filesystem detection and fail-closed locking validation (#51).
//!
//! Parses Linux `/proc/self/mountinfo` in pure safe Rust (`#![forbid(unsafe_code)]`) to identify
//! the backing filesystem of a store directory (`Lustre`, `NFSv4`, `NFSv3`, `BeeGFS`, `CephFS`,
//! `GPFS`, `FUSE`, or local `ext4`/`xfs`/`tmpfs`) and refuses to write when a cluster filesystem
//! is mounted without coherent cross-node locking (such as Lustre without `-o flock` or `NFSv3`
//! mounted with `nolock`), unless `WARPTILE_ALLOW_LEASE_LOCK=1` is explicitly set.

use std::fs;
use std::path::{Path, PathBuf};

use warptile_core::CoreError;

/// Backing filesystem class relevant to cross-node exclusive write locking.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClusterFsKind {
    /// Local single-node filesystem (`ext4`, `xfs`, `btrfs`, `zfs`, `tmpfs`, etc.).
    Local,
    /// `NFSv4` (supports coherent server-side locks and atomic rename).
    NfsV4,
    /// `NFSv3` (requires NLM `lockd`; unsafe when mounted with `nolock`).
    NfsV3,
    /// Lustre parallel filesystem (requires `-o flock`; `noflock`/`localflock` are unsafe).
    Lustre,
    /// `BeeGFS` parallel filesystem.
    BeeGfs,
    /// `CephFS` distributed POSIX filesystem.
    CephFs,
    /// IBM Spectrum Scale / GPFS.
    Gpfs,
    /// Generic FUSE mount.
    Fuse,
    /// Unrecognized filesystem type.
    Other,
}

#[cfg(test)]
impl ClusterFsKind {
    /// Returns `true` for distributed/network filesystems shared across multiple compute nodes.
    #[must_use]
    pub const fn is_network_fs(self) -> bool {
        matches!(
            self,
            Self::NfsV4 | Self::NfsV3 | Self::Lustre | Self::BeeGfs | Self::CephFs | Self::Gpfs
        )
    }
}

/// Mount entry resolved for a store path from `/proc/self/mountinfo`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MountInfo {
    /// Mount point path.
    pub mount_point: PathBuf,
    /// Raw kernel filesystem type string (e.g. `"lustre"`, `"nfs4"`, `"ceph"`, `"ext4"`).
    pub fs_type: String,
    /// Classified filesystem kind.
    pub kind: ClusterFsKind,
    /// Combined per-mount and superblock options.
    pub options: Vec<String>,
}

impl MountInfo {
    /// Returns `true` if `opt` is present among the mount options (exact match or `key=val`).
    #[must_use]
    pub fn has_option(&self, opt: &str) -> bool {
        self.options.iter().any(|o| o == opt)
    }

    /// Returns `true` if the mount is read-only (`ro`).
    #[must_use]
    pub fn is_read_only(&self) -> bool {
        self.has_option("ro")
    }
}

/// Classifies a Linux kernel `fstype` string into a [`ClusterFsKind`].
#[must_use]
pub fn classify_fs_type(fs_type: &str) -> ClusterFsKind {
    let lower = fs_type.to_ascii_lowercase();
    match lower.as_str() {
        "ext2" | "ext3" | "ext4" | "xfs" | "btrfs" | "zfs" | "tmpfs" | "overlay" | "apfs"
        | "f2fs" => ClusterFsKind::Local,
        "nfs4" => ClusterFsKind::NfsV4,
        "nfs" => ClusterFsKind::NfsV3,
        "lustre" => ClusterFsKind::Lustre,
        "beegfs" | "fhgfs" => ClusterFsKind::BeeGfs,
        "ceph" | "fuse.ceph-fuse" => ClusterFsKind::CephFs,
        "gpfs" | "mmfs" => ClusterFsKind::Gpfs,
        s if s.starts_with("fuse") => ClusterFsKind::Fuse,
        _ => ClusterFsKind::Other,
    }
}

/// Parses Linux `/proc/self/mountinfo` text and returns the deepest mount covering `target`.
#[must_use]
pub fn find_mount_in_mountinfo(mountinfo: &str, target: &Path) -> Option<MountInfo> {
    let mut best: Option<MountInfo> = None;
    let mut best_len = 0_usize;

    for line in mountinfo.lines() {
        let Some((left, right)) = line.split_once(" - ") else {
            continue;
        };
        let left_cols: Vec<&str> = left.split(' ').collect();
        let right_cols: Vec<&str> = right.split(' ').collect();
        let (Some(&raw_mp), Some(&mount_opts)) = (left_cols.get(4), left_cols.get(5)) else {
            continue;
        };
        let (Some(&fs_type), Some(&super_opts)) = (right_cols.first(), right_cols.get(2)) else {
            continue;
        };
        let decoded_mp = unescape_mount_path(raw_mp);
        let mp = PathBuf::from(&decoded_mp);
        if !target.starts_with(&mp) {
            continue;
        }
        let mp_len = decoded_mp.len();
        if mp_len >= best_len {
            best_len = mp_len;
            let mut options: Vec<String> = mount_opts
                .split(',')
                .chain(super_opts.split(','))
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .collect();
            options.sort();
            options.dedup();
            best = Some(MountInfo {
                mount_point: mp,
                fs_type: fs_type.to_owned(),
                kind: classify_fs_type(fs_type),
                options,
            });
        }
    }
    best
}

/// Detects the backing mount info of `path` by inspecting `/proc/self/mountinfo` (Linux only).
#[must_use]
pub fn detect_mount_info(path: &Path) -> Option<MountInfo> {
    let raw = fs::read_to_string("/proc/self/mountinfo").ok()?;
    let resolved = fs::canonicalize(path)
        .or_else(|_| {
            path.parent()
                .map(fs::canonicalize)
                .transpose()
                .map(|p| p.unwrap_or_else(|| path.to_path_buf()))
        })
        .unwrap_or_else(|_| path.to_path_buf());
    find_mount_in_mountinfo(&raw, &resolved)
}

/// Validates that `mount` supports safe cross-node exclusive write locking.
///
/// Fails closed on:
/// - Read-only mounts (`ro`).
/// - Lustre mounted with `noflock` or `localflock` (unless `allow_lease_only` is `true`).
/// - `NFSv3` mounted with `nolock` (unless `allow_lease_only` is `true`).
///
/// # Errors
/// Returns [`CoreError::Storage`] with actionable mount remediation instructions.
pub fn validate_mount_locking(
    store_dir: &Path,
    mount: &MountInfo,
    allow_lease_only: bool,
) -> Result<(), CoreError> {
    if mount.is_read_only() {
        return Err(CoreError::Storage(format!(
            "refusing to write to {}: filesystem {} ({}) is mounted read-only (ro)",
            store_dir.display(),
            mount.mount_point.display(),
            mount.fs_type
        )));
    }
    if allow_lease_only {
        return Ok(());
    }
    match mount.kind {
        ClusterFsKind::Lustre if mount.has_option("noflock") || mount.has_option("localflock") => {
            return Err(CoreError::Storage(format!(
                "refusing to write to {}: Lustre mount {} has coherent cross-node flock \
                 disabled (found noflock/localflock). Remount Lustre with `-o flock`, move \
                 the store to a flock-enabled filesystem, or set WARPTILE_ALLOW_LEASE_LOCK=1",
                store_dir.display(),
                mount.mount_point.display()
            )));
        }
        ClusterFsKind::NfsV3 if mount.has_option("nolock") => {
            return Err(CoreError::Storage(format!(
                "refusing to write to {}: NFSv3 mount {} is mounted with `nolock`, which \
                 disables cross-node locking. Remount with NFSv4 or remove `nolock`, or set \
                 WARPTILE_ALLOW_LEASE_LOCK=1",
                store_dir.display(),
                mount.mount_point.display()
            )));
        }
        _ => {}
    }
    Ok(())
}

/// Validates the cluster filesystem backing `store_dir` before acquiring the write lock.
///
/// # Errors
/// Returns [`CoreError::Storage`] if `/proc/self/mountinfo` indicates unsafe locking options.
pub fn validate_cluster_fs_locking(
    store_dir: &Path,
    allow_lease_only: bool,
) -> Result<(), CoreError> {
    if let Some(mount) = detect_mount_info(store_dir) {
        validate_mount_locking(store_dir, &mount, allow_lease_only)?;
    }
    Ok(())
}

fn unescape_mount_path(raw: &str) -> String {
    raw.replace("\\040", " ")
        .replace("\\011", "\t")
        .replace("\\012", "\n")
        .replace("\\134", "\\")
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    const SAMPLE_MOUNTINFO: &str = "\
22 1 0:21 / / rw,relatime shared:1 - ext4 /dev/sda1 rw,errors=remount-ro
45 22 0:44 / /mnt/lustre_bad rw,relatime shared:2 - lustre 10.0.0.1@o2ib:/fs rw,localflock
46 22 0:45 / /mnt/lustre_ok rw,relatime shared:3 - lustre 10.0.0.1@o2ib:/fs rw,flock
47 22 0:46 / /mnt/nfs3_bad rw,relatime shared:4 - nfs 10.0.0.2:/exp rw,vers=3,nolock
48 22 0:47 / /mnt/nfs4_ok rw,relatime shared:5 - nfs4 10.0.0.2:/exp rw,vers=4.2
49 22 0:48 / /mnt/ceph_ok rw,relatime shared:6 - ceph 10.0.0.3:/ rw,acl
50 22 0:49 / /mnt/beegfs_ok rw,relatime shared:7 - beegfs beegfs_nodev rw
51 22 0:50 / /mnt/ro_disk ro,relatime shared:8 - ext4 /dev/sdb1 ro
";

    #[test]
    fn validates_lustre_nfs_ceph_beegfs_and_ro_mounts() {
        let lustre_bad =
            find_mount_in_mountinfo(SAMPLE_MOUNTINFO, Path::new("/mnt/lustre_bad/store")).unwrap();
        assert_eq!(lustre_bad.kind, ClusterFsKind::Lustre);
        assert!(
            validate_mount_locking(Path::new("/mnt/lustre_bad/store"), &lustre_bad, false).is_err()
        );
        assert!(
            validate_mount_locking(Path::new("/mnt/lustre_bad/store"), &lustre_bad, true).is_ok()
        );

        let lustre_ok =
            find_mount_in_mountinfo(SAMPLE_MOUNTINFO, Path::new("/mnt/lustre_ok/store")).unwrap();
        assert!(
            validate_mount_locking(Path::new("/mnt/lustre_ok/store"), &lustre_ok, false).is_ok()
        );

        let nfs3_bad =
            find_mount_in_mountinfo(SAMPLE_MOUNTINFO, Path::new("/mnt/nfs3_bad/store")).unwrap();
        assert_eq!(nfs3_bad.kind, ClusterFsKind::NfsV3);
        assert!(
            validate_mount_locking(Path::new("/mnt/nfs3_bad/store"), &nfs3_bad, false).is_err()
        );

        for p in ["/mnt/nfs4_ok/s", "/mnt/ceph_ok/s", "/mnt/beegfs_ok/s"] {
            let m = find_mount_in_mountinfo(SAMPLE_MOUNTINFO, Path::new(p)).unwrap();
            assert!(m.kind.is_network_fs());
            assert!(validate_mount_locking(Path::new(p), &m, false).is_ok());
        }

        let ro =
            find_mount_in_mountinfo(SAMPLE_MOUNTINFO, Path::new("/mnt/ro_disk/store")).unwrap();
        assert!(validate_mount_locking(Path::new("/mnt/ro_disk/store"), &ro, true).is_err());
    }
}
