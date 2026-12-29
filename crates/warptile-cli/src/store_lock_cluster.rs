//! Distributed cluster filesystem detection and fail-closed locking validation (#51).
//!
//! Parses Linux `/proc/self/mountinfo` as raw bytes in pure safe Rust (`#![forbid(unsafe_code)]`)
//! so unrelated non-UTF-8 mount paths never disable validation. Refuses to write when a cluster
//! filesystem is mounted without coherent cross-node locking (read-only `ro`, Lustre
//! `noflock`/`localflock`, `NFSv3` `nolock`/`local_lock=flock`/`local_lock=all`, or `BeeGFS`
//! `tuneUseGlobalFileLocks=false`), unless `WARPTILE_ALLOW_LEASE_LOCK=1` is explicitly set.

use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};

use tracing::warn;
use warptile_core::CoreError;

/// Backing filesystem class relevant to cross-node exclusive write locking.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClusterFsKind {
    /// Local single-node filesystem (`ext4`, `xfs`, `btrfs`, `zfs`, `tmpfs`, etc.).
    Local,
    /// `NFSv4` (supports coherent server-side locks and atomic rename).
    NfsV4,
    /// `NFSv3` (requires NLM `lockd`; unsafe with `nolock`, `local_lock=flock`, `local_lock=all`).
    NfsV3,
    /// Lustre parallel filesystem (requires `-o flock`; `noflock`/`localflock` are unsafe).
    Lustre,
    /// `BeeGFS` parallel filesystem (requires `tuneUseGlobalFileLocks=true` for cross-node flock).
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
    /// Returns `true` if `opt` is present among the mount options (exact token match).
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

/// Parses Linux `/proc/self/mountinfo` raw bytes and returns the deepest mount covering `target`.
///
/// Operates directly on raw bytes so unrelated non-UTF-8 mount paths never abort parsing.
#[must_use]
pub fn find_mount_in_mountinfo_bytes(mountinfo: &[u8], target: &Path) -> Option<MountInfo> {
    let mut best: Option<MountInfo> = None;
    let mut best_len = 0_usize;

    for raw_line in mountinfo.split(|&b| b == b'\n') {
        let line = raw_line.strip_suffix(b"\r").unwrap_or(raw_line);
        if line.is_empty() {
            continue;
        }
        let Some(sep) = line.windows(3).position(|w| w == b" - ") else {
            continue;
        };
        let left = line.get(..sep).unwrap_or_default();
        let right = line.get(sep + 3..).unwrap_or_default();
        let left_cols: Vec<&[u8]> = left.split(|&b| b == b' ').collect();
        let right_cols: Vec<&[u8]> = right.split(|&b| b == b' ').collect();
        let (Some(&raw_mp), Some(&mount_opts_bytes)) = (left_cols.get(4), left_cols.get(5)) else {
            continue;
        };
        let (Some(&fs_type_bytes), Some(&super_opts_bytes)) =
            (right_cols.first(), right_cols.get(2))
        else {
            continue;
        };
        let decoded_mp_bytes = unescape_mount_path_bytes(raw_mp);
        let mp = path_from_bytes(&decoded_mp_bytes);
        if !target.starts_with(&mp) {
            continue;
        }
        let mp_len = decoded_mp_bytes.len();
        if mp_len >= best_len {
            best_len = mp_len;
            let fs_type = String::from_utf8_lossy(fs_type_bytes).into_owned();
            let mount_opts = String::from_utf8_lossy(mount_opts_bytes);
            let super_opts = String::from_utf8_lossy(super_opts_bytes);
            let mut options: Vec<String> = mount_opts
                .split(',')
                .chain(super_opts.split(','))
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .collect();
            options.sort();
            options.dedup();
            let kind = classify_fs_type(&fs_type);
            best = Some(MountInfo {
                mount_point: mp,
                fs_type,
                kind,
                options,
            });
        }
    }
    best
}

/// Parses UTF-8 `/proc/self/mountinfo` text (convenience wrapper over [`find_mount_in_mountinfo_bytes`]).
#[cfg(test)]
#[must_use]
pub fn find_mount_in_mountinfo(mountinfo: &str, target: &Path) -> Option<MountInfo> {
    find_mount_in_mountinfo_bytes(mountinfo.as_bytes(), target)
}

/// Resolves `path` against `cwd` and canonicalizes its nearest existing ancestor so relative or
/// not-yet-created store paths always match `/proc/self/mountinfo` mount points.
fn resolve_target_path(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    if let Ok(canon) = fs::canonicalize(&abs) {
        return canon;
    }
    let mut missing_suffix = Vec::new();
    let mut cur = abs.as_path();
    while let Some(parent) = cur.parent() {
        if let Some(name) = cur.file_name() {
            missing_suffix.push(name.to_os_string());
        }
        if let Ok(canon_parent) = fs::canonicalize(parent) {
            let mut rebuilt = canon_parent;
            for seg in missing_suffix.into_iter().rev() {
                rebuilt.push(seg);
            }
            return rebuilt;
        }
        cur = parent;
    }
    abs
}

/// Validates that `mount` supports safe cross-node exclusive write locking.
///
/// Fails closed on:
/// - Read-only mounts (`ro`).
/// - Lustre mounted with `noflock` or `localflock` (unless `allow_lease_only` is `true`).
/// - `NFSv3` mounted with `nolock`, `local_lock=flock`, or `local_lock=all` (unless
///   `allow_lease_only` is `true`).
/// - `BeeGFS` mounted with `tuneUseGlobalFileLocks=false` (unless `allow_lease_only` is `true`).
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
        ClusterFsKind::NfsV3
            if mount.has_option("nolock")
                || mount.has_option("local_lock=flock")
                || mount.has_option("local_lock=all") =>
        {
            return Err(CoreError::Storage(format!(
                "refusing to write to {}: NFSv3 mount {} disables coherent cross-node flock \
                 (found nolock / local_lock=flock / local_lock=all). Remount with NFSv4 or \
                 enable server-side NLM locking, or set WARPTILE_ALLOW_LEASE_LOCK=1",
                store_dir.display(),
                mount.mount_point.display()
            )));
        }
        ClusterFsKind::BeeGfs if !beegfs_global_locks_verified(mount) => {
            return Err(CoreError::Storage(format!(
                "refusing to write to {}: BeeGFS mount {} cannot be verified to have \
                 `tuneUseGlobalFileLocks=true` (BeeGFS defaults to node-local flock and does not \
                 expose this setting in mountinfo). Set `tuneUseGlobalFileLocks = true` in \
                 beegfs-client.conf and remount BeeGFS, or pass WARPTILE_ALLOW_LEASE_LOCK=1",
                store_dir.display(),
                mount.mount_point.display()
            )));
        }
        _ => {}
    }
    Ok(())
}

/// Verifies whether a `BeeGFS` mount explicitly enables global file locks, inspecting an explicit
/// mount option, live kernel-client config under `/proc/fs/beegfs/*/config` (preferred over
/// `cfgFile=<path>` so stale pre-remount config files never override live mount state), or
/// `cfgFile=<path>` as fallback. Fails closed (`false`) when global locks cannot be verified.
fn beegfs_global_locks_verified(mount: &MountInfo) -> bool {
    beegfs_global_locks_verified_with_proc(mount, Path::new("/proc/fs/beegfs"))
}

fn beegfs_global_locks_verified_with_proc(mount: &MountInfo, proc_root: &Path) -> bool {
    if mount.has_option("tuneUseGlobalFileLocks=true") {
        return true;
    }
    if mount.has_option("tuneUseGlobalFileLocks=false") {
        return false;
    }
    if let Ok(entries) = fs::read_dir(proc_root) {
        let mut saw_any = false;
        let mut all_enabled = true;
        for entry in entries.flatten() {
            let cfg = entry.path().join("config");
            if let Ok(text) = fs::read_to_string(cfg) {
                saw_any = true;
                if !config_enables_beegfs_global_locks(&text) {
                    all_enabled = false;
                }
            }
        }
        if saw_any {
            return all_enabled;
        }
    }
    for opt in &mount.options {
        if let Some(cfg_path) = opt.strip_prefix("cfgFile=")
            && let Ok(text) = fs::read_to_string(cfg_path)
        {
            return config_enables_beegfs_global_locks(&text);
        }
    }
    false
}

/// Parses a `BeeGFS` config or `/proc/fs/beegfs/*/config` text: ignores whole-line `#` comments,
/// uses last-key-wins semantics, and recognizes `BeeGFS` boolean truthy spellings
/// (`true`, `1`, `y`, `yes`, `on`, case-insensitive).
fn config_enables_beegfs_global_locks(text: &str) -> bool {
    let mut enabled = false;
    for raw in text.lines() {
        let trimmed = raw.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        if let Some((k, v)) = trimmed.split_once('=')
            && k.trim() == "tuneUseGlobalFileLocks"
        {
            let val = v.trim();
            enabled = val.eq_ignore_ascii_case("true")
                || val == "1"
                || val.eq_ignore_ascii_case("y")
                || val.eq_ignore_ascii_case("yes")
                || val.eq_ignore_ascii_case("on");
        }
    }
    enabled
}

/// Validates the cluster filesystem backing `store_dir` before acquiring the write lock.
///
/// # Errors
/// Returns [`CoreError::Storage`] if `/proc/self/mountinfo` indicates unsafe locking options.
pub fn validate_cluster_fs_locking(
    store_dir: &Path,
    allow_lease_only: bool,
) -> Result<(), CoreError> {
    let Ok(raw) = fs::read("/proc/self/mountinfo") else {
        return Ok(());
    };
    let resolved = resolve_target_path(store_dir);
    if let Some(mount) = find_mount_in_mountinfo_bytes(&raw, &resolved) {
        validate_mount_locking(store_dir, &mount, allow_lease_only)?;
    } else if !raw.is_empty() {
        warn!(
            "could not match {} (resolved {}) to any /proc/self/mountinfo entry; verify cluster \
             filesystem locking manually",
            store_dir.display(),
            resolved.display()
        );
    }
    Ok(())
}

fn unescape_mount_path_bytes(raw: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(raw.len());
    let mut i = 0_usize;
    while i < raw.len() {
        if raw.get(i) == Some(&b'\\')
            && let (Some(&d1), Some(&d2), Some(&d3)) =
                (raw.get(i + 1), raw.get(i + 2), raw.get(i + 3))
            && (b'0'..=b'3').contains(&d1)
            && (b'0'..=b'7').contains(&d2)
            && (b'0'..=b'7').contains(&d3)
        {
            let val = ((d1 - b'0') << 6) | ((d2 - b'0') << 3) | (d3 - b'0');
            out.push(val);
            i += 4;
            continue;
        }
        if let Some(&b) = raw.get(i) {
            out.push(b);
        }
        i += 1;
    }
    out
}

#[cfg(unix)]
fn path_from_bytes(bytes: &[u8]) -> PathBuf {
    use std::os::unix::ffi::OsStrExt as _;
    PathBuf::from(OsString::from(std::ffi::OsStr::from_bytes(bytes)))
}

#[cfg(not(unix))]
fn path_from_bytes(bytes: &[u8]) -> PathBuf {
    PathBuf::from(OsString::from(String::from_utf8_lossy(bytes).into_owned()))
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
471 22 0:461 / /mnt/nfs3_local_flock rw,relatime shared:4 - nfs 10.0.0.2:/exp rw,vers=3,local_lock=flock
472 22 0:462 / /mnt/nfs3_local_all rw,relatime shared:4 - nfs 10.0.0.2:/exp rw,vers=3,local_lock=all
48 22 0:47 / /mnt/nfs4_ok rw,relatime shared:5 - nfs4 10.0.0.2:/exp rw,vers=4.2
49 22 0:48 / /mnt/ceph_ok rw,relatime shared:6 - ceph 10.0.0.3:/ rw,acl
50 22 0:49 / /mnt/beegfs_ok rw,relatime shared:7 - beegfs beegfs_nodev rw,tuneUseGlobalFileLocks=true
501 22 0:491 / /mnt/beegfs_bad rw,relatime shared:7 - beegfs beegfs_nodev rw,tuneUseGlobalFileLocks=false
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

        for p in [
            "/mnt/nfs3_bad/store",
            "/mnt/nfs3_local_flock/store",
            "/mnt/nfs3_local_all/store",
        ] {
            let m = find_mount_in_mountinfo(SAMPLE_MOUNTINFO, Path::new(p)).unwrap();
            assert_eq!(m.kind, ClusterFsKind::NfsV3);
            assert!(validate_mount_locking(Path::new(p), &m, false).is_err());
            assert!(validate_mount_locking(Path::new(p), &m, true).is_ok());
        }

        let beegfs_bad =
            find_mount_in_mountinfo(SAMPLE_MOUNTINFO, Path::new("/mnt/beegfs_bad/store")).unwrap();
        assert!(
            validate_mount_locking(Path::new("/mnt/beegfs_bad/store"), &beegfs_bad, false).is_err()
        );
        // Default BeeGFS mountinfo without cfgFile/procfs proof must fail closed unless opted in.
        let beegfs_default = find_mount_in_mountinfo(
            "50 22 0:49 / /mnt/beegfs_def rw - beegfs beegfs_nodev rw\n",
            Path::new("/mnt/beegfs_def/store"),
        )
        .unwrap();
        assert!(
            validate_mount_locking(Path::new("/mnt/beegfs_def/store"), &beegfs_default, false)
                .is_err()
        );
        assert!(
            validate_mount_locking(Path::new("/mnt/beegfs_def/store"), &beegfs_default, true)
                .is_ok()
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

    #[test]
    fn non_utf8_unrelated_mount_does_not_disable_validation() {
        let mut raw = b"10 1 0:10 / /mnt/weird_\xff_mount rw - tmpfs tmpfs rw\n".to_vec();
        raw.extend_from_slice(SAMPLE_MOUNTINFO.as_bytes());
        let found =
            find_mount_in_mountinfo_bytes(&raw, Path::new("/mnt/lustre_bad/store")).unwrap();
        assert_eq!(found.kind, ClusterFsKind::Lustre);
        assert!(validate_mount_locking(Path::new("/mnt/lustre_bad/store"), &found, false).is_err());
    }

    #[test]
    fn beegfs_config_parser_and_procfs_precedence_are_strict() {
        // Accept BeeGFS procfs/config truthy spellings.
        for truthy in ["true", "TRUE", "1", "y", "yes", "YES", "on", "On"] {
            assert!(
                config_enables_beegfs_global_locks(&format!("tuneUseGlobalFileLocks = {truthy}\n")),
                "expected {truthy} to enable global locks"
            );
        }
        for falsy in ["false", "0", "n", "no", "off", "true # trailing"] {
            assert!(
                !config_enables_beegfs_global_locks(&format!("tuneUseGlobalFileLocks = {falsy}\n")),
                "expected {falsy} to NOT enable global locks"
            );
        }
        // Whole-line `#` comments are ignored; last-key-wins overrides earlier entries.
        assert!(!config_enables_beegfs_global_locks(
            "# tuneUseGlobalFileLocks = true\n"
        ));
        assert!(!config_enables_beegfs_global_locks(
            "tuneUseGlobalFileLocks = true\ntuneUseGlobalFileLocks = false\n"
        ));
        assert!(config_enables_beegfs_global_locks(
            "tuneUseGlobalFileLocks = false\ntuneUseGlobalFileLocks = 1\n"
        ));

        // Live procfs config MUST win over a stale edited cfgFile on disk before remount!
        let dir = tempfile::tempdir().unwrap();
        let stale_cfg = dir.path().join("beegfs-client.conf");
        fs::write(&stale_cfg, "tuneUseGlobalFileLocks = true\n").unwrap();
        let proc_dir = dir.path().join("proc_beegfs");
        let client_dir = proc_dir.join("1234-beegfs");
        fs::create_dir_all(&client_dir).unwrap();
        fs::write(client_dir.join("config"), "tuneUseGlobalFileLocks = 0\n").unwrap();

        let line = format!(
            "55 22 0:55 / /mnt/beegfs_stale rw - beegfs beegfs_nodev rw,cfgFile={}\n",
            stale_cfg.display()
        );
        let mount = find_mount_in_mountinfo(&line, Path::new("/mnt/beegfs_stale/store")).unwrap();
        assert!(
            !beegfs_global_locks_verified_with_proc(&mount, &proc_dir),
            "procfs live value (= 0) must override stale cfgFile (= true)"
        );
        // Flipping procfs to live `= 1` enables verification.
        fs::write(client_dir.join("config"), "tuneUseGlobalFileLocks = 1\n").unwrap();
        assert!(beegfs_global_locks_verified_with_proc(&mount, &proc_dir));
    }
}
