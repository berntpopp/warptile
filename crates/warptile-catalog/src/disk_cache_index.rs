//! LRU eviction index and restricted-permission filesystem helpers for
//! [`crate::disk_cache::DiskCacheObjectStore`].

use std::collections::{HashMap, VecDeque};
use std::fs::{self, File};
use std::io::Write as _;
use std::path::{Path, PathBuf};

#[derive(Debug, Default)]
pub(crate) struct EvictionIndex {
    order: VecDeque<String>,
    pub(crate) sizes: HashMap<String, (PathBuf, String, u64)>,
    by_location: HashMap<String, Vec<String>>,
    pub(crate) total_bytes: u64,
    pub(crate) evictions: u64,
}

impl EvictionIndex {
    pub(crate) fn touch(&mut self, key: &str) {
        if self.sizes.contains_key(key) && self.order.back().is_none_or(|b| b != key) {
            self.order.retain(|k| k != key);
            self.order.push_back(key.to_owned());
        }
    }

    pub(crate) fn record(
        &mut self,
        key: String,
        location: String,
        path: PathBuf,
        size: u64,
        max_bytes: u64,
    ) {
        if let Some((_, old_loc, old_size)) = self.sizes.remove(&key) {
            self.total_bytes = self.total_bytes.saturating_sub(old_size);
            self.order.retain(|k| k != &key);
            if let Some(vec) = self.by_location.get_mut(&old_loc) {
                vec.retain(|k| k != &key);
            }
        }
        self.sizes
            .insert(key.clone(), (path, location.clone(), size));
        self.by_location
            .entry(location)
            .or_default()
            .push(key.clone());
        self.order.push_back(key);
        self.total_bytes = self.total_bytes.saturating_add(size);

        while self.total_bytes > max_bytes && self.order.len() > 1 {
            if let Some(victim) = self.order.pop_front()
                && let Some((victim_path, victim_loc, victim_size)) = self.sizes.remove(&victim)
            {
                let _ = fs::remove_file(&victim_path);
                if let Some(vec) = self.by_location.get_mut(&victim_loc) {
                    vec.retain(|k| k != &victim);
                    if vec.is_empty() {
                        self.by_location.remove(&victim_loc);
                    }
                }
                self.total_bytes = self.total_bytes.saturating_sub(victim_size);
                self.evictions = self.evictions.saturating_add(1);
            }
        }
    }

    pub(crate) fn purge_location(&mut self, location: &str) {
        let Some(keys) = self.by_location.remove(location) else {
            return;
        };
        for key in keys {
            if let Some((path, _, size)) = self.sizes.remove(&key) {
                let _ = fs::remove_file(&path);
                self.total_bytes = self.total_bytes.saturating_sub(size);
            }
            self.order.retain(|k| k != &key);
        }
    }
}

/// Dedicated child directory inside the user-supplied `cache_dir` so startup cleanup and `0o700`
/// permissions NEVER touch or chmod arbitrary files outside Warptile's own cache namespace.
pub(crate) const CACHE_SUBDIR_NAME: &str = "warptile-disk-cache-v1";

pub(crate) fn sweep_stale_cache_files(dir: &Path) {
    let Ok(dir_meta) = fs::symlink_metadata(dir) else {
        return;
    };
    if dir_meta.file_type().is_symlink() || !dir_meta.is_dir() {
        return;
    }
    let Ok(entries) = fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        let p = entry.path();
        let Ok(meta) = fs::symlink_metadata(&p) else {
            continue;
        };
        // Never follow symlinks during cache cleanup!
        if meta.file_type().is_symlink() {
            continue;
        }
        if meta.is_dir() {
            sweep_stale_cache_files(&p);
        } else if let Some(name) = p.file_name().and_then(|n| n.to_str())
            && (name.contains(".tmp.")
                || Path::new(name)
                    .extension()
                    .is_some_and(|ext| ext.eq_ignore_ascii_case("cache")))
        {
            let _ = fs::remove_file(&p);
        }
    }
}

#[cfg(unix)]
pub(crate) fn set_dir_mode_0700(path: &Path) {
    use std::os::unix::fs::PermissionsExt as _;
    let _ = fs::set_permissions(path, fs::Permissions::from_mode(0o700));
}

#[cfg(not(unix))]
pub(crate) fn set_dir_mode_0700(_path: &Path) {}

pub(crate) fn write_and_sync_0600(path: &Path, data: &[u8]) -> std::io::Result<()> {
    let mut f = File::create(path)?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let _ = f.set_permissions(fs::Permissions::from_mode(0o600));
    }
    f.write_all(data)?;
    f.sync_all()
}
