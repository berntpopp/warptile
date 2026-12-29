//! Cluster-safe exclusive write locking (`flock` + atomic `O_CREAT | O_EXCL` `.write.lease` with
//! heartbeat renewal and stale-lease reclamation), persistent `FileEnvelopeKeyring` wiring, and
//! atomic `NamedTempFile` file persistence helpers for `<store>/warptile_meta/`.

use std::fs::{self, File, OpenOptions, TryLockError};
use std::io::{ErrorKind, Write as _};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex, PoisonError};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use serde::{Deserialize, Serialize};
use tempfile::Builder;
use tracing::warn;
use warptile_core::{CoreError, crash_point};

#[cfg(test)]
use crate::args::StoreAccessArgs;
pub use crate::store_meta::{default_keyring_path, open_keyring_for_read, open_keyring_for_write};

/// Subdirectory name storing local sidecar metadata, lock files, and the default keyring.
pub const META_DIR: &str = "warptile_meta";
pub(crate) const KEYRING_FILE: &str = "keyring.wkey";
const WRITE_LOCK_FILE: &str = ".write.lock";
const WRITE_LEASE_FILE: &str = ".write.lease";
const WRITE_LEASE_RENEW_PREFIX: &str = ".write.lease.renew.";
const WRITE_RECLAIM_FILE: &str = ".write.lease.reclaim";
const ALLOW_LEASE_LOCK_VAR: &str = "WARPTILE_ALLOW_LEASE_LOCK";
const DEFAULT_LEASE_TTL: Duration = Duration::from_secs(30);
const DEFAULT_LEASE_RENEW: Duration = Duration::from_secs(10);
const RECLAIM_STALE: Duration = Duration::from_secs(5);
const INIT_GRACE: Duration = Duration::from_secs(2);

static TOKEN_SEQ: AtomicU64 = AtomicU64::new(1);

/// Non-intrusive probe result for whether a writer currently holds the store write lock.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LockProbe {
    /// A live writer currently holds the lock or lease.
    Active,
    /// No writer holds the lock.
    Free,
    /// The filesystem did not permit probing (e.g. read-only mount or `ENOSYS`).
    CannotProbe,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
struct WriteLease {
    host: String,
    pid: u32,
    token: String,
    #[serde(default)]
    renewal: u64,
}

/// Local monotonic tracker for observing whether an existing `.write.lease` has gone stale without
/// ever comparing wall clocks across cluster nodes.
#[derive(Debug, Default)]
struct LeaseWatch {
    observed: Option<Vec<u8>>,
    since: Option<Instant>,
    reclaim_since: Option<Instant>,
}

impl LeaseWatch {
    fn observe(&mut self, bytes: &[u8]) -> Duration {
        if self.observed.as_deref() == Some(bytes) {
            return self.since.as_ref().map_or(Duration::ZERO, Instant::elapsed);
        }
        self.observed = Some(bytes.to_vec());
        self.since = Some(Instant::now());
        Duration::ZERO
    }

    fn reset(&mut self) {
        self.observed = None;
        self.since = None;
    }
}

/// RAII guard for the cross-node atomic `.write.lease` file and its renewal thread.
#[derive(Debug)]
struct LeaseGuard {
    path: PathBuf,
    token: String,
    stop: Arc<(Mutex<bool>, Condvar)>,
    lost: Arc<AtomicBool>,
    heartbeat: Option<JoinHandle<()>>,
}

impl Drop for LeaseGuard {
    fn drop(&mut self) {
        {
            let (lock, cvar) = &*self.stop;
            let mut stopped = lock.lock().unwrap_or_else(PoisonError::into_inner);
            *stopped = true;
            cvar.notify_all();
        }
        if let Some(handle) = self.heartbeat.take() {
            let _ = handle.join();
        }
        if !self.lost.load(Ordering::Acquire)
            && read_lease(&self.path).is_some_and(|l| l.token == self.token)
        {
            let _ = fs::remove_file(&self.path);
        }
    }
}

/// RAII guard holding an exclusive write lock on `<store>/warptile_meta/` across a mutating CLI
/// operation: both an atomic cross-node `.write.lease` file and (when supported by the filesystem)
/// an OS advisory `flock` on `.write.lock`.
#[derive(Debug)]
pub struct StoreWriteLock {
    // Dropped first so `.write.lease` is removed while `flock` is still held.
    lease: LeaseGuard,
    _flock: Option<File>,
}

impl StoreWriteLock {
    /// Returns `true` if the lease heartbeat lost the exclusive write lease.
    #[must_use]
    pub fn is_lost(&self) -> bool {
        self.lease.lost.load(Ordering::Acquire)
    }

    /// Fails cleanly if the exclusive write lease was lost while the command was running.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the write lease was lost.
    pub fn check_held(&self) -> Result<(), CoreError> {
        if self.is_lost() {
            return Err(CoreError::Storage(format!(
                "lost exclusive write lease {}; another writer may have taken over",
                self.lease.path.display()
            )));
        }
        Ok(())
    }
}

/// Returns the current host name without unsafe syscalls, for scoping cluster lock/lease entries.
#[must_use]
pub(crate) fn machine_hostname() -> String {
    let clean = |s: String| (!s.trim().is_empty()).then(|| s.trim().to_owned());
    ["/proc/sys/kernel/hostname", "/etc/hostname"]
        .into_iter()
        .find_map(|p| fs::read_to_string(p).ok().and_then(clean))
        .or_else(|| {
            ["HOSTNAME", "HOST"]
                .into_iter()
                .find_map(|v| std::env::var(v).ok().and_then(clean))
        })
        .unwrap_or_else(|| "unknown".to_owned())
}

fn allow_lease_only_lock() -> bool {
    std::env::var(ALLOW_LEASE_LOCK_VAR).is_ok_and(|v| v.trim() == "1")
}

fn fresh_token(host: &str, pid: u32) -> String {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    format!(
        "{host}-{pid}-{nanos}-{}",
        TOKEN_SEQ.fetch_add(1, Ordering::Relaxed)
    )
}

#[cfg(target_os = "linux")]
fn pid_is_alive(pid: u32) -> bool {
    !Path::new("/proc").is_dir() || Path::new(&format!("/proc/{pid}")).exists()
}

#[cfg(not(target_os = "linux"))]
const fn pid_is_alive(_pid: u32) -> bool {
    true
}

fn read_lease(path: &Path) -> Option<WriteLease> {
    serde_json::from_slice(&fs::read(path).ok()?).ok()
}

fn is_dead_local_lease(bytes: &[u8]) -> bool {
    serde_json::from_slice::<WriteLease>(bytes)
        .is_ok_and(|lease| lease.host == machine_hostname() && !pid_is_alive(lease.pid))
}

fn try_reclaim_stale_lease(
    meta_dir: &Path,
    lease_path: &Path,
    expected_bytes: &[u8],
    watch: &mut LeaseWatch,
) -> Result<bool, CoreError> {
    let reclaim_path = meta_dir.join(WRITE_RECLAIM_FILE);
    match OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&reclaim_path)
    {
        Ok(_reclaim) => {
            watch.reclaim_since = None;
            if fs::read(lease_path).ok().as_deref() == Some(expected_bytes) {
                let _ = fs::remove_file(lease_path);
            }
            let _ = fs::remove_file(&reclaim_path);
            watch.reset();
            Ok(true)
        }
        Err(e) if e.kind() == ErrorKind::AlreadyExists => {
            if watch
                .reclaim_since
                .get_or_insert_with(Instant::now)
                .elapsed()
                >= RECLAIM_STALE
            {
                let _ = fs::remove_file(&reclaim_path);
                watch.reclaim_since = None;
            }
            Ok(false)
        }
        Err(e) => Err(CoreError::Storage(format!(
            "reclaim stale lease in {}: {e}",
            meta_dir.display()
        ))),
    }
}

fn spawn_lease_heartbeat(
    lease_path: PathBuf,
    mut lease: WriteLease,
    ttl: Duration,
    renew_interval: Duration,
    stop: Arc<(Mutex<bool>, Condvar)>,
    lost: Arc<AtomicBool>,
) -> Result<JoinHandle<()>, CoreError> {
    thread::Builder::new()
        .name("warptile-lock-lease".to_owned())
        .spawn(move || {
            let mut last_renewed = Instant::now();
            let retry = Duration::from_secs(1)
                .min(renew_interval)
                .max(Duration::from_millis(20));
            let mut wait_for = renew_interval;
            let (lock, cvar) = &*stop;
            let mut guard = lock.lock().unwrap_or_else(PoisonError::into_inner);
            while !*guard {
                let (next, _) = cvar
                    .wait_timeout(guard, wait_for)
                    .unwrap_or_else(PoisonError::into_inner);
                guard = next;
                if *guard {
                    break;
                }
                let renewed = match fs::read(&lease_path) {
                    Ok(bytes) => match serde_json::from_slice::<WriteLease>(&bytes) {
                        Ok(cur) if cur.token != lease.token => {
                            lost.store(true, Ordering::Release);
                            break;
                        }
                        Ok(_) => {
                            lease.renewal = lease.renewal.saturating_add(1);
                            serde_json::to_vec(&lease).is_ok_and(|enc| {
                                atomic_write_with_prefix(
                                    &lease_path,
                                    &enc,
                                    Some(WRITE_LEASE_RENEW_PREFIX),
                                    false,
                                )
                                .is_ok()
                            })
                        }
                        Err(_) => false,
                    },
                    Err(e) if e.kind() == ErrorKind::NotFound => {
                        lost.store(true, Ordering::Release);
                        break;
                    }
                    Err(_) => false,
                };
                if renewed {
                    last_renewed = Instant::now();
                    wait_for = renew_interval;
                } else if last_renewed.elapsed() >= ttl {
                    lost.store(true, Ordering::Release);
                    break;
                } else {
                    wait_for = retry;
                }
            }
        })
        .map_err(|e| CoreError::Storage(format!("spawn write lease heartbeat: {e}")))
}

fn try_acquire_lease(
    meta_dir: &Path,
    ttl: Duration,
    renew_interval: Duration,
    flock_held: bool,
    watch: &mut LeaseWatch,
) -> Result<Option<LeaseGuard>, CoreError> {
    let lease_path = meta_dir.join(WRITE_LEASE_FILE);
    for _ in 0..2 {
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&lease_path)
        {
            Ok(mut file) => {
                #[cfg(unix)]
                let _ = file.set_permissions(std::os::unix::fs::PermissionsExt::from_mode(0o644));
                let (host, pid) = (machine_hostname(), std::process::id());
                let token = fresh_token(&host, pid);
                let lease = WriteLease {
                    host,
                    pid,
                    token: token.clone(),
                    renewal: 0,
                };
                let bytes = serde_json::to_vec(&lease)
                    .map_err(|e| CoreError::Codec(format!("encode write lease: {e}")))?;
                if let Err(e) = file.write_all(&bytes).and_then(|()| file.sync_all()) {
                    let _ = fs::remove_file(&lease_path);
                    return Err(CoreError::Storage(format!(
                        "write {}: {e}",
                        lease_path.display()
                    )));
                }
                drop(file);
                let (stop, lost) = (
                    Arc::new((Mutex::new(false), Condvar::new())),
                    Arc::new(AtomicBool::new(false)),
                );
                let heartbeat = spawn_lease_heartbeat(
                    lease_path.clone(),
                    lease,
                    ttl,
                    renew_interval,
                    Arc::clone(&stop),
                    Arc::clone(&lost),
                )
                .inspect_err(|_| {
                    lost.store(true, Ordering::Release);
                    let _ = fs::remove_file(&lease_path);
                })?;
                watch.reset();
                return Ok(Some(LeaseGuard {
                    path: lease_path,
                    token,
                    stop,
                    lost,
                    heartbeat: Some(heartbeat),
                }));
            }
            Err(e) if e.kind() == ErrorKind::AlreadyExists => {
                let bytes = match fs::read(&lease_path) {
                    Ok(bytes) => bytes,
                    Err(err) if err.kind() == ErrorKind::NotFound => {
                        watch.reset();
                        continue;
                    }
                    Err(err) => {
                        return Err(CoreError::Storage(format!(
                            "read {}: {err}",
                            lease_path.display()
                        )));
                    }
                };
                let dead_local = flock_held && is_dead_local_lease(&bytes);
                let threshold = if serde_json::from_slice::<WriteLease>(&bytes).is_ok() {
                    ttl
                } else {
                    ttl.min(INIT_GRACE)
                };
                if !(dead_local || watch.observe(&bytes) >= threshold)
                    || !try_reclaim_stale_lease(meta_dir, &lease_path, &bytes, watch)?
                {
                    return Ok(None);
                }
            }
            Err(e) => {
                return Err(CoreError::Storage(format!(
                    "create {}: {e}",
                    lease_path.display()
                )));
            }
        }
    }
    Ok(None)
}

/// Acquires an exclusive write lock on `<store>/warptile_meta/`, polling up to `wait` when another
/// local or cluster writer holds the lock.
///
/// # Errors
/// Returns [`CoreError::Storage`] on lock errors, unsupported `flock` (unless
/// `WARPTILE_ALLOW_LEASE_LOCK=1`), or if `wait` elapses while contended.
pub fn acquire_write_lock(store_dir: &Path, wait: Duration) -> Result<StoreWriteLock, CoreError> {
    acquire_write_lock_with_ttl(
        store_dir,
        wait,
        DEFAULT_LEASE_TTL,
        DEFAULT_LEASE_RENEW,
        allow_lease_only_lock(),
    )
}

fn acquire_write_lock_with_ttl(
    store_dir: &Path,
    wait: Duration,
    ttl: Duration,
    renew_interval: Duration,
    allow_lease_only: bool,
) -> Result<StoreWriteLock, CoreError> {
    let started = Instant::now();
    let mut watch = LeaseWatch::default();
    let mut warned = false;
    let mut sleep_ms = 50_u64;
    loop {
        if let Some(lock) = try_acquire_write_lock_watched(
            store_dir,
            ttl,
            renew_interval,
            allow_lease_only,
            &mut watch,
        )? {
            return Ok(lock);
        }
        let elapsed = started.elapsed();
        if elapsed >= wait {
            return Err(CoreError::Storage(format!(
                "timed out after {}s waiting for exclusive write lock in {} (adjust \
                 --wait-for-writer if another writer is running)",
                wait.as_secs(),
                store_dir.display()
            )));
        }
        if !warned {
            warn!(
                "another process is changing this store in {}; waiting up to {}s for it",
                store_dir.display(),
                wait.as_secs()
            );
            warned = true;
        }
        let remaining = wait.saturating_sub(elapsed);
        thread::sleep(Duration::from_millis(sleep_ms).min(remaining));
        sleep_ms = sleep_ms.saturating_mul(2).min(250);
    }
}

/// Non-blocking attempt to acquire the exclusive write lock in `<store>/warptile_meta/`, returning
/// `Ok(None)` if another writer currently holds the lock or cluster lease.
#[cfg(test)]
pub(crate) fn try_acquire_write_lock(
    store_dir: &Path,
) -> Result<Option<StoreWriteLock>, CoreError> {
    try_acquire_write_lock_watched(
        store_dir,
        DEFAULT_LEASE_TTL,
        DEFAULT_LEASE_RENEW,
        allow_lease_only_lock(),
        &mut LeaseWatch::default(),
    )
}

#[derive(Debug)]
enum FlockOutcome {
    Held(File),
    LeaseOnly,
    Contended,
}

fn handle_flock_result(
    store_dir: &Path,
    file: File,
    lock_res: Result<(), TryLockError>,
    allow_lease_only: bool,
) -> Result<FlockOutcome, CoreError> {
    match lock_res {
        Ok(()) => Ok(FlockOutcome::Held(file)),
        Err(TryLockError::WouldBlock) => Ok(FlockOutcome::Contended),
        Err(TryLockError::Error(e)) if e.kind() == ErrorKind::Unsupported => {
            if !allow_lease_only {
                return Err(CoreError::Storage(format!(
                    "refusing to write to {}: cross-node advisory file locking (flock) is \
                     unsupported on this filesystem ({e}). Mount with flock enabled (e.g. Lustre \
                     `-o flock`), move the store to a filesystem supporting flock, or set \
                     {ALLOW_LEASE_LOCK_VAR}=1 to opt in to lease-file locking",
                    store_dir.display()
                )));
            }
            Ok(FlockOutcome::LeaseOnly)
        }
        Err(TryLockError::Error(e)) => Err(CoreError::Storage(format!(
            "try_lock write lock in {}: {e}",
            store_dir.display()
        ))),
    }
}

fn try_acquire_write_lock_watched(
    store_dir: &Path,
    ttl: Duration,
    renew_interval: Duration,
    allow_lease_only: bool,
    watch: &mut LeaseWatch,
) -> Result<Option<StoreWriteLock>, CoreError> {
    crate::store_lock_cluster::validate_cluster_fs_locking(store_dir, allow_lease_only)?;
    let meta_dir = store_dir.join(META_DIR);
    fs::create_dir_all(&meta_dir)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", meta_dir.display())))?;
    let file = open_write_lock_file(&meta_dir)?;
    let lock_res = file.try_lock();
    let flock = match handle_flock_result(store_dir, file, lock_res, allow_lease_only)? {
        FlockOutcome::Held(f) => Some(f),
        FlockOutcome::LeaseOnly => None,
        FlockOutcome::Contended => return Ok(None),
    };
    let flock_held = flock.is_some();
    let Some(lease) = try_acquire_lease(&meta_dir, ttl, renew_interval, flock_held, watch)? else {
        return Ok(None);
    };
    Ok(Some(StoreWriteLock {
        lease,
        _flock: flock,
    }))
}

/// Probes whether a writer currently holds the store write lock without failing on read-only mounts
/// or filesystems where `flock` returns `ENOSYS`.
#[must_use]
pub fn probe_write_lock(store_dir: &Path) -> LockProbe {
    let meta_dir = store_dir.join(META_DIR);
    let lease_path = meta_dir.join(WRITE_LEASE_FILE);
    let fallback = || {
        if lease_path.exists() {
            LockProbe::Active
        } else {
            LockProbe::CannotProbe
        }
    };
    let Ok(file) = open_write_lock_file(&meta_dir) else {
        return fallback();
    };
    match file.try_lock() {
        Ok(()) => match fs::read(&lease_path) {
            Ok(bytes) if !is_dead_local_lease(&bytes) => LockProbe::Active,
            _ => LockProbe::Free,
        },
        Err(TryLockError::WouldBlock) => LockProbe::Active,
        Err(TryLockError::Error(_)) => fallback(),
    }
}

fn open_write_lock_file(meta_dir: &Path) -> Result<File, CoreError> {
    let path = meta_dir.join(WRITE_LOCK_FILE);
    OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .open(&path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))
}

/// Writes `bytes` atomically via temp file + `sync_all` + `persist` + parent-directory `fsync`.
/// Preserves existing permissions on `target_path`, or sets `0644` (`0600` for `keyring.wkey`).
///
/// # Errors
/// Returns [`CoreError::Storage`] on temp file creation, write, `fsync`, or `persist` failure.
pub fn atomic_write_bytes(target_path: &Path, bytes: &[u8]) -> Result<(), CoreError> {
    atomic_write_with_prefix(target_path, bytes, None, true)
}

fn atomic_write_with_prefix(
    target_path: &Path,
    bytes: &[u8],
    prefix: Option<&str>,
    with_crash_points: bool,
) -> Result<(), CoreError> {
    let parent = target_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", parent.display())))?;
    let existing_perms = fs::metadata(target_path).ok().map(|m| m.permissions());
    if with_crash_points {
        crash_point();
    }
    let mut builder = Builder::new();
    if let Some(prefix) = prefix {
        builder.prefix(prefix);
    }
    let mut tmp = builder.tempfile_in(parent).map_err(|e| {
        CoreError::Storage(format!("create temp file in {}: {e}", parent.display()))
    })?;
    if let Some(perms) = existing_perms {
        let _ = tmp.as_file().set_permissions(perms);
    } else {
        #[cfg(unix)]
        {
            let mode = if target_path.file_name().and_then(|n| n.to_str()) == Some(KEYRING_FILE) {
                0o600
            } else {
                0o644
            };
            let _ = tmp
                .as_file()
                .set_permissions(std::os::unix::fs::PermissionsExt::from_mode(mode));
        }
    }
    tmp.write_all(bytes)
        .and_then(|()| tmp.as_file().sync_all())
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", target_path.display())))?;
    if with_crash_points {
        crash_point();
    }
    tmp.persist(target_path).map_err(|e| {
        CoreError::Storage(format!("persist {}: {}", target_path.display(), e.error))
    })?;
    sync_dir(parent)
}

/// Flushes directory metadata to durable storage on Unix platforms.
///
/// # Errors
/// Returns [`CoreError::Storage`] if opening or `fsync`ing `dir` fails.
#[cfg(unix)]
pub fn sync_dir(dir: &Path) -> Result<(), CoreError> {
    File::open(dir)
        .and_then(|handle| handle.sync_all())
        .map_err(|e| CoreError::Storage(format!("fsync dir {}: {e}", dir.display())))
}

/// No-op directory `fsync` fallback on non-Unix platforms.
#[cfg(not(unix))]
pub fn sync_dir(_dir: &Path) -> Result<(), CoreError> {
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "store_lock_tests.rs"]
mod tests;
