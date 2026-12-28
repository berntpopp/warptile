//! Unit tests for cluster write locking, lease reclamation, and atomic metadata writes.

use std::fs::{File, TryLockError};
use std::io::ErrorKind;
use std::sync::{Arc, Barrier};
use std::thread;
use std::time::Duration;

use super::{
    FlockOutcome, KEYRING_FILE, LeaseWatch, LockProbe, META_DIR, StoreAccessArgs, WRITE_LEASE_FILE,
    WriteLease, acquire_write_lock, acquire_write_lock_with_ttl, atomic_write_bytes,
    handle_flock_result, machine_hostname, open_keyring_for_write, probe_write_lock, read_lease,
    try_acquire_lease, try_acquire_write_lock,
};

#[test]
fn remote_encryption_needs_a_permanent_key_location() {
    let tmp = tempfile::tempdir().unwrap();
    let mut access = StoreAccessArgs {
        store: "gs://bucket/keyring-test".to_owned(),
        local_state_dir: None,
        keyring: None,
        plaintext: false,
        wait_for_writer: 0,
        shared: std::sync::Arc::default(),
    };
    let err = open_keyring_for_write(&access).unwrap_err().to_string();
    assert!(err.contains("--keyring") && err.contains("--local-state-dir"));
    assert!(!access.local_state_root().unwrap().exists());

    access.keyring = Some(tmp.path().join("k.wkey"));
    assert!(open_keyring_for_write(&access).unwrap().is_some());
    access.keyring = None;
    access.local_state_dir = Some(tmp.path().to_owned());
    assert!(open_keyring_for_write(&access).unwrap().is_some());
    access.local_state_dir = None;
    access.plaintext = true;
    assert!(open_keyring_for_write(&access).unwrap().is_none());
}

#[test]
fn exclusive_write_lock_blocks_concurrent_try_lock_and_times_out() {
    let tmp = tempfile::tempdir().unwrap();
    let guard = acquire_write_lock(tmp.path(), Duration::from_secs(1)).unwrap();
    assert_eq!(probe_write_lock(tmp.path()), LockProbe::Active);
    assert!(try_acquire_write_lock(tmp.path()).unwrap().is_none());
    let err = acquire_write_lock(tmp.path(), Duration::from_millis(80))
        .unwrap_err()
        .to_string();
    assert!(err.contains("timed out"), "{err}");
    drop(guard);
    assert_eq!(probe_write_lock(tmp.path()), LockProbe::Free);
    let second = try_acquire_write_lock(tmp.path()).unwrap();
    assert!(second.is_some());
}

#[test]
fn stale_lease_uses_local_ttl_watch_and_flock_gated_pid_shortcut() {
    let tmp = tempfile::tempdir().unwrap();
    let meta = tmp.path().join(META_DIR);
    std::fs::create_dir_all(&meta).unwrap();
    let lease_path = meta.join(WRITE_LEASE_FILE);

    // Unchanged remote lease is NOT reclaimed immediately, then IS reclaimed after local TTL.
    let remote = WriteLease {
        host: "remote-node-99".to_owned(),
        pid: 42,
        token: "stale-remote".to_owned(),
        renewal: 0,
    };
    std::fs::write(&lease_path, serde_json::to_vec(&remote).unwrap()).unwrap();
    assert_eq!(probe_write_lock(tmp.path()), LockProbe::Active);
    let mut watch = LeaseWatch::default();
    assert!(
        try_acquire_lease(
            &meta,
            Duration::from_millis(120),
            Duration::from_secs(10),
            true,
            &mut watch,
        )
        .unwrap()
        .is_none()
    );
    let acquired = acquire_write_lock_with_ttl(
        tmp.path(),
        Duration::from_secs(1),
        Duration::from_millis(120),
        Duration::from_secs(10),
        false,
    )
    .unwrap();
    assert!(!acquired.is_lost());
    drop(acquired);
    assert!(!lease_path.exists());

    // Dead same-host PID is ONLY fast-reclaimed when flock IS held.
    #[cfg(target_os = "linux")]
    {
        let dead_local = WriteLease {
            host: machine_hostname(),
            pid: u32::MAX,
            token: "dead-local".to_owned(),
            renewal: 0,
        };
        std::fs::write(&lease_path, serde_json::to_vec(&dead_local).unwrap()).unwrap();
        let mut no_flock_watch = LeaseWatch::default();
        assert!(
            try_acquire_lease(
                &meta,
                Duration::from_secs(30),
                Duration::from_secs(10),
                false,
                &mut no_flock_watch,
            )
            .unwrap()
            .is_none(),
            "without flock, /proc/<pid> fast-reclaim must not run"
        );
        let mut flock_watch = LeaseWatch::default();
        let reclaimed = try_acquire_lease(
            &meta,
            Duration::from_secs(30),
            Duration::from_secs(10),
            true,
            &mut flock_watch,
        )
        .unwrap();
        assert!(reclaimed.is_some());
    }
}

#[test]
fn heartbeat_renews_lease_and_marks_lost_when_taken_over() {
    let tmp = tempfile::tempdir().unwrap();
    let lock = acquire_write_lock_with_ttl(
        tmp.path(),
        Duration::from_secs(2),
        Duration::from_secs(2),
        Duration::from_millis(120),
        false,
    )
    .unwrap();
    let lease_path = tmp.path().join(META_DIR).join(WRITE_LEASE_FILE);
    let started = std::time::Instant::now();
    while started.elapsed() < Duration::from_secs(6) {
        if read_lease(&lease_path).is_some_and(|l| l.renewal >= 1) {
            break;
        }
        thread::sleep(Duration::from_millis(15));
    }
    let renewed = read_lease(&lease_path).unwrap();
    assert!(renewed.renewal >= 1, "expected heartbeat renewal");
    assert!(!lock.is_lost());
    assert!(lock.check_held().is_ok());

    // Overwrite lease right after renewal (while heartbeat sleeps); next tick must mark lost.
    let other = WriteLease {
        host: "other-node".to_owned(),
        pid: 99,
        token: "other-token".to_owned(),
        renewal: 0,
    };
    let encoded = serde_json::to_vec(&other).unwrap();
    atomic_write_bytes(&lease_path, &encoded).unwrap();
    let deadline = std::time::Instant::now() + Duration::from_secs(6);
    while std::time::Instant::now() < deadline && !lock.is_lost() {
        if read_lease(&lease_path).is_none_or(|l| l.token != "other-token") {
            atomic_write_bytes(&lease_path, &encoded).unwrap();
        }
        thread::sleep(Duration::from_millis(20));
    }
    assert!(lock.is_lost());
    assert!(lock.check_held().is_err());
    drop(lock);
    assert_eq!(read_lease(&lease_path).unwrap().token, "other-token");
}

#[test]
fn unsupported_flock_refuses_writes_unless_lease_lock_is_opted_in() {
    let tmp = tempfile::tempdir().unwrap();
    let f1 = File::create(tmp.path().join("a")).unwrap();
    let enosys = TryLockError::Error(std::io::Error::from(ErrorKind::Unsupported));
    let err = handle_flock_result(tmp.path(), f1, Err(enosys), false)
        .unwrap_err()
        .to_string();
    assert!(err.contains("WARPTILE_ALLOW_LEASE_LOCK=1"), "{err}");

    let f2 = File::create(tmp.path().join("b")).unwrap();
    let enosys = TryLockError::Error(std::io::Error::from(ErrorKind::Unsupported));
    assert!(matches!(
        handle_flock_result(tmp.path(), f2, Err(enosys), true).unwrap(),
        FlockOutcome::LeaseOnly
    ));
}

#[test]
fn concurrent_lease_contention_allows_only_one_winner() {
    let tmp = tempfile::tempdir().unwrap();
    let meta = tmp.path().join(META_DIR);
    std::fs::create_dir_all(&meta).unwrap();
    let threads = 8;
    let barrier = Arc::new(Barrier::new(threads));
    let mut handles = Vec::new();
    for _ in 0..threads {
        let meta = meta.clone();
        let barrier = Arc::clone(&barrier);
        handles.push(thread::spawn(move || {
            barrier.wait();
            let mut watch = LeaseWatch::default();
            let guard = try_acquire_lease(
                &meta,
                Duration::from_secs(30),
                Duration::from_secs(10),
                true,
                &mut watch,
            )
            .unwrap();
            let won = guard.is_some();
            if won {
                thread::sleep(Duration::from_millis(40));
            }
            won
        }));
    }
    let winners: usize = handles
        .into_iter()
        .map(|h| h.join().unwrap())
        .filter(|&won| won)
        .count();
    assert_eq!(winners, 1);
}

#[test]
fn atomic_write_bytes_replaces_target_and_sets_permissions() {
    let tmp = tempfile::tempdir().unwrap();
    let target = tmp.path().join("nested").join("meta.json");
    atomic_write_bytes(&target, b"{\"v\":1}").unwrap();
    assert_eq!(std::fs::read(&target).unwrap(), b"{\"v\":1}");
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        assert_eq!(
            std::fs::metadata(&target).unwrap().permissions().mode() & 0o777,
            0o644
        );
        std::fs::set_permissions(&target, std::fs::Permissions::from_mode(0o640)).unwrap();
    }
    atomic_write_bytes(&target, b"{\"v\":2}").unwrap();
    assert_eq!(std::fs::read(&target).unwrap(), b"{\"v\":2}");
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        assert_eq!(
            std::fs::metadata(&target).unwrap().permissions().mode() & 0o777,
            0o640
        );
        let keyring = tmp.path().join(KEYRING_FILE);
        atomic_write_bytes(&keyring, b"secret").unwrap();
        assert_eq!(
            std::fs::metadata(&keyring).unwrap().permissions().mode() & 0o777,
            0o600
        );
    }
}
