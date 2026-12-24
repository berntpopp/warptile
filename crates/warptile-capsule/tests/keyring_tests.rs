//! Multi-instance, crash-residue, and permission tests for [`FileEnvelopeKeyring`].
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::path::Path;

use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};

const VICTIM: GlobalSubjectId = GlobalSubjectId(7);
const OTHER: GlobalSubjectId = GlobalSubjectId(8);
const LATER: GlobalSubjectId = GlobalSubjectId(9);

#[test]
fn stale_instance_cannot_undo_shred_or_drop_new_keys() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("k.wkey");
    let a = FileEnvelopeKeyring::open(&path).unwrap();
    a.provision_subject(VICTIM).unwrap();
    let victim_env = a.encrypt(VICTIM, b"secret").unwrap();

    let stale = FileEnvelopeKeyring::open(&path).unwrap();
    a.shred(VICTIM).unwrap();
    a.provision_subject(LATER).unwrap();
    let later_env = a.encrypt(LATER, b"nine").unwrap();

    // The stale instance observes the shred before its own first write.
    assert!(matches!(
        stale.decrypt(VICTIM, &victim_env),
        Err(CoreError::CryptoShredded(VICTIM))
    ));
    assert!(matches!(
        stale.encrypt(VICTIM, b"x"),
        Err(CoreError::CryptoShredded(VICTIM))
    ));
    assert!(matches!(
        stale.import_kek(VICTIM, [1; 32]),
        Err(CoreError::CryptoShredded(VICTIM))
    ));
    stale.provision_subject(OTHER).unwrap();

    let reopened = FileEnvelopeKeyring::open(&path).unwrap();
    assert!(reopened.is_shredded(VICTIM));
    assert!(reopened.has_active_kek(OTHER));
    assert_eq!(reopened.decrypt(LATER, &later_env).unwrap(), b"nine");
    // The original instance also sees the key written by the other one.
    assert!(a.has_active_kek(OTHER));
}

#[test]
fn shred_from_stale_instance_wins_over_keys_it_never_loaded() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("k.wkey");
    let a = FileEnvelopeKeyring::open(&path).unwrap();
    let stale = FileEnvelopeKeyring::open(&path).unwrap();
    a.provision_subjects_batch(&[VICTIM, OTHER]).unwrap();
    stale.shred(VICTIM).unwrap();
    let reopened = FileEnvelopeKeyring::open(&path).unwrap();
    assert!(reopened.is_shredded(VICTIM));
    assert!(reopened.has_active_kek(OTHER));
    assert!(a.is_shredded(VICTIM));
}

#[test]
fn concurrent_instances_keep_every_key_and_tombstone() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("k.wkey");
    std::thread::scope(|scope| {
        for t in 0..4_u64 {
            let path = &path;
            scope.spawn(move || {
                let ring = FileEnvelopeKeyring::open(path).unwrap();
                for i in 0..10_u64 {
                    let subject = GlobalSubjectId(t * 100 + i);
                    ring.provision_subject(subject).unwrap();
                    if i % 2 == 0 {
                        ring.shred(subject).unwrap();
                    }
                }
            });
        }
    });
    let ring = FileEnvelopeKeyring::open(&path).unwrap();
    for t in 0..4_u64 {
        for i in 0..10_u64 {
            let subject = GlobalSubjectId(t * 100 + i);
            assert_eq!(ring.is_shredded(subject), i % 2 == 0, "{subject}");
            assert_eq!(ring.has_active_kek(subject), i % 2 == 1, "{subject}");
        }
    }
}

fn leave_orphan(keyring: &Path, name: &str) -> std::path::PathBuf {
    let orphan = keyring.with_file_name(name);
    std::fs::copy(keyring, &orphan).unwrap();
    orphan
}

#[test]
fn orphan_temp_copies_are_removed_on_open_and_on_shred() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("k");
    let ring = FileEnvelopeKeyring::open(&path).unwrap();
    ring.provision_subject(VICTIM).unwrap();

    let orphan = leave_orphan(&path, ".k.tmp.00000000deadbeef");
    // Files of a neighbouring keyring and unrelated files must survive.
    let neighbour = leave_orphan(&path, ".k.tmp.other.tmp.00000000deadbeef");
    let unrelated = leave_orphan(&path, "k.tmp.00000000deadbeef");
    ring.shred(VICTIM).unwrap();
    assert!(!orphan.exists());
    assert!(neighbour.exists() && unrelated.exists());

    let orphan = leave_orphan(&path, ".k.tmp.0123456789abcdef");
    let _reopened = FileEnvelopeKeyring::open(&path).unwrap();
    assert!(!orphan.exists());
}

#[cfg(unix)]
#[test]
fn keyring_and_lock_files_are_private() {
    use std::os::unix::fs::PermissionsExt as _;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("k");
    let ring = FileEnvelopeKeyring::open(&path).unwrap();
    std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o644)).unwrap();
    ring.provision_subject(VICTIM).unwrap();
    for entry in std::fs::read_dir(dir.path()).unwrap() {
        let entry = entry.unwrap();
        let mode = entry.metadata().unwrap().permissions().mode() & 0o777;
        assert_eq!(mode, 0o600, "{:?}", entry.path());
    }
}

#[test]
fn failed_commit_neither_uses_nor_keeps_the_new_key() {
    let dir = tempfile::tempdir().unwrap();
    let sub = dir.path().join("gone");
    let path = sub.join("k");
    let ring = FileEnvelopeKeyring::open(&path).unwrap();
    ring.provision_subject(OTHER).unwrap();
    std::fs::remove_dir_all(&sub).unwrap();
    assert!(ring.provision_subject(VICTIM).is_err());
    assert!(!ring.has_active_kek(VICTIM));
    assert!(ring.encrypt(VICTIM, b"x").is_err());
    // A shred that cannot be persisted is reported, and this instance still fails closed.
    assert!(ring.shred(OTHER).is_err());
    assert!(ring.is_shredded(OTHER));
}
