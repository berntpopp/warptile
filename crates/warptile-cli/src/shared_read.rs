//! Bringing the files of this machine up to date with those in the bucket of a remote store.

use std::collections::BTreeMap;
use std::fs::{self, File, OpenOptions, TryLockError};
use std::io::ErrorKind;
use std::path::Path;
use std::time::Duration;

use bytes::Bytes;
use tracing::warn;
use warptile_catalog::frame::sha256_hex;
use warptile_catalog::{
    LeaseTimes, MAX_PART_BYTES, SharedObjects, StoreLease, StoreUri, WarptileEngine,
};
use warptile_core::{CoreError, EnvelopeCryptor as _, GlobalSubjectId};

use crate::args::StoreAccessArgs;
use crate::erasure::PendingErasure;
use crate::shared_files::{
    HEAD, Head, Known, Record, StoredFile, are_known, is_expected, is_legacy_skipped_shared,
    is_named_by_content, name_files, names_aad, now_known, shared_files,
};
use crate::shared_state::NAMES_SUBJECT;
use crate::store_lock::{
    META_DIR, atomic_write_bytes, machine_hostname, open_keyring_for_read, sync_dir,
};
use crate::store_meta::{ALLELES_WMETA_FILE, LEGACY_ALLELES_JSON_FILE, StoreMeta};

/// Names of the last holders of the lease on this machine.
const LEASE_FILE: &str = ".lease";
/// Seconds after which others may take the lease of a process that died.
const LEASE_SECONDS_VAR: &str = "WARPTILE_LEASE_SECONDS";
const DEFAULT_LEASE_SECONDS: u64 = 60;

/// Held while the files change: by a command that changes the store, or shortly by a reader.
const FILES_LOCK: &str = ".files.lock";
/// Attempts to read a state that other machines are changing.
const ATTEMPTS: u32 = 20;
const PAUSE: Duration = Duration::from_millis(250);
/// Parts that are in memory at the same time, unless a file has more.
const DOWNLOAD_BATCH: usize = 16;
/// Size of a keyring without keys.
const EMPTY_KEYRING_BYTES: u64 = 20;

fn open_files_lock(meta_root: &Path) -> Result<File, CoreError> {
    let path = meta_root.join(FILES_LOCK);
    let failed = |e| CoreError::Storage(format!("open {}: {e}", path.display()));
    fs::create_dir_all(meta_root).map_err(failed)?;
    let mut options = OpenOptions::new();
    options.read(true).write(true).create(true).truncate(false);
    options.open(&path).map_err(failed)
}

/// Waits until no other process on this machine changes the files.
pub(crate) fn lock_files(meta_root: &Path) -> Result<File, CoreError> {
    let file = open_files_lock(meta_root)?;
    file.lock()
        .map_err(|e| CoreError::Storage(format!("lock {}: {e}", meta_root.display())))?;
    Ok(file)
}

fn lease_times(access: &StoreAccessArgs) -> LeaseTimes {
    let seconds = std::env::var(LEASE_SECONDS_VAR).ok();
    let seconds = seconds.and_then(|s| s.parse().ok()).filter(|s| *s > 0);
    LeaseTimes {
        ttl: Duration::from_secs(seconds.unwrap_or(DEFAULT_LEASE_SECONDS)),
        wait: Duration::from_secs(access.wait_for_writer),
    }
}

/// Takes the bucket lease. Entries from other hosts sharing the directory over NFS/CephFS are
/// preserved untouched so a remote live writer's lease is never stolen.
pub(crate) async fn take_lease(
    access: &StoreAccessArgs,
    meta_root: &Path,
) -> Result<StoreLease, CoreError> {
    let path = meta_root.join(LEASE_FILE);
    let host = machine_hostname();
    let raw = fs::read_to_string(&path).unwrap_or_default();
    let mut ended: Vec<String> = Vec::new();
    let mut others: Vec<String> = Vec::new();
    for line in raw.lines() {
        if let Some((entry_host, entry_owner)) = line.split_once('\t') {
            if entry_host == host {
                ended.push(entry_owner.to_owned());
            } else if others.len() < 16 {
                others.push(line.to_owned());
            }
        }
    }
    let owner = StoreLease::new_owner()?;
    ended.truncate(4);
    let own_entry = format!("{host}\t{owner}");
    let mut known: Vec<String> = Vec::with_capacity(1 + ended.len() + others.len());
    known.push(own_entry.clone());
    known.extend(ended.iter().map(|e| format!("{host}\t{e}")));
    known.extend(others.iter().cloned());
    atomic_write_bytes(&path, known.join("\n").as_bytes())?;
    let uri = StoreUri::parse(&access.store)?;
    let connect = move || SharedObjects::open(&uri);
    let on_wait = || warn!("another machine or process is changing this store; waiting for it");
    let times = lease_times(access);
    let lease = StoreLease::acquire(connect, owner, &ended, times, on_wait).await?;
    let mut settled = vec![own_entry];
    settled.extend(others);
    atomic_write_bytes(&path, settled.join("\n").as_bytes())?;
    Ok(lease)
}

fn try_lock_files(meta_root: &Path) -> Result<Option<File>, CoreError> {
    let file = open_files_lock(meta_root)?;
    match file.try_lock() {
        Ok(()) => Ok(Some(file)),
        Err(TryLockError::WouldBlock) => Ok(None),
        Err(TryLockError::Error(e)) => Err(CoreError::Storage(format!(
            "lock {}: {e}",
            meta_root.display()
        ))),
    }
}

/// SHA-256 of a keyring; `None` without keys. It holds random keys, so that nothing can be found
/// out from this.
pub(crate) fn keyring_digest(path: &Path) -> Result<Option<String>, CoreError> {
    let failed = |e| CoreError::Storage(format!("read {}: {e}", path.display()));
    match fs::metadata(path) {
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
        found => {
            if found.map_err(failed)?.len() <= EMPTY_KEYRING_BYTES {
                return Ok(None);
            }
        }
    }
    let mut bytes = b"warptile keyring\n".to_vec();
    bytes.extend(fs::read(path).map_err(failed)?);
    Ok(Some(sha256_hex(&bytes)))
}

/// Whether the files on this machine name nobody.
pub(crate) fn has_no_names(state_root: &Path) -> Result<bool, CoreError> {
    let mut meta = StoreMeta::load_minimal(state_root)?;
    meta.samples.open()?;
    meta.ensure_headers_loaded()?;
    Ok(meta.samples.len() == 0
        && meta.headers.is_empty()
        && meta.import_log().is_empty()?
        && PendingErasure::load(state_root)?.is_none())
}

/// Makes the shared files on this machine those of `head`. Returns why the files with names are not
/// those of the store, if so. The caller holds the lock on the files.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if another process published newer files in the meantime, and
/// read, write and storage errors.
pub(crate) async fn bring_up_to_date(
    objects: &SharedObjects,
    access: &StoreAccessArgs,
    meta_root: &Path,
    head: &Head,
    record: &mut Record,
) -> Result<Option<String>, CoreError> {
    let before = record.clone();
    record.settle(head);
    if let Some(other) = record.store_id.as_ref().filter(|id| **id != head.store_id) {
        return Err(CoreError::Storage(format!(
            "{} belongs to another store ({other}) than {}; use a new --local-state-dir",
            meta_root.display(),
            access.store
        )));
    }
    // What a command changed and did not publish before it stopped was never of use to anybody.
    let shared_key = if head.files.values().any(|f| f.encrypted) {
        open_keyring_for_read(access)?.filter(|key| key.has_active_kek(NAMES_SUBJECT))
    } else {
        None
    };
    let decode_shared = |name: &str, file: &StoredFile, part: usize, bytes: Bytes| {
        if !file.encrypted {
            return Ok(bytes);
        }
        let Some(key) = &shared_key else {
            return Err(CoreError::Storage(
                "coverage and dosage files of this store are encrypted with a key that this \
                 machine does not have; name the keyring of the store with --keyring"
                    .to_owned(),
            ));
        };
        let aad = names_aad(&head.store_id, name, part);
        key.decrypt_with_aad(NAMES_SUBJECT, &bytes, &aad)
            .map(Bytes::from)
    };
    let known = download(
        objects,
        meta_root,
        (&head.files, &shared_files(meta_root)?, &record.files),
        false,
        decode_shared,
    )
    .await?;
    let missing = bring_names(objects, access, meta_root, head, record).await?;
    record.files = known;
    record.store_id = Some(head.store_id.clone());
    record.publish_id.clone_from(&head.publish_id);
    if *record != before {
        record.save(meta_root)?;
    }
    Ok(missing)
}

type Files<'a> = (
    &'a BTreeMap<String, StoredFile>,
    &'a BTreeMap<String, crate::shared_files::FileId>,
    &'a BTreeMap<String, Known>,
);

/// Downloads those of the files `wanted` that differ from the `local` ones, and removes local ones
/// that are not wanted.
async fn download(
    objects: &SharedObjects,
    meta_root: &Path,
    (wanted, local, known): Files<'_>,
    with_names: bool,
    decode: impl Fn(&str, &StoredFile, usize, Bytes) -> Result<Bytes, CoreError>,
) -> Result<BTreeMap<String, Known>, CoreError> {
    let mut out = BTreeMap::new();
    let mut batch: Vec<(&String, &StoredFile)> = Vec::new();
    let mut parts = 0_usize;
    // Files in directories come first, as the samples do before the file that lists them.
    for (name, file) in wanted.iter().rev() {
        if is_legacy_skipped_shared(name, with_names) {
            continue;
        }
        if !is_expected(name, with_names) {
            return Err(CoreError::Codec(format!(
                "the shared state names the unknown file {name:?}; a newer version of warptile may \
                 know it"
            )));
        }
        if let Some(id) = local.get(name) {
            let path = meta_root.join(name);
            let known = known.get(name).filter(|k| k.id == *id);
            if let Some(known) = known.filter(|_| is_named_by_content(name)) {
                out.insert(name.clone(), known.clone());
                continue;
            }
            let content = match known {
                Some(known) => known.content.clone(),
                // Encrypted files cannot be compared by plaintext content hash.
                None if with_names || file.encrypted => StoredFile::default(),
                None => StoredFile::of(&path)?,
            };
            if content == *file && !with_names {
                out.insert(name.clone(), now_known(&path, content)?);
                continue;
            }
        }
        batch.push((name, file));
        parts = parts.saturating_add(file.parts.len());
        if parts >= DOWNLOAD_BATCH {
            fetch(objects, meta_root, &batch, &decode, &mut out).await?;
            batch.clear();
            parts = 0;
        }
    }
    fetch(objects, meta_root, &batch, &decode, &mut out).await?;
    for name in local.keys().filter(|name| !wanted.contains_key(*name)) {
        let path = meta_root.join(name);
        fs::remove_file(&path)
            .map_err(|e| CoreError::Storage(format!("remove {}: {e}", path.display())))?;
        if let Some(dir) = path.parent() {
            sync_dir(dir)?;
        }
    }
    Ok(out)
}

async fn fetch(
    objects: &SharedObjects,
    meta_root: &Path,
    batch: &[(&String, &StoredFile)],
    decode: &impl Fn(&str, &StoredFile, usize, Bytes) -> Result<Bytes, CoreError>,
    out: &mut BTreeMap<String, Known>,
) -> Result<(), CoreError> {
    let digests: Vec<String> = batch
        .iter()
        .flat_map(|(_, file)| file.parts.iter().cloned())
        .collect();
    let read = objects.read_parts(&digests).await?;
    let mut parts = read
        .ok_or_else(|| CoreError::NotFound("a shared file that was replaced".to_owned()))?
        .into_iter();
    for (name, file) in batch {
        let mut bytes = Vec::new();
        for (nth, part) in parts.by_ref().take(file.parts.len()).enumerate() {
            bytes.extend_from_slice(&decode(name, file, nth, part)?);
        }
        let path = meta_root.join(name);
        atomic_write_bytes(&path, &bytes)?;
        let content = if file.encrypted {
            (*file).clone()
        } else {
            let mut content = StoredFile::default();
            for part in bytes.chunks(MAX_PART_BYTES) {
                let part = Bytes::copy_from_slice(part);
                content.push(sha256_hex(&part), &part);
            }
            content
        };
        out.insert((*name).clone(), now_known(&path, content)?);
    }
    Ok(())
}

/// Checks the files with names, and downloads them if the store shares them. Returns why they are
/// not those of the store, if so.
async fn bring_names(
    objects: &SharedObjects,
    access: &StoreAccessArgs,
    meta_root: &Path,
    head: &Head,
    record: &mut Record,
) -> Result<Option<String>, CoreError> {
    let local = name_files(meta_root)?;
    if record.names_id == head.names.id {
        // An interrupted command leaves files that the next one needs to finish its work.
        if record.changing || are_known(meta_root, &local, &record.names)? {
            return Ok(None);
        }
        if head.names.shared.is_none() {
            return Ok(Some(format!(
                "the files with sample names in {} are not those that belong to it. Copy the whole \
                 directory again from the machine that changed the store last",
                meta_root.display()
            )));
        }
    }
    if let Some(shared) = &head.names.shared {
        let key = if shared.encrypted {
            open_keyring_for_read(access)?.filter(|key| key.has_active_kek(NAMES_SUBJECT))
        } else {
            None
        };
        if shared.encrypted && key.is_none() {
            return Ok(Some(
                "the sample names of this store are encrypted with a key that this machine does \
                 not have; name the keyring of the store with --keyring"
                    .to_owned(),
            ));
        }
        let decode = |name: &str, _file: &StoredFile, part: usize, bytes: Bytes| match &key {
            None => Ok(bytes),
            Some(key) => {
                let aad = names_aad(&head.store_id, name, part);
                key.decrypt_with_aad(NAMES_SUBJECT, &bytes, &aad)
                    .map(Bytes::from)
            }
        };
        let files = (&shared.files, &local, &record.names);
        record.names = download(objects, meta_root, files, true, decode).await?;
        record.names_id.clone_from(&head.names.id);
        record.changing = false;
        return Ok(None);
    }
    if head.names.blank && local.is_empty() {
        record.names.clear();
        record.names_id.clone_from(&head.names.id);
        record.changing = false;
        return Ok(None);
    }
    Ok(Some(format!(
        "{} the sample names, VCF headers and records of input files of this store. They are not \
         in the bucket. Copy the directory {META_DIR} in the --local-state-dir of the machine that \
         changed the store last to {}, while no command runs there, or have them shared once with \
         `warptile init --share-names` on that machine",
        if local.is_empty() {
            "this machine does not have"
        } else {
            "another machine changed"
        },
        meta_root.display()
    )))
}

/// What a command that only reads knows about the shared files.
pub enum Reading {
    /// The store is local, or this command changes it and has the current files.
    Current,
    /// The bucket has no shared files yet.
    Unshared { has_sites: bool },
    /// The files are those of this head.
    Shared {
        objects: SharedObjects,
        head: Box<Head>,
        names_missing: Option<String>,
    },
}

/// Brings the shared files up to date for a command that only reads. Costs one small request if
/// nothing changed.
///
/// # Errors
/// Returns [`CoreError::Storage`] if a command on this machine changes the files for too long, and
/// read, write and storage errors.
pub async fn before_reading(access: &StoreAccessArgs) -> Result<Reading, CoreError> {
    if !access.is_remote()? || access.shared.get().is_some() {
        return Ok(Reading::Current);
    }
    let objects = SharedObjects::open(&StoreUri::parse(&access.store)?)?;
    let meta_root = access.local_state_root()?.join(META_DIR);
    for attempt in 0..ATTEMPTS {
        if attempt > 0 {
            tokio::time::sleep(PAUSE).await;
        }
        let Some(head) = read_head(&objects).await? else {
            let files = [ALLELES_WMETA_FILE, LEGACY_ALLELES_JSON_FILE];
            let has_sites = files.iter().any(|name| meta_root.join(name).exists());
            return Ok(Reading::Unshared { has_sites });
        };
        let record = Record::load(&meta_root)?;
        let is_latest = record.publish_id == head.publish_id && !record.publish_id.is_empty();
        let mut names_missing = None;
        let is_unchanged = is_latest
            && record.names_id == head.names.id
            && !record.changing
            && are_known(&meta_root, &shared_files(&meta_root)?, &record.files)?
            && are_known(&meta_root, &name_files(&meta_root)?, &record.names)?;
        if !is_unchanged {
            let Some(_lock) = try_lock_files(&meta_root)? else {
                if is_latest && record.names_id == head.names.id {
                    // A command on this machine has just published them.
                    return Ok(shared(objects, head, None));
                }
                continue;
            };
            let mut record = Record::load(&meta_root)?;
            let done = bring_up_to_date(&objects, access, &meta_root, &head, &mut record).await;
            match done {
                Ok(missing) => names_missing = missing,
                Err(CoreError::NotFound(_)) => continue,
                Err(e) => return Err(e),
            }
        }
        return Ok(shared(objects, head, names_missing));
    }
    Err(busy())
}

fn shared(objects: SharedObjects, head: Head, names_missing: Option<String>) -> Reading {
    Reading::Shared {
        objects,
        head: Box::new(head),
        names_missing,
    }
}

pub(crate) fn busy() -> CoreError {
    CoreError::Storage(
        "the store is being changed right now; try again when that command has finished".to_owned(),
    )
}

async fn read_head(objects: &SharedObjects) -> Result<Option<Head>, CoreError> {
    let found = objects.read(HEAD).await?;
    found.map(|(bytes, _)| Head::decode(&bytes)).transpose()
}

impl Reading {
    /// Why names cannot be shown, if so.
    pub fn names_missing(&self) -> Option<String> {
        match self {
            Self::Shared { names_missing, .. } => names_missing.clone(),
            Self::Current | Self::Unshared { .. } => None,
        }
    }

    /// Whether the files have everything that `engine`, opened after them, refers to. If not, both
    /// must be read again.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if they never can, or if an erasure was interrupted.
    pub async fn covers(&self, engine: &WarptileEngine) -> Result<bool, CoreError> {
        let snapshot = engine.current_snapshot();
        let (objects, head) = match self {
            Self::Current => return Ok(true),
            Self::Unshared { has_sites } => {
                if snapshot.counts.total_callsets == 0 && !snapshot.wal_open {
                    return Ok(true);
                }
                if !has_sites {
                    return Err(CoreError::Storage(
                        "this machine does not have the list of alleles of this store, which was \
                         written by an older version. Run `warptile compact` with this version on \
                         the machine that wrote the store; then every machine can read it"
                            .to_owned(),
                    ));
                }
                warn!(
                    "only this machine has its list of alleles of this store, which lacks what \
                     other machines wrote. The next command that changes the store checks and shares \
                     it, such as `warptile compact`"
                );
                return Ok(true);
            }
            Self::Shared { objects, head, .. } => (objects, head),
        };
        let is_covered = snapshot.seq.0 <= head.covers_snapshot;
        // While a writer has a log, changes become visible without a new snapshot.
        if !is_covered || snapshot.wal_open {
            let now = read_head(objects).await?;
            if now.as_ref().map(|now| &now.publish_id) != Some(&head.publish_id)
                || now.is_some_and(|now| !is_covered && snapshot.seq.0 <= now.covers_snapshot)
            {
                return Ok(false);
            }
        }
        if !is_covered {
            return Err(CoreError::Storage(
                "an older version of warptile changed this store and did not share its list of \
                 alleles. Run `warptile compact` with this version on the machine that did it"
                    .to_owned(),
            ));
        }
        let shredded = &engine.staged_snapshot().shredded_subjects;
        if let Some(subject) = head.erasing
            && shredded.contains(&GlobalSubjectId(subject))
        {
            return Err(CoreError::Storage(format!(
                "the erasure of subject {subject} has not ended. If no command is running, finish it \
                 with `warptile compact` on the machine that began it"
            )));
        }
        Ok(true)
    }
}
