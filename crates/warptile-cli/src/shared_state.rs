//! Changing a remote store from several machines, see `docs/spec/shared-state-v1.md`.
//!
//! A command that changes a store in a bucket holds its write lease, starts from the shared files of
//! the bucket, and publishes its own before others can see a change that needs them. A local store
//! has one copy of these files and the lock on it, so nothing of this applies to it.

use std::collections::BTreeMap;
use std::fs::File;
use std::future::Future;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};
use std::time::Duration;

use bytes::Bytes;
use tracing::warn;
use warptile_capsule::FileEnvelopeKeyring;
use warptile_catalog::frame::{fresh_object_uid, sha256_hex};
use warptile_catalog::{
    CommitGuard, Guarded, ManifestManager, ObjectVersion, SharedObjects, StoreLease, StoreUri,
};
use warptile_core::{CoreError, EnvelopeCryptor as _, GlobalSubjectId, crash_point};

use crate::args::StoreAccessArgs;
use crate::erasure::PendingErasure;
use crate::shared_check::check_local_files;
use crate::shared_files::{
    HEAD, Head, Known, Record, SharedNames, StoredFile, for_each_part, is_encrypted_shared,
    name_files, names_aad, now_known, shared_files,
};
use crate::shared_read::{bring_up_to_date, has_no_names, keyring_digest, lock_files, take_lease};
use crate::shared_redact::remove_file_names;
use crate::store_lock::{
    META_DIR, StoreWriteLock, acquire_write_lock, open_keyring_for_read, open_keyring_for_write,
};

/// Parts uploaded at the same time.
const UPLOAD_BATCH: usize = 8;
/// Subject whose key encrypts files with names. No input can have it.
pub(crate) const NAMES_SUBJECT: GlobalSubjectId = GlobalSubjectId(u64::MAX);

/// What `init` can change about the files with names.
#[derive(Debug, Clone, Copy, Default)]
pub struct NameOptions {
    pub share: bool,
    pub adopt_local: bool,
}

/// The shared state of a remote store while a command changes the store.
pub struct SharedState {
    pub(crate) objects: SharedObjects,
    state_root: PathBuf,
    meta_root: PathBuf,
    keyring_path: Option<PathBuf>,
    /// Encrypts files with names, if the store shares them encrypted.
    names_key: Mutex<Option<Arc<FileEnvelopeKeyring>>>,
    /// Encrypts per-subject shared files (`coverage/`, `dosages/`), kept separate from `names_key`.
    shared_key: Mutex<Option<Arc<FileEnvelopeKeyring>>>,
    current: tokio::sync::Mutex<Current>,
    lease: Mutex<Option<StoreLease>>,
}

impl std::fmt::Debug for SharedState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SharedState")
            .field("meta_root", &self.meta_root)
            .finish_non_exhaustive()
    }
}

/// The head in the bucket and the local files that belong to it.
struct Current {
    head: Option<(Head, ObjectVersion)>,
    record: Record,
}

/// Runs a command that changes the store of `access`, as its only writer.
///
/// # Errors
/// Returns the errors of `work`, and for a remote store those of the lease and of the shared files.
pub async fn changing<T>(
    access: &StoreAccessArgs,
    work: impl Future<Output = Result<T, CoreError>>,
) -> Result<T, CoreError> {
    changing_names(access, NameOptions::default(), work).await
}

/// Like [`changing`], with `options` for the files with names.
///
/// # Errors
/// Same as [`changing`].
pub async fn changing_names<T>(
    access: &StoreAccessArgs,
    options: NameOptions,
    work: impl Future<Output = Result<T, CoreError>>,
) -> Result<T, CoreError> {
    let is_remote = access.is_remote()?;
    if !is_remote && (options.share || options.adopt_local) {
        return Err(CoreError::Codec(
            "--share-names and --adopt-local-names are for gs:// stores; a local store has its \
             names in its own directory"
                .to_owned(),
        ));
    }
    let lock = acquire_write_lock(
        &access.local_state_root()?,
        Duration::from_secs(access.wait_for_writer),
    )?;
    if !is_remote {
        let result = work.await?;
        lock.check_held()?;
        return Ok(result);
    }
    let change = Change::begin(access, options, lock).await?;
    let result = work.await?;
    change.lock.check_held()?;
    change.state.publish(None).await?;
    change.state.end().await?;
    Ok(result)
}

/// Gives the lease back before the local lock, whatever happens.
struct Change {
    state: Arc<SharedState>,
    _files: File,
    lock: StoreWriteLock,
}

impl Drop for Change {
    fn drop(&mut self) {
        let lease = self.state.lease.lock();
        drop(lease.unwrap_or_else(PoisonError::into_inner).take());
    }
}

impl Change {
    async fn begin(
        access: &StoreAccessArgs,
        options: NameOptions,
        lock: StoreWriteLock,
    ) -> Result<Self, CoreError> {
        let state_root = access.local_state_root()?;
        let meta_root = state_root.join(META_DIR);
        let lease = take_lease(access, &meta_root).await?;
        // Until now, a reader on this machine may have brought the files up to date.
        let files = lock_files(&meta_root)?;
        let objects = SharedObjects::open(&StoreUri::parse(&access.store)?)?;
        let state = Arc::new(SharedState {
            objects,
            state_root,
            meta_root,
            keyring_path: (!access.plaintext)
                .then(|| keyring_path(access))
                .transpose()?,
            names_key: Mutex::new(None),
            shared_key: Mutex::new(None),
            current: tokio::sync::Mutex::new(Current {
                head: None,
                record: Record::default(),
            }),
            lease: Mutex::new(Some(lease)),
        });
        let change = Self {
            state,
            _files: files,
            lock,
        };
        change.state.start(access, options).await?;
        // Fails only if a command had two changes at once.
        access
            .shared
            .set(Arc::clone(&change.state))
            .map_err(|_| CoreError::Storage("the store is being changed already".to_owned()))?;
        Ok(change)
    }
}

fn keyring_path(access: &StoreAccessArgs) -> Result<PathBuf, CoreError> {
    match &access.keyring {
        Some(path) => Ok(path.clone()),
        None => Ok(crate::store_lock::default_keyring_path(
            &access.local_state_root()?,
        )),
    }
}

impl SharedState {
    /// Makes the local files those of the bucket, or the other way round if it has none.
    async fn start(&self, access: &StoreAccessArgs, options: NameOptions) -> Result<(), CoreError> {
        let mut current = self.current.lock().await;
        let found = self.objects.read(HEAD).await?;
        let head =
            found.map(|(bytes, version)| Ok::<_, CoreError>((Head::decode(&bytes)?, version)));
        let head = head.transpose()?;
        let (_store, kv) = StoreUri::parse(&access.store)?.build_existing()?;
        let snapshot = ManifestManager::new(kv, "").latest_seq().await?;
        let mut record = Record::load(&self.meta_root)?;
        let covered = head.as_ref().map(|(h, _)| h.covers_snapshot);
        // Written by a release that keeps all files on one machine.
        let is_uncovered = snapshot.is_some_and(|s| covered.is_none_or(|c| s.0 > c));
        if is_uncovered {
            check_local_files(access).await?;
            if let Some((head, _)) = &head {
                record.settle(head);
            }
        } else if let Some((head, _)) = &head {
            let missing =
                bring_up_to_date(&self.objects, access, &self.meta_root, head, &mut record).await?;
            let missing = missing.or(self.missing_keys(head, &record)?);
            match missing {
                Some(missing) if !options.adopt_local => return Err(CoreError::Storage(missing)),
                Some(_) => {
                    if let Some(subject) = head.erasing {
                        warn!(
                            "the erasure of subject {subject} was not finished; repeat `warptile \
                             delete --shred-subject {subject}`"
                        );
                    }
                    record.names_id = String::new();
                }
                None => {}
            }
        } else if record.store_id.is_some() {
            return Err(CoreError::Storage(format!(
                "{} belongs to a store that is no longer at {}; use a new --local-state-dir",
                self.state_root.display(),
                access.store
            )));
        }
        let shares = head.as_ref().and_then(|(h, _)| h.names.shared.as_ref());
        if options.share || shares.is_some_and(|names| names.encrypted) {
            let encrypts = shares.map_or(!access.plaintext, |names| names.encrypted);
            let key = if encrypts && shares.is_some() {
                open_keyring_for_read(access)?
            } else if encrypts {
                open_keyring_for_write(access)?
            } else {
                None
            };
            if encrypts && key.is_none() {
                return Err(CoreError::Storage(
                    "this store shares its names encrypted; name its keyring with --keyring"
                        .to_owned(),
                ));
            }
            *self
                .names_key
                .lock()
                .unwrap_or_else(PoisonError::into_inner) = key;
        }
        record.changing = true;
        record.save(&self.meta_root)?;
        let must_publish = head.is_none() || is_uncovered || (options.share && shares.is_none());
        current.head = head;
        current.record = record;
        if must_publish || options.adopt_local {
            let covers = snapshot.map_or(0, |s| s.0);
            self.publish_locked(&mut current, Some(covers), options.share)
                .await?;
        }
        Ok(())
    }

    /// Why this machine lacks keys of the store, if it does.
    fn missing_keys(&self, head: &Head, record: &Record) -> Result<Option<String>, CoreError> {
        let (Some(expected), Some(path)) = (&head.keyring, &self.keyring_path) else {
            return Ok(None);
        };
        // A command that was interrupted may have added keys.
        let is_own = record.changing && record.keyring.as_ref() == Some(expected);
        if is_own || keyring_digest(path)?.as_ref() == Some(expected) {
            return Ok(None);
        }
        Ok(Some(format!(
            "the keyring {} is not the latest one of this store. Copy that of the machine that \
             changed the store last, while no command runs there; it is never sent to the bucket",
            path.display()
        )))
    }

    /// Publishes local files that changed. With the number of a `snapshot`, the head is written in
    /// any case, which fails if another process wrote it since this one read it.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if another process changed the store, and read, write and
    /// storage errors.
    pub async fn publish(&self, snapshot: Option<u64>) -> Result<(), CoreError> {
        let mut current = self.current.lock().await;
        self.publish_locked(&mut current, snapshot, false).await
    }

    async fn publish_locked(
        &self,
        current: &mut Current,
        snapshot: Option<u64>,
        share_names: bool,
    ) -> Result<(), CoreError> {
        self.check_lease()?;
        let old = current.head.as_ref().map(|(head, _)| head);
        let mut record = current.record.clone();
        let mut head = match old {
            Some(head) => head.clone(),
            None => Head::first()?,
        };
        if share_names && head.names.shared.is_none() {
            let encrypted = self
                .names_key
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .is_some();
            head.names.shared = Some(SharedNames {
                encrypted,
                files: BTreeMap::new(),
            });
            record.names_id.clear();
        }
        self.add_shared_files(&mut head, &mut record).await?;
        self.add_names(&mut head, &mut record).await?;
        if let Some(path) = &self.keyring_path {
            head.keyring = keyring_digest(path)?.or(head.keyring);
        }
        record.keyring.clone_from(&head.keyring);
        let pending = PendingErasure::load(&self.state_root)?;
        head.erasing = pending.and_then(|p| p.shred).map(|s| s.0);

        let is_changed = old != Some(&head);
        if !is_changed && snapshot.is_none() {
            // Files may have been written again with the same content.
            current.record = record;
            return Ok(());
        }
        head.revision = head.revision.saturating_add(1);
        head.covers_snapshot = head.covers_snapshot.max(snapshot.unwrap_or(0));
        env!("CARGO_PKG_VERSION").clone_into(&mut head.warptile);
        if is_changed {
            head.publish_id = fresh_object_uid()?;
            record.publish_id.clone_from(&head.publish_id);
            record.store_id = Some(head.store_id.clone());
            record.planned = None;
            // If the reply to the write is lost with this process, the next one can tell from this
            // whether it was made.
            current.record.planned = Some(Box::new(record.clone()));
            current.record.save(&self.meta_root)?;
        }
        let bytes = head.encode()?;
        let version = current.head.as_ref().map(|(_, version)| version);
        let version = self.objects.swap(HEAD, version, bytes).await?;
        let version = version.ok_or_else(taken_over)?;
        if is_changed {
            crash_point();
            record.save(&self.meta_root)?;
        }
        let outdated: Vec<String> = old.map_or_else(Vec::new, |old| {
            let needed = head.parts();
            let old = old.parts().into_iter();
            old.filter(|part| !needed.contains(part)).cloned().collect()
        });
        current.record = record;
        current.head = Some((head, version));
        // Whoever still reads the head before finds them missing and starts again.
        self.objects.remove_parts(outdated).await?;
        Ok(())
    }

    fn check_lease(&self) -> Result<(), CoreError> {
        let lease = self.lease.lock().unwrap_or_else(PoisonError::into_inner);
        if lease.as_ref().is_some_and(StoreLease::is_lost) {
            return Err(taken_over());
        }
        Ok(())
    }

    fn shared_encryption_key(&self) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
        let mut slot = self
            .shared_key
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        if let Some(key) = slot.as_ref() {
            return Ok(Some(Arc::clone(key)));
        }
        let Some(path) = self.keyring_path.as_ref().filter(|p| p.exists()) else {
            return Ok(None);
        };
        let key = Arc::new(FileEnvelopeKeyring::open(path)?);
        *slot = Some(Arc::clone(&key));
        Ok(Some(key))
    }

    async fn add_shared_files(
        &self,
        head: &mut Head,
        record: &mut Record,
    ) -> Result<(), CoreError> {
        let local = shared_files(&self.meta_root)?;
        for (name, id) in &local {
            let published = head.files.get(name);
            let is_published = |known: &Known| known.id == *id && published == Some(&known.content);
            if record.files.get(name).is_some_and(is_published) {
                continue;
            }
            remove_file_names(&self.meta_root, name)?;
            let path = self.meta_root.join(name);
            let key = if is_encrypted_shared(name) {
                self.shared_encryption_key()?
            } else {
                None
            };
            let content = if let Some(key) = key {
                let encode = |part: usize, bytes: Bytes| {
                    let aad = names_aad(&head.store_id, name, part);
                    let sealed = key.encrypt_with_aad(NAMES_SUBJECT, &bytes, &aad)?;
                    Ok(Bytes::from(sealed))
                };
                let mut file = self.upload(&path, &StoredFile::default(), encode).await?;
                file.encrypted = true;
                file
            } else {
                let stored = head.files.get(name).cloned().unwrap_or_default();
                self.upload(&path, &stored, |_, part| Ok(part)).await?
            };
            record
                .files
                .insert(name.clone(), now_known(&path, content.clone())?);
            head.files.insert(name.clone(), content);
        }
        head.files.retain(|name, _| local.contains_key(name));
        record.files.retain(|name, _| local.contains_key(name));
        Ok(())
    }

    /// Uploads the parts of the file at `path`, each as `encode` makes it, that `stored` does not
    /// have.
    async fn upload(
        &self,
        path: &Path,
        stored: &StoredFile,
        encode: impl Fn(usize, Bytes) -> Result<Bytes, CoreError>,
    ) -> Result<StoredFile, CoreError> {
        let mut content = StoredFile::default();
        let mut parts = Vec::new();
        for_each_part(path, |part| {
            let part = encode(content.parts.len(), part)?;
            let digest = sha256_hex(&part);
            content.push(digest.clone(), &part);
            if !stored.parts.contains(&digest) {
                parts.push((digest, part));
            }
            Ok(())
        })?;
        while !parts.is_empty() {
            let rest = parts.split_off(parts.len().min(UPLOAD_BATCH));
            self.objects.put_parts(parts).await?;
            parts = rest;
        }
        Ok(content)
    }

    /// Notices changes of the files with names, and uploads them if the store shares them.
    async fn add_names(&self, head: &mut Head, record: &mut Record) -> Result<(), CoreError> {
        let local = name_files(&self.meta_root)?;
        let mut known = BTreeMap::new();
        for (name, id) in &local {
            let before = record.names.get(name).filter(|known| known.id == *id);
            let now = if let Some(before) = before {
                before.clone()
            } else {
                let path = self.meta_root.join(name);
                now_known(&path, StoredFile::of(&path)?)?
            };
            known.insert(name.clone(), now);
        }
        let contents = |files: &BTreeMap<String, Known>| {
            let files = files.iter().map(|(n, k)| (n.clone(), k.content.clone()));
            files.collect::<Vec<_>>()
        };
        let is_unchanged = !head.names.id.is_empty()
            && record.names_id == head.names.id
            && contents(&known) == contents(&record.names);
        let before = std::mem::replace(&mut record.names, known);
        if is_unchanged {
            return Ok(());
        }
        let id = fresh_object_uid()?;
        if let Some(stored) = head.names.shared.take() {
            let key = if stored.encrypted {
                let key = self
                    .names_key
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .clone();
                Some(key.ok_or_else(|| {
                    CoreError::Storage(
                        "this store shares its names encrypted; name its keyring with --keyring"
                            .to_owned(),
                    )
                })?)
            } else {
                None
            };
            let mut shared = SharedNames {
                encrypted: stored.encrypted,
                files: BTreeMap::new(),
            };
            for (name, now) in &record.names {
                let is_stored = record.names_id == head.names.id && !record.names_id.is_empty();
                if is_stored
                    && before.get(name).is_some_and(|b| b.content == now.content)
                    && let Some(file) = stored.files.get(name)
                {
                    shared.files.insert(name.clone(), file.clone());
                    continue;
                }
                let encode = |part: usize, bytes: Bytes| match &key {
                    None => Ok(bytes),
                    Some(key) => {
                        let aad = names_aad(&head.store_id, name, part);
                        let sealed = key.encrypt_with_aad(NAMES_SUBJECT, &bytes, &aad)?;
                        Ok(Bytes::from(sealed))
                    }
                };
                let path = self.meta_root.join(name);
                let file = self.upload(&path, &StoredFile::default(), encode).await?;
                shared.files.insert(name.clone(), file);
            }
            head.names.shared = Some(shared);
        }
        head.names.id.clone_from(&id);
        head.names.blank = has_no_names(&self.state_root)?;
        record.names_id = id;
        Ok(())
    }

    /// Marks the end of a change that did everything it had to do.
    async fn end(&self) -> Result<(), CoreError> {
        let mut current = self.current.lock().await;
        current.record.changing = false;
        current.record.save(&self.meta_root)
    }

    /// Deletes the objects that crashed commands left behind, and returns their number and size.
    ///
    /// # Errors
    /// Returns storage errors.
    pub async fn clean_up(&self, dry_run: bool) -> Result<(u64, u64), CoreError> {
        let mut current = self.current.lock().await;
        if !dry_run {
            // Keeps a process that lost its lease from referring to what is deleted here.
            self.publish_locked(&mut current, Some(0), false).await?;
        }
        let Some((head, _)) = &current.head else {
            return Ok((0, 0));
        };
        let needed = head.parts();
        let mut outdated = self.objects.parts().await?;
        outdated.retain(|digest, _| !needed.contains(digest));
        let bytes = outdated.values().sum();
        let count = u64::try_from(outdated.len()).unwrap_or(u64::MAX);
        if !dry_run {
            self.objects.remove_parts(outdated.into_keys()).await?;
        }
        Ok((count, bytes))
    }
}

fn taken_over() -> CoreError {
    CoreError::Storage(
        "another machine changed this store in the meantime, so this command stopped. What it did \
         until then is stored; check the store and repeat the command"
            .to_owned(),
    )
}

impl CommitGuard for SharedState {
    fn before_commit(&self, seq: u64) -> Guarded<'_> {
        Box::pin(self.publish(Some(seq)))
    }

    fn before_log(&self) -> Guarded<'_> {
        Box::pin(self.publish(None))
    }
}

/// Publishes the local files if the command changes a remote store, and removes what they replace.
/// With `thoroughly`, also what crashed commands left behind.
///
/// # Errors
/// Same as [`SharedState::publish`].
pub async fn publish(access: &StoreAccessArgs, thoroughly: bool) -> Result<(), CoreError> {
    match access.shared.get() {
        Some(state) if thoroughly => state.clean_up(false).await.map(|_| ()),
        Some(state) => state.publish(None).await,
        None => Ok(()),
    }
}

#[cfg(test)]
impl SharedState {
    pub(crate) fn new_for_test(
        objects: SharedObjects,
        state_root: PathBuf,
        keyring_path: Option<PathBuf>,
    ) -> Self {
        let meta_root = state_root.join(META_DIR);
        Self {
            objects,
            state_root,
            meta_root,
            keyring_path,
            names_key: Mutex::new(None),
            shared_key: Mutex::new(None),
            current: tokio::sync::Mutex::new(Current {
                head: None,
                record: Record::default(),
            }),
            lease: Mutex::new(None),
        }
    }

    pub(crate) fn test_shared_encryption_key(
        &self,
    ) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
        self.shared_encryption_key()
    }

    pub(crate) async fn test_add_shared_and_names(
        &self,
        head: &mut Head,
        record: &mut Record,
    ) -> Result<(), CoreError> {
        self.add_shared_files(head, record).await?;
        self.add_names(head, record).await
    }
}
