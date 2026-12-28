//! [`ObjectStoreCatalogKv`]: atomic catalog KV over any `object_store` backend.
//!
//! Two conditional-write strategies are supported because not every backend implements
//! `PutMode::Update` (notably `LocalFileSystem`):
//!
//! - [`CasStrategy::ConditionalUpdate`]: one object per key at `{root}/kv/{seg_hex_path}`;
//!   creation uses `PutMode::Create`, swaps use single-RTT `PutMode::Update` guarded by a
//!   non-empty `ETag`/version token (never issuing an unguarded `UpdateVersion`).
//! - [`CasStrategy::VersionedCreate`]: an immutable version chain
//!   `{root}/kvv/{seg_hex_path}/v{seq:020}`; both creation and swaps are linearized by
//!   `PutMode::Create` of the next sequence number (`AlreadyExists` signals a lost race).
//!
//! Key paths encode each `/`-separated logical segment independently (`k{hex(segment)}`),
//! preserving `/` directory hierarchy so [`CatalogKvStore::list_prefix`] prunes by prefix directly
//! in the underlying object store rather than scanning the entire catalog namespace.

use std::collections::{BTreeSet, VecDeque};
use std::future::Future;
use std::path::{Path as FsPath, PathBuf};
use std::sync::Arc;

use bytes::Bytes;
use object_store::local::LocalFileSystem;
use object_store::memory::InMemory;
use object_store::path::Path;
use object_store::{
    ObjectMeta, ObjectStore, ObjectStoreExt as _, PutMode, PutPayload, UpdateVersion,
};
use warptile_core::{CoreError, crash_point};

use crate::conditional_put::put_conditional;
use crate::frame::{hex_decode, hex_encode, store_err};
use crate::kv::{CatalogKvStore, KvValue, KvVersion, decode_kv_frame, encode_kv_frame};

/// Conditional-write strategy used by [`ObjectStoreCatalogKv`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CasStrategy {
    /// Single object per key, swapped with `PutMode::Update` (`ETag`/version preconditions).
    ConditionalUpdate,
    /// Immutable per-key version chain linearized by `PutMode::Create`.
    VersionedCreate,
}

/// Catalog KV store backed by `Arc<dyn object_store::ObjectStore>`.
#[derive(Debug, Clone)]
pub struct ObjectStoreCatalogKv {
    store: Arc<dyn ObjectStore>,
    root: String,
    strategy: CasStrategy,
    /// Directory of `store` if it is local.
    local_root: Option<PathBuf>,
}

impl ObjectStoreCatalogKv {
    /// Wraps an existing object store under the `root` key prefix.
    #[must_use]
    pub fn new(store: Arc<dyn ObjectStore>, root: &str, strategy: CasStrategy) -> Self {
        Self {
            store,
            root: root.trim_matches('/').to_owned(),
            strategy,
            local_root: None,
        }
    }

    /// Creates a fresh `object_store::memory::InMemory` backend using `PutMode::Update` swaps.
    #[must_use]
    pub fn in_memory() -> Self {
        Self::new(
            Arc::new(InMemory::new()),
            "catalog",
            CasStrategy::ConditionalUpdate,
        )
    }

    /// Opens a `LocalFileSystem` backend rooted at `dir` (created if missing), using the
    /// `PutMode::Create` version-chain strategy.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the directory cannot be created or opened.
    pub fn local(dir: &FsPath) -> Result<Self, CoreError> {
        std::fs::create_dir_all(dir)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", dir.display())))?;
        Self::local_existing(dir)
    }

    /// Opens a `LocalFileSystem` backend rooted at an existing `dir` without creating anything.
    ///
    /// Every write is fsynced (file and parent directories) before it is acknowledged, matching
    /// the durability of remote object stores.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `dir` does not exist.
    pub fn local_existing(dir: &FsPath) -> Result<Self, CoreError> {
        if !dir.is_dir() {
            return Err(CoreError::NotFound(format!(
                "store directory {}",
                dir.display()
            )));
        }
        let fs = LocalFileSystem::new_with_prefix(dir)
            .map_err(|e| store_err(&e))?
            .with_fsync(true);
        let mut out = Self::new(Arc::new(fs), "catalog", CasStrategy::VersionedCreate);
        out.local_root = Some(dir.to_owned());
        Ok(out)
    }

    /// Returns the underlying object store handle.
    #[must_use]
    pub fn store(&self) -> &Arc<dyn ObjectStore> {
        &self.store
    }

    /// The directory of `store`, if that is the local store of this catalog.
    pub(crate) fn local_root_of(&self, store: &Arc<dyn ObjectStore>) -> Option<PathBuf> {
        let root = self.local_root.clone();
        root.filter(|_| Arc::ptr_eq(&self.store, store))
    }

    /// Returns the configured conditional-write strategy.
    #[must_use]
    pub const fn strategy(&self) -> CasStrategy {
        self.strategy
    }

    fn base_dir(&self) -> Path {
        let leaf = match self.strategy {
            CasStrategy::ConditionalUpdate => "kv",
            CasStrategy::VersionedCreate => "kvv",
        };
        if self.root.is_empty() {
            Path::from(leaf)
        } else {
            Path::from(self.root.as_str()).join(leaf)
        }
    }

    fn key_path(&self, key: &str) -> Path {
        let mut path = self.base_dir();
        for seg in key.split('/') {
            path = path.join(encode_segment(seg));
        }
        path
    }

    fn prefix_dir_path(&self, prefix: &str) -> Path {
        let mut path = self.base_dir();
        if let Some((dir_part, _)) = prefix.rsplit_once('/') {
            for seg in dir_part.split('/') {
                path = path.join(encode_segment(seg));
            }
        }
        path
    }

    /// The object that the creation of `key` writes. Under both strategies it exists as long as the
    /// key does, and a key that is never swapped has no other one.
    pub(crate) fn first_object(&self, key: &str) -> Path {
        match self.strategy {
            CasStrategy::ConditionalUpdate => self.key_path(key),
            CasStrategy::VersionedCreate => self.version_path(key, 1),
        }
    }

    /// Where the objects of all keys are that begin with `prefix`, which ends with a `/`.
    pub(crate) fn directory(&self, prefix: &str) -> Path {
        self.prefix_dir_path(prefix)
    }

    /// Changes the value of a key that is never swapped, in place and without any condition.
    pub(crate) async fn overwrite_first(&self, key: &str, value: &[u8]) -> Result<(), CoreError> {
        crash_point();
        let payload = PutPayload::from(encode_kv_frame(1, value));
        let path = self.first_object(key);
        let put = self.store.put(&path, payload).await;
        put.map(|_| ()).map_err(|e| store_err(&e))
    }

    fn version_path(&self, key: &str, seq: u64) -> Path {
        self.key_path(key).join(format!("v{seq:020}"))
    }

    async fn head_exists(&self, path: &Path) -> Result<bool, CoreError> {
        match self.store.head(path).await {
            Ok(_) => Ok(true),
            Err(object_store::Error::NotFound { .. }) => Ok(false),
            Err(e) => Err(store_err(&e)),
        }
    }

    /// Checks whether a versioned key exists on a local/network filesystem by scanning the parent
    /// directory instead of probing the child path directly. This avoids populating negative
    /// dentries on `NFSv4` (`lookupcache=all`) when `ManifestManager::latest_seq` probes `seq + 1`,
    /// which would otherwise cause remote readers to see `ENOENT` for up to `acdirmin` seconds
    /// after another node commits `seq + 1`.
    fn local_exists(&self, key: &str) -> Option<bool> {
        let dir = self.local_root.as_ref()?.join(self.key_path(key).as_ref());
        let name = dir.file_name()?;
        let parent = dir.parent()?;
        let entries = match std::fs::read_dir(parent) {
            Ok(entries) => entries,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Some(false),
            Err(_) => return None,
        };
        let mut found = false;
        for entry in entries {
            if entry.is_ok_and(|e| e.file_name() == name) {
                found = true;
                break;
            }
        }
        if !found {
            return Some(false);
        }
        let child = std::fs::read_dir(&dir).ok()?;
        Some(child.into_iter().any(|entry| {
            entry
                .ok()
                .and_then(|e| {
                    e.file_name()
                        .to_str()?
                        .strip_prefix('v')?
                        .parse::<u64>()
                        .ok()
                })
                .is_some()
        }))
    }

    async fn exists_impl(&self, key: &str) -> Result<bool, CoreError> {
        match self.strategy {
            CasStrategy::ConditionalUpdate => self.head_exists(&self.key_path(key)).await,
            CasStrategy::VersionedCreate => {
                if let Some(exists) = self.local_exists(key) {
                    return Ok(exists);
                }
                // Version 1 is never pruned by this release; older releases did prune it.
                Ok(self.head_exists(&self.version_path(key, 1)).await?
                    || self.latest_chain_seq(key).await?.is_some())
            }
        }
    }

    async fn get_single(&self, key: &str) -> Result<Option<KvValue>, CoreError> {
        let result = match self.store.get(&self.key_path(key)).await {
            Ok(r) => r,
            Err(object_store::Error::NotFound { .. }) => return Ok(None),
            Err(e) => return Err(store_err(&e)),
        };
        let e_tag = result.meta.e_tag.clone();
        let object_version = result.meta.version.clone();
        let raw = result.bytes().await.map_err(|e| store_err(&e))?;
        let (seq, value) = decode_kv_frame(&raw)?;
        Ok(Some(KvValue {
            key: key.to_owned(),
            value,
            version: KvVersion {
                seq,
                e_tag,
                object_version,
            },
        }))
    }

    async fn latest_chain_seq(&self, key: &str) -> Result<Option<u64>, CoreError> {
        let dir = self.key_path(key);
        let listing = match self.store.list_with_delimiter(Some(&dir)).await {
            Ok(l) => l,
            Err(object_store::Error::NotFound { .. }) => return Ok(None),
            Err(e) => return Err(store_err(&e)),
        };
        Ok(listing
            .objects
            .iter()
            .filter_map(|meta| {
                meta.location
                    .filename()?
                    .strip_prefix('v')?
                    .parse::<u64>()
                    .ok()
            })
            .max())
    }

    /// Reads the newest version of a key from the local directory. A catalog has a page per tile, and
    /// the way over the store takes much longer than reading such a small file. `None` if there is
    /// any difficulty, for which the store has the errors.
    fn local_latest(&self, key: &str) -> Option<(u64, Bytes)> {
        let dir = self.local_root.as_ref()?;
        let dir = dir.join(self.key_path(key).as_ref());
        let entries = match std::fs::read_dir(&dir) {
            Ok(entries) => entries,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                if let Some(parent) = dir.parent() {
                    let _ = std::fs::read_dir(parent).map(Iterator::count);
                }
                std::fs::read_dir(&dir).ok()?
            }
            Err(_) => return None,
        };
        let number = |name: &str| name.strip_prefix('v')?.parse::<u64>().ok();
        let mut latest: Option<(u64, PathBuf)> = None;
        for entry in entries {
            let entry = entry.ok()?;
            let seq = entry.file_name().to_str().and_then(number);
            if let Some(seq) = seq.filter(|s| latest.as_ref().is_none_or(|l| *s > l.0)) {
                latest = Some((seq, entry.path()));
            }
        }
        let (seq, path) = latest?;
        Some((seq, std::fs::read(path).ok()?.into()))
    }

    async fn get_chain(&self, key: &str) -> Result<Option<KvValue>, CoreError> {
        let (latest, raw) = if let Some(found) = self.local_latest(key) {
            found
        } else {
            let Some(latest) = self.latest_chain_seq(key).await? else {
                return Ok(None);
            };
            let path = self.version_path(key, latest);
            let result = self.store.get(&path).await.map_err(|e| store_err(&e))?;
            (latest, result.bytes().await.map_err(|e| store_err(&e))?)
        };
        let (seq, value) = decode_kv_frame(&raw)?;
        if seq != latest {
            return Err(CoreError::Codec(format!(
                "catalog KV chain object {latest} carries sequence {seq}"
            )));
        }
        Ok(Some(KvValue {
            key: key.to_owned(),
            value,
            version: KvVersion::from_seq(seq),
        }))
    }

    async fn get_impl(&self, key: &str) -> Result<Option<KvValue>, CoreError> {
        match self.strategy {
            CasStrategy::ConditionalUpdate => self.get_single(key).await,
            CasStrategy::VersionedCreate => self.get_chain(key).await,
        }
    }

    async fn observed_seq(&self, key: &str) -> u64 {
        match self.strategy {
            CasStrategy::ConditionalUpdate => match self.get_single(key).await {
                Ok(Some(v)) => v.version.seq,
                Ok(None) | Err(_) => 0,
            },
            CasStrategy::VersionedCreate => {
                self.latest_chain_seq(key).await.ok().flatten().unwrap_or(0)
            }
        }
    }

    async fn create_at(
        &self,
        key: &str,
        path: &Path,
        seq: u64,
        value: &[u8],
        expected: u64,
    ) -> Result<KvVersion, CoreError> {
        let payload = PutPayload::from(encode_kv_frame(seq, value));
        match put_conditional(&self.store, path, payload, PutMode::Create).await {
            Ok(put) => Ok(KvVersion {
                seq,
                e_tag: put.e_tag,
                object_version: put.version,
            }),
            Err(object_store::Error::AlreadyExists { .. }) => Err(CoreError::CasConflict {
                expected,
                actual: self.observed_seq(key).await,
            }),
            Err(e) => Err(store_err(&e)),
        }
    }

    async fn put_if_not_exists_impl(
        &self,
        key: &str,
        value: Bytes,
    ) -> Result<KvVersion, CoreError> {
        match self.strategy {
            CasStrategy::ConditionalUpdate => {
                self.create_at(key, &self.key_path(key), 1, &value, 0).await
            }
            CasStrategy::VersionedCreate => {
                if let Some(actual) = self.latest_chain_seq(key).await? {
                    return Err(CoreError::CasConflict {
                        expected: 0,
                        actual,
                    });
                }
                self.create_at(key, &self.version_path(key, 1), 1, &value, 0)
                    .await
            }
        }
    }

    async fn cas_impl(
        &self,
        key: &str,
        expected: &KvVersion,
        value: Bytes,
    ) -> Result<KvVersion, CoreError> {
        if expected.seq == 0 {
            return Err(CoreError::CasConflict {
                expected: 0,
                actual: self.observed_seq(key).await,
            });
        }
        let next = expected
            .seq
            .checked_add(1)
            .ok_or(CoreError::IntegerOverflow {
                context: "catalog KV sequence",
            })?;
        match self.strategy {
            CasStrategy::VersionedCreate => {
                if !self
                    .head_exists(&self.version_path(key, expected.seq))
                    .await?
                {
                    return Err(CoreError::CasConflict {
                        expected: expected.seq,
                        actual: self.observed_seq(key).await,
                    });
                }
                let ver = self
                    .create_at(
                        key,
                        &self.version_path(key, next),
                        next,
                        &value,
                        expected.seq,
                    )
                    .await?;
                // Prune older chain links best-effort to keep `kvv/` bounded. Version 1 stays as the
                // atomic creation marker, so a key can never be created twice.
                if let Some(old_seq) = expected.seq.checked_sub(2).filter(|&s| s >= 2) {
                    let _ = self.store.delete(&self.version_path(key, old_seq)).await;
                }
                Ok(ver)
            }
            CasStrategy::ConditionalUpdate => {
                // Single-RTT fast path whenever caller supplies ETag or object_version.
                let guard = if expected.e_tag.is_some() || expected.object_version.is_some() {
                    UpdateVersion {
                        e_tag: expected.e_tag.clone(),
                        version: expected.object_version.clone(),
                    }
                } else {
                    let Some(current) = self.get_single(key).await? else {
                        return Err(CoreError::CasConflict {
                            expected: expected.seq,
                            actual: 0,
                        });
                    };
                    if current.version.seq != expected.seq {
                        return Err(CoreError::CasConflict {
                            expected: expected.seq,
                            actual: current.version.seq,
                        });
                    }
                    if current.version.e_tag.is_none() && current.version.object_version.is_none() {
                        return Err(CoreError::Storage(
                            "backend lacks ETag/version tokens for ConditionalUpdate CAS; use CasStrategy::VersionedCreate".to_owned(),
                        ));
                    }
                    UpdateVersion {
                        e_tag: current.version.e_tag,
                        version: current.version.object_version,
                    }
                };
                self.update_single_guarded(key, expected.seq, guard, next, &value)
                    .await
            }
        }
    }

    async fn update_single_guarded(
        &self,
        key: &str,
        expected_seq: u64,
        guard: UpdateVersion,
        next: u64,
        value: &[u8],
    ) -> Result<KvVersion, CoreError> {
        let payload = PutPayload::from(encode_kv_frame(next, value));
        let path = self.key_path(key);
        match put_conditional(&self.store, &path, payload, PutMode::Update(guard)).await {
            Ok(put) => Ok(KvVersion {
                seq: next,
                e_tag: put.e_tag,
                object_version: put.version,
            }),
            Err(
                object_store::Error::Precondition { .. } | object_store::Error::NotFound { .. },
            ) => Err(CoreError::CasConflict {
                expected: expected_seq,
                actual: self.observed_seq(key).await,
            }),
            Err(e) => Err(store_err(&e)),
        }
    }

    /// Lists every stored object under `prefix` with its logical key.
    pub(crate) async fn list_objects(
        &self,
        prefix: &str,
    ) -> Result<Vec<(String, ObjectMeta)>, CoreError> {
        let mut out = Vec::new();
        self.walk(prefix, |key, meta| out.push((key, meta))).await?;
        Ok(out)
    }

    async fn list_impl(&self, prefix: &str) -> Result<Vec<String>, CoreError> {
        let mut keys = BTreeSet::new();
        self.walk(prefix, |key, _| {
            keys.insert(key);
        })
        .await?;
        Ok(keys.into_iter().collect())
    }

    async fn walk(
        &self,
        prefix: &str,
        mut visit: impl FnMut(String, ObjectMeta),
    ) -> Result<(), CoreError> {
        let base = self.base_dir();
        let base_prefix = format!("{}/", base.as_ref());
        let start_dir = self.prefix_dir_path(prefix);
        let mut queue = VecDeque::new();
        queue.push_back(start_dir);

        while let Some(dir) = queue.pop_front() {
            let listing = match self.store.list_with_delimiter(Some(&dir)).await {
                Ok(l) => l,
                Err(object_store::Error::NotFound { .. }) => continue,
                Err(e) => return Err(store_err(&e)),
            };
            for sub in listing.common_prefixes {
                queue.push_back(sub);
            }
            for obj in listing.objects {
                let Some(rel) = obj.location.as_ref().strip_prefix(&base_prefix) else {
                    continue;
                };
                let encoded_key = match self.strategy {
                    CasStrategy::ConditionalUpdate => rel,
                    CasStrategy::VersionedCreate => {
                        let Some((parent, leaf)) = rel.rsplit_once('/') else {
                            continue;
                        };
                        if !leaf.starts_with('v') {
                            continue;
                        }
                        parent
                    }
                };
                let key = decode_path_segments(encoded_key)?;
                if key.starts_with(prefix) {
                    visit(key, obj);
                }
            }
        }
        Ok(())
    }
}

fn encode_segment(segment: &str) -> String {
    format!("k{}", hex_encode(segment.as_bytes()))
}

fn decode_path_segments(encoded: &str) -> Result<String, CoreError> {
    let mut decoded = Vec::new();
    for seg in encoded.split('/') {
        let hex = seg
            .strip_prefix('k')
            .ok_or_else(|| CoreError::Codec(format!("unexpected catalog KV segment {seg}")))?;
        let text = String::from_utf8(hex_decode(hex)?)
            .map_err(|e| CoreError::Codec(format!("catalog KV key is not UTF-8: {e}")))?;
        decoded.push(text);
    }
    Ok(decoded.join("/"))
}

impl CatalogKvStore for ObjectStoreCatalogKv {
    fn get(&self, key: &str) -> impl Future<Output = Result<Option<KvValue>, CoreError>> + Send {
        self.get_impl(key)
    }

    fn exists(&self, key: &str) -> impl Future<Output = Result<bool, CoreError>> + Send {
        self.exists_impl(key)
    }

    fn put_if_not_exists(
        &self,
        key: &str,
        value: Bytes,
    ) -> impl Future<Output = Result<KvVersion, CoreError>> + Send {
        self.put_if_not_exists_impl(key, value)
    }

    fn compare_and_swap(
        &self,
        key: &str,
        expected: &KvVersion,
        value: Bytes,
    ) -> impl Future<Output = Result<KvVersion, CoreError>> + Send {
        self.cas_impl(key, expected, value)
    }

    fn list_prefix(
        &self,
        prefix: &str,
    ) -> impl Future<Output = Result<Vec<String>, CoreError>> + Send {
        self.list_impl(prefix)
    }
}
