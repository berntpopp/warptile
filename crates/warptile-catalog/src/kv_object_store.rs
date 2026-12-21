//! [`ObjectStoreCatalogKv`]: atomic catalog KV over any `object_store` backend.
//!
//! Two conditional-write strategies are supported because not every backend implements
//! `PutMode::Update` (notably `LocalFileSystem`):
//!
//! - [`CasStrategy::ConditionalUpdate`]: one object per key at `{root}/kv/{hex(key)}`; creation uses
//!   `PutMode::Create`, swaps use `PutMode::Update` guarded by the observed `ETag`/version.
//! - [`CasStrategy::VersionedCreate`]: an immutable version chain
//!   `{root}/kvv/{hex(key)}/{seq:020}`; both creation and swaps are linearized by
//!   `PutMode::Create` of the next sequence number (`AlreadyExists` signals a lost race).

use std::future::Future;
use std::path::Path as FsPath;
use std::sync::Arc;

use bytes::Bytes;
use object_store::local::LocalFileSystem;
use object_store::memory::InMemory;
use object_store::path::Path;
use object_store::{
    ObjectStore, ObjectStoreExt as _, PutMode, PutOptions, PutPayload, UpdateVersion,
};
use warptile_core::CoreError;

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
}

impl ObjectStoreCatalogKv {
    /// Wraps an existing object store under the `root` key prefix.
    #[must_use]
    pub fn new(store: Arc<dyn ObjectStore>, root: &str, strategy: CasStrategy) -> Self {
        Self {
            store,
            root: root.trim_matches('/').to_owned(),
            strategy,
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
        let fs = LocalFileSystem::new_with_prefix(dir).map_err(|e| store_err(&e))?;
        Ok(Self::new(
            Arc::new(fs),
            "catalog",
            CasStrategy::VersionedCreate,
        ))
    }

    /// Returns the underlying object store handle.
    #[must_use]
    pub fn store(&self) -> &Arc<dyn ObjectStore> {
        &self.store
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
        self.base_dir().join(encode_key(key))
    }

    fn version_path(&self, key: &str, seq: u64) -> Path {
        self.key_path(key).join(format!("{seq:020}"))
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
            .filter_map(|meta| meta.location.filename()?.parse::<u64>().ok())
            .max())
    }

    async fn get_chain(&self, key: &str) -> Result<Option<KvValue>, CoreError> {
        let Some(latest) = self.latest_chain_seq(key).await? else {
            return Ok(None);
        };
        let path = self.version_path(key, latest);
        let result = self.store.get(&path).await.map_err(|e| store_err(&e))?;
        let raw = result.bytes().await.map_err(|e| store_err(&e))?;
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
        match self.get_impl(key).await {
            Ok(Some(v)) => v.version.seq,
            Ok(None) | Err(_) => 0,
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
        let opts = PutOptions::from(PutMode::Create);
        match self.store.put_opts(path, payload, opts).await {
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
                if let Some(existing) = self.latest_chain_seq(key).await? {
                    return Err(CoreError::CasConflict {
                        expected: 0,
                        actual: existing,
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
        let current = self.get_impl(key).await?;
        let Some(current) = current else {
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
        let next = expected
            .seq
            .checked_add(1)
            .ok_or(CoreError::IntegerOverflow {
                context: "catalog KV sequence",
            })?;
        match self.strategy {
            CasStrategy::VersionedCreate => {
                self.create_at(
                    key,
                    &self.version_path(key, next),
                    next,
                    &value,
                    expected.seq,
                )
                .await
            }
            CasStrategy::ConditionalUpdate => {
                self.update_single(key, expected, &current.version, next, &value)
                    .await
            }
        }
    }

    async fn update_single(
        &self,
        key: &str,
        expected: &KvVersion,
        observed: &KvVersion,
        next: u64,
        value: &[u8],
    ) -> Result<KvVersion, CoreError> {
        let guard = UpdateVersion {
            e_tag: expected.e_tag.clone().or_else(|| observed.e_tag.clone()),
            version: expected
                .object_version
                .clone()
                .or_else(|| observed.object_version.clone()),
        };
        let payload = PutPayload::from(encode_kv_frame(next, value));
        let opts = PutOptions::from(PutMode::Update(guard));
        match self
            .store
            .put_opts(&self.key_path(key), payload, opts)
            .await
        {
            Ok(put) => Ok(KvVersion {
                seq: next,
                e_tag: put.e_tag,
                object_version: put.version,
            }),
            Err(
                object_store::Error::Precondition { .. } | object_store::Error::NotFound { .. },
            ) => Err(CoreError::CasConflict {
                expected: expected.seq,
                actual: self.observed_seq(key).await,
            }),
            Err(e) => Err(store_err(&e)),
        }
    }

    async fn list_impl(&self, prefix: &str) -> Result<Vec<String>, CoreError> {
        let dir = self.base_dir();
        let listing = match self.store.list_with_delimiter(Some(&dir)).await {
            Ok(l) => l,
            Err(object_store::Error::NotFound { .. }) => return Ok(Vec::new()),
            Err(e) => return Err(store_err(&e)),
        };
        let names: Vec<&str> = match self.strategy {
            CasStrategy::ConditionalUpdate => listing
                .objects
                .iter()
                .filter_map(|m| m.location.filename())
                .collect(),
            CasStrategy::VersionedCreate => listing
                .common_prefixes
                .iter()
                .filter_map(Path::filename)
                .collect(),
        };
        let mut keys = Vec::with_capacity(names.len());
        for name in names {
            let key = decode_key(name)?;
            if key.starts_with(prefix) {
                keys.push(key);
            }
        }
        keys.sort();
        Ok(keys)
    }
}

fn encode_key(key: &str) -> String {
    format!("k{}", hex_encode(key.as_bytes()))
}

fn decode_key(segment: &str) -> Result<String, CoreError> {
    let hex = segment
        .strip_prefix('k')
        .ok_or_else(|| CoreError::Codec(format!("unexpected catalog KV segment {segment}")))?;
    String::from_utf8(hex_decode(hex)?)
        .map_err(|e| CoreError::Codec(format!("catalog KV key is not UTF-8: {e}")))
}

impl CatalogKvStore for ObjectStoreCatalogKv {
    fn get(&self, key: &str) -> impl Future<Output = Result<Option<KvValue>, CoreError>> + Send {
        self.get_impl(key)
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
