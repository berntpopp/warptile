//! Bounded, encrypted, SHA-256 content-addressed `NVMe` read-through [`DiskCacheObjectStore`].
//!
//! Security & crash-safety guarantees:
//! - **Zero plaintext on disk**: EVERY cached object and range slice (`.wtl`, `.wsum`, `.kvp`,
//!   `.col`, `.blob`, `.warp`, `.c4gh`) is authenticated-encrypted on local `NVMe` with a per-cache
//!   ephemeral 256-bit `ChaCha20-Poly1305` key (`Zeroizing<[u8; 32]>`) bound to `(namespace, path,
//!   range)` AAD.
//! - **No stale keyrings**: `.wkeyenc` stripe keyrings, catalog heads, manifests, leases, locks,
//!   and staging paths are NEVER cached on local `NVMe`.
//! - **Restricted permissions**: cache directories are `0o700` and cache files are `0o600` on Unix.
//! - **Atomic writes & startup cleanup**: `tmp -> sync_all -> rename`, stale files swept on startup,
//!   and deleted paths purged from the cache index immediately on `delete_stream`.

use std::fs;
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

use crate::disk_cache_index::{
    CACHE_SUBDIR_NAME, EvictionIndex, set_dir_mode_0700, sweep_stale_cache_files,
    write_and_sync_0600,
};

use async_trait::async_trait;
use bytes::Bytes;
use chacha20poly1305::aead::{Aead as _, KeyInit as _, Payload};
use chacha20poly1305::{ChaCha20Poly1305, Nonce};
use futures_util::StreamExt as _;
use futures_util::stream::BoxStream;
use object_store::path::Path as ObjPath;
use object_store::{
    Attributes, CopyOptions, GetOptions, GetRange, GetResult, GetResultPayload, ListResult,
    MultipartUpload, ObjectMeta, ObjectStore, PutMultipartOptions, PutOptions, PutPayload,
    PutResult, Result as OsResult,
};
use sha2::{Digest as _, Sha256};
use zeroize::Zeroizing;

/// Overhead per encrypted cache entry: 12-byte nonce + 16-byte Poly1305 MAC.
const CACHE_AEAD_OVERHEAD: u64 = 28;

/// Configuration for [`DiskCacheObjectStore`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DiskCacheConfig {
    /// Local `NVMe` cache directory.
    pub cache_dir: PathBuf,
    /// Maximum total bytes retained on disk across all cached objects and range slices.
    pub max_bytes: u64,
    /// Optional store fingerprint prefix to isolate namespaces inside a shared cache directory.
    pub namespace: String,
    /// When `true`, refuses to cache `.blob` or `.warp` payloads unless they carry encrypted
    /// upstream headers (`WARPENC1`, `crypt4gh`), as defense-in-depth on top of at-rest cache AEAD.
    pub enforce_ciphertext_only_for_capsules: bool,
}

impl DiskCacheConfig {
    /// Creates a cache configuration for `cache_dir` capped at `max_bytes`.
    #[must_use]
    pub fn new(cache_dir: impl Into<PathBuf>, max_bytes: u64) -> Self {
        Self {
            cache_dir: cache_dir.into(),
            max_bytes,
            namespace: "default".to_owned(),
            enforce_ciphertext_only_for_capsules: false,
        }
    }
}

/// Snapshot of [`DiskCacheObjectStore`] cache telemetry.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct DiskCacheStats {
    /// Number of cache hits served directly from local `NVMe` (`0` remote RTTs).
    pub hits: u64,
    /// Number of cache misses fetched from the remote backing store.
    pub misses: u64,
    /// Number of uncacheable mutable-key bypasses forwarded straight to remote.
    pub bypasses: u64,
    /// Number of remote read requests issued to the backing store.
    pub remote_reads: u64,
    /// Total plaintext-equivalent payload bytes currently tracked in the `NVMe` cache.
    pub cached_bytes: u64,
    /// Total number of evicted cache entries.
    pub evictions: u64,
}

/// Bounded encrypted local `NVMe` read-through cache wrapping any remote [`ObjectStore`].
pub struct DiskCacheObjectStore {
    inner: Arc<dyn ObjectStore>,
    config: DiskCacheConfig,
    cache_key: Zeroizing<[u8; 32]>,
    index: Arc<Mutex<EvictionIndex>>,
    hits: AtomicU64,
    misses: AtomicU64,
    bypasses: AtomicU64,
    remote_reads: AtomicU64,
    tmp_seq: AtomicU64,
}

impl std::fmt::Debug for DiskCacheObjectStore {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("DiskCacheObjectStore")
            .field("cache_dir", &self.config.cache_dir)
            .field("max_bytes", &self.config.max_bytes)
            .field("namespace", &self.config.namespace)
            .finish_non_exhaustive()
    }
}

impl std::fmt::Display for DiskCacheObjectStore {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "DiskCacheObjectStore({}, max_bytes={})",
            self.config.cache_dir.display(),
            self.config.max_bytes
        )
    }
}

impl DiskCacheObjectStore {
    /// Wraps `inner` with a bounded encrypted `NVMe` disk cache at `config.cache_dir`.
    ///
    /// Sweeps stale temporary files and unrecoverable ciphertext from prior process runs on
    /// startup so disk usage never grows unbounded across restarts.
    ///
    /// # Errors
    /// Returns an `object_store::Error` if creating the cache directory or generating the
    /// ephemeral encryption key fails.
    pub fn new(inner: Arc<dyn ObjectStore>, config: DiskCacheConfig) -> OsResult<Self> {
        let cache_root = config.cache_dir.join(CACHE_SUBDIR_NAME);
        if let Ok(meta) = fs::symlink_metadata(&cache_root)
            && meta.file_type().is_symlink()
        {
            return Err(object_store::Error::Generic {
                store: "DiskCacheObjectStore",
                source: Box::new(std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "refusing to use symlink as Warptile disk cache directory",
                )),
            });
        }
        fs::create_dir_all(&cache_root).map_err(|e| object_store::Error::Generic {
            store: "DiskCacheObjectStore",
            source: Box::new(e),
        })?;
        set_dir_mode_0700(&cache_root);
        sweep_stale_cache_files(&cache_root);

        let mut raw_key = Zeroizing::new([0_u8; 32]);
        getrandom::fill(raw_key.as_mut()).map_err(|e| object_store::Error::Generic {
            store: "DiskCacheObjectStore",
            source: Box::new(std::io::Error::other(format!("OS randomness failed: {e}"))),
        })?;

        Ok(Self {
            inner,
            config,
            cache_key: raw_key,
            index: Arc::new(Mutex::new(EvictionIndex::default())),
            hits: AtomicU64::new(0),
            misses: AtomicU64::new(0),
            bypasses: AtomicU64::new(0),
            remote_reads: AtomicU64::new(0),
            tmp_seq: AtomicU64::new(0),
        })
    }

    /// Returns a snapshot of hit/miss/eviction/remote-read counters.
    #[must_use]
    pub fn stats(&self) -> DiskCacheStats {
        let (cached_bytes, evictions) = self
            .index
            .lock()
            .map_or((0, 0), |g| (g.total_bytes, g.evictions));
        DiskCacheStats {
            hits: self.hits.load(Ordering::Relaxed),
            misses: self.misses.load(Ordering::Relaxed),
            bypasses: self.bypasses.load(Ordering::Relaxed),
            remote_reads: self.remote_reads.load(Ordering::Relaxed),
            cached_bytes,
            evictions,
        }
    }

    /// Removes all locally cached whole-object and range entries for `location`.
    pub fn purge_path(&self, location: &ObjPath) {
        if let Ok(mut guard) = self.index.lock() {
            guard.purge_location(location.as_ref());
        }
    }

    /// Returns `true` if `path` refers to an immutable Warptile data artifact safe to cache on
    /// local `NVMe` (`.wkeyenc` keyrings, catalog heads, manifests, leases, locks, and staging
    /// paths are strictly bypassed).
    #[must_use]
    pub fn is_cacheable_path(path: &ObjPath) -> bool {
        let raw = path.as_ref();
        let lower = raw.to_ascii_lowercase();
        let ext = Path::new(raw).extension().and_then(|e| e.to_str());
        if lower.contains("catalog/")
            || lower.contains("manifest")
            || lower.contains("lease")
            || lower.contains("lock")
            || lower.contains("stage/")
            || lower.contains("keys/")
            || ext.is_some_and(|e| {
                e.eq_ignore_ascii_case("head")
                    || e.eq_ignore_ascii_case("lock")
                    || e.eq_ignore_ascii_case("wkeyenc")
            })
        {
            return false;
        }
        ext.is_some_and(|e| {
            [
                "wtl", "wtls", "wsum", "wsums", "wann", "wanns", "blob", "kvp", "col", "ann",
                "c4gh", "warp",
            ]
            .iter()
            .any(|want| e.eq_ignore_ascii_case(want))
        })
    }

    fn cache_key(&self, location: &ObjPath, range: Option<&Range<u64>>) -> String {
        let mut h = Sha256::new();
        h.update(self.config.namespace.as_bytes());
        h.update(b"\0");
        h.update(location.as_ref().as_bytes());
        if let Some(r) = range {
            h.update(b"\0range:");
            h.update(r.start.to_le_bytes());
            h.update(r.end.to_le_bytes());
        } else {
            h.update(b"\0whole");
        }
        let digest = h.finalize();
        let mut hex = String::with_capacity(64);
        for b in digest {
            use std::fmt::Write as _;
            let _ = write!(hex, "{b:02x}");
        }
        hex
    }

    fn entry_aad(&self, location: &ObjPath, range: Option<&Range<u64>>) -> Vec<u8> {
        let mut aad =
            Vec::with_capacity(32 + self.config.namespace.len() + location.as_ref().len());
        aad.extend_from_slice(b"WDCACHE1\0");
        aad.extend_from_slice(self.config.namespace.as_bytes());
        aad.push(0);
        aad.extend_from_slice(location.as_ref().as_bytes());
        if let Some(r) = range {
            aad.extend_from_slice(b"\0r:");
            aad.extend_from_slice(&r.start.to_le_bytes());
            aad.extend_from_slice(&r.end.to_le_bytes());
        }
        aad
    }

    fn entry_path(&self, key_hex: &str) -> PathBuf {
        let shard = key_hex.get(..2).unwrap_or("00");
        self.config
            .cache_dir
            .join(CACHE_SUBDIR_NAME)
            .join(shard)
            .join(format!("{key_hex}.cache"))
    }

    fn try_read_cached(
        &self,
        location: &ObjPath,
        range: Option<&Range<u64>>,
        key_hex: &str,
    ) -> Option<Bytes> {
        let path = self.entry_path(key_hex);
        let raw = fs::read(&path).ok()?;
        if raw.len() < 12 + 16 {
            return None;
        }
        let (nonce_slice, ct) = raw.split_at(12);
        let mut nonce = [0_u8; 12];
        nonce.copy_from_slice(nonce_slice);
        let cipher = ChaCha20Poly1305::new_from_slice(self.cache_key.as_slice()).ok()?;
        let aad = self.entry_aad(location, range);
        let plain = cipher
            .decrypt(&Nonce::from(nonce), Payload { msg: ct, aad: &aad })
            .ok()?;
        if let Ok(mut guard) = self.index.lock() {
            let len = u64::try_from(plain.len()).unwrap_or(u64::MAX);
            if guard.sizes.contains_key(key_hex) {
                guard.touch(key_hex);
            } else {
                guard.record(
                    key_hex.to_owned(),
                    location.as_ref().to_owned(),
                    path,
                    len,
                    self.config.max_bytes,
                );
            }
        }
        Some(Bytes::from(plain))
    }

    fn can_persist_bytes(&self, location: &ObjPath, data: &[u8]) -> bool {
        let size = u64::try_from(data.len()).unwrap_or(u64::MAX);
        if size > self.config.max_bytes {
            return false;
        }
        if self.config.enforce_ciphertext_only_for_capsules {
            let ext = Path::new(location.as_ref())
                .extension()
                .and_then(|e| e.to_str());
            if ext.is_some_and(|e| e.eq_ignore_ascii_case("warp") || e.eq_ignore_ascii_case("blob"))
            {
                let is_encrypted = data.starts_with(b"WARPENC1") || data.starts_with(b"crypt4gh");
                if !is_encrypted {
                    return false;
                }
            }
        }
        true
    }

    fn write_atomic(
        &self,
        location: &ObjPath,
        range: Option<&Range<u64>>,
        key_hex: &str,
        data: &[u8],
    ) {
        if !self.can_persist_bytes(location, data) {
            return;
        }
        let mut nonce = [0_u8; 12];
        if getrandom::fill(&mut nonce).is_err() {
            return;
        }
        let Ok(cipher) = ChaCha20Poly1305::new_from_slice(self.cache_key.as_slice()) else {
            return;
        };
        let aad = self.entry_aad(location, range);
        let Ok(ct) = cipher.encrypt(
            &Nonce::from(nonce),
            Payload {
                msg: data,
                aad: &aad,
            },
        ) else {
            return;
        };
        let mut sealed = Vec::with_capacity(12 + ct.len());
        sealed.extend_from_slice(&nonce);
        sealed.extend_from_slice(&ct);

        let target = self.entry_path(key_hex);
        if let Some(parent) = target.parent() {
            if fs::create_dir_all(parent).is_err() {
                return;
            }
            set_dir_mode_0700(parent);
        }
        let seq = self.tmp_seq.fetch_add(1, Ordering::Relaxed);
        let pid = std::process::id();
        let tmp_path = target.with_extension(format!("tmp.{pid}.{seq}"));
        let ok =
            write_and_sync_0600(&tmp_path, &sealed).and_then(|()| fs::rename(&tmp_path, &target));
        if ok.is_ok() {
            if let Ok(mut guard) = self.index.lock() {
                let tracked_len = u64::try_from(data.len())
                    .unwrap_or(u64::MAX)
                    .min(self.config.max_bytes.saturating_add(CACHE_AEAD_OVERHEAD));
                guard.record(
                    key_hex.to_owned(),
                    location.as_ref().to_owned(),
                    target,
                    tracked_len,
                    self.config.max_bytes,
                );
            }
        } else {
            let _ = fs::remove_file(&tmp_path);
        }
    }
}

#[async_trait]
impl ObjectStore for DiskCacheObjectStore {
    async fn put_opts(
        &self,
        location: &ObjPath,
        payload: PutPayload,
        opts: PutOptions,
    ) -> OsResult<PutResult> {
        self.purge_path(location);
        self.inner.put_opts(location, payload, opts).await
    }

    async fn put_multipart_opts(
        &self,
        location: &ObjPath,
        opts: PutMultipartOptions,
    ) -> OsResult<Box<dyn MultipartUpload>> {
        self.purge_path(location);
        self.inner.put_multipart_opts(location, opts).await
    }

    async fn get_opts(&self, location: &ObjPath, options: GetOptions) -> OsResult<GetResult> {
        let has_preconditions = options.if_match.is_some()
            || options.if_none_match.is_some()
            || options.if_modified_since.is_some()
            || options.if_unmodified_since.is_some()
            || options.version.is_some()
            || options.head;
        if has_preconditions || !Self::is_cacheable_path(location) {
            self.bypasses.fetch_add(1, Ordering::Relaxed);
            self.remote_reads.fetch_add(1, Ordering::Relaxed);
            return self.inner.get_opts(location, options).await;
        }
        let bounded_range = match &options.range {
            None => None,
            Some(GetRange::Bounded(r)) => Some(r.clone()),
            Some(_) => {
                self.bypasses.fetch_add(1, Ordering::Relaxed);
                self.remote_reads.fetch_add(1, Ordering::Relaxed);
                return self.inner.get_opts(location, options).await;
            }
        };
        let key = self.cache_key(location, bounded_range.as_ref());
        if let Some(hit) = self.try_read_cached(location, bounded_range.as_ref(), &key) {
            self.hits.fetch_add(1, Ordering::Relaxed);
            let len = u64::try_from(hit.len()).unwrap_or(u64::MAX);
            let range = bounded_range.unwrap_or(0..len);
            let meta = ObjectMeta {
                location: location.clone(),
                last_modified: chrono::DateTime::UNIX_EPOCH,
                size: range.end.max(len),
                e_tag: None,
                version: None,
            };
            return Ok(GetResult {
                payload: GetResultPayload::Stream(Box::pin(futures_util::stream::once(
                    async move { Ok(hit) },
                ))),
                meta,
                range,
                attributes: Attributes::default(),
                extensions: http::Extensions::default(),
            });
        }
        self.misses.fetch_add(1, Ordering::Relaxed);
        self.remote_reads.fetch_add(1, Ordering::Relaxed);
        let res = self.inner.get_opts(location, options).await?;
        let meta = res.meta.clone();
        let range = res.range.clone();
        let attributes = res.attributes.clone();
        let bytes = res.bytes().await?;
        self.write_atomic(location, bounded_range.as_ref(), &key, &bytes);
        Ok(GetResult {
            payload: GetResultPayload::Stream(Box::pin(futures_util::stream::once(async move {
                Ok(bytes)
            }))),
            meta,
            range,
            attributes,
            extensions: http::Extensions::default(),
        })
    }

    async fn get_ranges(&self, location: &ObjPath, ranges: &[Range<u64>]) -> OsResult<Vec<Bytes>> {
        if !Self::is_cacheable_path(location) {
            self.bypasses.fetch_add(1, Ordering::Relaxed);
            self.remote_reads.fetch_add(1, Ordering::Relaxed);
            return self.inner.get_ranges(location, ranges).await;
        }
        let mut results: Vec<Option<Bytes>> = vec![None; ranges.len()];
        let mut missed_indices = Vec::new();
        let mut missed_ranges = Vec::new();
        let mut missed_keys = Vec::new();

        for (i, r) in ranges.iter().enumerate() {
            let key = self.cache_key(location, Some(r));
            if let Some(hit) = self.try_read_cached(location, Some(r), &key) {
                self.hits.fetch_add(1, Ordering::Relaxed);
                if let Some(slot) = results.get_mut(i) {
                    *slot = Some(hit);
                }
            } else {
                self.misses.fetch_add(1, Ordering::Relaxed);
                missed_indices.push(i);
                missed_ranges.push(r.clone());
                missed_keys.push(key);
            }
        }
        if !missed_ranges.is_empty() {
            self.remote_reads.fetch_add(1, Ordering::Relaxed);
            let fetched = self.inner.get_ranges(location, &missed_ranges).await?;
            for (((idx, key), range), data) in missed_indices
                .into_iter()
                .zip(missed_keys)
                .zip(missed_ranges)
                .zip(fetched)
            {
                self.write_atomic(location, Some(&range), &key, &data);
                if let Some(slot) = results.get_mut(idx) {
                    *slot = Some(data);
                }
            }
        }
        Ok(results.into_iter().map(Option::unwrap_or_default).collect())
    }

    fn delete_stream(
        &self,
        locations: BoxStream<'static, OsResult<ObjPath>>,
    ) -> BoxStream<'static, OsResult<ObjPath>> {
        let index = self.index.clone();
        Box::pin(self.inner.delete_stream(locations).map(move |res| {
            if let Ok(ref loc) = res
                && let Ok(mut guard) = index.lock()
            {
                guard.purge_location(loc.as_ref());
            }
            res
        }))
    }

    fn list(&self, prefix: Option<&ObjPath>) -> BoxStream<'static, OsResult<ObjectMeta>> {
        self.inner.list(prefix)
    }

    async fn list_with_delimiter(&self, prefix: Option<&ObjPath>) -> OsResult<ListResult> {
        self.inner.list_with_delimiter(prefix).await
    }

    async fn copy_opts(&self, from: &ObjPath, to: &ObjPath, options: CopyOptions) -> OsResult<()> {
        self.purge_path(to);
        self.inner.copy_opts(from, to, options).await
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use bytes::Bytes;
    use object_store::memory::InMemory;
    use object_store::path::Path as ObjPath;
    use object_store::{ObjectStoreExt as _, PutPayload};

    use super::{DiskCacheConfig, DiskCacheObjectStore};

    #[tokio::test]
    async fn encrypts_entries_on_disk_never_caches_wkeyenc_and_purges_on_delete() {
        let dir = tempfile::tempdir().unwrap();
        let mem = Arc::new(InMemory::new());
        let tile = ObjPath::from("data/tiles/w0.wtl");
        let keyring = ObjPath::from("keys/s00000.wkeyenc");
        let secret_marker = b"SENSITIVE_GENOMIC_TILE_BYTES_1234";
        mem.put(
            &tile,
            PutPayload::from_bytes(Bytes::from_static(secret_marker)),
        )
        .await
        .unwrap();
        mem.put(
            &keyring,
            PutPayload::from_bytes(Bytes::from_static(b"WKEYENC1")),
        )
        .await
        .unwrap();

        // Unrelated user files in the parent directory must NEVER be deleted by cache init/sweep!
        let sentinel = dir.path().join("user_sentinel.txt");
        std::fs::write(&sentinel, b"keep-me").unwrap();
        let cache =
            DiskCacheObjectStore::new(mem.clone(), DiskCacheConfig::new(dir.path(), 1024)).unwrap();
        assert!(sentinel.is_file());

        // Keyrings MUST NEVER be cached.
        assert!(!DiskCacheObjectStore::is_cacheable_path(&keyring));
        let _ = cache.get(&keyring).await.unwrap().bytes().await.unwrap();
        assert_eq!(cache.stats().cached_bytes, 0);
        assert_eq!(cache.stats().bypasses, 1);

        // Tile IS cached, and zero plaintext bytes appear on disk!
        let got = cache.get(&tile).await.unwrap().bytes().await.unwrap();
        assert_eq!(got.as_ref(), secret_marker);
        assert_eq!(cache.stats().remote_reads, 2);
        let warm = cache.get(&tile).await.unwrap().bytes().await.unwrap();
        assert_eq!(warm.as_ref(), secret_marker);
        assert_eq!(cache.stats().remote_reads, 2);

        // Inspect every file under the scoped cache child dir to confirm zero plaintext leakage.
        let cache_root = dir.path().join("warptile-disk-cache-v1");
        assert!(cache_root.is_dir());
        for shard in std::fs::read_dir(&cache_root).unwrap().flatten() {
            if shard.path().is_dir() {
                for entry in std::fs::read_dir(shard.path()).unwrap().flatten() {
                    let on_disk = std::fs::read(entry.path()).unwrap();
                    assert!(
                        !on_disk
                            .windows(secret_marker.len())
                            .any(|w| w == secret_marker),
                        "plaintext leaked into NVMe cache file!"
                    );
                }
            }
        }

        // Deleting the tile purges its cached entry immediately.
        cache.delete(&tile).await.unwrap();
        assert_eq!(cache.stats().cached_bytes, 0);
    }
}
