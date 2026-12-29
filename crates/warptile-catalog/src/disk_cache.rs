//! Bounded, SHA-256 content-addressed `NVMe` read-through [`DiskCacheObjectStore`].
//!
//! Caches immutable catalog data objects (`.wtl`, `.wtls`, `.wsum`, `.wsums`, `.wann`, `.wanns`,
//! `.blob`, `.kvp`, `.col`, `.ann`, `.wkeyenc`, `.c4gh`) and exact byte-range slices on local
//! `NVMe` while bypassing mutable catalog head, manifest, lease, and staging keys.
//!
//! Security & crash-safety guarantees:
//! - Writes are strictly atomic (`tmp -> sync_all -> rename`) so concurrent readers never observe
//!   truncated files.
//! - Cache entries store raw object-store bytes verbatim: for encrypted stores (`.blob`,
//!   `.wkeyenc`, `.c4gh`), zero plaintext ever touches the `NVMe` cache.
//! - Total cache size is bounded by [`DiskCacheConfig::max_bytes`] with deterministic LRU eviction.

use std::collections::{HashMap, VecDeque};
use std::fs::{self, File};
use std::io::Write as _;
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

use async_trait::async_trait;
use bytes::Bytes;
use futures_util::stream::BoxStream;
use object_store::path::Path as ObjPath;
use object_store::{
    Attributes, CopyOptions, GetOptions, GetRange, GetResult, GetResultPayload, ListResult,
    MultipartUpload, ObjectMeta, ObjectStore, PutMultipartOptions, PutOptions, PutPayload,
    PutResult, Result as OsResult,
};
use sha2::{Digest as _, Sha256};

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
    /// headers (`WARPENC1`, `crypt4gh`, `WKEYENC1`, or `.blob` envelope framing), preventing
    /// accidental plaintext spills on shared `NVMe` scratch disks.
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
    /// Total bytes currently resident in the `NVMe` cache.
    pub cached_bytes: u64,
    /// Total number of evicted cache entries.
    pub evictions: u64,
}

#[derive(Debug, Default)]
struct EvictionIndex {
    order: VecDeque<String>,
    sizes: HashMap<String, (PathBuf, u64)>,
    total_bytes: u64,
    evictions: u64,
}

impl EvictionIndex {
    fn touch(&mut self, key: &str) {
        if self.sizes.contains_key(key) && self.order.back().is_none_or(|b| b != key) {
            self.order.retain(|k| k != key);
            self.order.push_back(key.to_owned());
        }
    }

    fn record(&mut self, key: String, path: PathBuf, size: u64, max_bytes: u64) {
        if let Some((_, old)) = self.sizes.remove(&key) {
            self.total_bytes = self.total_bytes.saturating_sub(old);
            self.order.retain(|k| k != &key);
        }
        self.sizes.insert(key.clone(), (path, size));
        self.order.push_back(key);
        self.total_bytes = self.total_bytes.saturating_add(size);

        while self.total_bytes > max_bytes && self.order.len() > 1 {
            if let Some(victim) = self.order.pop_front()
                && let Some((victim_path, victim_size)) = self.sizes.remove(&victim)
            {
                let _ = fs::remove_file(&victim_path);
                self.total_bytes = self.total_bytes.saturating_sub(victim_size);
                self.evictions = self.evictions.saturating_add(1);
            }
        }
    }
}

/// Bounded local `NVMe` read-through cache wrapping any remote [`ObjectStore`].
#[derive(Debug)]
pub struct DiskCacheObjectStore {
    inner: Arc<dyn ObjectStore>,
    config: DiskCacheConfig,
    index: Mutex<EvictionIndex>,
    hits: AtomicU64,
    misses: AtomicU64,
    bypasses: AtomicU64,
    remote_reads: AtomicU64,
    tmp_seq: AtomicU64,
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
    /// Wraps `inner` with a persistent bounded `NVMe` disk cache at `config.cache_dir`.
    ///
    /// # Errors
    /// Returns an `object_store::Error` if creating the cache directory fails.
    pub fn new(inner: Arc<dyn ObjectStore>, config: DiskCacheConfig) -> OsResult<Self> {
        fs::create_dir_all(&config.cache_dir).map_err(|e| object_store::Error::Generic {
            store: "DiskCacheObjectStore",
            source: Box::new(e),
        })?;
        Ok(Self {
            inner,
            config,
            index: Mutex::new(EvictionIndex::default()),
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

    /// Returns `true` if `path` refers to an immutable content-addressed Warptile data artifact
    /// safe to cache on local `NVMe` (mutable catalog heads, manifests, leases, and staging keys
    /// are strictly bypassed).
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
            || ext.is_some_and(|e| e.eq_ignore_ascii_case("head") || e.eq_ignore_ascii_case("lock"))
        {
            return false;
        }
        ext.is_some_and(|e| {
            [
                "wtl", "wtls", "wsum", "wsums", "wann", "wanns", "blob", "kvp", "col", "ann",
                "wkeyenc", "c4gh", "warp",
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

    fn entry_path(&self, key_hex: &str) -> PathBuf {
        let shard = key_hex.get(..2).unwrap_or("00");
        self.config
            .cache_dir
            .join(shard)
            .join(format!("{key_hex}.cache"))
    }

    fn try_read_cached(&self, key_hex: &str) -> Option<Bytes> {
        let path = self.entry_path(key_hex);
        let data = fs::read(&path).ok()?;
        if let Ok(mut guard) = self.index.lock() {
            let len = u64::try_from(data.len()).unwrap_or(u64::MAX);
            if guard.sizes.contains_key(key_hex) {
                guard.touch(key_hex);
            } else {
                guard.record(key_hex.to_owned(), path, len, self.config.max_bytes);
            }
        }
        Some(Bytes::from(data))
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
                // Allow only encrypted envelope headers (WARPENC1, crypt4gh, WKEYENC1) when strict
                // ciphertext-only capsule caching is requested.
                let is_encrypted = data.starts_with(b"WARPENC1")
                    || data.starts_with(b"crypt4gh")
                    || data.starts_with(b"WKEYENC1");
                if !is_encrypted {
                    return false;
                }
            }
        }
        true
    }

    fn write_atomic(&self, location: &ObjPath, key_hex: &str, data: &[u8]) {
        if !self.can_persist_bytes(location, data) {
            return;
        }
        let target = self.entry_path(key_hex);
        if let Some(parent) = target.parent()
            && fs::create_dir_all(parent).is_err()
        {
            return;
        }
        let seq = self.tmp_seq.fetch_add(1, Ordering::Relaxed);
        let pid = std::process::id();
        let tmp_path = target.with_extension(format!("tmp.{pid}.{seq}"));
        let ok = write_and_sync(&tmp_path, data).and_then(|()| fs::rename(&tmp_path, &target));
        if ok.is_ok() {
            if let Ok(mut guard) = self.index.lock() {
                let len = u64::try_from(data.len()).unwrap_or(u64::MAX);
                guard.record(key_hex.to_owned(), target, len, self.config.max_bytes);
            }
        } else {
            let _ = fs::remove_file(&tmp_path);
        }
    }
}

fn write_and_sync(path: &Path, data: &[u8]) -> std::io::Result<()> {
    let mut f = File::create(path)?;
    f.write_all(data)?;
    f.sync_all()
}

#[async_trait]
impl ObjectStore for DiskCacheObjectStore {
    async fn put_opts(
        &self,
        location: &ObjPath,
        payload: PutPayload,
        opts: PutOptions,
    ) -> OsResult<PutResult> {
        self.inner.put_opts(location, payload, opts).await
    }

    async fn put_multipart_opts(
        &self,
        location: &ObjPath,
        opts: PutMultipartOptions,
    ) -> OsResult<Box<dyn MultipartUpload>> {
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
        if let Some(hit) = self.try_read_cached(&key) {
            self.hits.fetch_add(1, Ordering::Relaxed);
            let len = u64::try_from(hit.len()).unwrap_or(u64::MAX);
            let range = bounded_range.unwrap_or(0..len);
            #[expect(
                clippy::default_trait_access,
                reason = "chrono DateTime type re-exported via ObjectMeta"
            )]
            let meta = ObjectMeta {
                location: location.clone(),
                last_modified: Default::default(),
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
        self.write_atomic(location, &key, &bytes);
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
            if let Some(hit) = self.try_read_cached(&key) {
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
            for ((idx, key), data) in missed_indices.into_iter().zip(missed_keys).zip(fetched) {
                self.write_atomic(location, &key, &data);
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
        self.inner.delete_stream(locations)
    }

    fn list(&self, prefix: Option<&ObjPath>) -> BoxStream<'static, OsResult<ObjectMeta>> {
        self.inner.list(prefix)
    }

    async fn list_with_delimiter(&self, prefix: Option<&ObjPath>) -> OsResult<ListResult> {
        self.inner.list_with_delimiter(prefix).await
    }

    async fn copy_opts(&self, from: &ObjPath, to: &ObjPath, options: CopyOptions) -> OsResult<()> {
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
    use object_store::{ObjectStore as _, ObjectStoreExt as _, PutPayload};

    use super::{DiskCacheConfig, DiskCacheObjectStore};

    #[tokio::test]
    async fn caches_immutable_ranges_evicts_over_cap_and_bypasses_mutable_keys() {
        let dir = tempfile::tempdir().unwrap();
        let mem = Arc::new(InMemory::new());
        let tile = ObjPath::from("data/tiles/w0.wtl");
        let head = ObjPath::from("catalog/head");
        mem.put(
            &tile,
            PutPayload::from_bytes(Bytes::from_static(b"0123456789abcdef")),
        )
        .await
        .unwrap();
        mem.put(&head, PutPayload::from_bytes(Bytes::from_static(b"v1")))
            .await
            .unwrap();

        let cache =
            DiskCacheObjectStore::new(mem.clone(), DiskCacheConfig::new(dir.path(), 12)).unwrap();

        // Cold range read hits remote once.
        let r1 = cache.get_ranges(&tile, &[0..4, 8..12]).await.unwrap();
        assert_eq!(
            r1,
            vec![Bytes::from_static(b"0123"), Bytes::from_static(b"89ab")]
        );
        assert_eq!(cache.stats().remote_reads, 1);

        // Warm range read performs ZERO remote reads!
        let r2 = cache.get_ranges(&tile, &[0..4, 8..12]).await.unwrap();
        assert_eq!(r2, r1);
        assert_eq!(cache.stats().remote_reads, 1);
        assert_eq!(cache.stats().hits, 2);

        // Adding another 8-byte range triggers bounded eviction (8 + 8 > 12).
        let _ = cache.get_range(&tile, 4..12).await.unwrap();
        assert!(cache.stats().cached_bytes <= 12);
        assert!(cache.stats().evictions >= 1);

        // Mutable catalog/head always bypasses disk cache.
        let _ = cache.get(&head).await.unwrap().bytes().await.unwrap();
        mem.put(&head, PutPayload::from_bytes(Bytes::from_static(b"v2")))
            .await
            .unwrap();
        let latest = cache.get(&head).await.unwrap().bytes().await.unwrap();
        assert_eq!(latest, Bytes::from_static(b"v2"));
        assert_eq!(cache.stats().bypasses, 2);
    }

    #[tokio::test]
    async fn ciphertext_only_guard_refuses_plaintext_capsule_on_disk() {
        let dir = tempfile::tempdir().unwrap();
        let mem = Arc::new(InMemory::new());
        let plain_blob = ObjPath::from("data/packs/p0.blob");
        let enc_blob = ObjPath::from("data/packs/p1.blob");
        mem.put(
            &plain_blob,
            PutPayload::from_bytes(Bytes::from_static(b"PLAINTEXT_PATIENT")),
        )
        .await
        .unwrap();
        mem.put(
            &enc_blob,
            PutPayload::from_bytes(Bytes::from_static(b"WARPENC1ciphertext")),
        )
        .await
        .unwrap();

        let mut cfg = DiskCacheConfig::new(dir.path(), 1024);
        cfg.enforce_ciphertext_only_for_capsules = true;
        let cache = DiskCacheObjectStore::new(mem, cfg).unwrap();

        // Plaintext .blob is returned to caller in RAM but NEVER persisted to disk.
        let _ = cache.get(&plain_blob).await.unwrap().bytes().await.unwrap();
        assert_eq!(cache.stats().cached_bytes, 0);

        // Encrypted .blob IS cached on disk as ciphertext.
        let _ = cache.get(&enc_blob).await.unwrap().bytes().await.unwrap();
        assert_eq!(cache.stats().cached_bytes, 18);
    }
}
