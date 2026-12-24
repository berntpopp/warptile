//! Bounded lazy LRU cache for `.wtl` [`SuperTileView<Bytes>`]s, companion `.wtl.col`
//! [`TileAuxData`] sidecars, and `.wtl.ann` [`AlleleAnnotationTable`]s with zero eager
//! object-store reads on catalog open.

use std::collections::{HashMap, VecDeque};
use std::ops::Range;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use tokio::sync::mpsc as tokio_mpsc;
use warptile_core::CoreError;
use warptile_stripe::{AlleleAnnotationTable, SuperTileView};

use crate::frame::store_err;
use crate::manifest::{AnnotationTableRef, StripeStateRef};
use crate::tile_codec::TileAuxData;
use crate::tile_range_cache::{CachedSectionMeta, CachedTilePrefix};

/// Default maximum number of `.wtl` Super-Tiles retained in the LRU cache.
pub const DEFAULT_TILE_CACHE_CAPACITY: usize = 256;
/// Default byte bound of the cached `.wtl` tiles, and separately of the decoded sidecars.
pub const DEFAULT_TILE_CACHE_MAX_BYTES: usize = 1 << 30;

/// Cached zero-copy `.wtl` view plus its optional decoded `.wtl.col` fidelity sidecar.
#[derive(Debug, Clone)]
pub struct CachedSuperTile {
    /// Zero-copy `Bytes`-backed `.wtl` view.
    pub view: SuperTileView<Bytes>,
    /// Optional decoded `.wtl.col` auxiliary metadata.
    pub aux: Option<Arc<TileAuxData>>,
}

#[derive(Debug)]
pub(crate) struct BoundedLru<V> {
    capacity: usize,
    max_bytes: usize,
    bytes: usize,
    order: VecDeque<String>,
    /// Values with the byte size they were inserted with.
    entries: HashMap<String, (V, usize)>,
}

impl<V: Clone> BoundedLru<V> {
    pub(crate) fn new(capacity: usize) -> Self {
        let cap = capacity.max(1);
        Self {
            capacity: cap,
            max_bytes: usize::MAX,
            bytes: 0,
            order: VecDeque::with_capacity(cap),
            entries: HashMap::with_capacity(cap),
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.entries.len()
    }

    pub(crate) fn get(&mut self, key: &str) -> Option<V> {
        let val = self.entries.get(key)?.0.clone();
        if self.order.back().is_none_or(|back| back != key) {
            self.order.retain(|k| k != key);
            self.order.push_back(key.to_owned());
        }
        Some(val)
    }

    pub(crate) fn insert(&mut self, key: String, value: V) {
        self.insert_sized(key, value, 0);
    }

    /// Inserts `value`, then evicts the least recently used entries until both the count and the
    /// byte bound hold. The new entry itself always stays, even if it alone exceeds the bound.
    pub(crate) fn insert_sized(&mut self, key: String, value: V, bytes: usize) {
        self.remove(&key);
        self.order.push_back(key.clone());
        self.entries.insert(key, (value, bytes));
        self.bytes = self.bytes.saturating_add(bytes);
        while self.entries.len() > 1
            && (self.entries.len() > self.capacity || self.bytes > self.max_bytes)
            && let Some(evicted) = self.order.pop_front()
        {
            self.forget(&evicted);
        }
    }

    fn forget(&mut self, key: &str) -> bool {
        let Some((_, bytes)) = self.entries.remove(key) else {
            return false;
        };
        self.bytes = self.bytes.saturating_sub(bytes);
        true
    }

    pub(crate) fn remove(&mut self, key: &str) {
        if self.forget(key) {
            self.order.retain(|k| k != key);
        }
    }

    pub(crate) fn remove_prefix(&mut self, prefix: &str) {
        let doomed: Vec<String> = self
            .entries
            .keys()
            .filter(|k| k.starts_with(prefix))
            .cloned()
            .collect();
        for key in doomed {
            self.remove(&key);
        }
    }

    pub(crate) fn clear(&mut self) {
        self.order.clear();
        self.entries.clear();
        self.bytes = 0;
    }
}

enum FetchRequest {
    Single {
        key: String,
        reply: mpsc::SyncSender<Result<Bytes, CoreError>>,
    },
    Pair {
        key_a: String,
        key_b: String,
        reply: mpsc::SyncSender<Result<(Bytes, Bytes), CoreError>>,
    },
    Range {
        key: String,
        range: Range<u64>,
        reply: mpsc::SyncSender<Result<Bytes, CoreError>>,
    },
    Ranges {
        key: String,
        ranges: Vec<Range<u64>>,
        reply: mpsc::SyncSender<Result<Vec<Bytes>, CoreError>>,
    },
}

async fn fetch_object(store: &Arc<dyn ObjectStore>, key: &str) -> Result<Bytes, CoreError> {
    let get_res = store
        .get(&Path::from(key))
        .await
        .map_err(|e| store_err(&e))?;
    get_res.bytes().await.map_err(|e| store_err(&e))
}

async fn fetch_range(
    store: &Arc<dyn ObjectStore>,
    key: &str,
    range: Range<u64>,
) -> Result<Bytes, CoreError> {
    store
        .get_range(&Path::from(key), range)
        .await
        .map_err(|e| store_err(&e))
}

async fn fetch_ranges(
    store: &Arc<dyn ObjectStore>,
    key: &str,
    ranges: &[Range<u64>],
) -> Result<Vec<Bytes>, CoreError> {
    store
        .get_ranges(&Path::from(key), ranges)
        .await
        .map_err(|e| store_err(&e))
}

/// Dedicated background I/O bridge executing `ObjectStore::get`, `get_range`, and `get_ranges`
/// safely on its own lightweight single-threaded Tokio reactor so synchronous queries
/// (`query_locus_an`, `query_region_summary`) lazy-load `.wtl` objects concurrently on cache miss
/// without blocking or panicking inside caller `current_thread` Tokio runtimes.
struct BackgroundFetcher {
    tx: tokio_mpsc::UnboundedSender<FetchRequest>,
}

impl std::fmt::Debug for BackgroundFetcher {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BackgroundFetcher").finish_non_exhaustive()
    }
}

impl BackgroundFetcher {
    fn spawn(store: Arc<dyn ObjectStore>) -> Self {
        let (tx, mut rx) = tokio_mpsc::unbounded_channel::<FetchRequest>();
        thread::spawn(move || {
            let Ok(rt) = tokio::runtime::Builder::new_current_thread()
                .enable_all()
                .build()
            else {
                return;
            };
            rt.block_on(async move {
                while let Some(req) = rx.recv().await {
                    let store = Arc::clone(&store);
                    tokio::spawn(async move {
                        match req {
                            FetchRequest::Single { key, reply } => {
                                let res = fetch_object(&store, &key).await;
                                let _ = reply.send(res);
                            }
                            FetchRequest::Pair {
                                key_a,
                                key_b,
                                reply,
                            } => {
                                let res = tokio::try_join!(
                                    fetch_object(&store, &key_a),
                                    fetch_object(&store, &key_b),
                                );
                                let _ = reply.send(res);
                            }
                            FetchRequest::Range { key, range, reply } => {
                                let res = fetch_range(&store, &key, range).await;
                                let _ = reply.send(res);
                            }
                            FetchRequest::Ranges { key, ranges, reply } => {
                                let res = fetch_ranges(&store, &key, &ranges).await;
                                let _ = reply.send(res);
                            }
                        }
                    });
                }
            });
        });
        Self { tx }
    }

    fn fetch_sync(&self, key: &str) -> Result<Bytes, CoreError> {
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest::Single {
                key: key.to_owned(),
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }

    fn fetch_pair_sync(&self, key_a: &str, key_b: &str) -> Result<(Bytes, Bytes), CoreError> {
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest::Pair {
                key_a: key_a.to_owned(),
                key_b: key_b.to_owned(),
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }

    fn fetch_range_sync(&self, key: &str, range: Range<u64>) -> Result<Bytes, CoreError> {
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest::Range {
                key: key.to_owned(),
                range,
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }

    fn fetch_ranges_sync(
        &self,
        key: &str,
        ranges: Vec<Range<u64>>,
    ) -> Result<Vec<Bytes>, CoreError> {
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest::Ranges {
                key: key.to_owned(),
                ranges,
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }
}

/// Thread-safe bounded lazy LRU cache of `.wtl` Super-Tiles, `.wtl.col` auxiliary sidecars,
/// `.wtl.ann` annotation tables, and partial-read prefix/section metadata.
#[derive(Debug)]
pub struct LruSuperTileCache {
    fetcher: BackgroundFetcher,
    tiles: Mutex<BoundedLru<SuperTileView<Bytes>>>,
    aux_cache: Mutex<BoundedLru<Arc<TileAuxData>>>,
    annotations: Mutex<BoundedLru<Arc<AlleleAnnotationTable>>>,
    pub(crate) prefix_cache: Mutex<BoundedLru<Arc<CachedTilePrefix>>>,
    pub(crate) section_meta_cache: Mutex<BoundedLru<Arc<CachedSectionMeta>>>,
    tile_fetches: AtomicU64,
    aux_fetches: AtomicU64,
    ann_fetches: AtomicU64,
    range_requests: AtomicU64,
    range_bytes_fetched: AtomicU64,
}

impl LruSuperTileCache {
    /// Creates an empty lazy cache over `store` bounded to `capacity` `.wtl` entries.
    #[must_use]
    pub fn new(store: Arc<dyn ObjectStore>, capacity: usize) -> Self {
        let cap = capacity.max(1);
        Self {
            fetcher: BackgroundFetcher::spawn(store),
            tiles: Mutex::new(BoundedLru::new(cap)),
            aux_cache: Mutex::new(BoundedLru::new(cap)),
            annotations: Mutex::new(BoundedLru::new(cap)),
            prefix_cache: Mutex::new(BoundedLru::new(cap.saturating_mul(2))),
            section_meta_cache: Mutex::new(BoundedLru::new(cap.saturating_mul(4))),
            tile_fetches: AtomicU64::new(0),
            aux_fetches: AtomicU64::new(0),
            ann_fetches: AtomicU64::new(0),
            range_requests: AtomicU64::new(0),
            range_bytes_fetched: AtomicU64::new(0),
        }
    }

    /// Bounds the cached `.wtl` tiles, and separately their decoded sidecars, to `max_bytes`.
    #[must_use]
    pub fn with_max_bytes(self, max_bytes: usize) -> Self {
        if let Ok(mut g) = self.tiles.lock() {
            g.max_bytes = max_bytes;
        }
        if let Ok(mut g) = self.aux_cache.lock() {
            g.max_bytes = max_bytes;
        }
        self
    }

    /// Number of `.wtl` Super-Tiles currently resident in the LRU cache.
    #[must_use]
    pub fn cached_tile_count(&self) -> usize {
        self.tiles.lock().map_or(0, |g| g.len())
    }

    /// Number of cold `.wtl` object-store `GET` requests performed since open.
    #[must_use]
    pub fn cold_tile_fetches(&self) -> u64 {
        self.tile_fetches.load(Ordering::Relaxed)
    }

    /// Number of cold `.wtl.col` auxiliary sidecar `GET` requests performed since open.
    #[must_use]
    pub fn cold_aux_fetches(&self) -> u64 {
        self.aux_fetches.load(Ordering::Relaxed)
    }

    /// Number of cold `.wtl.ann` object-store `GET` requests performed since open.
    #[must_use]
    pub fn cold_annotation_fetches(&self) -> u64 {
        self.ann_fetches.load(Ordering::Relaxed)
    }

    /// Partial `GetRange` telemetry counters `(range_requests, range_bytes_fetched)` since open.
    #[must_use]
    pub fn range_fetch_stats(&self) -> (u64, u64) {
        (
            self.range_requests.load(Ordering::Relaxed),
            self.range_bytes_fetched.load(Ordering::Relaxed),
        )
    }

    /// Returns a full cached `.wtl` view if already resident in RAM without issuing any I/O.
    pub(crate) fn get_cached_view(&self, object_key: &str) -> Option<SuperTileView<Bytes>> {
        self.tiles.lock().ok().and_then(|mut g| g.get(object_key))
    }

    pub(crate) fn fetch_range_tracked(
        &self,
        key: &str,
        range: Range<u64>,
    ) -> Result<Bytes, CoreError> {
        if range.start >= range.end {
            return Ok(Bytes::new());
        }
        let bytes = self.fetcher.fetch_range_sync(key, range)?;
        self.range_requests.fetch_add(1, Ordering::Relaxed);
        self.range_bytes_fetched.fetch_add(
            u64::try_from(bytes.len()).unwrap_or(u64::MAX),
            Ordering::Relaxed,
        );
        Ok(bytes)
    }

    pub(crate) fn fetch_ranges_tracked(
        &self,
        key: &str,
        ranges: Vec<Range<u64>>,
    ) -> Result<Vec<Bytes>, CoreError> {
        if ranges.is_empty() {
            return Ok(Vec::new());
        }
        let chunks = self.fetcher.fetch_ranges_sync(key, ranges)?;
        self.range_requests.fetch_add(1, Ordering::Relaxed);
        let total_bytes: u64 = chunks
            .iter()
            .map(|c| u64::try_from(c.len()).unwrap_or(u64::MAX))
            .sum();
        self.range_bytes_fetched
            .fetch_add(total_bytes, Ordering::Relaxed);
        Ok(chunks)
    }

    /// Invalidates all cached full-tile, auxiliary, prefix, and section metadata for `object_key`.
    pub fn invalidate(&self, object_key: &str) {
        if let Ok(mut g) = self.tiles.lock() {
            g.remove(object_key);
        }
        if let Ok(mut g) = self.aux_cache.lock() {
            g.remove(object_key);
        }
        if let Ok(mut g) = self.prefix_cache.lock() {
            g.remove(object_key);
        }
        let sec_prefix = format!("{object_key}:");
        if let Ok(mut g) = self.section_meta_cache.lock() {
            g.remove_prefix(&sec_prefix);
        }
    }

    /// Inserts a freshly encoded `.wtl` buffer (and optional `.wtl.col` sidecar) directly into
    /// the cache, avoiding an immediate object-store re-read.
    ///
    /// # Errors
    /// Returns `.wtl` header/CRC verification errors.
    pub fn put_encoded_tile(
        &self,
        object_key: String,
        wtl_bytes: Bytes,
        aux: Option<TileAuxData>,
    ) -> Result<CachedSuperTile, CoreError> {
        let view = SuperTileView::open(wtl_bytes)?;
        let aux_arc = aux.map(Arc::new);
        if let Ok(mut guard) = self.tiles.lock() {
            guard.insert_sized(object_key.clone(), view.clone(), view.as_bytes().len());
        }
        if let Some(a) = &aux_arc
            && let Ok(mut guard) = self.aux_cache.lock()
        {
            guard.insert_sized(object_key, Arc::clone(a), a.approx_bytes());
        }
        Ok(CachedSuperTile { view, aux: aux_arc })
    }

    /// Inserts a freshly built `.wtl.ann` [`AlleleAnnotationTable`] into the cache.
    pub fn put_annotation(&self, object_key: String, table: Arc<AlleleAnnotationTable>) {
        if let Ok(mut guard) = self.annotations.lock() {
            guard.insert(object_key, table);
        }
    }

    /// Clears all cached `.wtl`, `.wtl.col`, `.wtl.ann`, and partial-range metadata entries.
    pub fn clear(&self) {
        if let Ok(mut g) = self.tiles.lock() {
            g.clear();
        }
        if let Ok(mut g) = self.aux_cache.lock() {
            g.clear();
        }
        if let Ok(mut g) = self.annotations.lock() {
            g.clear();
        }
        if let Ok(mut g) = self.prefix_cache.lock() {
            g.clear();
        }
        if let Ok(mut g) = self.section_meta_cache.lock() {
            g.clear();
        }
    }

    /// Lazily loads and CRC-verifies ONLY the `.wtl` [`SuperTileView<Bytes>`] on cache miss,
    /// without fetching or Zstd-decompressing any companion `.wtl.col` sidecar.
    ///
    /// # Errors
    /// Returns object-store I/O or `.wtl` framing/checksum errors.
    pub fn get_or_load_view(
        &self,
        state_ref: &StripeStateRef,
    ) -> Result<SuperTileView<Bytes>, CoreError> {
        if let Ok(mut guard) = self.tiles.lock()
            && let Some(hit) = guard.get(&state_ref.object_key)
        {
            return Ok(hit);
        }
        self.tile_fetches.fetch_add(1, Ordering::Relaxed);
        let raw_wtl = self.fetcher.fetch_sync(&state_ref.object_key)?;
        let view = SuperTileView::open(raw_wtl)?;
        if let Ok(mut guard) = self.tiles.lock() {
            guard.insert_sized(
                state_ref.object_key.clone(),
                view.clone(),
                view.as_bytes().len(),
            );
        }
        Ok(view)
    }

    /// Lazily loads and CRC-verifies a `.wtl` [`SuperTileView<Bytes>`] together with its optional
    /// `.wtl.col` [`TileAuxData`]. When both miss cache, `.wtl` and `.wtl.col` are fetched
    /// concurrently via `tokio::try_join!`.
    ///
    /// # Errors
    /// Returns object-store I/O or `.wtl` / `.wtl.col` framing/checksum errors.
    pub fn get_or_load_tile(
        &self,
        state_ref: &StripeStateRef,
    ) -> Result<CachedSuperTile, CoreError> {
        let cached_view = self
            .tiles
            .lock()
            .ok()
            .and_then(|mut g| g.get(&state_ref.object_key));
        let Some(aux_key) = &state_ref.aux_column_key else {
            let view = match cached_view {
                Some(v) => v,
                None => self.get_or_load_view(state_ref)?,
            };
            return Ok(CachedSuperTile { view, aux: None });
        };

        let cached_aux = self
            .aux_cache
            .lock()
            .ok()
            .and_then(|mut g| g.get(&state_ref.object_key));

        match (cached_view, cached_aux) {
            (Some(view), Some(aux)) => Ok(CachedSuperTile {
                view,
                aux: Some(aux),
            }),
            (Some(view), None) => {
                self.aux_fetches.fetch_add(1, Ordering::Relaxed);
                let raw_aux = self.fetcher.fetch_sync(aux_key)?;
                let aux = Arc::new(TileAuxData::decode_from_detached_column(&raw_aux)?);
                if let Ok(mut guard) = self.aux_cache.lock() {
                    guard.insert_sized(
                        state_ref.object_key.clone(),
                        Arc::clone(&aux),
                        aux.approx_bytes(),
                    );
                }
                Ok(CachedSuperTile {
                    view,
                    aux: Some(aux),
                })
            }
            (None, Some(aux)) => {
                let view = self.get_or_load_view(state_ref)?;
                Ok(CachedSuperTile {
                    view,
                    aux: Some(aux),
                })
            }
            (None, None) => {
                self.tile_fetches.fetch_add(1, Ordering::Relaxed);
                self.aux_fetches.fetch_add(1, Ordering::Relaxed);
                let (raw_wtl, raw_aux) = self
                    .fetcher
                    .fetch_pair_sync(&state_ref.object_key, aux_key)?;
                let view = SuperTileView::open(raw_wtl)?;
                let aux = Arc::new(TileAuxData::decode_from_detached_column(&raw_aux)?);
                if let Ok(mut guard) = self.tiles.lock() {
                    guard.insert_sized(
                        state_ref.object_key.clone(),
                        view.clone(),
                        view.as_bytes().len(),
                    );
                }
                if let Ok(mut guard) = self.aux_cache.lock() {
                    guard.insert_sized(
                        state_ref.object_key.clone(),
                        Arc::clone(&aux),
                        aux.approx_bytes(),
                    );
                }
                Ok(CachedSuperTile {
                    view,
                    aux: Some(aux),
                })
            }
        }
    }

    /// Lazily loads and CRC-verifies a `.wtl.ann` [`AlleleAnnotationTable`] on cache miss.
    ///
    /// # Errors
    /// Returns object-store I/O or `.wtl.ann` framing/checksum errors.
    pub fn get_or_load_annotation(
        &self,
        ann_ref: &AnnotationTableRef,
    ) -> Result<Arc<AlleleAnnotationTable>, CoreError> {
        if let Ok(mut guard) = self.annotations.lock()
            && let Some(hit) = guard.get(&ann_ref.object_key)
        {
            return Ok(hit);
        }
        self.ann_fetches.fetch_add(1, Ordering::Relaxed);
        let raw = self.fetcher.fetch_sync(&ann_ref.object_key)?;
        let table = Arc::new(AlleleAnnotationTable::decode(&raw)?);
        if let Ok(mut guard) = self.annotations.lock() {
            guard.insert(ann_ref.object_key.clone(), Arc::clone(&table));
        }
        Ok(table)
    }
}

#[cfg(test)]
mod tests {
    use super::BoundedLru;

    #[test]
    fn lru_is_bounded_by_bytes_and_count() {
        let mut lru = BoundedLru::new(3);
        lru.max_bytes = 100;
        lru.insert_sized("a".to_owned(), 1, 40);
        lru.insert_sized("b".to_owned(), 2, 40);
        assert_eq!(lru.get("a"), Some(1));
        lru.insert_sized("c".to_owned(), 3, 40);
        assert_eq!((lru.get("b"), lru.bytes), (None, 80));
        // Replacing an entry does not count it twice.
        lru.insert_sized("c".to_owned(), 4, 50);
        assert_eq!((lru.len(), lru.bytes), (2, 90));
        lru.insert_sized("huge".to_owned(), 5, 500);
        assert_eq!((lru.len(), lru.get("huge")), (1, Some(5)));
        lru.remove("huge");
        for key in ["d", "e", "f", "g"] {
            lru.insert(key.to_owned(), 0);
        }
        assert_eq!((lru.len(), lru.bytes, lru.get("d")), (3, 0, None));
    }
}
