//! Bounded lazy LRU cache for `.wtl` [`SuperTileView<Bytes>`]s and `.wtl.ann`
//! [`AlleleAnnotationTable`]s with zero eager object-store reads on catalog open.

use std::collections::{HashMap, VecDeque};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use warptile_core::CoreError;
use warptile_stripe::{AlleleAnnotationTable, SuperTileView};

use crate::frame::store_err;
use crate::manifest::{AnnotationTableRef, StripeStateRef};
use crate::tile_codec::TileAuxData;

/// Default maximum number of `.wtl` Super-Tiles retained in the LRU cache.
pub const DEFAULT_TILE_CACHE_CAPACITY: usize = 256;

/// Cached zero-copy `.wtl` view plus its optional decoded `.wtl.col` fidelity sidecar.
#[derive(Debug, Clone)]
pub struct CachedSuperTile {
    /// Zero-copy `Bytes`-backed `.wtl` view.
    pub view: SuperTileView<Bytes>,
    /// Optional decoded `.wtl.col` auxiliary metadata.
    pub aux: Option<Arc<TileAuxData>>,
}

#[derive(Debug)]
struct BoundedLru<V> {
    capacity: usize,
    order: VecDeque<String>,
    entries: HashMap<String, V>,
}

impl<V: Clone> BoundedLru<V> {
    fn new(capacity: usize) -> Self {
        let cap = capacity.max(1);
        Self {
            capacity: cap,
            order: VecDeque::with_capacity(cap),
            entries: HashMap::with_capacity(cap),
        }
    }

    fn len(&self) -> usize {
        self.entries.len()
    }

    fn get(&mut self, key: &str) -> Option<V> {
        let val = self.entries.get(key)?.clone();
        if self.order.back().is_none_or(|back| back != key) {
            self.order.retain(|k| k != key);
            self.order.push_back(key.to_owned());
        }
        Some(val)
    }

    fn insert(&mut self, key: String, value: V) {
        if self.entries.contains_key(&key) {
            self.order.retain(|k| k != &key);
        } else if self.entries.len() >= self.capacity
            && let Some(evicted) = self.order.pop_front()
        {
            self.entries.remove(&evicted);
        }
        self.order.push_back(key.clone());
        self.entries.insert(key, value);
    }

    fn clear(&mut self) {
        self.order.clear();
        self.entries.clear();
    }
}

struct FetchRequest {
    key: String,
    reply: mpsc::SyncSender<Result<Bytes, CoreError>>,
}

/// Dedicated background I/O bridge executing `ObjectStore::get` safely on its own lightweight
/// single-threaded Tokio reactor so synchronous queries (`query_locus_an`) lazy-load `.wtl` objects
/// on cache miss without blocking or panicking inside caller `current_thread` Tokio runtimes.
struct BackgroundFetcher {
    tx: mpsc::Sender<FetchRequest>,
}

impl std::fmt::Debug for BackgroundFetcher {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BackgroundFetcher").finish_non_exhaustive()
    }
}

impl BackgroundFetcher {
    fn spawn(store: Arc<dyn ObjectStore>) -> Self {
        let (tx, rx) = mpsc::channel::<FetchRequest>();
        thread::spawn(move || {
            let Ok(rt) = tokio::runtime::Builder::new_current_thread()
                .enable_all()
                .build()
            else {
                return;
            };
            while let Ok(req) = rx.recv() {
                let res = rt.block_on(async {
                    let get_res = store
                        .get(&Path::from(req.key.as_str()))
                        .await
                        .map_err(|e| store_err(&e))?;
                    get_res.bytes().await.map_err(|e| store_err(&e))
                });
                let _ = req.reply.send(res);
            }
        });
        Self { tx }
    }

    fn fetch_sync(&self, key: &str) -> Result<Bytes, CoreError> {
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest {
                key: key.to_owned(),
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }
}

/// Thread-safe bounded lazy LRU cache of `.wtl` Super-Tiles and `.wtl.ann` annotation tables.
#[derive(Debug)]
pub struct LruSuperTileCache {
    fetcher: BackgroundFetcher,
    tiles: Mutex<BoundedLru<CachedSuperTile>>,
    annotations: Mutex<BoundedLru<Arc<AlleleAnnotationTable>>>,
    tile_fetches: AtomicU64,
    ann_fetches: AtomicU64,
}

impl LruSuperTileCache {
    /// Creates an empty lazy cache over `store` bounded to `capacity` `.wtl` entries.
    #[must_use]
    pub fn new(store: Arc<dyn ObjectStore>, capacity: usize) -> Self {
        let cap = capacity.max(1);
        Self {
            fetcher: BackgroundFetcher::spawn(store),
            tiles: Mutex::new(BoundedLru::new(cap)),
            annotations: Mutex::new(BoundedLru::new(cap)),
            tile_fetches: AtomicU64::new(0),
            ann_fetches: AtomicU64::new(0),
        }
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

    /// Number of cold `.wtl.ann` object-store `GET` requests performed since open.
    #[must_use]
    pub fn cold_annotation_fetches(&self) -> u64 {
        self.ann_fetches.load(Ordering::Relaxed)
    }

    /// Inserts a freshly encoded `.wtl` buffer directly into the cache (avoiding a re-read).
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
        let entry = CachedSuperTile {
            view,
            aux: aux.map(Arc::new),
        };
        if let Ok(mut guard) = self.tiles.lock() {
            guard.insert(object_key, entry.clone());
        }
        Ok(entry)
    }

    /// Inserts a freshly built `.wtl.ann` [`AlleleAnnotationTable`] into the cache.
    pub fn put_annotation(&self, object_key: String, table: Arc<AlleleAnnotationTable>) {
        if let Ok(mut guard) = self.annotations.lock() {
            guard.insert(object_key, table);
        }
    }

    /// Clears all cached `.wtl` and `.wtl.ann` entries.
    pub fn clear(&self) {
        if let Ok(mut g) = self.tiles.lock() {
            g.clear();
        }
        if let Ok(mut g) = self.annotations.lock() {
            g.clear();
        }
    }

    /// Lazily loads and CRC-verifies a `.wtl` [`SuperTileView<Bytes>`] on cache miss.
    ///
    /// # Errors
    /// Returns object-store I/O or `.wtl` framing/checksum errors.
    pub fn get_or_load_tile(
        &self,
        state_ref: &StripeStateRef,
    ) -> Result<CachedSuperTile, CoreError> {
        if let Ok(mut guard) = self.tiles.lock()
            && let Some(hit) = guard.get(&state_ref.object_key)
        {
            return Ok(hit);
        }
        self.tile_fetches.fetch_add(1, Ordering::Relaxed);
        let raw_wtl = self.fetcher.fetch_sync(&state_ref.object_key)?;
        let view = SuperTileView::open(raw_wtl)?;
        let aux = if let Some(aux_key) = &state_ref.aux_column_key {
            let raw_aux = self.fetcher.fetch_sync(aux_key)?;
            Some(Arc::new(TileAuxData::decode_from_detached_column(
                &raw_aux,
            )?))
        } else {
            None
        };
        let loaded = CachedSuperTile { view, aux };
        if let Ok(mut guard) = self.tiles.lock() {
            guard.insert(state_ref.object_key.clone(), loaded.clone());
        }
        Ok(loaded)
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
