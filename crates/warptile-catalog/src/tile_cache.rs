//! Bounded lazy LRU cache for `.wtl` [`SuperTileView<Bytes>`]s, companion `.wtl.col`
//! [`TileAuxData`] sidecars, and `.wtl.ann` [`AlleleAnnotationTable`]s with zero eager
//! object-store reads on catalog open.

use std::collections::{HashMap, VecDeque};
use std::ops::Range;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

use bytes::Bytes;
use object_store::ObjectStore;
use warptile_core::CoreError;
use warptile_stripe::{AlleleAnnotationTable, SuperTileView, TileView};

use crate::manifest::{AnnotationTableRef, StripeStateRef};
use crate::packed::data_id;
use crate::tile_assembled::unite_aux;
use crate::tile_codec::TileAuxData;
use crate::tile_fetch::Fetcher;
use crate::tile_range_cache::{CachedSectionMeta, CachedTilePrefix};

/// Default maximum number of `.wtl` Super-Tiles retained in the LRU cache.
pub const DEFAULT_TILE_CACHE_CAPACITY: usize = 256;
/// Default byte bound of the cached `.wtl` tiles, and separately of the decoded sidecars.
pub const DEFAULT_TILE_CACHE_MAX_BYTES: usize = 1 << 30;
/// Blocks read ahead get one part in this many of the byte bound.
const READ_AHEAD_SHARE: usize = 8;

/// Cached zero-copy `.wtl` view plus its optional decoded `.wtl.col` fidelity sidecar.
#[derive(Debug, Clone)]
pub struct CachedSuperTile {
    /// Zero-copy `Bytes`-backed `.wtl` view, or the union of several.
    pub view: TileView,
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

/// Thread-safe bounded lazy LRU cache of `.wtl` Super-Tiles, `.wtl.col` auxiliary sidecars,
/// `.wtl.ann` annotation tables, and partial-read prefix/section metadata.
#[derive(Debug)]
pub struct LruSuperTileCache {
    fetcher: Fetcher,
    tiles: Mutex<BoundedLru<TileView>>,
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
            fetcher: Fetcher::new(store),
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

    /// Reads the files of a store in the local directory `root` without the detour over the store.
    #[must_use]
    pub(crate) fn with_local_root(mut self, root: Option<PathBuf>) -> Self {
        self.fetcher.local_root = root;
        self
    }

    /// Bounds the cached `.wtl` tiles together with the blocks read ahead, and separately their
    /// decoded sidecars, to `max_bytes`.
    #[must_use]
    pub fn with_max_bytes(mut self, max_bytes: usize) -> Self {
        let ahead = max_bytes / READ_AHEAD_SHARE;
        self.fetcher.ahead.max_bytes = u64::try_from(ahead).unwrap_or(u64::MAX);
        if let Ok(mut g) = self.tiles.lock() {
            g.max_bytes = max_bytes.saturating_sub(ahead);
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

    /// Requests to the object store for tiles, sidecars, summaries and annotation tables since open.
    #[must_use]
    pub fn store_requests(&self) -> u64 {
        self.fetcher.requests()
    }

    /// Returns a full cached `.wtl` view if already resident in RAM without issuing any I/O.
    pub(crate) fn get_cached_view(&self, state_ref: &StripeStateRef) -> Option<TileView> {
        let key = state_ref.data_key();
        self.tiles.lock().ok().and_then(|mut g| g.get(&key))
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

    /// Invalidates everything cached of a tile and its parts.
    pub(crate) fn invalidate_tile(&self, state_ref: &StripeStateRef) {
        for tile in state_ref.tiles().iter() {
            self.invalidate(&tile.object_key);
        }
        if !state_ref.parts.is_empty() {
            self.invalidate(&state_ref.data_key());
        }
    }

    /// Invalidates all cached full-tile, auxiliary, prefix, and section metadata for `object_key`.
    pub fn invalidate(&self, object_key: &str) {
        let object_key = data_id(object_key);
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
        object_key: &str,
        wtl_bytes: Bytes,
        aux: Option<TileAuxData>,
    ) -> Result<CachedSuperTile, CoreError> {
        let view = TileView::from(SuperTileView::open(wtl_bytes)?);
        let object_key = data_id(object_key).to_owned();
        let aux_arc = aux.map(Arc::new);
        self.cache_view(object_key.clone(), &view);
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

    fn cache_view(&self, key: String, view: &TileView) {
        if let Ok(mut guard) = self.tiles.lock() {
            guard.insert_sized(key, view.clone(), view.byte_len());
        }
    }

    fn cache_aux(&self, key: String, aux: &Arc<TileAuxData>) {
        if let Ok(mut guard) = self.aux_cache.lock() {
            guard.insert_sized(key, Arc::clone(aux), aux.approx_bytes());
        }
    }

    fn get_cached_aux(&self, key: &str) -> Option<Arc<TileAuxData>> {
        self.aux_cache.lock().ok().and_then(|mut g| g.get(key))
    }

    /// Lazily loads and CRC-verifies ONLY the `.wtl` tile, or its parts, on cache miss, without
    /// fetching or Zstd-decompressing any companion `.wtl.col` sidecar.
    ///
    /// # Errors
    /// Returns object-store I/O or `.wtl` framing/checksum errors.
    pub fn get_or_load_view(&self, state_ref: &StripeStateRef) -> Result<TileView, CoreError> {
        if let Some(hit) = self.get_cached_view(state_ref) {
            return Ok(hit);
        }
        let view = if state_ref.parts.is_empty() {
            self.tile_fetches.fetch_add(1, Ordering::Relaxed);
            let raw_wtl = self.fetcher.fetch_sync(&state_ref.object_key)?;
            SuperTileView::open(raw_wtl)?.into()
        } else {
            TileView::of_parts(self.load_parts(&state_ref.tiles())?)?
        };
        self.cache_view(state_ref.data_key().into_owned(), &view);
        Ok(view)
    }

    /// The view of a tile without parts.
    pub(crate) fn get_or_load_part(
        &self,
        tile: &StripeStateRef,
    ) -> Result<SuperTileView<Bytes>, CoreError> {
        match self.get_or_load_view(tile)? {
            TileView::Stored(view) => Ok(view),
            TileView::United(_) => Err(CoreError::Codec("a part has parts itself".to_owned())),
        }
    }

    /// Loads tiles at the same time. They are cached only as a part of their union.
    fn load_parts(&self, tiles: &[StripeStateRef]) -> Result<Vec<SuperTileView<Bytes>>, CoreError> {
        let cached = tiles.iter().map(|tile| self.get_cached_view(tile));
        let cached: Vec<Option<TileView>> = cached.collect();
        let missing = tiles.iter().zip(&cached).filter(|(_, c)| c.is_none());
        let missing: Vec<&str> = missing.map(|(t, _)| t.object_key.as_str()).collect();
        let count = u64::try_from(missing.len()).unwrap_or(u64::MAX);
        self.tile_fetches.fetch_add(count, Ordering::Relaxed);
        let mut loaded = self.fetcher.fetch_all_sync(&missing)?.into_iter();
        let mut out = Vec::with_capacity(tiles.len());
        for view in cached {
            match view {
                Some(view) => out.extend_from_slice(view.parts()),
                None => out.extend(loaded.next().map(SuperTileView::open).transpose()?),
            }
        }
        Ok(out)
    }

    /// Lazily loads and CRC-verifies a `.wtl` tile together with its optional `.wtl.col`
    /// [`TileAuxData`], or the union of its parts. When both miss cache, they are fetched at the same
    /// time.
    ///
    /// # Errors
    /// Returns object-store I/O or `.wtl` / `.wtl.col` framing/checksum errors.
    pub fn get_or_load_tile(
        &self,
        state_ref: &StripeStateRef,
    ) -> Result<CachedSuperTile, CoreError> {
        if !state_ref.may_have_aux() {
            let view = self.get_or_load_view(state_ref)?;
            return Ok(CachedSuperTile { view, aux: None });
        }
        let key = state_ref.data_key();
        if let Some(aux) = self.get_cached_aux(&key) {
            let view = self.get_or_load_view(state_ref)?;
            return Ok(CachedSuperTile {
                view,
                aux: Some(aux),
            });
        }
        let tiles = state_ref.tiles();
        let cached = self.get_cached_view(state_ref);
        let aux_keys = tiles.iter().filter_map(|t| t.aux_column_key.as_deref());
        let aux_keys: Vec<&str> = aux_keys.collect();
        let count = u64::try_from(aux_keys.len()).unwrap_or(u64::MAX);
        self.aux_fetches.fetch_add(count, Ordering::Relaxed);
        let (view, raw_aux) = match cached {
            Some(view) => (view, self.fetcher.fetch_all_sync(&aux_keys)?),
            None if state_ref.parts.is_empty() => {
                self.tile_fetches.fetch_add(1, Ordering::Relaxed);
                let mut keys = vec![state_ref.object_key.as_str()];
                keys.extend(aux_keys);
                let mut raw = self.fetcher.fetch_all_sync(&keys)?.into_iter();
                let view = raw.next().map(SuperTileView::open).transpose()?;
                let view = view.ok_or_else(|| CoreError::NotFound(state_ref.object_key.clone()))?;
                (view.into(), raw.collect())
            }
            None => (
                self.get_or_load_view(state_ref)?,
                self.fetcher.fetch_all_sync(&aux_keys)?,
            ),
        };
        let mut decoded = raw_aux
            .iter()
            .map(|raw| TileAuxData::decode_from_detached_column(raw))
            .collect::<Result<Vec<_>, _>>()?
            .into_iter();
        let mut aux_of_parts = tiles.iter().map(|tile| {
            let aux = tile.aux_column_key.as_ref().and_then(|_| decoded.next());
            aux.unwrap_or_default()
        });
        let aux = if state_ref.parts.is_empty() {
            aux_of_parts.next().unwrap_or_default()
        } else {
            unite_aux(state_ref.stripe, &view, aux_of_parts.collect())?
        };
        let aux = Arc::new(aux);
        self.cache_view(key.to_string(), &view);
        self.cache_aux(key.into_owned(), &aux);
        Ok(CachedSuperTile {
            view,
            aux: Some(aux),
        })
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
