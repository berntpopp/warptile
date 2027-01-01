//! Lazy V9 window cache, manifest-change invalidation (`H6`), shared tile cache/vectors (`M2`),
//! and single-flight true-LRU eviction (`M3`) for [`crate::BeaconService`].

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use warptile_core::duo::ConsentMask;
use warptile_core::{CoreError, SnapshotSeq, SubjectStripeId, WindowId};

use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::query_lazy::count_active_in_vectors;

/// Maximum number of lazily hydrated V9 single-window engines cached in RAM by `BeaconService`.
pub(super) const MAX_LAZY_BEACON_WINDOWS: usize = 64;

struct CachedWindow {
    engine: Arc<WarptileEngine>,
    last_used: u64,
}

struct LazyInner {
    root: Arc<WarptileEngine>,
    seq: SnapshotSeq,
    vectors: Option<Arc<BTreeMap<SubjectStripeId, StripeMvccVector>>>,
    windows: BTreeMap<WindowId, CachedWindow>,
    inflight: BTreeMap<WindowId, Arc<tokio::sync::Mutex<()>>>,
    clock: u64,
}

/// Manages manifest refresh, shared vectors, and true-LRU single-flight window hydration for a
/// lazy V9 [`crate::BeaconService`].
pub(super) struct LazyBeaconCache {
    state: Mutex<LazyInner>,
    /// Serializes manifest refresh transitions so concurrent readers never observe split snapshots.
    refresh_lock: tokio::sync::Mutex<()>,
}

impl LazyBeaconCache {
    pub(super) fn new(root: Arc<WarptileEngine>) -> Self {
        let seq = root.current_snapshot().seq;
        Self {
            state: Mutex::new(LazyInner {
                root,
                seq,
                vectors: None,
                windows: BTreeMap::new(),
                inflight: BTreeMap::new(),
                clock: 0,
            }),
            refresh_lock: tokio::sync::Mutex::new(()),
        }
    }

    /// Checks whether a newer manifest snapshot has been committed (commit, GDPR erasure, or
    /// cleanup) and, if so, reopens the root engine and invalidates all cached windows/vectors
    /// (`H6`).
    pub(super) async fn refresh_if_stale(&self) -> Result<Arc<WarptileEngine>, CoreError> {
        let (root, seq) = {
            let guard = self
                .state
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            (Arc::clone(&guard.root), guard.seq)
        };
        let latest = root.latest_manifest_seq().await?;
        if latest.is_none_or(|s| s == seq) {
            return Ok(root);
        }
        let _refresh_guard = self.refresh_lock.lock().await;
        // Re-check under refresh lock in case another task already refreshed.
        let (cur_root, cur_seq) = {
            let guard = self
                .state
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            (Arc::clone(&guard.root), guard.seq)
        };
        let latest = cur_root.latest_manifest_seq().await?;
        if latest.is_none_or(|s| s == cur_seq) {
            return Ok(cur_root);
        }
        let fresh = Arc::new(cur_root.reopen_lazy_root().await?);
        let fresh_seq = fresh.current_snapshot().seq;
        let mut guard = self
            .state
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        guard.root = Arc::clone(&fresh);
        guard.seq = fresh_seq;
        guard.vectors = None;
        guard.windows.clear();
        guard.inflight.clear();
        Ok(fresh)
    }

    /// Loads or returns cached active subject vectors for the exact snapshot of `root` (`M1`/`M2`).
    async fn shared_vectors(
        &self,
        root: &Arc<WarptileEngine>,
    ) -> Result<Arc<BTreeMap<SubjectStripeId, StripeMvccVector>>, CoreError> {
        let root_seq = root.current_snapshot().seq;
        {
            let guard = self
                .state
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            if guard.seq == root_seq
                && let Some(ref vecs) = guard.vectors
            {
                return Ok(Arc::clone(vecs));
            }
        }
        let loaded = Arc::new(root.load_vectors_lazy().await?);
        let mut guard = self
            .state
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if guard.seq == root_seq {
            guard.vectors = Some(Arc::clone(&loaded));
        }
        Ok(loaded)
    }

    /// Counts distinct active (and `permitted`) subjects for the latest snapshot using cached `Vectors` (`0` tile
    /// reads).
    pub(super) async fn count_active_subjects(
        &self,
        permitted: Option<&ConsentMask>,
    ) -> Result<u64, CoreError> {
        let root = self.refresh_if_stale().await?;
        if !root.is_lazy_readonly() {
            return Ok(count_active_in_vectors(&root.vectors, permitted));
        }
        let vectors = self.shared_vectors(&root).await?;
        Ok(count_active_in_vectors(&vectors, permitted))
    }

    /// Returns a hydrated single-window engine for `window` using true LRU eviction and
    /// per-window single-flight deduplication (`M2` + `M3` + `H6`).
    pub(super) async fn get_or_hydrate_window(
        &self,
        window: WindowId,
    ) -> Result<Arc<WarptileEngine>, CoreError> {
        let root = self.refresh_if_stale().await?;
        if !root.is_lazy_readonly() {
            return Ok(root);
        }
        let expected_seq = root.current_snapshot().seq;
        // Fast path: LRU hit.
        if let Some(hit) = self.lookup_hit(window, expected_seq) {
            return Ok(hit);
        }
        // Single-flight per-window lock so concurrent misses for the same window hydrate once.
        let flight = {
            let mut guard = self
                .state
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            Arc::clone(
                guard
                    .inflight
                    .entry(window)
                    .or_insert_with(|| Arc::new(tokio::sync::Mutex::new(()))),
            )
        };
        let _flight_guard = flight.lock().await;
        if let Some(hit) = self.lookup_hit(window, expected_seq) {
            return Ok(hit);
        }
        let vectors = self.shared_vectors(&root).await?;
        let hydrated = Arc::new(
            root.hydrate_single_window_shared(window, Some(&vectors))
                .await?,
        );
        let mut guard = self
            .state
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if guard.seq == expected_seq {
            if guard.windows.len() >= MAX_LAZY_BEACON_WINDOWS
                && !guard.windows.contains_key(&window)
                && let Some(lru_win) = guard
                    .windows
                    .iter()
                    .min_by_key(|(_, entry)| entry.last_used)
                    .map(|(&w, _)| w)
            {
                guard.windows.remove(&lru_win);
                guard.inflight.remove(&lru_win);
            }
            guard.clock = guard.clock.saturating_add(1);
            let tick = guard.clock;
            guard.windows.insert(
                window,
                CachedWindow {
                    engine: Arc::clone(&hydrated),
                    last_used: tick,
                },
            );
        }
        Ok(hydrated)
    }

    fn lookup_hit(
        &self,
        window: WindowId,
        expected_seq: SnapshotSeq,
    ) -> Option<Arc<WarptileEngine>> {
        let mut guard = self
            .state
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if guard.seq != expected_seq {
            return None;
        }
        if !guard.windows.contains_key(&window) {
            return None;
        }
        guard.clock = guard.clock.saturating_add(1);
        let tick = guard.clock;
        if let Some(entry) = guard.windows.get_mut(&window) {
            entry.last_used = tick;
            return Some(Arc::clone(&entry.engine));
        }
        None
    }

    /// Returns the number of cached lazy windows (for tests and telemetry).
    #[must_use]
    pub(super) fn cached_window_count(&self) -> usize {
        self.state
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .windows
            .len()
    }
}
