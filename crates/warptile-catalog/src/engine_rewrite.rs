//! Rewrites the tiles of a stripe window by window, for compaction and for erasure.
//!
//! A decoded window takes many times its stored size, so only a few are decoded at a time, and a new
//! tile leaves memory as soon as it is stored.

use std::collections::BTreeMap;
use std::sync::Arc;

use bytes::Bytes;
use object_store::ObjectStore;
use tokio::sync::{Semaphore, oneshot};
use warptile_core::{CoreError, SubjectStripeId, WindowId};
use warptile_stripe::SuperTile;

use crate::engine::{DATA_PREFIX, WarptileEngine, fetch};
use crate::frame::{MAX_CONCURRENT_IO, fresh_object_uid, len_u64, put_create_bytes, run_bounded};
use crate::manifest::StripeStateRef;
use crate::tile_assembled::AssembledTile;
use crate::tile_codec::{TileAuxData, fresh_wtl_object_key};

/// One window of a stripe before the rewrite.
pub(crate) struct StoredWindow {
    pub(crate) window: WindowId,
    /// Bytes of the `.wtl` tile and of its `.wtl.col` sidecar. Parts are united.
    pub(crate) tile: Option<TileBytes>,
}

type TileBytes = (Bytes, Option<Bytes>);

/// The tile with the data of all `parts`, if there are any.
fn one_tile(
    mut parts: Vec<TileBytes>,
    stripe: SubjectStripeId,
    generation: u64,
    has_aux: bool,
) -> Result<Option<TileBytes>, CoreError> {
    if parts.len() < 2 {
        return Ok(parts.pop());
    }
    let decode = |(wtl, aux): TileBytes| {
        let aux = aux.map(|raw| TileAuxData::decode_from_detached_column(&raw));
        Ok::<_, CoreError>(AssembledTile {
            stripe,
            tile: SuperTile::decode_wire(&wtl)?,
            aux: has_aux.then_some(aux.transpose()?.unwrap_or_default()),
            planes: BTreeMap::new(),
        })
    };
    let mut parts = parts.into_iter().rev().map(decode);
    let Some(last) = parts.next().transpose()? else {
        return Ok(None);
    };
    let united = parts.try_fold(last, |later, part| part?.unite(later))?;
    let united = united.encode(generation)?;
    Ok(Some((
        united.wtl_bytes.into(),
        united.aux_col_bytes.map(Bytes::from),
    )))
}

/// Encoded replacement of a tile.
pub(crate) struct NewTile {
    pub(crate) wtl_bytes: Vec<u8>,
    pub(crate) aux_col_bytes: Option<Vec<u8>>,
    pub(crate) aux_needed_for_an: bool,
}

/// What became of one window; `state_ref` is `None` if nothing is left of it.
pub(crate) struct RewrittenWindow<T> {
    pub(crate) window: WindowId,
    pub(crate) state_ref: Option<StripeStateRef>,
    pub(crate) info: T,
}

/// Names the objects of a new tile.
pub(crate) fn new_tile_ref(
    window: WindowId,
    stripe: SubjectStripeId,
    generation: u64,
    folded_lsn: u64,
    tile: &NewTile,
) -> Result<StripeStateRef, CoreError> {
    let aux_column_key = match &tile.aux_col_bytes {
        Some(_) => Some(format!(
            "{DATA_PREFIX}/tiles/c{:05}_w{:010}_g{:010}/s{:010}_gen{generation:010}_{}.wtl.col",
            window.contig.0,
            window.window_idx,
            stripe.stripe_group(),
            stripe.0,
            fresh_object_uid()?
        )),
        None => None,
    };
    Ok(StripeStateRef {
        stripe,
        object_key: fresh_wtl_object_key(DATA_PREFIX, window, stripe, generation)?,
        aux_column_key,
        generation,
        folded_lsn,
        byte_len: len_u64(tile.wtl_bytes.len(), ".wtl Super-Tile length")?,
        aux_needed_for_an: Some(tile.aux_needed_for_an),
        window_summary: None,
        parts: Vec::new(),
    })
}

impl WarptileEngine {
    /// The compacted windows of `stripe` with their current tiles, in ascending order.
    pub(crate) fn stored_windows_of(
        &self,
        stripe: SubjectStripeId,
    ) -> Vec<(WindowId, Option<StripeStateRef>)> {
        self.partitions
            .compacted_windows_of_stripe(stripe)
            .into_iter()
            .filter_map(|window| {
                let tile = self.partitions.tile_stripe_ref(window, stripe)?;
                Some((window, Some(tile.clone())))
            })
            .collect()
    }
}

/// Loads each of `windows`, passes it to `rewrite` on a worker thread, at most `max_workers` at a
/// time, and stores the new tile as part of `generation`. Returns the windows in ascending order. Nothing refers to the new objects
/// until the caller commits them.
///
/// # Errors
/// Returns the first storage error or error of `rewrite`.
pub(crate) async fn rewrite_windows<T: Send + 'static>(
    store: &Arc<dyn ObjectStore>,
    windows: Vec<(WindowId, Option<StripeStateRef>)>,
    (stripe, generation, folded_lsn): (SubjectStripeId, u64, u64),
    max_workers: usize,
    rewrite: impl Fn(StoredWindow) -> Result<(Option<NewTile>, T), CoreError> + Send + Sync + 'static,
) -> Result<Vec<RewrittenWindow<T>>, CoreError> {
    let rewrite = Arc::new(rewrite);
    let workers = Semaphore::new(max_workers.min(rayon::current_num_threads()).max(1));
    let mut done = run_bounded(windows, MAX_CONCURRENT_IO, |(window, old)| {
        let (rewrite, workers) = (Arc::clone(&rewrite), &workers);
        async move {
            let has_aux = old.as_ref().is_some_and(StripeStateRef::may_have_aux);
            let mut parts = Vec::new();
            for tile in old.iter().flat_map(|old| old.tiles().into_owned()) {
                let wtl = fetch(store, &tile.object_key).await?;
                let aux = match &tile.aux_column_key {
                    Some(key) => Some(fetch(store, key).await?),
                    None => None,
                };
                parts.push((wtl, aux));
            }
            let failed = |_| CoreError::Storage("a tile rewrite task was stopped".to_owned());
            // The threads of the pool reuse their memory; short-lived ones would each keep some.
            let permit = workers
                .acquire()
                .await
                .map_err(|e| CoreError::Storage(format!("tile rewrite queue: {e}")))?;
            let (send, result) = oneshot::channel();
            rayon::spawn(move || {
                // The receiver is gone if another window failed.
                let tile = one_tile(parts, stripe, generation, has_aux);
                let _ = send.send(tile.and_then(|tile| rewrite(StoredWindow { window, tile })));
            });
            let (tile, info) = result.await.map_err(failed)??;
            drop(permit);
            let state_ref = match tile {
                Some(tile) => {
                    let state = new_tile_ref(window, stripe, generation, folded_lsn, &tile)?;
                    put_create_bytes(store, &state.object_key, tile.wtl_bytes).await?;
                    if let (Some(key), Some(aux)) = (&state.aux_column_key, tile.aux_col_bytes) {
                        put_create_bytes(store, key, aux).await?;
                    }
                    Some(state)
                }
                None => None,
            };
            Ok(RewrittenWindow {
                window,
                state_ref,
                info,
            })
        }
    })
    .await?;
    done.sort_unstable_by_key(|w| w.window);
    Ok(done)
}
