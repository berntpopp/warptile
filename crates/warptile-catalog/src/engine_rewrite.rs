//! Rewrites the tiles of a stripe window by window, for compaction and for erasure.
//!
//! A decoded window takes many times its stored size, so only a few are decoded at a time, and a new
//! tile leaves memory as soon as it is stored.

use std::collections::BTreeMap;
use std::sync::Arc;

use bytes::Bytes;
use object_store::ObjectStore;
use tokio::sync::{Semaphore, oneshot};
use tokio::task::JoinSet;
use warptile_core::{CoreError, SubjectStripeId, WindowId};
use warptile_stripe::SuperTile;

use crate::engine::WarptileEngine;
use crate::frame::run_bounded;
use crate::manifest::StripeStateRef;
use crate::packed::{PackLimits, read_all_stored};
use crate::tile_assembled::AssembledTile;
use crate::tile_codec::TileAuxData;
use crate::tile_writer::{TileFiles, TileWriter};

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

impl NewTile {
    fn files(&self) -> TileFiles<'_> {
        TileFiles {
            wtl: &self.wtl_bytes,
            sidecar: self.aux_col_bytes.as_deref(),
            aux_needed_for_an: self.aux_needed_for_an,
        }
    }
}

/// What became of one window; `state_ref` is `None` if nothing is left of it.
pub(crate) struct RewrittenWindow<T> {
    pub(crate) window: WindowId,
    pub(crate) state_ref: Option<StripeStateRef>,
    pub(crate) info: T,
}

impl WarptileEngine {
    /// Where and how to store packed objects.
    pub(crate) fn packing(&self) -> (&Arc<dyn ObjectStore>, PackLimits) {
        (&self.store, self.config.pack_limits)
    }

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

/// Stored bytes loaded together, so that one request reads many small tiles.
const RUN_BYTES: u64 = 8 << 20;
/// Windows of a run at most.
const RUN_WINDOWS: usize = 64;
/// Runs that are loaded, rewritten, or wait for an earlier one.
const RUNS_AT_ONCE: usize = 4;

type OldWindow = (WindowId, Option<StripeStateRef>);
type RewrittenRun<T> = Vec<(WindowId, Option<NewTile>, T)>;

/// Splits `windows` into runs of neighbours.
fn runs(windows: Vec<OldWindow>) -> Vec<Vec<OldWindow>> {
    let mut out: Vec<Vec<OldWindow>> = Vec::new();
    let mut bytes = 0_u64;
    for window in windows {
        let size = window.1.as_ref().map_or(0, StripeStateRef::tile_bytes);
        match out.last_mut() {
            Some(run) if run.len() < RUN_WINDOWS && bytes.saturating_add(size) <= RUN_BYTES => {
                bytes = bytes.saturating_add(size);
                run.push(window);
            }
            _ => {
                bytes = size;
                out.push(vec![window]);
            }
        }
    }
    out
}

/// Reads the tiles and sidecars of `run`.
async fn load_run(
    store: &Arc<dyn ObjectStore>,
    run: &[OldWindow],
) -> Result<Vec<Vec<TileBytes>>, CoreError> {
    let tiles = run.iter().map(|(_, old)| old.as_ref());
    let tiles: Vec<_> = tiles.map(|old| old.map(StripeStateRef::tiles)).collect();
    let each = || tiles.iter().flatten().flat_map(|tiles| tiles.iter());
    let keys = each().flat_map(|t| [Some(&t.object_key), t.aux_column_key.as_ref()]);
    let keys: Vec<&str> = keys.flatten().map(String::as_str).collect();
    let mut read = read_all_stored(store, &keys).await?.into_iter();
    let mut next = || {
        read.next()
            .ok_or_else(|| CoreError::Codec("a tile was not read".to_owned()))
    };
    let mut out = Vec::with_capacity(run.len());
    for of_window in &tiles {
        let mut parts = Vec::new();
        for tile in of_window.iter().flat_map(|tiles| tiles.iter()) {
            let wtl = next()?;
            let aux = tile.aux_column_key.as_ref().map(|_| next()).transpose()?;
            parts.push((wtl, aux));
        }
        out.push(parts);
    }
    Ok(out)
}

/// Loads each of `windows`, passes it to `rewrite` on a worker thread, at most `max_workers` at a
/// time, and stores the new tile as part of `generation`. Returns the windows in ascending order. Nothing refers to the new objects
/// until the caller commits them.
///
/// # Errors
/// Returns the first storage error or error of `rewrite`.
pub(crate) async fn rewrite_windows<T: Send + 'static>(
    (store, limits): (&Arc<dyn ObjectStore>, PackLimits),
    mut windows: Vec<OldWindow>,
    (stripe, generation, folded_lsn): (SubjectStripeId, u64, u64),
    max_workers: usize,
    rewrite: impl Fn(StoredWindow) -> Result<(Option<NewTile>, T), CoreError> + Send + Sync + 'static,
) -> Result<Vec<RewrittenWindow<T>>, CoreError> {
    let rewrite = Arc::new(rewrite);
    let workers = max_workers.min(rayon::current_num_threads()).max(1);
    let workers = Arc::new(Semaphore::new(workers));
    let mut writer = TileWriter::new(store, (stripe, generation, folded_lsn), limits)?;
    let mut done = Vec::with_capacity(windows.len());
    windows.sort_unstable_by_key(|(window, _)| *window);

    let rewrite_run = |run: Vec<OldWindow>| {
        let (store, rewrite) = (Arc::clone(store), Arc::clone(&rewrite));
        let workers = Arc::clone(&workers);
        async move {
            let loaded = load_run(&store, &run).await?;
            let windows = run.into_iter().zip(loaded).map(|((window, old), parts)| {
                let has_aux = old.is_some_and(|old| old.may_have_aux());
                (window, parts, has_aux)
            });
            let mut rewritten = run_bounded(windows, RUN_WINDOWS, |(window, parts, has_aux)| {
                let (rewrite, workers) = (Arc::clone(&rewrite), &workers);
                async move {
                    let permit = workers
                        .acquire()
                        .await
                        .map_err(|e| CoreError::Storage(format!("tile rewrite queue: {e}")))?;
                    // The threads of the pool reuse their memory; short-lived ones would each keep some.
                    let (send, result) = oneshot::channel();
                    rayon::spawn(move || {
                        // The receiver is gone if another window failed.
                        let tile = one_tile(parts, stripe, generation, has_aux);
                        let _ =
                            send.send(tile.and_then(|tile| rewrite(StoredWindow { window, tile })));
                    });
                    let stopped =
                        |_| CoreError::Storage("a tile rewrite task was stopped".to_owned());
                    let (tile, info) = result.await.map_err(stopped)??;
                    drop(permit);
                    Ok((window, tile, info))
                }
            })
            .await?;
            rewritten.sort_unstable_by_key(|(window, ..)| *window);
            Ok::<RewrittenRun<T>, CoreError>(rewritten)
        }
    };

    // The runs are written in their order, so that neighbours are stored side by side.
    let mut pending = runs(windows).into_iter().enumerate();
    let mut active = JoinSet::new();
    let mut waiting: BTreeMap<usize, RewrittenRun<T>> = BTreeMap::new();
    let mut next = 0_usize;
    loop {
        while active.len().saturating_add(waiting.len()) < RUNS_AT_ONCE
            && let Some((number, run)) = pending.next()
        {
            let rewritten = rewrite_run(run);
            active.spawn(async move { (number, rewritten.await) });
        }
        let Some(finished) = active.join_next().await else {
            break;
        };
        let (number, run) =
            finished.map_err(|e| CoreError::Storage(format!("a tile rewrite failed: {e}")))?;
        waiting.insert(number, run?);
        while let Some(run) = waiting.remove(&next) {
            next = next.saturating_add(1);
            for (window, tile, info) in run {
                let Some(tile) = tile else {
                    done.push(RewrittenWindow {
                        window,
                        state_ref: None,
                        info,
                    });
                    continue;
                };
                writer.add(&tile.files(), (window, info)).await?;
            }
        }
    }
    let stored = writer.finish().await?.into_iter();
    done.extend(stored.map(|(state, (window, info))| RewrittenWindow {
        window,
        state_ref: Some(state),
        info,
    }));
    done.sort_unstable_by_key(|w| w.window);
    Ok(done)
}
