//! Writes the stored window summaries of [`crate::window_summary`].

use std::collections::BTreeSet;

use rayon::prelude::*;
use warptile_core::{AlleleUid, CoreError, VariantClass, WindowId};

use crate::engine::WarptileEngine;
use crate::engine_repack::{SUMMARIES, SUMMARY_EXTENSION};
use crate::frame::len_u64;
use crate::manifest::{StripeStateRef, WindowSummaryRef};
use crate::packed::Packer;
use crate::window_handover::CountedTiles;
use crate::window_summary::allele_list_digest;
use crate::window_summary_change::ChangedPeople;

/// Windows evaluated between two uploads, per worker thread.
const WINDOWS_PER_THREAD: usize = 4;

impl WarptileEngine {
    /// Writes a summary for every compacted window that has no current one, and commits. Returns the
    /// number of summaries written. Windows with much data that is not compacted are left out, and
    /// so are those that only lack the data of subjects added later, which readers add.
    ///
    /// `listed` names the alleles of a window that must have a row even if nobody carries them,
    /// ordered by position and identifier.
    ///
    /// Call this after compaction and after removing or replacing a callset. Summaries only save time: queries evaluate the genotypes of
    /// windows without one.
    ///
    /// # Errors
    /// Returns query, object-store, or commit errors. Data already committed is not affected.
    pub async fn refresh_window_summaries(
        &mut self,
        listed: &(dyn Fn(WindowId) -> Vec<AlleleUid> + Sync),
    ) -> Result<u64, CoreError> {
        self.refresh_window_summaries_of(&|_| true, listed).await
    }

    /// Same as [`Self::refresh_window_summaries`], but only looks at the windows without a summary
    /// and those for which `wanted` holds. The others cost nothing, not even reading their summary.
    ///
    /// # Errors
    /// Same as [`Self::refresh_window_summaries`].
    pub async fn refresh_window_summaries_of(
        &mut self,
        wanted: &(dyn Fn(WindowId) -> bool + Sync),
        listed: &(dyn Fn(WindowId) -> Vec<AlleleUid> + Sync),
    ) -> Result<u64, CoreError> {
        self.ensure_no_bulk_session()?;
        let windows: BTreeSet<WindowId> = self
            .partitions
            .super_tiles
            .keys()
            .map(|id| id.window)
            .collect();
        let mut windows: Vec<WindowId> = windows.into_iter().collect();
        windows.retain(|w| self.partitions.window_summary(*w).is_none() || wanted(*w));
        let changed = self.changed_people();
        let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
        let mut written = 0_u64;
        let (store, limits) = self.packing();
        let mut packer = Packer::new(store, SUMMARIES.to_owned(), SUMMARY_EXTENSION, limits);
        for windows in windows.chunks(batch.max(1)) {
            let built: Vec<(WindowId, Option<Vec<u8>>)> = windows
                .par_iter()
                .map(|&window| {
                    Ok((
                        window,
                        self.build_if_outdated(window, &listed(window), changed.as_ref())?,
                    ))
                })
                .collect::<Result<_, CoreError>>()?;
            for (window, bytes) in built {
                let Some(bytes) = bytes else { continue };
                let byte_len = len_u64(bytes.len(), "window summary length")?;
                packer.add((window, byte_len), &[&bytes]).await?;
            }
        }
        for ((window, byte_len), keys) in packer.finish().await? {
            for object_key in keys {
                let summary = WindowSummaryRef {
                    object_key,
                    byte_len,
                    deltas: Vec::new(),
                };
                self.partitions
                    .set_window_summary(window, summary, &mut self.dirty_partitions);
                written = written.saturating_add(1);
            }
        }
        if written > 0 {
            self.flush().await?;
        }
        self.deactivated.clear();
        *self.counted_tiles = CountedTiles::default();
        Ok(written)
    }

    /// Whether a compacted window has no base `.wsum` summary (including windows that only carry
    /// uncompacted LSM delta segments).
    #[must_use]
    pub fn has_unsummarized_windows(&self) -> bool {
        let mut windows = self.partitions.super_tiles.iter();
        windows.any(|(id, tile)| {
            !tile.stripes.is_empty()
                && self
                    .partitions
                    .window_summary(id.window)
                    .is_none_or(|s| s.object_key.is_empty())
        })
    }

    fn build_if_outdated(
        &self,
        window: WindowId,
        listed: &[AlleleUid],
        changed: Option<&ChangedPeople>,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        // A missing or damaged summary is written again.
        let read = self.read_window_summary(window, VariantClass::Snv);
        let stored = read.ok().flatten();
        if let Some((current, now, _)) = &stored
            && now.is_same
            && (!now.later.is_empty() || current.lists(&allele_list_digest(listed)))
        {
            return Ok(None);
        }
        self.leaving_tile_cache(window, || {
            if let Some(summary) = self.add_to_window_summary(window, listed)? {
                return Ok(Some(summary));
            }
            if let (Some(stored), Some(changed)) = (&stored, changed)
                && let Some(summary) =
                    self.change_window_summary(window, listed, stored, changed)?
            {
                return Ok(Some(summary));
            }
            self.build_window_summary(window, listed, stored.as_ref())
        })
    }

    /// Runs `scan`, which reads the tiles of `window`, and evicts those that were not cached
    /// before. For passes over many windows, which would otherwise fill the cache with tiles they
    /// need only once.
    pub(crate) fn leaving_tile_cache<T>(&self, window: WindowId, scan: impl FnOnce() -> T) -> T {
        let tiles: Vec<&StripeStateRef> = self
            .partitions
            .tiles_of_window(window)
            .filter(|tile| self.tile_cache.get_cached_view(tile).is_none())
            .collect();
        let result = scan();
        for tile in tiles {
            self.tile_cache.invalidate_tile(tile);
        }
        result
    }
}
