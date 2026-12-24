//! Columnar input of [`BulkWindowIngestSession`].

use std::collections::BTreeMap;
use std::time::Instant;

use rayon::prelude::*;
use warptile_core::{CoreError, LocalSubjectId, SubjectStripeId, WindowId};

use super::{BulkWindowIngestSession, CompactedWin};
use crate::columns::{ColumnarWindow, carrier_set};
use crate::engine::WarptileEngine;
use crate::facts::Fact;
use crate::frame::len_u64;
use crate::tile_codec::build_columnar_supertile;

impl BulkWindowIngestSession {
    /// Builds and uploads the tiles of fresh columnar windows without a fact per call.
    ///
    /// Windows that already hold data, or that `facts` also names, go through
    /// [`Self::compact_and_upload_window_chunk`] with the same result.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unregistered stripes, subjects without an active callset,
    /// or encoding failures, and [`CoreError::Storage`] on object-store upload failures.
    pub async fn compact_and_upload_columns(
        &mut self,
        engine: &mut WarptileEngine,
        windows: BTreeMap<(SubjectStripeId, WindowId), ColumnarWindow>,
        mut facts: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    ) -> Result<usize, CoreError> {
        let mut fresh = Vec::with_capacity(windows.len());
        for ((stripe, window), columns) in windows {
            let is_fresh = !facts.contains_key(&(stripe, window))
                && self
                    .load_window_base_facts(engine, stripe, window)?
                    .is_none();
            if !is_fresh {
                let entry = facts.entry((stripe, window)).or_default();
                entry.append(&mut columns.into_facts(stripe));
                continue;
            }
            let &(generation, folded_lsn) = self.stripe_meta.get(&stripe).ok_or_else(|| {
                CoreError::Codec(format!(
                    "window chunk references unregistered stripe {}",
                    stripe.0
                ))
            })?;
            self.check_active(stripe, &columns)?;
            let added = len_u64(columns.event_count(), "streaming bulk fact count")?;
            self.report.total_added_events = self.report.total_added_events.saturating_add(added);
            fresh.push((stripe, window, generation, folded_lsn, columns));
        }
        let skip_aux = !engine.storage_profile().has_aux_column();
        let started = Instant::now();
        let encoded: Vec<CompactedWin> = fresh
            .into_par_iter()
            .map(|(stripe, window, generation, folded_lsn, columns)| {
                let tile = build_columnar_supertile(window, stripe, generation, columns, skip_aux)?;
                Ok((stripe, window, generation, folded_lsn, Some(tile)))
            })
            .collect::<Result<_, CoreError>>()?;
        self.report.fact_and_compact_ms += started.elapsed().as_secs_f64() * 1000.0;
        let count = self.upload_compacted(&engine.store, encoded).await?;
        let merged = self.compact_and_upload_window_chunk(engine, facts).await?;
        Ok(count.saturating_add(merged))
    }

    /// Columns are not filtered by visibility, so every subject must be visible.
    fn check_active(
        &self,
        stripe: SubjectStripeId,
        input: &ColumnarWindow,
    ) -> Result<(), CoreError> {
        let vector = self.working_vectors.get(&stripe);
        let active = |local, modality| vector.is_some_and(|v| v.is_active(local, modality));
        let carriers = carrier_set(&input.columns);
        let mut carriers = carriers
            .iter()
            .map(|id| u16::try_from(id).unwrap_or(u16::MAX));
        let all_active = carriers.all(|id| active(LocalSubjectId(id), input.modality))
            && input.facts.iter().all(|f| {
                f.subject().stripe_id().ok() == Some(stripe)
                    && (matches!(f, Fact::Cover(_)) || active(f.subject().local_id(), f.modality()))
            });
        if all_active {
            return Ok(());
        }
        Err(CoreError::Codec(format!(
            "columnar window names a subject without an active callset in stripe {}",
            stripe.0
        )))
    }
}
