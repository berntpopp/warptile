//! Columnar input of [`BulkWindowIngestSession`].

use std::collections::BTreeMap;

use warptile_core::{CoreError, LocalSubjectId, SubjectStripeId, WindowId};

use super::BulkWindowIngestSession;
use super::windows::{Added, WindowWork};
use crate::columns::{ColumnarWindow, carrier_set};
use crate::engine::WarptileEngine;
use crate::facts::Fact;
use crate::frame::len_u64;

impl BulkWindowIngestSession {
    /// Builds and uploads the tiles of columnar windows without a fact per call.
    ///
    /// Windows that `facts` also names are handled as facts with the same result.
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
        let mut work = Vec::with_capacity(windows.len());
        for ((stripe, window), columns) in windows {
            self.check_active(stripe, &columns)?;
            let added = if let Some(others) = facts.remove(&(stripe, window)) {
                let mut all = columns.into_facts(stripe);
                all.extend(others);
                Added::Facts(all)
            } else {
                Added::Columns(columns)
            };
            let count = match &added {
                Added::Columns(columns) => columns.event_count(),
                Added::Facts(facts) => facts.len(),
            };
            let count = len_u64(count, "streaming bulk fact count")?;
            self.report.total_added_events = self.report.total_added_events.saturating_add(count);
            work.push(WindowWork {
                stripe,
                window,
                added,
            });
        }
        let count = self.compact_and_upload_work(engine, work).await?;
        let others = self.compact_and_upload_window_chunk(engine, facts).await?;
        Ok(count.saturating_add(others))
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
