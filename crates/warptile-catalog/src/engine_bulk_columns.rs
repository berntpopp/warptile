//! Columnar input of [`BulkWindowIngestSession`].

use std::collections::BTreeMap;

use rayon::prelude::*;
use warptile_core::{CoreError, SubjectStripeId, WindowId};

use super::BulkWindowIngestSession;
use super::windows::{Added, WindowWork};
use crate::carriers::LocalSet;
use crate::columns::{ColumnarWindow, carrier_set};
use crate::engine::WarptileEngine;
use crate::facts::Fact;
use crate::frame::len_u64;

impl BulkWindowIngestSession {
    /// Builds and uploads the tiles of columnar windows without a fact per call.
    ///
    /// Windows that `facts` also names are handled as facts with the same result. The last uploads
    /// may go on until the commit, which waits for them.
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
        let windows: Vec<_> = windows
            .into_iter()
            .map(|(key, columns)| (key, columns, facts.remove(&key)))
            .collect();
        let session = &*self;
        let work = windows
            .into_par_iter()
            .map(|((stripe, window), mut columns, others)| {
                columns.normalize()?;
                session.check_active(stripe, &columns)?;
                let added = if let Some(others) = others {
                    let mut all = columns.into_facts(stripe);
                    all.extend(others);
                    Added::Facts(all)
                } else {
                    Added::Columns(columns)
                };
                Ok(WindowWork {
                    stripe,
                    window,
                    added,
                })
            })
            .collect::<Result<Vec<_>, CoreError>>()?;
        for item in &work {
            let count = match &item.added {
                Added::Columns(columns) => columns.event_count(),
                Added::Facts(facts) => facts.len(),
            };
            let count = len_u64(count, "streaming bulk fact count")?;
            self.report.total_added_events = self.report.total_added_events.saturating_add(count);
        }
        let count = self.compact_and_upload_work(engine, work).await?;
        let others = self.start_window_chunk(engine, facts).await?;
        Ok(count.saturating_add(others))
    }

    /// Columns are not filtered by visibility, so every subject must be visible.
    fn check_active(
        &self,
        stripe: SubjectStripeId,
        input: &ColumnarWindow,
    ) -> Result<(), CoreError> {
        let vector = self.working_vectors.get(&stripe);
        // One subset test for all subjects is much cheaper than looking up each.
        let mut subjects = LocalSet::default();
        let facts_active = input.facts.iter().all(|f| {
            let local = f.subject().local_id();
            f.subject().stripe_id().ok() == Some(stripe)
                && match f {
                    Fact::Cover(_) => true,
                    _ if f.modality() == input.modality => {
                        subjects.add(local.0);
                        true
                    }
                    _ => vector.is_some_and(|v| v.is_active(local, f.modality())),
                }
        });
        let of_input = vector.map(|v| v.effective_active(input.modality));
        let single = [carrier_set(&input.columns), subjects.to_bitmap()];
        let shared = input.shared.iter().map(|s| &s.subjects);
        let all_active = facts_active
            && single.iter().chain(shared).all(|ids| {
                ids.is_empty() || of_input.as_ref().is_some_and(|set| ids.is_subset(set))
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
