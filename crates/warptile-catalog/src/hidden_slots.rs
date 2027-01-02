//! Callset slots whose data is hidden but still stored.
//!
//! Deleting or setting aside a germline callset only clears the active bit of its slot, and every
//! read honours that bit. The facts stay in the tiles and the log until the stripe is compacted. A new callset in the
//! same slot sets the bit again, so whoever registers one must remove the old facts first.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    CallsetId, CoreError, GlobalSubjectId, ModalitySlot, PartitionKind, SubjectStripeId,
};

use crate::engine::WarptileEngine;
use crate::facts::{Fact, SlotKind, WindowFact};
use crate::facts_clear::united_callsets;
use crate::manifest::CallsetDescriptor;
use crate::model::{CallsetStatus, CallsetSubmission};

/// Germline slots that get a new callset while facts of a deleted one may still be stored.
#[derive(Debug, Default)]
pub(crate) struct HiddenSlots(BTreeSet<(GlobalSubjectId, ModalitySlot)>);

impl HiddenSlots {
    /// Notes the slot if it once held a callset that was deleted.
    pub(crate) fn note(
        &mut self,
        engine: &WarptileEngine,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        partition: PartitionKind,
    ) {
        if engine.may_hide_facts(subject, modality, partition) {
            self.0.insert((subject, modality));
        }
    }

    /// Whether a subject of `stripe` has such a slot.
    pub(crate) fn concern(&self, stripe: SubjectStripeId) -> bool {
        let mut stripes = self.0.iter().map(|(subject, _)| subject.stripe_id());
        stripes.any(|s| s.is_ok_and(|s| s == stripe))
    }

    /// Removes the facts of these slots from stored facts.
    pub(crate) fn remove_from(&self, stored: &mut BTreeMap<Fact, i64>) {
        if self.0.is_empty() {
            return;
        }
        stored.retain(|fact, _| {
            matches!(fact, Fact::Cover(_))
                || fact.slot() != SlotKind::Germline
                || !self.0.contains(&(fact.subject(), fact.modality()))
        });
    }
}

impl WarptileEngine {
    /// The other current callsets in the slot of `desc`, which are of other
    /// [domains](warptile_core::CallsetDomain). Stored facts do not say which of them they are of.
    pub(crate) fn beside(&self, desc: &CallsetDescriptor) -> BTreeSet<CallsetId> {
        let ids = self.partitions.callsets_of(desc.subject).into_iter();
        ids.filter(|id| {
            *id != desc.callset_id
                && self.partitions.callsets.get(id).is_some_and(|c| {
                    c.status == CallsetStatus::Active
                        && c.modality == desc.modality
                        && c.partition == desc.partition
                        && c.domain != desc.domain
                })
        })
        .collect()
    }

    /// The current callsets that share the slot of `callset` and stay current when it is exchanged or
    /// retired. [`Self::with_beside`] needs their content.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown callset, and [`CoreError::Storage`] if the store
    /// has the genotypes of these callsets only together with those of `callset`.
    pub fn callsets_beside(&self, callset: CallsetId) -> Result<BTreeSet<CallsetId>, CoreError> {
        let desc = self.partitions.callsets.known(callset)?;
        let beside = self.beside(&desc);
        if !beside.is_empty() && self.storage_profile().is_locus_only() {
            let ids: Vec<String> = beside.iter().map(|id| id.0.to_string()).collect();
            return Err(CoreError::Storage(format!(
                "callset {} cannot be changed alone: a {} store keeps its genotypes together with \
                 those of callset {} of the same person, without a record of which is from which; \
                 to change one of them, erase the person (`warptile delete --shred-subject {}`) and \
                 ingest the files that are to stay as a new subject; stores with the profile \
                 clinical-dual or biobank-dual can change each of them; nothing was changed",
                callset.0,
                self.storage_profile().as_str(),
                ids.join(", "),
                desc.subject.0
            )));
        }
        Ok(beside)
    }

    /// Refuses a change of the slot of `desc` that does not say what the others in it have.
    pub(crate) fn ensure_alone(&self, desc: &CallsetDescriptor) -> Result<(), CoreError> {
        self.ensure_beside(desc, &BTreeSet::new())
    }

    /// Fails unless exactly the callsets `known` are current beside `desc`.
    pub(crate) fn ensure_beside(
        &self,
        desc: &CallsetDescriptor,
        known: &BTreeSet<CallsetId>,
    ) -> Result<(), CoreError> {
        let beside = self.beside(desc);
        if beside == *known {
            return Ok(());
        }
        Err(CoreError::Storage(format!(
            "callset {} shares its slot with the current callsets {beside:?}, whose genotypes this \
             change does not have",
            desc.callset_id.0
        )))
    }

    /// The stored facts that the facts `new` of `submission` replace, and what replaces them: in a slot
    /// with other current callsets, both together.
    pub(crate) fn joined_to_slot(
        &self,
        submission: &CallsetSubmission,
        new: BTreeSet<WindowFact>,
    ) -> Result<(BTreeSet<WindowFact>, BTreeSet<WindowFact>), CoreError> {
        let (subject, modality) = (submission.subject, submission.modality);
        let (stripe, slot) = (subject.stripe_id()?, SlotKind::of(submission.partition));
        if self.may_hide_facts(subject, modality, submission.partition) {
            return Ok((
                self.collect_slot_facts(stripe, subject, modality, slot)?,
                new,
            ));
        }
        let is_beside = |id: &CallsetId| {
            self.partitions.callsets.get(id).is_some_and(|c| {
                c.status == CallsetStatus::Active
                    && c.modality == modality
                    && c.partition == submission.partition
            })
        };
        if !self.partitions.callsets_of(subject).iter().any(is_beside) {
            return Ok((BTreeSet::new(), new));
        }
        let windows = new.iter().map(|(window, _)| *window).collect();
        let slot = (subject, modality, slot);
        let old = self.collect_facts_of_slots(stripe, &[slot], Some(&windows))?;
        let old = old.into_iter().next().unwrap_or_default();
        let all = united_callsets(&old, new);
        Ok((old, all))
    }

    /// Whether facts of a deleted callset, or of one that was set aside, may be stored for a slot
    /// without an active callset.
    pub(crate) fn may_hide_facts(
        &self,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        partition: PartitionKind,
    ) -> bool {
        // Deleting a somatic callset retracts its facts. When another domain already has an active
        // callset on `(subject, modality, partition)`, its facts are live and must not be hidden.
        if partition != PartitionKind::GermlineDiploid {
            return false;
        }
        let mut has_inactive = false;
        for cid in self.partitions.callsets_of(subject) {
            let Some(c) = self.partitions.callsets.get(&cid) else {
                continue;
            };
            if c.modality != modality || c.partition != partition {
                continue;
            }
            if c.status == CallsetStatus::Active {
                return false;
            }
            if matches!(c.status, CallsetStatus::Deleted | CallsetStatus::Kept) {
                has_inactive = true;
            }
        }
        has_inactive
    }
}
