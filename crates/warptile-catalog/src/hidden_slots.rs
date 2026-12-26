//! Callset slots whose data is hidden but still stored.
//!
//! Deleting or setting aside a germline callset only clears the active bit of its slot, and every
//! read honours that bit. The facts stay in the tiles and the log until the stripe is compacted. A new callset in the
//! same slot sets the bit again, so whoever registers one must remove the old facts first.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{GlobalSubjectId, ModalitySlot, PartitionKind, SubjectStripeId};

use crate::engine::WarptileEngine;
use crate::facts::{Fact, SlotKind};
use crate::model::CallsetStatus;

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
    /// Whether facts of a deleted callset, or of one that was set aside, may be stored for a slot
    /// without an active callset.
    pub(crate) fn may_hide_facts(
        &self,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        partition: PartitionKind,
    ) -> bool {
        // Deleting a somatic callset retracts its facts.
        partition == PartitionKind::GermlineDiploid
            && self.partitions.callsets_of(subject).iter().any(|cid| {
                self.partitions.callsets.get(cid).is_some_and(|c| {
                    matches!(c.status, CallsetStatus::Deleted | CallsetStatus::Kept)
                        && c.modality == modality
                        && c.partition == partition
                })
            })
    }
}
