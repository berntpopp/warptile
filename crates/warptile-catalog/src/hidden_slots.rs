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
    pub(crate) fn has_active_sibling_domain(
        &self,
        desc: &crate::manifest::CallsetDescriptor,
    ) -> bool {
        self.partitions.callsets_of(desc.subject).iter().any(|cid| {
            *cid != desc.callset_id
                && self.partitions.callsets.get(cid).is_some_and(|c| {
                    c.status == CallsetStatus::Active
                        && c.modality == desc.modality
                        && c.partition == desc.partition
                        && c.domain != desc.domain
                })
        })
    }

    /// Refuses slot-wide germline retirement/replacement/switch when another active
    /// [`warptile_core::CallsetDomain`] shares the same `(subject, modality, partition)` slot.
    pub(crate) fn ensure_no_active_sibling_domain(
        &self,
        desc: &crate::manifest::CallsetDescriptor,
        action: &str,
    ) -> Result<(), warptile_core::CoreError> {
        if desc.partition == PartitionKind::GermlineDiploid && self.has_active_sibling_domain(desc)
        {
            return Err(warptile_core::CoreError::Storage(format!(
                "cannot {action} callset {} (subject {} modality {:?} domain {:?}) while another \
                 active domain callset shares the same modality slot",
                desc.callset_id.0, desc.subject.0, desc.modality, desc.domain
            )));
        }
        Ok(())
    }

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
