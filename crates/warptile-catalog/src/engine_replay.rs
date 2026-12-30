//! Replay of acknowledged `MemWAL` records that the opened snapshot does not include yet.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    AlleleUid, BlobPackId, CallsetId, ConsequenceSet, CoreError, GlobalSubjectId, LocalSubjectId,
    ModalitySlot, PartitionKind, SubjectStripeId, WindowId,
};

use crate::blob_pack::BlobPackManager;
use crate::deletion_vectors::StripeMvccVector;
use crate::facts::SlotKind;
use crate::manifest::{
    CallsetDescriptor, ColumnVersionRef, DetachedColumnDescriptor, HeaderTemplateEntry,
    ManifestSnapshot,
};
use crate::memwal::{RetireReason, ShardedMemWal, WalEntry, WalRecord};
use crate::model::CallsetStatus;
use crate::partitions::{CatalogPartitions, DirtyPartitions};

fn activate(
    vector: &mut StripeMvccVector,
    local: LocalSubjectId,
    modality: ModalitySlot,
    partition: PartitionKind,
) {
    vector.untombstone(local);
    if partition == PartitionKind::GermlineDiploid {
        vector.activate(local, modality);
    } else {
        vector.register_subject(local);
    }
}

/// Everything read from the store when opening a catalog.
pub(crate) struct OpenedState {
    pub(crate) committed: ManifestSnapshot,
    pub(crate) committed_partitions: CatalogPartitions,
    pub(crate) staged: ManifestSnapshot,
    pub(crate) partitions: CatalogPartitions,
    pub(crate) dirty_partitions: DirtyPartitions,
    pub(crate) vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
    pub(crate) dirty_vectors: BTreeSet<SubjectStripeId>,
    pub(crate) staged_annotations: BTreeMap<WindowId, BTreeMap<AlleleUid, ConsequenceSet>>,
    pub(crate) packs: BlobPackManager,
    pub(crate) wal: ShardedMemWal,
    pub(crate) replayed_shredded: BTreeSet<GlobalSubjectId>,
    pub(crate) lazy_readonly: bool,
}

impl OpenedState {
    /// Registers full packs that a release before [`WalRecord::SealPack`] uploaded without logging.
    /// The capsule that filled such a pack has neither inline bytes nor a seal record.
    pub(crate) async fn find_unlogged_packs(
        &mut self,
        entries: &[WalEntry],
    ) -> Result<(), CoreError> {
        let logged: BTreeSet<BlobPackId> = entries
            .iter()
            .filter_map(|e| match &e.record {
                WalRecord::SealPack(desc) => Some(desc.pack_id),
                _ => None,
            })
            .collect();
        for entry in entries {
            if let WalRecord::RegisterCallset(reg) = &entry.record
                && let (Some(location), None) = (reg.location, &reg.unsealed_capsule)
                && !logged.contains(&location.pack)
                && self.packs.descriptors().get(location.pack).is_none()
            {
                let desc = self
                    .packs
                    .find_unlogged_pack(location, reg.callset_id)
                    .await?;
                self.packs.register_descriptor(desc.clone());
                self.partitions
                    .insert_pack(desc, &mut self.dirty_partitions);
            }
        }
        Ok(())
    }

    /// Applies `entries` (in LSN order) to the staged catalog state and buffers them in the
    /// `MemWAL`.
    pub(crate) fn replay(&mut self, entries: Vec<WalEntry>) -> Result<(), CoreError> {
        for entry in &entries {
            self.replay_record(&entry.record)?;
        }
        if let Some(last) = entries.last() {
            self.staged.last_lsn = self.staged.last_lsn.max(last.lsn);
            self.wal.restore(entries);
        }
        Ok(())
    }

    fn set_status(&mut self, id: CallsetId, status: CallsetStatus) -> Option<CallsetDescriptor> {
        let mut desc = self.partitions.callsets.get(&id)?;
        desc.status = status;
        self.partitions
            .upsert_callset(desc.clone(), &mut self.dirty_partitions);
        Some(desc)
    }

    #[expect(clippy::too_many_lines, reason = "one arm per WAL record kind")]
    fn replay_record(&mut self, record: &WalRecord) -> Result<(), CoreError> {
        match record {
            WalRecord::RegisterCallset(reg) => {
                if let Some(old_id) = reg.replaces
                    && let Some(mut old_desc) = self.partitions.callsets.get(&old_id)
                {
                    old_desc.status = CallsetStatus::Replaced { by: reg.callset_id };
                    self.partitions
                        .upsert_callset(old_desc, &mut self.dirty_partitions);
                }
                if let Some(sha) = reg.header_template_sha256 {
                    self.staged
                        .header_templates
                        .entry(sha)
                        .and_modify(|e| e.ref_count = e.ref_count.saturating_add(1))
                        .or_insert(HeaderTemplateEntry {
                            first_callset: reg.callset_id,
                            ref_count: 1,
                        });
                }
                if let (Some(loc), Some(cap_bytes)) = (reg.location, &reg.unsealed_capsule) {
                    self.packs
                        .restore_open_capsule(loc, reg.callset_id, cap_bytes)?;
                }
                self.partitions.upsert_callset(
                    CallsetDescriptor {
                        callset_id: reg.callset_id,
                        subject: reg.subject,
                        modality: reg.modality,
                        partition: reg.partition,
                        location: reg.location,
                        status: if reg.kept {
                            CallsetStatus::Kept
                        } else {
                            CallsetStatus::Active
                        },
                        header_template_sha256: reg.header_template_sha256,
                        ingest_rules: reg.ingest_rules,
                        domain: reg.domain,
                    },
                    &mut self.dirty_partitions,
                );
                let stripe = reg.subject.stripe_id()?;
                let local = reg.subject.local_id();
                let vec = self
                    .vectors
                    .entry(stripe)
                    .or_insert_with(|| StripeMvccVector::new(stripe));
                if !reg.kept {
                    activate(vec, local, reg.modality, reg.partition);
                }
                self.dirty_vectors.insert(stripe);
            }
            WalRecord::AttachCapsule(attached) => {
                let (id, location) = (attached.callset_id, attached.location);
                if let Some(bytes) = &attached.unsealed_capsule {
                    self.packs.restore_open_capsule(location, id, bytes)?;
                }
                if let Some(mut desc) = self.partitions.callsets.get(&id) {
                    desc.location = Some(location);
                    self.partitions
                        .upsert_callset(desc, &mut self.dirty_partitions);
                }
            }
            WalRecord::UseCallset {
                callset_id,
                sets_aside,
            } => {
                if let Some(old) = sets_aside {
                    self.set_status(*old, CallsetStatus::Kept);
                }
                if let Some(desc) = self.set_status(*callset_id, CallsetStatus::Active) {
                    let stripe = desc.subject.stripe_id()?;
                    let vec = self
                        .vectors
                        .entry(stripe)
                        .or_insert_with(|| StripeMvccVector::new(stripe));
                    let local = desc.subject.local_id();
                    activate(vec, local, desc.modality, desc.partition);
                    self.dirty_vectors.insert(stripe);
                }
            }
            WalRecord::SetKaryotype { subject, karyotype } => {
                self.partitions
                    .set_karyotype(*subject, *karyotype, &mut self.dirty_partitions);
            }
            WalRecord::RetireCallset { callset_id, reason } => {
                let status = match reason {
                    // The registration of the new callset says it.
                    RetireReason::Replaced => return Ok(()),
                    RetireReason::Deleted => CallsetStatus::Deleted,
                    RetireReason::SetAside => CallsetStatus::Kept,
                };
                if let Some(desc) = self.set_status(*callset_id, status)
                    && let Ok(stripe) = desc.subject.stripe_id()
                {
                    let has_sibling = self.partitions.callsets_of(desc.subject).iter().any(|cid| {
                        *cid != desc.callset_id
                            && self.partitions.callsets.get(cid).is_some_and(|c| {
                                c.status == CallsetStatus::Active
                                    && c.modality == desc.modality
                                    && c.partition == desc.partition
                                    && c.domain != desc.domain
                            })
                    });
                    if let Some(vec) = self.vectors.get_mut(&stripe) {
                        if SlotKind::of(desc.partition) == SlotKind::Germline && !has_sibling {
                            vec.deactivate(desc.subject.local_id(), desc.modality);
                        }
                        self.dirty_vectors.insert(stripe);
                    }
                }
            }
            WalRecord::TombstoneSubject { subject, shredded } => {
                let stripe = subject.stripe_id()?;
                let local: LocalSubjectId = subject.local_id();
                if *shredded {
                    self.staged.shredded_subjects.insert(*subject);
                    self.replayed_shredded.insert(*subject);
                    self.partitions
                        .scrub_karyotype(*subject, &mut self.dirty_partitions);
                    let cids: Vec<CallsetId> = self.partitions.callsets_of(*subject).to_vec();
                    for cid in cids {
                        if let Some(mut d) = self.partitions.callsets.get(&cid) {
                            d.status = CallsetStatus::Shredded;
                            self.partitions
                                .upsert_callset(d, &mut self.dirty_partitions);
                        }
                    }
                }
                if let Some(vec) = self.vectors.get_mut(&stripe) {
                    if *shredded {
                        for m in ModalitySlot::ALL {
                            vec.deactivate(local, m);
                        }
                    }
                    vec.tombstone(local);
                    self.dirty_vectors.insert(stripe);
                }
            }
            WalRecord::FieldSwap {
                super_tile,
                field,
                name,
                object_key,
                version,
                byte_len,
                raw_passthrough,
            } => {
                let entry =
                    self.staged
                        .columns
                        .entry(*field)
                        .or_insert_with(|| DetachedColumnDescriptor {
                            field: *field,
                            name: name.clone(),
                            versions: BTreeMap::new(),
                        });
                if !name.is_empty() {
                    name.clone_into(&mut entry.name);
                }
                entry.versions.insert(
                    *super_tile,
                    ColumnVersionRef {
                        object_key: object_key.clone(),
                        version: *version,
                        byte_len: *byte_len,
                        raw_passthrough: *raw_passthrough,
                    },
                );
            }
            WalRecord::AlleleAnnotation {
                window,
                allele_uid,
                consequences,
            } => {
                self.staged_annotations
                    .entry(*window)
                    .or_default()
                    .insert(*allele_uid, *consequences);
            }
            WalRecord::SealPack(desc) => {
                self.packs.commit_staged_seal(desc.clone());
                self.partitions
                    .insert_pack(desc.clone(), &mut self.dirty_partitions);
            }
            WalRecord::CatalogMeta(change) => {
                change.apply(&mut self.staged);
            }
            WalRecord::CapsuleDelta { .. }
            | WalRecord::PloidyDelta { .. }
            | WalRecord::PhaseDelta { .. }
            | WalRecord::OwnCallDelta { .. } => {}
        }
        Ok(())
    }
}
