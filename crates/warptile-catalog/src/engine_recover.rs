//! Startup MVCC vector loading and pre-`flush()` durable `.wal` crash-tail replay.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use warptile_core::{
    AlleleUid, CallsetId, ConsequenceSet, CoreError, LocalSubjectId, ModalitySlot, PartitionKind,
    SubjectStripeId, WindowId,
};

use crate::blob_pack::BlobPackManager;
use crate::deletion_vectors::StripeMvccVector;
use crate::facts::SlotKind;
use crate::frame::store_err;
use crate::manifest::{
    CallsetDescriptor, ColumnVersionRef, DetachedColumnDescriptor, HeaderTemplateEntry,
    ManifestSnapshot, VectorRef,
};
use crate::memwal::{RetireReason, ShardedMemWal, WalEntry, WalRecord};
use crate::model::CallsetStatus;
use crate::partitions::{CatalogPartitions, DirtyPartitions};

pub(crate) async fn load_vectors(
    store: &Arc<dyn ObjectStore>,
    partitions: &CatalogPartitions,
) -> Result<BTreeMap<SubjectStripeId, StripeMvccVector>, CoreError> {
    let mut out = BTreeMap::new();
    for (&stripe, record) in &partitions.stripe_vectors {
        let vector = match &record.vector {
            VectorRef::Inline { bytes } => StripeMvccVector::decode(bytes)?,
            VectorRef::Puffin { object_key, .. } => {
                let raw = fetch(store, object_key).await?;
                StripeMvccVector::decode(&raw)?
            }
        };
        out.insert(stripe, vector);
    }
    Ok(out)
}

pub(crate) async fn fetch(store: &Arc<dyn ObjectStore>, key: &str) -> Result<Bytes, CoreError> {
    let result = store
        .get(&Path::from(key))
        .await
        .map_err(|e| store_err(&e))?;
    result.bytes().await.map_err(|e| store_err(&e))
}

#[expect(
    clippy::too_many_arguments,
    clippy::too_many_lines,
    reason = "pre-flush durable WAL crash recovery replay across catalog subsystems"
)]
pub(crate) fn replay_tail_entries(
    entries: &[WalEntry],
    staged: &mut ManifestSnapshot,
    partitions: &mut CatalogPartitions,
    dirty_partitions: &mut DirtyPartitions,
    vectors: &mut BTreeMap<SubjectStripeId, StripeMvccVector>,
    dirty_vectors: &mut BTreeSet<SubjectStripeId>,
    staged_annotations: &mut BTreeMap<WindowId, BTreeMap<AlleleUid, ConsequenceSet>>,
    packs: &mut BlobPackManager,
    wal: &mut ShardedMemWal,
) -> Result<(), CoreError> {
    let mut wal_to_restore = Vec::new();
    for entry in entries {
        if entry.lsn <= staged.last_lsn {
            continue;
        }
        match &entry.record {
            WalRecord::RegisterCallset(reg) => {
                if let Some(old_id) = reg.replaces
                    && let Some(mut old_desc) = partitions.callsets.get(&old_id).cloned()
                {
                    old_desc.status = CallsetStatus::Replaced { by: reg.callset_id };
                    partitions.upsert_callset(old_desc, dirty_partitions);
                }
                if let Some(sha) = reg.header_template_sha256 {
                    staged
                        .header_templates
                        .entry(sha)
                        .and_modify(|e| e.ref_count = e.ref_count.saturating_add(1))
                        .or_insert(HeaderTemplateEntry {
                            first_callset: reg.callset_id,
                            ref_count: 1,
                        });
                }
                if let Some(cap_bytes) = &reg.unsealed_capsule {
                    packs.restore_open_capsule(reg.location, reg.callset_id, cap_bytes)?;
                }
                partitions.upsert_callset(
                    CallsetDescriptor {
                        callset_id: reg.callset_id,
                        subject: reg.subject,
                        modality: reg.modality,
                        partition: reg.partition,
                        location: reg.location,
                        status: CallsetStatus::Active,
                        header_template_sha256: reg.header_template_sha256,
                    },
                    dirty_partitions,
                );
                let stripe = reg.subject.stripe_id()?;
                let local = reg.subject.local_id();
                let vec = vectors
                    .entry(stripe)
                    .or_insert_with(|| StripeMvccVector::new(stripe));
                vec.untombstone(local);
                if reg.partition == PartitionKind::GermlineDiploid {
                    vec.activate(local, reg.modality);
                } else {
                    vec.register_subject(local);
                }
                dirty_vectors.insert(stripe);
            }
            WalRecord::SetKaryotype { subject, karyotype } => {
                partitions.set_karyotype(*subject, *karyotype, dirty_partitions);
            }
            WalRecord::RetireCallset { callset_id, reason } => {
                if let Some(desc) = partitions.callsets.get(callset_id).cloned()
                    && *reason == RetireReason::Deleted
                {
                    let mut updated = desc.clone();
                    updated.status = CallsetStatus::Deleted;
                    partitions.upsert_callset(updated, dirty_partitions);
                    if let Ok(stripe) = desc.subject.stripe_id()
                        && let Some(vec) = vectors.get_mut(&stripe)
                    {
                        if SlotKind::of(desc.partition) == SlotKind::Germline {
                            vec.deactivate(desc.subject.local_id(), desc.modality);
                        }
                        dirty_vectors.insert(stripe);
                    }
                }
            }
            WalRecord::TombstoneSubject { subject, shredded } => {
                let stripe = subject.stripe_id()?;
                let local: LocalSubjectId = subject.local_id();
                if *shredded {
                    staged.shredded_subjects.insert(*subject);
                    partitions.scrub_karyotype(*subject, dirty_partitions);
                    let cids: Vec<CallsetId> = partitions.callsets_of(*subject).to_vec();
                    for cid in cids {
                        if let Some(mut d) = partitions.callsets.get(&cid).cloned() {
                            d.status = CallsetStatus::Shredded;
                            partitions.upsert_callset(d, dirty_partitions);
                        }
                    }
                }
                if let Some(vec) = vectors.get_mut(&stripe) {
                    if *shredded {
                        for m in ModalitySlot::ALL {
                            vec.deactivate(local, m);
                        }
                    }
                    vec.tombstone(local);
                    dirty_vectors.insert(stripe);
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
                    staged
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
                staged_annotations
                    .entry(*window)
                    .or_default()
                    .insert(*allele_uid, *consequences);
            }
            WalRecord::CapsuleDelta { .. } | WalRecord::PloidyDelta { .. } => {}
        }
        wal_to_restore.push(entry.clone());
    }
    if !wal_to_restore.is_empty() {
        wal.restore(wal_to_restore);
    }
    Ok(())
}
