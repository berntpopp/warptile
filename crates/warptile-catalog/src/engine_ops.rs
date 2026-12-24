//! Karyotype registration, callset ingestion, `v1 -> v2` replacement, and deletion on
//! [`WarptileEngine`].

use std::collections::BTreeSet;

use warptile_core::wire::{MAGIC_WARP_V1, MAGIC_WARPENC_V1};
use warptile_core::{
    CallsetId, CoreError, GlobalSubjectId, ModalitySlot, PartitionKind, SexKaryotype,
    SubjectStripeId, WindowId,
};

use crate::blob_pack::{BlobPackDescriptor, CapsuleLocation};
use crate::blob_pack_rewrite::PackMark;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::facts::{SlotKind, WindowFact, derive_callset_facts, fold_counts};
use crate::facts_runs::exact_slot_facts;
use crate::frame::len_u64;
use crate::manifest::{CallsetDescriptor, HeaderTemplateEntry, INGEST_RULES_VERSION};
use crate::memwal::{CATALOG_WINDOW, CallsetRegistration, RetireReason, WalRecord, WalShardKey};
use crate::model::{CallsetStatus, CallsetSubmission, IngestReceipt};
use crate::tile_codec::extract_facts_from_tile_view;

/// State needed to undo one failed callset registration.
struct IngestUndo {
    first_lsn: u64,
    packs: PackMark,
    stripe: SubjectStripeId,
    vector: Option<StripeMvccVector>,
    callset_id: CallsetId,
    replaced: Option<CallsetDescriptor>,
    header: Option<([u8; 32], Option<HeaderTemplateEntry>)>,
}

impl WarptileEngine {
    /// Registers or updates the sex karyotype of `subject` for `PAR`/`non-PAR` ploidy calculation.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject was shredded, and
    /// [`CoreError::IntegerOverflow`] for a subject without a valid stripe.
    pub fn register_subject_karyotype(
        &mut self,
        subject: GlobalSubjectId,
        karyotype: SexKaryotype,
    ) -> Result<(), CoreError> {
        self.ensure_not_shredded(subject)?;
        let stripe = subject.stripe_id()?;
        self.partitions
            .set_karyotype(subject, karyotype, &mut self.dirty_partitions);
        self.wal.append(
            WalShardKey {
                window: CATALOG_WINDOW,
                stripe,
            },
            WalRecord::SetKaryotype { subject, karyotype },
        );
        Ok(())
    }

    /// Ingests an immutable callset: optionally seals capsule bytes under [`WarptileEngine::cryptor`],
    /// appends to a `.blob` pack, buffers `+1` `CapsuleDiffer` delta events in `ShardedMemWal`,
    /// persists a durable `MAGIC_WAL_V1` `.wal` segment (`PutMode::Create`) when `durable_wal` is
    /// enabled, and triggers automatic L0 -> `.wtl` minor compaction when WAL backpressure ceilings
    /// are exceeded.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject was shredded, [`CoreError::Storage`]
    /// if the callset id or `(subject, modality, partition)` slot is already active, or
    /// validation/encoding errors from callset fact derivation.
    pub async fn ingest_callset(
        &mut self,
        submission: CallsetSubmission,
    ) -> Result<IngestReceipt, CoreError> {
        self.prepare_mutation().await?;
        self.ensure_not_shredded(submission.subject)?;
        self.ensure_fresh_callset_id(submission.callset_id)?;
        if self.has_active_slot(
            submission.subject,
            submission.modality,
            submission.partition,
        ) {
            return Err(CoreError::Storage(format!(
                "active {:?} callset already exists for subject {} modality {:?}; use replace_callset",
                submission.partition, submission.subject.0, submission.modality
            )));
        }
        let facts = derive_callset_facts(&submission, self.staged.policy.min_dp)?;
        let added = encode_fact_deltas(&facts, 1)?;
        self.register_atomically(&submission, None, Vec::new(), added)
            .await
    }

    /// Atomically replaces an active `v1` callset with `v2` for the same `(subject, modality,
    /// partition)`, emitting exact `-v1` / `+v2` symmetric-diff `CapsuleDeltaEvent`s into `MemWAL`,
    /// persisting a durable `.wal` segment when `durable_wal` is enabled, and enforcing WAL
    /// backpressure thresholds.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `old_callset` is unknown, [`CoreError::CryptoShredded`]
    /// if the subject was shredded, or [`CoreError::Storage`] on inactive/mismatched slots.
    pub async fn replace_callset(
        &mut self,
        old_callset: CallsetId,
        new_submission: CallsetSubmission,
    ) -> Result<IngestReceipt, CoreError> {
        self.prepare_mutation().await?;
        let old = self
            .partitions
            .callsets
            .get(&old_callset)
            .cloned()
            .ok_or_else(|| CoreError::NotFound(format!("callset {}", old_callset.0)))?;
        ensure_active_callset(&old)?;
        self.ensure_not_shredded(old.subject)?;
        self.ensure_fresh_callset_id(new_submission.callset_id)?;
        if new_submission.subject != old.subject
            || new_submission.modality != old.modality
            || new_submission.partition != old.partition
        {
            return Err(CoreError::Storage(format!(
                "replacement callset {} does not match subject/modality/partition of callset {}",
                new_submission.callset_id.0, old_callset.0
            )));
        }
        let stripe = old.subject.stripe_id()?;
        let slot = SlotKind::of(old.partition);
        let old_facts = self.collect_slot_facts(stripe, old.subject, old.modality, slot)?;
        let new_facts = derive_callset_facts(&new_submission, self.staged.policy.min_dp)?;
        let retract_set: BTreeSet<WindowFact> = old_facts.difference(&new_facts).copied().collect();
        let add_set: BTreeSet<WindowFact> = new_facts.difference(&old_facts).copied().collect();
        let retract_records = encode_fact_deltas(&retract_set, -1)?;
        let add_records = encode_fact_deltas(&add_set, 1)?;

        self.register_atomically(&new_submission, Some(old), retract_records, add_records)
            .await
    }

    /// Registers `submission` (retiring `replaced`), appends its capsule and fact deltas, and makes
    /// everything durable. On error the engine is left exactly as it was before the call.
    async fn register_atomically(
        &mut self,
        submission: &CallsetSubmission,
        replaced: Option<CallsetDescriptor>,
        retracted: Vec<(WindowId, WalRecord)>,
        added: Vec<(WindowId, WalRecord)>,
    ) -> Result<IngestReceipt, CoreError> {
        let stripe = submission.subject.stripe_id()?;
        let undo = IngestUndo {
            first_lsn: self.wal.last_lsn().saturating_add(1),
            packs: self.packs.mark(),
            stripe,
            vector: self.vectors.get(&stripe).cloned(),
            callset_id: submission.callset_id,
            replaced: replaced.clone(),
            header: submission
                .header_template_sha256
                .map(|sha| (sha, self.staged.header_templates.get(&sha).copied())),
        };
        let result = self
            .register_and_persist(submission, replaced, retracted, added)
            .await;
        match result {
            Ok(receipt) => {
                // The ingest is already acknowledged. If compaction fails now, the next mutation
                // retries it first and reports the error.
                let _ = self.relieve_backpressure().await;
                Ok(receipt)
            }
            Err(e) => {
                self.undo_registration(undo);
                Err(e)
            }
        }
    }

    async fn register_and_persist(
        &mut self,
        submission: &CallsetSubmission,
        replaced: Option<CallsetDescriptor>,
        retracted: Vec<(WindowId, WalRecord)>,
        added: Vec<(WindowId, WalRecord)>,
    ) -> Result<IngestReceipt, CoreError> {
        let stripe = submission.subject.stripe_id()?;
        let catalog_shard = WalShardKey {
            window: CATALOG_WINDOW,
            stripe,
        };
        let callset_id = submission.callset_id;
        let (location, sealed, unsealed_capsule) = self
            .append_or_skip_capsule(callset_id, submission.subject, &submission.capsule_bytes)
            .await?;
        self.record_header_template(callset_id, submission.header_template_sha256);

        let retired_id = replaced.as_ref().map(|old| old.callset_id);
        if let Some(mut old) = replaced {
            self.wal.append(
                catalog_shard,
                WalRecord::RetireCallset {
                    callset_id: old.callset_id,
                    reason: RetireReason::Replaced,
                },
            );
            old.status = CallsetStatus::Replaced { by: callset_id };
            self.partitions
                .upsert_callset(old, &mut self.dirty_partitions);
        }
        self.partitions.upsert_callset(
            CallsetDescriptor {
                callset_id,
                subject: submission.subject,
                modality: submission.modality,
                partition: submission.partition,
                location,
                status: CallsetStatus::Active,
                header_template_sha256: submission.header_template_sha256,
                ingest_rules: INGEST_RULES_VERSION,
            },
            &mut self.dirty_partitions,
        );
        self.wal.append(
            catalog_shard,
            WalRecord::RegisterCallset(CallsetRegistration {
                callset_id,
                subject: submission.subject,
                modality: submission.modality,
                partition: submission.partition,
                location,
                replaces: retired_id,
                header_template_sha256: submission.header_template_sha256,
                ingest_rules: INGEST_RULES_VERSION,
                unsealed_capsule,
            }),
        );
        if let Some(desc) = &sealed {
            self.wal
                .append(catalog_shard, WalRecord::SealPack(desc.clone()));
            self.partitions
                .insert_pack(desc.clone(), &mut self.dirty_partitions);
        }
        let retracted_events = self.append_wal_records(stripe, retracted)?;
        let added_events = self.append_wal_records(stripe, added)?;
        self.activate_subject_slot(
            stripe,
            submission.subject,
            submission.modality,
            submission.partition,
        );
        if self.config.durable_wal {
            self.persist_wal().await?;
        }

        let sealed_pack = sealed.map(|desc| {
            let pack_id = desc.pack_id;
            self.packs.commit_staged_seal(desc);
            self.wal.clear_sealed_capsule_journals(pack_id);
            pack_id
        });
        Ok(IngestReceipt {
            callset_id,
            location,
            sealed_pack,
            added_events,
            retracted_events,
        })
    }

    fn undo_registration(&mut self, undo: IngestUndo) {
        self.wal.truncate_from(undo.first_lsn);
        if let Some(open) = self.packs.open_builder()
            && open.is_full()
        {
            // The full pack may already be listed as sealed; nothing references it any more.
            let pack_id = open.pack_id();
            self.partitions.blob_packs.remove(&pack_id);
        }
        self.packs.rollback_to(undo.packs);
        self.partitions.remove_callset(undo.callset_id);
        if let Some(old) = undo.replaced {
            self.partitions
                .upsert_callset(old, &mut self.dirty_partitions);
        }
        match undo.vector {
            Some(vector) => self.vectors.insert(undo.stripe, vector),
            None => self.vectors.remove(&undo.stripe),
        };
        if let Some((sha, before)) = undo.header {
            match before {
                Some(entry) => self.staged.header_templates.insert(sha, entry),
                None => self.staged.header_templates.remove(&sha),
            };
        }
    }

    /// Retracts an active callset, clears its modality active bit, and flips the subject's
    /// tombstone bit if no active callsets remain for that subject. The deletion is durable after
    /// the next `flush()` or durable ingest.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if unknown, [`CoreError::CryptoShredded`] if shredded, or
    /// [`CoreError::Storage`] if already inactive.
    pub fn delete_callset(&mut self, callset: CallsetId) -> Result<(), CoreError> {
        self.ensure_no_bulk_session()?;
        let desc = self
            .partitions
            .callsets
            .get(&callset)
            .cloned()
            .ok_or_else(|| CoreError::NotFound(format!("callset {}", callset.0)))?;
        ensure_active_callset(&desc)?;
        let stripe = desc.subject.stripe_id()?;
        let local = desc.subject.local_id();
        let slot = SlotKind::of(desc.partition);
        let old_facts = self.collect_slot_facts(stripe, desc.subject, desc.modality, slot)?;
        let retract_records = encode_fact_deltas(&old_facts, -1)?;

        let mut deleted = desc.clone();
        deleted.status = CallsetStatus::Deleted;
        self.partitions
            .upsert_callset(deleted, &mut self.dirty_partitions);

        let catalog_shard = WalShardKey {
            window: CATALOG_WINDOW,
            stripe,
        };
        self.wal.append(
            catalog_shard,
            WalRecord::RetireCallset {
                callset_id: callset,
                reason: RetireReason::Deleted,
            },
        );
        self.append_wal_records(stripe, retract_records)?;
        let still_active = self.has_any_active_callset(desc.subject);
        if let Some(vector) = self.vectors.get_mut(&stripe) {
            if slot == SlotKind::Germline {
                vector.deactivate(local, desc.modality);
            }
            if !still_active && vector.is_registered(local) {
                vector.tombstone(local);
                self.wal.append(
                    catalog_shard,
                    WalRecord::TombstoneSubject {
                        subject: desc.subject,
                        shredded: false,
                    },
                );
            }
            self.dirty_vectors.insert(stripe);
            self.dirty_partitions.touched_stripes.insert(stripe);
        }
        Ok(())
    }

    /// Appends the capsule to the open pack. If that fills the pack, a sealed copy is uploaded and
    /// its descriptor returned; otherwise the bytes are returned for the `MemWAL` journal.
    async fn append_or_skip_capsule(
        &mut self,
        callset_id: CallsetId,
        subject: GlobalSubjectId,
        raw: &[u8],
    ) -> Result<
        (
            Option<CapsuleLocation>,
            Option<BlobPackDescriptor>,
            Option<Vec<u8>>,
        ),
        CoreError,
    > {
        if self.storage_profile().is_locus_only() && raw.is_empty() {
            return Ok((None, None, None));
        }
        let stored = self.seal_capsule_if_needed(callset_id, subject, raw)?;
        let (location, full) = self.packs.append_unsealed(callset_id, &stored)?;
        if full {
            let sealed = self.packs.stage_seal_open().await?;
            return Ok((Some(location), sealed, None));
        }
        let journal = self.config.durable_wal.then_some(stored);
        Ok((Some(location), None, journal))
    }

    fn seal_capsule_if_needed(
        &self,
        callset_id: CallsetId,
        subject: GlobalSubjectId,
        raw: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        let Some(cryptor) = &self.cryptor else {
            return Ok(raw.to_vec());
        };
        if cryptor.is_shredded(subject) {
            return Err(CoreError::CryptoShredded(subject));
        }
        let already_warp_enc =
            raw.starts_with(&MAGIC_WARP_V1) && raw.get(10).is_some_and(|f| f & 0x04 != 0);
        let already_env = raw.starts_with(&MAGIC_WARPENC_V1);
        if already_warp_enc || already_env {
            return Ok(raw.to_vec());
        }
        cryptor.encrypt_with_aad(subject, raw, &callset_id.0.to_le_bytes())
    }

    fn ensure_not_shredded(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        if self.staged.shredded_subjects.contains(&subject)
            || self
                .cryptor
                .as_ref()
                .is_some_and(|c| c.is_shredded(subject))
        {
            return Err(CoreError::CryptoShredded(subject));
        }
        Ok(())
    }

    fn ensure_fresh_callset_id(&self, callset_id: CallsetId) -> Result<(), CoreError> {
        if self.partitions.callsets.contains_key(&callset_id) {
            return Err(CoreError::Storage(format!(
                "callset {} is already registered",
                callset_id.0
            )));
        }
        Ok(())
    }

    fn has_active_slot(
        &self,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        partition: PartitionKind,
    ) -> bool {
        self.partitions.callsets_of(subject).iter().any(|cid| {
            self.partitions.callsets.get(cid).is_some_and(|c| {
                c.status == CallsetStatus::Active
                    && c.modality == modality
                    && c.partition == partition
            })
        })
    }

    fn has_any_active_callset(&self, subject: GlobalSubjectId) -> bool {
        self.partitions.callsets_of(subject).iter().any(|cid| {
            self.partitions
                .callsets
                .get(cid)
                .is_some_and(|c| c.status == CallsetStatus::Active)
        })
    }

    fn record_header_template(&mut self, callset_id: CallsetId, sha256: Option<[u8; 32]>) {
        let Some(digest) = sha256 else {
            return;
        };
        self.staged
            .header_templates
            .entry(digest)
            .and_modify(|e| e.ref_count = e.ref_count.saturating_add(1))
            .or_insert(HeaderTemplateEntry {
                first_callset: callset_id,
                ref_count: 1,
            });
    }

    fn activate_subject_slot(
        &mut self,
        stripe: SubjectStripeId,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        partition: PartitionKind,
    ) {
        let local = subject.local_id();
        let vector = self
            .vectors
            .entry(stripe)
            .or_insert_with(|| StripeMvccVector::new(stripe));
        vector.untombstone(local);
        match partition {
            PartitionKind::GermlineDiploid => vector.activate(local, modality),
            PartitionKind::SomaticDisjoint => {
                vector.register_subject(local);
            }
        }
        self.dirty_vectors.insert(stripe);
        self.dirty_partitions.touched_stripes.insert(stripe);
    }

    fn append_wal_records(
        &mut self,
        stripe: SubjectStripeId,
        records: Vec<(WindowId, WalRecord)>,
    ) -> Result<u64, CoreError> {
        let count = len_u64(records.len(), "WAL record count")?;
        for (window, record) in records {
            self.wal.append(WalShardKey { window, stripe }, record);
        }
        Ok(count)
    }

    fn collect_slot_facts(
        &self,
        stripe: SubjectStripeId,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        slot: SlotKind,
    ) -> Result<BTreeSet<WindowFact>, CoreError> {
        let view = self.wal.view();
        let mut windows = view.windows_of_stripe(stripe);
        windows.extend(self.partitions.compacted_windows_of_stripe(stripe));
        let mut active = BTreeSet::new();
        for window in windows {
            let base = if let Some(sref) = self.partitions.tile_stripe_ref(window, stripe) {
                let cached = self.tile_cache.get_or_load_tile(sref)?;
                Some(extract_facts_from_tile_view(
                    stripe,
                    &cached.view,
                    cached.aux.as_deref(),
                )?)
            } else {
                None
            };
            let counts = fold_counts(base.as_ref(), window, view.entries(window, stripe));
            let facts = exact_slot_facts(&counts, subject, modality, slot);
            active.extend(facts.into_iter().map(|fact| (window, fact)));
        }
        Ok(active)
    }
}

fn ensure_active_callset(desc: &CallsetDescriptor) -> Result<(), CoreError> {
    match desc.status {
        CallsetStatus::Active => Ok(()),
        CallsetStatus::Shredded => Err(CoreError::CryptoShredded(desc.subject)),
        CallsetStatus::Deleted | CallsetStatus::Replaced { .. } => {
            Err(CoreError::Storage(format!(
                "callset {} is not active ({:?})",
                desc.callset_id.0, desc.status
            )))
        }
    }
}

fn encode_fact_deltas(
    facts: &BTreeSet<WindowFact>,
    sign: i8,
) -> Result<Vec<(WindowId, WalRecord)>, CoreError> {
    let mut out = Vec::with_capacity(facts.len());
    for &(window, fact) in facts {
        out.push((window, fact.to_record(window, sign)?));
    }
    Ok(out)
}
