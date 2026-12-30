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
use crate::facts::{SlotKind, WindowFact, derive_callset_facts};
use crate::frame::len_u64;
use crate::manifest::{CallsetDescriptor, HeaderTemplateEntry, INGEST_RULES_VERSION};
use crate::memwal::{CATALOG_WINDOW, CallsetRegistration, RetireReason, WalRecord, WalShardKey};
use crate::model::{CallsetStatus, CallsetSubmission, IngestReceipt};

/// State needed to undo one failed change of a callset slot.
pub(crate) struct SlotUndo {
    first_lsn: u64,
    packs: PackMark,
    stripe: SubjectStripeId,
    vector: Option<StripeMvccVector>,
    /// Callset that the change registers.
    new: Option<CallsetId>,
    /// Changed callsets as they were.
    before: Vec<CallsetDescriptor>,
    header: Option<([u8; 32], Option<HeaderTemplateEntry>)>,
}

/// What registering a callset does to its slot.
#[derive(Default)]
pub(crate) struct SlotChange {
    /// The callset is stored beside the current one, if there is one.
    pub(crate) kept: bool,
    pub(crate) replaced: Option<CallsetDescriptor>,
    /// Capsule for the replaced callset, if it has none and is to be usable later.
    pub(crate) aside: Option<Vec<u8>>,
    pub(crate) retracted: FactRecords,
    pub(crate) added: FactRecords,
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
        self.ensure_writable()?;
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
        mut submission: CallsetSubmission,
    ) -> Result<IngestReceipt, CoreError> {
        self.prepare_mutation().await?;
        self.ensure_not_shredded(submission.subject)?;
        self.ensure_fresh_callset_id(submission.callset_id)?;
        if self.has_active_slot(
            submission.subject,
            submission.modality,
            submission.partition,
            submission.domain,
        ) {
            return Err(CoreError::Storage(format!(
                "active {:?} callset already exists for subject {} modality {:?} domain {:?}; use replace_callset",
                submission.partition, submission.subject.0, submission.modality, submission.domain
            )));
        }
        let hidden = if self.may_hide_facts(
            submission.subject,
            submission.modality,
            submission.partition,
        ) {
            self.collect_slot_facts(
                submission.subject.stripe_id()?,
                submission.subject,
                submission.modality,
                SlotKind::of(submission.partition),
            )?
        } else {
            BTreeSet::new()
        };
        let facts = derive_callset_facts(&submission, self.staged.policy.min_dp)?;
        // The facts replace the rows, which take several times their memory.
        submission.records = Vec::new();
        submission.ref_blocks = Vec::new();
        submission.spanning_deletions = Vec::new();
        submission.witnesses = Vec::new();
        let (retracted, added) = encode_fact_changes(&hidden, &facts)?;
        drop((hidden, facts));
        let change = SlotChange {
            retracted,
            added,
            ..SlotChange::default()
        };
        self.register_atomically(&submission, change).await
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
        self.replace_with_capsule(old_callset, new_submission, None)
            .await
    }

    /// Fails unless `new_submission` can replace `old_callset`, which is returned.
    pub(crate) fn check_replacement(
        &self,
        old_callset: CallsetId,
        new_submission: &CallsetSubmission,
    ) -> Result<CallsetDescriptor, CoreError> {
        let old = self.partitions.callsets.known(old_callset)?;
        ensure_active_callset(&old)?;
        self.ensure_not_shredded(old.subject)?;
        self.ensure_fresh_callset_id(new_submission.callset_id)?;
        if new_submission.subject != old.subject
            || new_submission.modality != old.modality
            || new_submission.partition != old.partition
            || new_submission.domain != old.domain
        {
            return Err(CoreError::Storage(format!(
                "replacement callset {} does not match subject/modality/partition/domain of callset {}",
                new_submission.callset_id.0, old_callset.0
            )));
        }
        self.ensure_no_active_sibling_domain(&old, "replace")?;
        Ok(old)
    }

    /// Replaces the callset `old` by `new_submission`, which has `new_facts`. The old one gets the
    /// capsule `aside` if it has none.
    pub(crate) async fn replace_by_facts(
        &mut self,
        old: CallsetDescriptor,
        new_submission: &CallsetSubmission,
        new_facts: &BTreeSet<WindowFact>,
        aside: Option<Vec<u8>>,
    ) -> Result<IngestReceipt, CoreError> {
        let stripe = old.subject.stripe_id()?;
        let slot = SlotKind::of(old.partition);
        let old_facts = self.collect_slot_facts(stripe, old.subject, old.modality, slot)?;
        let (retracted, added) = encode_fact_changes(&old_facts, new_facts)?;
        let change = SlotChange {
            kept: false,
            replaced: Some(old),
            aside,
            retracted,
            added,
        };
        self.register_atomically(new_submission, change).await
    }

    /// State before a change of `stripe` that registers `new` and changes the callsets `before`.
    pub(crate) fn slot_undo(
        &self,
        stripe: SubjectStripeId,
        new: Option<&CallsetSubmission>,
        before: Vec<CallsetDescriptor>,
    ) -> SlotUndo {
        let header = new.and_then(|n| n.header_template_sha256);
        SlotUndo {
            first_lsn: self.wal.last_lsn().saturating_add(1),
            packs: self.packs.mark(),
            stripe,
            vector: self.vectors.get(&stripe).cloned(),
            new: new.map(|n| n.callset_id),
            before,
            header: header.map(|sha| (sha, self.staged.header_templates.get(&sha).copied())),
        }
    }

    /// Registers `submission`, appends its capsule and the changes of facts, and makes everything
    /// durable. On error the engine is left exactly as it was before the call.
    pub(crate) async fn register_atomically(
        &mut self,
        submission: &CallsetSubmission,
        change: SlotChange,
    ) -> Result<IngestReceipt, CoreError> {
        let stripe = submission.subject.stripe_id()?;
        let before = change.replaced.iter().cloned().collect();
        let undo = self.slot_undo(stripe, Some(submission), before);
        let result = self.register_and_persist(submission, change).await;
        self.settle(result, undo).await
    }

    /// Ends a change of a slot: undoes it if it failed.
    pub(crate) async fn settle<T>(
        &mut self,
        result: Result<T, CoreError>,
        undo: SlotUndo,
    ) -> Result<T, CoreError> {
        if result.is_ok() {
            // The change is already acknowledged. If compaction fails now, the next mutation
            // retries it first and reports the error.
            let _ = self.relieve_backpressure().await;
        } else {
            self.undo_slot_change(undo);
        }
        result
    }

    #[allow(clippy::too_many_lines)]
    async fn register_and_persist(
        &mut self,
        submission: &CallsetSubmission,
        change: SlotChange,
    ) -> Result<IngestReceipt, CoreError> {
        let SlotChange {
            kept,
            replaced,
            aside,
            retracted,
            added,
        } = change;
        let stripe = submission.subject.stripe_id()?;
        let catalog_shard = WalShardKey {
            window: CATALOG_WINDOW,
            stripe,
        };
        let callset_id = submission.callset_id;
        if aside.is_some() && !submission.capsule_bytes.is_empty() {
            return Err(CoreError::Codec(
                "only one of the two callsets can get a capsule".to_owned(),
            ));
        }
        let (location, mut sealed, unsealed_capsule) = self
            .append_or_skip_capsule(callset_id, submission.subject, &submission.capsule_bytes)
            .await?;
        self.record_header_template(callset_id, submission.header_template_sha256);

        let retired_id = replaced.as_ref().map(|old| old.callset_id);
        if let Some(mut old) = replaced {
            if aside.is_some() {
                sealed = self.secure_capsule(&mut old, aside.as_deref()).await?;
            }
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
        let status = if kept {
            CallsetStatus::Kept
        } else {
            CallsetStatus::Active
        };
        self.partitions.upsert_callset(
            CallsetDescriptor {
                callset_id,
                subject: submission.subject,
                modality: submission.modality,
                partition: submission.partition,
                location,
                status,
                header_template_sha256: submission.header_template_sha256,
                ingest_rules: INGEST_RULES_VERSION,
                domain: submission.domain,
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
                kept,
                domain: submission.domain,
            }),
        );
        self.log_sealed_pack(catalog_shard, sealed.as_ref());
        let retracted_events = self.append_wal_records(stripe, retracted)?;
        let added_events = self.append_wal_records(stripe, added)?;
        if kept {
            // The stripe needs a vector to be compacted, which is what empties its log.
            self.vector_of(stripe);
        } else {
            self.activate_subject_slot(
                stripe,
                submission.subject,
                submission.modality,
                submission.partition,
            );
        }
        if self.config.durable_wal {
            self.persist_wal().await?;
        }

        let sealed_pack = sealed.map(|desc| {
            let pack_id = desc.pack_id;
            self.commit_sealed_pack(desc);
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

    fn undo_slot_change(&mut self, undo: SlotUndo) {
        self.wal.truncate_from(undo.first_lsn);
        if let Some(open) = self.packs.open_builder()
            && open.is_full()
        {
            // The full pack may already be listed as sealed; nothing references it any more.
            let pack_id = open.pack_id();
            self.partitions.blob_packs.remove(pack_id);
        }
        self.packs.rollback_to(undo.packs);
        if let Some(new) = undo.new {
            self.partitions.remove_callset(new);
        }
        for old in undo.before {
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

    /// Removes an active callset and flips the subject's tombstone bit if no active callsets remain
    /// for that subject. The deletion is durable after the next `flush()` or durable ingest.
    ///
    /// A germline callset only loses its modality active bit, which hides its facts from every
    /// read. They leave the store when the stripe is compacted, or when the slot gets a new callset.
    /// Somatic callsets have no such bit, so their facts are retracted one by one.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if unknown, [`CoreError::CryptoShredded`] if shredded, or
    /// [`CoreError::Storage`] if already inactive.
    pub fn delete_callset(&mut self, callset: CallsetId) -> Result<(), CoreError> {
        self.ensure_writable()?;
        self.ensure_no_bulk_session()?;
        let desc = self.partitions.callsets.known(callset)?;
        ensure_active_callset(&desc)?;
        self.retire_active(&desc, CallsetStatus::Deleted, RetireReason::Deleted)
    }

    /// Ends the contribution of an active callset. A germline callset only loses its active bit.
    pub(crate) fn retire_active(
        &mut self,
        desc: &CallsetDescriptor,
        status: CallsetStatus,
        reason: RetireReason,
    ) -> Result<(), CoreError> {
        let stripe = desc.subject.stripe_id()?;
        let local = desc.subject.local_id();
        let slot = SlotKind::of(desc.partition);
        self.ensure_no_active_sibling_domain(desc, "retire")?;
        let retract_records = match slot {
            SlotKind::Germline => Vec::new(),
            SlotKind::Somatic => encode_fact_deltas(
                &self.collect_slot_facts(stripe, desc.subject, desc.modality, slot)?,
                -1,
            )?,
        };

        let mut retired = desc.clone();
        retired.status = status;
        self.partitions
            .upsert_callset(retired, &mut self.dirty_partitions);

        let catalog_shard = WalShardKey {
            window: CATALOG_WINDOW,
            stripe,
        };
        self.wal.append(
            catalog_shard,
            WalRecord::RetireCallset {
                callset_id: desc.callset_id,
                reason,
            },
        );
        self.append_wal_records(stripe, retract_records)?;
        let still_active = self.has_any_active_callset(desc.subject);
        if let Some(vector) = self.vectors.get_mut(&stripe) {
            self.deactivated.note(vector);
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
    pub(crate) async fn append_or_skip_capsule(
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

    pub(crate) fn ensure_not_shredded(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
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

    pub(crate) fn ensure_fresh_callset_id(&self, callset_id: CallsetId) -> Result<(), CoreError> {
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
        domain: warptile_core::CallsetDomain,
    ) -> bool {
        self.partitions.callsets_of(subject).iter().any(|cid| {
            self.partitions.callsets.get(cid).is_some_and(|c| {
                c.status == CallsetStatus::Active
                    && c.modality == modality
                    && c.partition == partition
                    && c.domain == domain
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

    fn vector_of(&mut self, stripe: SubjectStripeId) -> &mut StripeMvccVector {
        self.dirty_vectors.insert(stripe);
        self.dirty_partitions.touched_stripes.insert(stripe);
        self.vectors
            .entry(stripe)
            .or_insert_with(|| StripeMvccVector::new(stripe))
    }

    pub(crate) fn activate_subject_slot(
        &mut self,
        stripe: SubjectStripeId,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        partition: PartitionKind,
    ) {
        let local = subject.local_id();
        let vector = self.vector_of(stripe);
        vector.untombstone(local);
        match partition {
            PartitionKind::GermlineDiploid => vector.activate(local, modality),
            PartitionKind::SomaticDisjoint => {
                vector.register_subject(local);
            }
        }
    }

    pub(crate) fn append_wal_records(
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
}

pub(crate) type FactRecords = Vec<(WindowId, WalRecord)>;

/// Records that retract what only `old` has, and those that add what only `new` has.
pub(crate) fn encode_fact_changes(
    old: &BTreeSet<WindowFact>,
    new: &BTreeSet<WindowFact>,
) -> Result<(FactRecords, FactRecords), CoreError> {
    let retracted: BTreeSet<WindowFact> = old.difference(new).copied().collect();
    let added: BTreeSet<WindowFact> = new.difference(old).copied().collect();
    Ok((
        encode_fact_deltas(&retracted, -1)?,
        encode_fact_deltas(&added, 1)?,
    ))
}

pub(crate) fn ensure_active_callset(desc: &CallsetDescriptor) -> Result<(), CoreError> {
    match desc.status {
        CallsetStatus::Active => Ok(()),
        CallsetStatus::Shredded => Err(CoreError::CryptoShredded(desc.subject)),
        CallsetStatus::Deleted | CallsetStatus::Kept | CallsetStatus::Replaced { .. } => {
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
