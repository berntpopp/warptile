//! Metadata registration, callset ingestion, `v1 -> v2` replacement, deletion, durable WAL
//! commit + bounded backpressure compaction, and GDPR crypto-shredding on [`WarptileEngine`].

use std::collections::BTreeSet;

use warptile_core::wire::{MAGIC_WARP_V1, MAGIC_WARPENC_V1};
use warptile_core::{
    AssayScope, BlobPackId, CallsetId, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId,
    ModalitySlot, ParIntervals, PartitionKind, SexKaryotype, SubjectStripeId, WindowId,
};

use crate::blob_pack::BlobPackDescriptor;
use crate::compactor::CompactionOptions;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::{DATA_PREFIX, WarptileEngine};
use crate::facts::{SlotKind, WindowFact, derive_callset_facts, fold_counts};
use crate::frame::len_u64;
use crate::manifest::{CallsetDescriptor, HeaderTemplateEntry, ModalityQcState, QueryPolicy};
use crate::memwal::{CATALOG_WINDOW, CallsetRegistration, RetireReason, WalRecord, WalShardKey};
use crate::model::{CallsetStatus, CallsetSubmission, IngestReceipt};
use crate::tile_codec::extract_facts_from_tile_view;

impl WarptileEngine {
    /// Registers or updates the sex karyotype of `subject` for `PAR`/`non-PAR` ploidy calculation.
    pub fn register_subject_karyotype(
        &mut self,
        subject: GlobalSubjectId,
        karyotype: SexKaryotype,
    ) {
        self.partitions
            .set_karyotype(subject, karyotype, &mut self.dirty_partitions);
        if let Ok(stripe) = subject.stripe_id() {
            self.wal.append(
                WalShardKey {
                    window: CATALOG_WINDOW,
                    stripe,
                },
                WalRecord::SetKaryotype { subject, karyotype },
            );
        }
    }

    /// Registers the ploidy classification (`Autosome`, `ChrX`, `ChrY`, `Mitochondrial`) of a contig.
    pub fn set_contig_ploidy_kind(&mut self, contig: ContigId, kind: ContigPloidyKind) {
        self.staged.contig_kinds.insert(contig, kind);
    }

    /// Replaces the pseudoautosomal region (`PAR`) definitions.
    pub fn set_par_intervals(&mut self, par: ParIntervals) {
        self.staged.par = par;
    }

    /// Updates the locus query policy (`min_ref_band`, `min_dp`).
    pub const fn set_query_policy(&mut self, policy: QueryPolicy) {
        self.staged.policy = policy;
    }

    /// Sets the static genomic [`AssayScope`] of `modality`.
    pub fn set_assay_scope(&mut self, modality: ModalitySlot, scope: AssayScope) {
        self.staged.assay_scopes.insert(modality, scope);
    }

    /// Sets mappability, site QC, and targeted resolution pass state for `(window, modality)`.
    pub fn set_modality_site_qc(
        &mut self,
        window: WindowId,
        modality: ModalitySlot,
        qc: ModalityQcState,
    ) {
        self.staged.qc_states.insert((window, modality), qc);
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
        let stripe = submission.subject.stripe_id()?;
        let facts = derive_callset_facts(&submission, self.staged.policy.min_dp)?;
        let encoded = encode_fact_deltas(&facts, 1)?;
        let stored_capsule = self.seal_capsule_if_needed(
            submission.callset_id,
            submission.subject,
            &submission.capsule_bytes,
        )?;
        let (location, sealed) = self
            .packs
            .append_capsule(submission.callset_id, &stored_capsule)
            .await?;
        let is_unsealed = sealed.is_none();
        let sealed_pack = self.record_sealed_pack(sealed);
        self.record_header_template(submission.callset_id, submission.header_template_sha256);

        self.partitions.upsert_callset(
            CallsetDescriptor {
                callset_id: submission.callset_id,
                subject: submission.subject,
                modality: submission.modality,
                partition: submission.partition,
                location,
                status: CallsetStatus::Active,
                header_template_sha256: submission.header_template_sha256,
            },
            &mut self.dirty_partitions,
        );

        let unsealed_capsule = (self.config.durable_wal && is_unsealed).then_some(stored_capsule);
        self.wal.append(
            WalShardKey {
                window: CATALOG_WINDOW,
                stripe,
            },
            WalRecord::RegisterCallset(CallsetRegistration {
                callset_id: submission.callset_id,
                subject: submission.subject,
                modality: submission.modality,
                partition: submission.partition,
                location,
                replaces: None,
                header_template_sha256: submission.header_template_sha256,
                unsealed_capsule,
            }),
        );
        if let Some(pid) = sealed_pack {
            self.wal.clear_sealed_capsule_journals(pid);
        }
        let added_events = self.append_wal_records(stripe, encoded)?;
        self.activate_subject_slot(
            stripe,
            submission.subject,
            submission.modality,
            submission.partition,
        );
        self.enforce_wal_durability_and_backpressure().await?;

        Ok(IngestReceipt {
            callset_id: submission.callset_id,
            location,
            sealed_pack,
            added_events,
            retracted_events: 0,
        })
    }

    /// Atomically replaces an active `v1` callset with `v2` for the same `(subject, modality,
    /// partition)`, emitting exact `-v1` / `+v2` symmetric-diff `CapsuleDeltaEvent`s into `MemWAL`,
    /// persisting a durable `.wal` segment when `durable_wal` is enabled, and enforcing WAL
    /// backpressure thresholds.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `old_callset` is unknown, [`CoreError::CryptoShredded`]
    /// if the subject was shredded, or [`CoreError::Storage`] on inactive/mismatched slots.
    #[expect(
        clippy::too_many_lines,
        reason = "atomic v1 -> v2 diff, capsule append, WAL journal, and backpressure"
    )]
    pub async fn replace_callset(
        &mut self,
        old_callset: CallsetId,
        new_submission: CallsetSubmission,
    ) -> Result<IngestReceipt, CoreError> {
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

        let stored_capsule = self.seal_capsule_if_needed(
            new_submission.callset_id,
            new_submission.subject,
            &new_submission.capsule_bytes,
        )?;
        let (location, sealed) = self
            .packs
            .append_capsule(new_submission.callset_id, &stored_capsule)
            .await?;
        let is_unsealed = sealed.is_none();
        let sealed_pack = self.record_sealed_pack(sealed);
        self.record_header_template(
            new_submission.callset_id,
            new_submission.header_template_sha256,
        );

        let mut retired_old = old;
        retired_old.status = CallsetStatus::Replaced {
            by: new_submission.callset_id,
        };
        self.partitions
            .upsert_callset(retired_old, &mut self.dirty_partitions);
        self.partitions.upsert_callset(
            CallsetDescriptor {
                callset_id: new_submission.callset_id,
                subject: new_submission.subject,
                modality: new_submission.modality,
                partition: new_submission.partition,
                location,
                status: CallsetStatus::Active,
                header_template_sha256: new_submission.header_template_sha256,
            },
            &mut self.dirty_partitions,
        );

        let catalog_shard = WalShardKey {
            window: CATALOG_WINDOW,
            stripe,
        };
        self.wal.append(
            catalog_shard,
            WalRecord::RetireCallset {
                callset_id: old_callset,
                reason: RetireReason::Replaced,
            },
        );
        let unsealed_capsule = (self.config.durable_wal && is_unsealed).then_some(stored_capsule);
        self.wal.append(
            catalog_shard,
            WalRecord::RegisterCallset(CallsetRegistration {
                callset_id: new_submission.callset_id,
                subject: new_submission.subject,
                modality: new_submission.modality,
                partition: new_submission.partition,
                location,
                replaces: Some(old_callset),
                header_template_sha256: new_submission.header_template_sha256,
                unsealed_capsule,
            }),
        );
        if let Some(pid) = sealed_pack {
            self.wal.clear_sealed_capsule_journals(pid);
        }
        let retracted_events = self.append_wal_records(stripe, retract_records)?;
        let added_events = self.append_wal_records(stripe, add_records)?;
        self.activate_subject_slot(
            stripe,
            new_submission.subject,
            new_submission.modality,
            new_submission.partition,
        );
        self.enforce_wal_durability_and_backpressure().await?;

        Ok(IngestReceipt {
            callset_id: new_submission.callset_id,
            location,
            sealed_pack,
            added_events,
            retracted_events,
        })
    }

    /// Retracts an active callset, clears its modality active bit, and flips the subject's
    /// tombstone bit if no active callsets remain for that subject.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if unknown, [`CoreError::CryptoShredded`] if shredded, or
    /// [`CoreError::Storage`] if already inactive.
    pub fn delete_callset(&mut self, callset: CallsetId) -> Result<(), CoreError> {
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

    /// Irreversibly GDPR crypto-shreds `subject`:
    /// - destroys `subject`'s KEK in the attached [`warptile_core::EnvelopeCryptor`] (if any),
    /// - scrubs `subject`'s sex karyotype from `subj/` metadata,
    /// - retracts and marks all callsets of `subject` as [`CallsetStatus::Shredded`],
    /// - purges `subject`'s buffered plaintext entries from `ShardedMemWal`, and
    /// - flips `subject`'s tombstone bit in [`StripeMvccVector`].
    ///
    /// Returns `true` if `subject` was newly shredded, `false` if already shredded.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on invalid stripe IDs or cryptor errors.
    pub fn shred_subject(&mut self, subject: GlobalSubjectId) -> Result<bool, CoreError> {
        let stripe = subject.stripe_id()?;
        let local = subject.local_id();
        if let Some(cryptor) = &self.cryptor {
            cryptor.shred_subject(subject)?;
        }
        let newly_shredded = self.staged.shredded_subjects.insert(subject);
        self.partitions
            .scrub_karyotype(subject, &mut self.dirty_partitions);

        let cids: Vec<CallsetId> = self.partitions.callsets_of(subject).to_vec();
        for cid in cids {
            if let Some(mut desc) = self.partitions.callsets.get(&cid).cloned() {
                desc.status = CallsetStatus::Shredded;
                self.partitions
                    .upsert_callset(desc, &mut self.dirty_partitions);
            }
        }
        self.wal.scrub_subject(subject);

        if let Some(vector) = self.vectors.get_mut(&stripe)
            && vector.is_registered(local)
        {
            for m in ModalitySlot::ALL {
                vector.deactivate(local, m);
            }
            vector.tombstone(local);
            self.dirty_vectors.insert(stripe);
            self.dirty_partitions.touched_stripes.insert(stripe);
        }
        if newly_shredded {
            self.wal.append(
                WalShardKey {
                    window: CATALOG_WINDOW,
                    stripe,
                },
                WalRecord::TombstoneSubject {
                    subject,
                    shredded: true,
                },
            );
        }
        Ok(newly_shredded)
    }

    /// Executes [`Self::shred_subject`], immediately compacts `subject`'s stripe into scrubbed
    /// `.wtl` Super-Tiles, flushes a clean manifest snapshot, and runs
    /// [`Self::gc_unreferenced_objects`] so zero plaintext facts of `subject` survive in
    /// `.wal`, `.wtl`, `.puffin`, or `subj/`.
    ///
    /// # Errors
    /// Propagates shred, compaction, manifest commit, or GC errors.
    pub async fn shred_and_scrub_subject(
        &mut self,
        subject: GlobalSubjectId,
    ) -> Result<bool, CoreError> {
        let newly = self.shred_subject(subject)?;
        let stripe = subject.stripe_id()?;
        if self.vectors.contains_key(&stripe) {
            let _ = self
                .compact_stripe(stripe, CompactionOptions { force: true })
                .await?;
        } else {
            self.flush().await?;
        }
        let _ = self.gc_unreferenced_objects().await?;
        Ok(newly)
    }

    pub(crate) async fn enforce_wal_durability_and_backpressure(
        &mut self,
    ) -> Result<(), CoreError> {
        if self.config.durable_wal {
            let seg_id = self.staged.next_wal_segment;
            if let Some(seg) = self
                .wal
                .persist_pending(&self.store, DATA_PREFIX, seg_id)
                .await?
            {
                self.staged.last_lsn = self.staged.last_lsn.max(seg.last_lsn);
                self.staged.wal_segments.push(seg);
                self.staged.next_wal_segment = seg_id.saturating_add(1);
            }
        }
        let over_bytes = self.wal.estimated_bytes() > self.config.max_wal_bytes;
        let over_entries = self.wal.max_shard_len() > self.config.max_shard_entries;
        if over_bytes || over_entries {
            let active: Vec<SubjectStripeId> = self.wal.active_stripes().into_iter().collect();
            if active.is_empty() {
                let _ = self.flush().await?;
            } else {
                let _ = self
                    .compact_stripes_batch(&active, CompactionOptions { force: true })
                    .await?;
            }
        }
        Ok(())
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

    fn record_sealed_pack(&mut self, sealed: Option<BlobPackDescriptor>) -> Option<BlobPackId> {
        sealed.map(|desc| {
            let id = desc.pack_id;
            self.partitions
                .insert_pack(desc, &mut self.dirty_partitions);
            id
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
            for (fact, count) in counts {
                if count > 0
                    && fact.subject() == subject
                    && fact.modality() == modality
                    && fact.slot() == slot
                {
                    active.insert((window, fact));
                }
            }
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
