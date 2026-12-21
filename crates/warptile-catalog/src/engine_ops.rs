//! Metadata registration, callset ingestion, `v1 -> v2` replacement, deletion, and O(1) GDPR
//! crypto-shredding on [`WarptileEngine`].

use std::collections::BTreeSet;

use warptile_core::{
    AssayScope, BlobPackId, CallsetId, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId,
    ModalitySlot, ParIntervals, PartitionKind, SexKaryotype, SubjectStripeId, WindowId,
};

use crate::blob_pack::BlobPackDescriptor;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::facts::{SlotKind, WindowFact, derive_callset_facts};
use crate::frame::{hex_encode, len_u64};
use crate::manifest::{CallsetDescriptor, HeaderTemplateEntry, ModalityQcState, QueryPolicy};
use crate::memwal::{CATALOG_WINDOW, CallsetRegistration, RetireReason, WalRecord, WalShardKey};
use crate::model::{CallsetStatus, CallsetSubmission, IngestReceipt};
use crate::stripe_state::fold_counts;

impl WarptileEngine {
    /// Registers or updates the sex karyotype of `subject` for `PAR`/`non-PAR` ploidy calculation.
    pub fn register_subject_karyotype(
        &mut self,
        subject: GlobalSubjectId,
        karyotype: SexKaryotype,
    ) {
        self.staged.karyotypes.insert(subject, karyotype);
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

    /// Ingests an immutable callset: stores opaque `.warp` bytes in a `.blob` pack, buffers
    /// `+1` `CapsuleDeltaEvent`s in the stripe-sharded `MemWAL`, and activates the subject's
    /// modality bit in `StripeMvccVector`.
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
        let (location, sealed) = self
            .packs
            .append_capsule(submission.callset_id, &submission.capsule_bytes)
            .await?;
        let sealed_pack = self.record_sealed_pack(sealed);
        let header_template =
            self.record_header_template(submission.callset_id, submission.header_template_sha256);
        self.staged.callsets.insert(
            submission.callset_id,
            CallsetDescriptor {
                callset_id: submission.callset_id,
                subject: submission.subject,
                modality: submission.modality,
                partition: submission.partition,
                location,
                status: CallsetStatus::Active,
                header_template,
            },
        );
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
            }),
        );
        let added_events = self.append_wal_records(stripe, encoded)?;
        self.activate_subject_slot(
            stripe,
            submission.subject,
            submission.modality,
            submission.partition,
        );
        Ok(IngestReceipt {
            callset_id: submission.callset_id,
            location,
            sealed_pack,
            added_events,
            retracted_events: 0,
        })
    }

    /// Atomically replaces an active `v1` callset with `v2` for the same `(subject, modality,
    /// partition)`, emitting exact `-v1` / `+v2` symmetric-diff `CapsuleDeltaEvent`s into `MemWAL`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `old_callset` is unknown, [`CoreError::CryptoShredded`]
    /// if the subject was shredded, or [`CoreError::Storage`] on inactive/mismatched slots.
    pub async fn replace_callset(
        &mut self,
        old_callset: CallsetId,
        new_submission: CallsetSubmission,
    ) -> Result<IngestReceipt, CoreError> {
        let old = self
            .staged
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
        let old_facts = self.collect_slot_facts(stripe, old.subject, old.modality, slot);
        let new_facts = derive_callset_facts(&new_submission, self.staged.policy.min_dp)?;
        let retract_set: BTreeSet<WindowFact> = old_facts.difference(&new_facts).copied().collect();
        let add_set: BTreeSet<WindowFact> = new_facts.difference(&old_facts).copied().collect();
        let retract_records = encode_fact_deltas(&retract_set, -1)?;
        let add_records = encode_fact_deltas(&add_set, 1)?;
        let (location, sealed) = self
            .packs
            .append_capsule(new_submission.callset_id, &new_submission.capsule_bytes)
            .await?;
        let sealed_pack = self.record_sealed_pack(sealed);
        let header_template = self.record_header_template(
            new_submission.callset_id,
            new_submission.header_template_sha256,
        );
        if let Some(entry) = self.staged.callsets.get_mut(&old_callset) {
            entry.status = CallsetStatus::Replaced {
                by: new_submission.callset_id,
            };
        }
        self.staged.callsets.insert(
            new_submission.callset_id,
            CallsetDescriptor {
                callset_id: new_submission.callset_id,
                subject: new_submission.subject,
                modality: new_submission.modality,
                partition: new_submission.partition,
                location,
                status: CallsetStatus::Active,
                header_template,
            },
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
        self.wal.append(
            catalog_shard,
            WalRecord::RegisterCallset(CallsetRegistration {
                callset_id: new_submission.callset_id,
                subject: new_submission.subject,
                modality: new_submission.modality,
                partition: new_submission.partition,
                location,
                replaces: Some(old_callset),
            }),
        );
        let retracted_events = self.append_wal_records(stripe, retract_records)?;
        let added_events = self.append_wal_records(stripe, add_records)?;
        self.activate_subject_slot(
            stripe,
            new_submission.subject,
            new_submission.modality,
            new_submission.partition,
        );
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
            .staged
            .callsets
            .get(&callset)
            .cloned()
            .ok_or_else(|| CoreError::NotFound(format!("callset {}", callset.0)))?;
        ensure_active_callset(&desc)?;
        let stripe = desc.subject.stripe_id()?;
        let local = desc.subject.local_id();
        let slot = SlotKind::of(desc.partition);
        let old_facts = self.collect_slot_facts(stripe, desc.subject, desc.modality, slot);
        let retract_records = encode_fact_deltas(&old_facts, -1)?;
        if let Some(entry) = self.staged.callsets.get_mut(&callset) {
            entry.status = CallsetStatus::Deleted;
        }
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
        let still_active = self
            .staged
            .callsets
            .values()
            .any(|c| c.subject == desc.subject && c.status == CallsetStatus::Active);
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
        }
        Ok(())
    }

    /// Irreversibly GDPR crypto-shreds `subject` in O(1) by flipping a single tombstone bit in
    /// `StripeMvccVector` and marking all callsets of `subject` as shredded.
    ///
    /// Returns `true` if `subject` was newly shredded, `false` if already shredded.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the subject stripe exceeds `u32::MAX`.
    pub fn shred_subject(&mut self, subject: GlobalSubjectId) -> Result<bool, CoreError> {
        let stripe = subject.stripe_id()?;
        let local = subject.local_id();
        let newly_shredded = self.staged.shredded_subjects.insert(subject);
        for desc in self.staged.callsets.values_mut() {
            if desc.subject == subject {
                desc.status = CallsetStatus::Shredded;
            }
        }
        if let Some(vector) = self.vectors.get_mut(&stripe)
            && vector.is_registered(local)
        {
            vector.tombstone(local);
            self.dirty_vectors.insert(stripe);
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

    fn ensure_not_shredded(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        if self.staged.shredded_subjects.contains(&subject) {
            return Err(CoreError::CryptoShredded(subject));
        }
        Ok(())
    }

    fn ensure_fresh_callset_id(&self, callset_id: CallsetId) -> Result<(), CoreError> {
        if self.staged.callsets.contains_key(&callset_id) {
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
        self.staged.callsets.values().any(|c| {
            c.status == CallsetStatus::Active
                && c.subject == subject
                && c.modality == modality
                && c.partition == partition
        })
    }

    fn record_sealed_pack(&mut self, sealed: Option<BlobPackDescriptor>) -> Option<BlobPackId> {
        sealed.map(|desc| {
            let id = desc.pack_id;
            self.staged.blob_packs.insert(id, desc);
            id
        })
    }

    fn record_header_template(
        &mut self,
        callset_id: CallsetId,
        sha256: Option<[u8; 32]>,
    ) -> Option<String> {
        let digest = sha256?;
        let hex = hex_encode(&digest);
        self.staged
            .header_templates
            .entry(hex.clone())
            .and_modify(|e| e.ref_count = e.ref_count.saturating_add(1))
            .or_insert(HeaderTemplateEntry {
                first_callset: callset_id,
                ref_count: 1,
            });
        Some(hex)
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
    ) -> BTreeSet<WindowFact> {
        let view = self.wal.view();
        let mut windows = view.windows_of_stripe(stripe);
        windows.extend(
            self.states
                .keys()
                .filter(|(_, s)| *s == stripe)
                .map(|(w, _)| *w),
        );
        let mut active = BTreeSet::new();
        for window in windows {
            let base = self.states.get(&(window, stripe)).map(|s| &s.facts);
            let counts = fold_counts(base, window, view.entries(window, stripe));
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
        active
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

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{
        AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CapsuleVariantRecord,
        CoordSystemDigest, GenotypeCall, LocalSubjectId, LocusAnchor, PhaseInfo,
        ReferenceBlockInterval, VariantClass,
    };

    use super::*;
    use crate::engine::EngineConfig;
    use crate::model::LocusQuery;

    fn snv_record(chr: ContigId, pos: u32) -> (AlleleUid, CapsuleVariantRecord) {
        let anchor = LocusAnchor::Linear {
            contig: chr,
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"C".to_vec(),
        };
        let uid = AlleleUid::compute(
            CoordSystemDigest::from_descriptor("test"),
            &anchor,
            &payload,
        );
        let rec = CapsuleVariantRecord {
            allele_uid: uid,
            anchor,
            payload,
            flags: AlleleFlags::IS_SNV,
            partition: PartitionKind::GermlineDiploid,
            gt: GenotypeCall::diploid(Some(0), Some(1), false),
            phase: PhaseInfo::default(),
            filter: vec!["PASS".to_owned()],
            gq: 40,
            dp: 30,
            alt_depth: None,
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: 1,
            record_id: None,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override: None,
            ext_tags: Vec::new(),
        };
        (uid, rec)
    }

    #[tokio::test]
    async fn header_dedup_delete_reingest_and_mappability_qc() {
        let mut eng = WarptileEngine::init_in_memory(EngineConfig::default())
            .await
            .unwrap();
        let (chr1, pos) = (ContigId(1), 500_u32);
        let (win, _) = WindowId::from_linear_pos(chr1, pos);
        let s = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(3));
        let (allele, rec) = snv_record(chr1, pos);

        let mut c1 = CallsetSubmission::new(
            CallsetId(1),
            s,
            ModalitySlot::TargetedAmplicon,
            PartitionKind::GermlineDiploid,
        );
        c1.header_template_sha256 = Some([0xBB; 32]);
        c1.records.push(rec);
        eng.ingest_callset(c1).await.unwrap();

        let mut qc = ModalityQcState::default();
        qc.resolution_pass.insert(pos);
        eng.set_modality_site_qc(win, ModalitySlot::TargetedAmplicon, qc.clone());
        let q = LocusQuery::at(chr1, pos, VariantClass::Snv).with_allele(allele);
        assert_eq!(eng.query_locus_an(&q).unwrap().ac, 1);

        qc.mappability_fail.push((pos, pos + 1));
        eng.set_modality_site_qc(win, ModalitySlot::TargetedAmplicon, qc);
        assert_eq!(eng.query_locus_an(&q).unwrap().ac, 0);

        let mut qc_ok = ModalityQcState::default();
        qc_ok.resolution_pass.insert(pos);
        eng.set_modality_site_qc(win, ModalitySlot::TargetedAmplicon, qc_ok);

        eng.delete_callset(CallsetId(1)).unwrap();
        assert!(
            eng.stripe_vector(SubjectStripeId(0))
                .unwrap()
                .is_tombstoned(LocalSubjectId(3))
        );
        let mut c2 = CallsetSubmission::new(
            CallsetId(2),
            s,
            ModalitySlot::TargetedAmplicon,
            PartitionKind::GermlineDiploid,
        );
        c2.header_template_sha256 = Some([0xBB; 32]);
        c2.ref_blocks.push(ReferenceBlockInterval {
            contig: chr1,
            start_0based: pos,
            end_0based_excl: pos + 1,
            band: CallabilityBand::Band3HighPass,
            min_dp: 20,
            min_gq: 30,
        });
        eng.ingest_callset(c2).await.unwrap();
        assert!(
            !eng.stripe_vector(SubjectStripeId(0))
                .unwrap()
                .is_tombstoned(LocalSubjectId(3))
        );
        let r = eng.query_locus_an(&q).unwrap();
        assert_eq!((r.ac, r.an.callable_subjects), (0, 1));
        assert_eq!(
            eng.staged_snapshot()
                .header_templates
                .values()
                .next()
                .unwrap()
                .ref_count,
            2
        );
    }
}
