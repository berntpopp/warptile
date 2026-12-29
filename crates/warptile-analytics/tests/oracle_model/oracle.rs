//! Brute-force scalar [`ReferenceOracle`] state model and callset ingestion/lifecycle mirrors.
//!
//! Deliberately avoids Roaring bitmaps, `MemWAL` delta folding, `64 kb` window splitting, and
//! compacted Super-Tile indices. Query evaluation lives in [`super::oracle_query`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_catalog::{
    CallsetStatus, CallsetSubmission, CompactionOptions, ConsequenceSet, EngineConfig,
    ModalityQcState, PloidyInterval, QueryPolicy,
};
use warptile_core::{
    AlleleFlags, AlleleUid, AssayScope, CallabilityBand, CallsetId, CapsuleVariantRecord, ContigId,
    ContigPloidyKind, FieldId, GlobalSubjectId, LocalSubjectId, LocusAnchor, LogHeteroplasmy,
    LogMicroVaf, MissingQuality, ModalitySlot, ParIntervals, PartitionKind, PloidyException,
    SexKaryotype, SpanningDeletionInterval, SubjectStripeId, SubthresholdWitness, SuperTileId,
    WindowId,
};

/// Scalar alt-allele call stored directly inside an active callset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct RawCall {
    pub allele_uid: AlleleUid,
    pub contig: ContigId,
    pub pos_0based: u32,
    pub dosage: u8,
    pub hom: bool,
    pub phased: bool,
    pub pass: bool,
    pub gq: u8,
    pub somatic_vaf: Option<LogMicroVaf>,
    pub heteroplasmy: Option<LogHeteroplasmy>,
}

/// Unsplit raw reference callability interval (`[start_0based, end_0based_excl)`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RawBandInterval {
    pub contig: ContigId,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub band: CallabilityBand,
}

/// One active germline callset for `(subject, modality)`.
#[derive(Debug, Clone)]
pub struct ActiveGermlineCallset {
    pub callset_id: CallsetId,
    pub germline_calls: Vec<RawCall>,
    pub somatic_calls: Vec<RawCall>,
    pub callability_intervals: Vec<RawBandInterval>,
    pub spanning_deletions: Vec<SpanningDeletionInterval>,
    /// `[start, end)` where the submission says that the genotype is unknown.
    pub no_calls: Vec<(ContigId, u32, u32)>,
    /// `*` copies written in a genotype, by position.
    pub explicit_stars: BTreeMap<(ContigId, u32), u8>,
    pub witnesses: Vec<SubthresholdWitness>,
    pub ploidy_exceptions: Vec<PloidyInterval>,
    /// Copies called by each record and reference block on `[start, end)`; `None` is the usual
    /// number of the contig.
    pub called_copies: Vec<(ContigId, u32, u32, Option<PloidyException>)>,
    /// Reference blocks among [`Self::called_copies`].
    pub blocks: Vec<(ContigId, u32, u32, Option<PloidyException>)>,
    /// Called copies (at most two) of each record that names an allele other than `*`.
    pub record_copies: Vec<RecordCopies>,
}

/// Copies called by one record.
#[derive(Debug, Clone, Copy)]
pub struct RecordCopies {
    pub locus: (ContigId, u32),
    pub allele: Option<AlleleUid>,
    pub copies: u8,
    pub flagged: bool,
}

impl ActiveGermlineCallset {
    /// Copies called on the records of `allele`, if the position has a call of more copies.
    #[must_use]
    pub fn own_copies(&self, allele: Option<AlleleUid>, locus: (ContigId, u32)) -> Option<u8> {
        let here = || self.record_copies.iter().filter(|r| r.locus == locus);
        let own = here().filter(|r| r.allele.is_some() && r.allele == allele);
        let (own, flagged) = own.map(|r| (r.copies, r.flagged)).max()?;
        let by_record = here().any(|r| r.copies > own);
        let by_block = self.blocks.iter().any(|&(contig, start, end, exception)| {
            let covers = contig == locus.0 && start <= locus.1 && locus.1 < end;
            covers && exception.map_or(own == 0 || flagged, |e| e.copy_count() > own)
        });
        (own < 2 && (by_record || by_block)).then_some(own)
    }
}

/// One active somatic (`PartitionKind::SomaticDisjoint`) callset for `(subject, modality)`.
#[derive(Debug, Clone)]
pub struct ActiveSomaticCallset {
    pub callset_id: CallsetId,
    pub somatic_calls: Vec<RawCall>,
}

/// Complete scalar state of one pseudonymized human subject.
#[derive(Debug, Clone)]
pub struct SubjectState {
    pub karyotype: SexKaryotype,
    pub germline: BTreeMap<ModalitySlot, ActiveGermlineCallset>,
    pub somatic: BTreeMap<ModalitySlot, ActiveSomaticCallset>,
}

impl Default for SubjectState {
    fn default() -> Self {
        Self {
            karyotype: SexKaryotype::Unknown,
            germline: BTreeMap::new(),
            somatic: BTreeMap::new(),
        }
    }
}

/// Callset lifecycle metadata retained for capsule read and status verification.
#[derive(Debug, Clone)]
pub struct OracleCallsetMeta {
    pub subject: GlobalSubjectId,
    pub modality: ModalitySlot,
    pub partition: PartitionKind,
    pub capsule_bytes: Vec<u8>,
    pub status: CallsetStatus,
    /// What was submitted, from which the callset can become the current one again.
    pub submission: CallsetSubmission,
    /// `min_dp` of the policy when it was submitted.
    pub min_dp: u32,
    /// The capsule was erased.
    pub purged: bool,
}

/// Scalar per-stripe registration, tombstone, and generation tracking.
#[derive(Debug, Clone, Default)]
pub struct OracleStripeMeta {
    pub registered: BTreeSet<LocalSubjectId>,
    pub tombstoned: BTreeSet<LocalSubjectId>,
    pub generation: u64,
}

impl OracleStripeMeta {
    /// Exact integer 5% threshold (`tombstoned / registered >= 5%`).
    #[must_use]
    pub fn needs_compaction(&self) -> bool {
        let tomb = self.tombstoned.len() as u128;
        let total = self.registered.len() as u128;
        total > 0 && tomb > 0 && tomb.saturating_mul(100) >= total.saturating_mul(5)
    }
}

/// Independent brute-force scalar reference model of `WarptileEngine`.
#[derive(Debug, Clone)]
pub struct ReferenceOracle {
    pub subjects: BTreeMap<GlobalSubjectId, SubjectState>,
    pub shredded: BTreeSet<GlobalSubjectId>,
    pub callsets: BTreeMap<CallsetId, OracleCallsetMeta>,
    pub assay_scopes: BTreeMap<ModalitySlot, AssayScope>,
    pub qc_states: BTreeMap<(WindowId, ModalitySlot), ModalityQcState>,
    pub contig_kinds: BTreeMap<ContigId, ContigPloidyKind>,
    pub par: ParIntervals,
    pub policy: QueryPolicy,
    pub detached_columns: BTreeMap<(SuperTileId, FieldId), (u64, Vec<u8>)>,
    pub annotations: BTreeMap<WindowId, BTreeMap<AlleleUid, ConsequenceSet>>,
    pub stripes: BTreeMap<SubjectStripeId, OracleStripeMeta>,
}

impl ReferenceOracle {
    /// Initializes an empty oracle matching `config`.
    #[must_use]
    pub fn new(config: &EngineConfig) -> Self {
        Self {
            subjects: BTreeMap::new(),
            shredded: BTreeSet::new(),
            callsets: BTreeMap::new(),
            assay_scopes: BTreeMap::new(),
            qc_states: BTreeMap::new(),
            contig_kinds: config.contig_kinds.clone(),
            par: config.par.clone(),
            policy: config.policy,
            detached_columns: BTreeMap::new(),
            annotations: BTreeMap::new(),
            stripes: BTreeMap::new(),
        }
    }

    pub fn register_subject_karyotype(
        &mut self,
        subject: GlobalSubjectId,
        karyotype: SexKaryotype,
    ) {
        self.subjects.entry(subject).or_default().karyotype = karyotype;
    }

    pub const fn set_query_policy(&mut self, policy: QueryPolicy) {
        self.policy = policy;
    }

    pub fn set_assay_scope(&mut self, modality: ModalitySlot, scope: AssayScope) {
        self.assay_scopes.insert(modality, scope);
    }

    pub fn set_modality_site_qc(
        &mut self,
        window: WindowId,
        modality: ModalitySlot,
        qc: ModalityQcState,
    ) {
        self.qc_states.insert((window, modality), qc);
    }

    /// Returns the currently active `CallsetId` for `(subject, modality, partition)`, if any.
    #[must_use]
    pub fn active_callset_id(
        &self,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        partition: PartitionKind,
    ) -> Option<CallsetId> {
        if self.shredded.contains(&subject) {
            return None;
        }
        let state = self.subjects.get(&subject)?;
        match partition {
            PartitionKind::GermlineDiploid => state.germline.get(&modality).map(|c| c.callset_id),
            PartitionKind::SomaticDisjoint => state.somatic.get(&modality).map(|c| c.callset_id),
        }
    }

    /// Ingests a new callset into the oracle.
    pub fn ingest_callset(&mut self, sub: &CallsetSubmission) {
        assert!(
            !self.shredded.contains(&sub.subject),
            "oracle ingest called on shredded subject {}",
            sub.subject.0
        );
        self.install_callset(sub);
    }

    /// Replaces `old_callset` with `new_sub` atomically in the oracle.
    pub fn replace_callset(&mut self, old_callset: CallsetId, new_sub: &CallsetSubmission) {
        if let Some(meta) = self.callsets.get_mut(&old_callset) {
            meta.status = CallsetStatus::Replaced {
                by: new_sub.callset_id,
            };
        }
        self.install_callset(new_sub);
    }

    pub(super) fn install_callset(&mut self, sub: &CallsetSubmission) {
        let stripe = sub.subject.stripe_id().unwrap();
        let local = sub.subject.local_id();
        let meta = self.stripes.entry(stripe).or_default();
        meta.registered.insert(local);
        meta.tombstoned.remove(&local);

        self.callsets.insert(
            sub.callset_id,
            OracleCallsetMeta {
                subject: sub.subject,
                modality: sub.modality,
                partition: sub.partition,
                capsule_bytes: sub.capsule_bytes.clone(),
                status: CallsetStatus::Active,
                submission: sub.clone(),
                min_dp: self.policy.min_dp,
                purged: false,
            },
        );

        let entry = self.subjects.entry(sub.subject).or_default();
        match sub.partition {
            PartitionKind::GermlineDiploid => {
                let parsed = parse_germline_submission(sub, self.policy.min_dp);
                entry.germline.insert(sub.modality, parsed);
            }
            PartitionKind::SomaticDisjoint => {
                let parsed = parse_somatic_submission(sub);
                entry.somatic.insert(sub.modality, parsed);
            }
        }
    }

    /// Retracts an active callset and tombstones the subject if no active callsets remain.
    pub fn delete_callset(&mut self, callset_id: CallsetId) {
        self.retire_callset(callset_id, CallsetStatus::Deleted);
    }

    /// Removes the genotypes of an active callset, which gets `status`.
    pub fn retire_callset(&mut self, callset_id: CallsetId, status: CallsetStatus) {
        let meta = self.callsets.get_mut(&callset_id).unwrap();
        meta.status = status;
        let subject = meta.subject;
        let modality = meta.modality;
        let partition = meta.partition;

        if let Some(state) = self.subjects.get_mut(&subject) {
            match partition {
                PartitionKind::GermlineDiploid => {
                    state.germline.remove(&modality);
                }
                PartitionKind::SomaticDisjoint => {
                    state.somatic.remove(&modality);
                }
            }
            let still_active = !state.germline.is_empty() || !state.somatic.is_empty();
            let stripe = subject.stripe_id().unwrap();
            let local = subject.local_id();
            if let Some(sm) = self.stripes.get_mut(&stripe)
                && !still_active
                && sm.registered.contains(&local)
            {
                sm.tombstoned.insert(local);
            }
        }
    }

    /// GDPR crypto-shreds `subject`; returns `true` iff newly shredded.
    pub fn shred_subject(&mut self, subject: GlobalSubjectId) -> bool {
        let newly = self.shredded.insert(subject);
        for meta in self.callsets.values_mut() {
            if meta.subject == subject {
                meta.status = CallsetStatus::Shredded;
            }
        }
        if let Some(state) = self.subjects.get_mut(&subject) {
            state.karyotype = SexKaryotype::Unknown;
            state.germline.clear();
            state.somatic.clear();
        }
        let stripe = subject.stripe_id().unwrap();
        let local = subject.local_id();
        if let Some(sm) = self.stripes.get_mut(&stripe)
            && sm.registered.contains(&local)
        {
            sm.tombstoned.insert(local);
        }
        newly
    }

    /// Mirrors `swap_detached_column`, returning the expected monotonic version.
    pub fn swap_detached_column(
        &mut self,
        super_tile: SuperTileId,
        field: FieldId,
        payload: &[u8],
    ) -> u64 {
        let prev = self
            .detached_columns
            .get(&(super_tile, field))
            .map_or(0, |(v, _)| *v);
        let next = prev + 1;
        self.detached_columns
            .insert((super_tile, field), (next, payload.to_vec()));
        next
    }

    /// Mirrors `read_detached_column`.
    #[must_use]
    pub fn read_detached_column(&self, super_tile: SuperTileId, field: FieldId) -> Option<&[u8]> {
        self.detached_columns
            .get(&(super_tile, field))
            .map(|(_, bytes)| bytes.as_slice())
    }

    /// Mirrors `set_allele_consequence`.
    pub fn set_allele_consequence(&mut self, allele_uid: AlleleUid, consequences: ConsequenceSet) {
        let (contig, pos, _) = decode_linear_locus(&allele_uid).unwrap();
        let (window, _) = WindowId::from_linear_pos(contig, pos);
        let table = self.annotations.entry(window).or_default();
        if consequences.is_empty() {
            table.remove(&allele_uid);
        } else {
            table.insert(allele_uid, consequences);
        }
    }

    /// Mirrors `compact_stripe`, returning `Some(new_generation)` iff compaction should run.
    pub fn compact_stripe(
        &mut self,
        stripe: SubjectStripeId,
        options: CompactionOptions,
    ) -> Option<u64> {
        let sm = self.stripes.get_mut(&stripe)?;
        if !sm.needs_compaction() && !options.force {
            return None;
        }
        let purged: Vec<LocalSubjectId> = sm.tombstoned.iter().copied().collect();
        for local in purged {
            sm.registered.remove(&local);
        }
        sm.tombstoned.clear();
        sm.generation += 1;
        Some(sm.generation)
    }

    /// Returns the expected compaction generation for `stripe`.
    #[must_use]
    pub fn stripe_generation(&self, stripe: SubjectStripeId) -> u64 {
        self.stripes.get(&stripe).map_or(0, |s| s.generation)
    }
}

#[allow(clippy::too_many_lines)]
fn parse_germline_submission(sub: &CallsetSubmission, min_dp: u32) -> ActiveGermlineCallset {
    let mut germline_calls = BTreeSet::new();
    let mut somatic_calls = BTreeSet::new();
    let mut callability_intervals = Vec::new();
    let mut no_calls = Vec::new();
    let mut witnesses: BTreeSet<(ContigId, u32, AlleleUid, u16, u16, u16)> = BTreeSet::new();
    let mut explicit_stars: BTreeMap<(ContigId, u32), u8> = BTreeMap::new();
    let mut called_copies = Vec::new();
    let mut record_copies = Vec::new();
    let mut blocks = Vec::new();

    for rec in &sub.records {
        let Some((contig, pos, _)) = record_linear_locus(rec) else {
            continue;
        };
        let is_star = rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR);
        let idx = rec.source_alt_index.max(1);
        let dosage = rec.gt.alt_dosage_for(idx);
        if dosage > 0 && is_star {
            let copies = explicit_stars.entry((contig, pos)).or_default();
            *copies = (*copies).max(dosage);
        } else if dosage > 0 {
            let call = build_raw_call(rec, contig, pos, idx, dosage);
            if rec.partition == PartitionKind::SomaticDisjoint {
                somatic_calls.insert(call);
            } else {
                germline_calls.insert(call);
            }
        }
        let called = rec.gt.alleles.iter().flatten();
        if called.clone().count() > 0 && called.clone().all(|a| *a == 0) {
            let gq = (!rec.missing.contains(MissingQuality::GQ)).then_some(rec.gq);
            let dp = (!rec.missing.contains(MissingQuality::DP)).then_some(rec.dp);
            let band = CallabilityBand::from_call(gq, dp, min_dp);
            callability_intervals.push(RawBandInterval {
                contig,
                start_0based: pos,
                end_0based_excl: pos + 1,
                band,
            });
            if !is_star && let Some(w) = derive_record_witness(rec, contig, pos) {
                witnesses.insert(w);
            }
        }
        if rec.partition == PartitionKind::GermlineDiploid {
            record_copies.push(RecordCopies {
                locus: (contig, pos),
                allele: (!is_star).then_some(rec.allele_uid),
                copies: rec
                    .gt
                    .alleles
                    .iter()
                    .flatten()
                    .take(2)
                    .fold(0, |n, _| n + 1),
                flagged: rec.ploidy_override == Some(PloidyException::Haploid),
            });
        }
        if rec.gt.alleles.iter().flatten().count() == 0 {
            no_calls.push((contig, pos, pos + 1));
        } else {
            called_copies.push((contig, pos, pos + 1, rec.ploidy_override));
        }
    }
    for block in &sub.ref_blocks {
        callability_intervals.push(RawBandInterval {
            contig: block.contig,
            start_0based: block.start_0based,
            end_0based_excl: block.end_0based_excl,
            band: block.band,
        });
        if block.band == CallabilityBand::Band0Uncallable {
            no_calls.push((block.contig, block.start_0based, block.end_0based_excl));
        } else {
            let (start, end) = (block.start_0based, block.end_0based_excl);
            called_copies.push((block.contig, start, end, block.attrs.ploidy));
            blocks.push((block.contig, start, end, block.attrs.ploidy));
        }
    }
    for wit in &sub.witnesses {
        if SubthresholdWitness::qualifies(wit.ad_alt, wit.vaf_bps) {
            witnesses.insert((
                wit.contig,
                wit.pos_0based,
                wit.allele_uid,
                wit.ad_alt,
                wit.dp,
                wit.vaf_bps,
            ));
        }
    }

    let witness_vec = witnesses
        .into_iter()
        .map(
            |(contig, pos_0based, allele_uid, ad_alt, dp, vaf_bps)| SubthresholdWitness {
                allele_uid,
                contig,
                pos_0based,
                ad_alt,
                dp,
                vaf_bps,
            },
        )
        .collect();

    ActiveGermlineCallset {
        callset_id: sub.callset_id,
        germline_calls: germline_calls.into_iter().collect(),
        somatic_calls: somatic_calls.into_iter().collect(),
        callability_intervals,
        spanning_deletions: sub.spanning_deletions.clone(),
        no_calls,
        explicit_stars,
        witnesses: witness_vec,
        ploidy_exceptions: sub.ploidy_exceptions.clone(),
        called_copies,
        blocks,
        record_copies,
    }
}

fn parse_somatic_submission(sub: &CallsetSubmission) -> ActiveSomaticCallset {
    let mut somatic_calls = BTreeSet::new();
    for rec in &sub.records {
        let Some((contig, pos, _)) = record_linear_locus(rec) else {
            continue;
        };
        if rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            continue;
        }
        let idx = rec.source_alt_index.max(1);
        let dosage = rec.gt.alt_dosage_for(idx);
        if dosage > 0 {
            somatic_calls.insert(build_raw_call(rec, contig, pos, idx, dosage));
        }
    }
    ActiveSomaticCallset {
        callset_id: sub.callset_id,
        somatic_calls: somatic_calls.into_iter().collect(),
    }
}

fn build_raw_call(
    rec: &CapsuleVariantRecord,
    contig: ContigId,
    pos: u32,
    idx: u16,
    dosage: u8,
) -> RawCall {
    RawCall {
        allele_uid: rec.allele_uid,
        contig,
        pos_0based: pos,
        dosage,
        hom: rec.gt.is_hom_alt(idx),
        phased: rec.gt.phased || rec.phase.phased,
        pass: rec.filter.iter().all(|f| f == "PASS"),
        gq: rec.gq,
        somatic_vaf: rec.somatic_vaf,
        heteroplasmy: rec.heteroplasmy,
    }
}

fn derive_record_witness(
    rec: &CapsuleVariantRecord,
    contig: ContigId,
    pos: u32,
) -> Option<(ContigId, u32, AlleleUid, u16, u16, u16)> {
    let alt = rec.alt_depth?;
    let vaf = if rec.dp == 0 {
        0
    } else {
        (u64::from(alt).saturating_mul(10_000) / u64::from(rec.dp)).min(u64::from(u16::MAX))
    };
    let ad_alt = u16::try_from(alt).unwrap_or(u16::MAX);
    let vaf_bps = u16::try_from(vaf).unwrap_or(u16::MAX);
    SubthresholdWitness::qualifies(ad_alt, vaf_bps).then(|| {
        let dp = u16::try_from(rec.dp).unwrap_or(u16::MAX);
        (contig, pos, rec.allele_uid, ad_alt, dp, vaf_bps)
    })
}

const fn record_linear_locus(rec: &CapsuleVariantRecord) -> Option<(ContigId, u32, u32)> {
    match rec.anchor {
        LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        } => Some((contig, pos_0based, ref_len)),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            end_0based,
            ..
        } => Some((
            contig,
            start_0based,
            end_0based.saturating_sub(start_0based),
        )),
        LocusAnchor::GraphSnarl { .. } => None,
    }
}

/// Independently decodes linear `(contig, start, span)` from [`AlleleUid::anchor_sort_key`].
#[must_use]
pub fn decode_linear_locus(uid: &AlleleUid) -> Option<(ContigId, u32, u32)> {
    let k = &uid.anchor_sort_key;
    match k[0] {
        1 => {
            let contig = ContigId(u16::from_be_bytes([k[1], k[2]]));
            let start = u32::from_be_bytes([k[4], k[5], k[6], k[7]]);
            let span = u32::from_be_bytes([k[8], k[9], k[10], k[11]]);
            Some((contig, start, span))
        }
        3 => {
            let contig = ContigId(u16::from_be_bytes([k[1], k[2]]));
            let start = u32::from_be_bytes([k[3], k[4], k[5], k[6]]);
            let end = u32::from_be_bytes([k[7], k[8], k[9], k[10]]);
            Some((contig, start, end.checked_sub(start)?))
        }
        _ => None,
    }
}
