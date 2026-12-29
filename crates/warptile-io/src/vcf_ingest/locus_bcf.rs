//! Zero-capsule direct-fact streaming ingest fast path for `StorageProfile::LocusBcf` (and
//! fallback windows of `StorageProfile::LocusGt`) when `skip_sealing == true` (#69).
//!
//! Never constructs persistent `WarpCapsuleData`, never invokes `fields.project_site()` for
//! hom-ref or plain ALT calls, and never calls `pack_records()`. Plain hom-ref calls coalesce
//! directly into `Vec<ReferenceBlockInterval>` via [`CallabilityRun`] and [`RefPlan`], plain
//! diploid ALT calls emit [`CallFact`]s directly from the 8-byte [`Cell`], and qualifying
//! witnesses (`ad_alt >= min_witness_ad`) emit [`SubthresholdWitness`] directly. Rare exotic cells
//! (local alleles `LAA`/`LAD`, half/haploid calls, co-located lines, gVCF, somatic, chrM) evaluate
//! via a bounded fallback buffer drained into facts if it ever exceeds `max_open_records`.

#[path = "locus_bcf_emit.rs"]
mod emit;
#[cfg(test)]
#[path = "locus_bcf_tests.rs"]
mod tests;

use rayon::prelude::*;
use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_catalog::{CallFact, CallsetSubmission, Fact, PloidyInterval, derive_partial_facts};
use warptile_core::{
    AlleleUidHashMap, CallsetId, CapsuleVariantRecord, CoreError, GlobalSubjectId, ModalitySlot,
    OneCopy, PartitionKind, ReferenceBlockInterval, SpanningDeletionInterval, SubjectStripeId,
    SubthresholdWitness, WindowId,
};

use self::emit::{
    emit_direct_witnesses, emit_plain_diploid_alt, merge_germline_calls_in_order,
    reconcile_window_ploidy,
};
use super::VcfIngestOptions;
use super::bulk::{LineContext, ParsedLine, process_one_sample, sample_chunk};
use super::bulk_runs::{CallabilityRun, RefEvidence};
use super::bulk_sparse::RefPlan;
use super::bulk_stream_types::StreamedCallsetMeta;
use super::genotype::{GtCell, GtKind};
use super::record::ploidy_override;
use super::site::SiteContext;
use super::source::at_line;

/// Lightweight per-sample accumulator holding zero persistent `WarpCapsuleData`.
pub(super) struct LocusSampleState {
    pub(super) callset_id: CallsetId,
    pub(super) subject: GlobalSubjectId,
    pub(super) stripe: SubjectStripeId,
    pub(super) modality: ModalitySlot,
    pub(super) partition: PartitionKind,
    pub(super) sample_name: String,
    pub(super) run: CallabilityRun,
    pub(super) ref_blocks: Vec<ReferenceBlockInterval>,
    pub(super) spanning_deletions: Vec<SpanningDeletionInterval>,
    pub(super) witnesses: Vec<SubthresholdWitness>,
    /// Direct diploid ALT calls tagged with source VCF line number for file-order merging (H4).
    pub(super) calls: Vec<(u64, WindowId, CallFact)>,
    pub(super) ploidy_exceptions: Vec<PloidyInterval>,
    /// Direct explicit `*` stars emitted by plain diploid ALT calls.
    pub(super) extra_facts: Vec<(WindowId, Fact)>,
    /// Separate early-drained fallback fact batches kept disjoint until `drain()` so
    /// `reconcile_window_ploidy` settles cross-batch half-calls against diploid calls (M-3).
    pub(super) drained_batches: Vec<Vec<(WindowId, Fact)>>,
    /// Early-drained fallback germline calls tagged with exact source line number (H4/LOW-1).
    pub(super) extra_calls: Vec<(u64, WindowId, CallFact)>,
    /// Rare exotic fallback records tagged with source line number; bounded by `bound_fallback`.
    pub(super) fallback_records: Vec<(u64, CapsuleVariantRecord)>,
    pub(super) record_count: usize,
    pub(super) ref_block_count: usize,
}

/// Drained facts and counts for one sample: `(stripe, record_count, ref_block_count, facts)`.
pub(super) type DrainedLocusSample = (SubjectStripeId, usize, usize, Vec<(WindowId, Fact)>);
type DerivedFallback = (Vec<(WindowId, Fact)>, Vec<(u64, WindowId, CallFact)>);

impl LocusSampleState {
    fn new(meta: &StreamedCallsetMeta) -> Result<Self, CoreError> {
        Ok(Self {
            callset_id: meta.callset_id,
            subject: meta.subject,
            stripe: meta.subject.stripe_id()?,
            modality: meta.modality,
            partition: meta.partition,
            sample_name: meta.sample_name.clone(),
            run: CallabilityRun::bridging(false),
            ref_blocks: Vec::new(),
            spanning_deletions: Vec::new(),
            witnesses: Vec::new(),
            calls: Vec::new(),
            ploidy_exceptions: Vec::new(),
            extra_facts: Vec::new(),
            drained_batches: Vec::new(),
            extra_calls: Vec::new(),
            fallback_records: Vec::new(),
            record_count: 0,
            ref_block_count: 0,
        })
    }

    fn open_items(&self) -> usize {
        let drained_len: usize = self.drained_batches.iter().map(Vec::len).sum();
        self.calls
            .len()
            .saturating_add(self.ref_blocks.len())
            .saturating_add(self.extra_facts.len())
            .saturating_add(drained_len)
            .saturating_add(self.extra_calls.len())
            .saturating_add(self.fallback_records.len())
            .saturating_add(self.witnesses.len())
    }

    /// Derives facts from `tagged` records while preserving exact per-record line numbers even
    /// when multiple fallback records share a normalized `AlleleUid` (LOW-1).
    fn derive_tagged_fallback(
        &self,
        tagged: Vec<(u64, CapsuleVariantRecord)>,
        ref_blocks: Vec<ReferenceBlockInterval>,
        spanning: Vec<SpanningDeletionInterval>,
        witnesses: Vec<SubthresholdWitness>,
        ploidy: Vec<PloidyInterval>,
        (min_dp, min_witness_ad): (u32, u16),
    ) -> Result<DerivedFallback, CoreError> {
        let mut uid_counts: AlleleUidHashMap<u32> = AlleleUidHashMap::default();
        let mut first_line: AlleleUidHashMap<u64> = AlleleUidHashMap::default();
        let mut has_dup_uid = false;
        for (line_num, rec) in &tagged {
            first_line.entry(rec.allele_uid).or_insert(*line_num);
            let cnt = uid_counts.entry(rec.allele_uid).or_insert(0);
            *cnt = cnt.saturating_add(1);
            if *cnt > 1 {
                has_dup_uid = true;
            }
        }
        let mut ordered_calls = Vec::new();
        let mut recs = Vec::with_capacity(tagged.len());
        if has_dup_uid {
            // Derive each colliding record's own germline CallFact with its exact source line_num
            // so direct calls interleaved between two fallback duplicates merge in exact file order.
            for (line_num, rec) in tagged {
                if uid_counts.get(&rec.allele_uid).copied().unwrap_or(0) > 1 {
                    let mut single = CallsetSubmission::new(
                        self.callset_id,
                        self.subject,
                        self.modality,
                        self.partition,
                    );
                    single.min_witness_ad = min_witness_ad;
                    single.records.push(rec.clone());
                    for (w, fact) in derive_partial_facts(&single, min_dp)? {
                        if let Fact::Call(c) = fact
                            && !c.somatic
                            && c.somatic_vaf.is_none()
                            && c.heteroplasmy.is_none()
                        {
                            ordered_calls.push((line_num, w, c));
                        }
                    }
                }
                recs.push(rec);
            }
        } else {
            for (_, rec) in tagged {
                recs.push(rec);
            }
        }

        let mut sub =
            CallsetSubmission::new(self.callset_id, self.subject, self.modality, self.partition);
        sub.min_witness_ad = min_witness_ad;
        sub.records = recs;
        sub.ref_blocks = ref_blocks;
        sub.spanning_deletions = spanning;
        sub.witnesses = witnesses;
        sub.ploidy_exceptions = ploidy;
        let batch_facts = derive_partial_facts(&sub, min_dp)?;
        for &(w, fact) in &batch_facts {
            if let Fact::Call(c) = fact
                && !c.somatic
                && c.somatic_vaf.is_none()
                && c.heteroplasmy.is_none()
                && uid_counts.get(&c.allele_uid).copied().unwrap_or(0) <= 1
            {
                let ord = first_line.get(&c.allele_uid).copied().unwrap_or(0);
                ordered_calls.push((ord, w, c));
            }
        }
        Ok((batch_facts, ordered_calls))
    }

    /// Drains accumulated `fallback_records` into a disjoint fact batch mid-window (M-1/M-3).
    fn drain_fallback_mid_window(
        &mut self,
        min_dp: u32,
        min_witness_ad: u16,
    ) -> Result<(), CoreError> {
        if self.fallback_records.is_empty() {
            return Ok(());
        }
        let tagged = std::mem::take(&mut self.fallback_records);
        self.record_count = self.record_count.saturating_add(tagged.len());
        let (batch_facts, batch_calls) = self.derive_tagged_fallback(
            tagged,
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            (min_dp, min_witness_ad),
        )?;
        if !batch_facts.is_empty() {
            self.drained_batches.push(batch_facts);
        }
        self.extra_calls.extend(batch_calls);
        Ok(())
    }

    fn drain(&mut self, min_dp: u32, min_witness_ad: u16) -> Result<DrainedLocusSample, CoreError> {
        self.run.stop();
        let ref_blocks = std::mem::take(&mut self.ref_blocks);
        let spanning = std::mem::take(&mut self.spanning_deletions);
        let witnesses = std::mem::take(&mut self.witnesses);
        let calls = std::mem::take(&mut self.calls);
        let ploidy = std::mem::take(&mut self.ploidy_exceptions);
        let extra = std::mem::take(&mut self.extra_facts);
        let drained_batches = std::mem::take(&mut self.drained_batches);
        let extra_calls = std::mem::take(&mut self.extra_calls);
        let tagged_fallback = std::mem::take(&mut self.fallback_records);
        let record_count =
            std::mem::take(&mut self.record_count).saturating_add(tagged_fallback.len());
        let ref_block_count =
            std::mem::take(&mut self.ref_block_count).saturating_add(ref_blocks.len());

        if ref_blocks.is_empty()
            && spanning.is_empty()
            && witnesses.is_empty()
            && calls.is_empty()
            && ploidy.is_empty()
            && extra.is_empty()
            && drained_batches.is_empty()
            && extra_calls.is_empty()
            && tagged_fallback.is_empty()
        {
            return Ok((self.stripe, 0, 0, Vec::new()));
        }

        let (final_batch, final_calls) = if ref_blocks.is_empty()
            && spanning.is_empty()
            && witnesses.is_empty()
            && ploidy.is_empty()
            && tagged_fallback.is_empty()
        {
            (Vec::new(), Vec::new())
        } else {
            self.derive_tagged_fallback(
                tagged_fallback,
                ref_blocks,
                spanning,
                witnesses,
                ploidy,
                (min_dp, min_witness_ad),
            )?
        };

        let mut direct_batch: Vec<(WindowId, Fact)> =
            Vec::with_capacity(calls.len().saturating_add(extra.len()));
        for &(_, w, c) in &calls {
            direct_batch.push((w, Fact::Call(c)));
        }
        direct_batch.extend(extra);

        // Reconcile ploidy sequentially across every disjoint batch (early mid-window fallback
        // drains, final fallback/ref_blocks batch, and direct diploid calls/stars) so half-calls
        // split across a mid-window drain settle identically to undrained ingest (M-3).
        let mut all_batches: Vec<Vec<(WindowId, Fact)>> =
            Vec::with_capacity(drained_batches.len().saturating_add(2));
        all_batches.extend(drained_batches);
        if !final_batch.is_empty() {
            all_batches.push(final_batch);
        }
        if !direct_batch.is_empty() {
            all_batches.push(direct_batch);
        }
        let mut facts = Vec::new();
        for mut batch in all_batches {
            if facts.is_empty() {
                facts = batch;
                continue;
            }
            let has_single = facts
                .iter()
                .chain(&batch)
                .any(|(_, f)| matches!(f, Fact::Ploidy(p) if p.copies == 1));
            if has_single {
                reconcile_window_ploidy(&mut facts, &mut batch);
            }
            facts.extend(batch);
        }

        // Replace reconciled germline Fact::Calls with the strictly file-order-merged set (H4).
        facts.retain(|(_, f)| {
            !matches!(
                f,
                Fact::Call(c)
                    if !c.somatic && c.somatic_vaf.is_none() && c.heteroplasmy.is_none()
            )
        });
        let mut ordered_calls: Vec<(u64, WindowId, CallFact)> = Vec::with_capacity(
            extra_calls
                .len()
                .saturating_add(final_calls.len())
                .saturating_add(calls.len()),
        );
        ordered_calls.extend(extra_calls);
        ordered_calls.extend(final_calls);
        ordered_calls.extend(calls);
        for (w, c) in merge_germline_calls_in_order(ordered_calls) {
            facts.push((w, Fact::Call(c)));
        }
        Ok((self.stripe, record_count, ref_block_count, facts))
    }
}

/// Zero-capsule direct-fact state across all samples in a locus-only streaming ingest.
pub(super) struct LocusDirectState {
    samples: Vec<LocusSampleState>,
}

impl LocusDirectState {
    pub(super) fn new(metas: &[StreamedCallsetMeta]) -> Result<Self, CoreError> {
        let samples = metas
            .iter()
            .map(LocusSampleState::new)
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self { samples })
    }

    pub(super) fn open_items(&self) -> usize {
        self.samples.iter().map(LocusSampleState::open_items).sum()
    }

    /// Bounds rare exotic fallback records when a single window accumulates many multiallelic /
    /// local-allele records across samples (M1/M3).
    pub(super) fn bound_fallback(
        &mut self,
        max_open_records: usize,
        min_dp: u32,
        min_witness_ad: u16,
    ) -> Result<(), CoreError> {
        if max_open_records == 0 {
            return Ok(());
        }
        let open: usize = self.samples.iter().map(|s| s.fallback_records.len()).sum();
        if open <= max_open_records {
            return Ok(());
        }
        self.samples
            .par_iter_mut()
            .try_for_each(|s| s.drain_fallback_mid_window(min_dp, min_witness_ad))
    }

    pub(super) fn note_deletion(
        &mut self,
        sample_idx: usize,
        contig: warptile_core::ContigId,
        end: u32,
    ) {
        if let Some(s) = self.samples.get_mut(sample_idx) {
            s.run.note_deletion(contig, end);
        }
    }

    /// Processes a batch of lines for all samples in parallel using [`RefPlan`] to skip
    /// non-carrier hom-ref stretches on listed lines without constructing `WarpCapsuleData` (M6).
    pub(super) fn process_lines(
        &mut self,
        lines: &[ParsedLine<'_>],
        ctx: LineContext<'_>,
    ) -> Result<(), CoreError> {
        if lines.is_empty() {
            return Ok(());
        }
        let plan = RefPlan::new(lines, self.samples.first().is_some_and(|s| s.run.bridge));
        let chunk = sample_chunk(self.samples.len());
        self.samples
            .par_chunks_mut(chunk)
            .enumerate()
            .try_for_each(|(chunk_idx, sample_slice)| {
                let base = chunk_idx.saturating_mul(chunk);
                let count = sample_slice.len();
                let mut done = vec![0_usize; count];
                for (idx, line) in lines.iter().enumerate() {
                    let mut apply = |sample: usize| {
                        let offset = sample.saturating_sub(base);
                        let (Some(state), Some(done_slot)) =
                            (sample_slice.get_mut(offset), done.get_mut(offset))
                        else {
                            return Ok(());
                        };
                        plan.extend_blocks(
                            lines,
                            *done_slot..idx,
                            &mut state.ref_blocks,
                            &mut state.run,
                        );
                        *done_slot = idx.saturating_add(1);
                        apply_line_direct(line, sample, ctx, state).map_err(|e| {
                            at_line(
                                e,
                                &format!("{} {}, sample", ctx.unit, line.number),
                                &state.sample_name,
                            )
                        })
                    };
                    let samples = base..base.saturating_add(count);
                    match line.samples.listed_cells().filter(|_| line.usual.is_some()) {
                        Some(cells) => {
                            let index =
                                |c: &GtCell| usize::try_from(c.sample).unwrap_or(usize::MAX);
                            let from = cells.partition_point(|c| index(c) < samples.start);
                            cells
                                .iter()
                                .skip(from)
                                .map(index)
                                .take_while(|s| *s < samples.end)
                                .try_for_each(&mut apply)?;
                        }
                        None => samples.into_iter().try_for_each(&mut apply)?,
                    }
                }
                for (state, d) in sample_slice.iter_mut().zip(done) {
                    plan.extend_blocks(
                        lines,
                        d..lines.len(),
                        &mut state.ref_blocks,
                        &mut state.run,
                    );
                }
                Ok(())
            })
    }

    /// Drains all samples' accumulated direct facts in parallel for chunk emission.
    pub(super) fn drain_chunk(
        &mut self,
        min_dp: u32,
        min_witness_ad: u16,
    ) -> Result<Vec<DrainedLocusSample>, CoreError> {
        self.samples
            .par_iter_mut()
            .map(|s| s.drain(min_dp, min_witness_ad))
            .collect()
    }
}

fn push_ref_cell_direct(
    site: &SiteContext,
    copies: u8,
    (gq, depth, phased): (Option<u8>, Option<u32>, bool),
    options: &VcfIngestOptions,
    state: &mut LocusSampleState,
) -> Result<(), CoreError> {
    let one_copy = if copies == 1 {
        OneCopy::Haploid
    } else {
        OneCopy::Unknown
    };
    let gq_eff = if options.storage_profile.is_gt_only() {
        None
    } else {
        gq
    };
    let ploidy = ploidy_override(site, copies)?;
    let evidence = RefEvidence::new(gq_eff, depth, ploidy, options)
        .with_phased(phased)
        .with_one_copy(one_copy);
    state
        .run
        .push_call_blocks(site, evidence, &mut state.ref_blocks, |_| false);
    Ok(())
}

/// Applies one line to one sample directly into `LocusSampleState` without allocating
/// `CapsuleVariantRecord`s or running `fields.project_site()` for standard hom-ref/ALT cells.
fn apply_line_direct(
    line: &ParsedLine<'_>,
    sample: usize,
    ctx: LineContext<'_>,
    state: &mut LocusSampleState,
) -> Result<(), CoreError> {
    let kept = line.own_of(sample);
    let Some(cell) = line.samples.cell(sample) else {
        return apply_fallback(line, sample, ctx, state);
    };

    // Lines carrying local-allele fields (`LAA`/`LAD`/`LPL`) always route through the full
    // parser so `LAD`-derived sub-threshold witnesses and qualities match `clinical-dual` (H3).
    if line.fast_eligible && kept.is_empty() && !line.format.has_local_alleles() {
        if cell.gt.is_no_call() {
            state
                .run
                .no_call_blocks(&line.site, cell.gt.is_phased(), &mut state.ref_blocks);
            return Ok(());
        }
        if let Some(h) = cell.plain_ref().filter(|_| line.has_plain_refs) {
            return push_ref_cell_direct(
                &line.site,
                h.copies,
                (h.gq, h.depth, cell.gt.is_phased()),
                ctx.options,
                state,
            );
        }
        // Fast path 2: hom-ref WITH qualifying witness (`ad_alt >= min_witness_ad`) — emit
        // `SubthresholdWitness` directly without `CapsuleVariantRecord` or `project_site()`.
        if !cell.is_unusual()
            && line.has_plain_refs
            && let Some(copies) = cell.gt.ref_copies()
            && cell.has_alt_reads()
        {
            push_ref_cell_direct(
                &line.site,
                copies,
                (cell.gq_opt(), cell.depth_opt(), cell.gt.is_phased()),
                ctx.options,
                state,
            )?;
            return emit_direct_witnesses(line, sample, ctx.options, None, state);
        }
        // Fast path 3: plain diploid ALT carrier (zero `project_site()`, zero `CapsuleVariantRecord`).
        if !cell.is_unusual()
            && line.site.line_tag.is_none()
            && let GtKind::Diploid {
                first,
                second,
                phased,
            } = cell.gt.kind()
            && (first > 0 || second > 0)
            && usize::from(first.max(second)) <= line.site.alts.len()
        {
            return emit_plain_diploid_alt(
                line,
                sample,
                cell,
                (first, second, phased),
                ctx.options,
                state,
            );
        }
    }

    apply_fallback(line, sample, ctx, state)
}

fn apply_fallback(
    line: &ParsedLine<'_>,
    sample: usize,
    ctx: LineContext<'_>,
    state: &mut LocusSampleState,
) -> Result<(), CoreError> {
    let mut cap = WarpCapsuleData::new(
        state.callset_id,
        state.subject,
        state.modality,
        CapsuleMode::LosslessClinical,
    );
    cap.partition = state.partition;
    cap.ref_blocks = std::mem::take(&mut state.ref_blocks);
    let mut sink_run = state.run;
    process_one_sample(
        std::slice::from_ref(line),
        ctx,
        sample,
        &mut cap,
        &mut sink_run,
    )?;
    state.run = sink_run;
    state.ref_blocks = cap.ref_blocks;
    state.spanning_deletions.extend(cap.spanning_deletions);
    state.witnesses.extend(cap.witnesses);
    for rec in cap.records {
        state.fallback_records.push((line.number, rec));
    }
    Ok(())
}
