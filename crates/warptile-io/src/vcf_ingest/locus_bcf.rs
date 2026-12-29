//! Zero-capsule direct-fact streaming ingest fast path for `StorageProfile::LocusBcf` (and
//! fallback windows of `StorageProfile::LocusGt`) when `skip_sealing == true` (#69).
//!
//! Never constructs persistent `WarpCapsuleData` or `CapsuleVariantRecord`s, never invokes
//! `fields.project_site()` for hom-ref or plain ALT calls, and never calls `pack_records()`.
//! Plain hom-ref calls coalesce directly into `ReferenceBlockInterval`s via [`CallabilityRun`],
//! plain diploid/haploid ALT calls emit [`CallFact`]s directly from the 8-byte [`Cell`], and
//! qualifying hom-ref/non-carrier witnesses (`ad_alt >= min_witness_ad`) emit
//! [`SubthresholdWitness`] directly without allocating any capsule record.

use rayon::prelude::*;
use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_catalog::{
    CallFact, CallsetSubmission, Fact, PloidyInterval, SlotKind, StarFact, derive_partial_facts,
    explicit_star_origin, settle_ploidy,
};
use warptile_core::{
    AlleleFlags, CallsetId, CoreError, GlobalSubjectId, LocusAnchor, ModalitySlot, OneCopy,
    PartitionKind, ReferenceBlockInterval, SpanningDeletionInterval, SubjectStripeId,
    SubthresholdWitness, WindowId,
};

use super::VcfIngestOptions;
use super::bulk::{LineContext, ParsedLine, process_one_sample, sample_chunk};
use super::bulk_runs::{CallabilityRun, RefEvidence};
use super::bulk_stream_types::StreamedCallsetMeta;
use super::cells::Cell;
use super::genotype::{GtCell, GtKind};
use super::record::ploidy_override;
use super::site::{PrecomputedAlt, SiteContext};
use super::source::at_line;
use super::sv::{build_witness, compute_spanning_deletion};

/// Lightweight per-sample accumulator holding ZERO `CapsuleVariantRecord`s.
struct LocusSampleState {
    callset_id: CallsetId,
    subject: GlobalSubjectId,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    partition: PartitionKind,
    sample_name: String,
    run: CallabilityRun,
    /// Coalesced reference blocks for the current open chunk (usually 1–2 per window).
    ref_blocks: Vec<ReferenceBlockInterval>,
    /// Spanning deletion intervals for the current open chunk.
    spanning_deletions: Vec<SpanningDeletionInterval>,
    /// Sub-threshold witnesses for the current open chunk.
    witnesses: Vec<SubthresholdWitness>,
    /// Direct ALT call facts (zero `CapsuleVariantRecord`, zero heap allocs).
    calls: Vec<(WindowId, CallFact)>,
    /// Direct ploidy overrides from plain ALT calls.
    ploidy_exceptions: Vec<PloidyInterval>,
    /// Direct extra facts (explicit diploid `*` stars).
    extra_facts: Vec<(WindowId, Fact)>,
    /// Rare exotic fallback records (empty for 99.99% of samples; cleared every chunk flush so
    /// zero persistent `WarpCapsuleData` is ever held and `pack_records()` is never called).
    fallback_records: Vec<warptile_core::CapsuleVariantRecord>,
    /// Count of records emitted since last flush (telemetry parity).
    record_count: usize,
    /// Count of reference blocks emitted since last flush (telemetry parity).
    ref_block_count: usize,
}

/// Drained facts and counts for one sample: `(stripe, record_count, ref_block_count, facts)`.
pub(super) type DrainedLocusSample = (SubjectStripeId, usize, usize, Vec<(WindowId, Fact)>);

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
            fallback_records: Vec::new(),
            record_count: 0,
            ref_block_count: 0,
        })
    }

    fn open_items(&self) -> usize {
        self.calls
            .len()
            .saturating_add(self.ref_blocks.len())
            .saturating_add(self.extra_facts.len())
            .saturating_add(self.fallback_records.len())
            .saturating_add(self.witnesses.len())
    }

    fn drain(&mut self, min_dp: u32) -> Result<DrainedLocusSample, CoreError> {
        self.run.stop();
        let ref_blocks = std::mem::take(&mut self.ref_blocks);
        let spanning = std::mem::take(&mut self.spanning_deletions);
        let witnesses = std::mem::take(&mut self.witnesses);
        let calls = std::mem::take(&mut self.calls);
        let ploidy = std::mem::take(&mut self.ploidy_exceptions);
        let extra = std::mem::take(&mut self.extra_facts);
        let fallback_records = std::mem::take(&mut self.fallback_records);
        let record_count =
            std::mem::take(&mut self.record_count).saturating_add(fallback_records.len());
        let ref_block_count =
            std::mem::take(&mut self.ref_block_count).saturating_add(ref_blocks.len());

        if ref_blocks.is_empty()
            && spanning.is_empty()
            && witnesses.is_empty()
            && calls.is_empty()
            && ploidy.is_empty()
            && extra.is_empty()
            && fallback_records.is_empty()
        {
            return Ok((self.stripe, 0, 0, Vec::new()));
        }

        let mut facts = if ref_blocks.is_empty()
            && spanning.is_empty()
            && witnesses.is_empty()
            && ploidy.is_empty()
            && fallback_records.is_empty()
        {
            Vec::new()
        } else {
            let mut sub = CallsetSubmission::new(
                self.callset_id,
                self.subject,
                self.modality,
                self.partition,
            );
            sub.records = fallback_records;
            sub.ref_blocks = ref_blocks;
            sub.spanning_deletions = spanning;
            sub.witnesses = witnesses;
            sub.ploidy_exceptions = ploidy;
            derive_partial_facts(&sub, min_dp)?
        };
        let mut direct_facts: Vec<(WindowId, Fact)> =
            Vec::with_capacity(calls.len().saturating_add(extra.len()));
        for (w, c) in calls {
            direct_facts.push((w, Fact::Call(c)));
        }
        direct_facts.extend(extra);
        let has_single_ploidy = facts
            .iter()
            .chain(&direct_facts)
            .any(|(_, f)| matches!(f, Fact::Ploidy(p) if p.copies == 1));
        if has_single_ploidy && !facts.is_empty() && !direct_facts.is_empty() {
            reconcile_window_ploidy(&mut facts, &mut direct_facts);
        }
        facts.extend(direct_facts);
        merge_duplicate_germline_calls(&mut facts);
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

    /// Processes a batch of lines for all samples in parallel without constructing
    /// `WarpCapsuleData` or `CapsuleVariantRecord`s.
    pub(super) fn process_lines(
        &mut self,
        lines: &[ParsedLine<'_>],
        ctx: LineContext<'_>,
    ) -> Result<(), CoreError> {
        if lines.is_empty() {
            return Ok(());
        }
        let chunk = sample_chunk(self.samples.len());
        self.samples
            .par_chunks_mut(chunk)
            .enumerate()
            .try_for_each(|(chunk_idx, sample_chunk)| {
                let base = chunk_idx.saturating_mul(chunk);
                let count = sample_chunk.len();
                for line in lines {
                    let samples = base..base.saturating_add(count);
                    if let Some(cells) =
                        line.samples.listed_cells().filter(|_| line.usual.is_some())
                    {
                        let usual = line
                            .usual
                            .unwrap_or_else(|| RefEvidence::new(None, None, None, ctx.options));
                        let index = |c: &GtCell| usize::try_from(c.sample).unwrap_or(usize::MAX);
                        let from = cells.partition_point(|c| index(c) < samples.start);
                        let mut listed = cells
                            .get(from..)
                            .unwrap_or_default()
                            .iter()
                            .take_while(|c| index(c) < samples.end)
                            .peekable();
                        for (offset, state) in sample_chunk.iter_mut().enumerate() {
                            let sample_idx = base.saturating_add(offset);
                            if listed.peek().is_some_and(|c| index(c) == sample_idx) {
                                let _ = listed.next();
                                apply_line_direct(line, sample_idx, ctx, state).map_err(|e| {
                                    at_line(
                                        e,
                                        &format!("{} {}, sample", ctx.unit, line.number),
                                        &state.sample_name,
                                    )
                                })?;
                            } else {
                                push_plain_hom_ref_direct(&line.site, usual, state);
                            }
                        }
                    } else {
                        for (offset, state) in sample_chunk.iter_mut().enumerate() {
                            let sample_idx = base.saturating_add(offset);
                            apply_line_direct(line, sample_idx, ctx, state).map_err(|e| {
                                at_line(
                                    e,
                                    &format!("{} {}, sample", ctx.unit, line.number),
                                    &state.sample_name,
                                )
                            })?;
                        }
                    }
                }
                Ok(())
            })
    }

    /// Drains all samples' accumulated direct facts in parallel for chunk emission.
    pub(super) fn drain_chunk(
        &mut self,
        min_dp: u32,
    ) -> Result<Vec<DrainedLocusSample>, CoreError> {
        self.samples
            .par_iter_mut()
            .map(|s| s.drain(min_dp))
            .collect()
    }
}

fn push_plain_hom_ref_direct(
    site: &SiteContext,
    evidence: RefEvidence,
    state: &mut LocusSampleState,
) {
    let mut temp = temp_blocks(state);
    state.run.push_call(site, evidence, &mut temp, |_| false);
    state.ref_blocks = temp.ref_blocks;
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
    let ploidy = ploidy_override(site, copies)?;
    let evidence = RefEvidence::new(gq, depth, ploidy, options)
        .with_phased(phased)
        .with_one_copy(one_copy);
    push_plain_hom_ref_direct(site, evidence, state);
    Ok(())
}

/// Applies one line to one sample directly into `LocusSampleState` without allocating
/// `CapsuleVariantRecord`s or running `fields.project_site()`.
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

    // Fast path 1: plain no-call or plain hom-ref (the 98%+ case on WES/WGS cohorts).
    if line.fast_eligible && kept.is_empty() {
        if cell.gt.is_no_call() {
            let mut temp = temp_blocks(state);
            state
                .run
                .no_call(&line.site, cell.gt.is_phased(), &mut temp);
            state.ref_blocks = temp.ref_blocks;
            return Ok(());
        }
        if let Some(h) = cell.plain_ref() {
            return push_ref_cell_direct(
                &line.site,
                h.copies,
                (h.gq, h.depth, cell.gt.is_phased()),
                ctx.options,
                state,
            );
        }
        // Fast path 2: hom-ref WITH qualifying witness (`ad_alt >= min_witness_ad`) — emit
        // `SubthresholdWitness` directly without `CapsuleVariantRecord` or `project_site()`!
        if !cell.is_unusual()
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
        // Fast path 3: plain diploid ALT carrier (zero `parse_sample_token` unless `ALT_READS`
        // witness check on multiallelic site; zero `project_site()`, zero `CapsuleVariantRecord`!).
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

    // Rare fallback (exotic cells: long GTs, haploid/half-calls, co-located lines, gVCF
    // reference blocks, somatic, chrM, unusual GQ/DP, remapped `<NON_REF>`).
    apply_fallback(line, sample, ctx, state)
}

fn temp_blocks(state: &mut LocusSampleState) -> WarpCapsuleData {
    let mut temp = WarpCapsuleData::new(
        state.callset_id,
        state.subject,
        state.modality,
        CapsuleMode::LosslessClinical,
    );
    temp.ref_blocks = std::mem::take(&mut state.ref_blocks);
    temp
}

#[allow(clippy::too_many_arguments)]
fn emit_plain_diploid_alt(
    line: &ParsedLine<'_>,
    sample: usize,
    cell: Cell,
    (first, second, phased): (u8, u8, bool),
    options: &VcfIngestOptions,
    state: &mut LocusSampleState,
) -> Result<(), CoreError> {
    let site = &line.site;
    let gq_opt = if options.storage_profile.is_gt_only() {
        None
    } else {
        cell.gq_opt()
    };
    let ploidy = ploidy_override(site, 2)?;
    let evidence = RefEvidence::new(gq_opt, cell.depth_opt(), ploidy, options).with_phased(phased);
    let carries_alt = |pos: u32| {
        site.precomputed_alts.iter().any(|a| {
            a.pos_0based == pos
                && !a.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
                && (u16::from(first) == a.alt_idx_1based || u16::from(second) == a.alt_idx_1based)
        })
    };
    let has_star_record = site.precomputed_alts.iter().any(|a| {
        a.pos_0based == site.pos_0based
            && a.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
            && (u16::from(first) == a.alt_idx_1based || u16::from(second) == a.alt_idx_1based)
    });
    let mut temp = temp_blocks(state);
    if has_star_record {
        state.run.stop();
    }
    state.run.push_call(site, evidence, &mut temp, carries_alt);
    if has_star_record {
        state.run.stop();
    }
    state.ref_blocks = temp.ref_blocks;

    let pass = site.filter.iter().all(|f| f == "PASS");
    let gq = gq_opt.unwrap_or(0);
    let zero_gq = gq_opt == Some(0);
    let mut any_lacked_alt = false;

    for alt in &site.precomputed_alts {
        let a_idx = alt.alt_idx_1based;
        let has_first = u16::from(first) == a_idx;
        let has_second = u16::from(second) == a_idx;
        let dosage = u8::from(has_first) + u8::from(has_second);
        if dosage == 0 {
            any_lacked_alt = true;
            continue;
        }
        state.record_count = state.record_count.saturating_add(1);
        let hom = has_first && has_second;
        if let Some(span) = compute_spanning_deletion(site, alt, hom, 2) {
            state.run.note_deletion(span.contig, span.end_0based_excl);
            state.spanning_deletions.push(span);
        }
        let window = alt_window(alt);
        if let Some(p) = ploidy {
            state.ploidy_exceptions.push(PloidyInterval {
                contig: site.contig,
                start_0based: alt.pos_0based,
                end_0based_excl: alt.pos_0based.saturating_add(1),
                exception: p,
            });
        }
        if alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            state.extra_facts.push((
                window,
                Fact::Star(StarFact {
                    subject: state.subject,
                    modality: state.modality,
                    start_0based: alt.pos_0based,
                    end_0based_excl: alt.pos_0based.saturating_add(1),
                    is_hom: hom,
                    origin_allele: explicit_star_origin(site.contig, alt.pos_0based),
                    written_first: has_first && !has_second,
                    called_ploidy: ploidy.map(warptile_core::PloidyException::copy_count),
                }),
            ));
            continue;
        }
        state.calls.push((
            window,
            CallFact {
                allele_uid: alt.allele_uid,
                subject: state.subject,
                modality: state.modality,
                slot: SlotKind::Germline,
                dosage,
                hom,
                phased,
                written_first: has_first && !has_second,
                pass,
                gq,
                zero_gq,
                somatic: false,
                somatic_vaf: None,
                heteroplasmy: None,
            },
        ));
    }

    if any_lacked_alt && cell.has_alt_reads() && !options.storage_profile.is_gt_only() {
        emit_direct_witnesses(line, sample, options, Some((first, second)), state)?;
    }
    Ok(())
}

fn alt_window(alt: &PrecomputedAlt) -> WindowId {
    match alt.anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => WindowId::from_linear_pos(contig, pos_0based).0,
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => WindowId::from_linear_pos(contig, start_0based).0,
        LocusAnchor::GraphSnarl { start_node_id, .. } => {
            warptile_catalog::graph_snarl_window_pos(start_node_id).0
        }
    }
}

/// Emits qualifying witnesses directly from `FORMAT/AD` + `DP` without allocating
/// `CapsuleVariantRecord` or running `fields.project_site()`.
fn emit_direct_witnesses(
    line: &ParsedLine<'_>,
    sample: usize,
    options: &VcfIngestOptions,
    carried: Option<(u8, u8)>,
    state: &mut LocusSampleState,
) -> Result<(), CoreError> {
    if options.storage_profile.is_gt_only() {
        return Ok(());
    }
    let mut fields = line.samples.fields(sample, &line.format, &options.notes)?;
    if line.format.dp.is_none() {
        fields.dp = line.site.info_dp;
    }
    let depth = fields.dp.unwrap_or(0);
    let min_ad = options.effective_min_witness_ad();
    for alt in &line.site.precomputed_alts {
        if alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            continue;
        }
        if let Some((a, b)) = carried
            && (u16::from(a) == alt.alt_idx_1based || u16::from(b) == alt.alt_idx_1based)
        {
            continue;
        }
        if let Some(ad_alt) = fields.alt_depth(alt.alt_idx_1based)
            && let Some(w) = build_witness(
                alt.allele_uid,
                line.site.contig,
                alt.pos_0based,
                ad_alt,
                depth,
                min_ad,
            )
        {
            state.witnesses.push(w);
        }
    }
    Ok(())
}

fn apply_fallback(
    line: &ParsedLine<'_>,
    sample: usize,
    ctx: LineContext<'_>,
    state: &mut LocusSampleState,
) -> Result<(), CoreError> {
    let mut cap = temp_blocks(state);
    cap.partition = state.partition;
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
    state.fallback_records.extend(cap.records);
    Ok(())
}

/// Reconciles single-copy (`copies == 1`) ploidy facts between reference-block-derived facts and
/// direct call/fallback facts per window using [`settle_ploidy`].
fn reconcile_window_ploidy(left: &mut Vec<(WindowId, Fact)>, right: &mut Vec<(WindowId, Fact)>) {
    use std::collections::BTreeMap;
    let group = |src: &mut Vec<(WindowId, Fact)>| {
        let mut map: BTreeMap<WindowId, Vec<Fact>> = BTreeMap::new();
        for (w, f) in src.drain(..) {
            map.entry(w).or_default().push(f);
        }
        map
    };
    let (left_by_win, mut right_by_win) = (group(left), group(right));
    for (w, mut lf) in left_by_win {
        if let Some(rf) = right_by_win.get_mut(&w) {
            settle_ploidy(&mut lf, rf);
        }
        left.extend(lf.into_iter().map(|f| (w, f)));
    }
    for (w, rf) in right_by_win {
        right.extend(rf.into_iter().map(|f| (w, f)));
    }
}

/// Combines germline [`Fact::Call`]s that share the same normalized [`warptile_core::AlleleUid`]
/// within one chunk (e.g., `A>G` and `AT>GT`), matching `facts_differ::MergedCall::add` (#69).
fn merge_duplicate_germline_calls(facts: &mut Vec<(WindowId, Fact)>) {
    let mut seen: warptile_core::AlleleUidHashMap<(usize, u8)> =
        warptile_core::AlleleUidHashMap::default();
    let mut i = 0_usize;
    while i < facts.len() {
        let Some(&(_, Fact::Call(next))) = facts.get(i) else {
            i = i.saturating_add(1);
            continue;
        };
        if next.somatic || next.somatic_vaf.is_some() || next.heteroplasmy.is_some() {
            i = i.saturating_add(1);
            continue;
        }
        let h_next: u8 = if next.dosage >= 2 {
            0b11
        } else if next.written_first {
            0b01
        } else {
            0b10
        };
        if let Some(&(idx, first_h)) = seen.get(&next.allele_uid)
            && let Some((_, Fact::Call(cur))) = facts.get_mut(idx)
        {
            if next.dosage > cur.dosage {
                *cur = next;
            }
            let mut merged_h = first_h;
            if cur.phased && next.phased {
                let both = first_h | h_next;
                let copies = u8::try_from(both.count_ones()).unwrap_or(2);
                cur.dosage = copies;
                cur.hom = copies >= 2;
                cur.written_first = copies == 1 && (both & 0b01) != 0;
                merged_h = both;
            }
            seen.insert(next.allele_uid, (idx, merged_h));
            facts.swap_remove(i);
        } else {
            seen.insert(next.allele_uid, (i, h_next));
            i = i.saturating_add(1);
        }
    }
}
