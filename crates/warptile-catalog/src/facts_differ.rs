//! Zero-clone callset delta derivation matching [`warptile_capsule::CapsuleDiffer::diff_insert`]
//! algebra identically while avoiding intermediate `CapsuleVariantRecord` clones and canonical
//! byte-key heap allocations.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use warptile_capsule::{GRAPH_CONTIG, linear_spanning_deletion};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, AlleleUidHashMap, CallabilityBand, CapsuleVariantRecord,
    ContigId, CoreError, LocusAnchor, OneCopy, PartitionKind, ReferenceBlockInterval,
    SpanningDeletionInterval, SubthresholdWitness, WINDOW_SIZE_BP, WindowId,
};

use crate::facts::{
    BandFact, CallFact, Fact, PhaseFact, PhaseKind, PloidyFact, SlotKind, StarFact, WindowFact,
    WitnessFact, allele_linear_locus, explicit_star_origin, record_locus, split_by_window,
};
use crate::facts_own::own_facts;
use crate::facts_phase::settled;
use crate::facts_ploidy::{CalledCopies, most_copies};
use crate::facts_runs::WindowBandCoalescer;
use crate::facts_star::cut_star;
use crate::model::{CallsetSubmission, PloidyInterval};

/// Derives the window-clipped fact set of `sub` with exact parity to
/// [`warptile_capsule::CapsuleDiffer::diff_insert`] (plus window-clipped explicit
/// `PloidyException`s) and zero intermediate record cloning.
///
/// Two records of one sample that name the same allele, such as `A>G` and `AT>GT`, give one call.
/// Sites-only reference blocks become [`Fact::Run`]s; the caller must supply the matching
/// [`Fact::Cover`]s.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] for empty/inverted intervals or
/// [`CoreError::InvalidAllele`] if a linear record's `AlleleUid` disagrees with its anchor.
pub fn derive_callset_facts(
    sub: &CallsetSubmission,
    min_dp: u32,
) -> Result<BTreeSet<WindowFact>, CoreError> {
    let (facts, seen) = derive_facts(sub, min_dp)?;
    let mut facts: BTreeSet<WindowFact> = facts.into_iter().collect();
    let mut by_window: BTreeMap<WindowId, Vec<PhaseFact>> = BTreeMap::new();
    for (window, phase) in seen {
        by_window.entry(window).or_default().push(phase);
    }
    for (window, seen) in by_window {
        let runs = settled(window, seen).into_iter();
        facts.extend(runs.map(|p| (window, Fact::Phase(p))));
    }
    facts.extend(own_facts(sub));
    Ok(facts)
}

/// Same as [`derive_callset_facts`] for a part of a callset. The phase of calls without an allele
/// is returned as observed; [`settle_phase`](crate::facts::settle_phase) must join it when all
/// facts of a window are known. [`Fact::Own`]s are left out, as they need all records of a position.
///
/// # Errors
/// Same as [`derive_callset_facts`].
pub fn derive_partial_facts(
    sub: &CallsetSubmission,
    min_dp: u32,
) -> Result<Vec<WindowFact>, CoreError> {
    let (facts, seen) = derive_facts(sub, min_dp)?;
    let seen = seen.into_iter().map(|(w, p)| (w, Fact::Phase(p)));
    Ok(facts.into_iter().chain(seen).collect())
}

/// Facts in ascending order, each once, and the observed phase of calls without an allele.
type DerivedFacts = (Vec<WindowFact>, Vec<(WindowId, PhaseFact)>);

#[expect(
    clippy::too_many_lines,
    reason = "cohesive zero-clone fact derivation over records, ref_blocks, spans, witnesses, ploidy"
)]
fn derive_facts(sub: &CallsetSubmission, min_dp: u32) -> Result<DerivedFacts, CoreError> {
    let slot = SlotKind::of(sub.partition);
    let germline = slot == SlotKind::Germline;
    let mut facts: Vec<WindowFact> = Vec::with_capacity(sub.records.len());
    let mut bands = WindowBandCoalescer::for_blocks(&sub.ref_blocks);
    let mut phase = PhaseObservations::new(sub);
    let mut records_by_uid: AlleleUidHashMap<&CapsuleVariantRecord> = AlleleUidHashMap::default();
    let mut ploidy_intervals: Vec<PloidyInterval> = if germline {
        sub.ploidy_exceptions.clone()
    } else {
        Vec::new()
    };

    // Germline and somatic calls per allele.
    let mut calls: [AlleleUidHashMap<MergedCall<'_>>; 2] = Default::default();
    let mut no_calls: Vec<(ContigId, u32, u32)> = Vec::new();
    let mut called_copies: Vec<CalledCopies> = Vec::new();

    for rec in &sub.records {
        let is_star = rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR);
        if !sub.spanning_deletions.is_empty() && germline {
            records_by_uid.entry(rec.allele_uid).or_insert(rec);
        }
        let alt = rec.source_alt_index.max(1);
        let dosage = rec.gt.alt_dosage_for(alt);
        if let Some((contig, pos, span)) = record_locus(rec) {
            if allele_linear_locus(&rec.allele_uid) != Some((contig, pos, span)) {
                return Err(CoreError::InvalidAllele(format!(
                    "AlleleUid does not encode record anchor {}:{pos}+{span}",
                    contig.0
                )));
            }
            if germline && rec.gt.is_called_ref_only() {
                let end = pos.checked_add(1).ok_or(CoreError::InvalidInterval {
                    start: pos,
                    end: pos,
                })?;
                let band = CallabilityBand::from_call(rec.gq_opt(), rec.dp_opt(), min_dp);
                for (w, s, e) in split_by_window(contig, pos, end)? {
                    bands.push(
                        w,
                        BandFact {
                            subject: sub.subject,
                            modality: sub.modality,
                            start_0based: s,
                            end_0based_excl: e,
                            band,
                        },
                    );
                }
                if !is_star && let Some(w) = synthesize_record_witness(rec, contig, pos) {
                    insert_witness_fact(&mut facts, sub, w);
                }
            }
            if germline {
                phase.add_record(rec, contig, pos, is_star && dosage > 0);
            }
            if germline && rec.gt.called_ploidy() == 0 {
                no_calls.push((contig, pos, pos.saturating_add(1)));
            }
            if germline && rec.gt.called_ploidy() > 0 {
                let end = pos.saturating_add(1);
                called_copies.push((contig, pos, end, rec.ploidy_override));
            }
        }

        if is_star {
            if germline {
                insert_explicit_star(&mut facts, sub, rec);
            }
            continue;
        }
        let has_fractional_signal = rec.somatic_vaf.is_some() || rec.heteroplasmy.is_some();
        if dosage > 0 || has_fractional_signal {
            let call = call_of(sub, rec, dosage);
            let [germline_calls, somatic_calls] = &mut calls;
            let same_kind = if call.somatic {
                somatic_calls
            } else {
                germline_calls
            };
            same_kind
                .entry(rec.allele_uid)
                .and_modify(|merged| merged.add(call, rec))
                .or_insert(MergedCall {
                    call,
                    rec,
                    haplotypes: None,
                });
        }
    }
    facts.extend(
        calls
            .into_iter()
            .flat_map(AlleleUidHashMap::into_values)
            .map(|m| (anchor_window(&m.rec.anchor), Fact::Call(m.call))),
    );
    if germline {
        for block in &sub.ref_blocks {
            bands.flush_before_block(block.contig, block.start_0based, &mut facts);
            for (w, s, e) in
                split_by_window(block.contig, block.start_0based, block.end_0based_excl)?
            {
                let band = BandFact {
                    subject: sub.subject,
                    modality: sub.modality,
                    start_0based: s,
                    end_0based_excl: e,
                    band: block.band,
                };
                if block.attrs.sites_only {
                    facts.push((w, Fact::Run(band)));
                } else {
                    bands.push(w, band);
                }
                phase.add_block(block, w, s, e);
            }
            if block.band != CallabilityBand::Band0Uncallable {
                let (start, end) = (block.start_0based, block.end_0based_excl);
                called_copies.push((block.contig, start, end, block.attrs.ploidy));
            }
        }
        bands.finish(&mut facts);
        ploidy_intervals.extend(most_copies(&called_copies));
        if !sub.spanning_deletions.is_empty() {
            let blocks = sub.ref_blocks.iter();
            no_calls.extend(
                blocks
                    .filter(|b| b.band == CallabilityBand::Band0Uncallable)
                    .map(|b| (b.contig, b.start_0based, b.end_0based_excl)),
            );
            no_calls = merge_overlapping(no_calls);
        }
        for &raw_del in &sub.spanning_deletions {
            if raw_del.start_0based >= raw_del.end_0based_excl {
                return Err(CoreError::InvalidInterval {
                    start: raw_del.start_0based,
                    end: raw_del.end_0based_excl,
                });
            }
            let del = normalize_stored_span(raw_del, &records_by_uid);
            let first = no_calls.partition_point(|&(contig, _, end)| {
                (contig, end) <= (del.contig, del.start_0based)
            });
            let holes: Vec<(u32, u32)> = no_calls
                .iter()
                .skip(first)
                .take_while(|&&(contig, start, _)| {
                    contig == del.contig && start < del.end_0based_excl
                })
                .map(|&(_, start, end)| (start, end))
                .collect();
            for (w, s, e) in split_by_window(del.contig, del.start_0based, del.end_0based_excl)? {
                let star = StarFact {
                    subject: sub.subject,
                    modality: sub.modality,
                    start_0based: s,
                    end_0based_excl: e,
                    is_hom: del.is_hom,
                    origin_allele: del.origin_allele,
                    written_first: false,
                    called_ploidy: del.called_ploidy,
                };
                facts.extend(
                    cut_star(star, &holes)
                        .into_iter()
                        .map(|piece| (w, Fact::Star(piece))),
                );
            }
        }
        for &wit in &sub.witnesses {
            if SubthresholdWitness::qualifies(wit.ad_alt, wit.vaf_bps) {
                insert_witness_fact(&mut facts, sub, wit);
            }
        }
        for p in &merge_touching(ploidy_intervals) {
            for (w, s, e) in split_by_window(p.contig, p.start_0based, p.end_0based_excl)? {
                facts.push((
                    w,
                    Fact::Ploidy(PloidyFact {
                        subject: sub.subject,
                        modality: sub.modality,
                        start_0based: s,
                        end_0based_excl: e,
                        copies: p.exception.copy_count(),
                    }),
                ));
            }
        }
    }
    facts.sort_unstable();
    facts.dedup();
    Ok((facts, phase.seen))
}

/// Phase of calls without an allele, as the records and blocks of one callset tell it.
struct PhaseObservations<'a> {
    sub: &'a CallsetSubmission,
    seen: Vec<(WindowId, PhaseFact)>,
}

impl<'a> PhaseObservations<'a> {
    const fn new(sub: &'a CallsetSubmission) -> Self {
        Self {
            sub,
            seen: Vec::new(),
        }
    }

    fn push(&mut self, window: WindowId, start_0based: u32, end_0based_excl: u32, kind: PhaseKind) {
        if let Some((prev_win, prev)) = self.seen.last_mut()
            && *prev_win == window
            && prev.kind == kind
            && prev.end_0based_excl == start_0based
        {
            prev.end_0based_excl = end_0based_excl;
            return;
        }
        let fact = PhaseFact {
            subject: self.sub.subject,
            modality: self.sub.modality,
            start_0based,
            end_0based_excl,
            kind,
        };
        self.seen.push((window, fact));
    }

    /// Adds a record that calls `REF` or `*` only, or nothing at all.
    fn add_record(&mut self, rec: &CapsuleVariantRecord, contig: ContigId, pos: u32, star: bool) {
        let gt = &rec.gt;
        let window = WindowId::from_linear_pos(contig, pos).0;
        let end = pos.saturating_add(1);
        let called = gt.called_ploidy();
        if let Some(kind) = one_copy_kind(gt.one_copy()) {
            self.push(window, pos, end, kind);
        }
        if gt.alleles.len() < 2 {
            return;
        }
        if called == 0 {
            if gt.phased {
                self.push(window, pos, end, PhaseKind::PhasedNoCall);
            }
        } else if star || gt.is_called_ref_only() {
            self.push(window, pos, end, called_kind(gt.phased));
            if gt.is_called_ref_only() && gt.is_written_first(0) {
                self.push(window, pos, end, PhaseKind::CalledFirst);
            }
        }
    }

    /// Adds the part of `block` in `window`.
    fn add_block(
        &mut self,
        block: &ReferenceBlockInterval,
        window: WindowId,
        start: u32,
        end: u32,
    ) {
        if block.band != CallabilityBand::Band0Uncallable {
            self.push(window, start, end, called_kind(block.attrs.phased));
        } else if block.attrs.phased {
            self.push(window, start, end, PhaseKind::PhasedNoCall);
        }
        if let Some(kind) = one_copy_kind(block.attrs.one_copy) {
            self.push(window, start, end, kind);
        }
        if block.attrs.called_first {
            self.push(window, start, end, PhaseKind::CalledFirst);
        }
    }
}

const fn one_copy_kind(written: OneCopy) -> Option<PhaseKind> {
    match written {
        OneCopy::Unknown => None,
        OneCopy::Haploid => Some(PhaseKind::Haploid),
        OneCopy::Half => Some(PhaseKind::Half),
    }
}

const fn called_kind(phased: bool) -> PhaseKind {
    if phased {
        PhaseKind::Phased
    } else {
        PhaseKind::Unphased
    }
}

/// Sorts `(contig, start, end)` intervals and joins the overlapping ones.
fn merge_overlapping(mut intervals: Vec<(ContigId, u32, u32)>) -> Vec<(ContigId, u32, u32)> {
    intervals.sort_unstable();
    let mut out: Vec<(ContigId, u32, u32)> = Vec::with_capacity(intervals.len());
    for (contig, start, end) in intervals {
        match out.last_mut() {
            Some(last) if last.0 == contig && start <= last.2 => last.2 = last.2.max(end),
            _ => out.push((contig, start, end)),
        }
    }
    out
}

/// Records the `*` copies written in a genotype. They are observed alleles, so they are kept apart
/// from the `*` inferred from an upstream deletion.
fn insert_explicit_star(
    facts: &mut Vec<WindowFact>,
    sub: &CallsetSubmission,
    rec: &CapsuleVariantRecord,
) {
    let alt = rec.source_alt_index.max(1);
    let dosage = rec.gt.alt_dosage_for(alt);
    let Some((contig, pos, _)) = record_locus(rec) else {
        return;
    };
    if dosage == 0 {
        return;
    }
    facts.push((
        WindowId::from_linear_pos(contig, pos).0,
        Fact::Star(StarFact {
            subject: sub.subject,
            modality: sub.modality,
            start_0based: pos,
            end_0based_excl: pos.saturating_add(1),
            is_hom: dosage >= 2,
            origin_allele: explicit_star_origin(contig, pos),
            written_first: rec.gt.is_written_first(alt),
            called_ploidy: None,
        }),
    ));
}

/// What `rec` says about its own allele, of which it has `dosage` copies.
fn call_of(sub: &CallsetSubmission, rec: &CapsuleVariantRecord, dosage: u8) -> CallFact {
    let slot = SlotKind::of(sub.partition);
    let alt = rec.source_alt_index.max(1);
    let partition = if slot == SlotKind::Germline {
        rec.partition
    } else {
        PartitionKind::SomaticDisjoint
    };
    let is_hom = dosage > 0 && rec.gt.is_hom_alt(alt);
    let pass = record_passes_filter(&rec.filter);
    CallFact {
        allele_uid: rec.allele_uid,
        subject: sub.subject,
        modality: sub.modality,
        slot,
        dosage,
        hom: is_hom,
        phased: rec.gt.phased,
        written_first: partition == PartitionKind::GermlineDiploid && rec.gt.is_written_first(alt),
        pass,
        gq: rec.gq,
        zero_gq: rec.gq_opt() == Some(0),
        somatic: partition == PartitionKind::SomaticDisjoint,
        somatic_vaf: rec.somatic_vaf,
        heteroplasmy: rec.heteroplasmy,
    }
}

/// The records of a germline callset that decide what the store says about a carried allele: by the
/// allele, with their place in `sub`. Several records can have the same allele.
#[must_use]
pub fn deciding_records(sub: &CallsetSubmission) -> HashMap<AlleleUid, usize> {
    let mut merged: AlleleUidHashMap<(MergedCall<'_>, usize)> = AlleleUidHashMap::default();
    for (place, rec) in sub.records.iter().enumerate() {
        let dosage = rec.gt.alt_dosage_for(rec.source_alt_index.max(1));
        if dosage == 0 || rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            continue;
        }
        let call = call_of(sub, rec, dosage);
        if call.somatic {
            continue;
        }
        merged
            .entry(rec.allele_uid)
            .and_modify(|(known, first)| {
                known.add(call, rec);
                if std::ptr::eq(known.rec, rec) {
                    *first = place;
                }
            })
            .or_insert((
                MergedCall {
                    call,
                    rec,
                    haplotypes: None,
                },
                place,
            ));
    }
    let places = merged.into_iter().map(|(uid, (_, place))| (uid, place));
    places.collect()
}

/// The call of one allele, combined over the records that name it.
struct MergedCall<'a> {
    call: CallFact,
    /// Record the call's quality comes from.
    rec: &'a CapsuleVariantRecord,
    /// Which haplotypes carry the allele, once several phased records were combined.
    haplotypes: Option<Vec<bool>>,
}

impl<'a> MergedCall<'a> {
    /// Phased records add up haplotype by haplotype. Without phase the copies may be the same
    /// ones, so the larger count wins.
    fn add(&mut self, call: CallFact, rec: &'a CapsuleVariantRecord) {
        let first = self
            .haplotypes
            .take()
            .unwrap_or_else(|| carrier_haplotypes(self.rec));
        let second = carrier_haplotypes(rec);
        if call.dosage > self.call.dosage {
            self.call = call;
            self.rec = rec;
        }
        if self.call.phased && call.phased && first.len() == second.len() {
            let both: Vec<bool> = first.iter().zip(&second).map(|(a, b)| *a || *b).collect();
            let copies = both.iter().filter(|c| **c).count();
            self.call.dosage = u8::try_from(copies).unwrap_or(u8::MAX);
            self.call.hom = copies > 0 && copies == both.len();
            self.call.written_first =
                !self.call.somatic && both.len() > 1 && copies == 1 && both.first() == Some(&true);
            self.haplotypes = Some(both);
        }
    }
}

fn carrier_haplotypes(rec: &CapsuleVariantRecord) -> Vec<bool> {
    let alt = rec.source_alt_index.max(1);
    rec.gt.alleles.iter().map(|a| *a == Some(alt)).collect()
}

/// Joins touching or overlapping intervals of equal copy number.
fn merge_touching(mut intervals: Vec<PloidyInterval>) -> Vec<PloidyInterval> {
    intervals.sort_unstable_by_key(|p| {
        let copies = p.exception.copy_count();
        (p.contig, copies, p.start_0based, p.end_0based_excl)
    });
    let mut out: Vec<PloidyInterval> = Vec::with_capacity(intervals.len());
    for next in intervals {
        match out.last_mut() {
            Some(prev)
                if prev.contig == next.contig
                    && prev.exception == next.exception
                    && next.start_0based <= prev.end_0based_excl
                    && next.start_0based < next.end_0based_excl =>
            {
                prev.end_0based_excl = prev.end_0based_excl.max(next.end_0based_excl);
            }
            _ => out.push(next),
        }
    }
    out
}

fn insert_witness_fact(
    facts: &mut Vec<WindowFact>,
    sub: &CallsetSubmission,
    w: SubthresholdWitness,
) {
    let win = WindowId::from_linear_pos(w.contig, w.pos_0based).0;
    facts.push((
        win,
        Fact::Witness(WitnessFact {
            subject: sub.subject,
            modality: sub.modality,
            allele_uid: w.allele_uid,
            contig: w.contig,
            pos_0based: w.pos_0based,
            ad_alt: w.ad_alt,
            dp: w.dp,
            vaf_bps: w.vaf_bps,
        }),
    ));
}

fn record_passes_filter(filter: &[String]) -> bool {
    filter.is_empty() || filter.iter().all(|f| f == "PASS")
}

fn anchor_window(anchor: &LocusAnchor) -> WindowId {
    match anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => WindowId::from_linear_pos(*contig, *pos_0based).0,
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => WindowId::from_linear_pos(*contig, *start_0based).0,
        LocusAnchor::GraphSnarl { start_node_id, .. } => WindowId {
            contig: GRAPH_CONTIG,
            window_idx: u32::try_from(start_node_id / u64::from(WINDOW_SIZE_BP))
                .unwrap_or(u32::MAX),
        },
    }
}

fn normalize_stored_span(
    span: SpanningDeletionInterval,
    records_by_uid: &AlleleUidHashMap<&CapsuleVariantRecord>,
) -> SpanningDeletionInterval {
    let Some(rec) = records_by_uid.get(&span.origin_allele).copied() else {
        return span;
    };
    let (
        LocusAnchor::Linear {
            contig, pos_0based, ..
        },
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        },
    ) = (&rec.anchor, &rec.payload)
    else {
        return span;
    };
    if *contig != span.contig || alt_bases.first() == Some(&b'<') || alt_bases == b"*" {
        return span;
    }
    let raw_ref_u32 = u32::try_from(ref_bases.len()).unwrap_or(u32::MAX);
    let was_naive_untrimmed = span.start_0based == pos_0based.saturating_add(1)
        && span.end_0based_excl == pos_0based.saturating_add(raw_ref_u32);
    if !was_naive_untrimmed {
        return span;
    }
    linear_spanning_deletion(
        span.contig,
        *pos_0based,
        ref_bases,
        alt_bases,
        span.is_hom,
        span.origin_allele,
    )
    .map_or(span, |trimmed| SpanningDeletionInterval {
        called_ploidy: span.called_ploidy,
        ..trimmed
    })
}

fn synthesize_record_witness(
    rec: &CapsuleVariantRecord,
    contig: ContigId,
    pos: u32,
) -> Option<SubthresholdWitness> {
    let alt = rec.alt_depth?;
    let vaf = if rec.dp == 0 {
        0
    } else {
        (u64::from(alt).saturating_mul(10_000) / u64::from(rec.dp)).min(u64::from(u16::MAX))
    };
    let ad_alt = u16::try_from(alt).unwrap_or(u16::MAX);
    let vaf_bps = u16::try_from(vaf).unwrap_or(u16::MAX);
    SubthresholdWitness::qualifies(ad_alt, vaf_bps).then(|| SubthresholdWitness {
        allele_uid: rec.allele_uid,
        contig,
        pos_0based: pos,
        ad_alt,
        dp: u16::try_from(rec.dp).unwrap_or(u16::MAX),
        vaf_bps,
    })
}
