//! Zero-copy `.wtl` [`TileView`] plane lookup and cold-tier fact extraction for hybrid
//! `.wtl + MemWAL` folding, re-compaction, and post-compaction `v1 -> v2` callset diffing.

use std::collections::BTreeMap;

use warptile_codec::PhasePlane;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, CallabilityBand, CoreError, GlobalSubjectId, LocalSubjectId, LogHeteroplasmy,
    ModalitySlot, SubjectStripeId, WindowId,
};
use warptile_stripe::{
    CallabilityPlane, CallabilitySubBlock, ModalitySection, SectionPhase, TileView, dequantize_gq,
};

use crate::facts::{
    BandFact, CallFact, CoverFact, Fact, OwnFact, PhaseFact, PloidyFact, SlotKind, StarFact,
    WitnessFact, explicit_star_origin,
};
use crate::facts_star::with_star_ploidy;
use crate::model::{AllelePlane, PlaneEntry};
use crate::tile_codec::TileAuxData;

/// Computes the [`PlaneEntry`] (`Common` vs `Rare` and `k_stripe`) of `allele` for `stripe`
/// directly from a zero-copy `.wtl` [`TileView`].
///
/// # Errors
/// Returns wire or section decoding errors.
pub fn lookup_allele_plane_in_view(
    stripe: SubjectStripeId,
    view: &TileView,
    allele: &AlleleUid,
) -> Result<Option<PlaneEntry>, CoreError> {
    let Some(a_idx) = view.allele_index(allele) else {
        return Ok(None);
    };
    let mut carriers = Bitmap::new();
    for entry in view.section_directory()? {
        if entry.stripe != stripe {
            continue;
        }
        if let Some(section) = view.decode_section(stripe, entry.modality)?
            && let Some(site) = section.site(a_idx)
        {
            carriers.or_inplace(site.carriers());
        }
    }
    if carriers.is_empty() {
        return Ok(None);
    }
    let k = u32::try_from(carriers.cardinality()).unwrap_or(u32::MAX);
    Ok(Some(PlaneEntry {
        plane: AllelePlane::classify(k),
        k_stripe: k,
    }))
}

/// Reconstructs the canonical window-clipped fact multiset (`fact -> 1`) of `stripe` from a `.wtl`
/// [`TileView`] (and optional `.wtl.col` [`TileAuxData`]).
///
/// # Errors
/// Returns wire or section decoding errors.
pub fn extract_facts_from_tile_view(
    stripe: SubjectStripeId,
    view: &TileView,
    aux: Option<&TileAuxData>,
) -> Result<BTreeMap<Fact, i64>, CoreError> {
    let mut sections = Vec::new();
    for entry in view.section_directory()? {
        if entry.stripe == stripe
            && let Some(section) = view.decode_section_with_phase(stripe, entry.modality)?
        {
            sections.push(section);
        }
    }
    let facts = extract_subject_facts(stripe, view, aux, &sections, None, true)?;
    Ok(facts.into_iter().map(|f| (f, 1)).collect())
}

/// Extracts the facts of the subjects in `only` (everybody when `None`) from the already decoded
/// germline `sections` of `stripe`, plus its somatic calls. `sections` must be decoded with phase
/// if `phase` is set; otherwise the facts do not tell the order of alleles (see
/// [`Fact::drop_order`]).
///
/// # Errors
/// Returns wire or section decoding errors.
pub(crate) fn extract_subject_facts<'s>(
    stripe: SubjectStripeId,
    view: &TileView,
    aux: Option<&TileAuxData>,
    sections: impl IntoIterator<Item = &'s ModalitySection>,
    only: Option<&Bitmap>,
    phase: bool,
) -> Result<Vec<Fact>, CoreError> {
    let mut out = Vec::new();
    let wanted = |local: LocalSubjectId| only.is_none_or(|o| o.contains(u32::from(local.0)));
    let inferred_from_plane = aux.is_none_or(|a| a.star_facts.is_empty());
    for section in sections {
        let ctx = SectionCtx::new(stripe, view.window(), section.modality);
        extract_bsi_band_facts(ctx, &section.callability, only, &mut out);
        let plane = if phase { section.phase.plane()? } else { None };
        extract_site_facts(ctx, view, aux, (section, plane), only, &mut out)?;
        if let Some(plane) = plane {
            extract_phase_facts(ctx, plane, only, &mut out);
        }
        if inferred_from_plane {
            extract_inferred_star_facts(ctx, section, only, &mut out);
        }
        for entry in &section.stars {
            let offset = entry.pos_0based.saturating_sub(ctx.win_start);
            let first = plane.and_then(|p| p.star_first.get(&offset));
            for (plane, is_hom) in [(&entry.star_het, false), (&entry.star_hom, true)] {
                for raw in plane.iter() {
                    if let Ok(local) = u16::try_from(raw).map(LocalSubjectId)
                        && wanted(local)
                    {
                        out.push(Fact::Star(StarFact {
                            subject: ctx.subject(local),
                            modality: ctx.modality,
                            start_0based: entry.pos_0based,
                            end_0based_excl: entry.pos_0based.saturating_add(1),
                            is_hom,
                            origin_allele: explicit_star_origin(
                                view.window().contig,
                                entry.pos_0based,
                            ),
                            written_first: first.is_some_and(|f| f.contains(raw)),
                            called_ploidy: None,
                        }));
                    }
                }
            }
        }
        extract_own_facts(ctx, view, section, only, &mut out)?;
        for w in section.witnesses.iter().filter(|w| wanted(w.local)) {
            out.push(Fact::Witness(WitnessFact {
                subject: ctx.subject(w.local),
                modality: ctx.modality,
                allele_uid: w.witness.allele_uid,
                contig: w.witness.contig,
                pos_0based: w.witness.pos_0based,
                ad_alt: w.witness.ad_alt,
                dp: w.witness.dp,
                vaf_bps: w.witness.vaf_bps,
            }));
        }
        for p in section.ploidy.iter().filter(|p| wanted(p.local)) {
            out.push(Fact::Ploidy(PloidyFact {
                subject: ctx.subject(p.local),
                modality: ctx.modality,
                start_0based: p.start_0based,
                end_0based_excl: p.end_0based_excl,
                copies: p.exception.copy_count(),
            }));
        }
    }
    extract_somatic_facts(stripe, view, &wanted, &mut out)?;
    if let Some(a) = aux {
        let calls = a.zero_dosage_calls.iter().chain(&a.extra_somatic);
        out.extend(
            calls
                .filter(|c| wanted(c.subject.local_id()))
                .map(|c| Fact::Call(*c)),
        );
        out.extend(
            a.star_facts
                .iter()
                .filter(|s| wanted(s.subject.local_id()))
                .map(|s| Fact::Star(*s)),
        );
        for &(modality, local_raw, s, e) in &a.band0_intervals {
            let local = LocalSubjectId(local_raw);
            if wanted(local) {
                out.push(Fact::Band(BandFact {
                    subject: GlobalSubjectId::from_stripe_and_local(stripe, local),
                    modality,
                    start_0based: s,
                    end_0based_excl: e,
                    band: CallabilityBand::Band0Uncallable,
                }));
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

fn extract_site_facts(
    ctx: SectionCtx,
    view: &TileView,
    aux: Option<&TileAuxData>,
    (section, plane): (&ModalitySection, Option<&PhasePlane>),
    only: Option<&Bitmap>,
    out: &mut Vec<Fact>,
) -> Result<(), CoreError> {
    // Tiles without phase were written before haplotype order was kept.
    let order_known = section.phase != SectionPhase::Unknown;
    let het_map: BTreeMap<(u32, u16), LogHeteroplasmy> = section
        .heteroplasmy
        .iter()
        .map(|h| ((h.allele_idx, h.local.0), h.level))
        .collect();
    for site in &section.sites {
        if only.is_some_and(|o| !o.intersect(site.carriers())) {
            continue;
        }
        let Some(tile_allele) = view.allele(site.allele_idx())? else {
            continue;
        };
        let uid = tile_allele.uid;
        let first = plane.and_then(|p| p.first.get(&site.allele_idx()));
        for (rank, raw_local) in site.carriers().iter().enumerate() {
            let Ok(local_u16) = u16::try_from(raw_local) else {
                continue;
            };
            if only.is_some_and(|o| !o.contains(raw_local)) {
                continue;
            }
            let two_copies = site.hom_alt().contains(raw_local);
            let default_gq = site.gq_bins().get(rank).copied().map_or(0, dequantize_gq);
            let (gq, hom) = aux
                .and_then(|a| a.get_exact_call_attr(ctx.modality, &uid, local_u16))
                .unwrap_or((default_gq, two_copies));
            let mut call = CallFact {
                allele_uid: uid,
                subject: ctx.subject(LocalSubjectId(local_u16)),
                modality: ctx.modality,
                slot: SlotKind::Germline,
                dosage: if two_copies { 2 } else { 1 },
                hom,
                phased: site.phased().contains(raw_local),
                written_first: first.is_some_and(|f| f.contains(raw_local)),
                pass: site.pass().contains(raw_local),
                gq,
                zero_gq: aux.is_some_and(|a| a.is_zero_gq((ctx.modality, uid), local_u16)),
                somatic: false,
                somatic_vaf: None,
                heteroplasmy: het_map.get(&(site.allele_idx(), local_u16)).copied(),
            };
            if !order_known {
                call.forget_phase();
            }
            out.push(Fact::Call(call));
        }
    }
    Ok(())
}

fn extract_own_facts(
    ctx: SectionCtx,
    view: &TileView,
    section: &ModalitySection,
    only: Option<&Bitmap>,
    out: &mut Vec<Fact>,
) -> Result<(), CoreError> {
    for own in &section.own_calls {
        let Some(allele) = view.allele(own.allele_idx)? else {
            continue;
        };
        for (set, copies) in [(&own.missing, 0), (&own.single, 1)] {
            let wanted = set
                .iter()
                .filter(|raw| only.is_none_or(|o| o.contains(*raw)));
            let locals = wanted.filter_map(|raw| u16::try_from(raw).ok());
            out.extend(locals.map(|local| {
                Fact::Own(OwnFact {
                    subject: ctx.subject(LocalSubjectId(local)),
                    modality: ctx.modality,
                    allele_uid: allele.uid,
                    copies,
                })
            }));
        }
    }
    Ok(())
}

fn extract_phase_facts(
    ctx: SectionCtx,
    plane: &PhasePlane,
    only: Option<&Bitmap>,
    out: &mut Vec<Fact>,
) {
    for run in &plane.runs {
        let locals = run.subjects.iter();
        let locals = locals.filter(|raw| only.is_none_or(|o| o.contains(*raw)));
        out.extend(locals.filter_map(|raw| {
            Some(Fact::Phase(PhaseFact {
                subject: ctx.subject(LocalSubjectId(u16::try_from(raw).ok()?)),
                modality: ctx.modality,
                start_0based: ctx.win_start.saturating_add(run.start),
                end_0based_excl: ctx.win_start.saturating_add(run.end),
                kind: run.kind.into(),
            }))
        }));
    }
}

fn extract_somatic_facts(
    stripe: SubjectStripeId,
    view: &TileView,
    wanted: &impl Fn(LocalSubjectId) -> bool,
    out: &mut Vec<Fact>,
) -> Result<(), CoreError> {
    if !view.has_somatic() {
        return Ok(());
    }
    let tile = view.decode_without_phase()?;
    for plane in tile.somatic().iter().filter(|p| p.stripe() == stripe) {
        let Some(tile_allele) = usize::try_from(plane.allele_idx())
            .ok()
            .and_then(|idx| tile.alleles().get(idx))
        else {
            continue;
        };
        for &(local, vaf) in plane.entries() {
            if !wanted(local) {
                continue;
            }
            out.push(Fact::Call(CallFact {
                allele_uid: tile_allele.uid,
                subject: GlobalSubjectId::from_stripe_and_local(stripe, local),
                modality: plane.modality(),
                slot: SlotKind::Somatic,
                dosage: 1,
                hom: false,
                phased: false,
                written_first: false,
                pass: true,
                gq: 40,
                zero_gq: false,
                somatic: true,
                somatic_vaf: Some(vaf),
                heteroplasmy: None,
            }));
        }
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct SectionCtx {
    stripe: SubjectStripeId,
    win_start: u32,
    modality: ModalitySlot,
}

impl SectionCtx {
    fn new(stripe: SubjectStripeId, window: WindowId, modality: ModalitySlot) -> Self {
        Self {
            stripe,
            win_start: u32::try_from(window.start_pos_0based()).unwrap_or(0),
            modality,
        }
    }

    const fn subject(self, local: LocalSubjectId) -> GlobalSubjectId {
        GlobalSubjectId::from_stripe_and_local(self.stripe, local)
    }
}

/// Run-length encoder of a per-subject state that changes at ascending window offsets.
struct RunTracker<'o, T> {
    runs: BTreeMap<u16, (u32, T)>,
    emit: &'o mut dyn FnMut(LocalSubjectId, u32, u32, T),
}

impl<T: Copy + PartialEq> RunTracker<'_, T> {
    /// Sets the state of `local` from `off` on (`None` ends the current run).
    fn set(&mut self, off: u32, local: u16, state: Option<T>) {
        if let Some(&(start, prev)) = self.runs.get(&local) {
            if state == Some(prev) {
                return;
            }
            self.runs.remove(&local);
            if start < off {
                (self.emit)(LocalSubjectId(local), start, off, prev);
            }
        }
        if let Some(state) = state {
            self.runs.insert(local, (off, state));
        }
    }

    fn finish(self) {
        for (local, (start, state)) in self.runs {
            (self.emit)(
                LocalSubjectId(local),
                start,
                warptile_core::WINDOW_SIZE_BP,
                state,
            );
        }
    }
}

fn restrict(mut planes: [Bitmap; 2], only: Option<&Bitmap>) -> [Bitmap; 2] {
    if let Some(only) = only {
        for plane in &mut planes {
            plane.and_inplace(only);
        }
    }
    planes
}

fn materialize_polar(active: &Bitmap, pb: &warptile_stripe::PolarBitmap) -> Bitmap {
    if pb.is_complement {
        active.andnot(&pb.stored)
    } else {
        pb.stored.clone()
    }
}

/// Emits the covered positions of a partly covered plane.
fn extract_covers(ctx: SectionCtx, blocks: &[CallabilitySubBlock], out: &mut Vec<Fact>) {
    let mut cur: Option<(u32, u32)> = None;
    let mut push = |start: u32, end: u32| match &mut cur {
        Some((_, last)) if *last == start => *last = end,
        Some((s, e)) => {
            let cover = CoverFact::new(ctx.stripe, ctx.modality, *s, *e);
            out.push(Fact::Cover(cover));
            (*s, *e) = (start, end);
        }
        None => cur = Some((start, end)),
    };
    for (block, base) in blocks.iter().zip((ctx.win_start..).step_by(4096)) {
        match &block.covered {
            Some(offsets) => {
                for off in offsets.iter() {
                    if let Some(pos) = base.checked_add(off) {
                        push(pos, pos.saturating_add(1));
                    }
                }
            }
            None => push(base, base.saturating_add(warptile_stripe::SUBBLOCK_BP)),
        }
    }
    if let Some((s, e)) = cur {
        out.push(Fact::Cover(CoverFact::new(ctx.stripe, ctx.modality, s, e)));
    }
}

fn extract_bsi_band_facts(
    ctx: SectionCtx,
    plane: &CallabilityPlane,
    only: Option<&Bitmap>,
    out: &mut Vec<Fact>,
) {
    let active = plane.active();
    if active.is_empty() || only.is_some_and(|o| !o.intersect(active)) {
        return;
    }
    let blocks = plane.blocks();
    // Bands of a partly covered plane count at its covered positions only.
    let partly_covered = blocks.iter().any(|b| b.covered.is_some());
    if partly_covered {
        extract_covers(ctx, &blocks, out);
    }
    let mut emit = |local, start: u32, end: u32, bits: u8| {
        let band = BandFact {
            subject: ctx.subject(local),
            modality: ctx.modality,
            start_0based: ctx.win_start.saturating_add(start),
            end_0based_excl: ctx.win_start.saturating_add(end),
            band: CallabilityBand::from_bits(bits),
        };
        out.push(if partly_covered {
            Fact::Run(band)
        } else {
            Fact::Band(band)
        });
    };
    let mut tracker = RunTracker {
        runs: BTreeMap::new(),
        emit: &mut emit,
    };
    let bits_of = |[p0, p1]: &[Bitmap; 2], raw: u32| {
        let bits = (u8::from(p1.contains(raw)) << 1) | u8::from(p0.contains(raw));
        (bits > 0).then_some(bits)
    };
    let mut cur = [Bitmap::new(), Bitmap::new()];
    for (block, base) in blocks.iter().zip((0_u32..).step_by(4096)) {
        let next = restrict(
            [
                materialize_polar(active, &block.slice0),
                materialize_polar(active, &block.slice1),
            ],
            only,
        );
        switch_planes(&mut cur, &next, base, &mut tracker, bits_of);
        for delta in &block.deltas {
            let flips = restrict([delta.slice0_xor.clone(), delta.slice1_xor.clone()], only);
            let offset = base.saturating_add(u32::from(delta.offset_in_block));
            flip_planes(&mut cur, &flips, offset, &mut tracker, bits_of);
        }
    }
    tracker.finish();
}

/// Emits the inferred `*` runs of a spanning-deletion plane. The plane does not record which
/// deletion caused a star, so the origin allele is the all-zero placeholder.
fn extract_inferred_star_facts(
    ctx: SectionCtx,
    section: &ModalitySection,
    only: Option<&Bitmap>,
    out: &mut Vec<Fact>,
) {
    let plane = &section.spanning_deletions;
    if plane.is_empty() {
        return;
    }
    let origin_allele = AlleleUid {
        coord_system: warptile_core::CoordSystemDigest([0; 24]),
        anchor_sort_key: [0; 16],
        vrs_digest: [0; 24],
    };
    // Sorted by subject and start, and disjoint for each subject.
    let mut ploidy = section.star_ploidy.clone();
    ploidy.sort_unstable_by_key(|p| (p.local, p.start_0based));
    let mut emit = |local, start: u32, end: u32, is_hom: bool| {
        let star = StarFact {
            subject: ctx.subject(local),
            modality: ctx.modality,
            start_0based: ctx.win_start.saturating_add(start),
            end_0based_excl: ctx.win_start.saturating_add(end),
            is_hom,
            origin_allele,
            written_first: false,
            called_ploidy: None,
        };
        let from = ploidy.partition_point(|p| p.local < local);
        let own = ploidy.get(from..).unwrap_or(&[]);
        let own = own.get(..own.partition_point(|p| p.local == local));
        let pieces = with_star_ploidy(star, own.unwrap_or(&[]));
        out.extend(pieces.into_iter().map(Fact::Star));
    };
    let mut tracker = RunTracker {
        runs: BTreeMap::new(),
        emit: &mut emit,
    };
    let state_of = |[het, hom]: &[Bitmap; 2], raw: u32| {
        if hom.contains(raw) {
            Some(true)
        } else {
            het.contains(raw).then_some(false)
        }
    };
    let mut cur = [Bitmap::new(), Bitmap::new()];
    let mut base = 0_u32;
    for block in 0.. {
        let Some((checkpoint, transitions)) = plane.sub_block(block) else {
            break;
        };
        let next = restrict(checkpoint.clone(), only);
        switch_planes(&mut cur, &next, base, &mut tracker, state_of);
        for t in transitions {
            let flips = restrict(t.delta.clone(), only);
            flip_planes(
                &mut cur,
                &flips,
                u32::from(t.offset),
                &mut tracker,
                state_of,
            );
        }
        base = base.saturating_add(warptile_stripe::SUBBLOCK_BP);
    }
    tracker.finish();
}

fn switch_planes<T: Copy + PartialEq>(
    cur: &mut [Bitmap; 2],
    next: &[Bitmap; 2],
    offset: u32,
    tracker: &mut RunTracker<'_, T>,
    state: impl Fn(&[Bitmap; 2], u32) -> Option<T>,
) {
    let [a, b] = &*cur;
    let [c, d] = next;
    let flips = [a.xor(c), b.xor(d)];
    flip_planes(cur, &flips, offset, tracker, state);
}

fn flip_planes<T: Copy + PartialEq>(
    cur: &mut [Bitmap; 2],
    flips: &[Bitmap; 2],
    offset: u32,
    tracker: &mut RunTracker<'_, T>,
    state: impl Fn(&[Bitmap; 2], u32) -> Option<T>,
) {
    for (plane, flip) in cur.iter_mut().zip(flips) {
        plane.xor_inplace(flip);
    }
    let [a, b] = flips;
    for raw in a.or(b).iter() {
        if let Ok(local) = u16::try_from(raw) {
            tracker.set(offset, local, state(cur, raw));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use warptile_stripe::PolarBitmap;

    #[test]
    fn extract_covers_coalesces_direct_and_full_subblocks() {
        let p = PolarBitmap {
            is_complement: false,
            stored: Bitmap::new(),
        };
        let sb = |covered| CallabilitySubBlock {
            slice0: p.clone(),
            slice1: p.clone(),
            deltas: vec![],
            covered,
        };
        let ctx = SectionCtx {
            stripe: SubjectStripeId(0),
            win_start: 65_536,
            modality: ModalitySlot::SrsWgs,
        };
        let (mut sb0, mut sb2) = (Bitmap::from_range(10..20), Bitmap::from_range(0..5));
        sb0.add_range(4090..4096);
        sb2.add(100);
        let blocks = [
            sb(Some(sb0)),
            sb(None),
            sb(Some(sb2)),
            sb(Some(Bitmap::new())),
        ];
        let mut out = Vec::new();
        extract_covers(ctx, &blocks, &mut out);
        let got: Vec<(u32, u32)> = out
            .into_iter()
            .filter_map(|f| match f {
                Fact::Cover(c) => Some((c.start_0based, c.end_0based_excl)),
                _ => None,
            })
            .collect();
        assert_eq!(
            got,
            vec![(65_546, 65_556), (69_626, 73_733), (73_828, 73_829)]
        );
    }
}
