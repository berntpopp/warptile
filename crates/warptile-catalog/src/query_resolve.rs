//! Single-locus resolution: turns one stripe's evidence into counts, resolved subjects and
//! cross-technology concordance through the shared evaluator in [`crate::query_eval`].

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;
use std::sync::Arc;

use bytes::Bytes;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, COMMON_PLANE_THRESHOLD, CallabilityBand, CoreError, GlobalSubjectId, LocalSubjectId,
    ModalitySlot, PrecedenceOrder, SubjectStripeId,
};
use warptile_stripe::{
    LocusSectionSlice, SitePlane, SitePosting, SuperTileView, TileView, dequantize_gq,
};

use crate::deletion_vectors::StripeMvccVector;
use crate::facts::{CallFact, SlotKind};
use crate::manifest::StripeStateRef;
use crate::model::{LocusQueryResult, SomaticHit};
use crate::query::{Locus, LocusResolution, QueryContext, ResolvedSubject, collect_cold_somatic};
use crate::query_bits::{Bits, words_for};
use crate::query_eval::{
    AlleleDose, ExpectedPloidy, LocusState, ModEvidence, apply_assume_hom_ref_all,
};
use crate::query_overlay::{add_hot_calls, ploidy_kind};
use crate::query_stripe::{ScanRequest, StripeScan};
use crate::tile_codec::TileAuxData;

#[path = "query_resolve_merge.rs"]
mod merge;
use merge::{apply_aux_band0, collect_tiles_merged};

/// Carrier bitplanes of the queried allele in one modality.
#[derive(Clone, Copy)]
pub(crate) struct EntryPlanes<'a> {
    carriers: &'a Bitmap,
    hom_alt: &'a Bitmap,
    phased: &'a Bitmap,
    pass: &'a Bitmap,
    gq_bins: &'a [u8],
}

impl<'a> From<&'a SitePlane> for EntryPlanes<'a> {
    fn from(site: &'a SitePlane) -> Self {
        Self {
            carriers: site.carriers(),
            hom_alt: site.hom_alt(),
            phased: site.phased(),
            pass: site.pass(),
            gq_bins: site.gq_bins(),
        }
    }
}

impl<'a> From<&'a SitePosting> for EntryPlanes<'a> {
    fn from(site: &'a SitePosting) -> Self {
        Self {
            carriers: &site.carriers,
            hom_alt: &site.hom_alt,
            phased: &site.phased,
            pass: &site.pass,
            gq_bins: &site.gq_bins,
        }
    }
}

/// One stripe's evidence at the queried locus.
pub struct StripeLocus<'a> {
    pub(crate) stripe: SubjectStripeId,
    pub(crate) words: usize,
    pub(crate) par: bool,
    pub(crate) allele: Option<AlleleUid>,
    pub(crate) expected: &'a ExpectedPloidy,
    pub(crate) evidence: &'a [ModEvidence],
    /// Compacted carriers of the queried allele per evidence entry.
    pub(crate) planes: Vec<Option<EntryPlanes<'a>>>,
    /// Subjects answered by `planes` (`None` = all).
    pub(crate) cold_mask: Option<&'a Bits>,
    pub(crate) hot_calls: &'a [(u32, CallFact)],
    pub(crate) aux: Option<&'a TileAuxData>,
}

/// Accumulates a locus query over stripes.
pub(crate) struct LocusCollector {
    pub(crate) totals: LocusQueryResult,
    pub(crate) resolution: LocusResolution,
    pub(crate) discordant: BTreeSet<GlobalSubjectId>,
    /// Whether every resolved subject is listed, or only counted.
    pub(crate) materialize: bool,
}

impl StripeLocus<'_> {
    fn dose_of(&self, state: &mut LocusState, entries: Range<usize>) -> AlleleDose {
        let mut dose = AlleleDose::new(self.words);
        for (slot, entry) in entries.clone().enumerate() {
            if let Some(Some(p)) = self.planes.get(entry) {
                let pass = (p.pass != p.carriers).then_some(p.pass);
                dose.add_carriers(state, slot, self.cold_mask, p.carriers, p.hom_alt, pass);
            }
        }
        if let Some(evidence) = self.evidence.get(entries) {
            add_hot_calls(self.hot_calls, evidence, state, &mut dose);
        }
        state.fit_stars(&dose, self.expected, self.par);
        dose
    }

    pub(crate) fn collect(&self, out: &mut LocusCollector) {
        let mut state = LocusState::new(self.evidence.len(), self.words);
        state.evaluate(self.evidence, self.expected, self.par);
        let dose = self.dose_of(&mut state, 0..self.evidence.len());
        let totals = &mut out.totals;
        add(&mut totals.an.an_total_with_star, state.an_total);
        add(&mut totals.an.star_ac, state.star_ac);
        add(
            &mut totals.an.an_non_star,
            state.an_total.saturating_sub(state.star_ac),
        );
        add(&mut totals.an.callable_subjects, state.callable);
        add(&mut totals.zero_ploidy_subjects, state.zero_ploidy);
        let counts = dose.counts();
        add(&mut totals.ac, counts.ac);
        add(&mut totals.ac_pass, counts.ac_pass);
        add(&mut totals.carrier_subjects, counts.carriers);
        add(&mut totals.hom_alt_subjects, counts.hom_alt);
        for (ev, claimed) in self.evidence.iter().zip(&state.claimed) {
            if let Some(slot) = totals
                .resolved_by_modality
                .get_mut(usize::from(ev.modality.as_u8()))
            {
                add(slot, claimed.popcnt());
            }
        }
        if self.evidence.len() > 1 {
            self.compare_modalities(out);
        }
        if out.materialize {
            self.list_subjects(&state, &dose, out);
        }
    }

    /// Compares the genotype each modality gives on its own.
    fn compare_modalities(&self, out: &mut LocusCollector) {
        let single: Vec<(LocusState, AlleleDose)> = (0..self.evidence.len())
            .filter_map(|entry| {
                let range = entry..entry.saturating_add(1);
                let mut state = LocusState::new(1, self.words);
                state.evaluate(self.evidence.get(range.clone())?, self.expected, self.par);
                let dose = self.dose_of(&mut state, range);
                Some((state, dose))
            })
            .collect();
        let mut both = Bits::new(self.words);
        let mut diff = Bits::new(self.words);
        for (i, (a, dose_a)) in single.iter().enumerate() {
            for (b, dose_b) in single.iter().skip(i.saturating_add(1)) {
                let (Some(claimed_a), Some(claimed_b)) = (a.claimed.first(), b.claimed.first())
                else {
                    continue;
                };
                both.copy_from(claimed_a);
                both.and(claimed_b);
                diff.clear_all();
                for (x, y) in [
                    (&dose_a.one, &dose_b.one),
                    (&dose_a.two, &dose_b.two),
                    (&a.star_one, &b.star_one),
                    (&a.star_two, &b.star_two),
                ] {
                    diff.or_xor(x, y);
                }
                diff.and(&both);
                let (compared, discordant) = (both.popcnt(), diff.popcnt());
                let concordance = &mut out.resolution.concordance;
                add(&mut concordance.compared_pairs, compared);
                add(
                    &mut concordance.concordant_pairs,
                    compared.saturating_sub(discordant),
                );
                out.discordant.extend(
                    diff.iter()
                        .map(|l| GlobalSubjectId::from_stripe_and_local(self.stripe, l)),
                );
            }
        }
    }

    fn list_subjects(&self, state: &LocusState, dose: &AlleleDose, out: &mut LocusCollector) {
        for (entry, (ev, claimed)) in self.evidence.iter().zip(&state.claimed).enumerate() {
            let calls = self.calls_of(entry, ev.modality);
            for local in claimed.iter() {
                let dosage = dose.dosage_of(local.0);
                out.resolution.resolved.push(ResolvedSubject {
                    subject: GlobalSubjectId::from_stripe_and_local(self.stripe, local),
                    modality: ev.modality,
                    ploidy: state.ploidy_of(local.0),
                    star: state.star_of(local.0),
                    call: calls
                        .get(&local.0)
                        .filter(|_| dosage > 0)
                        .map(|&call| (call, dosage)),
                });
            }
        }
    }

    /// Reports `(modality, subject, GQ if given, PASS)` of the queried allele for every subject resolved by the
    /// modality that made the call.
    pub fn for_each_call(
        &self,
        state: &LocusState,
        mut visit: impl FnMut(ModalitySlot, LocalSubjectId, Option<u8>, bool),
    ) {
        for (entry, (ev, claimed)) in self.evidence.iter().zip(&state.claimed).enumerate() {
            if let (Some(uid), Some(Some(p))) = (self.allele, self.planes.get(entry)) {
                let all_pass = p.pass == p.carriers;
                let exact = self
                    .aux
                    .map_or(&[][..], |a| a.exact_calls(ev.modality, uid));
                let mut exact = exact.iter().peekable();
                for (rank, raw) in p.carriers.iter().enumerate() {
                    let Ok(local) = u16::try_from(raw) else {
                        continue;
                    };
                    if !claimed.contains(local)
                        || self.cold_mask.is_some_and(|m| !m.contains(local))
                    {
                        continue;
                    }
                    // Both ascend.
                    while exact.next_if(|(other, ..)| *other < local).is_some() {}
                    let gq = exact.next_if(|(other, ..)| *other == local).map_or_else(
                        || p.gq_bins.get(rank).copied().map_or(0, dequantize_gq),
                        |(_, gq, _)| *gq,
                    );
                    let zero = || {
                        let key = (ev.modality, uid);
                        self.aux.is_some_and(|a| a.is_zero_gq(key, local))
                    };
                    let gq = (gq > 0 || zero()).then_some(gq);
                    let pass = all_pass || p.pass.contains(raw);
                    visit(ev.modality, LocalSubjectId(local), gq, pass);
                }
            }
            let mut hot = BTreeMap::new();
            self.add_hot(ev.modality, &mut hot);
            for (local, call) in hot {
                if claimed.contains(local) {
                    visit(ev.modality, LocalSubjectId(local), call.gq_opt(), call.pass);
                }
            }
        }
    }

    /// Adds the uncompacted calls of `modality`, keeping the highest dosage per subject.
    fn add_hot(&self, modality: ModalitySlot, out: &mut BTreeMap<u16, CallFact>) {
        for (_, call) in self
            .hot_calls
            .iter()
            .filter(|(_, c)| c.modality == modality)
        {
            let slot = out.entry(call.subject.local_id().0).or_insert(*call);
            if call.dosage >= slot.dosage {
                *slot = *call;
            }
        }
    }

    /// Calls of the queried allele with their attributes, keyed by stripe-local subject.
    fn calls_of(&self, entry: usize, modality: ModalitySlot) -> BTreeMap<u16, CallFact> {
        let mut out = BTreeMap::new();
        let Some(allele_uid) = self.allele else {
            return out;
        };
        if let Some(Some(p)) = self.planes.get(entry) {
            for (rank, raw) in p.carriers.iter().enumerate() {
                let Ok(local) = u16::try_from(raw) else {
                    continue;
                };
                if self.cold_mask.is_some_and(|m| !m.contains(local)) {
                    continue;
                }
                let two_copies = p.hom_alt.contains(raw);
                let default_gq = p.gq_bins.get(rank).copied().map_or(0, dequantize_gq);
                let (gq, hom) = self
                    .aux
                    .and_then(|a| a.get_exact_call_attr(modality, &allele_uid, local))
                    .unwrap_or((default_gq, two_copies));
                out.insert(
                    local,
                    CallFact {
                        allele_uid,
                        subject: GlobalSubjectId::from_stripe_and_local(
                            self.stripe,
                            LocalSubjectId(local),
                        ),
                        modality,
                        slot: SlotKind::Germline,
                        dosage: if two_copies { 2 } else { 1 },
                        hom,
                        phased: p.phased.contains(raw),
                        written_first: false,
                        pass: p.pass.contains(raw),
                        gq,
                        zero_gq: false,
                        somatic: false,
                        somatic_vaf: None,
                        heteroplasmy: None,
                    },
                );
            }
        }
        self.add_hot(modality, &mut out);
        out
    }
}

fn add(slot: &mut u64, value: u64) {
    *slot = slot.saturating_add(value);
}

impl QueryContext<'_> {
    /// Resolves `locus` in one stripe and adds it to `out`.
    pub(crate) fn collect_stripe(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        stripe: SubjectStripeId,
        out: &mut LocusCollector,
    ) -> Result<(), CoreError> {
        let tile_ref = self.partitions.tile_stripe_ref(locus.window, stripe);
        match tile_ref {
            Some(sref) if !self.wal.has_entries(locus.window, stripe) => {
                self.collect_compacted(locus, order, stripe, sref, out)
            }
            _ => self.collect_overlaid(locus, order, stripe, out),
        }
    }

    fn collect_overlaid(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        stripe: SubjectStripeId,
        out: &mut LocusCollector,
    ) -> Result<(), CoreError> {
        let request = ScanRequest {
            contig: locus.contig,
            range: locus.pos..locus.pos.saturating_add(1),
            order,
            only: None,
            phase: false,
            positions: None,
        };
        let Some(mut scan) = StripeScan::load(*self, locus.window, stripe, &request)? else {
            return Ok(());
        };
        let indices = scan
            .view
            .as_ref()
            .map_or_else(|| Ok(Vec::new()), |view| view.alleles_at_pos(locus.pos))?;
        let indices: Vec<u32> = indices.into_iter().map(|(idx, _)| idx).collect();
        scan.seek(locus.pos, &indices)?;
        if let Some(uid) = locus.allele {
            let target = scan.view.as_ref().and_then(|v| v.allele_index(&uid));
            scan.select(target, &uid);
            scan.somatic_hits(&uid, &mut out.resolution.somatic)?;
        }
        scan.stripe_locus(locus.allele).collect(out);
        Ok(())
    }

    fn collect_compacted(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        stripe: SubjectStripeId,
        sref: &StripeStateRef,
        out: &mut LocusCollector,
    ) -> Result<(), CoreError> {
        let Some(vector) = self.vectors.get(&stripe) else {
            return Ok(());
        };
        let has_listed = out.materialize;
        let read = |tile: &StripeStateRef| self.tile_locus(locus, stripe, tile, has_listed);
        let mut found = sref.of_each_tile(&read)?;
        if found.len() > 1 && has_listed && !sref.may_have_aux() {
            drop_common_bins(&mut found);
        }
        let assume_hom_ref = self.assume_hom_ref_for_locus(locus);
        if found.len() > 1 && assume_hom_ref {
            for tile in &found {
                out.resolution.somatic.extend_from_slice(&tile.somatic);
            }
            collect_tiles_merged(*self, locus, order, vector, &found, out)?;
        } else {
            // Parts have different people, so their counts add up.
            for tile in &found {
                out.resolution.somatic.extend_from_slice(&tile.somatic);
                self.collect_tile(locus, order, vector, tile, assume_hom_ref, out)?;
            }
        }
        Ok(())
    }

    fn assume_hom_ref_for_locus(&self, locus: Locus) -> bool {
        self.assume_hom_ref_for_uid(locus.contig, locus.pos, locus.allele)
    }

    /// Reads what a tile without parts has at `locus`.
    fn tile_locus(
        &self,
        locus: Locus,
        stripe: SubjectStripeId,
        sref: &StripeStateRef,
        materialize: bool,
    ) -> Result<TileLocus, CoreError> {
        let band0 = self.policy.min_ref_band == CallabilityBand::Band0Uncallable;
        let need_aux = sref.aux_column_key.is_some()
            && (materialize || band0 || self.assume_hom_ref.is_some() || sref.needs_aux_for_an());
        let mut out = TileLocus::default();
        if need_aux {
            out.aux = self.tile_cache.get_or_load_tile(sref)?.aux;
        } else if let Some(found) = self.fetch_locus_slices_partial(locus, stripe, sref)? {
            (out.slices, out.target) = (found.slices, found.target_idx);
            return Ok(out);
        }
        let view = self.tile_cache.get_or_load_part(sref)?;
        (out.slices, out.target) = self.decode_locus_slices(locus, stripe, &view)?;
        if let (Some(uid), Some(vector)) = (locus.allele, self.vectors.get(&stripe)) {
            let (view, aux) = (TileView::from(view), out.aux.as_deref());
            collect_cold_somatic(stripe, uid, &view, aux, vector, &mut out.somatic)?;
        }
        Ok(out)
    }

    fn collect_tile(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        vector: &StripeMvccVector,
        tile: &TileLocus,
        assume_hom_ref: bool,
        out: &mut LocusCollector,
    ) -> Result<(), CoreError> {
        let stripe = vector.stripe;
        let band0 = self.policy.min_ref_band == CallabilityBand::Band0Uncallable;
        let TileLocus {
            slices,
            target,
            aux,
            ..
        } = tile;
        let mut present: Vec<(ModalitySlot, Bitmap, Option<&LocusSectionSlice>)> = Vec::new();
        for modality in order.0 {
            if let Some((_, slice)) = slices.iter().find(|(m, _)| *m == modality) {
                present.push((modality, vector.effective_active(modality), Some(slice)));
            } else if assume_hom_ref && self.locus_in_scope(modality, locus.contig, locus.pos) {
                let active = vector.effective_active(modality);
                if !active.is_empty() {
                    present.push((modality, active, None));
                }
            }
        }
        let words = present.iter().map(|(_, a, _)| words_for(a)).max();
        let Some(words) = words.filter(|&w| w > 0) else {
            return Ok(());
        };
        let mut evidence = Vec::with_capacity(present.len());
        let mut planes = Vec::with_capacity(present.len());
        let mut own_calls = Vec::with_capacity(present.len());
        for (modality, active, slice) in &present {
            let mut ev = ModEvidence::new(*modality, Bits::from_bitmap(words, active), words);
            if let Some(slice) = slice {
                slice_evidence(slice, &mut ev);
            }
            if let Some(aux) = aux.as_deref() {
                apply_aux_band0(aux, *modality, locus.pos, band0, assume_hom_ref, &mut ev);
            }
            let site = slice.and_then(|s| target.and_then(|idx| s.site(idx)));
            let own =
                slice.and_then(|s| s.own_calls.iter().find(|o| Some(o.allele_idx) == *target));
            evidence.push(ev);
            planes.push(site.map(EntryPlanes::from));
            own_calls.push(own);
        }
        if assume_hom_ref {
            apply_assume_hom_ref_all(
                &mut evidence,
                stripe,
                locus.contig,
                locus.pos,
                self.assume_hom_ref,
            )?;
        }
        for (ev, own) in evidence.iter_mut().zip(own_calls) {
            if let Some(own) = own {
                ev.apply_own_calls(Some(own), None, &[]);
            }
        }
        let expected = ExpectedPloidy::new(*self, locus.contig, stripe, words)?;
        StripeLocus {
            stripe,
            words,
            par: self.in_par(locus.contig, locus.pos),
            allele: locus.allele,
            expected: &expected,
            evidence: &evidence,
            planes,
            cold_mask: None,
            hot_calls: &[],
            aux: aux.as_deref(),
        }
        .collect(out);
        Ok(())
    }

    fn decode_locus_slices(
        &self,
        locus: Locus,
        stripe: SubjectStripeId,
        view: &SuperTileView<Bytes>,
    ) -> Result<(LocusSlices, Option<u32>), CoreError> {
        let target = locus.allele.and_then(|uid| view.allele_index(&uid));
        let mut indices: Vec<u32> = view
            .alleles_at_pos(locus.pos)?
            .into_iter()
            .map(|(idx, _)| idx)
            .chain(target)
            .collect();
        indices.sort_unstable();
        indices.dedup();
        let min_band = self.policy.min_ref_band.max(CallabilityBand::Band1Low);
        let mut slices = Vec::new();
        for entry in view.section_directory()? {
            let modality = entry.modality;
            if entry.stripe == stripe
                && self.locus_in_scope(modality, locus.contig, locus.pos)
                && let Some(slice) = view
                    .decode_locus_section_slice(stripe, modality, locus.pos, min_band, &indices)?
            {
                slices.push((modality, slice));
            }
        }
        Ok((slices, target))
    }
}

/// What one tile has at a locus.
#[derive(Default)]
struct TileLocus {
    slices: LocusSlices,
    /// Tile index of the queried allele.
    target: Option<u32>,
    aux: Option<Arc<TileAuxData>>,
    somatic: Vec<SomaticHit>,
}

/// Drops the qualities of the queried allele where one tile would not have any, because the allele
/// has many carriers in all parts together.
fn drop_common_bins(parts: &mut [TileLocus]) {
    let mut carriers: BTreeMap<ModalitySlot, u64> = BTreeMap::new();
    for part in &*parts {
        for (modality, slice) in &part.slices {
            let site = part.target.and_then(|idx| slice.site(idx));
            let count = site.map_or(0, |s| s.carriers.cardinality());
            let sum = carriers.entry(*modality).or_default();
            *sum = sum.saturating_add(count);
        }
    }
    for part in parts {
        for (modality, slice) in &mut part.slices {
            let count = carriers.get(modality).copied().unwrap_or(0);
            if count >= u64::from(COMMON_PLANE_THRESHOLD) {
                slice.sites.iter_mut().for_each(|(_, s)| s.gq_bins.clear());
            }
        }
    }
}

/// Decoded evidence of each modality at one locus.
type LocusSlices = Vec<(ModalitySlot, LocusSectionSlice)>;

fn slice_evidence(slice: &LocusSectionSlice, ev: &mut ModEvidence) {
    ev.ref_pass.or_words(slice.ref_pass.words());
    ev.called.or_words(slice.called.words());
    for (_, site) in &slice.sites {
        ev.carriers.or_bitmap(&site.carriers);
    }
    ev.star_het.or_bitmap(&slice.star_het);
    ev.star_hom.or_bitmap(&slice.star_hom);
    ev.has_star |= !slice.star_het.is_empty() || !slice.star_hom.is_empty();
    ev.inferred_het.or_bitmap(&slice.inferred_het);
    ev.inferred_hom.or_bitmap(&slice.inferred_hom);
    ev.has_inferred |= !slice.inferred_het.is_empty() || !slice.inferred_hom.is_empty();
    for p in &slice.ploidy {
        ev.set_ploidy(ploidy_kind(p.exception.copy_count()), p.local.0);
    }
    for p in &slice.star_ploidy {
        ev.set_star_ploidy(p.exception.copy_count(), p.local.0);
    }
}

impl LocusCollector {
    /// Adds what was collected from later stripes.
    pub(crate) fn append(&mut self, later: Self) {
        let (totals, more) = (&mut self.totals, later.totals);
        add(&mut totals.an.an_non_star, more.an.an_non_star);
        add(&mut totals.an.star_ac, more.an.star_ac);
        let (all, with_star) = (
            &mut totals.an.an_total_with_star,
            more.an.an_total_with_star,
        );
        add(all, with_star);
        add(&mut totals.an.callable_subjects, more.an.callable_subjects);
        add(&mut totals.ac, more.ac);
        add(&mut totals.ac_pass, more.ac_pass);
        add(&mut totals.hom_alt_subjects, more.hom_alt_subjects);
        add(&mut totals.carrier_subjects, more.carrier_subjects);
        add(&mut totals.zero_ploidy_subjects, more.zero_ploidy_subjects);
        let by_modality = totals.resolved_by_modality.iter_mut();
        for (all, more) in by_modality.zip(more.resolved_by_modality) {
            add(all, more);
        }
        let (found, more) = (&mut self.resolution, later.resolution);
        found.resolved.extend(more.resolved);
        found.somatic.extend(more.somatic);
        let (pairs, more) = (&mut found.concordance, more.concordance);
        add(&mut pairs.compared_pairs, more.compared_pairs);
        add(&mut pairs.concordant_pairs, more.concordant_pairs);
        self.discordant.extend(later.discordant);
    }

    pub(crate) fn finish(mut self) -> (LocusQueryResult, LocusResolution) {
        self.resolution.resolved.sort_by_key(|r| r.subject);
        self.resolution
            .somatic
            .sort_by_key(|h: &SomaticHit| (h.subject, h.modality));
        self.resolution.concordance.discordant_subjects = self.discordant.into_iter().collect();
        self.resolution.zero_ploidy = self.totals.zero_ploidy_subjects;
        (self.totals, self.resolution)
    }
}
