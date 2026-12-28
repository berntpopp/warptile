//! Evaluates one `(window, stripe)` at a sequence of loci, combining compacted `.wtl` planes with
//! the `MemWAL` overlay through the shared evaluator in [`crate::query_eval`].

use std::collections::HashMap;
use std::ops::Range;
use std::sync::Arc;

use croaring::Bitmap;
use warptile_core::{
    AlleleUid, CallabilityBand, ContigId, CoreError, ModalitySlot, PrecedenceOrder,
    SubjectStripeId, WindowId,
};
use warptile_stripe::{
    CallabilityForwardCursor, ModalitySection, SectionPhase, SitePlane, StarForwardCursor, TileView,
};

use crate::analytics_group_reads::Witnesses;
use crate::call_filter::RejectedHere;
use crate::deletion_vectors::StripeMvccVector;
use crate::facts::{Fact, fold_facts, is_fact_live};
use crate::manifest::StripeStateRef;
use crate::model::SomaticHit;
use crate::query::{QueryContext, collect_cold_somatic};
use crate::query_bits::{Bits, words_for};
use crate::query_eval::{AlleleDose, ExpectedPloidy, LocusState, ModEvidence};
use crate::query_overlay::{
    HotOverlay, IntervalSweep, add_hot_calls, ploidy_kind, star_ploidy_kind, wal_subjects,
};
use crate::query_own::SharedLocus;
use crate::query_phase::{CarrierPhase, PhaseScan, hot_carriers};
use crate::query_resolve::{EntryPlanes, StripeLocus};
use crate::query_window::is_few;
use crate::tile_codec::{TileAuxData, extract_subject_facts};

/// Which loci and modalities a scan covers.
#[derive(Debug, Clone)]
pub(crate) struct ScanRequest {
    pub(crate) contig: ContigId,
    pub(crate) range: Range<u32>,
    pub(crate) order: PrecedenceOrder,
    /// Restricts the scan to one modality.
    pub(crate) only: Option<ModalitySlot>,
    /// Loads the phase and allele order of the genotypes.
    pub(crate) phase: bool,
    /// The only positions that [`StripeScan::seek`] will be asked for, ascending, if they are known.
    pub(crate) positions: Option<Vec<u32>>,
}

#[derive(Clone)]
pub(crate) struct ColdSection {
    pub(crate) section: Arc<ModalitySection>,
    pub(crate) cursor: CallabilityForwardCursor,
    stars: StarForwardCursor,
    pub(crate) star_entries: Arc<HashMap<u32, usize>>,
    pub(crate) ploidy: Option<IntervalSweep>,
    /// Position of each allele's site plane, indexed by tile allele index.
    site_of: Arc<Vec<u32>>,
    pub(crate) band0: Option<IntervalSweep>,
}

const NO_SITE: u32 = u32::MAX;

impl ColdSection {
    fn new(
        section: ModalitySection,
        words: usize,
        aux_band0: Option<&TileAuxData>,
    ) -> Result<Self, CoreError> {
        let cursor = section.callability.forward_cursor()?;
        let group = section.modality.as_u8();
        let has_ploidy = !section.ploidy.is_empty() || !section.star_ploidy.is_empty();
        let ploidy = has_ploidy.then(|| {
            let mut sweep = IntervalSweep::new(words);
            for p in &section.ploidy {
                let kind = ploidy_kind(p.exception.copy_count());
                sweep.push(group, kind, p.local.0, p.start_0based..p.end_0based_excl);
            }
            for p in &section.star_ploidy {
                let kind = star_ploidy_kind(Some(p.exception.copy_count()));
                sweep.push(group, kind, p.local.0, p.start_0based..p.end_0based_excl);
            }
            sweep.finish();
            sweep
        });
        let band0 = aux_band0.map(|aux| {
            let mut sweep = IntervalSweep::new(words);
            for &(modality, local, start, end) in &aux.band0_intervals {
                if modality == section.modality {
                    let kind = crate::query_overlay::PlaneKind::RefPass;
                    sweep.push(group, kind, local, start..end);
                }
            }
            sweep.finish();
            sweep
        });
        let mut site_of = Vec::new();
        for (site, rank) in section.sites.iter().zip(0_u32..) {
            let idx = usize::try_from(site.allele_idx()).unwrap_or(usize::MAX);
            if idx >= site_of.len() {
                site_of.resize(idx.saturating_add(1), NO_SITE);
            }
            if let Some(slot) = site_of.get_mut(idx) {
                *slot = rank;
            }
        }
        let star_entries = section
            .stars
            .iter()
            .enumerate()
            .map(|(i, s)| (s.pos_0based, i))
            .collect();
        Ok(Self {
            cursor,
            stars: StarForwardCursor::new(words),
            star_entries: Arc::new(star_entries),
            ploidy,
            site_of: Arc::new(site_of),
            band0,
            section: Arc::new(section),
        })
    }

    pub(crate) fn site(&self, allele_idx: u32) -> Option<&SitePlane> {
        let rank = *self.site_of.get(usize::try_from(allele_idx).ok()?)?;
        self.section.sites.get(usize::try_from(rank).ok()?)
    }

    fn add_to(
        &mut self,
        pos: u32,
        win_start: u32,
        min_band: CallabilityBand,
        alleles: &[u32],
        ev: &mut ModEvidence,
    ) -> Result<(), CoreError> {
        self.cursor.seek(pos)?;
        let floor = min_band.max(CallabilityBand::Band1Low);
        self.cursor.fill_words(floor, ev.ref_pass.words_mut());
        for &idx in alleles {
            if let Some(site) = self.site(idx) {
                ev.carriers.or_bitmap(site.sets()[0]);
            }
        }
        if !self.section.spanning_deletions.is_empty()
            && let Ok(offset) = u16::try_from(pos.saturating_sub(win_start))
            && self.stars.seek(&self.section.spanning_deletions, offset)
        {
            copy_words(&mut ev.inferred_het, self.stars.het_words());
            copy_words(&mut ev.inferred_hom, self.stars.hom_words());
            ev.has_inferred = true;
        }
        if ev.has_inferred && floor > CallabilityBand::Band1Low {
            self.cursor
                .fill_words(CallabilityBand::Band1Low, ev.called.words_mut());
        } else {
            ev.called.copy_from(&ev.ref_pass);
        }
        if let Some(entry) = self
            .star_entries
            .get(&pos)
            .and_then(|&i| self.section.stars.get(i))
        {
            ev.star_het.or_bitmap(&entry.star_het);
            ev.star_hom.or_bitmap(&entry.star_hom);
            ev.has_star = true;
        }
        for sweep in [&mut self.ploidy, &mut self.band0].into_iter().flatten() {
            sweep.seek(pos);
            sweep.add_to(ev.modality.as_u8(), false, ev);
        }
        Ok(())
    }
}

fn copy_words(dst: &mut Bits, src: &[u64]) {
    for (d, s) in dst.words_mut().iter_mut().zip(src) {
        *d = *s;
    }
}

/// Scan state of one `(window, stripe)`. Clones share the decoded planes.
#[derive(Clone)]
pub(crate) struct StripeScan<'a> {
    pub(crate) ctx: QueryContext<'a>,
    pub(crate) window: WindowId,
    pub(crate) contig: ContigId,
    pub(crate) stripe: SubjectStripeId,
    pub(crate) words: usize,
    /// Compacted tile, when one contributes.
    pub(crate) view: Option<Arc<TileView>>,
    pub(crate) aux: Option<Arc<TileAuxData>>,
    pub(crate) cold: Vec<Option<ColdSection>>,
    pub(crate) hot: Option<HotOverlay>,
    /// Subjects with uncompacted deltas, answered from facts.
    pub(crate) hot_subjects: Option<Bitmap>,
    /// Subjects still answered by the compacted planes (`None` = all).
    pub(crate) cold_mask: Option<Bits>,
    /// Evidence for the last allele of [`Self::load_dose`].
    pub(crate) evidence: Vec<ModEvidence>,
    pub(crate) expected: ExpectedPloidy,
    /// Genotypes at the position, as the record of that allele has them.
    pub(crate) state: LocusState,
    /// Evidence of the position while that of the allele differs.
    pub(crate) shared: Option<SharedLocus>,
    pub(crate) dose: AlleleDose,
    pub(crate) phase: Option<PhaseScan>,
    /// What [`Self::load_witnesses`] found.
    pub(crate) witnesses: Witnesses,
    pub(crate) pos: u32,
    pub(crate) rejected: Option<RejectedHere>,
    /// The only positions that may be asked for, if they are limited.
    pub(crate) only_at: Option<Vec<u32>>,
}

/// Decodes a section, or takes it from `ready`. The facts of subjects with uncompacted deltas are taken from `whole` ones.
fn load_section(
    ready: &mut Option<Vec<ModalitySection>>,
    view: Option<&TileView>,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    request: &ScanRequest,
    whole: bool,
) -> Result<Option<ModalitySection>, CoreError> {
    if let Some(ready) = ready {
        return Ok(ready.extract_if(.., |s| s.modality == modality).next());
    }
    let Some(view) = view else {
        return Ok(None);
    };
    let positions = request.positions.as_deref();
    match positions.filter(|positions| !whole && is_few(positions, view)) {
        Some(at) => view.decode_section_at(stripe, modality, at, request.phase),
        None if request.phase => view.decode_section_with_phase(stripe, modality),
        None => view.decode_section(stripe, modality),
    }
}

/// Modalities of `request` in precedence order with their subjects to evaluate, if there are any.
fn active_subjects(
    ctx: QueryContext<'_>,
    vector: &StripeMvccVector,
    stripe: SubjectStripeId,
    request: &ScanRequest,
) -> Vec<(ModalitySlot, Bitmap)> {
    let modalities = request.order.0.into_iter();
    modalities
        .filter(|m| request.only.is_none_or(|o| o == *m))
        .map(|m| {
            let mut active = vector.effective_active(m);
            ctx.scanned.restrict(stripe, &mut active);
            (m, active)
        })
        .filter(|(_, active)| !active.is_empty())
        .collect()
}

/// All subjects except `excluded`.
fn mask_without(excluded: &Bitmap, words: usize) -> Bits {
    let mut mask = Bits::new(words);
    mask.words_mut().fill(u64::MAX);
    mask.andnot_bitmap(excluded);
    mask
}

impl<'a> StripeScan<'a> {
    /// Loads everything `request` needs from `(window, stripe)`; `None` for an unknown stripe.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub(crate) fn load(
        ctx: QueryContext<'a>,
        window: WindowId,
        stripe: SubjectStripeId,
        request: &ScanRequest,
    ) -> Result<Option<Self>, CoreError> {
        Self::load_with(ctx, window, stripe, request, None)
    }

    /// As [`Self::load`]. `ready` are the sections of a tile that is not in the store yet.
    pub(crate) fn load_with(
        ctx: QueryContext<'a>,
        window: WindowId,
        stripe: SubjectStripeId,
        request: &ScanRequest,
        mut ready: Option<Vec<ModalitySection>>,
    ) -> Result<Option<Self>, CoreError> {
        let vector = ctx.vectors.get(&stripe);
        let Some(vector) = vector.filter(|_| ctx.scanned.has_stripe(stripe)) else {
            return Ok(None);
        };
        // This may scan the window itself, so it comes before anything large is decoded.
        let rejected = RejectedHere::of(ctx, window)?;
        let modalities = active_subjects(ctx, vector, stripe, request);
        let words = modalities.iter().map(|(_, active)| words_for(active));
        let words = words.max().unwrap_or(0);
        let min_band = ctx.policy.min_ref_band;
        let mut hot_subjects = wal_subjects(window, ctx.wal.entries(window, stripe));
        ctx.scanned.restrict(stripe, &mut hot_subjects);
        let tile = ctx.partitions.tile_stripe_ref(window, stripe);
        let tile = tile
            .and_then(|sref| ctx.scanned.tile_of(sref))
            .map(|sref| load_tile(ctx, &sref, !hot_subjects.is_empty()))
            .transpose()?;
        let (view, aux) = tile.unzip();
        let whole = !hot_subjects.is_empty();
        let sections = modalities
            .iter()
            .map(|(m, _)| load_section(&mut ready, view.as_ref(), stripe, *m, request, whole))
            .collect::<Result<Vec<_>, _>>()?;
        let aux = aux.flatten();
        let mut hot = None;
        let mut hot_facts = Vec::new();
        let mut cold_mask = None;
        if !hot_subjects.is_empty() {
            let base = match &view {
                Some(v) => extract_subject_facts(
                    stripe,
                    v,
                    aux.as_deref(),
                    sections.iter().flatten(),
                    Some(&hot_subjects),
                    request.phase,
                )?,
                None => Vec::new(),
            };
            let mut facts =
                fold_facts(base, window, ctx.wal.entries(window, stripe), request.phase);
            facts.retain(|f| {
                let is_scanned = matches!(f, Fact::Cover(_))
                    || hot_subjects.contains(u32::from(f.subject().local_id().0));
                is_scanned && is_fact_live(f, Some(vector))
            });
            hot = Some(HotOverlay::new(
                &facts,
                words,
                request.contig,
                &request.range,
                min_band,
            ));
            cold_mask = Some(mask_without(&hot_subjects, words));
            hot_facts = facts;
        }
        let hot_modalities = hot.as_ref().map_or(0, |h| h.modalities);
        let with_band0 = min_band == CallabilityBand::Band0Uncallable;
        let band0_aux = aux.as_deref().filter(|_| with_band0);
        let (mut cold, mut evidence) = (Vec::new(), Vec::new());
        for ((modality, active), section) in modalities.into_iter().zip(sections) {
            if section.is_none() && hot_modalities & modality.bit() == 0 {
                continue;
            }
            cold.push(
                section
                    .map(|s| ColdSection::new(s, words, band0_aux))
                    .transpose()?,
            );
            let active = Bits::from_bitmap(words, &active);
            evidence.push(ModEvidence::new(modality, active, words));
        }
        let phase = request.phase.then(|| {
            let sections = evidence.iter().zip(&cold);
            let sections = sections.map(|(e, c)| (e.modality, c.as_ref().map(|c| &*c.section)));
            let hot = (!hot_subjects.is_empty()).then_some((&hot_subjects, hot_facts.as_slice()));
            PhaseScan::new(sections, window, hot, words)
        });
        Ok(Some(Self {
            ctx,
            window,
            contig: request.contig,
            stripe,
            words,
            view: view.map(Arc::new),
            aux,
            state: LocusState::new(evidence.len(), words),
            cold,
            hot,
            hot_subjects: (!hot_subjects.is_empty()).then_some(hot_subjects),
            cold_mask,
            evidence,
            expected: ExpectedPloidy::new(ctx, request.contig, stripe, words)?,
            dose: AlleleDose::new(words),
            phase: phase.transpose()?,
            shared: None,
            witnesses: Witnesses::new(),
            pos: 0,
            rejected,
            only_at: request.positions.clone(),
        }))
    }

    /// Loads the exact per-call qualities the tile keeps beside its planes, if it has any.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub(crate) fn load_exact_quality(&mut self) -> Result<(), CoreError> {
        let tile_ref = self
            .ctx
            .partitions
            .tile_stripe_ref(self.window, self.stripe);
        if self.aux.is_none()
            && let Some(sref) = tile_ref
            && sref.may_have_aux()
        {
            self.aux = self.ctx.tile_cache.get_or_load_tile(sref)?.aux;
        }
        Ok(())
    }

    /// Distinct uncompacted `(position, allele)` pairs in the requested range, ascending.
    pub(crate) fn hot_alleles(&self) -> &[(u32, AlleleUid)] {
        self.hot.as_ref().map_or(&[], HotOverlay::alleles)
    }

    /// Compacted germline sections in precedence order.
    pub(crate) fn sections(&self) -> impl Iterator<Item = &ModalitySection> {
        self.cold.iter().flatten().map(|c| &*c.section)
    }

    /// Resolves the genotypes at `pos`. `tile_alleles` are the tile indices anchored there.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos` lies outside the window.
    pub(crate) fn seek(&mut self, pos: u32, tile_alleles: &[u32]) -> Result<(), CoreError> {
        let only_at = self.only_at.as_ref();
        if only_at.is_some_and(|all| all.binary_search(&pos).is_err()) {
            return Err(CoreError::Codec(format!("position {pos} was not loaded")));
        }
        self.pos = pos;
        self.shared = None;
        let win_start = u32::try_from(self.window.start_pos_0based()).unwrap_or(0);
        let min_band = self.ctx.policy.min_ref_band;
        for (ev, cold) in self.evidence.iter_mut().zip(&mut self.cold) {
            ev.reset();
            ev.in_scope = self.ctx.locus_in_scope(ev.modality, self.contig, pos);
            if !ev.in_scope {
                continue;
            }
            if let Some(cold) = cold {
                cold.add_to(pos, win_start, min_band, tile_alleles, ev)?;
                if let Some(mask) = &self.cold_mask {
                    ev.retain(mask);
                }
            }
            if let Some(hot) = &mut self.hot {
                hot.add_to(pos, ev.modality, ev);
            }
        }
        let par = self.ctx.in_par(self.contig, pos);
        self.state.evaluate(&self.evidence, &self.expected, par);
        self.reject_calls(None, par);
        if let Some(phase) = &mut self.phase {
            let mask = self.cold_mask.as_ref();
            let cold = self.cold.iter().enumerate().flat_map(|(entry, cold)| {
                let cold = cold.as_ref();
                let cold = cold.filter(|c| c.section.phase != SectionPhase::Unknown);
                let sites = cold
                    .into_iter()
                    .flat_map(|c| tile_alleles.iter().filter_map(|&idx| c.site(idx)));
                sites.map(move |site| CarrierPhase::Cold {
                    entry,
                    carriers: site.phased(),
                    mask,
                })
            });
            let hot = self.hot.as_ref().map_or(&[][..], |h| h.calls_at(pos));
            let phased = cold.chain(hot_carriers(hot, &self.evidence, |c| c.phased));
            let cold = self.cold.iter().enumerate().flat_map(|(entry, cold)| {
                let planes = cold.iter().filter_map(|c| match &c.section.phase {
                    SectionPhase::Loaded(plane) => Some(plane),
                    _ => None,
                });
                let sets = planes.flat_map(|p| tile_alleles.iter().filter_map(|i| p.first.get(i)));
                sets.map(move |carriers| CarrierPhase::Cold {
                    entry,
                    carriers,
                    mask,
                })
            });
            let first = cold.chain(hot_carriers(hot, &self.evidence, |c| c.written_first));
            phase.seek(pos, &self.evidence, &self.state, phased, first);
        }
        Ok(())
    }

    /// Finds out who writes the allele of the last [`Self::load_dose`] first.
    pub(crate) fn load_order(&mut self, tile_idx: Option<u32>, uid: &AlleleUid) {
        let Some(phase) = &mut self.phase else {
            return;
        };
        let mask = self.cold_mask.as_ref();
        let phased = self.cold.iter().enumerate().filter_map(|(entry, cold)| {
            let cold = cold.as_ref()?;
            let known = cold.section.phase != SectionPhase::Unknown;
            let site = tile_idx.filter(|_| known).and_then(|idx| cold.site(idx))?;
            Some(CarrierPhase::Cold {
                entry,
                carriers: site.phased(),
                mask,
            })
        });
        let cold = self.cold.iter().enumerate().filter_map(|(entry, cold)| {
            let SectionPhase::Loaded(plane) = &cold.as_ref()?.section.phase else {
                return None;
            };
            Some(CarrierPhase::Cold {
                entry,
                carriers: plane.first.get(&tile_idx?)?,
                mask,
            })
        });
        let hot = self.hot.as_ref();
        let hot = hot.map_or(&[][..], |h| h.calls_of(self.pos, uid));
        let hot_phased = hot_carriers(hot, &self.evidence, |c| c.phased);
        let hot_first = hot_carriers(hot, &self.evidence, |c| c.written_first);
        phase.set_allele(&self.state, phased.chain(hot_phased), cold.chain(hot_first));
    }

    /// Computes [`Self::dose`] and [`Self::state`] for one allele at the position of the last
    /// [`Self::seek`].
    pub(crate) fn load_dose(&mut self, tile_idx: Option<u32>, uid: &AlleleUid) {
        self.select(tile_idx, uid);
        self.dose.reset();
        if let Some(idx) = tile_idx {
            for (entry, cold) in self.cold.iter().enumerate() {
                if let Some(site) = cold.as_ref().and_then(|c| c.site(idx)) {
                    let [carriers, hom_alt] = site.sets();
                    self.dose.add_carriers(
                        &self.state,
                        entry,
                        self.cold_mask.as_ref(),
                        carriers,
                        hom_alt,
                        site.pass_if_partial(),
                    );
                }
            }
        }
        if let Some(hot) = &self.hot {
            add_hot_calls(
                hot.calls_of(self.pos, uid),
                &self.evidence,
                &self.state,
                &mut self.dose,
            );
        }
        self.fit_stars();
    }

    /// Evidence for the last selected allele, for listing and concordance.
    pub(crate) fn stripe_locus(&self, allele: Option<AlleleUid>) -> StripeLocus<'_> {
        let target = allele.and_then(|uid| self.view.as_ref()?.allele_index(&uid));
        StripeLocus {
            stripe: self.stripe,
            words: self.words,
            par: self.ctx.in_par(self.contig, self.pos),
            allele,
            expected: &self.expected,
            evidence: &self.evidence,
            planes: self
                .cold
                .iter()
                .map(|c| c.as_ref()?.site(target?).map(EntryPlanes::from))
                .collect(),
            cold_mask: self.cold_mask.as_ref(),
            hot_calls: match (&self.hot, &allele) {
                (Some(hot), Some(uid)) => hot.calls_of(self.pos, uid),
                _ => &[],
            },
            aux: self.aux.as_deref(),
        }
    }

    /// Adds the live somatic hits of `uid`.
    ///
    /// # Errors
    /// Returns `.wtl` decoding errors.
    pub(crate) fn somatic_hits(
        &self,
        uid: &AlleleUid,
        out: &mut Vec<SomaticHit>,
    ) -> Result<(), CoreError> {
        if let (Some(view), Some(vector)) = (&self.view, self.ctx.vectors.get(&self.stripe)) {
            let mut cold = Vec::new();
            collect_cold_somatic(
                self.stripe,
                *uid,
                view,
                self.aux.as_deref(),
                vector,
                &mut cold,
            )?;
            cold.retain(|hit| {
                self.hot_subjects
                    .as_ref()
                    .is_none_or(|h| !h.contains(u32::from(hit.subject.local_id().0)))
            });
            out.append(&mut cold);
        }
        if let Some(hot) = &self.hot {
            let hits = hot.somatic.iter().filter(|c| c.allele_uid == *uid);
            out.extend(hits.map(|c| SomaticHit {
                subject: c.subject,
                modality: c.modality,
                vaf: c.somatic_vaf,
            }));
        }
        Ok(())
    }
}

fn load_tile(
    ctx: QueryContext<'_>,
    sref: &StripeStateRef,
    has_wal: bool,
) -> Result<(TileView, Option<Arc<TileAuxData>>), CoreError> {
    let band0 = ctx.policy.min_ref_band == CallabilityBand::Band0Uncallable;
    if sref.may_have_aux() && (band0 || has_wal) {
        let cached = ctx.tile_cache.get_or_load_tile(sref)?;
        Ok((cached.view, cached.aux))
    } else {
        Ok((ctx.tile_cache.get_or_load_view(sref)?, None))
    }
}

/// Live facts of `(window, stripe)` after folding the `MemWAL` onto the compacted tile.
///
/// # Errors
/// Returns `.wtl` storage or decoding errors.
pub(crate) fn load_live_facts(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
) -> Result<Vec<Fact>, CoreError> {
    let base = match ctx.partitions.tile_stripe_ref(window, stripe) {
        Some(sref) => {
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            crate::tile_codec::extract_facts_from_tile_view(
                stripe,
                &cached.view,
                cached.aux.as_deref(),
            )?
            .into_keys()
            .collect()
        }
        None => Vec::new(),
    };
    let mut facts = fold_facts(base, window, ctx.wal.entries(window, stripe), true);
    facts.retain(|f| is_fact_live(f, ctx.vectors.get(&stripe)));
    Ok(facts)
}
