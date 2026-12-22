//! Fast single-process streaming region summary (`AC`/`AN`/`star_ac`/carriers) over `.wtl`
//! Super-Tiles and direct `.wtl`-header allele discovery (`alleles_at_pos`).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

use bytes::Bytes;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CallabilityBand, ContigId, ContigPloidyKind, CoreError, LocalSubjectId,
    PrecedenceOrder, SubjectStripeId, SuperTileId, VariantClass, WindowId,
};
use warptile_stripe::{KaryotypeMasks, ModalitySection, PloidyMasks, StripeBitset, SuperTileView};

use crate::engine::WarptileEngine;
use crate::facts::{Fact, allele_linear_locus, covers, fold_counts, live_facts};
use crate::manifest::StripeStateRef;
use crate::query::{Locus, LocusResolution, QueryContext, ResolvedSubject};
use crate::query_cascade::{
    CascadeScratch, RegionStripeScratch, accumulate_site_counts, resolve_effective_ploidy,
};
use crate::tile_codec::{TileAuxData, extract_facts_from_tile_view};

/// Per-allele summary row produced by [`WarptileEngine::query_region_summary`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct RegionSiteSummary {
    /// Zero-based genomic anchor position of the allele.
    pub pos_0based: u32,
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Germline allele count.
    pub ac: u64,
    /// Germline allele count restricted to `FILTER == PASS` calls.
    pub ac_pass: u64,
    /// Non-star allele number (`an_total_with_star - star_ac`).
    pub an_non_star: u64,
    /// Spanning-deletion (`*`) allele count.
    pub star_ac: u64,
    /// Total callable allele number including spanning deletions (`*`).
    pub an_total_with_star: u64,
    /// Distinct callable subjects with effective ploidy `> 0`.
    pub callable_subjects: u64,
    /// Subjects with clamped allele dosage `> 0`.
    pub carrier_subjects: u64,
    /// Subjects with homozygous alternate calls (`dosage >= 2`).
    pub hom_alt_subjects: u64,
}

impl RegionSiteSummary {
    const fn empty(pos_0based: u32, allele_uid: AlleleUid) -> Self {
        Self {
            pos_0based,
            allele_uid,
            ac: 0,
            ac_pass: 0,
            an_non_star: 0,
            star_ac: 0,
            an_total_with_star: 0,
            callable_subjects: 0,
            carrier_subjects: 0,
            hom_alt_subjects: 0,
        }
    }

    fn add_resolved(&mut self, r: &ResolvedSubject) {
        self.an_non_star = self
            .an_non_star
            .saturating_add(u64::from(r.ploidy.saturating_sub(r.star)));
        self.star_ac = self.star_ac.saturating_add(u64::from(r.star));
        self.an_total_with_star = self.an_total_with_star.saturating_add(u64::from(r.ploidy));
        self.callable_subjects = self.callable_subjects.saturating_add(1);
        if let Some((call, dosage)) = r.call {
            self.ac = self.ac.saturating_add(u64::from(dosage));
            if call.pass {
                self.ac_pass = self.ac_pass.saturating_add(u64::from(dosage));
            }
            if dosage > 0 {
                self.carrier_subjects = self.carrier_subjects.saturating_add(1);
                if call.hom && dosage >= 2 {
                    self.hom_alt_subjects = self.hom_alt_subjects.saturating_add(1);
                }
            }
        }
    }
}

#[derive(Clone, Copy)]
struct WindowScan<'a> {
    ctx: QueryContext<'a>,
    window: WindowId,
    contig: ContigId,
    order: PrecedenceOrder,
}

struct LoadedColdStripe {
    stripe: SubjectStripeId,
    view: SuperTileView<Bytes>,
    aux: Option<Arc<TileAuxData>>,
    pos_indices: HashMap<u32, Vec<u32>>,
    uid_to_idx: HashMap<AlleleUid, u32>,
}

struct DecodedModSection {
    section: ModalitySection,
    active_mask: Box<StripeBitset>,
    site_map: HashMap<u32, usize>,
}

impl WarptileEngine {
    /// Returns all canonical linear [`AlleleUid`]s anchored at `(contig, pos_0based)` by reading
    /// directly from the `.wtl` Super-Tile `SoA` header directory and any uncommitted `MemWAL`
    /// shards (zero sidecar `alleles.json` or `.wtl.col` required).
    ///
    /// # Errors
    /// Returns `.wtl` object-store or decoding errors.
    pub fn alleles_at_pos(
        &self,
        contig: ContigId,
        pos_0based: u32,
    ) -> Result<Vec<AlleleUid>, CoreError> {
        let ctx = self.query_context();
        let (window, _) = WindowId::from_linear_pos(contig, pos_0based);
        let mut out: BTreeSet<AlleleUid> = BTreeSet::new();
        for stripe in ctx.stripes_in_window(window) {
            let has_wal = ctx.wal.has_entries(window, stripe);
            let tile_ref = ctx.partitions.tile_stripe_ref(window, stripe);
            if !has_wal && let Some(sref) = tile_ref {
                let view = ctx.tile_cache.get_or_load_view(sref)?;
                for (_, ta) in view.alleles_at_pos(pos_0based)? {
                    if allele_linear_locus(&ta.uid)
                        .is_some_and(|(c, p, _)| c == contig && p == pos_0based)
                    {
                        out.insert(ta.uid);
                    }
                }
            } else {
                for fact in load_hot_stripe_facts(ctx, window, stripe, tile_ref)? {
                    if let Some(u) = fact_allele_uid(&fact)
                        && allele_linear_locus(&u)
                            .is_some_and(|(c, p, _)| c == contig && p == pos_0based)
                    {
                        out.insert(u);
                    }
                }
            }
        }
        Ok(out.into_iter().collect())
    }

    /// Streams exact per-allele `AC`/`AN`/`star_ac`/carrier summaries across
    /// `[start_0based, end_0based_excl)` on `contig` using default precedence for `class`.
    ///
    /// Each touched `.wtl` window is decoded ONCE and multiple windows are evaluated in parallel
    /// via `rayon`, matching [`WarptileEngine::query_locus_an`] 100% identically.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn query_region_summary(
        &self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        class: VariantClass,
    ) -> Result<Vec<RegionSiteSummary>, CoreError> {
        if start_0based >= end_0based_excl {
            return Ok(Vec::new());
        }
        let first_win = WindowId::from_linear_pos(contig, start_0based).0.window_idx;
        let last_win = WindowId::from_linear_pos(contig, end_0based_excl - 1)
            .0
            .window_idx;
        let lo = SuperTileId {
            window: WindowId {
                contig,
                window_idx: first_win,
            },
            stripe_group: 0,
        };
        let hi = SuperTileId {
            window: WindowId {
                contig,
                window_idx: last_win,
            },
            stripe_group: u32::MAX,
        };
        let mut window_set: BTreeSet<WindowId> = self
            .partitions
            .super_tiles
            .range(lo..=hi)
            .map(|(id, _)| id.window)
            .collect();
        let ctx = self.query_context();
        for stripe in self.wal.active_stripes() {
            for w in ctx.wal.windows_of_stripe(stripe) {
                if w.contig == contig && w.window_idx >= first_win && w.window_idx <= last_win {
                    window_set.insert(w);
                }
            }
        }
        if window_set.is_empty() {
            return Ok(Vec::new());
        }
        let touched: Vec<WindowId> = window_set.into_iter().collect();
        let order = PrecedenceOrder::default_for_class(class);
        let run_one = |window: WindowId| {
            let scan = WindowScan {
                ctx,
                window,
                contig,
                order,
            };
            summarize_window(scan, start_0based, end_0based_excl)
        };
        let per_window: Result<Vec<Vec<RegionSiteSummary>>, CoreError> = if touched.len() > 1 {
            touched.par_iter().copied().map(run_one).collect()
        } else {
            touched.iter().copied().map(run_one).collect()
        };
        Ok(per_window?.into_iter().flatten().collect())
    }
}

fn fact_allele_uid(fact: &Fact) -> Option<AlleleUid> {
    match fact {
        Fact::Call(c) => Some(c.allele_uid),
        Fact::Witness(w) => Some(w.allele_uid),
        Fact::Band(_) | Fact::Star(_) | Fact::Ploidy(_) => None,
    }
}

fn load_hot_stripe_facts(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
    tile_ref: Option<&StripeStateRef>,
) -> Result<Vec<Fact>, CoreError> {
    let base_counts = if let Some(sref) = tile_ref {
        let cached = ctx.tile_cache.get_or_load_tile(sref)?;
        Some(extract_facts_from_tile_view(
            stripe,
            &cached.view,
            cached.aux.as_deref(),
        )?)
    } else {
        None
    };
    let counts = fold_counts(
        base_counts.as_ref(),
        window,
        ctx.wal.entries(window, stripe),
    );
    Ok(live_facts(&counts, ctx.vectors.get(&stripe)))
}

fn summarize_window(
    scan: WindowScan<'_>,
    start_0based: u32,
    end_0based_excl: u32,
) -> Result<Vec<RegionSiteSummary>, CoreError> {
    let win_start = u32::try_from(scan.window.start_pos_0based()).unwrap_or(0);
    let win_end =
        u32::try_from(scan.window.end_pos_0based().min(u64::from(u32::MAX))).unwrap_or(u32::MAX);
    let (q_start, q_end) = (start_0based.max(win_start), end_0based_excl.min(win_end));
    if q_start >= q_end {
        return Ok(Vec::new());
    }
    let is_band0 = scan.ctx.manifest.policy.min_ref_band == CallabilityBand::Band0Uncallable;
    let mut window_alleles: BTreeMap<u32, BTreeSet<AlleleUid>> = BTreeMap::new();
    let mut cold_stripes = Vec::new();
    let mut hot_stripes = Vec::new();

    for stripe in scan.ctx.stripes_in_window(scan.window) {
        let has_wal = scan.ctx.wal.has_entries(scan.window, stripe);
        let tile_ref = scan.ctx.partitions.tile_stripe_ref(scan.window, stripe);
        if !has_wal && let Some(sref) = tile_ref {
            let (view, aux) = if is_band0 && sref.aux_column_key.is_some() {
                let cached = scan.ctx.tile_cache.get_or_load_tile(sref)?;
                (cached.view, cached.aux)
            } else {
                (scan.ctx.tile_cache.get_or_load_view(sref)?, None)
            };
            let alleles = view.alleles_in_range(q_start, q_end)?;
            let mut pos_indices: HashMap<u32, Vec<u32>> = HashMap::new();
            let mut uid_to_idx: HashMap<AlleleUid, u32> = HashMap::with_capacity(alleles.len());
            for (idx, ta) in alleles {
                pos_indices.entry(ta.pos_0based).or_default().push(idx);
                uid_to_idx.insert(ta.uid, idx);
                if allele_linear_locus(&ta.uid)
                    .is_some_and(|(c, p, _)| c == scan.contig && p >= q_start && p < q_end)
                {
                    window_alleles
                        .entry(ta.pos_0based)
                        .or_default()
                        .insert(ta.uid);
                }
            }
            cold_stripes.push(LoadedColdStripe {
                stripe,
                view,
                aux,
                pos_indices,
                uid_to_idx,
            });
        } else {
            let facts = load_hot_stripe_facts(scan.ctx, scan.window, stripe, tile_ref)?;
            for fact in &facts {
                if let Some(u) = fact_allele_uid(fact)
                    && let Some((c, p, _)) = allele_linear_locus(&u)
                    && c == scan.contig
                    && p >= q_start
                    && p < q_end
                {
                    window_alleles.entry(p).or_default().insert(u);
                }
            }
            hot_stripes.push((stripe, facts));
        }
    }
    if window_alleles.is_empty() {
        return Ok(Vec::new());
    }
    let mut totals: BTreeMap<(u32, AlleleUid), RegionSiteSummary> = window_alleles
        .iter()
        .flat_map(|(&pos, uids)| {
            uids.iter()
                .map(move |&uid| ((pos, uid), RegionSiteSummary::empty(pos, uid)))
        })
        .collect();

    let mut scratch = RegionStripeScratch::default();
    for cold in &cold_stripes {
        accumulate_cold_stripe(scan, cold, &window_alleles, &mut scratch, &mut totals)?;
    }
    if !hot_stripes.is_empty() {
        let mut wal_scratch: Option<CascadeScratch> = None;
        for (stripe, facts) in &hot_stripes {
            accumulate_hot_stripe(
                scan,
                *stripe,
                facts,
                &window_alleles,
                &mut wal_scratch,
                &mut totals,
            )?;
        }
    }
    Ok(totals.into_values().collect())
}

fn decode_cold_sections(
    ctx: QueryContext<'_>,
    cold: &LoadedColdStripe,
) -> Result<Option<[Option<DecodedModSection>; 8]>, CoreError> {
    let Some(vector) = ctx.vectors.get(&cold.stripe) else {
        return Ok(None);
    };
    let mut by_slot: [Option<DecodedModSection>; 8] = std::array::from_fn(|_| None);
    let mut any = false;
    for dir_entry in cold.view.section_directory()? {
        if dir_entry.stripe != cold.stripe {
            continue;
        }
        let modality = dir_entry.modality;
        let active_bmp = vector.effective_active(modality);
        if active_bmp.is_empty() {
            continue;
        }
        let Some(section) = cold.view.decode_section(cold.stripe, modality)? else {
            continue;
        };
        let mut active_mask = Box::new(StripeBitset::new());
        active_mask.fill_from_roaring(&active_bmp)?;
        let site_map = section
            .sites
            .iter()
            .enumerate()
            .map(|(i, sp)| (sp.allele_idx(), i))
            .collect();
        if let Some(slot) = by_slot.get_mut(usize::from(modality.as_u8())) {
            *slot = Some(DecodedModSection {
                section,
                active_mask,
                site_map,
            });
            any = true;
        }
    }
    Ok(any.then_some(by_slot))
}

#[expect(
    clippy::too_many_lines,
    reason = "single-pass cold .wtl stripe accumulation across all window loci"
)]
fn accumulate_cold_stripe(
    scan: WindowScan<'_>,
    cold: &LoadedColdStripe,
    window_alleles: &BTreeMap<u32, BTreeSet<AlleleUid>>,
    sc: &mut RegionStripeScratch,
    totals: &mut BTreeMap<(u32, AlleleUid), RegionSiteSummary>,
) -> Result<(), CoreError> {
    let Some(sections_by_slot) = decode_cold_sections(scan.ctx, cold)? else {
        return Ok(());
    };
    let contig_kind = scan.ctx.manifest.contig_kind(scan.contig);
    let karyotypes = match contig_kind {
        ContigPloidyKind::Autosome | ContigPloidyKind::Mitochondrial => KaryotypeMasks::default(),
        ContigPloidyKind::ChrX | ContigPloidyKind::ChrY => scan
            .ctx
            .partitions
            .stripe_karyotypes(cold.stripe)
            .map_or_else(KaryotypeMasks::default, |m| {
                KaryotypeMasks::from_karyotypes(m.iter().map(|(&l, &k)| (l, k)))
            }),
    };
    let const_ploidy = match contig_kind {
        ContigPloidyKind::Autosome => Some(Box::new(PloidyMasks::uniform_diploid())),
        ContigPloidyKind::Mitochondrial => Some(Box::new(PloidyMasks::uniform_haploid())),
        ContigPloidyKind::ChrX | ContigPloidyKind::ChrY => None,
    };
    let min_band = scan.ctx.manifest.policy.min_ref_band;
    let bsi_min_band = if min_band == CallabilityBand::Band0Uncallable {
        CallabilityBand::Band1Low
    } else {
        min_band
    };
    let win_start = scan.window.start_pos_0based();
    let aux = cold.aux.as_deref();

    for (&pos, uids) in window_alleles {
        let dyn_ploidy = const_ploidy.is_none().then(|| {
            Box::new(karyotypes.expected_ploidy_masks(contig_kind, pos, &scan.ctx.manifest.par))
        });
        let Some(exp_ploidy) = const_ploidy.as_deref().or(dyn_ploidy.as_deref()) else {
            continue;
        };
        let offset_u16 = u16::try_from(u64::from(pos).saturating_sub(win_start)).unwrap_or(0);
        let tile_pos_indices = cold.pos_indices.get(&pos).map_or(&[][..], Vec::as_slice);
        sc.total_claimed.clear_all();

        for modality in scan.order.0 {
            let Some(Some(dec)) = sections_by_slot.get(usize::from(modality.as_u8())) else {
                continue;
            };
            if !scan
                .ctx
                .manifest
                .assay_scope(modality)
                .contains_locus(scan.contig, pos)
                || !scan.ctx.manifest.site_passes(scan.window, modality, pos)
            {
                continue;
            }
            dec.section
                .callability
                .fill_ref_pass_mask(pos, bsi_min_band, &mut sc.ref_pass)?;
            if min_band == CallabilityBand::Band0Uncallable
                && let Some(a) = aux
            {
                for &(m, local_raw, s, e) in &a.band0_intervals {
                    if m == modality && covers(s, e, pos) {
                        sc.ref_pass.set(LocalSubjectId(local_raw));
                    }
                }
            }
            for &a_idx in tile_pos_indices {
                if let Some(&s_pos) = dec.site_map.get(&a_idx)
                    && let Some(sp) = dec.section.sites.get(s_pos)
                {
                    sc.ref_pass.or_from_roaring(sp.carriers())?;
                }
            }
            fill_stars_at(&dec.section, offset_u16, pos, sc)?;
            (*sc.star_any).clone_from(&sc.star_het);
            sc.star_any.or_inplace(&sc.star_hom);

            (*sc.claimed).clone_from(&sc.ref_pass);
            sc.claimed.or_inplace(&sc.star_any);
            sc.claimed.and_inplace(&dec.active_mask);
            sc.claimed.andnot_inplace(&sc.total_claimed);
            if sc.claimed.is_empty() {
                continue;
            }
            sc.total_claimed.or_inplace(&sc.claimed);

            let use_exc = resolve_effective_ploidy(exp_ploidy, &dec.section, pos, sc);
            (*sc.c_hap).clone_from(&sc.claimed);
            (*sc.c_dip).clone_from(&sc.claimed);
            if use_exc {
                sc.c_hap.and_inplace(&sc.eff_hap);
                sc.c_dip.and_inplace(&sc.eff_dip);
            } else {
                sc.c_hap.and_inplace(&exp_ploidy.haploid);
                sc.c_dip.and_inplace(&exp_ploidy.diploid);
            }
            (*sc.resolved_nz).clone_from(&sc.c_hap);
            sc.resolved_nz.or_inplace(&sc.c_dip);

            let (n_hap, n_dip) = (sc.c_hap.popcnt(), sc.c_dip.popcnt());
            let mod_callable = n_hap.saturating_add(n_dip);
            if mod_callable == 0 {
                continue;
            }
            let mod_an_total = n_hap.saturating_add(n_dip.saturating_mul(2));
            let mod_star = sc
                .resolved_nz
                .and_popcnt(&sc.star_any)
                .saturating_add(sc.c_dip.and_popcnt(&sc.star_hom));
            let mod_an_non_star = mod_an_total.saturating_sub(mod_star);

            for &uid in uids {
                let Some(row) = totals.get_mut(&(pos, uid)) else {
                    continue;
                };
                row.callable_subjects = row.callable_subjects.saturating_add(mod_callable);
                row.an_total_with_star = row.an_total_with_star.saturating_add(mod_an_total);
                row.star_ac = row.star_ac.saturating_add(mod_star);
                row.an_non_star = row.an_non_star.saturating_add(mod_an_non_star);
                if let Some(&a_idx) = cold.uid_to_idx.get(&uid)
                    && let Some(&s_pos) = dec.site_map.get(&a_idx)
                    && let Some(site) = dec.section.sites.get(s_pos)
                {
                    accumulate_site_counts(site, exp_ploidy, use_exc, sc, row)?;
                }
            }
        }
    }
    Ok(())
}

fn accumulate_hot_stripe(
    scan: WindowScan<'_>,
    stripe: SubjectStripeId,
    facts: &[Fact],
    window_alleles: &BTreeMap<u32, BTreeSet<AlleleUid>>,
    wal_scratch: &mut Option<CascadeScratch>,
    totals: &mut BTreeMap<(u32, AlleleUid), RegionSiteSummary>,
) -> Result<(), CoreError> {
    let mut discordant = BTreeSet::new();
    for (&pos, uids) in window_alleles {
        for &uid in uids {
            let mut res = LocusResolution::default();
            discordant.clear();
            let locus = Locus {
                contig: scan.contig,
                pos,
                window: scan.window,
                allele: Some(uid),
            };
            scan.ctx.resolve_facts_stripe(
                locus,
                scan.order,
                stripe,
                facts,
                wal_scratch,
                &mut res,
                &mut discordant,
            )?;
            if let Some(row) = totals.get_mut(&(pos, uid)) {
                for r in &res.resolved {
                    row.add_resolved(r);
                }
            }
        }
    }
    Ok(())
}

fn fill_stars_at(
    section: &ModalitySection,
    offset_u16: u16,
    pos: u32,
    sc: &mut RegionStripeScratch,
) -> Result<(), CoreError> {
    sc.star_het.clear_all();
    sc.star_hom.clear_all();
    if !section.spanning_deletions.is_empty() {
        let (s_het, s_hom) = section.spanning_deletions.star_at(offset_u16);
        if !s_het.is_empty() {
            sc.star_het.fill_from_roaring(&s_het)?;
        }
        if !s_hom.is_empty() {
            sc.star_hom.fill_from_roaring(&s_hom)?;
        }
    }
    for st in &section.stars {
        if st.pos_0based == pos {
            if !st.star_het.is_empty() {
                sc.star_het.or_from_roaring(&st.star_het)?;
            }
            if !st.star_hom.is_empty() {
                sc.star_hom.or_from_roaring(&st.star_hom)?;
            }
        }
    }
    Ok(())
}
