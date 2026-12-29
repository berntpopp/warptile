//! `WSYL` 64-site biological haplotype syllable Mailman `X^T Y` fast path for quantitative OLS
//! GWAS (`gwas_window` / `gwas_xty`), shared clean-WSYL window loader, and `PhasedHaplotypeGraph`
//! window builder (#6 / #22).

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use sha2::{Digest, Sha256};
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigPloidyKind, CoreError, ModalitySlot, WindowId,
};
use warptile_stripe::{
    FLAG_OWN_CALLS, FLAG_STAR_PLOIDY, FLAG_WSYL, TileView, WsylSectionWire,
    open_clean_wsyl_section_wire,
};

use crate::analytics::u64_to_f64;
use crate::analytics_gwas::{GwasPlan, GwasRegion, GwasSite, GwasTraitResult, Model, TraitColumn};
use crate::analytics_model::GeneticModel;
use crate::analytics_sites::SubjectIndex;
use crate::analytics_stats::RegressionSums;
use crate::analytics_svqtl::PhasedHaplotypeGraph;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::query::QueryContext;

/// One validated, clean compacted phased `WSYL` stripe ready for zero-materialization Mailman
/// `X^T Y` / `X · W` / LD execution.
pub(crate) struct CleanWsylStripe {
    pub(crate) modality: ModalitySlot,
    pub(crate) tile: TileView,
    pub(crate) locals: Vec<u16>,
    pub(crate) globals: Vec<usize>,
    pub(crate) wire: WsylSectionWire,
}

/// Validates and loads clean compacted phased `WSYL` sections for every stripe in `index`.
///
/// Returns `Ok(None)` whenever any fallback condition applies (uncompacted WAL entries, non-autosome,
/// Band0 `.aux`, multi-modality ambiguity, partial callability, stars/ploidy/own-calls, site QC
/// failures, united tile parts, or non-WSYL sections), guaranteeing exact parity (`< 1e-12`) with
/// the dense bitplane scan.
pub(crate) fn load_clean_wsyl_stripes(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    range: Range<u32>,
    modality_filter: Option<ModalitySlot>,
) -> Result<Option<Vec<CleanWsylStripe>>, CoreError> {
    if index.by_stripe.is_empty() {
        return Ok(None);
    }
    if ctx.manifest.contig_kind(window.contig) != ContigPloidyKind::Autosome {
        return Ok(None);
    }
    let min_band = ctx.policy.min_ref_band;
    if min_band == CallabilityBand::Band0Uncallable {
        return Ok(None);
    }
    if !ctx.wal.stripes_in_window(window).is_empty() {
        return Ok(None);
    }
    let win_start = u32::try_from(window.start_pos_0based()).unwrap_or(u32::MAX);
    let win_end = u32::try_from(window.end_pos_0based()).unwrap_or(u32::MAX);
    let clamped_start = range.start.max(win_start);
    let clamped_end = range.end.min(win_end);
    if clamped_start >= clamped_end {
        return Ok(None);
    }

    let mut out = Vec::with_capacity(index.by_stripe.len());
    for (&stripe, members) in &index.by_stripe {
        let Some(state_ref) = ctx.partitions.tile_stripe_ref(window, stripe) else {
            return Ok(None);
        };
        let TileView::Stored(view) = ctx.tile_cache.get_or_load_view(state_ref)? else {
            return Ok(None);
        };
        let flags = view.header().flags;
        if flags & FLAG_WSYL == 0 || flags & (FLAG_STAR_PLOIDY | FLAG_OWN_CALLS) != 0 {
            return Ok(None);
        }
        let entries: Vec<_> = view
            .section_directory()?
            .into_iter()
            .filter(|e| e.stripe == stripe)
            .collect();
        let chosen = match modality_filter {
            Some(m) => {
                if !entries.iter().any(|e| e.modality == m) {
                    return Ok(None);
                }
                m
            }
            None => {
                if let [only] = entries.as_slice() {
                    only.modality
                } else {
                    return Ok(None);
                }
            }
        };
        if !matches!(ctx.manifest.assay_scope(chosen), AssayScope::FullGenome) {
            return Ok(None);
        }
        let (locals, globals) = members.local_and_global();
        let required_bm = Bitmap::from_sorted_unique_u16s(&locals);
        let Some(vec_ref) = ctx.vectors.get(&stripe) else {
            return Ok(None);
        };
        if !required_bm.is_subset(&vec_ref.effective_active(chosen)) {
            return Ok(None);
        }
        let Some(wire) = open_clean_wsyl_section_wire(
            &view,
            stripe,
            chosen,
            window,
            clamped_start..clamped_end,
            min_band,
            &locals,
        )?
        else {
            return Ok(None);
        };
        out.push(CleanWsylStripe {
            modality: chosen,
            tile: TileView::Stored(view),
            locals,
            globals,
            wire,
        });
    }
    Ok(Some(out))
}

/// Computes a deterministic 32-byte cohort + tile-generation digest for [`PhasedHaplotypeGraph`]
/// cache validation in `window`.
#[must_use]
pub fn window_graph_digest(
    ctx: QueryContext<'_>,
    window: WindowId,
    index: &SubjectIndex,
) -> [u8; 32] {
    let mut hasher = Sha256::new();
    hasher.update(b"WHPG_DIGEST_V1");
    hasher.update(window.contig.0.to_le_bytes());
    hasher.update(window.window_idx.to_le_bytes());
    for s in &index.subjects {
        hasher.update(s.0.to_le_bytes());
    }
    for &stripe in index.by_stripe.keys() {
        hasher.update(stripe.0.to_le_bytes());
        hasher.update(ctx.partitions.generation(stripe).to_le_bytes());
        hasher.update(ctx.partitions.folded_lsn(stripe).to_le_bytes());
    }
    hasher.finalize().into()
}

/// Builds a disposable, WSYL-backed [`PhasedHaplotypeGraph`] for a single-stripe clean phased
/// window, stamped with its cohort/generation digest for safe on-disk persistence (#6).
///
/// # Errors
/// Returns `.wtl` storage or decoding errors.
pub fn build_window_haplotype_graph(
    engine: &WarptileEngine,
    window: WindowId,
    modality: Option<ModalitySlot>,
) -> Result<Option<PhasedHaplotypeGraph>, CoreError> {
    if engine.call_filter().is_some() {
        return Ok(None);
    }
    let ctx = engine.query_context();
    ctx.ensure_hydrated()?;
    let index = SubjectIndex::live(engine, modality)?;
    let Some(mut stripes) = load_clean_wsyl_stripes(ctx, &index, window, 0..u32::MAX, modality)?
    else {
        return Ok(None);
    };
    if stripes.len() != 1 {
        return Ok(None);
    }
    let Some(only) = stripes.pop() else {
        return Ok(None);
    };
    let digest = window_graph_digest(ctx, window, &index);
    let n_samples = only
        .wire
        .wsyl_blocks
        .first()
        .map_or(index.subjects.len(), |b| {
            usize::try_from(b.universe()).unwrap_or(index.subjects.len())
        });
    let graph = PhasedHaplotypeGraph::build_from_wsyl_blocks(n_samples, only.wire.wsyl_blocks)?
        .with_metadata(digest, Some(window));
    Ok(Some(graph))
}

#[derive(Default)]
struct SiteAcc {
    pos: u32,
    ac: Vec<u64>,
    xx: Vec<u64>,
    xy: Vec<f64>,
}

fn accumulate_rare_gwas(
    s: &CleanWsylStripe,
    traits: &[TraitColumn],
    range: &Range<u32>,
    alleles: Option<&BTreeSet<AlleleUid>>,
    acc_by_uid: &mut BTreeMap<AlleleUid, SiteAcc>,
) -> Result<(), CoreError> {
    let n_traits = traits.len();
    let local_to_global: BTreeMap<u16, usize> = s
        .locals
        .iter()
        .copied()
        .zip(s.globals.iter().copied())
        .collect();
    for rare in &s.wire.rare_entries {
        let Some(ta) = s.tile.allele(rare.site_key())? else {
            continue;
        };
        if !range.contains(&ta.pos_0based) || alleles.is_some_and(|set| !set.contains(&ta.uid)) {
            continue;
        }
        let entry = acc_by_uid.entry(ta.uid).or_insert_with(|| SiteAcc {
            pos: ta.pos_0based,
            ac: vec![0; n_traits],
            xx: vec![0; n_traits],
            xy: vec![0.0; n_traits],
        });
        for (rank, &local) in rare.carriers().iter().enumerate() {
            let Some(&global_idx) = local_to_global.get(&local) else {
                continue;
            };
            let d: u64 = if rare.is_hom_alt(rank) { 2 } else { 1 };
            let d_f = if d == 2 { 2.0 } else { 1.0 };
            let d2 = d.saturating_mul(d);
            for (t_idx, col) in traits.iter().enumerate() {
                let v = col.centred.get(global_idx).copied().unwrap_or(f64::NAN);
                if !v.is_nan() {
                    if let Some(a) = entry.ac.get_mut(t_idx) {
                        *a = a.saturating_add(d);
                    }
                    if let Some(x2) = entry.xx.get_mut(t_idx) {
                        *x2 = x2.saturating_add(d2);
                    }
                    if let Some(xy) = entry.xy.get_mut(t_idx) {
                        *xy += d_f * v;
                    }
                }
            }
        }
    }
    Ok(())
}

fn accumulate_stripe_gwas(
    s: &CleanWsylStripe,
    traits: &[TraitColumn],
    range: &Range<u32>,
    alleles: Option<&BTreeSet<AlleleUid>>,
    acc_by_uid: &mut BTreeMap<AlleleUid, SiteAcc>,
) -> Result<(), CoreError> {
    let n_traits = traits.len();
    let mut y_sub = vec![0.0_f64; s.locals.len().saturating_mul(n_traits)];
    let mut missing_per_trait: Vec<Vec<u16>> = (0..n_traits).map(|_| Vec::new()).collect();
    for (row_i, (&local, &global_idx)) in s.locals.iter().zip(&s.globals).enumerate() {
        let row_off = row_i.saturating_mul(n_traits);
        for (t_idx, col) in traits.iter().enumerate() {
            let v = col.centred.get(global_idx).copied().unwrap_or(f64::NAN);
            if v.is_nan() {
                if let Some(m) = missing_per_trait.get_mut(t_idx) {
                    m.push(local);
                }
            } else if let Some(slot) = y_sub.get_mut(row_off + t_idx) {
                *slot = v;
            }
        }
    }
    let keep_allele = |allele_idx: u32| -> Result<Option<(u32, AlleleUid)>, CoreError> {
        let Some(ta) = s.tile.allele(allele_idx)? else {
            return Ok(None);
        };
        if !range.contains(&ta.pos_0based) || alleles.is_some_and(|set| !set.contains(&ta.uid)) {
            return Ok(None);
        }
        Ok(Some((ta.pos_0based, ta.uid)))
    };

    for block in &s.wire.wsyl_blocks {
        let stats = block.mailman_gwas_subset(&s.locals, &y_sub, n_traits)?;
        for (bit_i, &allele_idx) in block.site_keys().iter().enumerate() {
            let Some((pos, uid)) = keep_allele(allele_idx)? else {
                continue;
            };
            let entry = acc_by_uid.entry(uid).or_insert_with(|| SiteAcc {
                pos,
                ac: vec![0; n_traits],
                xx: vec![0; n_traits],
                xy: vec![0.0; n_traits],
            });
            let base_ac = stats.ac.get(bit_i).copied().unwrap_or(0);
            let base_xx = stats.xx.get(bit_i).copied().unwrap_or(0);
            let xty_off = bit_i.saturating_mul(n_traits);
            let bit_u8 = u8::try_from(bit_i).unwrap_or(0);
            for (t_idx, missing) in missing_per_trait.iter().enumerate() {
                let mut ac_t = base_ac;
                let mut xx_t = base_xx;
                for &m_local in missing {
                    let d = u64::from(block.dosage(bit_u8, m_local));
                    ac_t = ac_t.saturating_sub(d);
                    xx_t = xx_t.saturating_sub(d.saturating_mul(d));
                }
                if let Some(a) = entry.ac.get_mut(t_idx) {
                    *a = a.saturating_add(ac_t);
                }
                if let Some(x2) = entry.xx.get_mut(t_idx) {
                    *x2 = x2.saturating_add(xx_t);
                }
                if let Some(xy) = entry.xy.get_mut(t_idx) {
                    *xy += stats.xty.get(xty_off + t_idx).copied().unwrap_or(0.0);
                }
            }
        }
    }

    accumulate_rare_gwas(s, traits, range, alleles, acc_by_uid)?;
    for &allele_idx in &s.wire.empty_idxs {
        if let Some((pos, uid)) = keep_allele(allele_idx)? {
            acc_by_uid.entry(uid).or_insert_with(|| SiteAcc {
                pos,
                ac: vec![0; n_traits],
                xx: vec![0; n_traits],
                xy: vec![0.0; n_traits],
            });
        }
    }
    Ok(())
}

/// Executes quantitative OLS GWAS (`Model::Simple`) over a clean compacted phased `WSYL` window
/// using L1D dictionary-factored Mailman `X^T Y` (`O((2|S| + popcnt(D)) * T)`).
///
/// Returns `Ok(None)` if the window does not satisfy the clean `WSYL` fast-path preconditions.
pub(crate) fn try_gwas_window_wsyl(
    engine: &WarptileEngine,
    plan: &GwasPlan,
    region: GwasRegion,
    window: WindowId,
    alleles: Option<&BTreeSet<AlleleUid>>,
) -> Result<Option<Vec<GwasSite>>, CoreError> {
    let Model::Simple(traits) = &plan.model else {
        return Ok(None);
    };
    if plan.genetic_model != GeneticModel::Additive
        || plan.index.depth.is_some()
        || plan.index.dosages.is_some()
        || engine.call_filter().is_some()
    {
        return Ok(None);
    }
    let ctx = engine.query_context();
    let range = region.range();
    let Some(stripes) =
        load_clean_wsyl_stripes(ctx, &plan.index, window, range.clone(), plan.modality)?
    else {
        return Ok(None);
    };
    for s in &stripes {
        for (_, ta) in s.tile.alleles_in_range(range.start, range.end)? {
            if !ctx.manifest.site_passes(window, s.modality, ta.pos_0based) {
                return Ok(None);
            }
        }
    }

    let n_traits = traits.len();
    let mut acc_by_uid: BTreeMap<AlleleUid, SiteAcc> = BTreeMap::new();
    for s in &stripes {
        accumulate_stripe_gwas(s, traits, &range, alleles, &mut acc_by_uid)?;
    }

    let mut sites: Vec<GwasSite> = Vec::with_capacity(acc_by_uid.len());
    for (uid, acc) in acc_by_uid {
        let mut trait_results = Vec::with_capacity(n_traits);
        for (t_idx, col) in traits.iter().enumerate() {
            let ac = acc.ac.get(t_idx).copied().unwrap_or(0);
            let xx = acc.xx.get(t_idx).copied().unwrap_or(0);
            let xy = acc.xy.get(t_idx).copied().unwrap_or(0.0);
            trait_results.push(finish_simple_trait(col, ac, xx, xy));
        }
        sites.push(GwasSite {
            contig: window.contig,
            pos_0based: acc.pos,
            allele_uid: uid,
            traits: trait_results,
            case_control: Vec::new(),
        });
    }
    sites.sort_by_key(|s| (s.pos_0based, s.allele_uid));
    Ok(Some(sites))
}

fn finish_simple_trait(col: &TraitColumn, ac: u64, xx: u64, xy: f64) -> GwasTraitResult {
    let sums = RegressionSums {
        n: u64_to_f64(col.n),
        x: u64_to_f64(ac),
        xx: u64_to_f64(xx),
        y: col.y,
        yy: col.yy,
        xy,
    };
    let xty = u64_to_f64(ac).mul_add(col.mean, xy);
    let slope = sums.slope();
    GwasTraitResult {
        n: col.n,
        ac,
        an: col.n.saturating_mul(2),
        xty,
        beta: slope.map(|s| s.beta),
        se: slope.map(|s| s.se),
        t_stat: slope.map(|s| s.t),
        p_value: slope.map(|s| s.p),
        dosage: None,
    }
}
