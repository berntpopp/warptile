//! `WSYL` 64-site biological haplotype syllable Mailman `X · W` fast path for multi-trait
//! polygenic scoring (`analytics_matmul::score_window`).

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{AlleleUid, CoreError, ModalitySlot, WindowId};

use crate::analytics_gwas::wsyl::{CleanWsylStripe, load_clean_wsyl_stripes};
use crate::analytics_matmul::{AlleleWeights, WeightedAllele, WindowScores};
use crate::analytics_sites::SubjectIndex;
use warptile_catalog::query::QueryContext;

fn score_clean_stripe(
    s: &CleanWsylStripe,
    alleles: &[WeightedAllele],
    weights: &AlleleWeights,
    n_traits: usize,
    out: &mut WindowScores,
) -> Result<(), CoreError> {
    let mut dense_weights: BTreeMap<u32, Vec<f64>> = BTreeMap::new();
    for wa in alleles {
        if let Some(idx) = s.tile.allele_index(&wa.uid)
            && let Some(sw) = weights.of(alleles, &wa.uid)
        {
            let mut row = vec![0.0_f64; n_traits];
            for &(t_idx, w) in sw {
                if let Some(slot) = row.get_mut(t_idx) {
                    *slot += w;
                }
            }
            dense_weights.insert(idx, row);
        }
    }
    if dense_weights.is_empty() {
        return Ok(());
    }

    let mut stripe_scores = vec![0.0_f64; s.locals.len().saturating_mul(n_traits)];
    for block in &s.wire.wsyl_blocks {
        let mut site_w: Vec<(u8, &[f64])> = Vec::new();
        for (bit_i, &key) in block.site_keys().iter().enumerate() {
            if let Some(w) = dense_weights.get(&key)
                && let Ok(bit_u8) = u8::try_from(bit_i)
            {
                site_w.push((bit_u8, w.as_slice()));
            }
        }
        if !site_w.is_empty() {
            block.mailman_xw_subset_dynamic(&s.locals, &site_w, n_traits, &mut stripe_scores)?;
        }
    }
    for (row_i, &global_idx) in s.globals.iter().enumerate() {
        let src_off = row_i.saturating_mul(n_traits);
        let dst_off = global_idx.saturating_mul(n_traits);
        if let (Some(src), Some(dst)) = (
            stripe_scores.get(src_off..src_off.saturating_add(n_traits)),
            out.scores
                .get_mut(dst_off..dst_off.saturating_add(n_traits)),
        ) {
            for (d, &v) in dst.iter_mut().zip(src) {
                *d += v;
            }
        }
    }

    let local_to_global: BTreeMap<u16, u32> = s
        .locals
        .iter()
        .copied()
        .zip(
            s.globals
                .iter()
                .map(|&g| u32::try_from(g).unwrap_or(u32::MAX)),
        )
        .collect();
    for rare in &s.wire.rare_entries {
        if let Some(w) = dense_weights.get(&rare.site_key()) {
            let sparse_w: Vec<(usize, f64)> = w.iter().copied().enumerate().collect();
            for (rank, &local) in rare.carriers().iter().enumerate() {
                if let Some(&global_u32) = local_to_global.get(&local) {
                    let dosage = if rare.is_hom_alt(rank) { 2.0 } else { 1.0 };
                    out.add(n_traits, global_u32, dosage, &sparse_w);
                }
            }
        }
    }
    Ok(())
}

/// Executes multi-trait PRS `X · W` over a clean compacted phased `WSYL` window via L1D
/// dictionary-factored Mailman matmul (`O((U * k + 2|S|) * T)`), returning `Ok(None)` if the
/// window requires the general dense evaluator.
pub(crate) fn try_score_window_wsyl(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    alleles: &[WeightedAllele],
    weights: &AlleleWeights,
    n_traits: usize,
    modality: Option<ModalitySlot>,
    window: WindowId,
) -> Result<Option<WindowScores>, CoreError> {
    if index.dosages.is_some() || index.depth.is_some() {
        return Ok(None);
    }
    let Some(stripes) = load_clean_wsyl_stripes(ctx, index, window, 0..u32::MAX, modality)? else {
        return Ok(None);
    };

    let mut matched_uids: BTreeSet<AlleleUid> = BTreeSet::new();
    for s in &stripes {
        for wa in alleles {
            if let Some(idx) = s.tile.allele_index(&wa.uid) {
                if let Some(ta) = s.tile.allele(idx)?
                    && !ctx.manifest.site_passes(window, s.modality, ta.pos_0based)
                {
                    return Ok(None);
                }
                matched_uids.insert(wa.uid);
            }
        }
    }

    let mut out = WindowScores::new(index.subjects.len(), n_traits);
    for uid in &matched_uids {
        if let Some(sw) = weights.of(alleles, uid) {
            for &(trait_idx, _) in sw {
                if let Some(m) = out.matched.get_mut(trait_idx) {
                    *m = m.saturating_add(1);
                }
            }
        }
    }
    if n_traits == 0 || matched_uids.is_empty() {
        return Ok(Some(out));
    }
    for s in &stripes {
        score_clean_stripe(s, alleles, weights, n_traits, &mut out)?;
    }
    Ok(Some(out))
}
