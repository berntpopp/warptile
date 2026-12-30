//! Multi-part tile merge and explicit `Band0` helpers for [`super::QueryContext`] under
//! `--assume-hom-ref` (`#70` H1 + H2).

use std::collections::BTreeMap;

use warptile_core::{CallabilityBand, CoreError, ModalitySlot, PrecedenceOrder};
use warptile_stripe::SitePosting;

use super::{EntryPlanes, LocusCollector, StripeLocus, TileLocus, slice_evidence};
use crate::deletion_vectors::StripeMvccVector;
use crate::query::{Locus, QueryContext};
use crate::query_bits::{Bits, words_for};
use crate::query_eval::{ExpectedPloidy, ModEvidence, apply_assume_hom_ref_all};
use crate::tile_codec::TileAuxData;

pub(super) fn apply_aux_band0(
    aux: &TileAuxData,
    modality: ModalitySlot,
    pos: u32,
    band0_is_pass: bool,
    assume_hom_ref: bool,
    ev: &mut ModEvidence,
) {
    if !band0_is_pass && !assume_hom_ref {
        return;
    }
    for &(m, local, start, end) in &aux.band0_intervals {
        if m == modality && (start..end).contains(&pos) {
            if band0_is_pass {
                ev.ref_pass.set(local);
            } else {
                ev.explicit_missing.set(local);
                ev.has_explicit_missing = true;
            }
        }
    }
}

fn merge_site_posting(dst: &mut Option<SitePosting>, src: &SitePosting) {
    let Some(cur) = dst.as_mut() else {
        *dst = Some(src.clone());
        return;
    };
    let merged_gq = if !cur.gq_bins.is_empty() || !src.gq_bins.is_empty() {
        let mut by_subj: BTreeMap<u32, u8> = BTreeMap::new();
        for (i, s) in cur.carriers.iter().enumerate() {
            by_subj.insert(s, cur.gq_bins.get(i).copied().unwrap_or(0));
        }
        for (i, s) in src.carriers.iter().enumerate() {
            by_subj.insert(s, src.gq_bins.get(i).copied().unwrap_or(0));
        }
        by_subj.into_values().collect()
    } else {
        Vec::new()
    };
    cur.carriers.or_inplace(&src.carriers);
    cur.hom_alt.or_inplace(&src.hom_alt);
    cur.phased.or_inplace(&src.phased);
    cur.pass.or_inplace(&src.pass);
    cur.gq_bins = merged_gq;
}

fn merge_tile_aux(tiles: &[TileLocus]) -> Option<TileAuxData> {
    let mut merged: Option<TileAuxData> = None;
    for tile in tiles {
        let Some(aux) = tile.aux.as_deref() else {
            continue;
        };
        match &mut merged {
            Some(acc) => acc.unite(aux.clone()),
            None => merged = Some(aux.clone()),
        }
    }
    merged
}

/// Merges multi-part tile slices per modality before applying `--assume-hom-ref` so subjects
/// are never double-counted across disjoint tile parts (`#70` H2).
pub(super) fn collect_tiles_merged(
    ctx: QueryContext<'_>,
    locus: Locus,
    order: PrecedenceOrder,
    vector: &StripeMvccVector,
    tiles: &[TileLocus],
    out: &mut LocusCollector,
) -> Result<(), CoreError> {
    let stripe = vector.stripe;
    let band0 = ctx.policy.min_ref_band == CallabilityBand::Band0Uncallable;
    let mut modalities = Vec::new();
    for modality in order.0 {
        let has_slice = tiles
            .iter()
            .any(|t| t.slices.iter().any(|(m, _)| *m == modality));
        if has_slice || ctx.locus_in_scope(modality, locus.contig, locus.pos) {
            let active = vector.effective_active(modality);
            if !active.is_empty() {
                modalities.push((modality, active));
            }
        }
    }
    let Some(words) = modalities
        .iter()
        .map(|(_, a)| words_for(a))
        .max()
        .filter(|&w| w > 0)
    else {
        return Ok(());
    };
    let mut evidence = Vec::with_capacity(modalities.len());
    let mut merged_sites: Vec<Option<SitePosting>> = Vec::with_capacity(modalities.len());
    let mut own_by_mod = Vec::with_capacity(modalities.len());
    for (modality, active) in &modalities {
        let mut ev = ModEvidence::new(*modality, Bits::from_bitmap(words, active), words);
        let mut combined: Option<SitePosting> = None;
        let mut mod_owns = Vec::new();
        for tile in tiles {
            if let Some((_, slice)) = tile.slices.iter().find(|(m, _)| m == modality) {
                slice_evidence(slice, &mut ev);
                if let Some(own) = slice
                    .own_calls
                    .iter()
                    .find(|o| Some(o.allele_idx) == tile.target)
                {
                    mod_owns.push(own);
                }
                if let Some(site) = tile.target.and_then(|idx| slice.site(idx)) {
                    merge_site_posting(&mut combined, site);
                }
            }
            if let Some(aux) = tile.aux.as_deref() {
                apply_aux_band0(aux, *modality, locus.pos, band0, true, &mut ev);
            }
        }
        evidence.push(ev);
        merged_sites.push(combined);
        own_by_mod.push(mod_owns);
    }
    apply_assume_hom_ref_all(
        &mut evidence,
        stripe,
        locus.contig,
        locus.pos,
        ctx.assume_hom_ref,
    )?;
    for (ev, owns) in evidence.iter_mut().zip(own_by_mod) {
        for own in owns {
            ev.apply_own_calls(Some(own), None, &[]);
        }
    }
    let merged_aux = merge_tile_aux(tiles);
    let planes = merged_sites
        .iter()
        .map(|s| s.as_ref().map(EntryPlanes::from))
        .collect();
    let expected = ExpectedPloidy::new(ctx, locus.contig, stripe, words)?;
    StripeLocus {
        stripe,
        words,
        par: ctx.in_par(locus.contig, locus.pos),
        allele: locus.allele,
        expected: &expected,
        evidence: &evidence,
        planes,
        cold_mask: None,
        hot_calls: &[],
        aux: merged_aux.as_ref(),
    }
    .collect(out);
    Ok(())
}
