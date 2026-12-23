//! Compressive linear algebra kernels (`X · W` polygenic scoring and `X^T · Y` multi-trait GWAS)
//! operating directly on `.wtl` compressed planes without dense genotype materialization.
//!
//! * Rare sites (`k_stripe < 512`) iterate decoded `u16` carrier slices directly in
//!   $O(k \cdot T)$ time.
//! * Common sites (`k_stripe >= 512`) encoded as single-hop `LdDifflist` (direct or 1-bit
//!   complement) propagate anchor dot products and weight updates directly from the raw `diff`
//!   `u16`s in $O(|D| \cdot T)$ time, skipping `PHASE`/`PASS` attribute planes entirely.

use std::collections::BTreeMap;

use croaring::Bitmap;
use warptile_codec::{CommonBlockWireRecord, CommonCarriersWire, HomAltWire, RareSiteEntry};
use warptile_core::wire::WireCursor;
use warptile_core::{CoreError, ModalitySlot, SubjectStripeId};

use crate::planes_wire::{
    ParsedWstpDir, decode_common_records, decode_rare_block, lookup_rare_block, parse_wstp_full,
    slice_block,
};
use crate::range_read::SectionSubToc;
use crate::section::ModalitySection;
use crate::supertile::FLAG_SECTION_SUBTOC;
use crate::supertile_view::SuperTileView;
use crate::wirefmt::{read_count, to_usize};

/// Per-allele multi-trait weight vector (length `n_traits`) for batch `X · W` scoring.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TraitWeights<'a> {
    /// Super-Tile allele directory index.
    pub allele_idx: u32,
    /// Trait weights (`weights.len() == n_traits`).
    pub weights: &'a [f64],
}

fn validate_matrix_len(
    subject_count: usize,
    n_traits: usize,
    actual_len: usize,
    label: &str,
) -> Result<(), CoreError> {
    let expected = subject_count
        .checked_mul(n_traits)
        .ok_or(CoreError::IntegerOverflow {
            context: "matrix element count",
        })?;
    if actual_len != expected {
        return Err(CoreError::Codec(format!(
            "{label} length {actual_len} does not match subject_count ({subject_count}) * n_traits ({n_traits})"
        )));
    }
    Ok(())
}

#[inline]
fn scatter_add_row(
    out_scores: &mut [f64],
    subject: usize,
    n_traits: usize,
    scale: f64,
    weights: &[f64],
) {
    let start = subject.saturating_mul(n_traits);
    if let Some(row) = out_scores.get_mut(start..start.saturating_add(n_traits)) {
        for (dst, &w) in row.iter_mut().zip(weights.iter()) {
            *dst += scale * w;
        }
    }
}

#[inline]
fn accum_vec(dst: &mut Vec<f64>, scale: f64, src: &[f64]) {
    if dst.is_empty() {
        dst.resize(src.len(), 0.0);
    }
    for (d, &s) in dst.iter_mut().zip(src.iter()) {
        *d += scale * s;
    }
}

#[inline]
fn gather_add_row(
    acc: &mut [f64],
    phenotypes: &[f64],
    subject: usize,
    n_traits: usize,
    scale: f64,
) {
    let start = subject.saturating_mul(n_traits);
    if let Some(row) = phenotypes.get(start..start.saturating_add(n_traits)) {
        for (dst, &y) in acc.iter_mut().zip(row.iter()) {
            *dst += scale * y;
        }
    }
}

fn scatter_add_bitmap(
    out_scores: &mut [f64],
    bitmap: &Bitmap,
    subject_count: usize,
    n_traits: usize,
    scale: f64,
    weights: &[f64],
) {
    let limit = u32::try_from(subject_count).unwrap_or(u32::MAX);
    for raw in bitmap.iter() {
        if raw >= limit {
            break;
        }
        if let Ok(s) = usize::try_from(raw) {
            scatter_add_row(out_scores, s, n_traits, scale, weights);
        }
    }
}

fn gather_bitmap(
    acc: &mut [f64],
    phenotypes: &[f64],
    bitmap: &Bitmap,
    subject_count: usize,
    n_traits: usize,
    scale: f64,
) {
    let limit = u32::try_from(subject_count).unwrap_or(u32::MAX);
    for raw in bitmap.iter() {
        if raw >= limit {
            break;
        }
        if let Ok(s) = usize::try_from(raw) {
            gather_add_row(acc, phenotypes, s, n_traits, scale);
        }
    }
}

fn extract_wstp_slice<B: AsRef<[u8]>>(
    view: &SuperTileView<B>,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
) -> Result<Option<&[u8]>, CoreError> {
    let Some(section_slice) = view.section_slice(stripe, modality) else {
        return Ok(None);
    };
    if view.header().flags & FLAG_SECTION_SUBTOC != 0 {
        let subtoc = SectionSubToc::parse(section_slice)?;
        let start = to_usize(subtoc.sites_off, "WSEC sites_off")?;
        let end = start
            .checked_add(to_usize(subtoc.sites_len, "WSEC sites_len")?)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSEC sites end",
            })?;
        let framed = section_slice
            .get(start..end)
            .ok_or_else(|| CoreError::Codec("WSEC sites range out of bounds".to_owned()))?;
        let mut cur = WireCursor::new(framed);
        return Ok(Some(cur.read_bytes_u32()?));
    }

    // Legacy section without WSEC sub-TOC: skip header prefix + callability.
    let mut cur = WireCursor::new(section_slice);
    let _stripe = cur.read_u32()?;
    let _modality = cur.read_u8()?;
    let scope_count = read_count(&mut cur, 8, "scope count")?;
    let _ = cur.read_slice(scope_count.saturating_mul(8))?;
    let _qc = cur.read_bytes_u32()?;
    let targeted_count = read_count(&mut cur, 8, "targeted count")?;
    for _ in 0..targeted_count {
        let _pos = cur.read_u32()?;
        let _bmp = cur.read_bytes_u32()?;
    }
    let _window = cur.read_array::<6>()?;
    let _wbsi = cur.read_bytes_u32()?;
    Ok(Some(cur.read_bytes_u32()?))
}

fn build_weight_map(
    allele_weights: &[TraitWeights<'_>],
    n_traits: usize,
) -> Result<BTreeMap<u32, Vec<f64>>, CoreError> {
    let mut map: BTreeMap<u32, Vec<f64>> = BTreeMap::new();
    for tw in allele_weights {
        if tw.weights.len() != n_traits {
            return Err(CoreError::Codec(format!(
                "TraitWeights for allele {} has {} weights, expected {n_traits}",
                tw.allele_idx,
                tw.weights.len()
            )));
        }
        let slot = map
            .entry(tw.allele_idx)
            .or_insert_with(|| vec![0.0_f64; n_traits]);
        for (dst, &w) in slot.iter_mut().zip(tw.weights.iter()) {
            *dst += w;
        }
    }
    Ok(map)
}

/// Computes `out_scores += X · W` directly over a decoded [`ModalitySection`] without dense
/// genotype materialization.
///
/// `out_scores` has layout `subject * n_traits + trait_idx` and length `subject_count * n_traits`.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] if slice dimensions mismatch.
pub fn score_batch_xw_section(
    section: &ModalitySection,
    allele_weights: &[TraitWeights<'_>],
    n_traits: usize,
    subject_count: usize,
    out_scores: &mut [f64],
) -> Result<(), CoreError> {
    validate_matrix_len(subject_count, n_traits, out_scores.len(), "out_scores")?;
    for tw in allele_weights {
        if tw.weights.len() != n_traits {
            return Err(CoreError::Codec(format!(
                "TraitWeights for allele {} has {} weights, expected {n_traits}",
                tw.allele_idx,
                tw.weights.len()
            )));
        }
    }
    if n_traits == 0 || subject_count == 0 || allele_weights.is_empty() {
        return Ok(());
    }
    let limit = u32::try_from(subject_count).unwrap_or(u32::MAX);
    for tw in allele_weights {
        let Some(site) = section.site(tw.allele_idx) else {
            continue;
        };
        let hom_alt = site.hom_alt();
        for raw in site.carriers().iter() {
            if raw >= limit {
                break;
            }
            if let Ok(s) = usize::try_from(raw) {
                let dosage = 1.0 + f64::from(u8::from(hom_alt.contains(raw)));
                scatter_add_row(out_scores, s, n_traits, dosage, tw.weights);
            }
        }
    }
    Ok(())
}

fn score_common_block_compressed(
    records: &[CommonBlockWireRecord],
    weights_by_allele: &BTreeMap<u32, Vec<f64>>,
    n_traits: usize,
    subject_count: usize,
    out_scores: &mut [f64],
) -> Result<(), CoreError> {
    let mut anchor_accum: Vec<Vec<f64>> = vec![Vec::new(); records.len()];
    let mut global_bias: Vec<f64> = Vec::new();

    for (rec_idx, rec) in records.iter().enumerate() {
        let Some(weights) = weights_by_allele.get(&rec.site_key) else {
            continue;
        };
        let carrier_mult = match &rec.hom_alt {
            HomAltWire::Empty => 1.0,
            HomAltWire::Full => 2.0,
            HomAltWire::Direct(hom) => {
                scatter_add_bitmap(out_scores, hom, subject_count, n_traits, 1.0, weights);
                1.0
            }
            HomAltWire::Deficit(def) => {
                scatter_add_bitmap(out_scores, def, subject_count, n_traits, -1.0, weights);
                2.0
            }
        };
        match &rec.carriers {
            CommonCarriersWire::Bitmap(_) => {
                if let Some(slot) = anchor_accum.get_mut(rec_idx) {
                    accum_vec(slot, carrier_mult, weights);
                }
            }
            CommonCarriersWire::LdDifflist {
                anchor_index,
                is_complement,
                diff,
            } => {
                let Some(CommonCarriersWire::Bitmap(anchor_bm)) =
                    records.get(*anchor_index).map(|r| &r.carriers)
                else {
                    return Err(CoreError::Codec(
                        "LD-difflist anchor missing bitmap".to_owned(),
                    ));
                };
                if *is_complement {
                    accum_vec(&mut global_bias, carrier_mult, weights);
                    if let Some(slot) = anchor_accum.get_mut(*anchor_index) {
                        accum_vec(slot, -carrier_mult, weights);
                    }
                    for &subj in diff {
                        let s = usize::from(subj);
                        if s >= subject_count {
                            break;
                        }
                        let sign = if anchor_bm.contains(u32::from(subj)) {
                            carrier_mult
                        } else {
                            -carrier_mult
                        };
                        scatter_add_row(out_scores, s, n_traits, sign, weights);
                    }
                } else {
                    if let Some(slot) = anchor_accum.get_mut(*anchor_index) {
                        accum_vec(slot, carrier_mult, weights);
                    }
                    for &subj in diff {
                        let s = usize::from(subj);
                        if s >= subject_count {
                            break;
                        }
                        let sign = if anchor_bm.contains(u32::from(subj)) {
                            -carrier_mult
                        } else {
                            carrier_mult
                        };
                        scatter_add_row(out_scores, s, n_traits, sign, weights);
                    }
                }
            }
        }
    }

    if !global_bias.is_empty() {
        for s in 0..subject_count {
            scatter_add_row(out_scores, s, n_traits, 1.0, &global_bias);
        }
    }
    for (rec_idx, acc) in anchor_accum.iter().enumerate() {
        if !acc.is_empty()
            && let Some(CommonCarriersWire::Bitmap(bm)) = records.get(rec_idx).map(|r| &r.carriers)
        {
            scatter_add_bitmap(out_scores, bm, subject_count, n_traits, 1.0, acc);
        }
    }
    Ok(())
}

fn score_rare_entry(
    entry: &RareSiteEntry,
    weights: &[f64],
    n_traits: usize,
    subject_count: usize,
    out_scores: &mut [f64],
) {
    for (rank, &subj) in entry.carriers().iter().enumerate() {
        let s = usize::from(subj);
        if s >= subject_count {
            break;
        }
        let dosage = if entry.is_hom_alt(rank) { 2.0 } else { 1.0 };
        scatter_add_row(out_scores, s, n_traits, dosage, weights);
    }
}

/// Computes `out_scores += X · W` directly over `.wtl` wire bytes in compressed space without
/// decoding unrelated blocks, `PHASE`/`PASS` planes, or dense genotype matrices.
///
/// # Errors
/// Returns dimension validation, wire, or codec errors.
pub fn score_batch_xw_wire<B: AsRef<[u8]>>(
    view: &SuperTileView<B>,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    allele_weights: &[TraitWeights<'_>],
    n_traits: usize,
    subject_count: usize,
    out_scores: &mut [f64],
) -> Result<(), CoreError> {
    validate_matrix_len(subject_count, n_traits, out_scores.len(), "out_scores")?;
    let weights_by_allele = build_weight_map(allele_weights, n_traits)?;
    if n_traits == 0 || subject_count == 0 || weights_by_allele.is_empty() {
        return Ok(());
    }
    let Some(wstp_slice) = extract_wstp_slice(view, stripe, modality)? else {
        return Ok(());
    };
    let parsed = parse_wstp_full(wstp_slice)?;

    let common_payload = wstp_slice
        .get(parsed.common_payload_off..parsed.common_payload_off + parsed.common_payload_len)
        .ok_or_else(|| CoreError::Codec("common payload out of bounds".to_owned()))?;
    for &(first, last, off, len) in &parsed.common_dir {
        if weights_by_allele.range(first..=last).next().is_none() {
            continue;
        }
        let block_slice = slice_block(common_payload, off, len, "common block")?;
        let (universe, records) = decode_common_records(block_slice, parsed.block_zstd)?;
        let eff_subjects = subject_count.min(usize::try_from(universe).unwrap_or(subject_count));
        score_common_block_compressed(
            &records,
            &weights_by_allele,
            n_traits,
            eff_subjects,
            out_scores,
        )?;
    }

    if parsed.rare_count > 0 {
        let rare_payload = wstp_slice
            .get(parsed.rare_payload_off..parsed.rare_payload_off + parsed.rare_payload_len)
            .ok_or_else(|| CoreError::Codec("rare payload out of bounds".to_owned()))?;
        for &(first, last, off, len) in &parsed.rare_dir {
            let mut matched = weights_by_allele.range(first..=last);
            let Some((&first_key, first_w)) = matched.next() else {
                continue;
            };
            let mb = slice_block(rare_payload, off, len, "rare mini-block")?;
            if matched.next().is_none() {
                if let Some(entry) = lookup_rare_block(mb, first_key, parsed.block_zstd)? {
                    score_rare_entry(&entry, first_w, n_traits, subject_count, out_scores);
                }
            } else {
                let decoded = decode_rare_block(mb, parsed.block_zstd)?;
                for entry in &decoded.entries {
                    if let Some(w) = weights_by_allele.get(&entry.site_key()) {
                        score_rare_entry(entry, w, n_traits, subject_count, out_scores);
                    }
                }
            }
        }
    }
    Ok(())
}

fn gwas_common_block_compressed(
    records: &[CommonBlockWireRecord],
    phenotypes: &[f64],
    y_sum: &[f64],
    n_traits: usize,
    subject_count: usize,
    out: &mut Vec<(u32, Vec<f64>)>,
) -> Result<(), CoreError> {
    let mut anchor_dots: Vec<Option<Vec<f64>>> = vec![None; records.len()];

    for (rec_idx, rec) in records.iter().enumerate() {
        let carrier_dot = match &rec.carriers {
            CommonCarriersWire::Bitmap(bm) => {
                let mut dot = vec![0.0_f64; n_traits];
                gather_bitmap(&mut dot, phenotypes, bm, subject_count, n_traits, 1.0);
                if let Some(slot) = anchor_dots.get_mut(rec_idx) {
                    *slot = Some(dot.clone());
                }
                dot
            }
            CommonCarriersWire::LdDifflist {
                anchor_index,
                is_complement,
                diff,
            } => {
                let Some(CommonCarriersWire::Bitmap(anchor_bm)) =
                    records.get(*anchor_index).map(|r| &r.carriers)
                else {
                    return Err(CoreError::Codec(
                        "LD-difflist anchor missing bitmap".to_owned(),
                    ));
                };
                let Some(anchor_dot) = anchor_dots.get(*anchor_index).and_then(Option::as_ref)
                else {
                    return Err(CoreError::Codec(
                        "LD-difflist anchor dot product missing".to_owned(),
                    ));
                };
                let mut dot = if *is_complement {
                    y_sum
                        .iter()
                        .zip(anchor_dot.iter())
                        .map(|(&ys, &ad)| ys - ad)
                        .collect()
                } else {
                    anchor_dot.clone()
                };
                for &subj in diff {
                    let s = usize::from(subj);
                    if s >= subject_count {
                        break;
                    }
                    let in_anchor = anchor_bm.contains(u32::from(subj));
                    let sign = if *is_complement {
                        if in_anchor { 1.0 } else { -1.0 }
                    } else if in_anchor {
                        -1.0
                    } else {
                        1.0
                    };
                    gather_add_row(&mut dot, phenotypes, s, n_traits, sign);
                }
                dot
            }
        };

        let mut total = carrier_dot;
        match &rec.hom_alt {
            HomAltWire::Empty => {}
            HomAltWire::Full => {
                for v in &mut total {
                    *v *= 2.0;
                }
            }
            HomAltWire::Direct(hom) => {
                gather_bitmap(&mut total, phenotypes, hom, subject_count, n_traits, 1.0);
            }
            HomAltWire::Deficit(def) => {
                for v in &mut total {
                    *v *= 2.0;
                }
                gather_bitmap(&mut total, phenotypes, def, subject_count, n_traits, -1.0);
            }
        }
        out.push((rec.site_key, total));
    }
    Ok(())
}

fn gwas_rare_blocks(
    wstp_slice: &[u8],
    parsed: &ParsedWstpDir,
    phenotypes: &[f64],
    n_traits: usize,
    subject_count: usize,
    out: &mut Vec<(u32, Vec<f64>)>,
) -> Result<(), CoreError> {
    if parsed.rare_count == 0 {
        return Ok(());
    }
    let rare_payload = wstp_slice
        .get(parsed.rare_payload_off..parsed.rare_payload_off + parsed.rare_payload_len)
        .ok_or_else(|| CoreError::Codec("rare payload out of bounds".to_owned()))?;
    for &(_, _, off, len) in &parsed.rare_dir {
        let mb = slice_block(rare_payload, off, len, "rare mini-block")?;
        let block = decode_rare_block(mb, parsed.block_zstd)?;
        for entry in &block.entries {
            let mut dot = vec![0.0_f64; n_traits];
            for (rank, &subj) in entry.carriers().iter().enumerate() {
                let s = usize::from(subj);
                if s >= subject_count {
                    break;
                }
                let dosage = if entry.is_hom_alt(rank) { 2.0 } else { 1.0 };
                gather_add_row(&mut dot, phenotypes, s, n_traits, dosage);
            }
            out.push((entry.site_key(), dot));
        }
    }
    Ok(())
}

/// Computes `X^T · Y` directly over `.wtl` wire bytes for all sites in `(stripe, modality)`,
/// propagating `LdDifflist` (direct & complement) dot products from their anchor in
/// $O(|D| \cdot T)$ time and iterating Rare `u16` carrier slices directly in $O(k \cdot T)$ time.
///
/// `phenotypes` has layout `subject * n_traits + trait_idx` and length `subject_count * n_traits`.
/// Returns `(allele_idx, trait_dots)` sorted by ascending `allele_idx`.
///
/// # Errors
/// Returns dimension validation, wire, or codec errors.
pub fn gwas_xty_wire<B: AsRef<[u8]>>(
    view: &SuperTileView<B>,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    phenotypes: &[f64],
    n_traits: usize,
    subject_count: usize,
) -> Result<Vec<(u32, Vec<f64>)>, CoreError> {
    validate_matrix_len(subject_count, n_traits, phenotypes.len(), "phenotypes")?;
    let Some(wstp_slice) = extract_wstp_slice(view, stripe, modality)? else {
        return Ok(Vec::new());
    };
    let parsed = parse_wstp_full(wstp_slice)?;

    let sum_prefix = |limit: usize| -> Vec<f64> {
        let mut s = vec![0.0_f64; n_traits];
        if n_traits > 0 {
            for row in phenotypes.chunks_exact(n_traits).take(limit) {
                for (dst, &y) in s.iter_mut().zip(row.iter()) {
                    *dst += y;
                }
            }
        }
        s
    };
    let y_sum = sum_prefix(subject_count);

    let mut out: Vec<(u32, Vec<f64>)> = Vec::with_capacity(
        parsed
            .empty_idxs
            .len()
            .saturating_add(parsed.rare_count)
            .saturating_add(parsed.common_dir.len().saturating_mul(32)),
    );
    for &idx in &parsed.empty_idxs {
        out.push((idx, vec![0.0_f64; n_traits]));
    }

    let common_payload = wstp_slice
        .get(parsed.common_payload_off..parsed.common_payload_off + parsed.common_payload_len)
        .ok_or_else(|| CoreError::Codec("common payload out of bounds".to_owned()))?;
    for &(_, _, off, len) in &parsed.common_dir {
        let block_slice = slice_block(common_payload, off, len, "common block")?;
        let (universe, records) = decode_common_records(block_slice, parsed.block_zstd)?;
        let eff_subjects = subject_count.min(usize::try_from(universe).unwrap_or(subject_count));
        let narrow_sum;
        let block_y_sum = if eff_subjects < subject_count {
            narrow_sum = sum_prefix(eff_subjects);
            &narrow_sum
        } else {
            &y_sum
        };
        gwas_common_block_compressed(
            &records,
            phenotypes,
            block_y_sum,
            n_traits,
            eff_subjects,
            &mut out,
        )?;
    }

    gwas_rare_blocks(
        wstp_slice,
        &parsed,
        phenotypes,
        n_traits,
        subject_count,
        &mut out,
    )?;
    out.sort_unstable_by_key(|&(idx, _)| idx);
    Ok(out)
}
