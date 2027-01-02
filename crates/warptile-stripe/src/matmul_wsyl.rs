//! `WSYL` 64-site biological haplotype syllable Mailman acceleration for `score_batch_xw_wire`,
//! `gwas_xty_wire`, and direct section block extraction (`WsylSectionWire`).

use std::collections::BTreeMap;

use warptile_codec::{RareSiteEntry, RoaringBitmap as Bitmap, SpanningDeletionPlane, WsylBlock};
use warptile_core::wire::WireCursor;
use warptile_core::{CallabilityBand, CoreError, ModalitySlot, SubjectStripeId, WindowId};

use crate::callability::{CallabilityPlane, EMPTY_PORTABLE_ROARING, SUBBLOCK_BP};
use crate::callability_cursor::CallabilityForwardCursor;
use crate::planes_wire::{
    ParsedWstpDir, decode_checked_wsyl_block, decode_rare_block, parse_wstp_full, slice_block,
};
use crate::ploidy_wire::read_ploidy;
use crate::range_read::{SECTION_SUBTOC_LEN, SectionSubToc};
use crate::supertile::FLAG_SECTION_SUBTOC;
use crate::supertile_view::SuperTileView;
use crate::wirefmt::{read_count, to_usize};

pub(crate) fn extract_wstp_slice<B: AsRef<[u8]>>(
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

/// Direct zero-materialization site blocks extracted from a `.wtl` section's `WSTP` payload
/// for `WSYL` Mailman `X^T Y` / `X · W` / LD execution.
#[derive(Debug, Clone)]
pub struct WsylSectionWire {
    /// Allele indices with zero carriers in this section.
    pub empty_idxs: Vec<u32>,
    /// Decoded `WSYL` 64-site biological haplotype syllable blocks (ascending `site_keys`).
    pub wsyl_blocks: Vec<WsylBlock>,
    /// Remaining rare sites (`k_stripe < 16` or unphased / GQ-bearing).
    pub rare_entries: Vec<RareSiteEntry>,
    /// `true` if the section also contains legacy `WCMP` common blocks.
    pub has_common_blocks: bool,
}

/// Decodes a section's `WSTP` payload into [`WsylSectionWire`] (`WSYL` blocks + rare entries)
/// without materializing dense bitplanes or decoding `WPHS` phase blocks.
///
/// # Errors
/// Returns wire or codec errors if the section payload is malformed.
pub fn decode_wsyl_section_wire<B: AsRef<[u8]>>(
    view: &SuperTileView<B>,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
) -> Result<Option<WsylSectionWire>, CoreError> {
    let Some(wstp_slice) = extract_wstp_slice(view, stripe, modality)? else {
        return Ok(None);
    };
    let parsed = parse_wstp_full(wstp_slice)?;
    let mut wsyl_blocks = Vec::with_capacity(parsed.wsyl_dir.len());
    if !parsed.wsyl_dir.is_empty() {
        let wsyl_payload = wstp_slice
            .get(parsed.wsyl_payload_off..parsed.wsyl_payload_off + parsed.wsyl_payload_len)
            .ok_or_else(|| CoreError::Codec("wsyl payload out of bounds".to_owned()))?;
        for &(first, last, off, len) in &parsed.wsyl_dir {
            wsyl_blocks.push(decode_checked_wsyl_block(
                wsyl_payload,
                first,
                last,
                off,
                len,
            )?);
        }
    }
    let mut rare_entries = Vec::with_capacity(parsed.rare_count);
    if parsed.rare_count > 0 {
        let rare_payload = wstp_slice
            .get(parsed.rare_payload_off..parsed.rare_payload_off + parsed.rare_payload_len)
            .ok_or_else(|| CoreError::Codec("rare payload out of bounds".to_owned()))?;
        for &(_, _, off, len) in &parsed.rare_dir {
            let mb = slice_block(rare_payload, off, len, "rare mini-block")?;
            let decoded = decode_rare_block(mb, parsed.block_zstd)?;
            rare_entries.extend(decoded.entries);
        }
    }
    Ok(Some(WsylSectionWire {
        empty_idxs: parsed.empty_idxs,
        wsyl_blocks,
        rare_entries,
        has_common_blocks: !parsed.common_dir.is_empty(),
    }))
}

fn check_clean_wsyl_header(meta: &[u8], range: &std::ops::Range<u32>) -> Result<bool, CoreError> {
    let mut cur = WireCursor::new(meta);
    let _stripe = cur.read_u32()?;
    let _modality = cur.read_u8()?;
    let scope_count = read_count(&mut cur, 8, "scope count")?;
    let mut covered = false;
    for _ in 0..scope_count {
        let s = cur.read_u32()?;
        let e = cur.read_u32()?;
        if s <= range.start && e >= range.end {
            covered = true;
        }
    }
    if !covered || cur.read_bytes_u32()? != EMPTY_PORTABLE_ROARING {
        return Ok(false);
    }
    Ok(read_count(&mut cur, 8, "targeted count")? == 0)
}

fn check_clean_wsyl_callability<B: AsRef<[u8]>>(
    view: &SuperTileView<B>,
    cal_slice: &[u8],
    window: WindowId,
    range: &std::ops::Range<u32>,
    min_band: CallabilityBand,
    required_locals: &[u16],
) -> Result<bool, CoreError> {
    let mut cal_cur = WireCursor::new(cal_slice);
    let cal = CallabilityPlane::decode_from(&mut cal_cur)?;
    if cal.window() != window {
        return Ok(false);
    }
    let required_bm = Bitmap::from_sorted_unique_u16s(required_locals);
    if !required_bm.is_subset(cal.active()) {
        return Ok(false);
    }
    let win_start = u32::try_from(window.start_pos_0based()).unwrap_or(u32::MAX);
    let first_sb =
        usize::try_from(range.start.saturating_sub(win_start) / SUBBLOCK_BP).unwrap_or(0);
    let last_sb =
        usize::try_from(range.end.saturating_sub(1).saturating_sub(win_start) / SUBBLOCK_BP)
            .unwrap_or(15)
            .min(15);
    let blocks = cal.blocks();
    let mut uniform_ok = true;
    for sb_idx in first_sb..=last_sb {
        let Some(sb) = blocks.get(sb_idx) else {
            return Ok(false);
        };
        if !sb.deltas.is_empty() || sb.covered.is_some() {
            uniform_ok = false;
            break;
        }
        let pos = win_start.saturating_add(u32::try_from(sb_idx).unwrap_or(0) * SUBBLOCK_BP);
        if !required_bm.is_subset(&cal.callable_bitmap_at(pos, min_band)?) {
            return Ok(false);
        }
    }
    if !uniform_ok {
        // Applies each change once, instead of the changes since the checkpoint again per allele.
        let mut cursor = CallabilityForwardCursor::new(&cal)?;
        let mut required = Vec::new();
        for &local in required_locals {
            let word = usize::from(local >> 6);
            if word >= required.len() {
                required.resize(word.saturating_add(1), 0_u64);
            }
            if let Some(word) = required.get_mut(word) {
                *word |= 1 << (local & 63);
            }
        }
        let mut prev_pos: Option<u32> = None;
        for (_, ta) in view.alleles_in_range(range.start, range.end)? {
            if prev_pos == Some(ta.pos_0based) {
                continue;
            }
            prev_pos = Some(ta.pos_0based);
            cursor.seek(ta.pos_0based)?;
            if !cursor.covers(min_band, &required) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn check_clean_wsyl_tail(tail_slice: &[u8]) -> Result<bool, CoreError> {
    let mut tcur = WireCursor::new(tail_slice);
    let sdp_raw = tcur.read_bytes_u32()?;
    if !sdp_raw.is_empty() && !SpanningDeletionPlane::decode_wire(sdp_raw)?.is_empty() {
        return Ok(false);
    }
    if read_count(&mut tcur, 12, "star count")? != 0 {
        return Ok(false);
    }
    let mut has_ploidy = false;
    read_ploidy(&mut tcur, |_| has_ploidy = true)?;
    Ok(!has_ploidy)
}

/// Validates that `(stripe, modality)` has uniform `>= min_band` callability across `range` for
/// every subject in `required_locals` with zero site QC failures, targeted masks, stars, ploidy
/// exceptions, or own-call overrides, and returns its [`WsylSectionWire`] (`Ok(None)` if any
/// condition does not hold or no `WSYL` blocks are present).
///
/// # Errors
/// Returns wire or codec errors if the section payload is malformed.
pub fn open_clean_wsyl_section_wire<B: AsRef<[u8]>>(
    view: &SuperTileView<B>,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    window: WindowId,
    range: std::ops::Range<u32>,
    min_band: CallabilityBand,
    required_locals: &[u16],
) -> Result<Option<WsylSectionWire>, CoreError> {
    if modality.is_targeted() || range.is_empty() || view.header().flags & FLAG_SECTION_SUBTOC == 0
    {
        return Ok(None);
    }
    let Some(section_slice) = view.section_slice(stripe, modality) else {
        return Ok(None);
    };
    let subtoc = SectionSubToc::parse(section_slice)?;
    let cal_off = to_usize(subtoc.callability_off, "WSEC callability_off")?;
    let cal_end = cal_off
        .checked_add(to_usize(subtoc.callability_len, "WSEC callability_len")?)
        .ok_or(CoreError::IntegerOverflow {
            context: "WSEC callability end",
        })?;
    let tail_off = to_usize(subtoc.tail_off, "WSEC tail_off")?;
    let tail_end = tail_off
        .checked_add(to_usize(subtoc.tail_len, "WSEC tail_len")?)
        .ok_or(CoreError::IntegerOverflow {
            context: "WSEC tail end",
        })?;

    let meta = section_slice
        .get(SECTION_SUBTOC_LEN..cal_off)
        .ok_or_else(|| CoreError::Codec("WSEC header range out of bounds".to_owned()))?;
    if !check_clean_wsyl_header(meta, &range)? {
        return Ok(None);
    }
    // Before the callability, which costs far more to check: most windows have a deletion.
    let tail_slice = section_slice
        .get(tail_off..tail_end)
        .ok_or_else(|| CoreError::Codec("WSEC tail range out of bounds".to_owned()))?;
    if !check_clean_wsyl_tail(tail_slice)? {
        return Ok(None);
    }
    let cal_slice = section_slice
        .get(cal_off..cal_end)
        .ok_or_else(|| CoreError::Codec("WSEC callability range out of bounds".to_owned()))?;
    if !check_clean_wsyl_callability(view, cal_slice, window, &range, min_band, required_locals)? {
        return Ok(None);
    }
    let Some(wsyl) = decode_wsyl_section_wire(view, stripe, modality)? else {
        return Ok(None);
    };
    if wsyl.wsyl_blocks.is_empty() || wsyl.has_common_blocks {
        return Ok(None);
    }
    Ok(Some(wsyl))
}

pub(crate) fn score_wsyl_blocks_wire(
    wstp_slice: &[u8],
    parsed: &ParsedWstpDir,
    weights_by_allele: &BTreeMap<u32, Vec<f64>>,
    n_traits: usize,
    subject_count: usize,
    out_scores: &mut [f64],
) -> Result<(), CoreError> {
    if parsed.wsyl_dir.is_empty() {
        return Ok(());
    }
    let wsyl_payload = wstp_slice
        .get(parsed.wsyl_payload_off..parsed.wsyl_payload_off + parsed.wsyl_payload_len)
        .ok_or_else(|| CoreError::Codec("wsyl payload out of bounds".to_owned()))?;
    for &(first, last, off, len) in &parsed.wsyl_dir {
        if weights_by_allele.range(first..=last).next().is_none() {
            continue;
        }
        let block = decode_checked_wsyl_block(wsyl_payload, first, last, off, len)?;
        let mut site_weights: Vec<(u8, &[f64])> = Vec::new();
        for (bit_idx, &key) in block.site_keys().iter().enumerate() {
            if let Some(w) = weights_by_allele.get(&key)
                && let Ok(bit_u8) = u8::try_from(bit_idx)
            {
                site_weights.push((bit_u8, w.as_slice()));
            }
        }
        if !site_weights.is_empty() {
            block.mailman_xw_dynamic(&site_weights, n_traits, subject_count, out_scores)?;
        }
    }
    Ok(())
}

pub(crate) fn gwas_wsyl_blocks_wire(
    wstp_slice: &[u8],
    parsed: &ParsedWstpDir,
    phenotypes: &[f64],
    n_traits: usize,
    subject_count: usize,
    out: &mut Vec<(u32, Vec<f64>)>,
) -> Result<(), CoreError> {
    if parsed.wsyl_dir.is_empty() {
        return Ok(());
    }
    let wsyl_payload = wstp_slice
        .get(parsed.wsyl_payload_off..parsed.wsyl_payload_off + parsed.wsyl_payload_len)
        .ok_or_else(|| CoreError::Codec("wsyl payload out of bounds".to_owned()))?;
    for &(first, last, off, len) in &parsed.wsyl_dir {
        let block = decode_checked_wsyl_block(wsyl_payload, first, last, off, len)?;
        out.extend(block.mailman_xty_dynamic(phenotypes, n_traits, subject_count)?);
    }
    Ok(())
}

/// Decodes a single `allele_idx` from a `WSYL` leaf block into a [`crate::SitePosting`], returning
/// `Ok(None)` if `allele_idx` is interleaved and absent from this `WSYL` block.
///
/// # Errors
/// Returns wire or codec errors if `site_bytes` is malformed.
pub fn decode_wsyl_site_posting(
    site_bytes: &[u8],
    allele_idx: u32,
) -> Result<Option<crate::supertile_locus::SitePosting>, CoreError> {
    let block = WsylBlock::decode_wire(site_bytes)?;
    if block.site_keys().binary_search(&allele_idx).is_err() {
        return Ok(None);
    }
    for decoded in block.decode_site_word_planes() {
        if decoded.site_key == allele_idx {
            let carriers = warptile_codec::bitmap_from_words(&decoded.carriers);
            let hom_alt = warptile_codec::bitmap_from_words(&decoded.hom_alt);
            let phased = if decoded.unphased.is_empty() {
                carriers.clone()
            } else {
                carriers.andnot(&warptile_codec::bitmap_from_u16s(&decoded.unphased))
            };
            let pass = if decoded.pass_fail.is_empty() {
                carriers.clone()
            } else {
                carriers.andnot(&warptile_codec::bitmap_from_u16s(&decoded.pass_fail))
            };
            return Ok(Some(crate::supertile_locus::SitePosting {
                carriers,
                hom_alt,
                phased,
                pass,
                gq_bins: Vec::new(),
            }));
        }
    }
    Ok(None)
}

/// Returns `true` if the `WSYL` leaf block contains `allele_idx`.
///
/// # Errors
/// Returns wire or codec errors if `site_bytes` is malformed.
pub fn wsyl_block_contains_allele(site_bytes: &[u8], allele_idx: u32) -> Result<bool, CoreError> {
    let block = WsylBlock::decode_wire(site_bytes)?;
    Ok(block.site_keys().binary_search(&allele_idx).is_ok())
}
