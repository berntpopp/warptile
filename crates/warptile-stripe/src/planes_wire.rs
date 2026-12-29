//! Wire codec for `WSTP` Common (`WCMP`) and Rare (`WRAR` / mini-block) site planes inside
//! a `.wtl` [`crate::section::ModalitySection`].
//!
//! Uses `FLAG_SPLIT_DIR | FLAG_BLOCK_ZSTD`:
//! * Tight `CommonPlaneBlock.universe = max_local + 1` computed from active subjects and carriers.
//! * Zero-clone borrowing via [`CommonSiteRef`] and [`CommonPlaneBlock::encode_refs`].
//! * Independent per-block Zstd-3 compression (`WZB` envelope when smaller than raw) on each
//!   `32`-site `WCMP` block and `< 32 KiB` `RareMiniBlock`, preserving single-block `GetRange`
//!   partial reads and 100% backward compatibility with legacy uncompressed `WSTP` tiles.

use std::collections::BTreeMap;

use rayon::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    CommonBlockWireRecord, CommonPlaneBlock, CommonSiteRef, DecodedCommonSite, RareMiniBlock,
    RarePlaneCodec, RareSiteEntry, SubjectSet, WsylBlock, compress_plane_block,
    is_compressed_plane_block,
};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, STRIPE_WIDTH};

#[path = "planes_wire_wsyl.rs"]
mod wsyl_wire;
pub(crate) use wsyl_wire::decode_checked_wsyl_block;

use crate::bitset::StripeBitset;
use crate::planes::{PBWT_BLOCK_SITES, PlaneKind, SitePlane};
pub(crate) use crate::planes_wire_dir::{
    BlockDirEntry, FLAG_BLOCK_ZSTD, FLAG_ORDER_ASCENDING, FLAG_SPLIT_DIR, FLAG_WSYL, ParsedWstpDir,
    SITES_WIRE_TAG, SplitDirInputs, encode_split_dir_bytes, parse_wstp_full,
    parse_wstp_split_dir_prefix, split_dir_header_len,
};
use crate::wirefmt::{len_u32, to_usize};

/// Carriers of one copy who have it on the first haplotype, by allele, for the sites that are stored
/// with haplotypes.
pub(crate) type Haplotypes<'a> = BTreeMap<u32, &'a Bitmap>;
/// [`Haplotypes`] of the decoded blocks.
pub(crate) type DecodedHaplotypes = BTreeMap<u32, SubjectSet>;

/// Blocks of rare alleles that a thread encodes at least.
const MIN_BLOCKS_PER_TASK: usize = 16;

fn check_zstd_allowed(slice: &[u8], block_zstd: bool) -> Result<(), CoreError> {
    if !block_zstd && is_compressed_plane_block(slice) {
        return Err(CoreError::Codec(
            "compressed site block without FLAG_BLOCK_ZSTD".to_owned(),
        ));
    }
    Ok(())
}

/// `FLAG_BLOCK_ZSTD` and the current `GQ` scale were introduced together, so a payload without the
/// flag stores `GQ` on the legacy linear scale.
pub(crate) const fn uses_legacy_gq(block_zstd: bool) -> bool {
    !block_zstd
}

pub(crate) fn decode_common_block(
    slice: &[u8],
    block_zstd: bool,
) -> Result<CommonPlaneBlock, CoreError> {
    check_zstd_allowed(slice, block_zstd)?;
    CommonPlaneBlock::decode_wire(slice)
}

pub(crate) fn decode_common_records(
    slice: &[u8],
    block_zstd: bool,
) -> Result<(u32, Vec<CommonBlockWireRecord>), CoreError> {
    check_zstd_allowed(slice, block_zstd)?;
    CommonPlaneBlock::decode_wire_records(slice)
}

pub(crate) fn decode_rare_block(
    slice: &[u8],
    block_zstd: bool,
) -> Result<RareMiniBlock, CoreError> {
    check_zstd_allowed(slice, block_zstd)?;
    let mut block = RareMiniBlock::decode_wire(slice)?;
    if uses_legacy_gq(block_zstd) {
        block.entries = block
            .entries
            .into_iter()
            .map(RareSiteEntry::into_legacy_gq)
            .collect();
    }
    Ok(block)
}

pub(crate) fn lookup_rare_block(
    slice: &[u8],
    allele_idx: u32,
    block_zstd: bool,
) -> Result<Option<RareSiteEntry>, CoreError> {
    check_zstd_allowed(slice, block_zstd)?;
    let entry = RareMiniBlock::lookup_in_wire(slice, allele_idx)?;
    Ok(if uses_legacy_gq(block_zstd) {
        entry.map(RareSiteEntry::into_legacy_gq)
    } else {
        entry
    })
}

fn compute_common_universe(
    active: &Bitmap,
    common_refs: &[CommonSiteRef<'_>],
    wsyl_refs: &[&SitePlane],
) -> u32 {
    let mut max_id = active.maximum();
    for site in common_refs {
        if let Some(m) = site.carriers.maximum() {
            max_id = Some(max_id.map_or(m, |cur| cur.max(m)));
        }
    }
    for site in wsyl_refs {
        if let Some(m) = site.carriers().maximum() {
            max_id = Some(max_id.map_or(m, |cur| cur.max(m)));
        }
    }
    max_id
        .map_or(1, |m| m.saturating_add(1))
        .clamp(1, STRIPE_WIDTH)
}

/// Returns whether the section stores `GQ` on the legacy scale; the two scales cannot be mixed.
fn section_uses_legacy_gq(entries: &[RareSiteEntry], has_gq: &[bool]) -> Result<bool, CoreError> {
    let legacy = entries.iter().any(RareSiteEntry::has_legacy_gq);
    let mut with_gq = entries.iter().zip(has_gq).filter(|&(_, &has)| has);
    if legacy && with_gq.any(|(entry, _)| !entry.has_legacy_gq()) {
        return Err(CoreError::Codec(
            "section mixes legacy and current GQ scales".to_owned(),
        ));
    }
    Ok(legacy)
}

fn store_block(raw: Vec<u8>, use_zstd: bool) -> Result<Vec<u8>, CoreError> {
    if use_zstd {
        compress_plane_block(&raw)
    } else {
        Ok(raw)
    }
}

fn encode_common_blocks(
    common_refs: &[CommonSiteRef<'_>],
    universe: u32,
    use_block_zstd: bool,
    run_parallel: bool,
) -> Result<(WireWriter, Vec<BlockDirEntry>), CoreError> {
    let block_stride = usize::try_from(PBWT_BLOCK_SITES).unwrap_or(32);
    let encode_common = |chunk: &[CommonSiteRef<'_>]| {
        store_block(
            CommonPlaneBlock::encode_refs(universe, chunk)?.bytes,
            use_block_zstd,
        )
    };
    let blocks: Vec<Vec<u8>> = if run_parallel {
        common_refs
            .par_chunks(block_stride)
            .map(encode_common)
            .collect::<Result<_, CoreError>>()?
    } else {
        common_refs
            .chunks(block_stride)
            .map(encode_common)
            .collect::<Result<_, CoreError>>()?
    };
    let mut common_data = WireWriter::new();
    let mut common_dir: Vec<BlockDirEntry> = Vec::with_capacity(blocks.len());
    for (chunk, stored) in common_refs.chunks(block_stride).zip(blocks) {
        let first = chunk.first().map_or(0, |s| s.site_key);
        let last = chunk.last().map_or(0, |s| s.site_key);
        let off = len_u32(common_data.len(), "common block offset")?;
        let len = len_u32(stored.len(), "common block len")?;
        common_data.write_raw(&stored);
        common_dir.push((first, last, off, len));
    }
    Ok((common_data, common_dir))
}

fn encode_rare_blocks(
    rare_entries: &[RareSiteEntry],
    use_block_zstd: bool,
    run_parallel: bool,
) -> Result<(WireWriter, Vec<BlockDirEntry>), CoreError> {
    let mut rare_data = WireWriter::new();
    let mut rare_dir: Vec<BlockDirEntry> = Vec::new();
    if rare_entries.is_empty() {
        return Ok((rare_data, rare_dir));
    }
    let packed = RarePlaneCodec::pack_miniblocks(rare_entries)?;
    let encode_rare = |block: &RareMiniBlock| store_block(block.encode_wire()?, use_block_zstd);
    let blocks: Vec<Vec<u8>> = if run_parallel {
        packed
            .par_iter()
            .with_min_len(MIN_BLOCKS_PER_TASK)
            .map(encode_rare)
            .collect::<Result<_, CoreError>>()?
    } else {
        packed
            .iter()
            .map(encode_rare)
            .collect::<Result<_, CoreError>>()?
    };
    rare_dir.reserve(blocks.len());
    for (block, stored) in packed.iter().zip(blocks) {
        let first = block.entries.first().map_or(0, RareSiteEntry::site_key);
        let last = block.entries.last().map_or(0, RareSiteEntry::site_key);
        let off = len_u32(rare_data.len(), "rare mini-block offset")?;
        let len = len_u32(stored.len(), "rare mini-block len")?;
        rare_data.write_raw(&stored);
        rare_dir.push((first, last, off, len));
    }
    Ok((rare_data, rare_dir))
}

/// Encodes all site planes of a modality section in `FLAG_SPLIT_DIR | FLAG_BLOCK_ZSTD` `WSTP`
/// layout via [`CommonPlaneBlock`] (`32`-site reset chunks, tight `universe`, zero-clone refs)
/// and [`RareMiniBlock`] (`< 32 KiB` mini-blocks), each independently Zstd-3 compressed.
///
/// Sections decoded from a tile with the legacy `GQ` scale are written back without
/// `FLAG_BLOCK_ZSTD`, which keeps their `GQ` values exact. Blocks whose sites are in `haplotypes` store
/// those.
pub(crate) fn encode_sites(
    sites: &[SitePlane],
    active: &Bitmap,
    haplotypes: &Haplotypes<'_>,
    w: &mut WireWriter,
) -> Result<(), CoreError> {
    let is_ascending = sites
        .windows(2)
        .all(|pair| matches!(pair, [a, b] if a.allele_idx() < b.allele_idx()));
    let mut sorted_refs: Vec<&SitePlane> = sites.iter().collect();
    if !is_ascending {
        sorted_refs.sort_unstable_by_key(|s| s.allele_idx());
        if sorted_refs
            .windows(2)
            .any(|pair| matches!(pair, [a, b] if a.allele_idx() == b.allele_idx()))
        {
            return Err(CoreError::Codec(
                "duplicate site plane for allele".to_owned(),
            ));
        }
    }

    let mut empty_idxs: Vec<u32> = Vec::new();
    let mut wsyl_refs: Vec<&SitePlane> = Vec::new();
    let mut common_refs: Vec<CommonSiteRef<'_>> = Vec::new();
    let mut rare_entries: Vec<RareSiteEntry> = Vec::new();
    let mut rare_has_gq: Vec<bool> = Vec::new();

    for site in sorted_refs {
        if site.k_stripe() == 0 {
            empty_idxs.push(site.allele_idx());
        } else if haplotypes.contains_key(&site.allele_idx()) {
            wsyl_refs.push(site);
        } else {
            match site.kind() {
                PlaneKind::Rare => {
                    rare_entries.push(site.to_rare_entry()?);
                    rare_has_gq.push(!site.gq_bins().is_empty());
                }
                PlaneKind::Common => common_refs.push(CommonSiteRef {
                    site_key: site.allele_idx(),
                    carriers: site.carriers(),
                    hom_alt: site.hom_alt(),
                    phased: site.phased(),
                    pass: site.pass(),
                    first: None,
                }),
            }
        }
    }

    let use_block_zstd = !section_uses_legacy_gq(&rare_entries, &rare_has_gq)?;
    let universe = compute_common_universe(active, &common_refs, &wsyl_refs);
    let run_parallel = rayon::current_thread_index().is_none();
    let (common_data, common_dir) =
        encode_common_blocks(&common_refs, universe, use_block_zstd, run_parallel)?;
    let (rare_data, rare_dir) = encode_rare_blocks(&rare_entries, use_block_zstd, run_parallel)?;
    let (wsyl_data, wsyl_dir) =
        wsyl_wire::encode_wsyl_blocks(&wsyl_refs, haplotypes, universe, run_parallel)?;

    let dir_bytes = encode_split_dir_bytes(&SplitDirInputs {
        sites,
        is_ascending,
        empty_idxs: &empty_idxs,
        common_dir: &common_dir,
        common_data_len: common_data.len(),
        rare_has_gq: &rare_has_gq,
        rare_dir: &rare_dir,
        rare_data_len: rare_data.len(),
        wsyl_dir: &wsyl_dir,
        wsyl_data_len: wsyl_data.len(),
    })?;

    w.write_raw(&SITES_WIRE_TAG);
    let flags = FLAG_SPLIT_DIR
        | if is_ascending {
            FLAG_ORDER_ASCENDING
        } else {
            0
        }
        | if use_block_zstd { FLAG_BLOCK_ZSTD } else { 0 }
        | if wsyl_dir.is_empty() { 0 } else { FLAG_WSYL };
    w.write_u8(flags);
    w.write_u32(len_u32(dir_bytes.len(), "WSTP dir length")?);
    w.write_raw(&dir_bytes);
    w.write_raw(common_data.as_slice());
    w.write_raw(rare_data.as_slice());
    w.write_raw(wsyl_data.as_slice());
    Ok(())
}

pub(crate) fn slice_block<'a>(
    payload: &'a [u8],
    off: u32,
    len: u32,
    context: &'static str,
) -> Result<&'a [u8], CoreError> {
    let start = to_usize(off, context)?;
    let end = start
        .checked_add(to_usize(len, context)?)
        .ok_or(CoreError::IntegerOverflow { context })?;
    payload
        .get(start..end)
        .ok_or_else(|| CoreError::Codec(format!("{context} out of payload bounds")))
}

/// Whether one of the ascending `wanted` alleles, or of all without them, is from `first` to `last`.
fn has_any(wanted: Option<&[u32]>, first: u32, last: u32) -> bool {
    wanted.is_none_or(|wanted| {
        let next = wanted.partition_point(|idx| *idx < first);
        wanted.get(next).is_some_and(|idx| *idx <= last)
    })
}

/// Decodes all sites written by [`encode_sites`] (or legacy `WSTP` v1 / uncompressed split).
/// With the ascending indices `only`, blocks without one of these alleles are left out.
pub(crate) fn decode_sites(
    cur: &mut WireCursor<'_>,
    only: Option<&[u32]>,
) -> Result<(Vec<SitePlane>, DecodedHaplotypes), CoreError> {
    let wstp_bytes = cur.read_slice(cur.remaining())?;
    let parsed = parse_wstp_full(wstp_bytes)?;
    let only = only.filter(|_| parsed.can_leave_out_blocks());
    let mut planes: Vec<SitePlane> = Vec::new();
    let mut haplotypes = DecodedHaplotypes::new();
    for &idx in &parsed.empty_idxs {
        planes.push(SitePlane::empty(idx));
    }

    let common_payload = wstp_bytes
        .get(parsed.common_payload_off..parsed.common_payload_off + parsed.common_payload_len)
        .ok_or_else(|| CoreError::Codec("common payload out of bounds".to_owned()))?;
    let mut prev_common_last: Option<u32> = None;
    for &(first, last, off, len) in &parsed.common_dir {
        if first > last || prev_common_last.is_some_and(|p| first <= p) {
            return Err(CoreError::Codec(
                "common block directory ranges out of order".to_owned(),
            ));
        }
        prev_common_last = Some(last);
        if !has_any(only, first, last) {
            continue;
        }
        let block_slice = slice_block(common_payload, off, len, "common block")?;
        check_zstd_allowed(block_slice, parsed.block_zstd)?;
        let (_, mut sites, _) = CommonPlaneBlock::decode_sites(block_slice)?;
        if sites.first().map(DecodedCommonSite::site_key) != Some(first)
            || sites.last().map(DecodedCommonSite::site_key) != Some(last)
        {
            return Err(CoreError::Codec(
                "common block key bounds mismatch".to_owned(),
            ));
        }
        for site in &mut sites {
            haplotypes.extend(site.take_first().map(|first| (site.site_key(), first)));
        }
        planes.extend(sites.into_iter().map(SitePlane::from_decoded));
    }

    if parsed.rare_count > 0 {
        let rare_payload = wstp_bytes
            .get(parsed.rare_payload_off..parsed.rare_payload_off + parsed.rare_payload_len)
            .ok_or_else(|| CoreError::Codec("rare payload out of bounds".to_owned()))?;
        let mut rare_entries = Vec::with_capacity(parsed.rare_count);
        for &(first, last, off, len) in &parsed.rare_dir {
            if !has_any(only, first, last) {
                continue;
            }
            let mb_slice = slice_block(rare_payload, off, len, "rare mini-block")?;
            let block = decode_rare_block(mb_slice, parsed.block_zstd)?;
            if block.entries.first().map(RareSiteEntry::site_key) != Some(first)
                || block.entries.last().map(RareSiteEntry::site_key) != Some(last)
            {
                return Err(CoreError::Codec(
                    "rare mini-block key range mismatch".to_owned(),
                ));
            }
            rare_entries.extend(block.entries);
        }
        if only.is_none() && rare_entries.len() != parsed.rare_count {
            return Err(CoreError::Codec("rare site count mismatch".to_owned()));
        }
        planes.reserve(rare_entries.len());
        for (i, entry) in rare_entries.iter().enumerate() {
            planes.push(SitePlane::from_rare_entry(entry, parsed.has_gq(i))?);
        }
    }

    wsyl_wire::decode_wsyl_blocks(wstp_bytes, &parsed, only, &mut planes, &mut haplotypes)?;

    // The empty, common and rare ones are three ascending runs, which a stable sort only merges.
    planes.sort_by_key(SitePlane::allele_idx);
    let is_twice = |pair: &[SitePlane]| matches!(pair, [a, b] if a.allele_idx() == b.allele_idx());
    if planes.windows(2).any(is_twice) {
        return Err(CoreError::Codec("duplicate site plane".to_owned()));
    }
    let Some(order) = parsed.explicit_order.filter(|_| only.is_none()) else {
        return Ok((planes, haplotypes));
    };
    if order.len() != planes.len() {
        return Err(CoreError::Codec("site order length mismatch".to_owned()));
    }
    let indices: Vec<u32> = planes.iter().map(SitePlane::allele_idx).collect();
    let mut planes: Vec<Option<SitePlane>> = planes.into_iter().map(Some).collect();
    let mut take = |idx: u32| {
        let at = indices.binary_search(&idx).ok()?;
        planes.get_mut(at)?.take()
    };
    let missing = || CoreError::Codec("site order references missing site".to_owned());
    let sites = order.into_iter().map(|idx| take(idx).ok_or_else(missing));
    Ok((sites.collect::<Result<_, _>>()?, haplotypes))
}

/// Zero-copy point lookup of `allele_idx` inside a `WSTP` payload, populating `(het_out, hom_out)`
/// directly without decoding unrelated blocks.
pub(crate) fn lookup_site_carriers_in_wire(
    cur: &mut WireCursor<'_>,
    allele_idx: u32,
    het_out: &mut StripeBitset,
    hom_out: &mut StripeBitset,
) -> Result<bool, CoreError> {
    let wstp_bytes = cur.read_slice(cur.remaining())?;
    let parsed = parse_wstp_full(wstp_bytes)?;

    let c_idx = parsed
        .common_dir
        .partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = parsed.common_dir.get(c_idx)
        && first <= allele_idx
    {
        let common_payload = wstp_bytes
            .get(parsed.common_payload_off..parsed.common_payload_off + parsed.common_payload_len)
            .ok_or_else(|| CoreError::Codec("common payload out of bounds".to_owned()))?;
        let block_slice = slice_block(common_payload, off, len, "common block")?;
        check_zstd_allowed(block_slice, parsed.block_zstd)?;
        let (_, sites, _) = CommonPlaneBlock::decode_sites(block_slice)?;
        if let Some(site) = sites.into_iter().find(|s| s.site_key() == allele_idx) {
            let (carriers, hom_alt, _, _) = site.into_planes();
            if let (Some(c_words), Some(h_words)) = (carriers.words(), hom_alt.words()) {
                for (dst, &w) in hom_out.words_mut().iter_mut().zip(h_words) {
                    *dst = w;
                }
                for (idx, (dst, &cw)) in het_out.words_mut().iter_mut().zip(c_words).enumerate() {
                    let hw = h_words.get(idx).copied().unwrap_or(0);
                    *dst = cw & !hw;
                }
            } else {
                hom_out.fill_from_roaring(hom_alt.bitmap())?;
                let het = carriers.bitmap().andnot(hom_alt.bitmap());
                het_out.fill_from_roaring(&het)?;
            }
            return Ok(true);
        }
    }

    let w_idx = parsed
        .wsyl_dir
        .partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = parsed.wsyl_dir.get(w_idx)
        && first <= allele_idx
    {
        let wsyl_payload = wstp_bytes
            .get(parsed.wsyl_payload_off..parsed.wsyl_payload_off + parsed.wsyl_payload_len)
            .ok_or_else(|| CoreError::Codec("wsyl payload out of bounds".to_owned()))?;
        let block_slice = slice_block(wsyl_payload, off, len, "wsyl block")?;
        let block = WsylBlock::decode_wire(block_slice)?;
        if let Ok(bit_idx) = block.site_keys().binary_search(&allele_idx)
            && let Ok(bit_u8) = u8::try_from(bit_idx)
        {
            let (has_het, has_hom) =
                block.fill_site_het_hom(bit_u8, het_out.words_mut(), hom_out.words_mut());
            return Ok(has_het || has_hom);
        }
    }

    let r_idx = parsed
        .rare_dir
        .partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = parsed.rare_dir.get(r_idx)
        && first <= allele_idx
    {
        let rare_payload = wstp_bytes
            .get(parsed.rare_payload_off..parsed.rare_payload_off + parsed.rare_payload_len)
            .ok_or_else(|| CoreError::Codec("rare payload out of bounds".to_owned()))?;
        let mb_slice = slice_block(rare_payload, off, len, "rare mini-block")?;
        if let Some(entry) = lookup_rare_block(mb_slice, allele_idx, parsed.block_zstd)? {
            for rank in 0..entry.carrier_count() {
                if let Some(&subj) = entry.carriers().get(rank) {
                    let local = warptile_core::LocalSubjectId(subj);
                    if entry.is_hom_alt(rank) {
                        hom_out.set(local);
                    } else {
                        het_out.set(local);
                    }
                }
            }
            return Ok(entry.carrier_count() > 0);
        }
    }
    Ok(false)
}
