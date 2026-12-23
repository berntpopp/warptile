//! Wire codec and directory parser for `WSTP` Common (`WCMP`) and Rare (`WRAR` / mini-block)
//! site planes inside a `.wtl` [`crate::section::ModalitySection`].
//!
//! Supports both split-directory `WSTP` (`FLAG_SPLIT_DIR`, which places `common_dir` and
//! `rare_dir` ahead of all bulk payloads for `GetRange` partial reads) and legacy `WSTP` v1.

use std::collections::HashMap;

use croaring::Bitmap;
use warptile_codec::{
    CommonPlaneBlock, CommonSitePosting, RareMiniBlock, RarePlaneCodec, RareSiteEntry,
};
use warptile_core::CoreError;
use warptile_core::STRIPE_WIDTH;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::bitset::StripeBitset;
use crate::planes::{PBWT_BLOCK_SITES, PlaneKind, SitePlane};
use crate::wirefmt::{len_u32, read_count, to_usize, write_count};

pub(crate) const SITES_WIRE_TAG: [u8; 4] = *b"WSTP";
pub(crate) const FLAG_ORDER_ASCENDING: u8 = 1 << 0;
pub(crate) const FLAG_SPLIT_DIR: u8 = 1 << 1;

/// One block directory entry `(first_allele_idx, last_allele_idx, rel_offset, byte_len)`.
pub(crate) type BlockDirEntry = (u32, u32, u32, u32);

/// Parsed `WSTP` directory (offsets relative to the start of the `WSTP` payload, after its outer
/// `u32` byte-length prefix).
#[derive(Debug, Clone)]
pub(crate) struct ParsedWstpDir {
    pub(crate) explicit_order: Option<Vec<u32>>,
    pub(crate) empty_idxs: Vec<u32>,
    pub(crate) common_dir: Vec<BlockDirEntry>,
    pub(crate) common_payload_off: usize,
    pub(crate) common_payload_len: usize,
    pub(crate) rare_count: usize,
    pub(crate) gq_flags: Vec<u8>,
    pub(crate) rare_dir: Vec<BlockDirEntry>,
    pub(crate) rare_payload_off: usize,
    pub(crate) rare_payload_len: usize,
}

/// Returns the total byte length of the `WSTP` directory header (`4 + 1 + 4 + dir_len`) when
/// `FLAG_SPLIT_DIR` is set, or `None` if `wstp_bytes` is legacy (non-split).
pub(crate) fn split_dir_header_len(wstp_bytes: &[u8]) -> Result<Option<usize>, CoreError> {
    let mut cur = WireCursor::new(wstp_bytes);
    if cur.read_array::<4>()? != SITES_WIRE_TAG {
        return Err(CoreError::Codec("invalid site section magic".to_owned()));
    }
    let flags = cur.read_u8()?;
    if flags & !(FLAG_ORDER_ASCENDING | FLAG_SPLIT_DIR) != 0 {
        return Err(CoreError::Codec(format!("unknown site flags {flags:#04x}")));
    }
    if flags & FLAG_SPLIT_DIR == 0 {
        return Ok(None);
    }
    let dir_len = to_usize(cur.read_u32()?, "WSTP dir length")?;
    let total = 9_usize
        .checked_add(dir_len)
        .ok_or(CoreError::IntegerOverflow {
            context: "WSTP split directory end",
        })?;
    Ok(Some(total))
}

/// Parses the directory prefix of a `FLAG_SPLIT_DIR` `WSTP` payload without requiring the bulk
/// `common_payload` or `rare_payload` bytes to be present in `wstp_prefix`.
pub(crate) fn parse_wstp_split_dir_prefix(wstp_prefix: &[u8]) -> Result<ParsedWstpDir, CoreError> {
    let mut cur = WireCursor::new(wstp_prefix);
    if cur.read_array::<4>()? != SITES_WIRE_TAG {
        return Err(CoreError::Codec("invalid site section magic".to_owned()));
    }
    let flags = cur.read_u8()?;
    if flags & !(FLAG_ORDER_ASCENDING | FLAG_SPLIT_DIR) != 0 {
        return Err(CoreError::Codec(format!("unknown site flags {flags:#04x}")));
    }
    if flags & FLAG_SPLIT_DIR == 0 {
        return Err(CoreError::Codec(
            "WSTP payload lacks split-directory flag".to_owned(),
        ));
    }
    let dir_len = to_usize(cur.read_u32()?, "WSTP dir length")?;
    let dir_bytes = cur.read_slice(dir_len)?;
    let payload_base = 9_usize
        .checked_add(dir_len)
        .ok_or(CoreError::IntegerOverflow {
            context: "WSTP payload base",
        })?;
    parse_split_dir_body(dir_bytes, flags & FLAG_ORDER_ASCENDING != 0, payload_base)
}

fn parse_split_dir_body(
    dir_bytes: &[u8],
    is_ascending: bool,
    payload_base: usize,
) -> Result<ParsedWstpDir, CoreError> {
    let mut dcur = WireCursor::new(dir_bytes);
    let explicit_order = if is_ascending {
        None
    } else {
        let n = read_count(&mut dcur, 4, "site order count")?;
        let mut ord = Vec::with_capacity(n);
        for _ in 0..n {
            ord.push(dcur.read_u32()?);
        }
        Some(ord)
    };
    let empty_count = read_count(&mut dcur, 4, "empty site count")?;
    let mut empty_idxs = Vec::with_capacity(empty_count);
    let mut prev_empty: Option<u32> = None;
    for _ in 0..empty_count {
        let idx = dcur.read_u32()?;
        if prev_empty.is_some_and(|p| idx <= p) {
            return Err(CoreError::Codec("empty site keys not ascending".to_owned()));
        }
        prev_empty = Some(idx);
        empty_idxs.push(idx);
    }

    let common_blocks = read_count(&mut dcur, 16, "common block count")?;
    let mut common_dir = Vec::with_capacity(common_blocks);
    for _ in 0..common_blocks {
        common_dir.push((
            dcur.read_u32()?,
            dcur.read_u32()?,
            dcur.read_u32()?,
            dcur.read_u32()?,
        ));
    }
    let common_payload_len = to_usize(dcur.read_u32()?, "common payload len")?;

    let rare_count = to_usize(dcur.read_u32()?, "rare site count")?;
    let (gq_flags, rare_dir, rare_payload_len) = if rare_count > 0 {
        let gq = dcur.read_slice(rare_count.div_ceil(8))?.to_vec();
        let rb_count = read_count(&mut dcur, 16, "rare mini-block count")?;
        let mut rdir = Vec::with_capacity(rb_count);
        for _ in 0..rb_count {
            rdir.push((
                dcur.read_u32()?,
                dcur.read_u32()?,
                dcur.read_u32()?,
                dcur.read_u32()?,
            ));
        }
        let rlen = to_usize(dcur.read_u32()?, "rare payload len")?;
        (gq, rdir, rlen)
    } else {
        (Vec::new(), Vec::new(), 0)
    };
    if !dcur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes in WSTP split directory".to_owned(),
        ));
    }

    let rare_payload_off =
        payload_base
            .checked_add(common_payload_len)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSTP rare payload offset",
            })?;
    Ok(ParsedWstpDir {
        explicit_order,
        empty_idxs,
        common_dir,
        common_payload_off: payload_base,
        common_payload_len,
        rare_count,
        gq_flags,
        rare_dir,
        rare_payload_off,
        rare_payload_len,
    })
}

/// Parses a complete `WSTP` payload (either split-directory or legacy v1) into a unified
/// [`ParsedWstpDir`] whose offsets point directly into `wstp_bytes`.
pub(crate) fn parse_wstp_full(wstp_bytes: &[u8]) -> Result<ParsedWstpDir, CoreError> {
    let mut cur = WireCursor::new(wstp_bytes);
    if cur.read_array::<4>()? != SITES_WIRE_TAG {
        return Err(CoreError::Codec("invalid site section magic".to_owned()));
    }
    let flags = cur.read_u8()?;
    if flags & !(FLAG_ORDER_ASCENDING | FLAG_SPLIT_DIR) != 0 {
        return Err(CoreError::Codec(format!("unknown site flags {flags:#04x}")));
    }
    let is_ascending = flags & FLAG_ORDER_ASCENDING != 0;
    if flags & FLAG_SPLIT_DIR != 0 {
        let dir_len = to_usize(cur.read_u32()?, "WSTP dir length")?;
        let dir_bytes = cur.read_slice(dir_len)?;
        let payload_base = cur.position();
        let parsed = parse_split_dir_body(dir_bytes, is_ascending, payload_base)?;
        let expected_end = parsed
            .rare_payload_off
            .checked_add(parsed.rare_payload_len)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSTP payload end",
            })?;
        if expected_end != wstp_bytes.len() {
            return Err(CoreError::Codec(
                "WSTP split payload length mismatch".to_owned(),
            ));
        }
        return Ok(parsed);
    }
    parse_wstp_legacy(&mut cur, is_ascending)
}

fn parse_wstp_legacy(
    cur: &mut WireCursor<'_>,
    is_ascending: bool,
) -> Result<ParsedWstpDir, CoreError> {
    let explicit_order = if is_ascending {
        None
    } else {
        let n = read_count(cur, 4, "site order count")?;
        let mut ord = Vec::with_capacity(n);
        for _ in 0..n {
            ord.push(cur.read_u32()?);
        }
        Some(ord)
    };
    let empty_count = read_count(cur, 4, "empty site count")?;
    let mut empty_idxs = Vec::with_capacity(empty_count);
    let mut prev_empty: Option<u32> = None;
    for _ in 0..empty_count {
        let idx = cur.read_u32()?;
        if prev_empty.is_some_and(|p| idx <= p) {
            return Err(CoreError::Codec("empty site keys not ascending".to_owned()));
        }
        prev_empty = Some(idx);
        empty_idxs.push(idx);
    }
    let common_blocks = read_count(cur, 16, "common block count")?;
    let mut common_dir = Vec::with_capacity(common_blocks);
    for _ in 0..common_blocks {
        common_dir.push((
            cur.read_u32()?,
            cur.read_u32()?,
            cur.read_u32()?,
            cur.read_u32()?,
        ));
    }
    let common_payload_len = to_usize(cur.read_u32()?, "common payload len")?;
    let common_payload_off = cur.position();
    let _ = cur.read_slice(common_payload_len)?;

    let rare_count = read_count(cur, 1, "rare site count")?;
    let (gq_flags, rare_dir, rare_payload_off, rare_payload_len) = if rare_count > 0 {
        let gq = cur.read_slice(rare_count.div_ceil(8))?.to_vec();
        let wrar_len = to_usize(cur.read_u32()?, "rare payload len")?;
        let wrar_start = cur.position();
        let wrar_slice = cur.read_slice(wrar_len)?;
        let (entries, data_slice) = RarePlaneCodec::directory_entries(wrar_slice)?;
        let data_rel = wrar_len.saturating_sub(data_slice.len());
        let data_off = wrar_start
            .checked_add(data_rel)
            .ok_or(CoreError::IntegerOverflow {
                context: "legacy rare data offset",
            })?;
        let mut rdir = Vec::with_capacity(entries.len());
        for (first, last, off, len) in entries {
            rdir.push((
                first,
                last,
                len_u32(off, "rare block offset")?,
                len_u32(len, "rare block len")?,
            ));
        }
        (gq, rdir, data_off, data_slice.len())
    } else {
        (Vec::new(), Vec::new(), cur.position(), 0)
    };
    if !cur.is_eof() {
        return Err(CoreError::Codec("trailing bytes after WSTP".to_owned()));
    }
    Ok(ParsedWstpDir {
        explicit_order,
        empty_idxs,
        common_dir,
        common_payload_off,
        common_payload_len,
        rare_count,
        gq_flags,
        rare_dir,
        rare_payload_off,
        rare_payload_len,
    })
}

struct SplitDirInputs<'a> {
    sites: &'a [SitePlane],
    is_ascending: bool,
    empty_idxs: &'a [u32],
    common_dir: &'a [BlockDirEntry],
    common_data_len: usize,
    rare_has_gq: &'a [bool],
    rare_dir: &'a [BlockDirEntry],
    rare_data_len: usize,
}

fn encode_split_dir_bytes(inp: &SplitDirInputs<'_>) -> Result<Vec<u8>, CoreError> {
    let mut dir_w = WireWriter::new();
    if !inp.is_ascending {
        write_count(&mut dir_w, inp.sites.len(), "site order count")?;
        for s in inp.sites {
            dir_w.write_u32(s.allele_idx());
        }
    }
    write_count(&mut dir_w, inp.empty_idxs.len(), "empty site count")?;
    for &idx in inp.empty_idxs {
        dir_w.write_u32(idx);
    }
    write_count(&mut dir_w, inp.common_dir.len(), "common block count")?;
    for &(first, last, off, len) in inp.common_dir {
        dir_w.write_u32(first);
        dir_w.write_u32(last);
        dir_w.write_u32(off);
        dir_w.write_u32(len);
    }
    dir_w.write_u32(len_u32(inp.common_data_len, "common payload len")?);

    write_count(&mut dir_w, inp.rare_has_gq.len(), "rare site count")?;
    if !inp.rare_has_gq.is_empty() {
        let mut gq_flags = vec![0_u8; inp.rare_has_gq.len().div_ceil(8)];
        for (i, &has) in inp.rare_has_gq.iter().enumerate() {
            if has && let Some(byte) = gq_flags.get_mut(i / 8) {
                *byte |= 1 << (i % 8);
            }
        }
        dir_w.write_raw(&gq_flags);
        write_count(&mut dir_w, inp.rare_dir.len(), "rare mini-block count")?;
        for &(first, last, off, len) in inp.rare_dir {
            dir_w.write_u32(first);
            dir_w.write_u32(last);
            dir_w.write_u32(off);
            dir_w.write_u32(len);
        }
        dir_w.write_u32(len_u32(inp.rare_data_len, "rare payload len")?);
    }
    Ok(dir_w.into_bytes())
}

/// Encodes all site planes of a modality section in `FLAG_SPLIT_DIR` `WSTP` layout via
/// [`CommonPlaneBlock`] (`32`-site reset chunks) and [`RareMiniBlock`] (`< 32 KiB` mini-blocks).
pub(crate) fn encode_sites(sites: &[SitePlane], w: &mut WireWriter) -> Result<(), CoreError> {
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
    let mut common_postings: Vec<CommonSitePosting> = Vec::new();
    let mut rare_entries: Vec<RareSiteEntry> = Vec::new();
    let mut rare_has_gq: Vec<bool> = Vec::new();

    for site in sorted_refs {
        match (site.kind(), site.k_stripe()) {
            (PlaneKind::Rare, 0) => empty_idxs.push(site.allele_idx()),
            (PlaneKind::Rare, _) => {
                rare_entries.push(site.to_rare_entry()?);
                rare_has_gq.push(!site.gq_bins().is_empty());
            }
            (PlaneKind::Common, _) => common_postings.push(site.to_common_posting()),
        }
    }

    let block_stride = usize::try_from(PBWT_BLOCK_SITES).unwrap_or(32);
    let mut common_data = WireWriter::new();
    let mut common_dir: Vec<BlockDirEntry> = Vec::new();
    for chunk in common_postings.chunks(block_stride) {
        let first = chunk.first().map_or(0, |s| s.site_key);
        let last = chunk.last().map_or(0, |s| s.site_key);
        let block = CommonPlaneBlock {
            universe: STRIPE_WIDTH,
            sites: chunk.to_vec(),
        };
        let bytes = block.encode_wire()?;
        let off = len_u32(common_data.len(), "common block offset")?;
        let len = len_u32(bytes.len(), "common block len")?;
        common_data.write_raw(&bytes);
        common_dir.push((first, last, off, len));
    }

    let mut rare_data = WireWriter::new();
    let mut rare_dir: Vec<BlockDirEntry> = Vec::new();
    if !rare_entries.is_empty() {
        for block in RarePlaneCodec::pack_miniblocks(&rare_entries)? {
            let bytes = block.encode_wire()?;
            let first = block.entries.first().map_or(0, RareSiteEntry::site_key);
            let last = block.entries.last().map_or(0, RareSiteEntry::site_key);
            let off = len_u32(rare_data.len(), "rare mini-block offset")?;
            let len = len_u32(bytes.len(), "rare mini-block len")?;
            rare_data.write_raw(&bytes);
            rare_dir.push((first, last, off, len));
        }
    }

    let dir_bytes = encode_split_dir_bytes(&SplitDirInputs {
        sites,
        is_ascending,
        empty_idxs: &empty_idxs,
        common_dir: &common_dir,
        common_data_len: common_data.len(),
        rare_has_gq: &rare_has_gq,
        rare_dir: &rare_dir,
        rare_data_len: rare_data.len(),
    })?;

    w.write_raw(&SITES_WIRE_TAG);
    let flags = FLAG_SPLIT_DIR
        | if is_ascending {
            FLAG_ORDER_ASCENDING
        } else {
            0
        };
    w.write_u8(flags);
    w.write_u32(len_u32(dir_bytes.len(), "WSTP dir length")?);
    w.write_raw(&dir_bytes);
    w.write_raw(common_data.as_slice());
    w.write_raw(rare_data.as_slice());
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

/// Decodes all sites written by [`encode_sites`] (or legacy `WSTP` v1).
pub(crate) fn decode_sites(cur: &mut WireCursor<'_>) -> Result<Vec<SitePlane>, CoreError> {
    let wstp_bytes = cur.read_slice(cur.remaining())?;
    let parsed = parse_wstp_full(wstp_bytes)?;
    let mut by_idx: HashMap<u32, SitePlane> = HashMap::new();
    for idx in parsed.empty_idxs {
        let plane = SitePlane::new(
            idx,
            Bitmap::new(),
            Bitmap::new(),
            Bitmap::new(),
            Bitmap::new(),
            Vec::new(),
        )?;
        by_idx.insert(idx, plane);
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
        let decoded =
            CommonPlaneBlock::decode_wire(slice_block(common_payload, off, len, "common block")?)?;
        if decoded.sites.first().map(|s| s.site_key) != Some(first)
            || decoded.sites.last().map(|s| s.site_key) != Some(last)
        {
            return Err(CoreError::Codec(
                "common block key bounds mismatch".to_owned(),
            ));
        }
        for posting in decoded.sites {
            let key = posting.site_key;
            if by_idx
                .insert(key, SitePlane::from_common_posting(posting)?)
                .is_some()
            {
                return Err(CoreError::Codec(
                    "duplicate site plane across encodings".to_owned(),
                ));
            }
        }
    }

    if parsed.rare_count > 0 {
        let rare_payload = wstp_bytes
            .get(parsed.rare_payload_off..parsed.rare_payload_off + parsed.rare_payload_len)
            .ok_or_else(|| CoreError::Codec("rare payload out of bounds".to_owned()))?;
        let mut rare_entries = Vec::with_capacity(parsed.rare_count);
        for &(first, last, off, len) in &parsed.rare_dir {
            let block = RareMiniBlock::decode_wire(slice_block(
                rare_payload,
                off,
                len,
                "rare mini-block",
            )?)?;
            if block.entries.first().map(RareSiteEntry::site_key) != Some(first)
                || block.entries.last().map(RareSiteEntry::site_key) != Some(last)
            {
                return Err(CoreError::Codec(
                    "rare mini-block key range mismatch".to_owned(),
                ));
            }
            rare_entries.extend(block.entries);
        }
        if rare_entries.len() != parsed.rare_count {
            return Err(CoreError::Codec("rare site count mismatch".to_owned()));
        }
        for (i, entry) in rare_entries.iter().enumerate() {
            let has_gq = parsed
                .gq_flags
                .get(i / 8)
                .is_some_and(|byte| (byte >> (i % 8)) & 1 == 1);
            let plane = SitePlane::from_rare_entry(entry, has_gq)?;
            if by_idx.insert(plane.allele_idx(), plane).is_some() {
                return Err(CoreError::Codec(
                    "duplicate rare/common site plane".to_owned(),
                ));
            }
        }
    }

    if let Some(order) = parsed.explicit_order {
        if order.len() != by_idx.len() {
            return Err(CoreError::Codec("site order length mismatch".to_owned()));
        }
        let mut out = Vec::with_capacity(order.len());
        for idx in order {
            let site = by_idx
                .remove(&idx)
                .ok_or_else(|| CoreError::Codec("site order references missing site".to_owned()))?;
            out.push(site);
        }
        Ok(out)
    } else {
        let mut out: Vec<SitePlane> = by_idx.into_values().collect();
        out.sort_unstable_by_key(SitePlane::allele_idx);
        Ok(out)
    }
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
        let block =
            CommonPlaneBlock::decode_wire(slice_block(common_payload, off, len, "common block")?)?;
        if let Some(site) = block.site(allele_idx) {
            hom_out.fill_from_roaring(&site.hom_alt)?;
            let het = site.carriers.andnot(&site.hom_alt);
            het_out.fill_from_roaring(&het)?;
            return Ok(true);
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
        if let Some(entry) = RareMiniBlock::lookup_in_wire(mb_slice, allele_idx)? {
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
