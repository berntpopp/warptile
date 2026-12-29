//! 2-RTT hoisted `GetRange` tile reader (`WHMD` v1) with parallel range coalescing.
//!
//! Traditional cold partial reads on `.wtl` Super-Tiles take 3–4 RTTs (prefix -> WSEC sub-TOCs ->
//! WBS/WSTP directories -> leaf blocks). [`HoistedTileMeta`] hoists all per-section
//! [`SectionSubToc`]s, `header_prefix`, `wstp_dir`, and `tail` metadata right next to the tile
//! prefix so cold cloud locus queries execute in **strictly `<= 2` RTTs** (and **1 RTT** for
//! absent loci, or **0 remote RTTs** on warm [`crate::disk_cache::DiskCacheObjectStore`]).

use std::ops::Range;
use std::sync::Arc;

use bytes::Bytes;
use object_store::path::Path as ObjPath;
use object_store::{ObjectStore, ObjectStoreExt as _};
use warptile_core::wire::{MAGIC_WTL_V1, WireCursor, WireWriter};
use warptile_core::{CoreError, ModalitySlot, SubjectStripeId};
use warptile_stripe::{
    CascadeConfig, CascadeCounts, LocusQuery as StripeLocusQuery, PrefixParseOutcome,
    SECTION_SUBTOC_LEN_U32, SectionLeafBytes, SectionSubToc, SiteBlockKind, SuperTileView,
    TilePrefixIndex, eval_locus_counts_from_leaf_bytes, parse_tile_prefix, plan_locus_leaf_ranges,
    plan_rare_site_block_range, plan_section_dir_ranges, plan_wsyl_site_block_range,
    wstp_dir_required_range, wsyl_block_contains_allele,
};

use crate::frame::{store_err, to_usize};
pub use crate::hoisted_coalesce::{CoalescedPlan, CountingObjectStore, coalesce_ranges};
use crate::tile_range_cache::common_block_contains_allele;

/// Magic header for the 2-RTT hoisted metadata envelope (`WHMD\x01`).
pub const MAGIC_HOISTED_META_V1: [u8; 8] = *b"WHMD\x01\x00\x00\x00";
/// Super-Tile header flag bit reserved for hoisted metadata (bit 7; bit 6 is `FLAG_HAPLOTYPES`).
pub const FLAG_HOISTED_META: u16 = 1 << 7;
/// Default gap threshold (`4 KiB`) below which adjacent leaf byte ranges are coalesced into one
/// `GetRange` slice to minimize cloud HTTP requests.
pub const DEFAULT_COALESCE_GAP_BYTES: u64 = 4096;
/// Default initial prefix hoist window (`128 KiB`) fetched in RTT 1.
pub const DEFAULT_HOIST_PREFETCH_BYTES: u64 = 128 * 1024;

/// Hoisted per-section metadata extracted once at write time so RTT 1 delivers everything needed
/// to compute exact leaf byte ranges for RTT 2.
#[derive(Debug, Clone)]
pub struct HoistedSectionMeta {
    /// Target stripe.
    pub stripe: SubjectStripeId,
    /// Target modality.
    pub modality: ModalitySlot,
    /// Original `.wtl` file offset of this section.
    pub section_file_offset: u64,
    /// Fixed 32-byte `WSEC` Sub-TOC.
    pub subtoc: SectionSubToc,
    /// Section header + `WBS2..WBS5` header prefix.
    pub header_prefix: Bytes,
    /// Full `WSTP` split Common/Rare block directory.
    pub wstp_dir: Bytes,
    /// Section tail (`spanning_deletions`, `stars`, `ploidy`, `own_calls`).
    pub tail: Bytes,
}

/// Complete 2-RTT hoisted envelope (`[WHMD header + hoisted_prefix + hoisted_sections] || raw_wtl`)
/// that preserves the inner `.wtl` byte-for-byte starting at `wtl_base_offset`.
#[derive(Debug, Clone)]
pub struct HoistedTileMeta {
    /// Byte offset inside the hoisted object where the verbatim `.wtl` payload begins.
    pub wtl_base_offset: u64,
    /// Exact byte length of the verbatim `.wtl` payload.
    pub wtl_byte_len: u64,
    /// Parsed `.wtl` prefix (`SuperTileHeader`, `WTOC`, `AlleleDirectory`, `SectionDir`).
    pub prefix: TilePrefixIndex,
    /// Hoisted per-section metadata entries in `(stripe, modality)` order.
    pub sections: Vec<HoistedSectionMeta>,
}

/// Builds a 2-RTT hoisted `.wtl` object from raw `.wtl` bytes (which must have `FLAG_SECTION_SUBTOC`).
///
/// The resulting object lays out:
/// `[WHMD\x01 (8B) | hoisted_len (u32) | wtl_len (u64) | prefix_len (u32) | prefix_bytes | section_count (u32) | section_records...] || raw_wtl`
/// so RTT 1 fetches `0..hoisted_total_len` in one single `GetRange`, and RTT 2 fetches only the
/// coalesced leaf block(s) inside `raw_wtl`!
///
/// # Errors
/// Returns [`CoreError`] if `raw_wtl` lacks `FLAG_SECTION_SUBTOC` or has malformed headers.
pub fn encode_hoisted_tile(raw_wtl: &[u8]) -> Result<Vec<u8>, CoreError> {
    let wtl_len = u64::try_from(raw_wtl.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "hoisted wtl byte length",
    })?;
    let prefix_len = match parse_tile_prefix(raw_wtl, wtl_len)? {
        PrefixParseOutcome::Ready(_) => {
            // Locate exact prefix end: max end of allele directory and section directory.
            compute_prefix_end(raw_wtl, wtl_len)?
        }
        PrefixParseOutcome::NeedMoreBytes { .. } => {
            return Err(CoreError::Codec(
                "incomplete .wtl buffer passed to encode_hoisted_tile".to_owned(),
            ));
        }
    };
    let prefix_slice = raw_wtl.get(..prefix_len).ok_or(CoreError::WireEof {
        needed: prefix_len,
        remaining: raw_wtl.len(),
    })?;
    let PrefixParseOutcome::Ready(prefix_idx) = parse_tile_prefix(prefix_slice, wtl_len)? else {
        return Err(CoreError::Codec(
            "hoisted prefix slice did not parse completely".to_owned(),
        ));
    };
    if !prefix_idx.has_section_subtoc() {
        return Err(CoreError::Codec(
            "encode_hoisted_tile requires FLAG_SECTION_SUBTOC in .wtl header".to_owned(),
        ));
    }

    let entries = prefix_idx.section_dir_entries()?;
    let mut hoisted_sections = Vec::with_capacity(entries.len());
    for entry in &entries {
        let off = u64::from(entry.file_offset);
        let off_usize = to_usize(off, "section offset")?;
        let sub_slice = raw_wtl
            .get(
                off_usize
                    ..off_usize
                        .saturating_add(usize::try_from(SECTION_SUBTOC_LEN_U32).unwrap_or(32)),
            )
            .ok_or(CoreError::WireEof {
                needed: off_usize.saturating_add(32),
                remaining: raw_wtl.len(),
            })?;
        let subtoc = SectionSubToc::parse(sub_slice)?;
        let planned = plan_section_dir_ranges(off, &subtoc);
        let header_prefix = slice_range(raw_wtl, &planned.header_prefix)?;
        let mut wstp_dir = slice_range(raw_wtl, &planned.sites_dir)?;
        if let Some(wider) = wstp_dir_required_range(off, &subtoc, wstp_dir)? {
            wstp_dir = slice_range(raw_wtl, &wider)?;
        }
        let tail = slice_range(raw_wtl, &planned.tail)?;
        hoisted_sections.push((*entry, subtoc, header_prefix, wstp_dir, tail));
    }

    let mut body = WireWriter::with_capacity(prefix_len.saturating_add(4096));
    body.write_u64(wtl_len);
    let prefix_len_u32 = u32::try_from(prefix_len).map_err(|_| CoreError::IntegerOverflow {
        context: "hoisted prefix len",
    })?;
    body.write_u32(prefix_len_u32);
    body.write_raw(prefix_slice);
    let sec_count =
        u32::try_from(hoisted_sections.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "hoisted section count",
        })?;
    body.write_u32(sec_count);
    for (entry, subtoc, hp, wd, tail) in hoisted_sections {
        body.write_u32(entry.stripe.0);
        body.write_u8(entry.modality.as_u8());
        body.write_u32(entry.file_offset);
        body.write_raw(&subtoc.encode());
        body.write_bytes_u32(hp)?;
        body.write_bytes_u32(wd)?;
        body.write_bytes_u32(tail)?;
    }

    let body_bytes = body.into_bytes();
    let body_len = u32::try_from(body_bytes.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "WHMD body length",
    })?;
    let body_crc32 = crc32fast::hash(&body_bytes);
    let mut out = WireWriter::with_capacity(16 + body_bytes.len() + raw_wtl.len());
    out.write_raw(&MAGIC_HOISTED_META_V1);
    out.write_u32(body_len);
    out.write_u32(body_crc32);
    out.write_raw(&body_bytes);
    out.write_raw(raw_wtl);
    Ok(out.into_bytes())
}

fn compute_prefix_end(raw_wtl: &[u8], wtl_len: u64) -> Result<usize, CoreError> {
    let mut probe = 4096_usize.min(raw_wtl.len());
    loop {
        let slice = raw_wtl.get(..probe).unwrap_or(raw_wtl);
        match parse_tile_prefix(slice, wtl_len)? {
            PrefixParseOutcome::Ready(_) => return Ok(probe),
            PrefixParseOutcome::NeedMoreBytes { required_len } => {
                let req = to_usize(required_len, "prefix required len")?;
                if req <= probe || req > raw_wtl.len() {
                    return Ok(raw_wtl.len());
                }
                probe = req;
            }
        }
    }
}

fn slice_range<'a>(buf: &'a [u8], range: &Range<u64>) -> Result<&'a [u8], CoreError> {
    if range.start >= range.end {
        return Ok(&[]);
    }
    let s = to_usize(range.start, "range start")?;
    let e = to_usize(range.end, "range end")?;
    buf.get(s..e).ok_or(CoreError::WireEof {
        needed: e,
        remaining: buf.len(),
    })
}

/// Parses the hoisted metadata header from the first fetched bytes of a `WHMD\x01` object.
///
/// Returns `Ok(Err(required_len))` if more prefix bytes are needed (rare: tiles with `> 128 KiB`
/// hoisted metadata), or `Ok(Ok(HoistedTileMeta))` when complete.
///
/// # Errors
/// Returns [`CoreError::InvalidMagic`] or [`CoreError::Codec`] on corrupt data.
pub fn parse_hoisted_meta(bytes: &[u8]) -> Result<Result<HoistedTileMeta, u64>, CoreError> {
    if bytes.len() < 16 {
        return Ok(Err(16));
    }
    let mut outer = WireCursor::new(bytes);
    outer.expect_magic(MAGIC_HOISTED_META_V1)?;
    let body_len_u32 = outer.read_u32()?;
    let body_len = u64::from(body_len_u32);
    let expected_crc32 = outer.read_u32()?;
    let total_meta_len = 16_u64
        .checked_add(body_len)
        .ok_or(CoreError::IntegerOverflow {
            context: "WHMD total header length",
        })?;
    let available = u64::try_from(bytes.len()).unwrap_or(u64::MAX);
    if available < total_meta_len {
        return Ok(Err(total_meta_len));
    }
    let body_usize = to_usize(body_len, "WHMD body length")?;
    let body_slice = outer.read_slice(body_usize)?;
    let actual_crc32 = crc32fast::hash(body_slice);
    if actual_crc32 != expected_crc32 {
        return Err(CoreError::ChecksumMismatch {
            expected: expected_crc32,
            actual: actual_crc32,
        });
    }

    let mut cur = WireCursor::new(body_slice);
    let wtl_byte_len = cur.read_u64()?;
    let prefix_len = to_usize(u64::from(cur.read_u32()?), "WHMD prefix len")?;
    let prefix_bytes = cur.read_slice(prefix_len)?;
    let PrefixParseOutcome::Ready(prefix) = parse_tile_prefix(prefix_bytes, wtl_byte_len)? else {
        return Err(CoreError::Codec(
            "corrupt WHMD embedded tile prefix".to_owned(),
        ));
    };
    let sec_count = to_usize(u64::from(cur.read_u32()?), "WHMD section count")?;
    // Minimum encoded size per section record: 4 (stripe) + 1 (mod) + 4 (off) + 32 (subtoc) + 3*4 (lens) = 53 bytes.
    let max_possible_sections = cur.remaining() / 53;
    if sec_count > max_possible_sections {
        return Err(CoreError::Codec(format!(
            "WHMD section count {sec_count} exceeds bounded maximum {max_possible_sections}"
        )));
    }
    let mut sections = Vec::with_capacity(sec_count);
    for _ in 0..sec_count {
        let stripe = SubjectStripeId(cur.read_u32()?);
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let section_file_offset = u64::from(cur.read_u32()?);
        let subtoc_raw = cur.read_slice(32)?;
        let subtoc = SectionSubToc::parse(subtoc_raw)?;
        let header_prefix = Bytes::copy_from_slice(cur.read_bytes_u32()?);
        let wstp_dir = Bytes::copy_from_slice(cur.read_bytes_u32()?);
        let tail = Bytes::copy_from_slice(cur.read_bytes_u32()?);
        sections.push(HoistedSectionMeta {
            stripe,
            modality,
            section_file_offset,
            subtoc,
            header_prefix,
            wstp_dir,
            tail,
        });
    }
    if cur.remaining() != 0 {
        return Err(CoreError::Codec(format!(
            "WHMD body has {} unparsed trailing bytes",
            cur.remaining()
        )));
    }
    Ok(Ok(HoistedTileMeta {
        wtl_base_offset: total_meta_len,
        wtl_byte_len,
        prefix,
        sections,
    }))
}

/// 2-RTT hoisted `GetRange` locus reader over any [`ObjectStore`].
#[derive(Debug, Clone)]
pub struct HoistedRangeReader {
    store: Arc<dyn ObjectStore>,
    prefetch_bytes: u64,
    coalesce_gap_bytes: u64,
}

impl HoistedRangeReader {
    /// Creates a hoisted 2-RTT reader over `store`.
    #[must_use]
    pub const fn new(store: Arc<dyn ObjectStore>) -> Self {
        Self {
            store,
            prefetch_bytes: DEFAULT_HOIST_PREFETCH_BYTES,
            coalesce_gap_bytes: DEFAULT_COALESCE_GAP_BYTES,
        }
    }

    /// Evaluates scalar [`CascadeCounts`] for `query` against a `WHMD\x01`-hoisted object in
    /// **strictly `<= 2` RTTs** (`1` RTT if the queried allele is absent from the tile's allele
    /// directory, `0` remote RTTs on warm [`crate::disk_cache::DiskCacheObjectStore`]).
    ///
    /// # Errors
    /// Returns [`CoreError`] on storage, wire decoding, or missing allele errors.
    #[expect(
        clippy::too_many_lines,
        reason = "single 2-RTT hoisted plan -> fetch -> eval pipeline"
    )]
    pub async fn query_locus_counts_2rtt(
        &self,
        object_path: &ObjPath,
        object_total_bytes: u64,
        query: &StripeLocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<Option<CascadeCounts>, CoreError> {
        // === RTT 1: Single prefix + hoisted metadata fetch (with v0.3.0 plain .wtl fallback) ===
        let initial_end = self.prefetch_bytes.min(object_total_bytes);
        let first = self
            .store
            .get_range(object_path, 0..initial_end)
            .await
            .map_err(|e| store_err(&e))?;
        if first.starts_with(&MAGIC_WTL_V1) {
            // Backward-compatible fallback for plain v0.3.0 .wtl Super-Tiles without WHMD header.
            let full_wtl = if initial_end >= object_total_bytes {
                first
            } else {
                let rest = self
                    .store
                    .get_range(object_path, initial_end..object_total_bytes)
                    .await
                    .map_err(|e| store_err(&e))?;
                let mut combined = Vec::with_capacity(first.len().saturating_add(rest.len()));
                combined.extend_from_slice(&first);
                combined.extend_from_slice(&rest);
                Bytes::from(combined)
            };
            let view = SuperTileView::open(full_wtl)?;
            if view.allele_index(&query.allele_uid).is_none() {
                return Ok(None);
            }
            return Ok(Some(view.query_locus_counts(query, config)?));
        }
        let meta = match parse_hoisted_meta(&first)? {
            Ok(m) => m,
            Err(required) => {
                let tail = self
                    .store
                    .get_range(object_path, initial_end..required.min(object_total_bytes))
                    .await
                    .map_err(|e| store_err(&e))?;
                let mut combined = Vec::with_capacity(first.len().saturating_add(tail.len()));
                combined.extend_from_slice(&first);
                combined.extend_from_slice(&tail);
                match parse_hoisted_meta(&combined)? {
                    Ok(m) => m,
                    Err(_) => {
                        return Err(CoreError::Codec(
                            "hoisted metadata incomplete after extension".to_owned(),
                        ));
                    }
                }
            }
        };
        if meta.wtl_base_offset.checked_add(meta.wtl_byte_len) != Some(object_total_bytes) {
            return Err(CoreError::Codec(format!(
                "WHMD size mismatch: base({}) + wtl({}) != object_total_bytes({object_total_bytes})",
                meta.wtl_base_offset, meta.wtl_byte_len
            )));
        }

        // Fast 1-RTT short-circuit when the queried allele is absent from this tile!
        let Some(allele_idx) = meta.prefix.allele_index(&query.allele_uid) else {
            return Ok(None);
        };
        let pos = meta
            .prefix
            .allele_pos(allele_idx)
            .ok_or_else(|| CoreError::NotFound("allele directory entry".to_owned()))?;

        let stripe_sections: Vec<&HoistedSectionMeta> = meta
            .sections
            .iter()
            .filter(|s| s.stripe == query.stripe)
            .collect();

        // Plan exact leaf byte ranges (shifted by `wtl_base_offset`) across all stripe sections.
        let mut leaf_ranges: Vec<Range<u64>> = Vec::with_capacity(stripe_sections.len() * 3);
        let mut wbsi_slots: Vec<Option<usize>> = Vec::with_capacity(stripe_sections.len());
        let mut site_slots: Vec<Option<(SiteBlockKind, usize)>> =
            Vec::with_capacity(stripe_sections.len());
        let mut wsyl_backup_slots: Vec<Option<(SiteBlockKind, usize)>> =
            Vec::with_capacity(stripe_sections.len());
        let mut rare_backup_slots: Vec<Option<(SiteBlockKind, usize)>> =
            Vec::with_capacity(stripe_sections.len());

        for sec in &stripe_sections {
            let plan = plan_locus_leaf_ranges(
                sec.section_file_offset,
                &sec.subtoc,
                &sec.header_prefix,
                &sec.wstp_dir,
                pos,
                allele_idx,
            )?;
            let w_slot = plan
                .wbsi_subblock
                .and_then(|w| push_shifted(&mut leaf_ranges, w.range, meta.wtl_base_offset));
            let s_slot = plan.site_block.as_ref().and_then(|sb| {
                push_shifted(&mut leaf_ranges, sb.range.clone(), meta.wtl_base_offset)
                    .map(|idx| (sb.kind, idx))
            });
            // If Common/WSYL range matched, speculatively coalesce WSYL/Rare fallback in RTT 2!
            let wsyl_slot = if matches!(s_slot, Some((SiteBlockKind::Common, _)))
                && let Some(wsyl) = plan_wsyl_site_block_range(
                    sec.section_file_offset,
                    &sec.subtoc,
                    &sec.wstp_dir,
                    allele_idx,
                )? {
                push_shifted(&mut leaf_ranges, wsyl.range, meta.wtl_base_offset)
                    .map(|idx| (wsyl.kind, idx))
            } else {
                None
            };
            let r_slot = if matches!(
                s_slot,
                Some((SiteBlockKind::Common | SiteBlockKind::Wsyl, _))
            ) && let Some(rare) = plan_rare_site_block_range(
                sec.section_file_offset,
                &sec.subtoc,
                &sec.wstp_dir,
                allele_idx,
            )? {
                push_shifted(&mut leaf_ranges, rare.range, meta.wtl_base_offset)
                    .map(|idx| (rare.kind, idx))
            } else {
                None
            };
            wbsi_slots.push(w_slot);
            site_slots.push(s_slot);
            wsyl_backup_slots.push(wsyl_slot);
            rare_backup_slots.push(r_slot);
        }

        // === RTT 2: Single coalesced GetRanges across all leaf blocks ===
        let coalesced = coalesce_ranges(&leaf_ranges, self.coalesce_gap_bytes);
        let fetched_merged = if coalesced.merged.is_empty() {
            Vec::new()
        } else if coalesced.merged.len() == 1
            && let Some(only) = coalesced.merged.first()
        {
            vec![
                self.store
                    .get_range(object_path, only.clone())
                    .await
                    .map_err(|e| store_err(&e))?,
            ]
        } else {
            self.store
                .get_ranges(object_path, &coalesced.merged)
                .await
                .map_err(|e| store_err(&e))?
        };

        let slice_of = |orig_idx: usize| -> Result<Bytes, CoreError> {
            let &(m_idx, rel, len) = coalesced.mapping.get(orig_idx).ok_or(CoreError::WireEof {
                needed: orig_idx.saturating_add(1),
                remaining: coalesced.mapping.len(),
            })?;
            let buf = fetched_merged.get(m_idx).ok_or(CoreError::WireEof {
                needed: m_idx.saturating_add(1),
                remaining: fetched_merged.len(),
            })?;
            let end = rel.checked_add(len).ok_or(CoreError::IntegerOverflow {
                context: "coalesced leaf slice end",
            })?;
            if end > buf.len() {
                return Err(CoreError::WireEof {
                    needed: end,
                    remaining: buf.len(),
                });
            }
            Ok(buf.slice(rel..end))
        };

        let mut wbsi_bufs = Vec::with_capacity(stripe_sections.len());
        let mut site_bufs: Vec<Option<(SiteBlockKind, Bytes)>> =
            Vec::with_capacity(stripe_sections.len());
        for i in 0..stripe_sections.len() {
            let wb = match wbsi_slots.get(i).and_then(|s| *s) {
                Some(idx) => slice_of(idx)?,
                None => Bytes::new(),
            };
            let mut sb = match site_slots.get(i).and_then(|s| *s) {
                Some((k, idx)) => Some((k, slice_of(idx)?)),
                None => None,
            };
            if let Some((SiteBlockKind::Common, ref bytes)) = sb
                && !common_block_contains_allele(bytes, allele_idx)?
            {
                sb = match wsyl_backup_slots.get(i).and_then(|s| *s) {
                    Some((k, idx)) => Some((k, slice_of(idx)?)),
                    None => None,
                };
                let still_missing = match sb {
                    Some((SiteBlockKind::Wsyl, ref w_bytes)) => {
                        !wsyl_block_contains_allele(w_bytes, allele_idx)?
                    }
                    _ => true,
                };
                if still_missing {
                    sb = match rare_backup_slots.get(i).and_then(|s| *s) {
                        Some((k, idx)) => Some((k, slice_of(idx)?)),
                        None => None,
                    };
                }
            } else if let Some((SiteBlockKind::Wsyl, ref bytes)) = sb
                && !wsyl_block_contains_allele(bytes, allele_idx)?
            {
                sb = match rare_backup_slots.get(i).and_then(|s| *s) {
                    Some((k, idx)) => Some((k, slice_of(idx)?)),
                    None => None,
                };
            }
            wbsi_bufs.push(wb);
            site_bufs.push(sb);
        }

        let leaves: Vec<SectionLeafBytes<'_>> = stripe_sections
            .iter()
            .zip(wbsi_bufs.iter())
            .zip(site_bufs.iter())
            .map(|((sec, wb), sb)| SectionLeafBytes {
                subtoc: sec.subtoc,
                header_prefix: sec.header_prefix.as_ref(),
                wbsi_subblock: wb.as_ref(),
                site_block: sb.as_ref().map(|(k, b)| (*k, b.as_ref())),
                tail: sec.tail.as_ref(),
            })
            .collect();

        let counts = eval_locus_counts_from_leaf_bytes(
            meta.prefix.window(),
            query.stripe,
            pos,
            allele_idx,
            query.min_band,
            query.active_mask,
            config,
            &leaves,
        )?;
        Ok(Some(counts))
    }

    /// Evaluates full-tile reference counts from `raw_wtl` for parity verification.
    ///
    /// # Errors
    /// Propagates [`SuperTileView`] decode/query errors.
    pub fn reference_counts(
        raw_wtl: Bytes,
        query: &StripeLocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeCounts, CoreError> {
        let view = SuperTileView::open(raw_wtl)?;
        view.query_locus_counts(query, config)
    }
}

fn push_shifted(ranges: &mut Vec<Range<u64>>, r: Range<u64>, shift: u64) -> Option<usize> {
    if r.start >= r.end {
        return None;
    }
    let idx = ranges.len();
    ranges.push(r.start.saturating_add(shift)..r.end.saturating_add(shift));
    Some(idx)
}
