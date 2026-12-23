//! Coalesced `ObjectStore::get_range` / `get_ranges` partial `.wtl` reader and metadata cache
//! backing [`LruSuperTileCache`].
//!
//! For remote `.wtl` Super-Tiles larger than [`PARTIAL_FETCH_MIN_TILE_BYTES`] carrying
//! [`warptile_stripe::FLAG_SECTION_SUBTOC`], single-locus queries avoid downloading the entire
//! `.wtl` object by fetching and caching:
//! 1. the tile prefix (`TilePrefixIndex`: 64-byte header, `WTOC`, `SoA` allele directory, and
//!    section directory),
//! 2. per-section `WSEC` Sub-TOC (`32 B`) + coalesced `(header_prefix, sites_dir, tail)` ranges,
//! 3. a single coalesced `get_ranges` call for ONLY the `4 kb` `WBS2` callability sub-block and
//!    the `< 32 KiB` rare mini-block (or common block) covering the queried locus.

use std::ops::Range;
use std::sync::Arc;

use bytes::Bytes;
use warptile_core::{CoreError, WindowId};
use warptile_stripe::{
    CascadeConfig, CascadeCounts, CascadeResult, LocusQuery as StripeLocusQuery,
    PrefixParseOutcome, SECTION_SUBTOC_LEN_U32, SectionDirEntry, SectionLeafBytes, SectionSubToc,
    SiteBlockKind, TilePrefixIndex, eval_locus_counts_from_leaf_bytes, eval_locus_from_leaf_bytes,
    parse_tile_prefix, plan_locus_leaf_ranges, plan_section_dir_ranges, wstp_dir_required_range,
};

use crate::manifest::StripeStateRef;
use crate::tile_cache::LruSuperTileCache;

/// Initial prefix prefetch size (`64 KiB`) for `parse_tile_prefix`.
const INITIAL_PREFIX_FETCH_BYTES: u64 = 64 * 1024;
/// Minimum `.wtl` object size (`96 KiB`) below which a single full `GET` is cheaper than ranges.
pub(crate) const PARTIAL_FETCH_MIN_TILE_BYTES: u64 = 96 * 1024;

/// Cached parsed [`TilePrefixIndex`] plus the initial `0..min(64 KiB, byte_len)` prefetch buffer
/// so subsequent sub-TOC / directory / leaf ranges falling inside the initial prefetch are served
/// zero-copy without issuing duplicate remote `GetRange` calls.
#[derive(Debug, Clone)]
pub(crate) struct CachedTilePrefix {
    pub(crate) index: Arc<TilePrefixIndex>,
    pub(crate) initial_bytes: Bytes,
}

/// Cached per-section metadata fetched via `GetRange` for one `(object_key, stripe, modality)`.
#[derive(Debug, Clone)]
pub(crate) struct CachedSectionMeta {
    pub(crate) subtoc: SectionSubToc,
    pub(crate) header_prefix: Bytes,
    pub(crate) wstp_dir: Bytes,
    pub(crate) tail: Bytes,
}

fn section_meta_cache_key(object_key: &str, entry: &SectionDirEntry) -> String {
    format!("{object_key}:{}:{}", entry.stripe.0, entry.modality.as_u8())
}

struct LeafPlanSlot {
    wbsi_slot: Option<usize>,
    site_slot: Option<(SiteBlockKind, usize)>,
}

struct PartialLeafFetch {
    window: WindowId,
    pos: u32,
    allele_idx: u32,
    metas: Vec<Arc<CachedSectionMeta>>,
    wbsi_bytes: Vec<Bytes>,
    site_blocks: Vec<Option<(SiteBlockKind, Bytes)>>,
}

impl LruSuperTileCache {
    /// Fetches `ranges`, reusing any prefix bytes already present in `prefetch` (`0..prefetch.len()`)
    /// zero-copy (including ranges that straddle the prefetch boundary) and issuing a single
    /// coalesced `GetRange` / `GetRanges` call only for the uncached suffix bytes.
    pub(crate) fn fetch_ranges_with_prefetch(
        &self,
        object_key: &str,
        ranges: Vec<Range<u64>>,
        prefetch: &Bytes,
    ) -> Result<Vec<Bytes>, CoreError> {
        let prefetch_len = u64::try_from(prefetch.len()).unwrap_or(0);
        let mut results: Vec<Option<Bytes>> = vec![None; ranges.len()];
        let mut remote_ranges: Vec<Range<u64>> = Vec::new();
        let mut remote_slots: Vec<(usize, Option<Bytes>)> = Vec::new();

        for (i, range) in ranges.into_iter().enumerate() {
            if range.end <= prefetch_len
                && let (Ok(s), Ok(e)) = (usize::try_from(range.start), usize::try_from(range.end))
                && s <= e
                && e <= prefetch.len()
            {
                if let Some(slot) = results.get_mut(i) {
                    *slot = Some(prefetch.slice(s..e));
                }
            } else if range.start < prefetch_len
                && range.end > prefetch_len
                && let Ok(s) = usize::try_from(range.start)
                && s < prefetch.len()
            {
                let head = prefetch.slice(s..prefetch.len());
                remote_ranges.push(prefetch_len..range.end);
                remote_slots.push((i, Some(head)));
            } else {
                remote_ranges.push(range);
                remote_slots.push((i, None));
            }
        }
        if !remote_ranges.is_empty() {
            let fetched = self.fetch_ranges_tracked(object_key, remote_ranges)?;
            for ((slot_idx, head), chunk) in remote_slots.into_iter().zip(fetched) {
                let combined = match head {
                    Some(prefix_head) => {
                        let mut buf =
                            Vec::with_capacity(prefix_head.len().saturating_add(chunk.len()));
                        buf.extend_from_slice(&prefix_head);
                        buf.extend_from_slice(&chunk);
                        Bytes::from(buf)
                    }
                    None => chunk,
                };
                if let Some(slot) = results.get_mut(slot_idx) {
                    *slot = Some(combined);
                }
            }
        }
        Ok(results.into_iter().map(Option::unwrap_or_default).collect())
    }

    /// Returns the cached [`CachedTilePrefix`] for `state_ref`, or fetches the tile prefix via
    /// `get_range` (`0..min(64 KiB, byte_len)`, extending to `required_len` if needed).
    pub(crate) fn get_or_fetch_prefix(
        &self,
        state_ref: &StripeStateRef,
    ) -> Result<Arc<CachedTilePrefix>, CoreError> {
        if let Ok(mut guard) = self.prefix_cache.lock()
            && let Some(hit) = guard.get(&state_ref.object_key)
        {
            return Ok(hit);
        }
        let initial_end = INITIAL_PREFIX_FETCH_BYTES.min(state_ref.byte_len);
        let first = self.fetch_range_tracked(&state_ref.object_key, 0..initial_end)?;
        let (parsed, initial_bytes) = match parse_tile_prefix(&first, state_ref.byte_len)? {
            PrefixParseOutcome::Ready(idx) => (idx, first),
            PrefixParseOutcome::NeedMoreBytes { required_len } => {
                if required_len > state_ref.byte_len {
                    return Err(CoreError::Codec(format!(
                        "tile prefix required_len {required_len} exceeds byte_len {}",
                        state_ref.byte_len
                    )));
                }
                let rest =
                    self.fetch_range_tracked(&state_ref.object_key, initial_end..required_len)?;
                let mut combined = Vec::with_capacity(first.len().saturating_add(rest.len()));
                combined.extend_from_slice(&first);
                combined.extend_from_slice(&rest);
                let idx = match parse_tile_prefix(&combined, state_ref.byte_len)? {
                    PrefixParseOutcome::Ready(idx) => idx,
                    PrefixParseOutcome::NeedMoreBytes { required_len: next } => {
                        return Err(CoreError::Codec(format!(
                            "tile prefix still incomplete after fetching {required_len} (need {next})"
                        )));
                    }
                };
                (idx, Bytes::new())
            }
        };
        let arc = Arc::new(CachedTilePrefix {
            index: Arc::new(parsed),
            initial_bytes,
        });
        if let Ok(mut guard) = self.prefix_cache.lock() {
            guard.insert(state_ref.object_key.clone(), Arc::clone(&arc));
        }
        Ok(arc)
    }

    /// Loads or fetches [`CachedSectionMeta`] for each entry in `entries`, coalescing uncached
    /// `SectionSubToc` (32 B) and `(header_prefix, sites_dir, tail)` ranges into minimal
    /// `ObjectStore::get_ranges` round trips (reusing `prefetch` zero-copy when in range).
    pub(crate) fn get_or_fetch_section_metas(
        &self,
        object_key: &str,
        entries: &[SectionDirEntry],
        prefetch: &Bytes,
    ) -> Result<Vec<Arc<CachedSectionMeta>>, CoreError> {
        let mut results: Vec<Option<Arc<CachedSectionMeta>>> = vec![None; entries.len()];
        let mut missed: Vec<(usize, SectionDirEntry, String)> = Vec::new();
        {
            if let Ok(mut guard) = self.section_meta_cache.lock() {
                for (i, &entry) in entries.iter().enumerate() {
                    let key = section_meta_cache_key(object_key, &entry);
                    if let Some(hit) = guard.get(&key) {
                        if let Some(slot) = results.get_mut(i) {
                            *slot = Some(hit);
                        }
                    } else {
                        missed.push((i, entry, key));
                    }
                }
            }
        }
        if missed.is_empty() {
            return Ok(results.into_iter().flatten().collect());
        }

        // Round-trip A: coalesce all 32-byte WSEC sub-TOCs across missed sections.
        let subtoc_ranges: Vec<Range<u64>> = missed
            .iter()
            .map(|(_, e, _)| {
                let start = u64::from(e.file_offset);
                start..start.saturating_add(u64::from(SECTION_SUBTOC_LEN_U32))
            })
            .collect();
        let subtoc_chunks = self.fetch_ranges_with_prefetch(object_key, subtoc_ranges, prefetch)?;
        let mut subtocs = Vec::with_capacity(missed.len());
        let mut dir_ranges = Vec::with_capacity(missed.len().saturating_mul(3));
        let mut dir_slots: Vec<(Option<usize>, Option<usize>, Option<usize>)> =
            Vec::with_capacity(missed.len());

        for ((_, entry, _), raw) in missed.iter().zip(subtoc_chunks.iter()) {
            let subtoc = SectionSubToc::parse(raw)?;
            let planned = plan_section_dir_ranges(u64::from(entry.file_offset), &subtoc);
            let h_slot = push_non_empty(&mut dir_ranges, planned.header_prefix);
            let s_slot = push_non_empty(&mut dir_ranges, planned.sites_dir);
            let t_slot = push_non_empty(&mut dir_ranges, planned.tail);
            dir_slots.push((h_slot, s_slot, t_slot));
            subtocs.push(subtoc);
        }

        // Round-trip B: coalesce header_prefix, sites_dir, and tail across missed sections.
        let dir_chunks = self.fetch_ranges_with_prefetch(object_key, dir_ranges, prefetch)?;
        let mut wstp_dirs: Vec<Bytes> = Vec::with_capacity(missed.len());
        let mut wide_ranges: Vec<Range<u64>> = Vec::new();
        let mut wide_targets: Vec<usize> = Vec::new();

        for (m_idx, ((_, entry, _), (&subtoc, &(_, s_slot, _)))) in missed
            .iter()
            .zip(subtocs.iter().zip(dir_slots.iter()))
            .enumerate()
        {
            let s_bytes = s_slot
                .and_then(|idx| dir_chunks.get(idx).cloned())
                .unwrap_or_default();
            if let Some(wider) =
                wstp_dir_required_range(u64::from(entry.file_offset), &subtoc, &s_bytes)?
            {
                wide_ranges.push(wider);
                wide_targets.push(m_idx);
            }
            wstp_dirs.push(s_bytes);
        }

        // Rare round-trip B2: extend WSTP split directory if > 16 KiB.
        if !wide_ranges.is_empty() {
            let wide_chunks = self.fetch_ranges_with_prefetch(object_key, wide_ranges, prefetch)?;
            for (m_idx, chunk) in wide_targets.into_iter().zip(wide_chunks) {
                if let Some(slot) = wstp_dirs.get_mut(m_idx) {
                    *slot = chunk;
                }
            }
        }

        if let Ok(mut guard) = self.section_meta_cache.lock() {
            for (m_idx, (out_idx, _, cache_key)) in missed.into_iter().enumerate() {
                let (Some(&subtoc), Some(&(h_slot, _, t_slot)), Some(wstp_dir)) = (
                    subtocs.get(m_idx),
                    dir_slots.get(m_idx),
                    wstp_dirs.get(m_idx).cloned(),
                ) else {
                    continue;
                };
                let header_prefix = h_slot
                    .and_then(|idx| dir_chunks.get(idx).cloned())
                    .unwrap_or_default();
                let tail = t_slot
                    .and_then(|idx| dir_chunks.get(idx).cloned())
                    .unwrap_or_default();
                let meta = Arc::new(CachedSectionMeta {
                    subtoc,
                    header_prefix,
                    wstp_dir,
                    tail,
                });
                guard.insert(cache_key, Arc::clone(&meta));
                if let Some(slot) = results.get_mut(out_idx) {
                    *slot = Some(meta);
                }
            }
        }
        Ok(results.into_iter().flatten().collect())
    }

    fn fetch_partial_leaf_bytes(
        &self,
        state_ref: &StripeStateRef,
        cached_prefix: &CachedTilePrefix,
        query: &StripeLocusQuery<'_>,
    ) -> Result<PartialLeafFetch, CoreError> {
        let prefix = &cached_prefix.index;
        let prefetch = &cached_prefix.initial_bytes;
        if query.stripe.stripe_group() != prefix.header().stripe_group {
            return Err(CoreError::Codec(format!(
                "stripe {} outside Super-Tile group",
                query.stripe.0
            )));
        }
        let allele_idx = prefix
            .allele_index(&query.allele_uid)
            .ok_or_else(|| CoreError::NotFound("allele not indexed in Super-Tile".to_owned()))?;
        let pos = prefix
            .allele_pos(allele_idx)
            .ok_or_else(|| CoreError::NotFound("allele directory entry".to_owned()))?;
        let entries = prefix.section_entries_for_stripe(query.stripe)?;
        let metas = self.get_or_fetch_section_metas(&state_ref.object_key, &entries, prefetch)?;

        let mut leaf_ranges: Vec<Range<u64>> = Vec::with_capacity(entries.len().saturating_mul(2));
        let mut plan_slots: Vec<LeafPlanSlot> = Vec::with_capacity(entries.len());

        for (entry, meta) in entries.iter().zip(metas.iter()) {
            let plan = plan_locus_leaf_ranges(
                u64::from(entry.file_offset),
                &meta.subtoc,
                &meta.header_prefix,
                &meta.wstp_dir,
                pos,
                allele_idx,
            )?;
            let wbsi_slot = plan
                .wbsi_subblock
                .and_then(|w| push_non_empty(&mut leaf_ranges, w.range));
            let site_slot = plan.site_block.and_then(|sb| {
                push_non_empty(&mut leaf_ranges, sb.range).map(|idx| (sb.kind, idx))
            });
            plan_slots.push(LeafPlanSlot {
                wbsi_slot,
                site_slot,
            });
        }

        let fetched =
            self.fetch_ranges_with_prefetch(&state_ref.object_key, leaf_ranges, prefetch)?;
        let mut wbsi_bytes = Vec::with_capacity(metas.len());
        let mut site_blocks: Vec<Option<(SiteBlockKind, Bytes)>> = Vec::with_capacity(metas.len());
        let mut rare_fallback_ranges: Vec<Range<u64>> = Vec::new();
        let mut rare_fallback_targets: Vec<usize> = Vec::new();

        for (sec_idx, slot) in plan_slots.into_iter().enumerate() {
            let wb = slot
                .wbsi_slot
                .and_then(|idx| fetched.get(idx).cloned())
                .unwrap_or_default();
            let sb = slot
                .site_slot
                .and_then(|(kind, idx)| fetched.get(idx).cloned().map(|b| (kind, b)));
            // If Common block span overlapped a Rare allele_idx, check if the allele actually
            // exists in the Common block; if not, schedule a fallback fetch of its Rare mini-block.
            let needs_rare_fallback = matches!(sb, Some((SiteBlockKind::Common, ref bytes)) if !common_block_contains_allele(bytes, allele_idx)?);
            if needs_rare_fallback
                && let (Some(entry), Some(meta)) = (entries.get(sec_idx), metas.get(sec_idx))
                && let Some(rare_range) = plan_rare_block_range_from_wstp_dir(
                    u64::from(entry.file_offset),
                    &meta.subtoc,
                    &meta.wstp_dir,
                    allele_idx,
                )?
            {
                rare_fallback_ranges.push(rare_range);
                rare_fallback_targets.push(sec_idx);
            }
            wbsi_bytes.push(wb);
            site_blocks.push(sb);
        }

        if !rare_fallback_ranges.is_empty() {
            let rare_chunks = self.fetch_ranges_with_prefetch(
                &state_ref.object_key,
                rare_fallback_ranges,
                prefetch,
            )?;
            for (sec_idx, chunk) in rare_fallback_targets.into_iter().zip(rare_chunks) {
                if let Some(slot) = site_blocks.get_mut(sec_idx) {
                    *slot = Some((SiteBlockKind::Rare, chunk));
                }
            }
        }

        Ok(PartialLeafFetch {
            window: prefix.window(),
            pos,
            allele_idx,
            metas,
            wbsi_bytes,
            site_blocks,
        })
    }

    /// Evaluates scalar [`CascadeCounts`] for a single locus via coalesced `GetRange` partial
    /// reads, falling back transparently to a cached or full [`warptile_stripe::SuperTileView`]
    /// when the full tile is already cached, smaller than `96 KiB`, or lacks `FLAG_SECTION_SUBTOC`.
    ///
    /// # Errors
    /// Returns storage, prefix/sub-TOC decoding, or [`CoreError::NotFound`] errors.
    pub fn query_locus_counts_partial(
        &self,
        state_ref: &StripeStateRef,
        query: &StripeLocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeCounts, CoreError> {
        if let Some(view) = self.get_cached_view(&state_ref.object_key) {
            return view.query_locus_counts(query, config);
        }
        if state_ref.byte_len <= PARTIAL_FETCH_MIN_TILE_BYTES {
            let view = self.get_or_load_view(state_ref)?;
            return view.query_locus_counts(query, config);
        }
        let cached_prefix = self.get_or_fetch_prefix(state_ref)?;
        if !cached_prefix.index.has_section_subtoc() {
            let view = self.get_or_load_view(state_ref)?;
            return view.query_locus_counts(query, config);
        }
        let leaf = self.fetch_partial_leaf_bytes(state_ref, &cached_prefix, query)?;
        let sections: Vec<SectionLeafBytes<'_>> = build_leaf_slices(&leaf);
        eval_locus_counts_from_leaf_bytes(
            leaf.window,
            query.stripe,
            leaf.pos,
            leaf.allele_idx,
            query.min_band,
            query.active_mask,
            config,
            &sections,
        )
    }

    /// Evaluates both [`CascadeCounts`] and full [`CascadeResult`] for a single locus via
    /// coalesced `GetRange` partial reads, falling back transparently to a cached or full
    /// [`warptile_stripe::SuperTileView`] when appropriate.
    ///
    /// # Errors
    /// Returns storage, prefix/sub-TOC decoding, or [`CoreError::NotFound`] errors.
    pub fn query_locus_partial(
        &self,
        state_ref: &StripeStateRef,
        query: &StripeLocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<(CascadeCounts, CascadeResult), CoreError> {
        if let Some(view) = self.get_cached_view(&state_ref.object_key) {
            let counts = view.query_locus_counts(query, config)?;
            let result = view.query_locus_an(query, config)?;
            return Ok((counts, result));
        }
        if state_ref.byte_len <= PARTIAL_FETCH_MIN_TILE_BYTES {
            let view = self.get_or_load_view(state_ref)?;
            let counts = view.query_locus_counts(query, config)?;
            let result = view.query_locus_an(query, config)?;
            return Ok((counts, result));
        }
        let cached_prefix = self.get_or_fetch_prefix(state_ref)?;
        if !cached_prefix.index.has_section_subtoc() {
            let view = self.get_or_load_view(state_ref)?;
            let counts = view.query_locus_counts(query, config)?;
            let result = view.query_locus_an(query, config)?;
            return Ok((counts, result));
        }
        let leaf = self.fetch_partial_leaf_bytes(state_ref, &cached_prefix, query)?;
        let sections: Vec<SectionLeafBytes<'_>> = build_leaf_slices(&leaf);
        eval_locus_from_leaf_bytes(
            leaf.window,
            query.stripe,
            leaf.pos,
            leaf.allele_idx,
            query.min_band,
            query.active_mask,
            config,
            &sections,
        )
    }
}

fn push_non_empty(ranges: &mut Vec<Range<u64>>, range: Range<u64>) -> Option<usize> {
    if range.start >= range.end {
        return None;
    }
    let idx = ranges.len();
    ranges.push(range);
    Some(idx)
}

fn build_leaf_slices(leaf: &PartialLeafFetch) -> Vec<SectionLeafBytes<'_>> {
    leaf.metas
        .iter()
        .zip(leaf.wbsi_bytes.iter())
        .zip(leaf.site_blocks.iter())
        .map(|((meta, wb), sb)| SectionLeafBytes {
            subtoc: meta.subtoc,
            header_prefix: meta.header_prefix.as_ref(),
            wbsi_subblock: wb.as_ref(),
            site_block: sb.as_ref().map(|(k, b)| (*k, b.as_ref())),
            tail: meta.tail.as_ref(),
        })
        .collect()
}

/// Returns `true` if a decoded `WCMP` Common block contains `allele_idx`.
pub(crate) fn common_block_contains_allele(
    block_bytes: &[u8],
    allele_idx: u32,
) -> Result<bool, CoreError> {
    let block = warptile_codec::CommonPlaneBlock::decode_wire(block_bytes)?;
    Ok(block.site(allele_idx).is_some())
}

/// Locates the exact file byte range of the Rare mini-block covering `allele_idx` from a cached
/// `WSTP` `FLAG_SPLIT_DIR` directory prefix (used when a Common block's `[first, last]` span
/// overlaps an interleaved Rare `allele_idx`).
pub(crate) fn plan_rare_block_range_from_wstp_dir(
    section_file_offset: u64,
    subtoc: &SectionSubToc,
    wstp_dir_bytes: &[u8],
    allele_idx: u32,
) -> Result<Option<Range<u64>>, CoreError> {
    use warptile_core::wire::WireCursor;

    let Some(wstp_prefix) = wstp_dir_bytes.get(4..) else {
        return Ok(None);
    };
    let mut cur = WireCursor::new(wstp_prefix);
    if cur.read_array::<4>()? != *b"WSTP" {
        return Ok(None);
    }
    let flags = cur.read_u8()?;
    if flags & 0x02 == 0 {
        return Ok(None);
    }
    let dir_len = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "WSTP split dir length",
    })?;
    let dir_bytes = cur.read_slice(dir_len)?;
    let payload_base = 9_u64.saturating_add(u64::try_from(dir_len).unwrap_or(0));

    let mut dcur = WireCursor::new(dir_bytes);
    if flags & 0x01 == 0 {
        let ord_count =
            usize::try_from(dcur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "WSTP site order count",
            })?;
        let _ = dcur.read_slice(ord_count.saturating_mul(4))?;
    }
    let empty_count =
        usize::try_from(dcur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "WSTP empty site count",
        })?;
    let _ = dcur.read_slice(empty_count.saturating_mul(4))?;
    let common_blocks =
        usize::try_from(dcur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "WSTP common block count",
        })?;
    let _ = dcur.read_slice(common_blocks.saturating_mul(16))?;
    let common_payload_len = u64::from(dcur.read_u32()?);

    let rare_count = usize::try_from(dcur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "WSTP rare site count",
    })?;
    if rare_count == 0 {
        return Ok(None);
    }
    let _ = dcur.read_slice(rare_count.div_ceil(8))?;
    let rb_count = usize::try_from(dcur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "WSTP rare mini-block count",
    })?;
    let mut rare_dir = Vec::with_capacity(rb_count);
    for _ in 0..rb_count {
        rare_dir.push((
            dcur.read_u32()?,
            dcur.read_u32()?,
            dcur.read_u32()?,
            dcur.read_u32()?,
        ));
    }
    let r_idx = rare_dir.partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = rare_dir.get(r_idx)
        && first <= allele_idx
    {
        let wstp_base = section_file_offset
            .saturating_add(u64::from(subtoc.sites_off))
            .saturating_add(4);
        let start = wstp_base
            .saturating_add(payload_base)
            .saturating_add(common_payload_len)
            .saturating_add(u64::from(off));
        return Ok(Some(start..start.saturating_add(u64::from(len))));
    }
    Ok(None)
}
