//! Section Sub-TOC (`WSEC`) and pure byte-range `GetRange` partial-read planner for `.wtl`
//! Super-Tiles on remote object storage (zero `object_store` dependency).
//!
//! Enables single-locus queries over multi-megabyte `.wtl` files in three bounded byte-range
//! round trips:
//! 1. [`parse_tile_prefix`] parses the 64-byte header, 32-byte `WTOC`, `SoA` allele directory,
//!    and fixed-stride section directory into [`TilePrefixIndex`].
//! 2. [`SectionSubToc::parse`] + [`plan_section_dir_ranges`] locate the section header + `WBS2`
//!    header, the `WSTP` split Common/Rare directories, and the section tail.
//! 3. [`plan_locus_leaf_ranges`] returns the exact `Range<u64>` of the single `4 kb` `WBS2`
//!    sub-block and the single `< 32 KiB` rare mini-block (or common block);
//!    [`eval_locus_from_leaf_bytes`] evaluates the register-fused `ANDNOT` cascade identically to
//!    [`crate::SuperTileView`].

use std::ops::Range;

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::callability::{SUBBLOCKS_PER_WINDOW, window_offset_of};
use crate::planes_wire::{
    ParsedWstpDir, parse_wstp_split_dir_prefix, split_dir_header_len, uses_legacy_gq,
};
use crate::wirefmt::to_usize;

pub use crate::matmul::{decode_wsyl_site_posting, wsyl_block_contains_allele};
pub use crate::range_read_eval::{
    SectionLeafBytes, eval_locus_counts_from_leaf_bytes, eval_locus_from_leaf_bytes,
};
pub use crate::range_read_prefix::{PrefixParseOutcome, TilePrefixIndex, parse_tile_prefix};

/// 4-byte magic tag of the fixed 32-byte per-section Sub-TOC.
pub const SECTION_SUBTOC_TAG: [u8; 4] = *b"WSEC";
/// Fixed wire length of [`SectionSubToc`] in bytes (`32 B`).
pub const SECTION_SUBTOC_LEN: usize = 32;
/// Fixed wire length of [`SectionSubToc`] as `u32`.
pub const SECTION_SUBTOC_LEN_U32: u32 = 32;
/// Current [`SectionSubToc`] wire format version.
pub const SECTION_SUBTOC_VERSION: u8 = 1;

/// Maximum possible `WBS2` header bytes (`window + len + tag + active_bmp <= 8208 B + mask + 16*u32`).
const WBSI_HEADER_PREFETCH_BYTES: u64 = 9 * 1024;
/// Default prefetch cap for the `WSTP` split Common/Rare directories (`16 KiB`).
const WSTP_DIR_PREFETCH_BYTES: u64 = 16 * 1024;

/// Fixed 32-byte `WSEC` Sub-TOC prepended to every [`crate::ModalitySection`] payload when
/// [`crate::FLAG_SECTION_SUBTOC`] is set in [`crate::SuperTileHeader::flags`].
///
/// All offsets are relative to byte `0` of the section payload (the start of `WSEC`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SectionSubToc {
    /// Sub-TOC wire version (`1`).
    pub version: u8,
    /// Relative byte offset of the `CallabilityPlane` (`window | u32_len(WBS2/WBSI)`).
    pub callability_off: u32,
    /// Byte length of the serialized `CallabilityPlane`.
    pub callability_len: u32,
    /// Relative byte offset of the `u32`-length-prefixed `WSTP` site plane payload.
    pub sites_off: u32,
    /// Byte length of the `u32`-length-prefixed `WSTP` site plane payload.
    pub sites_len: u32,
    /// Relative byte offset of the section tail (`spanning_deletions`, `stars`, `ploidy`, ...).
    pub tail_off: u32,
    /// Byte length of the section tail.
    pub tail_len: u32,
}

impl SectionSubToc {
    /// Parses and validates a 32-byte `WSEC` Sub-TOC from the start of `bytes`.
    ///
    /// # Errors
    /// Returns wire, magic, version, reserved-byte, or offset-contiguity errors.
    pub fn parse(bytes: &[u8]) -> Result<Self, CoreError> {
        let head = bytes.get(..SECTION_SUBTOC_LEN).ok_or(CoreError::WireEof {
            needed: SECTION_SUBTOC_LEN,
            remaining: bytes.len(),
        })?;
        let mut cur = WireCursor::new(head);
        if cur.read_array::<4>()? != SECTION_SUBTOC_TAG {
            return Err(CoreError::Codec("missing WSEC section sub-TOC".to_owned()));
        }
        let version = cur.read_u8()?;
        if version != SECTION_SUBTOC_VERSION {
            return Err(CoreError::Codec(format!(
                "unsupported WSEC version {version}"
            )));
        }
        if cur.read_array::<3>()? != [0_u8; 3] {
            return Err(CoreError::Codec(
                "non-zero reserved bytes in WSEC sub-TOC".to_owned(),
            ));
        }
        let subtoc = Self {
            version,
            callability_off: cur.read_u32()?,
            callability_len: cur.read_u32()?,
            sites_off: cur.read_u32()?,
            sites_len: cur.read_u32()?,
            tail_off: cur.read_u32()?,
            tail_len: cur.read_u32()?,
        };
        if subtoc.callability_off < SECTION_SUBTOC_LEN_U32 {
            return Err(CoreError::Codec(
                "WSEC callability_off overlaps sub-TOC".to_owned(),
            ));
        }
        let cal_end = subtoc
            .callability_off
            .checked_add(subtoc.callability_len)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSEC callability end",
            })?;
        if cal_end != subtoc.sites_off {
            return Err(CoreError::Codec(
                "WSEC sites_off not contiguous with callability".to_owned(),
            ));
        }
        let sites_end =
            subtoc
                .sites_off
                .checked_add(subtoc.sites_len)
                .ok_or(CoreError::IntegerOverflow {
                    context: "WSEC sites end",
                })?;
        if sites_end != subtoc.tail_off {
            return Err(CoreError::Codec(
                "WSEC tail_off not contiguous with sites".to_owned(),
            ));
        }
        let _ = subtoc
            .tail_off
            .checked_add(subtoc.tail_len)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSEC tail end",
            })?;
        Ok(subtoc)
    }

    /// Encodes this Sub-TOC into exactly 32 wire bytes.
    #[must_use]
    pub fn encode(&self) -> [u8; SECTION_SUBTOC_LEN] {
        let mut w = WireWriter::with_capacity(SECTION_SUBTOC_LEN);
        w.write_raw(&SECTION_SUBTOC_TAG);
        w.write_u8(self.version);
        w.write_raw(&[0_u8; 3]);
        w.write_u32(self.callability_off);
        w.write_u32(self.callability_len);
        w.write_u32(self.sites_off);
        w.write_u32(self.sites_len);
        w.write_u32(self.tail_off);
        w.write_u32(self.tail_len);
        let mut out = [0_u8; SECTION_SUBTOC_LEN];
        out.copy_from_slice(w.as_slice());
        out
    }

    /// Total byte length of the section payload described by this Sub-TOC. A phase block may follow.
    #[must_use]
    pub const fn section_byte_len(&self) -> u64 {
        (self.tail_off as u64) + (self.tail_len as u64)
    }
}

/// Validates and strips the 32-byte `WSEC` prefix when `has_subtoc` is `true`. Returns the
/// legacy-compatible section body starting at `stripe: u32`, and the bytes behind the payload,
/// which only sections of tiles with phase (`has_phase`) may have.
pub(crate) fn split_section_subtoc(
    slice: &[u8],
    has_subtoc: bool,
    has_phase: bool,
) -> Result<(&[u8], &[u8]), CoreError> {
    if !has_subtoc {
        return Ok((slice, &[]));
    }
    let subtoc = SectionSubToc::parse(slice)?;
    let payload = usize::try_from(subtoc.section_byte_len())
        .ok()
        .and_then(|len| slice.split_at_checked(len))
        .filter(|(_, rest)| has_phase || rest.is_empty());
    let Some((payload, rest)) = payload else {
        return Err(CoreError::Codec(
            "WSEC section byte length mismatch".to_owned(),
        ));
    };
    let body = payload
        .get(SECTION_SUBTOC_LEN..)
        .ok_or_else(|| CoreError::Codec("truncated WSEC section payload".to_owned()))?;
    Ok((body, rest))
}

/// File byte ranges planned for round-trip 2 of a single-section partial read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SectionDirRanges {
    /// Section header (`stripe`, `modality`, `scope`, `site_qc_fail`, `targeted`) plus the
    /// `WBS2`/`WBSI` header (active bitmap, mask, and sub-block length table).
    pub header_prefix: Range<u64>,
    /// `WSTP` sites header plus Common and Rare block directories.
    pub sites_dir: Range<u64>,
    /// Section tail (`spanning_deletions`, `stars`, `ploidy`, and trailing witness metadata).
    pub tail: Range<u64>,
}

/// Plans the three metadata/directory file byte ranges for a section given its `file_offset` and
/// parsed 32-byte [`SectionSubToc`].
#[must_use]
pub fn plan_section_dir_ranges(
    section_file_offset: u64,
    subtoc: &SectionSubToc,
) -> SectionDirRanges {
    let header_start = section_file_offset.saturating_add(u64::from(SECTION_SUBTOC_LEN_U32));
    let wbsi_prefetch = u64::from(subtoc.callability_len).min(WBSI_HEADER_PREFETCH_BYTES);
    let header_end = section_file_offset
        .saturating_add(u64::from(subtoc.callability_off))
        .saturating_add(wbsi_prefetch);

    let sites_start = section_file_offset.saturating_add(u64::from(subtoc.sites_off));
    let sites_prefetch = u64::from(subtoc.sites_len).min(WSTP_DIR_PREFETCH_BYTES);
    let sites_end = sites_start.saturating_add(sites_prefetch);

    let tail_start = section_file_offset.saturating_add(u64::from(subtoc.tail_off));
    let tail_end = tail_start.saturating_add(u64::from(subtoc.tail_len));

    SectionDirRanges {
        header_prefix: header_start..header_end,
        sites_dir: sites_start..sites_end,
        tail: tail_start..tail_end,
    }
}

/// Checks if a prefetched `sites_dir` slice from [`SectionDirRanges::sites_dir`] already contains
/// the full `WSTP` split directory, returning `Some(exact_range)` if a wider range is needed.
///
/// # Errors
/// Returns wire or codec errors if the `WSTP` header is malformed.
pub fn wstp_dir_required_range(
    section_file_offset: u64,
    subtoc: &SectionSubToc,
    wstp_dir_bytes: &[u8],
) -> Result<Option<Range<u64>>, CoreError> {
    let payload = wstp_dir_bytes.get(4..).ok_or(CoreError::WireEof {
        needed: 13,
        remaining: wstp_dir_bytes.len(),
    })?;
    let Some(dir_total) = split_dir_header_len(payload)? else {
        let start = section_file_offset.saturating_add(u64::from(subtoc.sites_off));
        let end = start.saturating_add(u64::from(subtoc.sites_len));
        return Ok(
            (wstp_dir_bytes.len() < to_usize(subtoc.sites_len, "sites len")?).then_some(start..end),
        );
    };
    let needed = 4_usize
        .checked_add(dir_total)
        .ok_or(CoreError::IntegerOverflow {
            context: "WSTP directory bytes",
        })?;
    if wstp_dir_bytes.len() >= needed {
        Ok(None)
    } else {
        let start = section_file_offset.saturating_add(u64::from(subtoc.sites_off));
        let end = start.saturating_add(u64::try_from(needed).unwrap_or(u64::MAX));
        Ok(Some(start..end))
    }
}

/// Kind of site-plane leaf block referenced by [`SiteBlockRange`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SiteBlockKind {
    /// `32`-site `WCMP` Common-plane block (`k_stripe >= 512`).
    Common,
    /// `64`-site `WSYL` biological haplotype syllable block.
    Wsyl,
    /// `< 32 KiB` columnar v2 Rare-plane mini-block (`k_stripe < 512`).
    Rare,
    /// Like [`Self::Rare`], from a tile that stores `GQ` on the legacy linear scale: apply
    /// [`warptile_codec::RareSiteEntry::into_legacy_gq`] after decoding.
    RareLegacyGq,
}

/// Exact file byte range of the single `4 kb` `WBS2` callability sub-block covering a locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WbsiSubblockRange {
    /// Sub-block index (`0..16`).
    pub subblock_idx: usize,
    /// Exact file byte range of the sub-block body.
    pub range: Range<u64>,
}

/// Exact file byte range of the single site-plane block (Common or Rare) covering an allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteBlockRange {
    /// Block codec kind.
    pub kind: SiteBlockKind,
    /// Exact file byte range of the block payload.
    pub range: Range<u64>,
}

/// Exact leaf `GetRange` plan produced by [`plan_locus_leaf_ranges`] for one section and locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocusLeafPlan {
    /// Single `4 kb` `WBS2` sub-block covering `pos_0based` (`None` if out of scope or inactive).
    pub wbsi_subblock: Option<WbsiSubblockRange>,
    /// Single `< 32 KiB` rare mini-block or common block covering `allele_idx` (`None` if absent).
    pub site_block: Option<SiteBlockRange>,
}

/// Plans the exact leaf file byte ranges for the single `4 kb` `WBS2` sub-block covering
/// `pos_0based` and the single Rare mini-block or Common block covering `allele_idx`.
///
/// `wbsi_header_bytes` is the slice fetched from [`SectionDirRanges::header_prefix`], and
/// `wstp_dir_bytes` is the slice fetched from [`SectionDirRanges::sites_dir`].
///
/// # Errors
/// Returns wire, interval, or codec errors on malformed headers or out-of-window positions.
pub fn plan_locus_leaf_ranges(
    section_file_offset: u64,
    subtoc: &SectionSubToc,
    wbsi_header_bytes: &[u8],
    wstp_dir_bytes: &[u8],
    pos_0based: u32,
    allele_idx: u32,
) -> Result<LocusLeafPlan, CoreError> {
    let cal_rel = to_usize(
        subtoc
            .callability_off
            .checked_sub(SECTION_SUBTOC_LEN_U32)
            .ok_or_else(|| CoreError::Codec("invalid WSEC callability_off".to_owned()))?,
        "callability relative offset",
    )?;
    let cal_slice = wbsi_header_bytes.get(cal_rel..).ok_or(CoreError::WireEof {
        needed: cal_rel + 10,
        remaining: wbsi_header_bytes.len(),
    })?;
    let wbsi_subblock = plan_wbsi_subblock_range(
        section_file_offset.saturating_add(u64::from(subtoc.callability_off)),
        cal_slice,
        pos_0based,
    )?;
    let site_block = plan_site_block_range(
        section_file_offset.saturating_add(u64::from(subtoc.sites_off)),
        wstp_dir_bytes,
        allele_idx,
    )?;

    Ok(LocusLeafPlan {
        wbsi_subblock,
        site_block,
    })
}

fn plan_wbsi_subblock_range(
    cal_file_off: u64,
    cal_slice: &[u8],
    pos_0based: u32,
) -> Result<Option<WbsiSubblockRange>, CoreError> {
    let mut cur = WireCursor::new(cal_slice);
    let window = crate::wirefmt::read_window(&mut cur)?;
    let offset = window_offset_of(window, pos_0based)?;
    let wbsi_len = cur.read_u32()?;
    if wbsi_len == 0 {
        return Ok(None);
    }
    let tag = cur.read_array::<4>()?;
    if ![*b"WBS2", *b"WBS3", *b"WBS4", *b"WBS5"].contains(&tag) {
        return Err(CoreError::Codec(
            "range planner requires indexed (WBS2 to WBS5) callability header".to_owned(),
        ));
    }
    let active_len =
        usize::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "WBS2 active len",
        })?;
    let active_bytes = cur.read_slice(active_len)?;
    if active_bytes == crate::callability::EMPTY_PORTABLE_ROARING {
        return Ok(None);
    }
    let mask = cur.read_u16()?;
    if mask == 0 {
        return Err(CoreError::Codec(
            "in-scope BSI window without present sub-blocks".to_owned(),
        ));
    }
    let target_idx = usize::from(offset) / 4096;
    if (mask >> target_idx) & 1 == 0 {
        return Ok(None);
    }
    let mut rel_body_off = 0_u64;
    let mut target_len = 0_u64;
    for i in 0..SUBBLOCKS_PER_WINDOW {
        if (mask >> i) & 1 == 1 {
            let len = u64::from(cur.read_u32()?);
            if i < target_idx {
                rel_body_off = rel_body_off.saturating_add(len);
            } else if i == target_idx {
                target_len = len;
            }
        }
    }
    let bodies_start = cal_file_off.saturating_add(u64::try_from(cur.position()).unwrap_or(0));
    let start = bodies_start.saturating_add(rel_body_off);
    let end = start.saturating_add(target_len);
    Ok(Some(WbsiSubblockRange {
        subblock_idx: target_idx,
        range: start..end,
    }))
}

const fn rare_block_kind(parsed: &ParsedWstpDir) -> SiteBlockKind {
    if uses_legacy_gq(parsed.block_zstd) {
        SiteBlockKind::RareLegacyGq
    } else {
        SiteBlockKind::Rare
    }
}

fn plan_site_block_range(
    sites_file_off: u64,
    wstp_dir_bytes: &[u8],
    allele_idx: u32,
) -> Result<Option<SiteBlockRange>, CoreError> {
    let mut cur = WireCursor::new(wstp_dir_bytes);
    let _sites_payload_len = cur.read_u32()?;
    let wstp_prefix = wstp_dir_bytes.get(4..).ok_or(CoreError::WireEof {
        needed: 13,
        remaining: wstp_dir_bytes.len(),
    })?;
    let parsed = parse_wstp_split_dir_prefix(wstp_prefix)?;
    let wstp_base = sites_file_off.saturating_add(4);

    let c_idx = parsed
        .common_dir
        .partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = parsed.common_dir.get(c_idx)
        && first <= allele_idx
    {
        let start = wstp_base
            .saturating_add(u64::try_from(parsed.common_payload_off).unwrap_or(0))
            .saturating_add(u64::from(off));
        return Ok(Some(SiteBlockRange {
            kind: SiteBlockKind::Common,
            range: start..start.saturating_add(u64::from(len)),
        }));
    }

    let w_idx = parsed
        .wsyl_dir
        .partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = parsed.wsyl_dir.get(w_idx)
        && first <= allele_idx
    {
        let start = wstp_base
            .saturating_add(u64::try_from(parsed.wsyl_payload_off).unwrap_or(0))
            .saturating_add(u64::from(off));
        return Ok(Some(SiteBlockRange {
            kind: SiteBlockKind::Wsyl,
            range: start..start.saturating_add(u64::from(len)),
        }));
    }

    let r_idx = parsed
        .rare_dir
        .partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = parsed.rare_dir.get(r_idx)
        && first <= allele_idx
    {
        let start = wstp_base
            .saturating_add(u64::try_from(parsed.rare_payload_off).unwrap_or(0))
            .saturating_add(u64::from(off));
        return Ok(Some(SiteBlockRange {
            kind: rare_block_kind(&parsed),
            range: start..start.saturating_add(u64::from(len)),
        }));
    }

    Ok(None)
}

/// Plans ONLY the `WSYL` block byte range covering `allele_idx` from a prefetched `WSTP`
/// split directory (used as a fallback when a Common block's `[first, last]` key range spans an
/// interleaved `WSYL` allele).
///
/// # Errors
/// Returns wire or codec errors on malformed `WSTP` headers.
pub fn plan_wsyl_site_block_range(
    section_file_offset: u64,
    subtoc: &SectionSubToc,
    wstp_dir_bytes: &[u8],
    allele_idx: u32,
) -> Result<Option<SiteBlockRange>, CoreError> {
    let sites_file_off = section_file_offset.saturating_add(u64::from(subtoc.sites_off));
    let mut cur = WireCursor::new(wstp_dir_bytes);
    let _sites_payload_len = cur.read_u32()?;
    let wstp_prefix = wstp_dir_bytes.get(4..).ok_or(CoreError::WireEof {
        needed: 13,
        remaining: wstp_dir_bytes.len(),
    })?;
    let parsed = parse_wstp_split_dir_prefix(wstp_prefix)?;
    let wstp_base = sites_file_off.saturating_add(4);
    let w_idx = parsed
        .wsyl_dir
        .partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = parsed.wsyl_dir.get(w_idx)
        && first <= allele_idx
    {
        let start = wstp_base
            .saturating_add(u64::try_from(parsed.wsyl_payload_off).unwrap_or(0))
            .saturating_add(u64::from(off));
        return Ok(Some(SiteBlockRange {
            kind: SiteBlockKind::Wsyl,
            range: start..start.saturating_add(u64::from(len)),
        }));
    }
    Ok(None)
}

/// Plans ONLY the Rare mini-block byte range covering `allele_idx` from a prefetched `WSTP`
/// split directory (used as a fallback when a Common block's `[first, last]` key range spans an
/// interleaved Rare allele).
///
/// # Errors
/// Returns wire or codec errors on malformed `WSTP` headers.
pub fn plan_rare_site_block_range(
    section_file_offset: u64,
    subtoc: &SectionSubToc,
    wstp_dir_bytes: &[u8],
    allele_idx: u32,
) -> Result<Option<SiteBlockRange>, CoreError> {
    let sites_file_off = section_file_offset.saturating_add(u64::from(subtoc.sites_off));
    let mut cur = WireCursor::new(wstp_dir_bytes);
    let _sites_payload_len = cur.read_u32()?;
    let wstp_prefix = wstp_dir_bytes.get(4..).ok_or(CoreError::WireEof {
        needed: 13,
        remaining: wstp_dir_bytes.len(),
    })?;
    let parsed = parse_wstp_split_dir_prefix(wstp_prefix)?;
    let wstp_base = sites_file_off.saturating_add(4);
    let r_idx = parsed
        .rare_dir
        .partition_point(|&(_, last, _, _)| last < allele_idx);
    if let Some(&(first, _, off, len)) = parsed.rare_dir.get(r_idx)
        && first <= allele_idx
    {
        let start = wstp_base
            .saturating_add(u64::try_from(parsed.rare_payload_off).unwrap_or(0))
            .saturating_add(u64::from(off));
        return Ok(Some(SiteBlockRange {
            kind: rare_block_kind(&parsed),
            range: start..start.saturating_add(u64::from(len)),
        }));
    }
    Ok(None)
}
