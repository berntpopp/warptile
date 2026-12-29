//! Directory framing and parser for `WSTP` split-directory (`FLAG_SPLIT_DIR`,
//! `FLAG_BLOCK_ZSTD`) and legacy v1 site plane payloads.

use warptile_codec::RarePlaneCodec;
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::planes::SitePlane;
use crate::wirefmt::{len_u32, read_count, to_usize, write_count};

pub(crate) const SITES_WIRE_TAG: [u8; 4] = *b"WSTP";
pub(crate) const FLAG_ORDER_ASCENDING: u8 = 1 << 0;
pub(crate) const FLAG_SPLIT_DIR: u8 = 1 << 1;
pub(crate) const FLAG_BLOCK_ZSTD: u8 = 1 << 2;
pub(crate) const FLAG_WSYL: u8 = warptile_codec::WSYL_WSTP_FLAG;
const KNOWN_FLAGS: u8 = FLAG_ORDER_ASCENDING | FLAG_SPLIT_DIR | FLAG_BLOCK_ZSTD | FLAG_WSYL;

/// One block directory entry `(first_allele_idx, last_allele_idx, rel_offset, byte_len)`.
pub(crate) type BlockDirEntry = (u32, u32, u32, u32);

/// Parsed `WSTP` directory (offsets relative to the start of the `WSTP` payload, after its outer
/// `u32` byte-length prefix).
#[derive(Debug, Clone)]
pub(crate) struct ParsedWstpDir {
    pub(crate) block_zstd: bool,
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
    pub(crate) wsyl_dir: Vec<BlockDirEntry>,
    pub(crate) wsyl_payload_off: usize,
    pub(crate) wsyl_payload_len: usize,
}

impl ParsedWstpDir {
    /// Whether the rare site with this number has `GQ`.
    pub(crate) fn has_gq(&self, i: usize) -> bool {
        let byte = self.gq_flags.get(i / 8);
        byte.is_some_and(|byte| (byte >> (i % 8)) & 1 == 1)
    }

    /// Which sites have `GQ` is told by their number among all, which a block does not say. Mostly
    /// all have it, or none, and then blocks can be decoded without those before them.
    pub(crate) fn can_leave_out_blocks(&self) -> bool {
        (1..self.rare_count).all(|i| self.has_gq(i) == self.has_gq(0))
    }
}

/// Returns the total byte length of the `WSTP` directory header (`4 + 1 + 4 + dir_len`) when
/// `FLAG_SPLIT_DIR` is set, or `None` if `wstp_bytes` is legacy (non-split).
pub(crate) fn split_dir_header_len(wstp_bytes: &[u8]) -> Result<Option<usize>, CoreError> {
    let mut cur = WireCursor::new(wstp_bytes);
    if cur.read_array::<4>()? != SITES_WIRE_TAG {
        return Err(CoreError::Codec("invalid site section magic".to_owned()));
    }
    let flags = cur.read_u8()?;
    if flags & !KNOWN_FLAGS != 0 {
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
    if flags & !KNOWN_FLAGS != 0 {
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
    parse_split_dir_body(
        dir_bytes,
        flags & FLAG_ORDER_ASCENDING != 0,
        flags & FLAG_BLOCK_ZSTD != 0,
        flags & FLAG_WSYL != 0,
        payload_base,
    )
}

fn parse_wsyl_dir_section(
    dcur: &mut WireCursor<'_>,
) -> Result<(Vec<BlockDirEntry>, usize), CoreError> {
    let wb_count = read_count(dcur, 16, "wsyl block count")?;
    let mut wdir = Vec::with_capacity(wb_count);
    let mut prev_wsyl_last: Option<u32> = None;
    for _ in 0..wb_count {
        let first = dcur.read_u32()?;
        let last = dcur.read_u32()?;
        let off = dcur.read_u32()?;
        let len = dcur.read_u32()?;
        if first > last || prev_wsyl_last.is_some_and(|p| first <= p) {
            return Err(CoreError::Codec(
                "wsyl block directory ranges out of order".to_owned(),
            ));
        }
        prev_wsyl_last = Some(last);
        wdir.push((first, last, off, len));
    }
    let wlen = to_usize(dcur.read_u32()?, "wsyl payload len")?;
    for &(_, _, off, len) in &wdir {
        let end = to_usize(off, "wsyl block offset")?
            .checked_add(to_usize(len, "wsyl block len")?)
            .ok_or(CoreError::IntegerOverflow {
                context: "wsyl block end",
            })?;
        if end > wlen {
            return Err(CoreError::Codec("wsyl block out of bounds".to_owned()));
        }
    }
    Ok((wdir, wlen))
}

fn parse_split_dir_body(
    dir_bytes: &[u8],
    is_ascending: bool,
    block_zstd: bool,
    has_wsyl: bool,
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
    let (wsyl_dir, wsyl_payload_len) = if has_wsyl {
        parse_wsyl_dir_section(&mut dcur)?
    } else {
        (Vec::new(), 0)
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
    let wsyl_payload_off =
        rare_payload_off
            .checked_add(rare_payload_len)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSTP wsyl payload offset",
            })?;
    Ok(ParsedWstpDir {
        block_zstd,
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
        wsyl_dir,
        wsyl_payload_off,
        wsyl_payload_len,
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
    if flags & !KNOWN_FLAGS != 0 {
        return Err(CoreError::Codec(format!("unknown site flags {flags:#04x}")));
    }
    let is_ascending = flags & FLAG_ORDER_ASCENDING != 0;
    let block_zstd = flags & FLAG_BLOCK_ZSTD != 0;
    let has_wsyl = flags & FLAG_WSYL != 0;
    if flags & FLAG_SPLIT_DIR != 0 {
        let dir_len = to_usize(cur.read_u32()?, "WSTP dir length")?;
        let dir_bytes = cur.read_slice(dir_len)?;
        let payload_base = cur.position();
        let parsed =
            parse_split_dir_body(dir_bytes, is_ascending, block_zstd, has_wsyl, payload_base)?;
        let expected_end = parsed
            .wsyl_payload_off
            .checked_add(parsed.wsyl_payload_len)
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
    if block_zstd || has_wsyl {
        return Err(CoreError::Codec(
            "FLAG_BLOCK_ZSTD and FLAG_WSYL require FLAG_SPLIT_DIR".to_owned(),
        ));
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
    let wsyl_payload_off =
        rare_payload_off
            .checked_add(rare_payload_len)
            .ok_or(CoreError::IntegerOverflow {
                context: "legacy wsyl payload offset",
            })?;
    Ok(ParsedWstpDir {
        block_zstd: false,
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
        wsyl_dir: Vec::new(),
        wsyl_payload_off,
        wsyl_payload_len: 0,
    })
}

pub(crate) struct SplitDirInputs<'a> {
    pub(crate) sites: &'a [SitePlane],
    pub(crate) is_ascending: bool,
    pub(crate) empty_idxs: &'a [u32],
    pub(crate) common_dir: &'a [BlockDirEntry],
    pub(crate) common_data_len: usize,
    pub(crate) rare_has_gq: &'a [bool],
    pub(crate) rare_dir: &'a [BlockDirEntry],
    pub(crate) rare_data_len: usize,
    pub(crate) wsyl_dir: &'a [BlockDirEntry],
    pub(crate) wsyl_data_len: usize,
}

pub(crate) fn encode_split_dir_bytes(inp: &SplitDirInputs<'_>) -> Result<Vec<u8>, CoreError> {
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
    if !inp.wsyl_dir.is_empty() {
        write_count(&mut dir_w, inp.wsyl_dir.len(), "wsyl block count")?;
        for &(first, last, off, len) in inp.wsyl_dir {
            dir_w.write_u32(first);
            dir_w.write_u32(last);
            dir_w.write_u32(off);
            dir_w.write_u32(len);
        }
        dir_w.write_u32(len_u32(inp.wsyl_data_len, "wsyl payload len")?);
    }
    Ok(dir_w.into_bytes())
}
