//! `.wtl` `WTOC` section-offset directory and on-wire Structure-of-Arrays (`SoA`) column
//! offset validation for [`crate::supertile_view::SuperTileView`].

use std::ops::Range;
use std::sync::Arc;

use warptile_core::wire::WireCursor;
use warptile_core::{CoreError, WindowId};

use crate::allele_directory::{AlleleDirectory, PackedAlleles};
use crate::supertile::{
    FLAG_SOMATIC, SECTION_DIR_ENTRY_LEN, SuperTileHeader, TOC_PACKED_ALLELES, TOC_PACKED_FLAGS,
    TOC_POS_SORTED, TOC_TAG, TOC_UNIFORM_COORD, TOC_VRS_SORTED, TOC_WIRE_LEN, WTL_HEADER_LEN,
};
use crate::wirefmt::{split_verified, to_usize};

#[derive(Debug, Clone, Copy)]
pub(crate) struct ParsedToc {
    pub(crate) section_count: usize,
    pub(crate) boundary_offset: usize,
    pub(crate) boundary_len: usize,
    pub(crate) section_dir_offset: usize,
    pub(crate) somatic_offset: usize,
    pub(crate) body_end: usize,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct SoaOffsets {
    pub(crate) count: usize,
    pub(crate) uniform_coord: bool,
    pub(crate) pos_sorted: bool,
    pub(crate) vrs_sorted: bool,
    pub(crate) coord_start: usize,
    pub(crate) pos_start: usize,
    pub(crate) vrs_start: usize,
    pub(crate) skey_start: usize,
    pub(crate) pos_perm_start: usize,
    pub(crate) vrs_perm_start: usize,
}

pub(crate) fn read_le_u32(slice: &[u8], index: usize) -> Option<u32> {
    let start = index.checked_mul(4)?;
    let bytes: [u8; 4] = slice.get(start..start.checked_add(4)?)?.try_into().ok()?;
    Some(u32::from_le_bytes(bytes))
}

pub(crate) fn read_chunk<const N: usize>(slice: &[u8], index: usize) -> Option<&[u8; N]> {
    let start = index.checked_mul(N)?;
    slice.get(start..start.checked_add(N)?)?.try_into().ok()
}

pub(crate) fn parse_toc_and_soa(
    bytes: &[u8],
    header: &SuperTileHeader,
    verify_body_crc: bool,
) -> Result<(ParsedToc, AlleleDirectory), CoreError> {
    let rest = bytes.get(WTL_HEADER_LEN..).ok_or(CoreError::WireEof {
        needed: WTL_HEADER_LEN + 4,
        remaining: bytes.len(),
    })?;
    let body = if verify_body_crc {
        split_verified(rest)?
    } else {
        let body_len = rest.len().checked_sub(4).ok_or(CoreError::WireEof {
            needed: WTL_HEADER_LEN + 4,
            remaining: bytes.len(),
        })?;
        rest.get(..body_len).unwrap_or_default()
    };
    let body_end = WTL_HEADER_LEN.saturating_add(body.len());

    let toc_bytes = body.get(..TOC_WIRE_LEN).ok_or(CoreError::WireEof {
        needed: TOC_WIRE_LEN,
        remaining: body.len(),
    })?;
    let mut cur = WireCursor::new(toc_bytes);
    if cur.read_array::<4>()? != TOC_TAG {
        return Err(CoreError::Codec("missing WTOC body directory".to_owned()));
    }
    let flags = cur.read_u16()?;
    check_toc_flags(flags)?;
    let section_count = usize::from(cur.read_u16()?);
    let boundary_offset = to_usize(cur.read_u32()?, "boundary offset")?;
    let boundary_len = to_usize(cur.read_u32()?, "boundary len")?;
    let allele_dir_offset = to_usize(cur.read_u32()?, "allele dir offset")?;
    let allele_dir_len = to_usize(cur.read_u32()?, "allele dir len")?;
    let section_dir_offset = to_usize(cur.read_u32()?, "section dir offset")?;
    let somatic_offset = to_usize(cur.read_u32()?, "somatic offset")?;

    let check_range = |off: usize, len: usize, ctx: &'static str| -> Result<usize, CoreError> {
        let end = off
            .checked_add(len)
            .ok_or(CoreError::IntegerOverflow { context: ctx })?;
        if off < WTL_HEADER_LEN + TOC_WIRE_LEN || end > body_end {
            return Err(CoreError::Codec(format!("{ctx} out of .wtl body bounds")));
        }
        Ok(end)
    };
    let b_end = check_range(boundary_offset, boundary_len, "boundary range")?;
    if allele_dir_offset != b_end {
        return Err(CoreError::Codec(
            "non-contiguous allele directory".to_owned(),
        ));
    }
    let a_end = check_range(allele_dir_offset, allele_dir_len, "allele dir range")?;
    if section_dir_offset != a_end {
        return Err(CoreError::Codec(
            "non-contiguous section directory".to_owned(),
        ));
    }
    let sec_dir_bytes =
        section_count
            .checked_mul(SECTION_DIR_ENTRY_LEN)
            .ok_or(CoreError::IntegerOverflow {
                context: "section dir bytes",
            })?;
    let sec_dir_end = check_range(section_dir_offset, sec_dir_bytes, "section dir range")?;
    if header.flags & FLAG_SOMATIC != 0 {
        if somatic_offset < sec_dir_end || somatic_offset > body_end {
            return Err(CoreError::Codec(
                "somatic offset out of .wtl body bounds".to_owned(),
            ));
        }
    } else if somatic_offset != 0 {
        return Err(CoreError::Codec(
            "non-zero somatic offset without FLAG_SOMATIC".to_owned(),
        ));
    }

    let alleles = parse_allele_directory(
        bytes,
        header,
        flags,
        allele_dir_offset..allele_dir_offset.saturating_add(allele_dir_len),
    )?;

    let toc = ParsedToc {
        section_count,
        boundary_offset,
        boundary_len,
        section_dir_offset,
        somatic_offset,
        body_end,
    };
    Ok((toc, alleles))
}

pub(crate) fn check_toc_flags(flags: u16) -> Result<(), CoreError> {
    let columns = TOC_UNIFORM_COORD | TOC_POS_SORTED | TOC_VRS_SORTED;
    if flags & !columns != 0 && flags != TOC_PACKED_FLAGS {
        return Err(CoreError::Codec(format!("unknown WTOC flags {flags:#06x}")));
    }
    Ok(())
}

/// Opens the allele directory at `range` of `bytes`, which start at the first byte of the tile.
pub(crate) fn parse_allele_directory(
    bytes: &[u8],
    header: &SuperTileHeader,
    flags: u16,
    range: Range<usize>,
) -> Result<AlleleDirectory, CoreError> {
    let count = to_usize(header.allele_count, "allele count")?;
    if flags & TOC_PACKED_ALLELES != 0 {
        let window = WindowId {
            contig: header.contig,
            window_idx: header.window_idx,
        };
        let packed = bytes.get(range).unwrap_or_default();
        let alleles = PackedAlleles::decode(packed, window, count)?;
        return Ok(AlleleDirectory::Packed(Arc::new(alleles)));
    }
    compute_soa_offsets(
        count,
        flags & TOC_UNIFORM_COORD != 0,
        flags & TOC_POS_SORTED != 0,
        flags & TOC_VRS_SORTED != 0,
        range.start,
        range.len(),
    )
    .map(AlleleDirectory::Columns)
}

fn compute_soa_offsets(
    count: usize,
    uniform_coord: bool,
    pos_sorted: bool,
    vrs_sorted: bool,
    base: usize,
    actual_len: usize,
) -> Result<SoaOffsets, CoreError> {
    if count == 0 {
        if actual_len != 0 {
            return Err(CoreError::Codec(
                "non-empty allele dir for 0 alleles".to_owned(),
            ));
        }
        return Ok(SoaOffsets {
            count: 0,
            uniform_coord,
            pos_sorted,
            vrs_sorted,
            coord_start: base,
            pos_start: base,
            vrs_start: base,
            skey_start: base,
            pos_perm_start: base,
            vrs_perm_start: base,
        });
    }
    let ovf = |context| CoreError::IntegerOverflow { context };
    let coord_len = if uniform_coord {
        24_usize
    } else {
        count.checked_mul(24).ok_or_else(|| ovf("SoA coord len"))?
    };
    let pos_len = count.checked_mul(4).ok_or_else(|| ovf("SoA pos len"))?;
    let vrs_len = count.checked_mul(24).ok_or_else(|| ovf("SoA vrs len"))?;
    let skey_len = count.checked_mul(16).ok_or_else(|| ovf("SoA skey len"))?;
    let pos_perm_len = if pos_sorted { 0 } else { pos_len };
    let vrs_perm_len = if vrs_sorted { 0 } else { pos_len };

    let expected_len = coord_len
        .checked_add(pos_len)
        .and_then(|x| x.checked_add(vrs_len))
        .and_then(|x| x.checked_add(skey_len))
        .and_then(|x| x.checked_add(pos_perm_len))
        .and_then(|x| x.checked_add(vrs_perm_len))
        .ok_or_else(|| ovf("SoA total len"))?;
    if expected_len != actual_len {
        return Err(CoreError::Codec(
            "SoA allele directory length mismatch".to_owned(),
        ));
    }
    let coord_start = base;
    let pos_start = coord_start + coord_len;
    let vrs_start = pos_start + pos_len;
    let skey_start = vrs_start + vrs_len;
    let pos_perm_start = skey_start + skey_len;
    let vrs_perm_start = pos_perm_start + pos_perm_len;
    Ok(SoaOffsets {
        count,
        uniform_coord,
        pos_sorted,
        vrs_sorted,
        coord_start,
        pos_start,
        vrs_start,
        skey_start,
        pos_perm_start,
        vrs_perm_start,
    })
}
