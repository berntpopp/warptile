//! Zero-copy prefix index ([`TilePrefixIndex`]) and progressive prefix parser
//! ([`parse_tile_prefix`]) for remote `GetRange` reads over `.wtl` Super-Tiles.

use std::cmp::Ordering;

use warptile_core::wire::WireCursor;
use warptile_core::{
    AlleleUid, CoordSystemDigest, CoreError, ModalitySlot, SubjectStripeId, WindowId,
};

use crate::supertile::{
    FLAG_SECTION_SUBTOC, FLAG_SOMATIC, SECTION_DIR_ENTRY_LEN, SectionDirEntry, SuperTileHeader,
    TOC_POS_SORTED, TOC_TAG, TOC_UNIFORM_COORD, TOC_VRS_SORTED, TOC_WIRE_LEN, TileAllele,
    WTL_HEADER_LEN,
};
use crate::supertile_toc::{SoaOffsets, compute_soa_offsets, read_chunk, read_le_u32};
use crate::wirefmt::to_usize;

/// Outcome of parsing a `.wtl` prefix byte range via [`parse_tile_prefix`].
#[derive(Debug, Clone)]
pub enum PrefixParseOutcome {
    /// More prefix bytes from `0..required_len` are needed to cover the `SoA` allele and section
    /// directories.
    NeedMoreBytes {
        /// Minimum prefix length (bytes from offset `0`) required to complete parsing.
        required_len: u64,
    },
    /// Prefix contained the full header, `WTOC`, `SoA` allele directory, and section directory.
    Ready(TilePrefixIndex),
}

/// Zero-copy prefix index parsed from bytes `0..section_dir_end` of a `.wtl` Super-Tile.
#[derive(Debug, Clone)]
pub struct TilePrefixIndex {
    prefix: Vec<u8>,
    header: SuperTileHeader,
    section_count: usize,
    section_dir_offset: usize,
    soa: SoaOffsets,
}

impl TilePrefixIndex {
    /// Parsed 64-byte header.
    #[must_use]
    pub const fn header(&self) -> SuperTileHeader {
        self.header
    }

    /// Super-Tile window.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        WindowId {
            contig: self.header.contig,
            window_idx: self.header.window_idx,
        }
    }

    /// Returns `true` if sections carry the 32-byte `WSEC` Sub-TOC ([`FLAG_SECTION_SUBTOC`]).
    #[must_use]
    pub const fn has_section_subtoc(&self) -> bool {
        self.header.flags & FLAG_SECTION_SUBTOC != 0
    }

    /// Number of indexed alleles.
    #[must_use]
    pub const fn allele_count(&self) -> u32 {
        self.header.allele_count
    }

    fn coord_at(&self, idx: usize) -> Option<&[u8; 24]> {
        let bytes = self.prefix.get(self.soa.coord_start..)?;
        if self.soa.uniform_coord {
            read_chunk::<24>(bytes, 0)
        } else {
            read_chunk::<24>(bytes, idx)
        }
    }

    fn pos_at(&self, idx: usize) -> Option<u32> {
        read_le_u32(self.prefix.get(self.soa.pos_start..)?, idx)
    }

    fn vrs_at(&self, idx: usize) -> Option<&[u8; 24]> {
        read_chunk::<24>(self.prefix.get(self.soa.vrs_start..)?, idx)
    }

    fn skey_at(&self, idx: usize) -> Option<&[u8; 16]> {
        read_chunk::<16>(self.prefix.get(self.soa.skey_start..)?, idx)
    }

    fn pos_perm_at(&self, rank: usize) -> Option<usize> {
        if self.soa.pos_sorted {
            Some(rank)
        } else {
            let raw = read_le_u32(self.prefix.get(self.soa.pos_perm_start..)?, rank)?;
            usize::try_from(raw).ok()
        }
    }

    fn vrs_perm_at(&self, rank: usize) -> Option<usize> {
        if self.soa.vrs_sorted {
            Some(rank)
        } else {
            let raw = read_le_u32(self.prefix.get(self.soa.vrs_perm_start..)?, rank)?;
            usize::try_from(raw).ok()
        }
    }

    /// $O(1)$ zero-copy read of `pos_0based` for `allele_idx`.
    #[must_use]
    pub fn allele_pos(&self, allele_idx: u32) -> Option<u32> {
        let idx = usize::try_from(allele_idx).ok()?;
        (idx < self.soa.count).then(|| self.pos_at(idx)).flatten()
    }

    /// $O(1)$ zero-copy reconstruction of [`TileAllele`] at `allele_idx`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the on-wire `SoA` entry is corrupt.
    pub fn allele(&self, allele_idx: u32) -> Result<Option<TileAllele>, CoreError> {
        let Ok(idx) = usize::try_from(allele_idx) else {
            return Ok(None);
        };
        if idx >= self.soa.count {
            return Ok(None);
        }
        let (Some(&coord), Some(pos_0based), Some(&vrs_digest), Some(&anchor_sort_key)) = (
            self.coord_at(idx),
            self.pos_at(idx),
            self.vrs_at(idx),
            self.skey_at(idx),
        ) else {
            return Err(CoreError::Codec("truncated SoA allele column".to_owned()));
        };
        Ok(Some(TileAllele {
            uid: AlleleUid {
                coord_system: CoordSystemDigest(coord),
                anchor_sort_key,
                vrs_digest,
            },
            pos_0based,
        }))
    }

    /// $O(\log A)$ zero-copy binary search of `uid` over the prefix `SoA` columns.
    #[must_use]
    pub fn allele_index(&self, uid: &AlleleUid) -> Option<u32> {
        if self.soa.count == 0 {
            return None;
        }
        if self.soa.uniform_coord && self.coord_at(0) != Some(&uid.coord_system.0) {
            return None;
        }
        let mut lo = 0_usize;
        let mut hi = self.soa.count;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let cand = self.vrs_perm_at(mid)?;
            let cmp = self
                .vrs_at(cand)?
                .cmp(&uid.vrs_digest)
                .then_with(|| {
                    self.skey_at(cand)
                        .map_or(Ordering::Less, |sk| sk.cmp(&uid.anchor_sort_key))
                })
                .then_with(|| {
                    self.coord_at(cand)
                        .map_or(Ordering::Less, |c| c.cmp(&uid.coord_system.0))
                });
            match cmp {
                Ordering::Less => lo = mid + 1,
                Ordering::Greater => hi = mid,
                Ordering::Equal => return u32::try_from(cand).ok(),
            }
        }
        None
    }

    /// $O(\log A)$ zero-copy lookup of all `(allele_idx, TileAllele)` entries anchored at
    /// `pos_0based`.
    ///
    /// # Errors
    /// Propagates `SoA` decoding errors.
    pub fn alleles_at_pos(&self, pos_0based: u32) -> Result<Vec<(u32, TileAllele)>, CoreError> {
        if self.soa.count == 0 {
            return Ok(Vec::new());
        }
        let mut lo = 0_usize;
        let mut hi = self.soa.count;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let cand = self
                .pos_perm_at(mid)
                .ok_or_else(|| CoreError::Codec("corrupt SoA pos_perm".to_owned()))?;
            let p = self
                .pos_at(cand)
                .ok_or_else(|| CoreError::Codec("corrupt SoA pos_col".to_owned()))?;
            if p < pos_0based {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let mut out = Vec::new();
        let mut rank = lo;
        while rank < self.soa.count {
            let cand = self
                .pos_perm_at(rank)
                .ok_or_else(|| CoreError::Codec("corrupt SoA pos_perm".to_owned()))?;
            let p = self
                .pos_at(cand)
                .ok_or_else(|| CoreError::Codec("corrupt SoA pos_col".to_owned()))?;
            if p > pos_0based {
                break;
            }
            let idx_u32 = u32::try_from(cand).map_err(|_| CoreError::IntegerOverflow {
                context: "SoA allele index",
            })?;
            if let Some(entry) = self.allele(idx_u32)? {
                out.push((idx_u32, entry));
            }
            rank += 1;
        }
        Ok(out)
    }

    fn read_dir_entry(&self, rank: usize) -> Result<SectionDirEntry, CoreError> {
        let off = self
            .section_dir_offset
            .saturating_add(rank.saturating_mul(SECTION_DIR_ENTRY_LEN));
        let rec = self
            .prefix
            .get(off..off.saturating_add(SECTION_DIR_ENTRY_LEN))
            .ok_or_else(|| CoreError::Codec("section directory truncated".to_owned()))?;
        let mut cur = WireCursor::new(rec);
        let stripe = SubjectStripeId(cur.read_u32()?);
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        if cur.read_array::<3>()? != [0_u8; 3] {
            return Err(CoreError::Codec(
                "non-zero reserved bytes in section directory".to_owned(),
            ));
        }
        Ok(SectionDirEntry {
            stripe,
            modality,
            file_offset: cur.read_u32()?,
            byte_len: cur.read_u32()?,
        })
    }

    /// Reads all section-offset directory entries from the prefix.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any directory entry is malformed.
    pub fn section_dir_entries(&self) -> Result<Vec<SectionDirEntry>, CoreError> {
        (0..self.section_count)
            .map(|r| self.read_dir_entry(r))
            .collect()
    }

    /// Returns all section-offset directory entries belonging to `stripe` in modality order.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any directory entry is malformed.
    pub fn section_entries_for_stripe(
        &self,
        stripe: SubjectStripeId,
    ) -> Result<Vec<SectionDirEntry>, CoreError> {
        let mut out = Vec::new();
        for entry in self.section_dir_entries()? {
            if entry.stripe == stripe {
                out.push(entry);
            }
        }
        Ok(out)
    }

    /// $O(\log S)$ lookup of one `(stripe, modality)` section directory entry.
    #[must_use]
    pub fn section_entry(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
    ) -> Option<SectionDirEntry> {
        let target = (stripe.0, modality.as_u8());
        let mut lo = 0_usize;
        let mut hi = self.section_count;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let entry = self.read_dir_entry(mid).ok()?;
            match (entry.stripe.0, entry.modality.as_u8()).cmp(&target) {
                Ordering::Less => lo = mid + 1,
                Ordering::Greater => hi = mid,
                Ordering::Equal => return Some(entry),
            }
        }
        None
    }
}

struct PrefixTocInfo {
    flags: u16,
    section_count: usize,
    allele_dir_offset: usize,
    allele_dir_len: usize,
    section_dir_offset: usize,
    sec_dir_end: usize,
}

fn parse_prefix_toc(
    toc_bytes: &[u8],
    header: &SuperTileHeader,
    file_len: u64,
) -> Result<PrefixTocInfo, CoreError> {
    let min_header_toc = WTL_HEADER_LEN + TOC_WIRE_LEN;
    let mut cur = WireCursor::new(toc_bytes);
    if cur.read_array::<4>()? != TOC_TAG {
        return Err(CoreError::Codec("missing WTOC body directory".to_owned()));
    }
    let flags = cur.read_u16()?;
    if flags & !(TOC_UNIFORM_COORD | TOC_POS_SORTED | TOC_VRS_SORTED) != 0 {
        return Err(CoreError::Codec(format!("unknown WTOC flags {flags:#06x}")));
    }
    let section_count = usize::from(cur.read_u16()?);
    let boundary_offset = to_usize(cur.read_u32()?, "boundary offset")?;
    let boundary_len = to_usize(cur.read_u32()?, "boundary len")?;
    let allele_dir_offset = to_usize(cur.read_u32()?, "allele dir offset")?;
    let allele_dir_len = to_usize(cur.read_u32()?, "allele dir len")?;
    let section_dir_offset = to_usize(cur.read_u32()?, "section dir offset")?;
    let somatic_offset = u64::from(cur.read_u32()?);

    let body_end = file_len.saturating_sub(4);
    let b_end = boundary_offset
        .checked_add(boundary_len)
        .ok_or(CoreError::IntegerOverflow {
            context: "boundary end",
        })?;
    if boundary_offset != min_header_toc || allele_dir_offset != b_end {
        return Err(CoreError::Codec(
            "non-contiguous WTOC boundary/allele directories".to_owned(),
        ));
    }
    let a_end =
        allele_dir_offset
            .checked_add(allele_dir_len)
            .ok_or(CoreError::IntegerOverflow {
                context: "allele dir end",
            })?;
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
    let sec_dir_end =
        section_dir_offset
            .checked_add(sec_dir_bytes)
            .ok_or(CoreError::IntegerOverflow {
                context: "section dir end",
            })?;
    let sec_dir_end_u64 = u64::try_from(sec_dir_end).map_err(|_| CoreError::IntegerOverflow {
        context: "section dir end u64",
    })?;
    if sec_dir_end_u64 > body_end {
        return Err(CoreError::Codec(
            "section directory exceeds .wtl body bounds".to_owned(),
        ));
    }
    if header.flags & FLAG_SOMATIC != 0 {
        if somatic_offset < sec_dir_end_u64 || somatic_offset > body_end {
            return Err(CoreError::Codec(
                "somatic offset out of .wtl body bounds".to_owned(),
            ));
        }
    } else if somatic_offset != 0 {
        return Err(CoreError::Codec(
            "non-zero somatic offset without FLAG_SOMATIC".to_owned(),
        ));
    }
    Ok(PrefixTocInfo {
        flags,
        section_count,
        allele_dir_offset,
        allele_dir_len,
        section_dir_offset,
        sec_dir_end,
    })
}

/// Parses a `.wtl` prefix byte slice `0..prefix.len()` against the total object length `file_len`.
///
/// Returns [`PrefixParseOutcome::NeedMoreBytes`] with the exact required prefix byte count when
/// `prefix` does not yet cover the `SoA` allele directory and section directory.
///
/// # Errors
/// Returns header CRC, magic, `WTOC`, or bounds validation errors.
pub fn parse_tile_prefix(prefix: &[u8], file_len: u64) -> Result<PrefixParseOutcome, CoreError> {
    let min_header_toc = WTL_HEADER_LEN + TOC_WIRE_LEN;
    let min_file = u64::try_from(min_header_toc + 4).unwrap_or(u64::MAX);
    if file_len < min_file {
        return Err(CoreError::WireEof {
            needed: min_header_toc + 4,
            remaining: usize::try_from(file_len).unwrap_or(0),
        });
    }
    if prefix.len() < min_header_toc {
        return Ok(PrefixParseOutcome::NeedMoreBytes {
            required_len: u64::try_from(min_header_toc).unwrap_or(u64::MAX),
        });
    }

    let header = SuperTileHeader::decode(prefix)?;
    let toc_bytes = prefix
        .get(WTL_HEADER_LEN..min_header_toc)
        .ok_or(CoreError::WireEof {
            needed: min_header_toc,
            remaining: prefix.len(),
        })?;
    let info = parse_prefix_toc(toc_bytes, &header, file_len)?;
    if prefix.len() < info.sec_dir_end {
        return Ok(PrefixParseOutcome::NeedMoreBytes {
            required_len: u64::try_from(info.sec_dir_end).unwrap_or(u64::MAX),
        });
    }

    let count = to_usize(header.allele_count, "allele count")?;
    let soa = compute_soa_offsets(
        count,
        info.flags & TOC_UNIFORM_COORD != 0,
        info.flags & TOC_POS_SORTED != 0,
        info.flags & TOC_VRS_SORTED != 0,
        info.allele_dir_offset,
        info.allele_dir_len,
    )?;

    let kept = prefix
        .get(..info.sec_dir_end)
        .ok_or(CoreError::WireEof {
            needed: info.sec_dir_end,
            remaining: prefix.len(),
        })?
        .to_vec();
    Ok(PrefixParseOutcome::Ready(TilePrefixIndex {
        prefix: kept,
        header,
        section_count: info.section_count,
        section_dir_offset: info.section_dir_offset,
        soa,
    }))
}
