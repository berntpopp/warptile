//! Compressed-space wire record decoder for [`CommonPlaneBlock`].
//!
//! Exposes `PostingEncoding::LdDifflist` sites as `(anchor_index, is_complement, diff: Vec<u16>)`
//! without materializing full carrier bitmaps and skips `PHASE`/`PASS` attribute planes, enabling
//! $O(|D| \cdot T)$ compressed-space linear algebra (`X^T Y` and `X W`) directly over `.wtl` wire
//! bytes.

use crate::RoaringBitmap as Bitmap;
use warptile_core::CoreError;
use warptile_core::wire::WireCursor;

use super::haplotypes::decode_site;
use super::pbwt::{PbwtState, decode_pbwt_runs};
use super::subset::{
    SUBSET_DEFICIT, SUBSET_DIRECT, SUBSET_EMPTY, SUBSET_FULL, SUBSET_RANK_BITS,
    decode_rank_bits_subset, skip_subset_plane, words_of,
};
use super::{COMMON_BLOCK_TAG, CommonPlaneBlock, PostingEncoding, words_for};
use crate::bitmap_from_words;
use crate::wire_ext::{
    bitmap_from_portable, codec_err, ensure_subject_bound, expect_tag, read_count,
    read_subject_bitmap, read_u16_gaps, read_varint_u32, read_varint_usize, u16s_to_bitmap,
};

/// Carrier representation of one site decoded from a [`CommonPlaneBlock`] wire payload.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CommonCarriersWire {
    /// Materialized carrier bitmap (from Roaring or PBWT-RLE).
    Bitmap(Bitmap),
    /// Single-hop LD-difflist relative to an earlier non-difflist site at `anchor_index`
    /// within the same block.
    LdDifflist {
        /// Zero-based index of the anchor site within the block's records.
        anchor_index: usize,
        /// If `true`, `carriers = ([0..universe) \ anchor) XOR diff`; else `anchor XOR diff`.
        is_complement: bool,
        /// Sorted `u16` symmetric-difference subject IDs.
        diff: Vec<u16>,
    },
}

/// Decoded `HOM_ALT` subset representation relative to a site's carrier set.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HomAltWire {
    /// No homozygous-alternate carriers (`hom_alt = ∅`).
    Empty,
    /// All carriers are homozygous-alternate (`hom_alt = carriers`).
    Full,
    /// Direct `hom_alt` bitmap (`hom_alt = B`).
    Direct(Bitmap),
    /// Deficit `carriers \ hom_alt` bitmap (`hom_alt = carriers \ D`).
    Deficit(Bitmap),
}

/// One site record decoded from a [`CommonPlaneBlock`] keeping `LdDifflist` sites compressed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CommonBlockWireRecord {
    /// Site key (Super-Tile `allele_idx`).
    pub site_key: u32,
    /// Carrier representation (`Bitmap` or compressed `LdDifflist`).
    pub carriers: CommonCarriersWire,
    /// `HOM_ALT` representation (`Empty`, `Full`, `Direct`, or `Deficit`).
    pub hom_alt: HomAltWire,
}

fn materialize_carriers(
    universe: u32,
    carriers: &CommonCarriersWire,
    records: &[CommonBlockWireRecord],
) -> Result<Bitmap, CoreError> {
    match carriers {
        CommonCarriersWire::Bitmap(bm) => Ok(bm.clone()),
        CommonCarriersWire::LdDifflist {
            anchor_index,
            is_complement,
            diff,
        } => {
            let Some(CommonCarriersWire::Bitmap(anchor)) =
                records.get(*anchor_index).map(|r| &r.carriers)
            else {
                return Err(codec_err("LD-difflist anchor must be a non-difflist site"));
            };
            let diff_bm = u16s_to_bitmap(diff);
            if *is_complement {
                ensure_subject_bound(&diff_bm, universe)?;
                Ok(Bitmap::from_range(0..universe).andnot(anchor).xor(&diff_bm))
            } else {
                Ok(anchor.xor(&diff_bm))
            }
        }
    }
}

fn materialize_hom(carriers: &Bitmap, hom_alt: &HomAltWire) -> Bitmap {
    match hom_alt {
        HomAltWire::Empty => Bitmap::new(),
        HomAltWire::Full => carriers.clone(),
        HomAltWire::Direct(bm) => bm.clone(),
        HomAltWire::Deficit(def) => carriers.andnot(def),
    }
}

fn difflist_carrier_count(
    universe: u32,
    anchor: &Bitmap,
    is_complement: bool,
    diff: &[u16],
) -> Result<usize, CoreError> {
    let mut in_anchor = 0_u64;
    let mut not_in_anchor = 0_u64;
    for &s in diff {
        let raw = u32::from(s);
        if raw >= universe {
            return Err(codec_err(format!(
                "subject {raw} exceeds stripe-local universe bound {universe}"
            )));
        }
        if anchor.contains(raw) {
            in_anchor += 1;
        } else {
            not_in_anchor += 1;
        }
    }
    let anchor_card = anchor.cardinality();
    let count = if is_complement {
        u64::from(universe)
            .saturating_sub(anchor_card)
            .saturating_add(in_anchor)
            .saturating_sub(not_in_anchor)
    } else {
        anchor_card
            .saturating_add(not_in_anchor)
            .saturating_sub(in_anchor)
    };
    usize::try_from(count).map_err(|_| CoreError::IntegerOverflow {
        context: "difflist carrier count",
    })
}

fn decode_hom_alt_wire(
    cur: &mut WireCursor<'_>,
    universe: u32,
    carriers: &CommonCarriersWire,
    records: &[CommonBlockWireRecord],
) -> Result<HomAltWire, CoreError> {
    match cur.read_u8()? {
        SUBSET_EMPTY => Ok(HomAltWire::Empty),
        SUBSET_FULL => Ok(HomAltWire::Full),
        SUBSET_DIRECT => Ok(HomAltWire::Direct(read_subject_bitmap(cur, universe)?)),
        SUBSET_DEFICIT => Ok(HomAltWire::Deficit(read_subject_bitmap(cur, universe)?)),
        SUBSET_RANK_BITS => {
            let mat = materialize_carriers(universe, carriers, records)?;
            let mat = words_of(&mat, words_for(universe));
            let hom = decode_rank_bits_subset(cur, &mat, "HOM_ALT")?;
            Ok(HomAltWire::Direct(bitmap_from_words(&hom)))
        }
        other => Err(codec_err(format!("invalid HOM_ALT subset mode {other}"))),
    }
}

fn decode_site_carriers(
    encoding: PostingEncoding,
    payload: &[u8],
    universe: u32,
    records: &[CommonBlockWireRecord],
    pbwt: &mut Option<(PbwtState, usize)>,
) -> Result<(CommonCarriersWire, Option<HomAltWire>, usize), CoreError> {
    match encoding {
        PostingEncoding::Haplotypes => {
            let place = (records.len(), usize::MAX);
            let site = decode_site(payload, universe, place, pbwt)?;
            let carriers = bitmap_from_words(&site.carriers);
            ensure_subject_bound(&carriers, universe)?;
            let k = usize::try_from(carriers.cardinality()).unwrap_or(0);
            let hom_alt = HomAltWire::Direct(bitmap_from_words(&site.hom_alt));
            Ok((CommonCarriersWire::Bitmap(carriers), Some(hom_alt), k))
        }
        PostingEncoding::Roaring => {
            let bm = bitmap_from_portable(payload)?;
            ensure_subject_bound(&bm, universe)?;
            let k = usize::try_from(bm.cardinality()).unwrap_or(0);
            Ok((CommonCarriersWire::Bitmap(bm), None, k))
        }
        PostingEncoding::PbwtRle => {
            if pbwt.is_none() {
                *pbwt = Some((PbwtState::identity(universe)?, 0));
            }
            let Some((state, applied)) = pbwt.as_mut() else {
                return Err(codec_err("missing PBWT state"));
            };
            while *applied < records.len() {
                if let Some(prev) = records.get(*applied) {
                    let c_bm = materialize_carriers(universe, &prev.carriers, records)?;
                    let h_bm = materialize_hom(&c_bm, &prev.hom_alt);
                    state.advance(&c_bm, &h_bm);
                }
                *applied += 1;
            }
            let (inline_hom_alt, runs) = decode_pbwt_runs(payload, universe)?;
            if inline_hom_alt {
                let (c_bm, h_bm) = state.decode_2w_and_advance(&runs)?;
                let (c_bm, h_bm) = (bitmap_from_words(&c_bm), bitmap_from_words(&h_bm));
                *applied += 1;
                ensure_subject_bound(&c_bm, universe)?;
                ensure_subject_bound(&h_bm, universe)?;
                let k = usize::try_from(c_bm.cardinality()).unwrap_or(0);
                let hom = if h_bm.is_empty() {
                    HomAltWire::Empty
                } else if h_bm.cardinality() == c_bm.cardinality() {
                    HomAltWire::Full
                } else {
                    HomAltWire::Direct(h_bm)
                };
                Ok((CommonCarriersWire::Bitmap(c_bm), Some(hom), k))
            } else {
                let c_bm = bitmap_from_words(&state.decode_1w(&runs)?);
                ensure_subject_bound(&c_bm, universe)?;
                let k = usize::try_from(c_bm.cardinality()).unwrap_or(0);
                Ok((CommonCarriersWire::Bitmap(c_bm), None, k))
            }
        }
        PostingEncoding::LdDifflist => {
            let mut dcur = WireCursor::new(payload);
            let tag = read_varint_usize(&mut dcur, "LD anchor distance")?;
            let is_complement = (tag & 1) == 1;
            let back = tag >> 1;
            let diff = read_u16_gaps(&mut dcur)?;
            if !dcur.is_eof() {
                return Err(codec_err("trailing bytes in LD-difflist payload"));
            }
            let anchor_index = records
                .len()
                .checked_sub(back)
                .filter(|_| back > 0)
                .ok_or_else(|| codec_err("LD anchor distance out of block"))?;
            let Some(CommonCarriersWire::Bitmap(anchor_bm)) =
                records.get(anchor_index).map(|r| &r.carriers)
            else {
                return Err(codec_err("LD-difflist anchor must not be a difflist"));
            };
            let k = difflist_carrier_count(universe, anchor_bm, is_complement, &diff)?;
            Ok((
                CommonCarriersWire::LdDifflist {
                    anchor_index,
                    is_complement,
                    diff,
                },
                None,
                k,
            ))
        }
    }
}

impl CommonPlaneBlock {
    /// Decodes a serialized [`CommonPlaneBlock`] into `(universe, records)` while keeping
    /// `PostingEncoding::LdDifflist` sites in compressed `(anchor_index, is_complement, diff)`
    /// representation and skipping `PHASE`/`PASS` planes.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_wire_records(
        bytes: &[u8],
    ) -> Result<(u32, Vec<CommonBlockWireRecord>), CoreError> {
        let raw = crate::zstd_block::decompress_plane_block(
            bytes,
            crate::zstd_block::MAX_COMMON_BLOCK_RAW_BYTES,
        )?;
        let mut cur = WireCursor::new(&raw);
        expect_tag(&mut cur, COMMON_BLOCK_TAG)?;
        let universe = cur.read_u32()?;
        let _ = Self::new(universe)?;
        let count = read_count(&mut cur, 6, "common-plane site count")?;

        let mut records: Vec<CommonBlockWireRecord> = Vec::with_capacity(count);
        let mut pbwt: Option<(PbwtState, usize)> = None;
        let mut prev_key: Option<u32> = None;

        for _ in 0..count {
            let gap = read_varint_u32(&mut cur, "site key gap")?;
            let site_key = match prev_key {
                None => gap,
                Some(p) if gap > 0 => p.checked_add(gap).ok_or(CoreError::IntegerOverflow {
                    context: "site key accumulation",
                })?,
                Some(_) => return Err(codec_err("zero site key gap")),
            };
            prev_key = Some(site_key);

            let encoding = PostingEncoding::from_u8(cur.read_u8()?)?;
            let payload_len = read_varint_usize(&mut cur, "posting payload length")?;
            let payload = cur.read_slice(payload_len)?;

            let (carriers, inline_hom, carrier_count) =
                decode_site_carriers(encoding, payload, universe, &records, &mut pbwt)?;
            let hom_alt = match inline_hom {
                Some(h) => h,
                None => decode_hom_alt_wire(&mut cur, universe, &carriers, &records)?,
            };
            skip_subset_plane(&mut cur, carrier_count, "PHASE")?;
            skip_subset_plane(&mut cur, carrier_count, "PASS")?;

            records.push(CommonBlockWireRecord {
                site_key,
                carriers,
                hom_alt,
            });
        }

        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after common-plane block"));
        }
        Ok((universe, records))
    }
}
