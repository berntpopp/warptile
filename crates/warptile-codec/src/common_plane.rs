//! Common Plane (`k_stripe >= 512`) posting codec for `LocalSubjectId` sets inside a stripe.
//!
//! A [`CommonPlaneBlock`] holds consecutive common sites in sorted anchor order. Each site's
//! carrier set is encoded with whichever of three [`PostingEncoding`]s yields the smallest
//! payload:
//!
//! * [`PostingEncoding::PbwtRle`]: run lengths of the carrier indicator taken in the
//!   positional Burrows–Wheeler (PBWT) order. The permutation starts as the identity at the
//!   beginning of every block (block-resetting) and is advanced by a stable `0`-before-`1`
//!   partition after every site, regardless of the encoding chosen for that site.
//! * [`PostingEncoding::LdDifflist`]: symmetric difference (`XOR`) against an earlier in-block
//!   anchor site, stored as sorted `u16` gaps. Anchors are never themselves difflists, so any
//!   difflist site is at most a single hop from a self-contained posting.
//! * [`PostingEncoding::Roaring`]: run-optimized portable `croaring::Bitmap` serialization.
//!
//! `HOM_ALT`, `PHASE`, and `PASS` attribute planes are stored per site as portable Roaring
//! bitmaps that must be subsets of the site's carriers.

use croaring::Bitmap;
use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError, STRIPE_WIDTH};

use crate::wire_ext::{
    bitmap_from_portable, bitmap_to_u16s, codec_err, ensure_subject_bound, expect_tag,
    portable_bytes, read_count, read_subject_bitmap, read_u16_gaps, read_varint_u32,
    read_varint_usize, u16s_to_bitmap, write_bitmap, write_len, write_tag, write_u16_gaps,
};

const COMMON_BLOCK_TAG: [u8; 4] = *b"WCMP";
/// Number of preceding non-difflist sites considered as LD-difflist anchors.
pub const LD_ANCHOR_WINDOW: usize = 16;

/// Per-site carrier posting encoding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum PostingEncoding {
    /// Block-resetting PBWT run-length encoding.
    PbwtRle = 0,
    /// Single-hop LD-difflist against an in-block anchor site.
    LdDifflist = 1,
    /// Portable Roaring bitmap.
    Roaring = 2,
}

impl PostingEncoding {
    /// Parses a wire discriminant.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unknown discriminants.
    pub fn from_u8(value: u8) -> Result<Self, CoreError> {
        match value {
            0 => Ok(Self::PbwtRle),
            1 => Ok(Self::LdDifflist),
            2 => Ok(Self::Roaring),
            other => Err(codec_err(format!("unknown posting encoding {other}"))),
        }
    }

    /// Returns the wire discriminant.
    #[must_use]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }
}

/// One common site: carriers plus rank-free `HOM_ALT` / `PHASE` / `PASS` attribute planes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CommonSitePosting {
    /// Strictly increasing site key in anchor order (window offset or allele ordinal).
    pub site_key: u32,
    /// Carrier `LocalSubjectId`s.
    pub carriers: Bitmap,
    /// Homozygous-alternate carriers (subset of `carriers`).
    pub hom_alt: Bitmap,
    /// Phased carriers (subset of `carriers`).
    pub phased: Bitmap,
    /// `FILTER == PASS` carriers (subset of `carriers`).
    pub pass: Bitmap,
}

impl CommonSitePosting {
    /// Creates a site with empty attribute planes.
    #[must_use]
    pub fn new(site_key: u32, carriers: Bitmap) -> Self {
        Self {
            site_key,
            carriers,
            hom_alt: Bitmap::new(),
            phased: Bitmap::new(),
            pass: Bitmap::new(),
        }
    }

    /// Returns the stripe-local carrier count `k_stripe`.
    #[must_use]
    pub fn carrier_count(&self) -> u64 {
        self.carriers.cardinality()
    }
}

/// Result of encoding a [`CommonPlaneBlock`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EncodedCommonBlock {
    /// Serialized block.
    pub bytes: Vec<u8>,
    /// Encoding auto-selected for each site, in site order.
    pub encodings: Vec<PostingEncoding>,
}

/// A PBWT reset block of common sites over a stripe-local universe of `universe` subjects.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CommonPlaneBlock {
    /// Number of stripe-local subject slots (`1..=65_536`); every carrier is `< universe`.
    pub universe: u32,
    /// Sites in strictly increasing `site_key` order.
    pub sites: Vec<CommonSitePosting>,
}

/// Positional prefix order used by the PBWT run-length encoding.
struct PbwtState {
    perm: Vec<u16>,
}

impl PbwtState {
    fn identity(universe: u32) -> Result<Self, CoreError> {
        let perm = (0..universe)
            .map(|v| {
                u16::try_from(v).map_err(|_| CoreError::IntegerOverflow {
                    context: "PBWT universe",
                })
            })
            .collect::<Result<Vec<u16>, CoreError>>()?;
        Ok(Self { perm })
    }

    fn bit(member: &[bool], subject: u16) -> bool {
        member.get(usize::from(subject)).copied().unwrap_or(false)
    }

    /// Run lengths of the indicator in PBWT order, alternating and starting with zeros.
    fn runs(&self, member: &[bool]) -> Vec<u32> {
        let mut runs = Vec::new();
        let mut current = false;
        let mut len: u32 = 0;
        for &subject in &self.perm {
            let bit = Self::bit(member, subject);
            if bit == current {
                len += 1;
            } else {
                runs.push(len);
                current = bit;
                len = 1;
            }
        }
        runs.push(len);
        runs
    }

    fn advance(&mut self, member: &[bool]) {
        let (mut zeros, ones): (Vec<u16>, Vec<u16>) = self
            .perm
            .iter()
            .partition(|&&subject| !Self::bit(member, subject));
        zeros.extend_from_slice(&ones);
        self.perm = zeros;
    }

    fn decode(&self, runs: &[u32]) -> Result<Bitmap, CoreError> {
        let mut carriers = Vec::new();
        let mut iter = self.perm.iter();
        let mut bit = false;
        for &len in runs {
            for _ in 0..len {
                let subject = iter
                    .next()
                    .ok_or_else(|| codec_err("PBWT runs exceed universe"))?;
                if bit {
                    carriers.push(u32::from(*subject));
                }
            }
            bit = !bit;
        }
        if iter.next().is_some() {
            return Err(codec_err("PBWT runs do not cover universe"));
        }
        carriers.sort_unstable();
        Ok(Bitmap::of(&carriers))
    }
}

fn membership(carriers: &Bitmap, universe: u32) -> Vec<bool> {
    let mut member = vec![false; usize::try_from(universe).unwrap_or(0)];
    for subject in carriers.iter() {
        if let Some(slot) = usize::try_from(subject)
            .ok()
            .and_then(|i| member.get_mut(i))
        {
            *slot = true;
        }
    }
    member
}

fn pbwt_payload(runs: &[u32]) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    write_len(&mut w, runs.len(), "PBWT run count")?;
    let explicit = runs.len().saturating_sub(1);
    for &len in runs.iter().take(explicit) {
        w.write_varint_u64(u64::from(len));
    }
    Ok(w.into_bytes())
}

fn decode_pbwt_runs(payload: &[u8], universe: u32) -> Result<Vec<u32>, CoreError> {
    let mut cur = WireCursor::new(payload);
    let count = read_varint_usize(&mut cur, "PBWT run count")?;
    if count == 0 {
        return Err(codec_err("PBWT posting without runs"));
    }
    let explicit = count - 1;
    if explicit > cur.remaining() {
        return Err(codec_err("PBWT run count exceeds payload"));
    }
    let mut runs = Vec::with_capacity(count);
    let mut total: u32 = 0;
    for idx in 0..explicit {
        let len = read_varint_u32(&mut cur, "PBWT run length")?;
        if idx > 0 && len == 0 {
            return Err(codec_err("non-canonical empty PBWT run"));
        }
        total = total
            .checked_add(len)
            .filter(|&t| t <= universe)
            .ok_or_else(|| codec_err("PBWT runs exceed universe"))?;
        runs.push(len);
    }
    let last = universe - total;
    if count > 1 && last == 0 {
        return Err(codec_err("non-canonical empty trailing PBWT run"));
    }
    runs.push(last);
    if !cur.is_eof() {
        return Err(codec_err("trailing bytes in PBWT payload"));
    }
    Ok(runs)
}

fn difflist_payload(back: usize, diff: &Bitmap) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    write_len(&mut w, back, "LD anchor distance")?;
    write_u16_gaps(&mut w, &bitmap_to_u16s(diff)?)?;
    Ok(w.into_bytes())
}

fn roaring_payload(carriers: &Bitmap) -> Vec<u8> {
    portable_bytes(carriers)
}

/// Picks the best LD anchor among the preceding non-difflist sites.
fn best_anchor(
    index: usize,
    sites: &[CommonSitePosting],
    encodings: &[PostingEncoding],
) -> Option<(usize, Bitmap)> {
    let start = index.saturating_sub(LD_ANCHOR_WINDOW);
    let site = sites.get(index)?;
    let mut best: Option<(u64, usize, Bitmap)> = None;
    for j in (start..index).rev() {
        if encodings.get(j) == Some(&PostingEncoding::LdDifflist) {
            continue;
        }
        let Some(anchor) = sites.get(j) else { continue };
        let card = site.carriers.xor_cardinality(&anchor.carriers);
        if best.as_ref().is_none_or(|(c, _, _)| card < *c) {
            best = Some((card, j, site.carriers.xor(&anchor.carriers)));
        }
    }
    best.map(|(_, j, diff)| (index - j, diff))
}

impl CommonPlaneBlock {
    /// Creates an empty block over `universe` subject slots.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] unless `1 <= universe <= 65_536`.
    pub fn new(universe: u32) -> Result<Self, CoreError> {
        if universe == 0 || universe > STRIPE_WIDTH {
            return Err(codec_err(format!(
                "common-plane universe {universe} outside 1..={STRIPE_WIDTH}"
            )));
        }
        Ok(Self {
            universe,
            sites: Vec::new(),
        })
    }

    /// Looks up a site by key (binary search).
    #[must_use]
    pub fn site(&self, site_key: u32) -> Option<&CommonSitePosting> {
        self.sites
            .binary_search_by_key(&site_key, |s| s.site_key)
            .ok()
            .and_then(|i| self.sites.get(i))
    }

    /// Validates universe bounds, key order, the `k_stripe >= 512` threshold, and subsets.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] describing the first violation.
    pub fn validate(&self) -> Result<(), CoreError> {
        if self.universe == 0 || self.universe > STRIPE_WIDTH {
            return Err(codec_err("common-plane universe outside 1..=65536"));
        }
        let mut prev: Option<u32> = None;
        for site in &self.sites {
            if prev.is_some_and(|p| site.site_key <= p) {
                return Err(codec_err("common-plane site keys must strictly increase"));
            }
            prev = Some(site.site_key);
            if site.carrier_count() < u64::from(COMMON_PLANE_THRESHOLD) {
                return Err(codec_err(format!(
                    "site {} has k_stripe {} < {COMMON_PLANE_THRESHOLD}; route to Rare Plane",
                    site.site_key,
                    site.carrier_count()
                )));
            }
            ensure_subject_bound(&site.carriers, self.universe)?;
            for (name, plane) in [
                ("HOM_ALT", &site.hom_alt),
                ("PHASE", &site.phased),
                ("PASS", &site.pass),
            ] {
                if !plane.is_subset(&site.carriers) {
                    return Err(codec_err(format!(
                        "{name} plane of site {} is not a subset of its carriers",
                        site.site_key
                    )));
                }
            }
        }
        Ok(())
    }

    /// Encodes the block, auto-selecting the smallest posting encoding per site.
    ///
    /// # Errors
    /// Returns a validation or framing error.
    pub fn encode(&self) -> Result<EncodedCommonBlock, CoreError> {
        self.validate()?;
        let mut w = WireWriter::new();
        write_tag(&mut w, COMMON_BLOCK_TAG);
        w.write_u32(self.universe);
        write_len(&mut w, self.sites.len(), "common-plane site count")?;
        let mut pbwt = PbwtState::identity(self.universe)?;
        let mut encodings: Vec<PostingEncoding> = Vec::with_capacity(self.sites.len());
        let mut prev_key: Option<u32> = None;
        for (index, site) in self.sites.iter().enumerate() {
            let member = membership(&site.carriers, self.universe);
            let mut best = (PostingEncoding::Roaring, roaring_payload(&site.carriers));
            if let Some((back, diff)) = best_anchor(index, &self.sites, &encodings) {
                let candidate = difflist_payload(back, &diff)?;
                if candidate.len() < best.1.len() {
                    best = (PostingEncoding::LdDifflist, candidate);
                }
            }
            let pbwt_bytes = pbwt_payload(&pbwt.runs(&member))?;
            if pbwt_bytes.len() < best.1.len() {
                best = (PostingEncoding::PbwtRle, pbwt_bytes);
            }
            pbwt.advance(&member);
            let gap = prev_key.map_or(site.site_key, |p| site.site_key - p);
            prev_key = Some(site.site_key);
            w.write_varint_u64(u64::from(gap));
            w.write_u8(best.0.as_u8());
            write_len(&mut w, best.1.len(), "posting payload length")?;
            w.write_raw(&best.1);
            write_bitmap(&mut w, &site.hom_alt)?;
            write_bitmap(&mut w, &site.phased)?;
            write_bitmap(&mut w, &site.pass)?;
            encodings.push(best.0);
        }
        Ok(EncodedCommonBlock {
            bytes: w.into_bytes(),
            encodings,
        })
    }

    /// Encodes the block and returns only the bytes.
    ///
    /// # Errors
    /// See [`Self::encode`].
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        self.encode().map(|e| e.bytes)
    }

    /// Decodes a block written by [`Self::encode`].
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        Self::decode_with_encodings(bytes).map(|(block, _)| block)
    }

    /// Decodes a block and also reports each site's posting encoding.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_with_encodings(bytes: &[u8]) -> Result<(Self, Vec<PostingEncoding>), CoreError> {
        let mut cur = WireCursor::new(bytes);
        expect_tag(&mut cur, COMMON_BLOCK_TAG)?;
        let mut block = Self::new(cur.read_u32()?)?;
        let count = read_count(&mut cur, 6, "common-plane site count")?;
        let mut pbwt = PbwtState::identity(block.universe)?;
        let mut encodings: Vec<PostingEncoding> = Vec::with_capacity(count);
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
            let carriers = block.decode_carriers(encoding, payload, &pbwt, &encodings)?;
            ensure_subject_bound(&carriers, block.universe)?;
            pbwt.advance(&membership(&carriers, block.universe));
            let site = CommonSitePosting {
                site_key,
                carriers,
                hom_alt: read_subject_bitmap(&mut cur, block.universe)?,
                phased: read_subject_bitmap(&mut cur, block.universe)?,
                pass: read_subject_bitmap(&mut cur, block.universe)?,
            };
            block.sites.push(site);
            encodings.push(encoding);
        }
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after common-plane block"));
        }
        block.validate()?;
        Ok((block, encodings))
    }

    fn decode_carriers(
        &self,
        encoding: PostingEncoding,
        payload: &[u8],
        pbwt: &PbwtState,
        encodings: &[PostingEncoding],
    ) -> Result<Bitmap, CoreError> {
        match encoding {
            PostingEncoding::Roaring => bitmap_from_portable(payload),
            PostingEncoding::PbwtRle => pbwt.decode(&decode_pbwt_runs(payload, self.universe)?),
            PostingEncoding::LdDifflist => {
                let mut cur = WireCursor::new(payload);
                let back = read_varint_usize(&mut cur, "LD anchor distance")?;
                let diff = u16s_to_bitmap(&read_u16_gaps(&mut cur)?);
                if !cur.is_eof() {
                    return Err(codec_err("trailing bytes in LD-difflist payload"));
                }
                let index = self.sites.len();
                let anchor_idx = index
                    .checked_sub(back)
                    .filter(|_| back > 0)
                    .ok_or_else(|| codec_err("LD anchor distance out of block"))?;
                if encodings.get(anchor_idx) == Some(&PostingEncoding::LdDifflist) {
                    return Err(codec_err("LD-difflist anchor must not be a difflist"));
                }
                let anchor = self
                    .sites
                    .get(anchor_idx)
                    .ok_or_else(|| codec_err("LD anchor site missing"))?;
                Ok(anchor.carriers.xor(&diff))
            }
        }
    }
}
