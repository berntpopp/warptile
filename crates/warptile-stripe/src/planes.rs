//! Per-site Common (`k_stripe >= 512`) vs Rare (`k_stripe < 512`) genotype planes,
//! delegating wire compression and point lookup to [`warptile_codec`].
//!
//! * **Common** sites (`k_stripe >= 512`) are grouped into [`PBWT_BLOCK_SITES`] (`32`-site)
//!   reset blocks encoded with [`CommonPlaneBlock`] (`2W` phased-haplotype PBWT, `16`-site
//!   direct/complement LD-difflist, portable Roaring, and deficit attribute planes).
//! * **Rare** sites (`k_stripe < 512`) are packed into `< 32 KiB` columnar v2 mini-blocks via
//!   [`RarePlaneCodec`] (`32`-site checkpoints, `FoR` delta site keys, raw `u16` carriers, and
//!   cross-site bit/nibble streams) enabling `O(log R)` zero-churn point lookups.

use std::collections::HashMap;

use croaring::Bitmap;
pub use warptile_codec::{
    CommonPlaneBlock, CommonSitePosting, EncodedCommonBlock, LD_ANCHOR_WINDOW, PostingEncoding,
    RareCarrierCall, RareMiniBlock, RarePlaneCodec, RareSiteEntry,
    WitnessEntry as CodecWitnessEntry, WitnessPlane, dequantize_gq, quantize_gq,
};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError, LocalSubjectId, STRIPE_WIDTH};

use crate::bitset::StripeBitset;
use crate::wirefmt::{check_local_bitmap, count_u64, len_u32, read_count, to_usize, write_count};

/// Number of common sites per `PBWT` block before the prefix order resets to identity.
pub const PBWT_BLOCK_SITES: u32 = 32;

/// Plane class chosen from the Super-Tile-local stripe carrier count.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum PlaneKind {
    /// `k_stripe >= 512`.
    Common = 0,
    /// `k_stripe < 512`.
    Rare = 1,
}

impl PlaneKind {
    /// Classifies a stripe-local carrier count.
    #[must_use]
    pub fn classify(k_stripe: u64) -> Self {
        if k_stripe >= u64::from(COMMON_PLANE_THRESHOLD) {
            Self::Common
        } else {
            Self::Rare
        }
    }
}

/// Carrier encoding selected for a Common site.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum CommonEncoding {
    /// Portable Roaring bitmap.
    Roaring = 0,
    /// Single-hop (direct or 1-bit complement) `XOR` LD-difflist against an in-block anchor site.
    LdDiffList = 1,
    /// Run-length encoding of carriers permuted by the `2W` `PBWT` prefix order.
    PbwtRunLength = 2,
}

impl From<PostingEncoding> for CommonEncoding {
    fn from(enc: PostingEncoding) -> Self {
        match enc {
            PostingEncoding::Roaring => Self::Roaring,
            PostingEncoding::LdDifflist => Self::LdDiffList,
            PostingEncoding::PbwtRle => Self::PbwtRunLength,
        }
    }
}

impl From<CommonEncoding> for PostingEncoding {
    fn from(enc: CommonEncoding) -> Self {
        match enc {
            CommonEncoding::Roaring => Self::Roaring,
            CommonEncoding::LdDiffList => Self::LdDifflist,
            CommonEncoding::PbwtRunLength => Self::PbwtRle,
        }
    }
}

/// Maps a `GQ` value into a 4-bit bin (`0..=15`).
#[must_use]
pub const fn gq_to_bin(gq: u8) -> u8 {
    let bin = gq / 6;
    if bin > 15 { 15 } else { bin }
}

/// Genotype plane of one allele inside one `(stripe, modality)` section.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SitePlane {
    allele_idx: u32,
    carriers: Bitmap,
    hom_alt: Bitmap,
    phased: Bitmap,
    pass: Bitmap,
    gq_bins: Vec<u8>,
}

impl SitePlane {
    /// Creates a validated site plane. `gq_bins` must be empty or rank-aligned with `carriers`
    /// (values `0..=15`); bins are dropped for Common sites, which do not store `GQ`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on out-of-stripe ids, non-subset bitplanes, or bad bins.
    pub fn new(
        allele_idx: u32,
        carriers: Bitmap,
        hom_alt: Bitmap,
        phased: Bitmap,
        pass: Bitmap,
        mut gq_bins: Vec<u8>,
    ) -> Result<Self, CoreError> {
        check_local_bitmap(&carriers, "site carriers")?;
        for (name, plane) in [("HOM_ALT", &hom_alt), ("PHASE", &phased), ("PASS", &pass)] {
            if !plane.is_subset(&carriers) {
                return Err(CoreError::Codec(format!(
                    "{name} plane is not a subset of carriers"
                )));
            }
        }
        let n = carriers.cardinality();
        if !gq_bins.is_empty() && count_u64(gq_bins.len()) != n {
            return Err(CoreError::Codec("GQ bins are not rank-aligned".to_owned()));
        }
        if gq_bins.iter().any(|&b| b > 15) {
            return Err(CoreError::Codec("GQ bin exceeds 4 bits".to_owned()));
        }
        if PlaneKind::classify(n) == PlaneKind::Common {
            gq_bins.clear();
        }
        Ok(Self {
            allele_idx,
            carriers,
            hom_alt,
            phased,
            pass,
            gq_bins,
        })
    }

    /// Converts a [`CommonSitePosting`] into a [`SitePlane`].
    ///
    /// # Errors
    /// Propagates [`Self::new`] validation errors.
    pub fn from_common_posting(posting: CommonSitePosting) -> Result<Self, CoreError> {
        Self::new(
            posting.site_key,
            posting.carriers,
            posting.hom_alt,
            posting.phased,
            posting.pass,
            Vec::new(),
        )
    }

    /// Converts this site plane into a [`CommonSitePosting`].
    #[must_use]
    pub fn to_common_posting(&self) -> CommonSitePosting {
        CommonSitePosting {
            site_key: self.allele_idx,
            carriers: self.carriers.clone(),
            hom_alt: self.hom_alt.clone(),
            phased: self.phased.clone(),
            pass: self.pass.clone(),
        }
    }

    /// Converts a [`RareSiteEntry`] into a [`SitePlane`].
    ///
    /// # Errors
    /// Propagates [`Self::new`] validation errors.
    pub fn from_rare_entry(entry: &RareSiteEntry, include_gq: bool) -> Result<Self, CoreError> {
        let k = entry.carrier_count();
        let mut carriers = Bitmap::new();
        let mut hom_alt = Bitmap::new();
        let mut phased = Bitmap::new();
        let mut pass = Bitmap::new();
        let mut gq_bins = if include_gq {
            Vec::with_capacity(k)
        } else {
            Vec::new()
        };
        for rank in 0..k {
            if let Some(call) = entry.call_at(rank) {
                let raw = u32::from(call.subject.0);
                carriers.add(raw);
                if call.hom_alt {
                    hom_alt.add(raw);
                }
                if call.phased {
                    phased.add(raw);
                }
                if call.pass {
                    pass.add(raw);
                }
                if include_gq {
                    gq_bins.push(entry.gq_nibble(rank).unwrap_or(0));
                }
            }
        }
        Self::new(entry.site_key(), carriers, hom_alt, phased, pass, gq_bins)
    }

    /// Converts a non-empty Rare [`SitePlane`] into a [`RareSiteEntry`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the site is empty or has `>= 512` carriers.
    pub fn to_rare_entry(&self) -> Result<RareSiteEntry, CoreError> {
        let mut calls = Vec::with_capacity(usize::try_from(self.k_stripe()).unwrap_or(0));
        for (rank, raw) in self.carriers.iter().enumerate() {
            let id = u16::try_from(raw)
                .map_err(|_| CoreError::Codec("rare subject id overflow".to_owned()))?;
            let bin = self.gq_bins.get(rank).copied().unwrap_or(0);
            calls.push(RareCarrierCall {
                subject: LocalSubjectId(id),
                hom_alt: self.hom_alt.contains(raw),
                phased: self.phased.contains(raw),
                pass: self.pass.contains(raw),
                gq: dequantize_gq(bin),
            });
        }
        RareSiteEntry::new(self.allele_idx, &calls)
    }

    /// Index of the allele in the Super-Tile allele directory.
    #[must_use]
    pub const fn allele_idx(&self) -> u32 {
        self.allele_idx
    }

    /// All `ALT` carriers (`het ∪ hom`).
    #[must_use]
    pub const fn carriers(&self) -> &Bitmap {
        &self.carriers
    }

    /// Homozygous `ALT` carriers.
    #[must_use]
    pub const fn hom_alt(&self) -> &Bitmap {
        &self.hom_alt
    }

    /// Phased carriers.
    #[must_use]
    pub const fn phased(&self) -> &Bitmap {
        &self.phased
    }

    /// `FILTER == PASS` carriers.
    #[must_use]
    pub const fn pass(&self) -> &Bitmap {
        &self.pass
    }

    /// Rank-aligned 4-bit `GQ` bins (Rare sites only).
    #[must_use]
    pub fn gq_bins(&self) -> &[u8] {
        &self.gq_bins
    }

    /// Heterozygous carriers (`carriers \ hom_alt`).
    #[must_use]
    pub fn het(&self) -> Bitmap {
        self.carriers.andnot(&self.hom_alt)
    }

    /// Stripe-local carrier count `k_stripe`.
    #[must_use]
    pub fn k_stripe(&self) -> u64 {
        self.carriers.cardinality()
    }

    /// Plane class of this site.
    #[must_use]
    pub fn kind(&self) -> PlaneKind {
        PlaneKind::classify(self.k_stripe())
    }
}

const SITES_WIRE_TAG: [u8; 4] = *b"WSTP";
const FLAG_ORDER_ASCENDING: u8 = 1 << 0;

/// Encodes all site planes of a modality section via [`CommonPlaneBlock`] (`32`-site reset
/// chunks) and [`RarePlaneCodec`] (`WRAR` v2 mini-blocks).
pub(crate) fn encode_sites(sites: &[SitePlane], w: &mut WireWriter) -> Result<(), CoreError> {
    let is_ascending = sites
        .windows(2)
        .all(|pair| matches!(pair, [a, b] if a.allele_idx < b.allele_idx));
    let mut sorted_refs: Vec<&SitePlane> = sites.iter().collect();
    if !is_ascending {
        sorted_refs.sort_unstable_by_key(|s| s.allele_idx);
        if sorted_refs
            .windows(2)
            .any(|pair| matches!(pair, [a, b] if a.allele_idx == b.allele_idx))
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
            (PlaneKind::Rare, 0) => empty_idxs.push(site.allele_idx),
            (PlaneKind::Rare, _) => {
                rare_entries.push(site.to_rare_entry()?);
                rare_has_gq.push(!site.gq_bins.is_empty());
            }
            (PlaneKind::Common, _) => common_postings.push(site.to_common_posting()),
        }
    }

    w.write_raw(&SITES_WIRE_TAG);
    w.write_u8(if is_ascending {
        FLAG_ORDER_ASCENDING
    } else {
        0
    });
    if !is_ascending {
        write_count(w, sites.len(), "site order count")?;
        for s in sites {
            w.write_u32(s.allele_idx);
        }
    }

    write_count(w, empty_idxs.len(), "empty site count")?;
    for idx in empty_idxs {
        w.write_u32(idx);
    }

    let block_stride = usize::try_from(PBWT_BLOCK_SITES).unwrap_or(32);
    let chunks: Vec<&[CommonSitePosting]> = common_postings.chunks(block_stride).collect();
    let mut common_data = WireWriter::new();
    let mut common_dir: Vec<(u32, u32, u32, u32)> = Vec::with_capacity(chunks.len());
    for chunk in chunks {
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
    write_count(w, common_dir.len(), "common block count")?;
    for (first, last, off, len) in common_dir {
        w.write_u32(first);
        w.write_u32(last);
        w.write_u32(off);
        w.write_u32(len);
    }
    w.write_bytes_u32(common_data.as_slice())?;

    write_count(w, rare_entries.len(), "rare site count")?;
    if !rare_entries.is_empty() {
        let mut gq_flags = vec![0_u8; rare_has_gq.len().div_ceil(8)];
        for (i, &has) in rare_has_gq.iter().enumerate() {
            if has && let Some(byte) = gq_flags.get_mut(i / 8) {
                *byte |= 1 << (i % 8);
            }
        }
        w.write_raw(&gq_flags);
        let rare_bytes = RarePlaneCodec::encode(&rare_entries)?;
        w.write_bytes_u32(&rare_bytes)?;
    }
    Ok(())
}

/// Decodes all sites written by [`encode_sites`].
pub(crate) fn decode_sites(cur: &mut WireCursor<'_>) -> Result<Vec<SitePlane>, CoreError> {
    if cur.read_array::<4>()? != SITES_WIRE_TAG {
        return Err(CoreError::Codec("invalid site section magic".to_owned()));
    }
    let flags = cur.read_u8()?;
    let is_ascending = flags & FLAG_ORDER_ASCENDING != 0;
    if flags & !FLAG_ORDER_ASCENDING != 0 {
        return Err(CoreError::Codec(format!("unknown site flags {flags:#04x}")));
    }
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
    let mut by_idx: HashMap<u32, SitePlane> = HashMap::new();
    let mut prev_empty: Option<u32> = None;
    for _ in 0..empty_count {
        let idx = cur.read_u32()?;
        if prev_empty.is_some_and(|p| idx <= p) {
            return Err(CoreError::Codec("empty site keys not ascending".to_owned()));
        }
        prev_empty = Some(idx);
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

    decode_common_blocks(cur, &mut by_idx)?;

    let rare_count = read_count(cur, 1, "rare site count")?;
    if rare_count > 0 {
        let gq_flags = cur.read_slice(rare_count.div_ceil(8))?;
        let rare_payload = cur.read_bytes_u32()?;
        let entries = RarePlaneCodec::decode(rare_payload)?;
        if entries.len() != rare_count {
            return Err(CoreError::Codec("rare site count mismatch".to_owned()));
        }
        for (i, entry) in entries.iter().enumerate() {
            let has_gq = gq_flags
                .get(i / 8)
                .is_some_and(|byte| (byte >> (i % 8)) & 1 == 1);
            let plane = SitePlane::from_rare_entry(entry, has_gq)?;
            if by_idx.insert(plane.allele_idx, plane).is_some() {
                return Err(CoreError::Codec(
                    "duplicate rare/common site plane".to_owned(),
                ));
            }
        }
    }

    if let Some(order) = explicit_order {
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

fn decode_common_blocks(
    cur: &mut WireCursor<'_>,
    by_idx: &mut HashMap<u32, SitePlane>,
) -> Result<(), CoreError> {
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
    let common_payload = cur.read_bytes_u32()?;
    let mut prev_common_last: Option<u32> = None;
    for (first, last, off, len) in common_dir {
        if first > last || prev_common_last.is_some_and(|p| first <= p) {
            return Err(CoreError::Codec(
                "common block directory ranges out of order".to_owned(),
            ));
        }
        prev_common_last = Some(last);
        let start = to_usize(off, "common block offset")?;
        let end = start
            .checked_add(to_usize(len, "common block len")?)
            .ok_or(CoreError::IntegerOverflow {
                context: "common block end",
            })?;
        let slice = common_payload.get(start..end).ok_or_else(|| {
            CoreError::Codec("common block directory out of payload bounds".to_owned())
        })?;
        let decoded = CommonPlaneBlock::decode_wire(slice)?;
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
    Ok(())
}

/// Zero-copy point lookup of `allele_idx` inside an [`encode_sites`] payload, populating
/// `(het_out, hom_out)` directly without decoding unrelated sites. Returns `Ok(true)` if
/// `allele_idx` had at least one carrier.
pub(crate) fn lookup_site_carriers_in_wire(
    cur: &mut WireCursor<'_>,
    allele_idx: u32,
    het_out: &mut StripeBitset,
    hom_out: &mut StripeBitset,
) -> Result<bool, CoreError> {
    if cur.read_array::<4>()? != SITES_WIRE_TAG {
        return Err(CoreError::Codec("invalid site section magic".to_owned()));
    }
    let flags = cur.read_u8()?;
    if flags & !FLAG_ORDER_ASCENDING != 0 {
        return Err(CoreError::Codec(format!("unknown site flags {flags:#04x}")));
    }
    if flags & FLAG_ORDER_ASCENDING == 0 {
        let n = read_count(cur, 4, "site order count")?;
        let _ = cur.read_slice(n.saturating_mul(4))?;
    }
    let empty_count = read_count(cur, 4, "empty site count")?;
    let _ = cur.read_slice(empty_count.saturating_mul(4))?;

    let common_blocks = read_count(cur, 16, "common block count")?;
    let mut target_common: Option<(u32, u32)> = None;
    for _ in 0..common_blocks {
        let first = cur.read_u32()?;
        let last = cur.read_u32()?;
        let off = cur.read_u32()?;
        let len = cur.read_u32()?;
        if first <= allele_idx && allele_idx <= last {
            target_common = Some((off, len));
        }
    }
    let common_payload = cur.read_bytes_u32()?;
    if let Some((off, len)) = target_common {
        let start = to_usize(off, "common block offset")?;
        let end = start
            .checked_add(to_usize(len, "common block len")?)
            .ok_or(CoreError::IntegerOverflow {
                context: "common block end",
            })?;
        let slice = common_payload.get(start..end).ok_or_else(|| {
            CoreError::Codec("common block directory out of payload bounds".to_owned())
        })?;
        let block = CommonPlaneBlock::decode_wire(slice)?;
        if let Some(site) = block.site(allele_idx) {
            hom_out.fill_from_roaring(&site.hom_alt)?;
            let het = site.carriers.andnot(&site.hom_alt);
            het_out.fill_from_roaring(&het)?;
            return Ok(true);
        }
    }

    let rare_count = read_count(cur, 1, "rare site count")?;
    if rare_count > 0 {
        let _ = cur.read_slice(rare_count.div_ceil(8))?;
        let rare_payload = cur.read_bytes_u32()?;
        if let Some(entry) = RarePlaneCodec::lookup(rare_payload, allele_idx)? {
            for rank in 0..entry.carrier_count() {
                if let Some(call) = entry.call_at(rank) {
                    if call.hom_alt {
                        hom_out.set(call.subject);
                    } else {
                        het_out.set(call.subject);
                    }
                }
            }
            return Ok(entry.carrier_count() > 0);
        }
    }
    Ok(false)
}
