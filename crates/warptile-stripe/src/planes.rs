//! Per-site Common (`k_stripe >= 512`) vs Rare (`k_stripe < 512`) genotype planes.
//!
//! * **Rare** sites store sorted unboxed `u16` `LocalSubjectId` lists plus rank-aligned
//!   `HOM_ALT`/`PHASE`/`PASS` bitplanes and optional 4-bit `GQ` bins.
//! * **Common** sites pick, per site, the smallest of: portable Roaring, single-hop
//!   LD-difflist (`XOR` against the previous in-block common site), or block-resetting
//!   positional-BWT (`PBWT`) run-length encoding; paired with Roaring `HOM_ALT`/`PHASE`/`PASS`.

use croaring::Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError, LocalSubjectId};

use crate::bitset::StripeBitset;
use crate::wirefmt::{
    check_local_bitmap, count_u64, read_bitmap, read_count, write_bitmap, write_count,
};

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
    /// Sorted `u16` gap list of `XOR` against the previous in-block common site.
    LdDiffList = 1,
    /// Run-length encoding of carriers permuted by the `PBWT` prefix order.
    PbwtRunLength = 2,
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

/// Sequential `PBWT` prefix-order state shared by encoder and decoder within a section.
pub(crate) struct PbwtState {
    prefix: Vec<u16>,
    common_seen: u32,
    prev: Option<StripeBitset>,
}

impl PbwtState {
    pub(crate) fn new() -> Self {
        Self {
            prefix: (0..=u16::MAX).collect(),
            common_seen: 0,
            prev: None,
        }
    }

    /// Resets the prefix order and LD anchor at every block boundary.
    fn begin_site(&mut self) {
        if self.common_seen.is_multiple_of(PBWT_BLOCK_SITES) {
            self.prefix = (0..=u16::MAX).collect();
            self.prev = None;
        }
    }

    /// Stable-partitions the prefix order by the site's carrier bit and records the LD anchor.
    fn finish_site(&mut self, carriers: StripeBitset) {
        let (zeros, ones): (Vec<u16>, Vec<u16>) = self
            .prefix
            .iter()
            .partition(|&&id| !carriers.contains(LocalSubjectId(id)));
        self.prefix = zeros;
        self.prefix.extend(ones);
        self.prev = Some(carriers);
        self.common_seen = self.common_seen.wrapping_add(1);
    }

    fn encode_runs(&self, carriers: &StripeBitset, w: &mut WireWriter) -> Result<(), CoreError> {
        let mut runs: Vec<u64> = Vec::new();
        let mut first = None;
        let mut current = false;
        let mut run = 0_u64;
        for &id in &self.prefix {
            let bit = carriers.contains(LocalSubjectId(id));
            if first.is_none() {
                first = Some(bit);
                current = bit;
            }
            if bit == current {
                run += 1;
            } else {
                runs.push(run);
                current = bit;
                run = 1;
            }
        }
        runs.push(run);
        w.write_u8(u8::from(first.unwrap_or(false)));
        write_count(w, runs.len(), "PBWT run count")?;
        for r in runs {
            w.write_varint_u64(r);
        }
        Ok(())
    }

    fn decode_runs(&self, cur: &mut WireCursor<'_>) -> Result<StripeBitset, CoreError> {
        let mut bit = crate::wirefmt::read_bool(cur)?;
        let count = read_count(cur, 1, "PBWT run count")?;
        let mut out = StripeBitset::new();
        let mut ids = self.prefix.iter();
        let mut total = 0_u64;
        for _ in 0..count {
            let run = cur.read_varint_u64()?;
            total = total.saturating_add(run);
            for _ in 0..run {
                let id = ids
                    .next()
                    .ok_or_else(|| CoreError::Codec("PBWT runs exceed stripe width".to_owned()))?;
                if bit {
                    out.set(LocalSubjectId(*id));
                }
            }
            bit = !bit;
        }
        if total != count_u64(self.prefix.len()) {
            return Err(CoreError::Codec(
                "PBWT runs do not cover the stripe".to_owned(),
            ));
        }
        Ok(out)
    }
}

fn encode_ld_difflist(xor: &StripeBitset, w: &mut WireWriter) -> Result<(), CoreError> {
    let ids: Vec<u16> = xor.iter_ones().map(|id| id.0).collect();
    write_count(w, ids.len(), "LD-difflist count")?;
    let mut prev = 0_u16;
    for (i, id) in ids.into_iter().enumerate() {
        let gap = if i == 0 { id } else { id.wrapping_sub(prev) };
        w.write_varint_u64(u64::from(gap));
        prev = id;
    }
    Ok(())
}

fn decode_ld_difflist(cur: &mut WireCursor<'_>) -> Result<StripeBitset, CoreError> {
    let count = read_count(cur, 1, "LD-difflist count")?;
    let mut out = StripeBitset::new();
    let mut acc = 0_u64;
    for i in 0..count {
        let gap = cur.read_varint_u64()?;
        if i > 0 && gap == 0 {
            return Err(CoreError::Codec(
                "LD-difflist gaps must be positive".to_owned(),
            ));
        }
        acc = acc.saturating_add(gap);
        let id = u16::try_from(acc)
            .map_err(|_| CoreError::Codec("LD-difflist id overflow".to_owned()))?;
        out.set(LocalSubjectId(id));
    }
    Ok(out)
}

/// Encodes a Common site's carriers with the smallest encoding; returns the choice.
fn encode_common_carriers(
    site: &SitePlane,
    state: &mut PbwtState,
    w: &mut WireWriter,
) -> Result<CommonEncoding, CoreError> {
    state.begin_site();
    let dense = StripeBitset::from_roaring(&site.carriers)?;
    let mut roaring = WireWriter::new();
    write_bitmap(&mut roaring, &site.carriers)?;
    let mut best = (CommonEncoding::Roaring, roaring);
    if let Some(prev) = &state.prev {
        let mut ld = WireWriter::new();
        encode_ld_difflist(&dense.xor(prev), &mut ld)?;
        if ld.len() < best.1.len() {
            best = (CommonEncoding::LdDiffList, ld);
        }
    }
    let mut pbwt = WireWriter::new();
    state.encode_runs(&dense, &mut pbwt)?;
    if pbwt.len() < best.1.len() {
        best = (CommonEncoding::PbwtRunLength, pbwt);
    }
    w.write_raw(best.1.as_slice());
    state.finish_site(dense);
    Ok(best.0)
}

fn decode_common_carriers(
    encoding: CommonEncoding,
    state: &mut PbwtState,
    cur: &mut WireCursor<'_>,
) -> Result<Bitmap, CoreError> {
    state.begin_site();
    let dense = match encoding {
        CommonEncoding::Roaring => StripeBitset::from_roaring(&read_bitmap(cur)?)?,
        CommonEncoding::LdDiffList => {
            let prev = state.prev.as_ref().ok_or_else(|| {
                CoreError::Codec("LD-difflist without in-block anchor".to_owned())
            })?;
            decode_ld_difflist(cur)?.xor(prev)
        }
        CommonEncoding::PbwtRunLength => state.decode_runs(cur)?,
    };
    let carriers = dense.to_roaring();
    state.finish_site(dense);
    Ok(carriers)
}

fn pack_rank_bits(ids: &[u16], plane: &Bitmap) -> Vec<u8> {
    let mut out = vec![0_u8; ids.len().div_ceil(8)];
    for (i, id) in ids.iter().enumerate() {
        if plane.contains(u32::from(*id))
            && let Some(byte) = out.get_mut(i / 8)
        {
            *byte |= 1 << (i % 8);
        }
    }
    out
}

fn unpack_rank_bits(ids: &[u16], packed: &[u8]) -> Bitmap {
    ids.iter()
        .enumerate()
        .filter(|(i, _)| packed.get(i / 8).is_some_and(|b| b & (1 << (i % 8)) != 0))
        .map(|(_, id)| u32::from(*id))
        .collect()
}

fn encode_rare(site: &SitePlane, w: &mut WireWriter) -> Result<(), CoreError> {
    let ids: Vec<u16> = site
        .carriers
        .iter()
        .map(|v| u16::try_from(v).map_err(|_| CoreError::Codec("rare id overflow".to_owned())))
        .collect::<Result<_, _>>()?;
    let n = u16::try_from(ids.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "rare carrier count",
    })?;
    w.write_u16(n);
    for &id in &ids {
        w.write_u16(id);
    }
    w.write_raw(&pack_rank_bits(&ids, &site.hom_alt));
    w.write_raw(&pack_rank_bits(&ids, &site.phased));
    w.write_raw(&pack_rank_bits(&ids, &site.pass));
    w.write_u8(u8::from(!site.gq_bins.is_empty()));
    for pair in site.gq_bins.chunks(2) {
        let lo = pair.first().copied().unwrap_or(0);
        let hi = pair.get(1).copied().unwrap_or(0);
        w.write_u8(lo | (hi << 4));
    }
    Ok(())
}

fn decode_rare(allele_idx: u32, cur: &mut WireCursor<'_>) -> Result<SitePlane, CoreError> {
    let n = usize::from(cur.read_u16()?);
    if count_u64(n) >= u64::from(COMMON_PLANE_THRESHOLD) {
        return Err(CoreError::Codec(
            "rare plane holds >= 512 carriers".to_owned(),
        ));
    }
    let ids: Vec<u16> = (0..n).map(|_| cur.read_u16()).collect::<Result<_, _>>()?;
    if ids.windows(2).any(|p| matches!(p, [a, b] if a >= b)) {
        return Err(CoreError::Codec(
            "rare ids are not strictly ascending".to_owned(),
        ));
    }
    let width = n.div_ceil(8);
    let hom = unpack_rank_bits(&ids, cur.read_slice(width)?);
    let phased = unpack_rank_bits(&ids, cur.read_slice(width)?);
    let pass = unpack_rank_bits(&ids, cur.read_slice(width)?);
    let has_gq = crate::wirefmt::read_bool(cur)?;
    let mut gq_bins = Vec::new();
    if has_gq {
        for byte in cur.read_slice(n.div_ceil(2))? {
            gq_bins.push(byte & 0x0f);
            gq_bins.push(byte >> 4);
        }
        gq_bins.truncate(n);
    }
    let carriers: Bitmap = ids.iter().map(|&id| u32::from(id)).collect();
    SitePlane::new(allele_idx, carriers, hom, phased, pass, gq_bins)
}

/// Encodes an offset-indexed site directory followed by per-site payloads.
///
/// Directory entry: `allele_idx u32 | kind u8 | encoding u8 | offset u32 | len u32`.
pub(crate) fn encode_sites(sites: &[SitePlane], w: &mut WireWriter) -> Result<(), CoreError> {
    let mut state = PbwtState::new();
    let mut payload = WireWriter::new();
    let mut directory = Vec::with_capacity(sites.len());
    for site in sites {
        let offset = crate::wirefmt::len_u32(payload.len(), "site payload offset")?;
        let kind = site.kind();
        let encoding = match kind {
            PlaneKind::Rare => {
                encode_rare(site, &mut payload)?;
                u8::MAX
            }
            PlaneKind::Common => {
                let enc = encode_common_carriers(site, &mut state, &mut payload)? as u8;
                write_bitmap(&mut payload, &site.hom_alt)?;
                write_bitmap(&mut payload, &site.phased)?;
                write_bitmap(&mut payload, &site.pass)?;
                enc
            }
        };
        let end = crate::wirefmt::len_u32(payload.len(), "site payload offset")?;
        directory.push((site.allele_idx, kind as u8, encoding, offset, end - offset));
    }
    write_count(w, directory.len(), "site count")?;
    for (idx, kind, enc, off, len) in directory {
        w.write_u32(idx);
        w.write_u8(kind);
        w.write_u8(enc);
        w.write_u32(off);
        w.write_u32(len);
    }
    w.write_bytes_u32(payload.as_slice())
}

/// Decodes sites written by [`encode_sites`].
pub(crate) fn decode_sites(cur: &mut WireCursor<'_>) -> Result<Vec<SitePlane>, CoreError> {
    let count = read_count(cur, 14, "site count")?;
    let mut directory = Vec::with_capacity(count);
    for _ in 0..count {
        directory.push((
            cur.read_u32()?,
            cur.read_u8()?,
            cur.read_u8()?,
            cur.read_u32()?,
            cur.read_u32()?,
        ));
    }
    let payload = cur.read_bytes_u32()?;
    let mut state = PbwtState::new();
    let mut sites = Vec::with_capacity(count);
    for (idx, kind, enc, off, len) in directory {
        let start = crate::wirefmt::to_usize(off, "site offset")?;
        let end = start
            .checked_add(crate::wirefmt::to_usize(len, "site len")?)
            .ok_or(CoreError::IntegerOverflow {
                context: "site end",
            })?;
        let bytes = payload
            .get(start..end)
            .ok_or_else(|| CoreError::Codec("site directory points outside payload".to_owned()))?;
        let mut sub = WireCursor::new(bytes);
        let site = match (kind, enc) {
            (1, u8::MAX) => decode_rare(idx, &mut sub)?,
            (0, 0..=2) => decode_common_site(idx, enc, &mut state, &mut sub)?,
            _ => {
                return Err(CoreError::Codec(format!(
                    "invalid site kind/encoding {kind}/{enc}"
                )));
            }
        };
        crate::wirefmt::expect_eof(&sub, "site payload")?;
        sites.push(site);
    }
    Ok(sites)
}

fn decode_common_site(
    idx: u32,
    enc: u8,
    state: &mut PbwtState,
    cur: &mut WireCursor<'_>,
) -> Result<SitePlane, CoreError> {
    let encoding = match enc {
        0 => CommonEncoding::Roaring,
        1 => CommonEncoding::LdDiffList,
        _ => CommonEncoding::PbwtRunLength,
    };
    let carriers = decode_common_carriers(encoding, state, cur)?;
    if PlaneKind::classify(carriers.cardinality()) != PlaneKind::Common {
        return Err(CoreError::Codec(
            "common plane holds < 512 carriers".to_owned(),
        ));
    }
    let hom = read_bitmap(cur)?;
    let phased = read_bitmap(cur)?;
    let pass = read_bitmap(cur)?;
    SitePlane::new(idx, carriers, hom, phased, pass, Vec::new())
}
