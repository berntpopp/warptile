//! Per-site Common (`k_stripe >= 512`) vs Rare (`k_stripe < 512`) genotype planes,
//! delegating wire compression and point lookup to [`warptile_codec`].
//!
//! * **Common** sites (`k_stripe >= 512`) are grouped into [`PBWT_BLOCK_SITES`] (`32`-site)
//!   reset blocks encoded with [`CommonPlaneBlock`] (`2W` phased-haplotype PBWT, `16`-site
//!   direct/complement LD-difflist, portable Roaring, and deficit attribute planes).
//! * **Rare** sites (`k_stripe < 512`) are packed into `< 32 KiB` columnar v2 mini-blocks via
//!   [`RarePlaneCodec`] (`32`-site checkpoints, `FoR` delta site keys, raw `u16` carriers, and
//!   cross-site bit/nibble streams) enabling `O(log R)` zero-churn point lookups.

use croaring::Bitmap;
pub use warptile_codec::{
    CarrierSubset, CommonPlaneBlock, CommonSitePosting, CommonSiteRef, EncodedCommonBlock,
    GQ_BIN_FLOORS, LD_ANCHOR_WINDOW, LEGACY_GQ_BIN_BASE, PostingEncoding, RareCarrierCall,
    RareMiniBlock, RarePlaneCodec, RareSiteEntry, WitnessEntry as CodecWitnessEntry, WitnessPlane,
    dequantize_gq, quantize_gq,
};
use warptile_codec::{DecodedCommonSite, SubjectSet, bitmap_from_u16s, is_subset_plane};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError, LocalSubjectId};

use crate::wirefmt::{check_local_bitmap, count_u64};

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
    /// Runs of the haplotypes that carry the allele, in blocks of phased sites.
    Haplotypes = 3,
}

impl From<PostingEncoding> for CommonEncoding {
    fn from(enc: PostingEncoding) -> Self {
        match enc {
            PostingEncoding::Roaring => Self::Roaring,
            PostingEncoding::LdDifflist => Self::LdDiffList,
            PostingEncoding::PbwtRle => Self::PbwtRunLength,
            PostingEncoding::Haplotypes => Self::Haplotypes,
        }
    }
}

impl From<CommonEncoding> for PostingEncoding {
    fn from(enc: CommonEncoding) -> Self {
        match enc {
            CommonEncoding::Roaring => Self::Roaring,
            CommonEncoding::LdDiffList => Self::LdDifflist,
            CommonEncoding::PbwtRunLength => Self::PbwtRle,
            CommonEncoding::Haplotypes => Self::Haplotypes,
        }
    }
}

/// Maps a `GQ` value into a 4-bit bin (`0..=15`) using [`GQ_BIN_FLOORS`].
#[must_use]
pub const fn gq_to_bin(gq: u8) -> u8 {
    quantize_gq(gq)
}

/// Genotype plane of one allele inside one `(stripe, modality)` section.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SitePlane {
    allele_idx: u32,
    carriers: SubjectSet,
    hom_alt: SubjectSet,
    /// `None` if every carrier is phased, which saves a copy of the usual plane.
    phased: Option<Bitmap>,
    /// `None` if every carrier passes.
    pass: Option<Bitmap>,
    gq_bins: Vec<u8>,
}

/// Tests members of a set of `count` carriers for membership in its subset `plane`.
fn membership(plane: &Bitmap, count: u64) -> impl Fn(u32) -> bool {
    let all = plane.cardinality() == count;
    let none = plane.is_empty();
    move |raw| all || (!none && plane.contains(raw))
}

impl SitePlane {
    /// Creates a validated site plane. `gq_bins` must be empty or rank-aligned with `carriers`
    /// (all `0..=15`, or all `16..=31` for the legacy `GQ` scale); bins are dropped for Common sites, which do not store `GQ`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on out-of-stripe ids, non-subset bitplanes, or bad bins.
    pub fn new(
        allele_idx: u32,
        carriers: Bitmap,
        hom_alt: Bitmap,
        phased: Bitmap,
        pass: Bitmap,
        gq_bins: Vec<u8>,
    ) -> Result<Self, CoreError> {
        Self::from_parts(
            allele_idx,
            carriers,
            hom_alt,
            Some(phased),
            Some(pass),
            gq_bins,
        )
    }

    /// [`Self::new`], where `None` stands for a plane of all carriers.
    fn from_parts(
        allele_idx: u32,
        carriers: Bitmap,
        hom_alt: Bitmap,
        phased: Option<Bitmap>,
        pass: Option<Bitmap>,
        mut gq_bins: Vec<u8>,
    ) -> Result<Self, CoreError> {
        check_local_bitmap(&carriers, "site carriers")?;
        for (name, plane) in [
            ("HOM_ALT", Some(&hom_alt)),
            ("PHASE", phased.as_ref()),
            ("PASS", pass.as_ref()),
        ] {
            if !plane.is_none_or(|plane| is_subset_plane(plane, &carriers)) {
                return Err(CoreError::Codec(format!(
                    "{name} plane is not a subset of carriers"
                )));
            }
        }
        let n = carriers.cardinality();
        if !gq_bins.is_empty() && count_u64(gq_bins.len()) != n {
            return Err(CoreError::Codec("GQ bins are not rank-aligned".to_owned()));
        }
        let legacy = gq_bins.first().is_some_and(|&b| b >= LEGACY_GQ_BIN_BASE);
        if gq_bins
            .iter()
            .any(|&b| b >= 2 * LEGACY_GQ_BIN_BASE || (b >= LEGACY_GQ_BIN_BASE) != legacy)
        {
            return Err(CoreError::Codec(
                "GQ bin exceeds 4 bits or mixes scales".to_owned(),
            ));
        }
        if PlaneKind::classify(n) == PlaneKind::Common {
            gq_bins.clear();
        }
        // A subset with as many members is the set itself.
        let partial = |plane: &Bitmap| plane.cardinality() != n;
        Ok(Self {
            allele_idx,
            carriers: carriers.into(),
            hom_alt: hom_alt.into(),
            phased: phased.filter(partial),
            pass: pass.filter(partial),
            gq_bins,
        })
    }

    /// Union with the carriers `other` of the same allele, who are other subjects. The qualities of
    /// both are given.
    pub(crate) fn unite(mut self, mut other: Self, gq_bins: Vec<u8>) -> Result<Self, CoreError> {
        let partial = |ours: Option<Bitmap>, theirs: Option<Bitmap>| {
            if ours.is_none() && theirs.is_none() {
                return None;
            }
            let mut plane = ours.unwrap_or_else(|| self.carriers.bitmap().clone());
            plane.or_inplace(theirs.as_ref().unwrap_or_else(|| other.carriers.bitmap()));
            Some(plane)
        };
        let phased = partial(self.phased.take(), other.phased.take());
        let pass = partial(self.pass.take(), other.pass.take());
        Self::from_parts(
            self.allele_idx,
            self.carriers().or(other.carriers()),
            self.hom_alt().or(other.hom_alt()),
            phased,
            pass,
            gq_bins,
        )
    }

    /// From a decoded site, whose planes have been checked.
    pub(crate) fn from_decoded(site: DecodedCommonSite) -> Self {
        let allele_idx = site.site_key();
        let (carriers, hom_alt, phased, pass) = site.into_planes();
        let n = carriers.count();
        let partial = |plane: &Bitmap| plane.cardinality() != n;
        Self {
            allele_idx,
            carriers,
            hom_alt,
            phased: phased.filter(partial),
            pass: pass.filter(partial),
            gq_bins: Vec::new(),
        }
    }

    /// Converts this site plane into a [`CommonSitePosting`].
    #[must_use]
    pub fn to_common_posting(&self) -> CommonSitePosting {
        CommonSitePosting {
            site_key: self.allele_idx,
            carriers: self.carriers().clone(),
            hom_alt: self.hom_alt().clone(),
            phased: self.phased().clone(),
            pass: self.pass().clone(),
        }
    }

    /// Converts a [`RareSiteEntry`] into a [`SitePlane`].
    ///
    /// # Errors
    /// Propagates [`Self::new`] validation errors.
    pub fn from_rare_entry(entry: &RareSiteEntry, include_gq: bool) -> Result<Self, CoreError> {
        let gq_ranks = 0..if include_gq { entry.carrier_count() } else { 0 };
        let carriers = bitmap_from_u16s(entry.carriers());
        let partial = |subset| match subset {
            CarrierSubset::All => None,
            CarrierSubset::Some(ids) => Some(bitmap_from_u16s(&ids)),
        };
        let hom_alt = partial(entry.hom_alt_carriers()).unwrap_or_else(|| carriers.clone());
        Self::from_parts(
            entry.site_key(),
            carriers,
            hom_alt,
            partial(entry.phased_carriers()),
            partial(entry.pass_carriers()),
            gq_ranks
                .map(|rank| entry.gq_nibble(rank).unwrap_or(0))
                .collect(),
        )
    }

    /// Converts a non-empty Rare [`SitePlane`] into a [`RareSiteEntry`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the site is empty or has `>= 512` carriers.
    pub fn to_rare_entry(&self) -> Result<RareSiteEntry, CoreError> {
        let members = self.carriers().to_vec();
        // Most planes hold all carriers or none, which needs no lookup per carrier.
        let count = self.k_stripe();
        let (hom_alt, phased, pass) = (
            membership(self.hom_alt(), count),
            membership(self.phased(), count),
            membership(self.pass(), count),
        );
        let mut calls = Vec::with_capacity(members.len());
        for (rank, raw) in members.into_iter().enumerate() {
            let id = u16::try_from(raw)
                .map_err(|_| CoreError::Codec("rare subject id overflow".to_owned()))?;
            let bin = self.gq_bins.get(rank).copied().unwrap_or(0);
            calls.push(RareCarrierCall {
                subject: LocalSubjectId(id),
                hom_alt: hom_alt(raw),
                phased: phased(raw),
                pass: pass(raw),
                gq: dequantize_gq(bin),
            });
        }
        if self
            .gq_bins
            .first()
            .is_some_and(|&b| b >= LEGACY_GQ_BIN_BASE)
        {
            RareSiteEntry::new_legacy_gq(self.allele_idx, &calls)
        } else {
            RareSiteEntry::new(self.allele_idx, &calls)
        }
    }

    /// Index of the allele in the Super-Tile allele directory.
    #[must_use]
    pub const fn allele_idx(&self) -> u32 {
        self.allele_idx
    }

    /// All `ALT` carriers (`het ∪ hom`).
    #[must_use]
    pub fn carriers(&self) -> &Bitmap {
        self.carriers.bitmap()
    }

    /// [`Self::carriers`] and [`Self::hom_alt`] in the form in which they were decoded.
    #[must_use]
    pub const fn sets(&self) -> [&SubjectSet; 2] {
        [&self.carriers, &self.hom_alt]
    }

    /// Homozygous `ALT` carriers.
    #[must_use]
    pub fn hom_alt(&self) -> &Bitmap {
        self.hom_alt.bitmap()
    }

    /// Phased carriers.
    #[must_use]
    pub fn phased(&self) -> &Bitmap {
        self.phased.as_ref().unwrap_or_else(|| self.carriers())
    }

    /// `FILTER == PASS` carriers.
    #[must_use]
    pub fn pass(&self) -> &Bitmap {
        self.pass.as_ref().unwrap_or_else(|| self.carriers())
    }

    /// [`Self::pass`] if some carrier fails, `None` if all pass.
    #[must_use]
    pub const fn pass_if_partial(&self) -> Option<&Bitmap> {
        self.pass.as_ref()
    }

    /// Rank-aligned `GQ` bins (Rare sites only), to be read with [`dequantize_gq`].
    #[must_use]
    pub fn gq_bins(&self) -> &[u8] {
        &self.gq_bins
    }

    /// Heterozygous carriers (`carriers \ hom_alt`).
    #[must_use]
    pub fn het(&self) -> Bitmap {
        self.carriers().andnot(self.hom_alt())
    }

    /// Stripe-local carrier count `k_stripe`.
    #[must_use]
    pub const fn k_stripe(&self) -> u64 {
        self.carriers.count()
    }

    /// Plane class of this site.
    #[must_use]
    pub fn kind(&self) -> PlaneKind {
        PlaneKind::classify(self.k_stripe())
    }

    pub(crate) const fn set_allele_idx(&mut self, new_idx: u32) {
        self.allele_idx = new_idx;
    }

    /// Sets the quality bins of a rare site that has none, which was common before.
    pub(crate) fn fill_rare_gq(&mut self, gq: impl Fn(u16) -> u8) {
        if self.gq_bins.is_empty() && self.kind() == PlaneKind::Rare {
            let locals = self
                .carriers()
                .iter()
                .filter_map(|id| u16::try_from(id).ok());
            self.gq_bins = locals.map(|local| quantize_gq(gq(local))).collect();
        }
    }

    pub(crate) fn scrub_subjects(&mut self, shredded: &Bitmap) {
        if shredded.is_empty() || !self.carriers().intersect(shredded) {
            return;
        }
        if !self.gq_bins.is_empty() {
            let mut surviving_gq = Vec::with_capacity(self.gq_bins.len());
            for (carrier, &bin) in self.carriers().iter().zip(self.gq_bins.iter()) {
                if !shredded.contains(carrier) {
                    surviving_gq.push(bin);
                }
            }
            self.gq_bins = surviving_gq;
        }
        self.carriers = self.carriers().andnot(shredded).into();
        self.hom_alt = self.hom_alt().andnot(shredded).into();
        let left = self.k_stripe();
        for plane in [&mut self.phased, &mut self.pass] {
            if let Some(partial) = plane {
                partial.andnot_inplace(shredded);
                if partial.cardinality() == left {
                    *plane = None;
                }
            }
        }
    }
}

pub(crate) use crate::planes_wire::{
    DecodedHaplotypes, Haplotypes, decode_sites, encode_sites, lookup_site_carriers_in_wire,
};
