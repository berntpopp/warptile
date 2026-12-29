//! Per-site Common (`k_stripe >= 512`) vs Rare (`k_stripe < 512`) genotype planes,
//! delegating wire compression and point lookup to [`warptile_codec`].
//!
//! * **Common** sites (`k_stripe >= 512`) are grouped into [`PBWT_BLOCK_SITES`] (`32`-site)
//!   reset blocks encoded with [`CommonPlaneBlock`] (`2W` phased-haplotype PBWT, `16`-site
//!   direct/complement LD-difflist, portable Roaring, and deficit attribute planes).
//! * **Rare** sites (`k_stripe < 512`) are packed into `< 32 KiB` columnar v2 mini-blocks via
//!   [`RarePlaneCodec`] and decoded into pure-Rust [`InlineRareList`]s with zero C-heap
//!   `warptile_codec::RoaringBitmap` allocations; legacy `&Bitmap`/`&SubjectSet` views materialize lazily.

use warptile_codec::RoaringBitmap as Bitmap;
pub use warptile_codec::{
    CarrierSubset, CommonPlaneBlock, CommonSitePosting, CommonSiteRef, EncodedCommonBlock,
    GQ_BIN_FLOORS, InlineRareList, LD_ANCHOR_WINDOW, LEGACY_GQ_BIN_BASE, PostingEncoding,
    RareCarrierCall, RareMiniBlock, RarePlaneCodec, RareSiteEntry,
    WitnessEntry as CodecWitnessEntry, WitnessPlane, dequantize_gq, quantize_gq,
};
use warptile_codec::{
    DecodedCommonSite, RareSiteBacking, SubjectSet, WsylDecodedSite, bitmap_from_u16s,
    is_subset_plane,
};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError, LocalSubjectId};

use crate::bitset::StripeBitset;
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

#[derive(Debug, Clone)]
struct DenseSiteStorage {
    carriers: SubjectSet,
    hom_alt: SubjectSet,
    phased: Option<Bitmap>,
    pass: Option<Bitmap>,
}

#[derive(Debug, Clone)]
enum SitePlaneStorage {
    Dense(Box<DenseSiteStorage>),
    Rare(Box<RareSiteBacking>),
}

/// Genotype plane of one allele inside one `(stripe, modality)` section.
#[derive(Debug, Clone)]
pub struct SitePlane {
    allele_idx: u32,
    storage: SitePlaneStorage,
    gq_bins: Vec<u8>,
}

impl PartialEq for SitePlane {
    fn eq(&self, other: &Self) -> bool {
        if self.allele_idx != other.allele_idx
            || self.gq_bins != other.gq_bins
            || self.k_stripe() != other.k_stripe()
        {
            return false;
        }
        match (&self.storage, &other.storage) {
            (SitePlaneStorage::Rare(a), SitePlaneStorage::Rare(b)) => a == b,
            _ => {
                self.carriers() == other.carriers()
                    && self.hom_alt() == other.hom_alt()
                    && self.phased() == other.phased()
                    && self.pass() == other.pass()
            }
        }
    }
}

impl Eq for SitePlane {}

/// Tests members of a set of `count` carriers for membership in its subset `plane`.
fn membership(plane: &Bitmap, count: u64) -> impl Fn(u32) -> bool {
    let all = plane.cardinality() == count;
    let none = plane.is_empty();
    move |raw| all || (!none && plane.contains(raw))
}

fn validate_gq_bins(gq_bins: &mut Vec<u8>, n: u64) -> Result<(), CoreError> {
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
    Ok(())
}

impl SitePlane {
    /// Creates an empty rare site plane with zero C-heap `warptile_codec::RoaringBitmap` allocations.
    #[must_use]
    pub fn empty(allele_idx: u32) -> Self {
        Self {
            allele_idx,
            storage: SitePlaneStorage::Rare(Box::new(RareSiteBacking::empty())),
            gq_bins: Vec::new(),
        }
    }

    /// Creates a validated site plane. `gq_bins` must be empty or rank-aligned with `carriers`
    /// (all `0..=15`, or all `16..=31` for the legacy `GQ` scale); bins are dropped for Common sites.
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
        validate_gq_bins(&mut gq_bins, n)?;
        let partial = |plane: &Bitmap| plane.cardinality() != n;
        Ok(Self {
            allele_idx,
            storage: SitePlaneStorage::Dense(Box::new(DenseSiteStorage {
                carriers: carriers.into(),
                hom_alt: hom_alt.into(),
                phased: phased.filter(partial),
                pass: pass.filter(partial),
            })),
            gq_bins,
        })
    }

    /// Union with the carriers `other` of the same allele, who are other subjects.
    pub(crate) fn unite(mut self, mut other: Self, gq_bins: Vec<u8>) -> Result<Self, CoreError> {
        let take_partial = |storage: &mut SitePlaneStorage| match storage {
            SitePlaneStorage::Dense(d) => (d.phased.take(), d.pass.take()),
            SitePlaneStorage::Rare(r) => (r.phased_bitmap().cloned(), r.pass_bitmap().cloned()),
        };
        let (our_phased, our_pass) = take_partial(&mut self.storage);
        let (their_phased, their_pass) = take_partial(&mut other.storage);
        let partial = |ours: Option<Bitmap>, theirs: Option<Bitmap>| {
            if ours.is_none() && theirs.is_none() {
                return None;
            }
            let mut plane = ours.unwrap_or_else(|| self.carriers().clone());
            plane.or_inplace(theirs.as_ref().unwrap_or_else(|| other.carriers()));
            Some(plane)
        };
        let (phased, pass) = (
            partial(our_phased, their_phased),
            partial(our_pass, their_pass),
        );
        Self::from_parts(
            self.allele_idx,
            self.carriers().or(other.carriers()),
            self.hom_alt().or(other.hom_alt()),
            phased,
            pass,
            gq_bins,
        )
    }

    /// From a decoded common site, whose planes have been checked.
    pub(crate) fn from_decoded(site: DecodedCommonSite) -> Self {
        let allele_idx = site.site_key();
        let (carriers, hom_alt, phased, pass) = site.into_planes();
        let n = carriers.count();
        let partial = |plane: &Bitmap| plane.cardinality() != n;
        Self {
            allele_idx,
            storage: SitePlaneStorage::Dense(Box::new(DenseSiteStorage {
                carriers,
                hom_alt,
                phased: phased.filter(partial),
                pass: pass.filter(partial),
            })),
            gq_bins: Vec::new(),
        }
    }

    /// From a site decoded out of a `WSYL` 64-site biological haplotype syllable block.
    pub(crate) fn from_wsyl_site(site: WsylDecodedSite) -> Self {
        let carriers = SubjectSet::from(site.carriers);
        let hom_alt = SubjectSet::from(site.hom_alt);
        let phased = (!site.unphased.is_empty()).then(|| {
            let unph = bitmap_from_u16s(&site.unphased);
            carriers.bitmap().andnot(&unph)
        });
        let pass = (!site.pass_fail.is_empty()).then(|| {
            let pf = bitmap_from_u16s(&site.pass_fail);
            carriers.bitmap().andnot(&pf)
        });
        Self {
            allele_idx: site.site_key,
            storage: SitePlaneStorage::Dense(Box::new(DenseSiteStorage {
                carriers,
                hom_alt,
                phased,
                pass,
            })),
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

    /// Converts a [`RareSiteEntry`] into a [`SitePlane`] backed by pure-Rust [`InlineRareList`]s
    /// with zero `croaring` C-heap allocations.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid GQ bins or unsorted carrier lists.
    pub fn from_rare_entry(entry: &RareSiteEntry, include_gq: bool) -> Result<Self, CoreError> {
        let carriers = InlineRareList::from_sorted_u16s(entry.carriers())?;
        let hom_alt = match entry.hom_alt_carriers() {
            CarrierSubset::All => carriers.clone(),
            CarrierSubset::Some(ids) => InlineRareList::from_trusted_sorted(&ids),
        };
        let to_partial = |subset: CarrierSubset| match subset {
            CarrierSubset::All => None,
            CarrierSubset::Some(ids) => Some(InlineRareList::from_trusted_sorted(&ids)),
        };
        let gq_ranks = 0..if include_gq { entry.carrier_count() } else { 0 };
        let mut gq_bins: Vec<u8> = gq_ranks
            .map(|rank| entry.gq_nibble(rank).unwrap_or(0))
            .collect();
        validate_gq_bins(&mut gq_bins, carriers.count())?;
        Ok(Self {
            allele_idx: entry.site_key(),
            storage: SitePlaneStorage::Rare(Box::new(RareSiteBacking::new(
                carriers,
                hom_alt,
                to_partial(entry.phased_carriers()),
                to_partial(entry.pass_carriers()),
            ))),
            gq_bins,
        })
    }

    /// Converts a non-empty Rare [`SitePlane`] into a [`RareSiteEntry`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the site is empty or has `>= 512` carriers.
    pub fn to_rare_entry(&self) -> Result<RareSiteEntry, CoreError> {
        let calls: Vec<RareCarrierCall> = match &self.storage {
            SitePlaneStorage::Rare(r) => r.to_rare_calls(&self.gq_bins),
            SitePlaneStorage::Dense(_) => {
                let (count, members) = (self.k_stripe(), self.carriers().to_vec());
                let (hom_alt, phased, pass) = (
                    membership(self.hom_alt(), count),
                    membership(self.phased(), count),
                    membership(self.pass(), count),
                );
                members
                    .into_iter()
                    .enumerate()
                    .map(|(rank, raw)| {
                        let id = u16::try_from(raw)
                            .map_err(|_| CoreError::Codec("rare subject id overflow".to_owned()))?;
                        Ok(RareCarrierCall {
                            subject: LocalSubjectId(id),
                            hom_alt: hom_alt(raw),
                            phased: phased(raw),
                            pass: pass(raw),
                            gq: dequantize_gq(self.gq_bins.get(rank).copied().unwrap_or(0)),
                        })
                    })
                    .collect::<Result<_, CoreError>>()?
            }
        };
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

    /// Pure-Rust sorted `u16` carriers if backed by an inline rare list (zero `croaring` FFI).
    #[must_use]
    pub fn rare_carriers(&self) -> Option<&[u16]> {
        match &self.storage {
            SitePlaneStorage::Rare(r) => Some(r.carriers().as_slice()),
            SitePlaneStorage::Dense(_) => None,
        }
    }

    /// Pure-Rust sorted `u16` `HOM_ALT` carriers if backed by an inline rare list (zero FFI).
    #[must_use]
    pub fn rare_hom_alt(&self) -> Option<&[u16]> {
        match &self.storage {
            SitePlaneStorage::Rare(r) => Some(r.hom_alt().as_slice()),
            SitePlaneStorage::Dense(_) => None,
        }
    }

    /// Tests carrier membership without materializing a `warptile_codec::RoaringBitmap`.
    #[must_use]
    pub fn contains_carrier(&self, local: u16) -> bool {
        match &self.storage {
            SitePlaneStorage::Rare(r) => r.carriers().contains(local),
            SitePlaneStorage::Dense(d) => d.carriers.contains(u32::from(local)),
        }
    }

    /// Overwrites `het_out` and `hom_out` directly without `warptile_codec::RoaringBitmap` allocation when
    /// backed by inline rare lists or decoded `u64` words; returns `(has_het, has_hom)`.
    ///
    /// # Errors
    /// Propagates [`CoreError`] if a legacy bitmap fallback holds an out-of-stripe subject.
    pub fn fill_het_hom_words(
        &self,
        het_out: &mut StripeBitset,
        hom_out: &mut StripeBitset,
    ) -> Result<(bool, bool), CoreError> {
        het_out.clear_all();
        hom_out.clear_all();
        match &self.storage {
            SitePlaneStorage::Rare(r) => {
                Ok(r.fill_het_hom_words(het_out.words_mut(), hom_out.words_mut()))
            }
            SitePlaneStorage::Dense(d) => {
                if d.carriers.count() == 0 {
                    return Ok((false, false));
                }
                if let (Some(c_words), Some(h_words)) = (d.carriers.words(), d.hom_alt.words()) {
                    let (mut any_het, mut any_hom) = (0_u64, 0_u64);
                    for (idx, ((hd, dd), &cw)) in het_out
                        .words_mut()
                        .iter_mut()
                        .zip(hom_out.words_mut().iter_mut())
                        .zip(c_words)
                        .enumerate()
                    {
                        let hw = h_words.get(idx).copied().unwrap_or(0);
                        let het_w = cw & !hw;
                        *hd = het_w;
                        *dd = hw;
                        any_het |= het_w;
                        any_hom |= hw;
                    }
                    return Ok((any_het != 0, any_hom != 0));
                }
                let has_hom = !d.hom_alt.bitmap().is_empty();
                if has_hom {
                    hom_out.fill_from_roaring(d.hom_alt.bitmap())?;
                }
                let het_bmp = d.carriers.bitmap().andnot(d.hom_alt.bitmap());
                let has_het = !het_bmp.is_empty();
                if has_het {
                    het_out.fill_from_roaring(&het_bmp)?;
                }
                Ok((has_het, has_hom))
            }
        }
    }

    /// All `ALT` carriers (`het ∪ hom`).
    #[must_use]
    pub fn carriers(&self) -> &Bitmap {
        self.sets()[0].bitmap()
    }

    /// [`Self::carriers`] and [`Self::hom_alt`] in the form in which they were decoded.
    #[must_use]
    pub fn sets(&self) -> [&SubjectSet; 2] {
        match &self.storage {
            SitePlaneStorage::Dense(d) => [&d.carriers, &d.hom_alt],
            SitePlaneStorage::Rare(r) => {
                let [c, h] = r.sets();
                [c, h]
            }
        }
    }

    /// Homozygous `ALT` carriers.
    #[must_use]
    pub fn hom_alt(&self) -> &Bitmap {
        self.sets()[1].bitmap()
    }

    fn phased_if_partial(&self) -> Option<&Bitmap> {
        match &self.storage {
            SitePlaneStorage::Dense(d) => d.phased.as_ref(),
            SitePlaneStorage::Rare(r) => r.phased_bitmap(),
        }
    }

    /// Phased carriers.
    #[must_use]
    pub fn phased(&self) -> &Bitmap {
        self.phased_if_partial().unwrap_or_else(|| self.carriers())
    }

    /// `FILTER == PASS` carriers.
    #[must_use]
    pub fn pass(&self) -> &Bitmap {
        self.pass_if_partial().unwrap_or_else(|| self.carriers())
    }

    /// [`Self::pass`] if some carrier fails, `None` if all pass.
    #[must_use]
    pub fn pass_if_partial(&self) -> Option<&Bitmap> {
        match &self.storage {
            SitePlaneStorage::Dense(d) => d.pass.as_ref(),
            SitePlaneStorage::Rare(r) => r.pass_bitmap(),
        }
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
    pub fn k_stripe(&self) -> u64 {
        match &self.storage {
            SitePlaneStorage::Dense(d) => d.carriers.count(),
            SitePlaneStorage::Rare(r) => r.carriers().count(),
        }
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
        if !self.gq_bins.is_empty() || self.kind() != PlaneKind::Rare {
            return;
        }
        self.gq_bins = match &self.storage {
            SitePlaneStorage::Rare(r) => r
                .carriers()
                .as_slice()
                .iter()
                .map(|&l| quantize_gq(gq(l)))
                .collect(),
            SitePlaneStorage::Dense(_) => self
                .carriers()
                .iter()
                .filter_map(|id| u16::try_from(id).ok())
                .map(|l| quantize_gq(gq(l)))
                .collect(),
        };
    }

    pub(crate) fn scrub_subjects(&mut self, shredded: &Bitmap) {
        if shredded.is_empty() {
            return;
        }
        match &mut self.storage {
            SitePlaneStorage::Rare(r) => r.scrub(shredded, &mut self.gq_bins),
            SitePlaneStorage::Dense(d) => {
                if !d.carriers.bitmap().intersect(shredded) {
                    return;
                }
                if !self.gq_bins.is_empty() {
                    self.gq_bins = d
                        .carriers
                        .bitmap()
                        .iter()
                        .zip(&self.gq_bins)
                        .filter(|&(c, _)| !shredded.contains(c))
                        .map(|(_, &bin)| bin)
                        .collect();
                }
                d.carriers = d.carriers.bitmap().andnot(shredded).into();
                d.hom_alt = d.hom_alt.bitmap().andnot(shredded).into();
                let left = d.carriers.count();
                for plane in [&mut d.phased, &mut d.pass] {
                    if let Some(partial) = plane {
                        partial.andnot_inplace(shredded);
                        if partial.cardinality() == left {
                            *plane = None;
                        }
                    }
                }
            }
        }
    }
}

pub(crate) use crate::planes_wire::{
    DecodedHaplotypes, Haplotypes, decode_sites, encode_sites, lookup_site_carriers_in_wire,
};
