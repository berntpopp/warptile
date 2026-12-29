//! Common Plane (`k_stripe >= 512`) posting codec for `LocalSubjectId` sets inside a stripe.
//!
//! A [`CommonPlaneBlock`] holds consecutive common sites in sorted anchor order. Each site's
//! carrier set (and optionally its `HOM_ALT` second haplotype) is encoded with whichever of
//! three [`PostingEncoding`]s yields the smallest total payload:
//!
//! * [`PostingEncoding::PbwtRle`]: run lengths in the block-resetting `2W` (`2 × universe`, up to
//!   `131,072`) phased-haplotype positional Burrows–Wheeler (PBWT) order. Columns `0..universe`
//!   track primary carrier haplotypes (`s ∈ carriers`) and columns `universe..2*universe` track
//!   secondary homozygous-alternate haplotypes (`s ∈ hom_alt`), advancing all `2W` columns via a
//!   stable `0`-before-`1` partition after every site. Per site, `PbwtRle` auto-selects between
//!   full `2W` encoding (inlining `hom_alt` at zero extra bitmap cost) and `1W` primary-column
//!   projection + detached `hom_alt`.
//! * [`PostingEncoding::LdDifflist`]: single-hop symmetric difference (`XOR`) against any
//!   non-difflist anchor within the preceding [`LD_ANCHOR_WINDOW`] (`16`) sites, supporting a
//!   1-bit complement flag (`XOR` against `[0..universe) \ anchor`) for negative-LD yin-yang
//!   haplotypes.
//! * [`PostingEncoding::Roaring`]: run-optimized portable `crate::RoaringBitmap` serialization.
//! * [`PostingEncoding::Haplotypes`]: runs of the haplotypes themselves, for all sites of a block if
//!   the caller names the haplotypes ([`CommonSiteRef::first`]).
//!
//! Subset attribute planes (`PASS` via `fail = carriers \ pass`, `PHASE`, and non-inlined
//! `HOM_ALT`) auto-select the smallest of `empty`, `full`, `carriers \ plane` deficit Roaring,
//! direct Roaring, or a `1 bit/carrier` rank-aligned bitslice.

mod haplotypes;
mod pbwt;
mod subject_set;
mod subset;
mod wire_records;

pub use subject_set::SubjectSet;
pub use wire_records::{CommonBlockWireRecord, CommonCarriersWire, HomAltWire};

use crate::RoaringBitmap as Bitmap;
use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError, STRIPE_WIDTH};

use crate::bitmap_from_words;
use crate::wire_ext::{
    bitmap_from_portable, bitmap_to_u16s, codec_err, ensure_subject_bound, expect_tag,
    portable_bytes, read_count, read_u16_gaps, read_varint_u32, read_varint_usize, write_len,
    write_tag, write_u16_gaps,
};
use crate::zstd_block::{MAX_COMMON_BLOCK_RAW_BYTES, decompress_plane_block};
use pbwt::{PbwtState, decode_pbwt_runs, pbwt_payload};
use subset::{encode_subset_plane, read_subset_plane, words_of};

/// One bit per subject.
type Words = Box<[u64]>;

fn words_for(universe: u32) -> usize {
    usize::try_from(universe.div_ceil(64)).unwrap_or(0)
}

const COMMON_BLOCK_TAG: [u8; 4] = *b"WCMP";
/// Number of preceding non-difflist sites considered as LD-difflist anchors.
pub const LD_ANCHOR_WINDOW: usize = 16;

/// Per-site carrier posting encoding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum PostingEncoding {
    /// Block-resetting `2W` phased-haplotype PBWT run-length encoding.
    PbwtRle = 0,
    /// Single-hop (direct or 1-bit complement) LD-difflist against an in-block anchor site.
    LdDifflist = 1,
    /// Portable Roaring bitmap.
    Roaring = 2,
    /// Runs of the haplotypes that carry the allele. All sites of a block or none have it.
    Haplotypes = 3,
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
            3 => Ok(Self::Haplotypes),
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

/// Borrowed view of one common site for zero-clone block encoding.
#[derive(Debug, Clone, Copy)]
pub struct CommonSiteRef<'a> {
    /// Strictly increasing site key in anchor order (window offset or allele ordinal).
    pub site_key: u32,
    /// Carrier `LocalSubjectId`s.
    pub carriers: &'a Bitmap,
    /// Homozygous-alternate carriers (subset of `carriers`).
    pub hom_alt: &'a Bitmap,
    /// Phased carriers (subset of `carriers`).
    pub phased: &'a Bitmap,
    /// `FILTER == PASS` carriers (subset of `carriers`).
    pub pass: &'a Bitmap,
    /// Carriers of one copy who have it on the first haplotype. If all sites of a block name them, it
    /// stores haplotypes.
    pub first: Option<&'a Bitmap>,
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

    /// Returns a zero-clone borrowed view of this posting.
    #[must_use]
    pub const fn as_site_ref(&self) -> CommonSiteRef<'_> {
        CommonSiteRef {
            site_key: self.site_key,
            carriers: &self.carriers,
            hom_alt: &self.hom_alt,
            phased: &self.phased,
            pass: &self.pass,
            first: None,
        }
    }

    /// Returns the stripe-local carrier count `k_stripe`.
    #[must_use]
    pub fn carrier_count(&self) -> u64 {
        self.carriers.cardinality()
    }
}

/// A decoded site. Its other planes are checked to be parts of its carriers.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DecodedCommonSite {
    site_key: u32,
    carriers: SubjectSet,
    hom_alt: SubjectSet,
    phased: Option<Bitmap>,
    pass: Option<Bitmap>,
    first: Option<SubjectSet>,
}

impl DecodedCommonSite {
    /// Carriers of one copy who have it on the first haplotype, if the block stores haplotypes.
    pub const fn take_first(&mut self) -> Option<SubjectSet> {
        self.first.take()
    }

    /// Key within the block.
    #[must_use]
    pub const fn site_key(&self) -> u32 {
        self.site_key
    }

    /// Carriers, homozygous carriers, and phased and passing ones, where `None` stands for all
    /// carriers.
    #[must_use]
    pub fn into_planes(self) -> (SubjectSet, SubjectSet, Option<Bitmap>, Option<Bitmap>) {
        (self.carriers, self.hom_alt, self.phased, self.pass)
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

fn difflist_payload(back: usize, is_complement: bool, diff: &Bitmap) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    let tag = back.checked_shl(1).ok_or(CoreError::IntegerOverflow {
        context: "LD anchor tag",
    })? | usize::from(is_complement);
    write_len(&mut w, tag, "LD anchor distance")?;
    write_u16_gaps(&mut w, &bitmap_to_u16s(diff)?)?;
    Ok(w.into_bytes())
}

fn roaring_payload(carriers: &Bitmap) -> Vec<u8> {
    portable_bytes(carriers)
}

/// Picks the best direct or 1-bit complement LD anchor among the preceding non-difflist sites.
fn best_anchor(
    index: usize,
    universe: u32,
    sites: &[CommonSiteRef<'_>],
    encodings: &[PostingEncoding],
) -> Option<(usize, bool, Bitmap)> {
    let start = index.saturating_sub(LD_ANCHOR_WINDOW);
    let site = sites.get(index)?;
    let mut best: Option<(u64, usize, bool)> = None;
    for j in (start..index).rev() {
        if encodings.get(j) == Some(&PostingEncoding::LdDifflist) {
            continue;
        }
        let Some(anchor) = sites.get(j) else { continue };
        let xor_card = site.carriers.xor_cardinality(anchor.carriers);
        let comp_card = u64::from(universe).saturating_sub(xor_card);
        let (card, is_comp) = if comp_card < xor_card {
            (comp_card, true)
        } else {
            (xor_card, false)
        };
        if best.as_ref().is_none_or(|&(c, _, _)| card < c) {
            best = Some((card, j, is_comp));
        }
    }
    let (_, j, is_comp) = best?;
    let anchor = sites.get(j)?;
    let diff = if is_comp {
        Bitmap::from_range(0..universe)
            .andnot(anchor.carriers)
            .xor(site.carriers)
    } else {
        site.carriers.xor(anchor.carriers)
    };
    Some((index - j, is_comp, diff))
}

fn ensure_common(site_key: u32, count: u64) -> Result<(), CoreError> {
    if count < u64::from(COMMON_PLANE_THRESHOLD) {
        return Err(codec_err(format!(
            "site {site_key} has k_stripe {count} < {COMMON_PLANE_THRESHOLD}; route to Rare Plane",
        )));
    }
    Ok(())
}

fn validate_refs(universe: u32, sites: &[CommonSiteRef<'_>]) -> Result<(), CoreError> {
    if universe == 0 || universe > STRIPE_WIDTH {
        return Err(codec_err("common-plane universe outside 1..=65536"));
    }
    let mut prev: Option<u32> = None;
    for site in sites {
        if prev.is_some_and(|p| site.site_key <= p) {
            return Err(codec_err("common-plane site keys must strictly increase"));
        }
        prev = Some(site.site_key);
        ensure_common(site.site_key, site.carriers.cardinality())?;
        ensure_subject_bound(site.carriers, universe)?;
        for (name, plane) in [
            ("HOM_ALT", site.hom_alt),
            ("PHASE", site.phased),
            ("PASS", site.pass),
        ] {
            if !crate::is_subset_plane(plane, site.carriers) {
                return Err(codec_err(format!(
                    "{name} plane of site {} is not a subset of its carriers",
                    site.site_key
                )));
            }
        }
    }
    Ok(())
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
        let refs: Vec<CommonSiteRef<'_>> = self
            .sites
            .iter()
            .map(CommonSitePosting::as_site_ref)
            .collect();
        validate_refs(self.universe, &refs)
    }

    /// Encodes a slice of borrowed [`CommonSiteRef`]s over `universe` without cloning bitmaps.
    ///
    /// # Errors
    /// Returns a validation or framing error.
    pub fn encode_refs(
        universe: u32,
        sites: &[CommonSiteRef<'_>],
    ) -> Result<EncodedCommonBlock, CoreError> {
        validate_refs(universe, sites)?;
        if !sites.is_empty() && sites.iter().all(|site| site.first.is_some()) {
            return haplotypes::encode(universe, sites);
        }
        let mut w = WireWriter::new();
        write_tag(&mut w, COMMON_BLOCK_TAG);
        w.write_u32(universe);
        write_len(&mut w, sites.len(), "common-plane site count")?;
        let mut pbwt = PbwtState::identity(universe)?;
        let mut encodings: Vec<PostingEncoding> = Vec::with_capacity(sites.len());
        let mut prev_key: Option<u32> = None;

        for (index, site) in sites.iter().enumerate() {
            let (runs_1w, runs_2w) = pbwt.runs_and_advance(site.carriers, site.hom_alt);
            let hom_bytes = encode_subset_plane(site.carriers, site.hom_alt)?;
            let phased_bytes = encode_subset_plane(site.carriers, site.phased)?;
            let pass_bytes = encode_subset_plane(site.carriers, site.pass)?;

            let mut best_enc = PostingEncoding::Roaring;
            let mut best_payload = roaring_payload(site.carriers);
            let mut best_inlines_hom = false;
            let mut best_total = best_payload.len() + hom_bytes.len();

            if let Some((back, is_comp, diff)) = best_anchor(index, universe, sites, &encodings) {
                let candidate = difflist_payload(back, is_comp, &diff)?;
                let total = candidate.len() + hom_bytes.len();
                if total < best_total {
                    best_enc = PostingEncoding::LdDifflist;
                    best_payload = candidate;
                    best_inlines_hom = false;
                    best_total = total;
                }
            }

            let pbwt_1w = pbwt_payload(&runs_1w, false)?;
            if pbwt_1w.len() + hom_bytes.len() < best_total {
                best_total = pbwt_1w.len() + hom_bytes.len();
                best_enc = PostingEncoding::PbwtRle;
                best_payload = pbwt_1w;
                best_inlines_hom = false;
            }

            let pbwt_2w = pbwt_payload(&runs_2w, true)?;
            if pbwt_2w.len() < best_total {
                best_enc = PostingEncoding::PbwtRle;
                best_payload = pbwt_2w;
                best_inlines_hom = true;
            }

            let gap = prev_key.map_or(site.site_key, |p| site.site_key - p);
            prev_key = Some(site.site_key);
            w.write_varint_u64(u64::from(gap));
            w.write_u8(best_enc.as_u8());
            write_len(&mut w, best_payload.len(), "posting payload length")?;
            w.write_raw(&best_payload);
            if !best_inlines_hom {
                w.write_raw(&hom_bytes);
            }
            w.write_raw(&phased_bytes);
            w.write_raw(&pass_bytes);
            encodings.push(best_enc);
        }

        Ok(EncodedCommonBlock {
            bytes: w.into_bytes(),
            encodings,
        })
    }

    /// Encodes a slice of [`CommonSitePosting`]s over `universe` without cloning bitmaps.
    ///
    /// # Errors
    /// Returns a validation or framing error.
    pub fn encode_slice(
        universe: u32,
        sites: &[CommonSitePosting],
    ) -> Result<EncodedCommonBlock, CoreError> {
        let refs: Vec<CommonSiteRef<'_>> =
            sites.iter().map(CommonSitePosting::as_site_ref).collect();
        Self::encode_refs(universe, &refs)
    }

    /// Encodes the block, auto-selecting the smallest posting encoding per site.
    ///
    /// # Errors
    /// Returns a validation or framing error.
    pub fn encode(&self) -> Result<EncodedCommonBlock, CoreError> {
        Self::encode_slice(self.universe, &self.sites)
    }

    /// Encodes the block and returns only the bytes.
    ///
    /// # Errors
    /// See [`Self::encode`].
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        self.encode().map(|e| e.bytes)
    }

    /// Decodes a block written by [`Self::encode`] (or wrapped with `WZB` Zstd compression).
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
        let (universe, sites, encodings) = Self::decode_sites(bytes)?;
        let posting = |site: DecodedCommonSite| CommonSitePosting {
            site_key: site.site_key,
            phased: (site.phased).unwrap_or_else(|| site.carriers.bitmap().clone()),
            pass: (site.pass).unwrap_or_else(|| site.carriers.bitmap().clone()),
            carriers: site.carriers.into_bitmap(),
            hom_alt: site.hom_alt.into_bitmap(),
        };
        let sites = sites.into_iter().map(posting).collect();
        Ok((Self { universe, sites }, encodings))
    }

    /// Decodes and checks the universe and sites of a block and the posting encoding of each site.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_sites(
        bytes: &[u8],
    ) -> Result<(u32, Vec<DecodedCommonSite>, Vec<PostingEncoding>), CoreError> {
        let raw = decompress_plane_block(bytes, MAX_COMMON_BLOCK_RAW_BYTES)?;
        let mut cur = WireCursor::new(&raw);
        expect_tag(&mut cur, COMMON_BLOCK_TAG)?;
        let Self { universe, .. } = Self::new(cur.read_u32()?)?;
        let count = read_count(&mut cur, 6, "common-plane site count")?;
        let mut pbwt: Option<(PbwtState, usize)> = None;
        let mut sites: Vec<DecodedCommonSite> = Vec::with_capacity(count);
        let mut encodings: Vec<PostingEncoding> = Vec::with_capacity(count);

        for _ in 0..count {
            let gap = read_varint_u32(&mut cur, "site key gap")?;
            let site_key = match sites.last().map(|site| site.site_key) {
                None => gap,
                Some(p) if gap > 0 => p.checked_add(gap).ok_or(CoreError::IntegerOverflow {
                    context: "site key accumulation",
                })?,
                Some(_) => return Err(codec_err("zero site key gap")),
            };
            let encoding = PostingEncoding::from_u8(cur.read_u8()?)?;
            let payload_len = read_varint_usize(&mut cur, "posting payload length")?;
            let payload = cur.read_slice(payload_len)?;

            if encodings.last().is_some_and(|last| {
                (*last == PostingEncoding::Haplotypes) != (encoding == PostingEncoding::Haplotypes)
            }) {
                return Err(codec_err("only some sites of a block store haplotypes"));
            }
            let mut first = None;
            let (carriers, inline_hom) = if encoding == PostingEncoding::Haplotypes {
                let site =
                    haplotypes::decode_site(payload, universe, (sites.len(), count), &mut pbwt)?;
                first = Some(site.first.into());
                (site.carriers, Some(site.hom_alt))
            } else {
                decode_carriers_and_hom(universe, &sites, encoding, payload, &mut pbwt, &encodings)?
            };
            // Each plane is checked to be a part of the carriers.
            let hom_alt = match inline_hom {
                Some(hom) => Some(hom),
                None => read_subset_plane(&mut cur, &carriers, universe, "HOM_ALT")?,
            };
            let hom_alt = hom_alt.unwrap_or_else(|| carriers.clone());
            let mut part = |name| {
                let part = read_subset_plane(&mut cur, &carriers, universe, name)?;
                Ok::<_, CoreError>(part.map(|words| bitmap_from_words(&words)))
            };
            let (phased, pass) = (part("PHASE")?, part("PASS")?);
            let carriers = SubjectSet::from(carriers);
            ensure_common(site_key, carriers.count())?;
            sites.push(DecodedCommonSite {
                site_key,
                carriers,
                hom_alt: SubjectSet::from(hom_alt),
                phased,
                pass,
                first,
            });
            encodings.push(encoding);
        }

        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after common-plane block"));
        }
        Ok((universe, sites, encodings))
    }
}

fn decode_carriers_and_hom(
    universe: u32,
    sites: &[DecodedCommonSite],
    encoding: PostingEncoding,
    payload: &[u8],
    pbwt: &mut Option<(PbwtState, usize)>,
    encodings: &[PostingEncoding],
) -> Result<(Words, Option<Words>), CoreError> {
    match encoding {
        PostingEncoding::Haplotypes => {
            Err(codec_err("only some sites of a block store haplotypes"))
        }
        PostingEncoding::Roaring => {
            let carriers = bitmap_from_portable(payload)?;
            ensure_subject_bound(&carriers, universe)?;
            Ok((words_of(&carriers, words_for(universe)), None))
        }
        PostingEncoding::PbwtRle => {
            if pbwt.is_none() {
                *pbwt = Some((PbwtState::identity(universe)?, 0));
            }
            let Some((state, applied)) = pbwt.as_mut() else {
                return Err(codec_err("missing PBWT state"));
            };
            while *applied < sites.len() {
                if let Some(prev_site) = sites.get(*applied) {
                    let [carriers, hom_alt] = [&prev_site.carriers, &prev_site.hom_alt]
                        .map(|set| set.words().unwrap_or_default());
                    state.advance_words(carriers, hom_alt);
                }
                *applied += 1;
            }
            let (inline_hom_alt, runs) = decode_pbwt_runs(payload, universe)?;
            if inline_hom_alt {
                let (carriers, hom_alt) = state.decode_2w_and_advance(&runs)?;
                *applied += 1;
                Ok((carriers, Some(hom_alt)))
            } else {
                Ok((state.decode_1w(&runs)?, None))
            }
        }
        PostingEncoding::LdDifflist => {
            let mut cur = WireCursor::new(payload);
            let tag = read_varint_usize(&mut cur, "LD anchor distance")?;
            let is_comp = (tag & 1) == 1;
            let back = tag >> 1;
            let diff = read_u16_gaps(&mut cur)?;
            if !cur.is_eof() {
                return Err(codec_err("trailing bytes in LD-difflist payload"));
            }
            let index = sites.len();
            let anchor_idx = index
                .checked_sub(back)
                .filter(|_| back > 0)
                .ok_or_else(|| codec_err("LD anchor distance out of block"))?;
            if encodings.get(anchor_idx) == Some(&PostingEncoding::LdDifflist) {
                return Err(codec_err("LD-difflist anchor must not be a difflist"));
            }
            let anchor = sites
                .get(anchor_idx)
                .ok_or_else(|| codec_err("LD anchor site missing"))?;
            if let Some(last) = diff.last().filter(|last| u32::from(**last) >= universe) {
                return Err(codec_err(format!(
                    "subject {last} exceeds stripe-local universe bound {universe}"
                )));
            }
            let mut words = Words::from(anchor.carriers.words().unwrap_or_default());
            if is_comp {
                words.iter_mut().for_each(|word| *word = !*word);
                if let Some(word) = words.last_mut().filter(|_| !universe.is_multiple_of(64)) {
                    *word &= (1 << (universe % 64)) - 1;
                }
            }
            for id in diff {
                if let Some(word) = words.get_mut(usize::from(id / 64)) {
                    *word ^= 1 << (id % 64);
                }
            }
            Ok((words, None))
        }
    }
}
