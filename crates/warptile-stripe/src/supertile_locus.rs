//! Lazy single-locus section decoding ([`LocusSectionSlice`]) for [`SuperTileView`].
//!
//! Decodes ONLY the single `4 kb` `WBSI` sub-block covering `pos_0based`, the requested
//! `allele_indices` site postings (`WCMP`/`WRAR`), spanning deletions at `pos_0based`, and ploidy
//! exceptions covering `pos_0based` — skipping the other 15 BSI sub-blocks and all unrelated
//! sites in the `64 kb` window.

use warptile_codec::{Portable, RoaringBitmap as Bitmap};
use warptile_codec::{RareSiteEntry, SpanningDeletionPlane};
use warptile_core::wire::WireCursor;
use warptile_core::{
    CallabilityBand, CoreError, LocalSubjectId, ModalitySlot, PloidyException, SubjectStripeId,
    WindowId,
};

use crate::bitset::StripeBitset;
use crate::callability::decode_lazy_callability_at;
use crate::own_calls::OwnCalls;
use crate::planes_wire::{decode_common_block, lookup_rare_block, parse_wstp_full, slice_block};
use crate::ploidy_wire::{PloidyItem, add_own_record, read_ploidy};
use crate::supertile_view::SuperTileView;
use crate::wirefmt::{check_local_bitmap, read_count};

/// One allele's decoded carrier and attribute bitplanes at a single queried locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SitePosting {
    /// All `ALT` carriers (`het ∪ hom_alt`).
    pub carriers: Bitmap,
    /// Homozygous `ALT` carriers.
    pub hom_alt: Bitmap,
    /// Phased carriers.
    pub phased: Bitmap,
    /// `FILTER == PASS` carriers.
    pub pass: Bitmap,
    /// Rank-aligned 4-bit `GQ` bins (empty for Common-plane sites).
    pub gq_bins: Vec<u8>,
}

impl SitePosting {
    /// Heterozygous carriers (`carriers \ hom_alt`).
    #[must_use]
    pub fn het(&self) -> Bitmap {
        self.carriers.andnot(&self.hom_alt)
    }

    fn from_rare_entry(entry: &RareSiteEntry) -> Self {
        let k = entry.carrier_count();
        let mut carriers = Bitmap::new();
        let mut hom_alt = Bitmap::new();
        let mut phased = Bitmap::new();
        let mut pass = Bitmap::new();
        let mut gq_bins = Vec::with_capacity(k);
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
                gq_bins.push(entry.gq_nibble(rank).unwrap_or(0));
            }
        }
        Self {
            carriers,
            hom_alt,
            phased,
            pass,
            gq_bins,
        }
    }
}

/// One per-subject ploidy exception covering the queried locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PloidyEntry {
    /// Stripe-local subject.
    pub local: LocalSubjectId,
    /// Active ploidy override at `pos_0based`.
    pub exception: PloidyException,
}

/// Compact single-locus slice lazily decoded from one `(stripe, modality)` section of a `.wtl`
/// Super-Tile without decoding unrelated `4 kb` BSI sub-blocks or unrelated sites.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocusSectionSlice {
    /// Assayed subjects encoded in the section's callability plane.
    pub active: StripeBitset,
    /// Active subjects meeting `min_band` at `pos_0based`.
    pub ref_pass: StripeBitset,
    /// Active subjects called at any band (`>= Band1Low`), whatever `min_band` is.
    pub called: StripeBitset,
    /// Explicit `*/x` genotypes at `pos_0based`.
    pub star_het: Bitmap,
    /// Explicit `*/*` genotypes at `pos_0based`.
    pub star_hom: Bitmap,
    /// `*/x` inferred from an upstream deletion covering `pos_0based`.
    pub inferred_het: Bitmap,
    /// `*/*` inferred from upstream deletions covering `pos_0based`.
    pub inferred_hom: Bitmap,
    /// Per-subject ploidy overrides covering `pos_0based`.
    pub ploidy: Vec<PloidyEntry>,
    /// Called ploidy of the deletions behind the inferred `*` at `pos_0based`, where the karyotype
    /// does not already say it. Meaningless for a subject that is not an inferred `*` here.
    pub star_ploidy: Vec<PloidyEntry>,
    /// Calls on the records of the requested alleles that differ from the call at the position,
    /// ascending by allele.
    pub own_calls: Vec<OwnCalls>,
    /// Requested `(allele_idx, SitePosting)` postings present in this section (ascending by index).
    pub sites: Vec<(u32, SitePosting)>,
}

impl LocusSectionSlice {
    /// Looks up a decoded [`SitePosting`] by `allele_idx`.
    #[must_use]
    pub fn site(&self, allele_idx: u32) -> Option<&SitePosting> {
        self.sites
            .binary_search_by_key(&allele_idx, |&(idx, _)| idx)
            .ok()
            .and_then(|pos| self.sites.get(pos))
            .map(|(_, posting)| posting)
    }
}

fn decode_target_sites(
    sites_slice: &[u8],
    wanted: &[u32],
) -> Result<Vec<(u32, SitePosting)>, CoreError> {
    if wanted.is_empty() {
        return Ok(Vec::new());
    }
    let parsed = parse_wstp_full(sites_slice)?;
    let common_payload = sites_slice
        .get(parsed.common_payload_off..parsed.common_payload_off + parsed.common_payload_len)
        .ok_or_else(|| CoreError::Codec("common payload out of bounds".to_owned()))?;

    let mut out: Vec<(u32, SitePosting)> = Vec::with_capacity(wanted.len());
    for &(first, last, off, len) in &parsed.common_dir {
        if !wanted.iter().any(|&idx| first <= idx && idx <= last) {
            continue;
        }
        let block_slice = slice_block(common_payload, off, len, "common block")?;
        let block = decode_common_block(block_slice, parsed.block_zstd)?;
        for &idx in wanted {
            if let Some(site) = block.site(idx) {
                out.push((
                    idx,
                    SitePosting {
                        carriers: site.carriers.clone(),
                        hom_alt: site.hom_alt.clone(),
                        phased: site.phased.clone(),
                        pass: site.pass.clone(),
                        gq_bins: Vec::new(),
                    },
                ));
            }
        }
    }

    if !parsed.wsyl_dir.is_empty() && out.len() < wanted.len() {
        let wsyl_payload = sites_slice
            .get(parsed.wsyl_payload_off..parsed.wsyl_payload_off + parsed.wsyl_payload_len)
            .ok_or_else(|| CoreError::Codec("wsyl payload out of bounds".to_owned()))?;
        for &(first, last, off, len) in &parsed.wsyl_dir {
            if !wanted.iter().any(|&idx| first <= idx && idx <= last) {
                continue;
            }
            let block_slice = slice_block(wsyl_payload, off, len, "wsyl block")?;
            let block = warptile_codec::WsylBlock::decode_wire(block_slice)?;
            if !wanted
                .iter()
                .any(|idx| block.site_keys().binary_search(idx).is_ok())
            {
                continue;
            }
            for decoded in block.decode_site_word_planes() {
                if wanted.binary_search(&decoded.site_key).is_ok() {
                    let carriers = warptile_codec::bitmap_from_words(&decoded.carriers);
                    let hom_alt = warptile_codec::bitmap_from_words(&decoded.hom_alt);
                    let phased = if decoded.unphased.is_empty() {
                        carriers.clone()
                    } else {
                        carriers.andnot(&warptile_codec::bitmap_from_u16s(&decoded.unphased))
                    };
                    let pass = if decoded.pass_fail.is_empty() {
                        carriers.clone()
                    } else {
                        carriers.andnot(&warptile_codec::bitmap_from_u16s(&decoded.pass_fail))
                    };
                    out.push((
                        decoded.site_key,
                        SitePosting {
                            carriers,
                            hom_alt,
                            phased,
                            pass,
                            gq_bins: Vec::new(),
                        },
                    ));
                }
            }
        }
    }

    if parsed.rare_count > 0 && out.len() < wanted.len() {
        let rare_payload = sites_slice
            .get(parsed.rare_payload_off..parsed.rare_payload_off + parsed.rare_payload_len)
            .ok_or_else(|| CoreError::Codec("rare payload out of bounds".to_owned()))?;
        for &idx in wanted {
            if out.iter().any(|&(found, _)| found == idx) {
                continue;
            }
            let r_idx = parsed
                .rare_dir
                .partition_point(|&(_, last, _, _)| last < idx);
            if let Some(&(first, _, off, len)) = parsed.rare_dir.get(r_idx)
                && first <= idx
            {
                let mb = slice_block(rare_payload, off, len, "rare mini-block")?;
                if let Some(entry) = lookup_rare_block(mb, idx, parsed.block_zstd)? {
                    out.push((idx, SitePosting::from_rare_entry(&entry)));
                }
            }
        }
    }

    out.sort_unstable_by_key(|&(idx, _)| idx);
    Ok(out)
}

/// Reads the list of explicit `*` calls and returns the one-copy and two-copy subjects at a position.
fn read_stars_at(cur: &mut WireCursor<'_>, pos_0based: u32) -> Result<(Bitmap, Bitmap), CoreError> {
    let (mut het, mut hom) = (Bitmap::new(), Bitmap::new());
    for _ in 0..read_count(cur, 12, "star count")? {
        let here = cur.read_u32()? == pos_0based;
        for (set, name) in [(&mut het, "star_het"), (&mut hom, "star_hom")] {
            let raw = cur.read_bytes_u32()?;
            if here {
                let subjects = Bitmap::try_deserialize::<Portable>(raw)
                    .ok_or_else(|| CoreError::Codec(format!("corrupt {name} bitmap")))?;
                check_local_bitmap(&subjects, name)?;
                set.or_inplace(&subjects);
            }
        }
    }
    Ok((het, hom))
}

fn decode_locus_slice_from_wire(
    section_bytes: &[u8],
    expected_stripe: SubjectStripeId,
    expected_modality: ModalitySlot,
    expected_window: WindowId,
    pos_0based: u32,
    min_band: CallabilityBand,
    allele_indices: &[u32],
) -> Result<LocusSectionSlice, CoreError> {
    let mut cur = WireCursor::new(section_bytes);
    let stripe = SubjectStripeId(cur.read_u32()?);
    if stripe != expected_stripe {
        return Err(CoreError::Codec(
            "section directory stripe mismatch".to_owned(),
        ));
    }
    let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
    if modality != expected_modality {
        return Err(CoreError::Codec(
            "section directory modality mismatch".to_owned(),
        ));
    }

    let scope_count = read_count(&mut cur, 8, "scope count")?;
    let _ = cur.read_slice(scope_count.saturating_mul(8))?;
    let _qc_raw = cur.read_bytes_u32()?;
    let targeted_count = read_count(&mut cur, 8, "targeted count")?;
    for _ in 0..targeted_count {
        let _t_pos = cur.read_u32()?;
        let _raw_bmp = cur.read_bytes_u32()?;
    }

    let mut active = StripeBitset::new();
    let mut ref_pass = StripeBitset::new();
    let mut callability_start = cur.clone();
    decode_lazy_callability_at(
        &mut cur,
        expected_window,
        pos_0based,
        min_band,
        &mut active,
        &mut ref_pass,
    )?;
    let mut called = ref_pass.clone();
    if min_band != CallabilityBand::Band1Low {
        decode_lazy_callability_at(
            &mut callability_start,
            expected_window,
            pos_0based,
            CallabilityBand::Band1Low,
            &mut active,
            &mut called,
        )?;
    }

    let sites_slice = cur.read_bytes_u32()?;
    let mut wanted: Vec<u32> = allele_indices.to_vec();
    wanted.sort_unstable();
    wanted.dedup();
    let sites = decode_target_sites(sites_slice, &wanted)?;

    let offset_u64 = u64::from(pos_0based).saturating_sub(expected_window.start_pos_0based());
    let mut inferred_het = Bitmap::new();
    let mut inferred_hom = Bitmap::new();

    let sdp_raw = cur.read_bytes_u32()?;
    if !sdp_raw.is_empty()
        && let Ok(off16) = u16::try_from(offset_u64)
    {
        (inferred_het, inferred_hom) = SpanningDeletionPlane::decode_wire(sdp_raw)?.star_at(off16);
    }

    let (star_het, star_hom) = read_stars_at(&mut cur, pos_0based)?;

    let (mut ploidy, mut star_ploidy, mut own_calls) = (Vec::new(), Vec::new(), Vec::new());
    read_ploidy(&mut cur, |item| {
        let (list, p) = match item {
            PloidyItem::All(p) => (&mut ploidy, p),
            PloidyItem::InferredStar(p) => (&mut star_ploidy, p),
            PloidyItem::OwnRecord {
                allele_idx,
                single,
                subjects,
            } => {
                if wanted.contains(&allele_idx) {
                    add_own_record(&mut own_calls, allele_idx, single, &subjects);
                }
                return;
            }
        };
        if pos_0based >= p.start_0based && pos_0based < p.end_0based_excl {
            let (local, exception) = (p.local, p.exception);
            list.push(PloidyEntry { local, exception });
        }
    })?;

    Ok(LocusSectionSlice {
        active,
        ref_pass,
        called,
        star_het,
        star_hom,
        inferred_het,
        inferred_hom,
        ploidy,
        star_ploidy,
        own_calls,
        sites,
    })
}

impl<B: AsRef<[u8]>> SuperTileView<B> {
    /// Lazily decodes a single-locus [`LocusSectionSlice`] for `(stripe, modality)` at
    /// `pos_0based`, decoding only the target `4 kb` BSI sub-block, the requested `allele_indices`,
    /// spanning deletions at `pos_0based`, and ploidy exceptions covering `pos_0based`.
    ///
    /// Returns `Ok(None)` if `(stripe, modality)` has no section in this tile.
    ///
    /// # Errors
    /// Returns wire, interval, or codec errors if the section payload is malformed or `pos_0based`
    /// lies outside this tile's window.
    pub fn decode_locus_section_slice(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        pos_0based: u32,
        min_band: CallabilityBand,
        allele_indices: &[u32],
    ) -> Result<Option<LocusSectionSlice>, CoreError> {
        let Some(slice) = self.section_slice(stripe, modality) else {
            return Ok(None);
        };
        let (body, _) = self.split_section(slice)?;
        decode_locus_slice_from_wire(
            body,
            stripe,
            modality,
            self.window(),
            pos_0based,
            min_band,
            allele_indices,
        )
        .map(Some)
    }
}
