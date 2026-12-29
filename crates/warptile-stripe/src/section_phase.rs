//! Phase of a [`ModalitySection`]: the `WPHS` block behind the section payload.
//!
//! Tiles with [`FLAG_PHASE`] append the block to every section that
//! has phase to keep. The `WSEC` sub-TOC does not describe it, so readers that only count never
//! fetch or parse it.

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    PhasePlane, PhaseSiteRef, StoredPhase, SubjectSet, WSYL_MAX_SITES, WSYL_MIN_CARRIERS,
    is_subset_plane,
};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, ModalitySlot, SubjectStripeId};

use crate::planes::{DecodedHaplotypes, Haplotypes, SitePlane};
use crate::range_read::split_section_subtoc;
use crate::section::ModalitySection;
use crate::section_wire::SectionPart;
use crate::supertile::{FLAG_HETEROPLASMY, FLAG_PHASE, FLAG_SECTION_SUBTOC};
use crate::supertile_view::SuperTileView;
use crate::wirefmt::expect_eof;

/// What a [`ModalitySection`] knows about phase and allele order.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub enum SectionPhase {
    /// Nothing is stored. The haplotype order of calls that the site planes flag as phased is
    /// unknown: such tiles were written before haplotype order was kept.
    #[default]
    Unknown,
    /// The tile stores phase, but this section was decoded without it.
    NotLoaded,
    /// As [`Self::NotLoaded`], with the stored block at hand to remove subjects and to write it
    /// again. It fits the genotypes of the section only as long as they change by
    /// [`SuperTile::scrub_subjects`](crate::SuperTile::scrub_subjects).
    Stored(StoredPhase),
    /// Phase and allele order of all genotypes.
    Loaded(PhasePlane),
}

impl SectionPhase {
    /// The loaded plane, or `None` when the tile stores none.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the section was decoded without its phase.
    pub fn plane(&self) -> Result<Option<&PhasePlane>, CoreError> {
        match self {
            Self::Unknown => Ok(None),
            Self::NotLoaded | Self::Stored(_) => Err(CoreError::Codec(
                "section was decoded without its phase".to_owned(),
            )),
            Self::Loaded(plane) => Ok(Some(plane)),
        }
    }

    /// Call this before removing `shredded` from `sites`.
    pub(crate) fn scrub_subjects(
        &mut self,
        shredded: &Bitmap,
        sites: &[SitePlane],
    ) -> Result<(), CoreError> {
        match self {
            Self::Unknown | Self::NotLoaded => Ok(()),
            Self::Stored(stored) => stored.scrub_subjects(shredded, &phase_sites(sites, |_| None)),
            Self::Loaded(plane) => {
                plane.scrub_subjects(shredded);
                Ok(())
            }
        }
    }

    /// Renumbers alleles; alleles without a new number must have lost all carriers.
    pub(crate) fn remap_alleles(&mut self, new_index: impl Fn(u32) -> Option<u32>) {
        if let Self::Stored(stored) = self {
            stored.remap_alleles(new_index);
        } else if let Self::Loaded(plane) = self {
            let old = std::mem::take(&mut plane.first);
            plane.first = old
                .into_iter()
                .filter_map(|(allele, set)| Some((new_index(allele)?, set)))
                .collect();
        }
    }
}

/// Site planes in the order the phase codec wants, with the haplotypes that are stored with them.
fn phase_sites<'a>(
    sites: &'a [SitePlane],
    first: impl Fn(u32) -> Option<&'a Bitmap>,
) -> Vec<PhaseSiteRef<'a>> {
    let mut refs: Vec<PhaseSiteRef<'_>> = sites
        .iter()
        .map(|s| PhaseSiteRef {
            site_key: s.allele_idx(),
            carriers: s.carriers(),
            hom_alt: s.hom_alt(),
            phased: s.phased(),
            first: first(s.allele_idx()),
        })
        .collect();
    refs.sort_unstable_by_key(|s| s.site_key);
    refs
}

impl ModalitySection {
    /// Attaches the phase of all calls. A plane that states nothing is kept only if some call is
    /// phased, because its absence would mean that their order is unknown.
    #[must_use]
    pub fn with_phase(mut self, plane: PhasePlane) -> Self {
        let any_phased = self.sites.iter().any(|s| !s.phased().is_empty());
        self.phase = if any_phased || !plane.is_empty() {
            SectionPhase::Loaded(plane)
        } else {
            SectionPhase::Unknown
        };
        self
    }

    /// The sites to store as `WSYL` 64-site biological haplotype syllables: GQ-less sites with
    /// `k_stripe >= 16` in 64-site blocks where most carriers are phased and `first` is valid.
    /// `none` is an empty set.
    pub(crate) fn haplotypes<'a>(&'a self, none: &'a Bitmap) -> Haplotypes<'a> {
        let SectionPhase::Loaded(plane) = &self.phase else {
            return Haplotypes::new();
        };
        let eligible =
            |site: &&SitePlane| site.k_stripe() >= WSYL_MIN_CARRIERS && site.gq_bins().is_empty();
        let mut sites: Vec<&SitePlane> = self.sites.iter().filter(eligible).collect();
        sites.sort_unstable_by_key(|site| site.allele_idx());
        let blocks = sites.chunks(WSYL_MAX_SITES);
        let is_phased = |block: &&[&SitePlane]| {
            let phased: u64 = block.iter().map(|s| s.phased().cardinality()).sum();
            let carriers: u64 = block.iter().map(|s| s.k_stripe()).sum();
            if phased.saturating_mul(2) <= carriers {
                return false;
            }
            block.iter().all(|s| {
                let first = plane.first.get(&s.allele_idx()).unwrap_or(none);
                is_subset_plane(first, &s.het())
            })
        };
        let first = |site: &&SitePlane| {
            let allele = site.allele_idx();
            (allele, plane.first.get(&allele).unwrap_or(none))
        };
        blocks.filter(is_phased).flatten().map(first).collect()
    }

    pub(crate) fn encode_phase(
        &self,
        haplotypes: &Haplotypes<'_>,
        w: &mut WireWriter,
    ) -> Result<(), CoreError> {
        if let SectionPhase::Stored(stored) = &self.phase {
            w.write_raw(&stored.encode_wire()?);
        } else if let Some(plane) = self.phase.plane()? {
            let sites = phase_sites(&self.sites, |allele| haplotypes.get(&allele).copied());
            w.write_raw(&plane.encode_wire(&sites)?);
        }
        Ok(())
    }
}

impl<B: AsRef<[u8]>> SuperTileView<B> {
    /// Lazily decodes a single `(stripe, modality)` [`ModalitySection`] on demand.
    ///
    /// Phase is not decoded: where the tile stores it, the section's phase is
    /// [`SectionPhase::NotLoaded`]. See [`Self::decode_section_with_phase`].
    ///
    /// # Errors
    /// Returns wire or codec errors if the section payload is malformed.
    pub fn decode_section(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
    ) -> Result<Option<ModalitySection>, CoreError> {
        let Some(slice) = self.section_slice(stripe, modality) else {
            return Ok(None);
        };
        let (mut section, _, phase) = self.decode_section_slice(slice, None)?;
        if !phase.is_empty() {
            section.phase = SectionPhase::NotLoaded;
        }
        Ok(Some(section))
    }

    /// Same as [`Self::decode_section`] with the phase of all calls.
    ///
    /// # Errors
    /// Returns wire or codec errors if the section payload is malformed.
    pub fn decode_section_with_phase(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
    ) -> Result<Option<ModalitySection>, CoreError> {
        let Some(slice) = self.section_slice(stripe, modality) else {
            return Ok(None);
        };
        let (mut section, haplotypes, phase) = self.decode_section_slice(slice, None)?;
        if !phase.is_empty() {
            let sites = phase_sites(&section.sites, |allele| {
                haplotypes.get(&allele).map(SubjectSet::bitmap)
            });
            section.phase = SectionPhase::Loaded(PhasePlane::decode_wire(phase, &sites)?);
        }
        Ok(Some(section))
    }

    /// Same as [`Self::decode_section_with_phase`], but only for the genotypes at the ascending
    /// `positions`, which is much faster if they are few. Do not ask the section about others: it
    /// lacks a part of their alleles and has no callability there.
    ///
    /// # Errors
    /// Returns wire or codec errors if what is decoded is malformed, and
    /// [`CoreError::InvalidInterval`] for a position outside the window.
    pub fn decode_section_at(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        positions: &[u32],
        with_phase: bool,
    ) -> Result<Option<ModalitySection>, CoreError> {
        let Some(slice) = self.section_slice(stripe, modality) else {
            return Ok(None);
        };
        let (_, stored_phase) = self.split_section(slice)?;
        let mut alleles = Vec::new();
        for pos in positions {
            alleles.extend(self.alleles_at_pos(*pos)?.into_iter().map(|(idx, _)| idx));
        }
        alleles.sort_unstable();
        let mut part = SectionPart {
            positions,
            alleles: Some(&alleles),
        };
        let (mut section, haplotypes, _) = self.decode_section_slice(slice, Some(&part))?;
        if stored_phase.is_empty() {
            return Ok(Some(section));
        }
        if !with_phase {
            section.phase = SectionPhase::NotLoaded;
            return Ok(Some(section));
        }
        let (mut plane, is_complete) = PhasePlane::decode_wire_alone(stored_phase)?;
        let is_known = |site: &SitePlane| {
            site.phased().is_empty()
                || haplotypes.contains_key(&site.allele_idx())
                || alleles.binary_search(&site.allele_idx()).is_err()
        };
        if is_complete || section.sites.iter().all(is_known) {
            let first = haplotypes.into_iter().filter(|(_, set)| set.count() > 0);
            let first = first.map(|(allele, set)| (allele, set.into_bitmap()));
            plane.first.extend(first);
            section.phase = SectionPhase::Loaded(plane);
            return Ok(Some(section));
        }
        // The order of a genotype is predicted from those before it.
        part.alleles = None;
        let (mut section, haplotypes, _) = self.decode_section_slice(slice, Some(&part))?;
        let sites = phase_sites(&section.sites, |allele| {
            haplotypes.get(&allele).map(SubjectSet::bitmap)
        });
        let last = alleles.last().copied().unwrap_or(0);
        let plane = PhasePlane::decode_until(stored_phase, &sites, last)?;
        section.phase = SectionPhase::Loaded(plane);
        Ok(Some(section))
    }

    /// Same as [`Self::decode_section`], keeping the phase as [`SectionPhase::Stored`], or decoded if a
    /// part of it is stored with the genotypes.
    pub(crate) fn decode_section_for_rewrite(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
    ) -> Result<Option<ModalitySection>, CoreError> {
        let Some(slice) = self.section_slice(stripe, modality) else {
            return Ok(None);
        };
        let (mut section, haplotypes, phase) = self.decode_section_slice(slice, None)?;
        if !haplotypes.is_empty() {
            let sites = phase_sites(&section.sites, |allele| {
                haplotypes.get(&allele).map(SubjectSet::bitmap)
            });
            section.phase = SectionPhase::Loaded(PhasePlane::decode_wire(phase, &sites)?);
        } else if !phase.is_empty() {
            section.phase = SectionPhase::Stored(StoredPhase::parse(phase)?);
        }
        Ok(Some(section))
    }

    /// Splits the slice of a section into its payload, without sub-TOC, and its phase block.
    pub(crate) fn split_section<'s>(
        &self,
        slice: &'s [u8],
    ) -> Result<(&'s [u8], &'s [u8]), CoreError> {
        let has = |flag| self.header().flags & flag != 0;
        split_section_subtoc(slice, has(FLAG_SECTION_SUBTOC), has(FLAG_PHASE))
    }

    /// Decodes a section payload with the haplotypes in it, and returns its phase block, empty when
    /// there is none.
    fn decode_section_slice<'s>(
        &self,
        slice: &'s [u8],
        part: Option<&SectionPart<'_>>,
    ) -> Result<(ModalitySection, DecodedHaplotypes, &'s [u8]), CoreError> {
        let with_heteroplasmy = self.header().flags & FLAG_HETEROPLASMY != 0;
        let (body, phase) = self.split_section(slice)?;
        let mut cur = WireCursor::new(body);
        let resolve = |idx| -> Option<(AlleleUid, u32)> {
            let a = self.allele(idx).ok().flatten()?;
            Some((a.uid, a.pos_0based))
        };
        let (section, haplotypes) =
            ModalitySection::decode_with_alleles(&mut cur, with_heteroplasmy, part, resolve)?;
        expect_eof(&cur, "ModalitySection")?;
        Ok((section, haplotypes, phase))
    }
}
