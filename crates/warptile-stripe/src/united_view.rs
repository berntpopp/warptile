//! Tiles of one window that hold different subjects of a stripe, read as if they were one.
//!
//! Every section is decoded from each tile and united when it is asked for, so that opening costs
//! little more than the union of the allele directories.

use std::sync::Arc;

use bytes::Bytes;
use warptile_core::{AlleleUid, CoreError, ModalitySlot, SubjectStripeId, SuperTileId, WindowId};

use crate::bitset::StripeBitset;
use crate::cascade::{CascadeConfig, CascadeCounts, CascadeResult, validate_precedence};
use crate::cascade_full::evaluate_borrowed_full;
use crate::cascade_kernel::{BorrowedModalityInputs, evaluate_borrowed_counts};
use crate::inferred_stars::settle_and_borrow;
use crate::section::{ModalitySection, SparseSectionScratch};
use crate::supertile::{FLAG_SOMATIC, LocusQuery, SuperTile, TileAllele};
use crate::supertile_view::SuperTileView;
use crate::unite::{Renumbering, mismatch};
use crate::wirefmt::to_usize;

/// Names a germline section of a tile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct SectionKey {
    /// Stripe.
    pub stripe: SubjectStripeId,
    /// Modality.
    pub modality: ModalitySlot,
}

/// The parts of a tile and their common allele directory.
#[derive(Debug)]
pub struct UnitedView {
    id: SuperTileId,
    /// Not empty.
    parts: Vec<SuperTileView<Bytes>>,
    /// New index of the alleles of each part.
    numbers: Vec<Renumbering>,
    /// Ascending by identifier.
    alleles: Vec<TileAllele>,
    /// Indices of `alleles`, ascending by position.
    by_pos: Vec<u32>,
}

/// One stored tile, or several that hold different subjects.
#[derive(Debug, Clone)]
pub enum TileView {
    /// A tile as it is stored.
    Stored(SuperTileView<Bytes>),
    /// The union of several.
    United(Arc<UnitedView>),
}

impl From<SuperTileView<Bytes>> for TileView {
    fn from(view: SuperTileView<Bytes>) -> Self {
        Self::Stored(view)
    }
}

impl UnitedView {
    fn new(parts: Vec<SuperTileView<Bytes>>) -> Result<Self, CoreError> {
        let id = parts.first().map(SuperTileView::id);
        let id = id.ok_or_else(|| mismatch("no tiles"))?;
        if parts.iter().any(|p| p.id() != id) {
            return Err(mismatch("different windows"));
        }
        let directories = parts.iter().map(|part| part.alleles_in_range(0, u32::MAX));
        let directories = directories.collect::<Result<Vec<_>, _>>()?;
        let mut alleles: Vec<TileAllele> = directories.iter().flatten().map(|a| a.1).collect();
        alleles.sort_unstable_by_key(|a| a.uid);
        alleles.dedup_by_key(|a| a.uid);
        let mut numbers = Vec::with_capacity(parts.len());
        for directory in &directories {
            let mut new = vec![u32::MAX; directory.len()];
            for (old, allele) in directory {
                let at = alleles.binary_search_by_key(&allele.uid, |a| a.uid);
                let at = at.map_err(|_| mismatch("unknown allele"))?;
                let old = to_usize(*old, "allele index")?;
                let slot = new.get_mut(old).ok_or_else(|| mismatch("allele index"))?;
                *slot = u32::try_from(at).map_err(|_| mismatch("too many alleles"))?;
            }
            numbers.push(Renumbering::new(new));
        }
        let mut by_pos: Vec<(u32, u32)> = alleles.iter().map(|a| a.pos_0based).zip(0..).collect();
        by_pos.sort_unstable();
        Ok(Self {
            id,
            parts,
            numbers,
            alleles,
            by_pos: by_pos.into_iter().map(|(_, idx)| idx).collect(),
        })
    }

    fn allele(&self, idx: u32) -> Option<TileAllele> {
        self.alleles.get(usize::try_from(idx).ok()?).copied()
    }

    fn alleles_in_range(&self, start: u32, end_excl: u32) -> Vec<(u32, TileAllele)> {
        let pos = |idx: &u32| self.allele(*idx).map_or(u32::MAX, |a| a.pos_0based);
        let from = self.by_pos.partition_point(|idx| pos(idx) < start);
        let rest = self.by_pos.iter().skip(from);
        let found = rest.map_while(|idx| Some((*idx, self.allele(*idx)?)));
        found.take_while(|(_, a)| a.pos_0based < end_excl).collect()
    }

    /// Unites what `decode` finds in each part without sorting witnesses. The smallest parts come
    /// last and are united first, so that a large one is copied only once.
    fn unite_section(
        &self,
        decode: impl Fn(&SuperTileView<Bytes>) -> Result<Option<ModalitySection>, CoreError>,
    ) -> Result<Option<ModalitySection>, CoreError> {
        let mut united: Option<ModalitySection> = None;
        for (part, numbers) in self.parts.iter().zip(&self.numbers).rev() {
            let Some(mut section) = decode(part)? else {
                continue;
            };
            if !section.is_unitable() {
                return Err(mismatch("a section needs to be built again"));
            }
            section.renumber(numbers)?;
            united = Some(match united {
                Some(later) => section.unite(later)?,
                None => section,
            });
        }
        Ok(united)
    }

    /// Unites what `decode` finds in each part and restores witness ordering.
    fn section(
        &self,
        decode: impl Fn(&SuperTileView<Bytes>) -> Result<Option<ModalitySection>, CoreError>,
    ) -> Result<Option<ModalitySection>, CoreError> {
        let mut united = self.unite_section(decode)?;
        if let Some(section) = &mut united {
            section.sort_witnesses(|uid| {
                let at = self.alleles.binary_search_by_key(uid, |a| a.uid).ok()?;
                u32::try_from(at).ok()
            });
        }
        Ok(united)
    }

    /// Unites only the queried stripe's sections (without haplotype phase) for single-locus
    /// cascade queries.
    fn prepare_locus_query<'a>(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
        scratch: &'a mut [SparseSectionScratch; 8],
    ) -> Result<
        (
            u32,
            Box<StripeBitset>,
            [BorrowedModalityInputs<'a>; 8],
            usize,
        ),
        CoreError,
    > {
        if query.stripe.stripe_group() != self.id.stripe_group {
            return Err(CoreError::Codec(format!(
                "stripe {} outside Super-Tile group",
                query.stripe.0
            )));
        }
        validate_precedence(config)?;
        let at = self
            .alleles
            .binary_search_by_key(&query.allele_uid, |a| a.uid)
            .map_err(|_| CoreError::NotFound("allele not indexed in Super-Tile".to_owned()))?;
        let idx = u32::try_from(at).map_err(|_| mismatch("too many alleles"))?;
        let pos = self
            .alleles
            .get(at)
            .map(|a| a.pos_0based)
            .ok_or_else(|| CoreError::NotFound("allele directory entry".to_owned()))?;
        let mut cohort = Box::new(config.cohort_mask.clone());
        if let Some(active) = query.active_mask {
            cohort.and_inplace(active);
        }
        let mut count = 0_usize;
        for modality in ModalitySlot::ALL {
            if !self
                .parts
                .iter()
                .any(|part| part.section_entry(query.stripe, modality).is_some())
            {
                continue;
            }
            if let Some(section) =
                self.unite_section(|part| part.decode_section(query.stripe, modality))?
                && let Some(slot) = scratch.get_mut(count)
            {
                section.populate_sparse_at(idx, pos, query.min_band, slot)?;
                count += 1;
            }
        }
        let (borrowed, b_len) = settle_and_borrow(scratch.get_mut(..count).unwrap_or_default());
        Ok((pos, cohort, borrowed, b_len))
    }

    fn query_locus_counts(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeCounts, CoreError> {
        let mut scratch: [SparseSectionScratch; 8] = Default::default();
        let (pos, cohort, borrowed, len) = self.prepare_locus_query(query, config, &mut scratch)?;
        Ok(evaluate_borrowed_counts(
            config,
            pos,
            &cohort,
            borrowed.get(..len).unwrap_or_default(),
        ))
    }

    fn query_locus_an(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeResult, CoreError> {
        let mut scratch: [SparseSectionScratch; 8] = Default::default();
        let (pos, cohort, borrowed, len) = self.prepare_locus_query(query, config, &mut scratch)?;
        Ok(evaluate_borrowed_full(
            config,
            pos,
            &cohort,
            borrowed.get(..len).unwrap_or_default(),
            false,
        ))
    }

    fn decode(
        &self,
        decode: impl Fn(&[u8]) -> Result<SuperTile, CoreError>,
    ) -> Result<SuperTile, CoreError> {
        let mut parts = self.parts.iter().rev().map(|p| decode(p.as_bytes()));
        let last = parts.next().ok_or_else(|| mismatch("no tiles"))??;
        parts.try_fold(last, |later, part| part?.unite(later))
    }
}

impl TileView {
    /// Views tiles with different subjects, the largest first, as one.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are none or they are of different windows.
    pub fn of_parts(mut parts: Vec<SuperTileView<Bytes>>) -> Result<Self, CoreError> {
        if parts.len() == 1
            && let Some(only) = parts.pop()
        {
            return Ok(Self::Stored(only));
        }
        UnitedView::new(parts).map(|view| Self::United(Arc::new(view)))
    }

    /// The stored tiles, which have allele directories of their own.
    #[must_use]
    pub fn parts(&self) -> &[SuperTileView<Bytes>] {
        match self {
            Self::Stored(view) => std::slice::from_ref(view),
            Self::United(view) => &view.parts,
        }
    }

    /// Stored bytes of all parts.
    #[must_use]
    pub fn byte_len(&self) -> usize {
        self.parts().iter().map(|p| p.as_bytes().len()).sum()
    }

    /// Window of the tile.
    #[must_use]
    pub fn window(&self) -> WindowId {
        match self {
            Self::Stored(view) => view.window(),
            Self::United(view) => view.id.window,
        }
    }

    /// Whether any part has somatic calls.
    #[must_use]
    pub fn has_somatic(&self) -> bool {
        let mut parts = self.parts().iter();
        parts.any(|p| p.header().flags & FLAG_SOMATIC != 0)
    }

    /// Number of alleles in the directory.
    #[must_use]
    pub fn allele_count(&self) -> u32 {
        match self {
            Self::Stored(view) => view.allele_count(),
            Self::United(view) => u32::try_from(view.alleles.len()).unwrap_or(u32::MAX),
        }
    }

    /// Reads the directory entry of `allele_idx`.
    ///
    /// # Errors
    /// Same as [`SuperTileView::allele`].
    pub fn allele(&self, allele_idx: u32) -> Result<Option<TileAllele>, CoreError> {
        match self {
            Self::Stored(view) => view.allele(allele_idx),
            Self::United(view) => Ok(view.allele(allele_idx)),
        }
    }

    /// Index of an allele in the directory.
    #[must_use]
    pub fn allele_index(&self, uid: &AlleleUid) -> Option<u32> {
        match self {
            Self::Stored(view) => view.allele_index(uid),
            Self::United(view) => {
                let at = view.alleles.binary_search_by_key(uid, |a| a.uid).ok()?;
                u32::try_from(at).ok()
            }
        }
    }

    /// Alleles anchored at a position, with their index.
    ///
    /// # Errors
    /// Same as [`SuperTileView::alleles_at_pos`].
    pub fn alleles_at_pos(&self, pos_0based: u32) -> Result<Vec<(u32, TileAllele)>, CoreError> {
        match self {
            Self::Stored(view) => view.alleles_at_pos(pos_0based),
            Self::United(view) => {
                Ok(view.alleles_in_range(pos_0based, pos_0based.saturating_add(1)))
            }
        }
    }

    /// Alleles of a half-open range with their index, ascending by position.
    ///
    /// # Errors
    /// Same as [`SuperTileView::alleles_in_range`].
    pub fn alleles_in_range(
        &self,
        start_0based: u32,
        end_0based_excl: u32,
    ) -> Result<Vec<(u32, TileAllele)>, CoreError> {
        match self {
            Self::Stored(view) => view.alleles_in_range(start_0based, end_0based_excl),
            Self::United(view) => Ok(view.alleles_in_range(start_0based, end_0based_excl)),
        }
    }

    /// Germline sections, ascending.
    ///
    /// # Errors
    /// Same as [`SuperTileView::section_directory`].
    pub fn section_directory(&self) -> Result<Vec<SectionKey>, CoreError> {
        let mut keys = Vec::new();
        for part in self.parts() {
            let entries = part.section_directory()?.into_iter();
            keys.extend(entries.map(|e| SectionKey {
                stripe: e.stripe,
                modality: e.modality,
            }));
        }
        keys.sort_unstable();
        keys.dedup();
        Ok(keys)
    }

    /// Same as [`SuperTileView::decode_section`].
    ///
    /// # Errors
    /// Decoding errors, and [`CoreError::Codec`] if parts share subjects or have an old form.
    pub fn decode_section(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
    ) -> Result<Option<ModalitySection>, CoreError> {
        match self {
            Self::Stored(view) => view.decode_section(stripe, modality),
            Self::United(view) => view.section(|part| part.decode_section(stripe, modality)),
        }
    }

    /// Same as [`SuperTileView::decode_section_with_phase`].
    ///
    /// # Errors
    /// Same as [`Self::decode_section`].
    pub fn decode_section_with_phase(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
    ) -> Result<Option<ModalitySection>, CoreError> {
        match self {
            Self::Stored(view) => view.decode_section_with_phase(stripe, modality),
            Self::United(view) => {
                view.section(|part| part.decode_section_with_phase(stripe, modality))
            }
        }
    }

    /// Same as [`SuperTileView::decode_section_at`]. Several parts are decoded as a whole.
    ///
    /// # Errors
    /// Same as [`Self::decode_section`].
    pub fn decode_section_at(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        positions: &[u32],
        with_phase: bool,
    ) -> Result<Option<ModalitySection>, CoreError> {
        match self {
            Self::Stored(view) => view.decode_section_at(stripe, modality, positions, with_phase),
            Self::United(_) if with_phase => self.decode_section_with_phase(stripe, modality),
            Self::United(_) => self.decode_section(stripe, modality),
        }
    }

    /// Decodes everything.
    ///
    /// # Errors
    /// Same as [`Self::decode_section`].
    pub fn decode(&self) -> Result<SuperTile, CoreError> {
        match self {
            Self::Stored(view) => SuperTile::decode_wire(view.as_bytes()),
            Self::United(view) => view.decode(SuperTile::decode_wire),
        }
    }

    /// Decodes everything but the haplotype order, which takes longer than the rest.
    ///
    /// # Errors
    /// Same as [`Self::decode_section`].
    pub fn decode_without_phase(&self) -> Result<SuperTile, CoreError> {
        match self {
            Self::Stored(view) => SuperTile::decode_without_phase(view.as_bytes()),
            Self::United(view) => view.decode(SuperTile::decode_without_phase),
        }
    }

    /// Same as [`SuperTileView::query_locus_counts`].
    ///
    /// # Errors
    /// Same as [`Self::decode_section`], and that the allele is unknown.
    pub fn query_locus_counts(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeCounts, CoreError> {
        match self {
            Self::Stored(view) => view.query_locus_counts(query, config),
            Self::United(view) => view.query_locus_counts(query, config),
        }
    }

    /// Same as [`SuperTileView::query_locus_an`].
    ///
    /// # Errors
    /// Same as [`Self::query_locus_counts`].
    pub fn query_locus_an(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeResult, CoreError> {
        match self {
            Self::Stored(view) => view.query_locus_an(query, config),
            Self::United(view) => view.query_locus_an(query, config),
        }
    }
}

#[cfg(test)]
mod tests {
    use warptile_codec::RoaringBitmap as Bitmap;
    use warptile_codec::{PhasePlane, SpanningDeletionBuilder};
    use warptile_core::{
        AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId, PloidyException,
        PrecedenceOrder, VariantClass,
    };

    use super::*;
    use crate::callability::{BandInterval, CallabilityPlane};
    use crate::planes::SitePlane;
    use crate::section::{PloidyExceptionEntry, StarEntry};
    use crate::supertile::SuperTileBuilder;

    type TestResult = Result<(), Box<dyn std::error::Error>>;
    const WIN: WindowId = WindowId {
        contig: ContigId(1),
        window_idx: 0,
    };

    fn uid(tag: u8) -> AlleleUid {
        AlleleUid {
            coord_system: CoordSystemDigest([tag; 24]),
            anchor_sort_key: [tag; 16],
            vrs_digest: [tag.wrapping_add(1); 24],
        }
    }

    fn make_cal(pos: u32, pairs: &[(u16, CallabilityBand)]) -> Result<CallabilityPlane, CoreError> {
        let active: Bitmap = pairs.iter().map(|&(s, _)| u32::from(s)).collect();
        let ivs: Vec<BandInterval> = pairs
            .iter()
            .map(|&(s, band)| BandInterval {
                local: LocalSubjectId(s),
                start_0based: pos,
                end_0based_excl: pos + 1,
                band,
            })
            .collect();
        CallabilityPlane::build(WIN, &active, &ivs)
    }

    fn make_site(idx: u32, het: &[u32], hom: &[u32], ph: &[u32]) -> Result<SitePlane, CoreError> {
        let all = Bitmap::of(het).or(&Bitmap::of(hom));
        let gq = vec![3; usize::try_from(all.cardinality()).unwrap_or(0)];
        SitePlane::new(idx, all.clone(), Bitmap::of(hom), Bitmap::of(ph), all, gq)
    }

    fn build_two_parts(pos_a: u32, pos_b: u32) -> Result<TileView, Box<dyn std::error::Error>> {
        use CallabilityBand::{
            Band0Uncallable as B0, Band1Low as B1, Band2Medium as B2, Band3HighPass as B3,
        };
        let id = SuperTileId {
            window: WIN,
            stripe_group: 0,
        };
        let (mut b1, mut b2) = (SuperTileBuilder::new(id), SuperTileBuilder::new(id));
        let (a1, b1_idx) = (b1.add_allele(uid(1), pos_a)?, b1.add_allele(uid(2), pos_b)?);
        let (a2, p2_only) = (b2.add_allele(uid(1), pos_a)?, b2.add_allele(uid(3), pos_a)?);
        let mut sdp = SpanningDeletionBuilder::new(WIN);
        sdp.add_offsets(LocalSubjectId(2), 100, 150, false)?;
        let mut s0_wgs_1 = ModalitySection::new(
            SubjectStripeId(0),
            ModalitySlot::SrsWgs,
            make_cal(pos_a, &[(0, B3), (1, B2), (2, B0), (3, B1)])?,
        )
        .with_spanning_deletions(sdp.build()?)
        .with_phase(PhasePlane {
            first: std::collections::BTreeMap::from([(a1, Bitmap::of(&[0]))]),
            ..PhasePlane::default()
        });
        s0_wgs_1.sites.push(make_site(a1, &[0], &[1], &[0])?);
        s0_wgs_1.stars.push(StarEntry {
            pos_0based: pos_a,
            star_het: Bitmap::of(&[3]),
            star_hom: Bitmap::new(),
        });
        s0_wgs_1.ploidy.push(PloidyExceptionEntry {
            local: LocalSubjectId(0),
            start_0based: pos_a,
            end_0based_excl: pos_a + 1,
            exception: PloidyException::Haploid,
        });
        b1.add_section(s0_wgs_1, &AssayScope::FullGenome)?;

        let mut s1_wgs = ModalitySection::new(
            SubjectStripeId(1),
            ModalitySlot::SrsWgs,
            make_cal(pos_b, &[(10, B3), (11, B3)])?,
        )
        .with_phase(PhasePlane {
            first: std::collections::BTreeMap::from([(b1_idx, Bitmap::of(&[10]))]),
            ..PhasePlane::default()
        });
        s1_wgs.sites.push(make_site(b1_idx, &[10], &[], &[10])?);
        b1.add_section(s1_wgs, &AssayScope::FullGenome)?;

        let mut s0_wgs_2 = ModalitySection::new(
            SubjectStripeId(0),
            ModalitySlot::SrsWgs,
            make_cal(pos_a, &[(4, B3), (5, B0)])?,
        )
        .with_phase(PhasePlane {
            first: std::collections::BTreeMap::from([(a2, Bitmap::of(&[4]))]),
            ..PhasePlane::default()
        });
        s0_wgs_2.sites.push(make_site(a2, &[4], &[], &[4])?);
        s0_wgs_2.sites.push(make_site(p2_only, &[4], &[], &[])?);
        b2.add_section(s0_wgs_2, &AssayScope::FullGenome)?;

        let mut exome_p2 = ModalitySection::new(
            SubjectStripeId(0),
            ModalitySlot::SrsWes,
            make_cal(pos_a, &[(2, B1), (5, B3)])?,
        );
        exome_p2.sites.push(make_site(a2, &[5], &[], &[])?);
        b2.add_section(exome_p2, &AssayScope::FullGenome)?;

        let open = |b: SuperTileBuilder| -> Result<SuperTileView<Bytes>, CoreError> {
            SuperTileView::open(Bytes::from(b.build()?.encode_wire()?))
        };
        Ok(TileView::of_parts(vec![open(b1)?, open(b2)?])?)
    }

    #[test]
    fn united_locus_queries_match_full_decode_across_stripes_modalities_and_bands() -> TestResult {
        use CallabilityBand::{Band0Uncallable, Band1Low, Band2Medium, Band3HighPass};
        let view = build_two_parts(120, 340)?;
        assert!(matches!(view, TileView::United(_)));
        let decoded = view.decode()?;
        let active = StripeBitset::from_ids([0, 1, 2, 4, 5].map(LocalSubjectId));
        let cfg =
            CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), 120);
        let q = |stripe, allele_uid, min_band, active_mask| LocusQuery {
            stripe: SubjectStripeId(stripe),
            allele_uid,
            min_band,
            active_mask,
        };
        for stripe in [0, 1, 2] {
            for allele_uid in [uid(1), uid(2), uid(3)] {
                for band in [Band0Uncallable, Band1Low, Band2Medium, Band3HighPass] {
                    for mask in [None, Some(&active)] {
                        let query = q(stripe, allele_uid, band, mask);
                        assert_eq!(
                            view.query_locus_counts(&query, &cfg)?,
                            decoded.query_locus_counts(&query, &cfg)?
                        );
                        assert_eq!(
                            view.query_locus_an(&query, &cfg)?,
                            decoded.query_locus_an(&query, &cfg)?
                        );
                    }
                }
            }
        }
        assert!(matches!(
            view.query_locus_counts(&q(0, uid(99), Band2Medium, None), &cfg),
            Err(CoreError::NotFound(_))
        ));
        assert!(matches!(
            view.query_locus_an(&q(300, uid(1), Band2Medium, None), &cfg),
            Err(CoreError::Codec(_))
        ));
        Ok(())
    }
}
