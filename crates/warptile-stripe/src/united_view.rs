//! Tiles of one window that hold different subjects of a stripe, read as if they were one.
//!
//! Every section is decoded from each tile and united when it is asked for, so that opening costs
//! little more than the union of the allele directories.

use std::sync::Arc;

use bytes::Bytes;
use warptile_core::{AlleleUid, CoreError, ModalitySlot, SubjectStripeId, SuperTileId, WindowId};

use crate::cascade::{CascadeConfig, CascadeCounts, CascadeResult};
use crate::section::ModalitySection;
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

    /// Unites what `decode` finds in each part. The smallest parts come last and are united first,
    /// so that a large one is copied only once.
    fn section(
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
        if let Some(section) = &mut united {
            section.sort_witnesses(|uid| {
                let at = self.alleles.binary_search_by_key(uid, |a| a.uid).ok()?;
                u32::try_from(at).ok()
            });
        }
        Ok(united)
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
            Self::United(_) => self.decode()?.query_locus_counts(query, config),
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
            Self::United(_) => self.decode()?.query_locus_an(query, config),
        }
    }
}
