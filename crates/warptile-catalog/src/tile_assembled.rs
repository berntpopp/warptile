//! A `.wtl` tile and its sidecar before they are encoded, and the union of two of them.
//!
//! Adding people to a window decodes its tile into planes, builds the planes of the new people and
//! unites both. The calls of the people already stored never become single
//! [`Fact`](crate::facts::Fact)s, which would take hundreds of bytes each.

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_core::{AlleleUid, CoreError, SubjectStripeId};
use warptile_stripe::{SuperTile, TileView, dequantize_gq};

use crate::deletion_vectors::StripeMvccVector;
use crate::model::PlaneEntry;
use crate::tile_aux::TileAuxData;
use crate::tile_cache::CachedSuperTile;
use crate::tile_codec::EncodedStripeTile;

/// Sites with at least this many carriers in a stripe do not store `GQ` in the tile itself.
const COMMON_CARRIERS: u64 = warptile_core::COMMON_PLANE_THRESHOLD as u64;

/// Decoded tile of one `(window, stripe)`.
#[derive(Debug, Clone)]
pub(crate) struct AssembledTile {
    pub(crate) stripe: SubjectStripeId,
    pub(crate) tile: SuperTile,
    /// `None` in profiles without a sidecar.
    pub(crate) aux: Option<TileAuxData>,
    /// Plane of each allele, if asked for.
    pub(crate) planes: BTreeMap<AlleleUid, PlaneEntry>,
}

impl AssembledTile {
    /// Decodes a stored tile to add others to the subjects that `vector` keeps.
    ///
    /// Returns `None` if the tile must be built again from its facts: it holds subjects that are no
    /// longer visible, or it has an older form.
    ///
    /// # Errors
    /// Returns wire or section decoding errors.
    pub(crate) fn of_stored(
        stored: CachedSuperTile,
        vector: &StripeMvccVector,
        with_aux: bool,
    ) -> Result<Option<Self>, CoreError> {
        let tile = stored.view.decode()?;
        Ok(Self::of_decoded(tile, stored.aux, vector, with_aux))
    }

    /// Whether other tiles can be added to a stored one, see [`Self::of_stored`].
    ///
    /// # Errors
    /// Returns wire or section decoding errors.
    pub(crate) fn can_have_parts(
        stored: &CachedSuperTile,
        vector: &StripeMvccVector,
        with_aux: bool,
    ) -> Result<bool, CoreError> {
        let tile = stored.view.decode_without_phase()?;
        Ok(Self::of_decoded(tile, stored.aux.clone(), vector, with_aux).is_some())
    }

    fn of_decoded(
        tile: SuperTile,
        aux: Option<Arc<TileAuxData>>,
        vector: &StripeMvccVector,
        with_aux: bool,
    ) -> Option<Self> {
        if !tile.is_unitable() || !tile.somatic().is_empty() && vector.tombstone_count() > 0 {
            return None;
        }
        let hides_some = tile.subjects().any(|(stripe, modality, subjects)| {
            stripe != vector.stripe || !subjects.is_subset(&vector.effective_active(modality))
        });
        if hides_some {
            return None;
        }
        let aux = with_aux.then(|| aux.map_or_else(TileAuxData::default, Arc::unwrap_or_clone));
        // The plane says where a `*` is, the sidecar why. If it does not, the facts are made up
        // from the plane for all subjects or for none.
        if aux.as_ref().is_some_and(|a| a.star_facts.is_empty()) && tile.has_stars() {
            return None;
        }
        Some(Self {
            stripe: vector.stripe,
            tile,
            aux,
            planes: BTreeMap::new(),
        })
    }

    /// Whether some subject has data of the same kind in both tiles.
    pub(crate) fn shares_subjects(&self, other: &Self) -> bool {
        self.tile.shares_subjects(&other.tile)
    }

    /// The tile of the subjects of both sides, who must be different ones.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the tiles cannot be united.
    pub(crate) fn unite(mut self, mut other: Self) -> Result<Self, CoreError> {
        let aux = match (self.aux.take(), other.aux.take()) {
            (Some(mut ours), Some(mut theirs)) => {
                keep_exact_attrs(&mut ours, &self.tile, &other.tile);
                keep_exact_attrs(&mut theirs, &other.tile, &self.tile);
                ours.unite(theirs);
                Some(ours)
            }
            (ours, theirs) => ours.or(theirs),
        };
        Ok(Self {
            stripe: self.stripe,
            tile: self.tile.unite(other.tile)?,
            aux,
            planes: BTreeMap::new(),
        })
    }

    /// Encodes the tile and its sidecar.
    ///
    /// # Errors
    /// Returns wire encoding errors.
    pub(crate) fn encode(self, generation: u64) -> Result<EncodedStripeTile, CoreError> {
        Ok(self.encode_and_keep(generation)?.0)
    }

    /// As [`Self::encode`], and gives the tile back.
    pub(crate) fn encode_and_keep(
        self,
        generation: u64,
    ) -> Result<(EncodedStripeTile, SuperTile), CoreError> {
        let wtl_bytes = self.tile.encode_wire()?;
        let window = self.tile.id().window;
        let aux = self.aux.filter(|aux| !aux.is_empty());
        let mut aux_col_bytes = None;
        if let Some(aux) = &aux {
            aux_col_bytes = Some(aux.encode_as_detached_column(window, self.stripe, generation)?);
        }
        let encoded = EncodedStripeTile {
            wtl_bytes,
            aux_col_bytes,
            aux_data: aux,
            planes: self.planes,
        };
        Ok((encoded, self.tile))
    }
}

/// The sidecar of the union of the parts of `view`, which have the sidecars `aux`.
///
/// # Errors
/// Returns decoding errors, and [`CoreError::Codec`] if the parts cannot be united.
pub(crate) fn unite_aux(
    stripe: SubjectStripeId,
    view: &TileView,
    aux: Vec<TileAuxData>,
) -> Result<TileAuxData, CoreError> {
    let parts = view.parts().iter().zip(aux).rev();
    let mut parts = parts.map(|(part, aux)| {
        Ok(AssembledTile {
            stripe,
            tile: SuperTile::decode_without_phase(part.as_bytes())?,
            aux: Some(aux),
            planes: BTreeMap::new(),
        })
    });
    let last = parts.next().transpose()?;
    let united = parts.try_fold(last, |later, part: Result<AssembledTile, CoreError>| {
        later.map(|later| part?.unite(later)).transpose()
    })?;
    Ok(united.and_then(|tile| tile.aux).unwrap_or_default())
}

/// Copies the `GQ` of rare sites of `tile` to `aux` where the site gets common with `other`.
fn keep_exact_attrs(aux: &mut TileAuxData, tile: &SuperTile, other: &SuperTile) {
    let index = |idx: u32| usize::try_from(idx).unwrap_or(usize::MAX);
    for section in tile.sections() {
        let theirs = other.sections().filter(|s| s.modality == section.modality);
        let mut their_counts = vec![0_u64; other.alleles().len()];
        for site in theirs.flat_map(|s| &s.sites) {
            if let Some(count) = their_counts.get_mut(index(site.allele_idx())) {
                *count = site.k_stripe();
            }
        }
        for site in &section.sites {
            let count = site.k_stripe();
            let allele = tile.alleles().get(index(site.allele_idx()));
            let Some(allele) = allele.filter(|_| count > 0 && count < COMMON_CARRIERS) else {
                continue;
            };
            let theirs = other.allele_index(&allele.uid);
            let theirs = theirs.and_then(|idx| their_counts.get(index(idx)));
            if count.saturating_add(theirs.copied().unwrap_or(0)) < COMMON_CARRIERS {
                continue;
            }
            let key = (section.modality, allele.uid);
            let before = aux.exact_call_attrs.remove(&key).unwrap_or_default();
            let (mut before, mut known) = (before.into_iter().peekable(), Vec::new());
            for (rank, raw) in site.carriers().iter().enumerate() {
                let Ok(local) = u16::try_from(raw) else {
                    continue;
                };
                let gq = site.gq_bins().get(rank).copied().map_or(0, dequantize_gq);
                let plain = (local, gq, site.hom_alt().contains(raw));
                let exact = before.next_if(|(id, ..)| *id == local);
                known.extend(exact.or((gq != 0).then_some(plain)));
            }
            if !known.is_empty() {
                aux.exact_call_attrs.insert(key, known);
            }
        }
    }
}

#[cfg(test)]
#[path = "tile_assembled_tests.rs"]
pub(crate) mod tests;
