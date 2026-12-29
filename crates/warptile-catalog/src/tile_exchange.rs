//! Rewrites a tile of which only a few people change.
//!
//! The planes of all others stay planes. Taken apart into single [`Fact`]s, the calls of a dense
//! window of some thousand people need hundreds of megabytes, and nearly all of the time.

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{AlleleUid, CoreError, SubjectStripeId, WindowId};
use warptile_stripe::{SuperTile, SuperTileView, TileView};

use crate::deletion_vectors::StripeMvccVector;
use crate::engine_scrub::{tile_is_empty, without_people};
use crate::facts::{Fact, is_fact_live};
use crate::facts_fold::apply_wal;
use crate::facts_runs::expand_run_list;
use crate::memwal::WalEntry;
use crate::model::{AllelePlane, PlaneEntry};
use crate::query_overlay::wal_subjects;
use crate::slot_swaps::{SlotSwaps, SwapCount};
use crate::tile_assembled::AssembledTile;
use crate::tile_codec::{
    EncodedStripeTile, TileAuxData, TileBuildOptions, assemble_tile, extract_subject_facts,
};

/// What changes in the windows of a stripe.
#[derive(Clone, Copy)]
pub(crate) struct Changes<'a> {
    /// Tells who is visible.
    pub(crate) vector: &'a StripeMvccVector,
    /// Log entries of the window to fold in, in log order.
    pub(crate) wal: &'a [WalEntry],
    /// Callset slots that get other facts after that.
    pub(crate) swaps: Option<&'a SlotSwaps>,
}

/// A stored tile, or one of the parts of a tile, which have different people.
pub(crate) struct Part {
    pub(crate) view: TileView,
    /// The content of `view`.
    tile: SuperTile,
    /// `None` in profiles without a sidecar.
    pub(crate) aux: Option<TileAuxData>,
}

impl Part {
    /// # Errors
    /// Returns decoding errors.
    pub(crate) fn decode(
        wtl: Bytes,
        aux: Option<Bytes>,
        skip_aux: bool,
    ) -> Result<Self, CoreError> {
        let aux = aux.map(|raw| TileAuxData::decode_from_detached_column(&raw));
        let aux = aux.transpose()?.unwrap_or_default();
        let view = TileView::from(SuperTileView::open(wtl)?);
        Ok(Self {
            tile: view.decode()?,
            view,
            aux: (!skip_aux).then_some(aux),
        })
    }

    /// Whether people can be exchanged in the planes. It cannot be done for older forms, and not if the
    /// deletions behind the `*` are unknown: these are made up for all people or for none.
    pub(crate) fn can_exchange(&self) -> bool {
        let lacks_origins = |aux: &TileAuxData| aux.star_facts.is_empty();
        let lacks_origins = || self.aux.as_ref().is_some_and(lacks_origins);
        self.tile.is_unitable() && !(self.tile.has_stars() && lacks_origins())
    }

    /// Facts of `people`. Their runs become exact bands, because other parts cover other positions.
    fn facts_of(&self, stripe: SubjectStripeId, people: &Bitmap) -> Result<Vec<Fact>, CoreError> {
        let (aux, sections) = (self.aux.as_ref(), self.tile.sections());
        let some = Some(people);
        let mut facts = extract_subject_facts(stripe, &self.view, aux, sections, some, true)?;
        let runs = facts.iter().filter(|f| matches!(f, Fact::Run(_)));
        let slots: BTreeSet<_> = runs.map(|f| (f.subject(), f.modality())).collect();
        expand_run_list(&mut facts, &slots);
        facts.retain(|f| !matches!(f, Fact::Cover(_)));
        Ok(facts)
    }
}

/// A tile after its changes.
pub(crate) struct ExchangedTile {
    /// `None` if nothing is left.
    pub(crate) encoded: Option<EncodedStripeTile>,
    /// Planes of the alleles before.
    pub(crate) previous: BTreeMap<AlleleUid, PlaneEntry>,
    pub(crate) swapped: Vec<SwapCount>,
}

impl Changes<'_> {
    /// Everybody whose data in `parts` are not, or may not be, those of the new tile.
    fn people(&self, window: WindowId, parts: &[Part]) -> Bitmap {
        let mut people = wal_subjects(window, self.wal.iter());
        for tile in parts.iter().map(|part| &part.tile) {
            for (_, modality, stored) in tile.subjects() {
                people.or_inplace(&stored.andnot(&self.vector.effective_active(modality)));
            }
            for plane in tile.somatic() {
                people.or_inplace(&plane.carriers().and(&self.vector.tombstoned_subjects));
            }
        }
        if let Some(swaps) = self.swaps {
            people.extend(swaps.subjects().map(|s| u32::from(s.local_id().0)));
        }
        people
    }

    /// Applies the changes to the parts of a stored tile, for each of which [`Part::can_exchange`]
    /// holds. The result says the same as the tile built from all facts.
    ///
    /// # Errors
    /// Returns decoding and encoding errors.
    pub(crate) fn apply(
        &self,
        (stripe, window, generation): (SubjectStripeId, WindowId, u64),
        parts: Vec<Part>,
        skip_aux: bool,
    ) -> Result<ExchangedTile, CoreError> {
        let previous = planes_of(parts.iter().map(|part| &part.tile));
        let people = self.people(window, &parts);

        let mut counts: BTreeMap<Fact, i64> = BTreeMap::new();
        for part in &parts {
            counts.extend(part.facts_of(stripe, &people)?.into_iter().map(|f| (f, 1)));
        }
        apply_wal(&mut counts, window, self.wal.iter());
        let swaps = self.swaps.map(|swaps| swaps.apply(window, &mut counts));
        counts.retain(|fact, count| *count > 0 && is_fact_live(fact, Some(self.vector)));
        let facts: Vec<Fact> = counts.into_keys().collect();
        let opts = TileBuildOptions {
            compute_planes: false,
            skip_aux,
        };
        let mut new = assemble_tile(window, stripe, None, &facts, opts)?;
        // The largest part comes first, so that small ones are united first.
        for part in parts.into_iter().rev() {
            let (mut tile, aux, _) = without_people(part.tile, part.aux, &people)?;
            tile.drop_empty_sections();
            let rest = AssembledTile {
                stripe,
                tile,
                aux,
                planes: BTreeMap::new(),
            };
            new = rest.unite(new)?;
        }
        let is_empty = tile_is_empty(&new.tile, new.aux.as_ref());
        new.planes = planes_of([&new.tile]);
        Ok(ExchangedTile {
            encoded: (!is_empty).then(|| new.encode(generation)).transpose()?,
            previous,
            swapped: swaps.unwrap_or_default(),
        })
    }
}

/// Number of carriers of each allele in tiles of different people, as `classify_live_planes` counts
/// them in facts.
fn planes_of<'t>(
    tiles: impl IntoIterator<Item = &'t SuperTile>,
) -> BTreeMap<AlleleUid, PlaneEntry> {
    let mut counts: BTreeMap<AlleleUid, u64> = BTreeMap::new();
    for tile in tiles {
        let mut carriers: BTreeMap<u32, Bitmap> = BTreeMap::new();
        for site in tile.sections().flat_map(|section| &section.sites) {
            let known = carriers.entry(site.allele_idx()).or_default();
            known.or_inplace(site.carriers());
        }
        for (index, carriers) in carriers {
            let index = usize::try_from(index).unwrap_or(usize::MAX);
            if let Some(allele) = tile.alleles().get(index) {
                let count = counts.entry(allele.uid).or_default();
                *count = count.saturating_add(carriers.cardinality());
            }
        }
    }
    let planes = counts.into_iter().map(|(uid, count)| {
        let k_stripe = u32::try_from(count).unwrap_or(u32::MAX);
        let plane = AllelePlane::classify(k_stripe);
        (uid, PlaneEntry { plane, k_stripe })
    });
    planes.collect()
}

#[cfg(test)]
#[path = "tile_exchange_tests.rs"]
mod tests;
