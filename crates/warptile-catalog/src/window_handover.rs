//! Counts of a new tile, made while its writer has it in hand, for the window summary.
//!
//! An import would otherwise decode every tile again right after it was written. The counts only
//! apply as long as everything they depend on is as it was; [`WarptileEngine`] counts all other tiles
//! from what is stored.

use std::collections::BTreeMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, CallabilityBand, ContigPloidyKind, CoordSystemDigest, CoreError, PrecedenceOrder,
    SubjectStripeId, VariantClass, WindowId,
};
use warptile_stripe::{SuperTile, TileAllele};

use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::facts::allele_scan_locus;
use crate::manifest::StripeStateRef;
use crate::query::QueryContext;
use crate::query_stripe::StripeScan;
use crate::window_summary_inputs::window_digest;
use crate::window_track::{
    CallableTrack, StripeCounts, count_scan, count_stripe, unzigzag, window_request, zigzag,
};

/// Bytes of compressed counts that wait for the summaries at most.
const MAX_BYTES: usize = 64 << 20;
/// Separate byte budget for in-memory deduplicated allele directories (~3M alleles at 44 B each).
/// When full, allele lists are omitted first (falling back to `.wtl` allele-directory reads) while
/// keeping `counts` and `modalities` intact.
const MAX_ALLELE_BYTES: usize = 128 << 20;

/// Ordered alleles of one window sharing a single [`CoordSystemDigest`], saving 24 B per allele.
#[derive(Debug)]
struct CompactAlleles {
    coord_system: Option<CoordSystemDigest>,
    entries: Vec<(u32, [u8; 16], [u8; 24])>,
}

impl CompactAlleles {
    fn from_ordered(ordered: &[(u32, AlleleUid)]) -> Option<Self> {
        let Some(&(_, first)) = ordered.first() else {
            return Some(Self {
                coord_system: None,
                entries: Vec::new(),
            });
        };
        if ordered
            .iter()
            .any(|(_, uid)| uid.coord_system != first.coord_system)
        {
            return None;
        }
        let entries = ordered
            .iter()
            .map(|&(pos, uid)| (pos, uid.anchor_sort_key, uid.vrs_digest))
            .collect();
        Some(Self {
            coord_system: Some(first.coord_system),
            entries,
        })
    }

    const fn byte_size(&self) -> usize {
        self.entries
            .len()
            .saturating_mul(std::mem::size_of::<(u32, [u8; 16], [u8; 24])>())
    }

    fn iter(&self) -> impl Iterator<Item = (u32, AlleleUid)> + '_ {
        let coord = self.coord_system;
        self.entries.iter().filter_map(move |&(pos, anchor, vrs)| {
            Some((
                pos,
                AlleleUid {
                    coord_system: coord?,
                    anchor_sort_key: anchor,
                    vrs_digest: vrs,
                },
            ))
        })
    }
}

/// Counts of one tile.
#[derive(Debug)]
pub(crate) struct CountedTile {
    /// Digest of what the counts depend on apart from the tile and the subjects.
    inputs: [u8; 32],
    /// Bitmask of modalities present in the tile.
    modalities: u8,
    /// Optional deduplicated ordered alleles in window range; omitted if allele budget is tight.
    alleles: Option<CompactAlleles>,
    counts: Vec<u8>,
}

/// Counted tiles with their [name](StripeStateRef::data_key) as soon as they have one.
#[derive(Debug)]
pub(crate) struct CountedTiles {
    tiles: BTreeMap<(WindowId, SubjectStripeId), (CountedTile, String)>,
    bytes: usize,
    allele_bytes: usize,
    max_bytes: usize,
    max_allele_bytes: usize,
    saturated: bool,
    /// The subjects that were counted.
    vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
}

impl Default for CountedTiles {
    fn default() -> Self {
        Self {
            tiles: BTreeMap::new(),
            bytes: 0,
            allele_bytes: 0,
            max_bytes: MAX_BYTES,
            max_allele_bytes: MAX_ALLELE_BYTES,
            saturated: false,
            vectors: BTreeMap::new(),
        }
    }
}

/// Alleles of a tile in the window, ordered by position and identifier.
fn in_order(window: WindowId, alleles: &[(u32, TileAllele)]) -> Vec<(u32, AlleleUid)> {
    let here = alleles.iter().filter(|(_, allele)| {
        allele_scan_locus(&allele.uid).is_some_and(|(contig, _)| contig == window.contig)
    });
    let mut here: Vec<_> = here.map(|(_, a)| (a.pos_0based, a.uid)).collect();
    here.sort_unstable();
    here
}

impl CountedTile {
    /// Whether `window` in `stripe` is eligible for in-memory handover counting.
    pub(crate) fn can_count(
        ctx: QueryContext<'_>,
        window: WindowId,
        stripe: SubjectStripeId,
    ) -> bool {
        let kind = ctx.manifest.contig_kind(window.contig);
        !matches!(kind, ContigPloidyKind::ChrX | ContigPloidyKind::ChrY)
            && ctx.policy.min_ref_band != CallabilityBand::Band0Uncallable
            && ctx.partitions.tile_stripe_ref(window, stripe).is_none()
            && !ctx.wal.has_entries(window, stripe)
    }

    fn allele_byte_size(&self) -> usize {
        self.alleles.as_ref().map_or(0, CompactAlleles::byte_size)
    }

    /// Counts the subjects of `ctx` in `tile`, which is about to be the only data of `window` in
    /// `stripe`. `None` if the counts depend on more than that.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub(crate) fn of(
        ctx: QueryContext<'_>,
        window: WindowId,
        stripe: SubjectStripeId,
        tile: SuperTile,
    ) -> Result<Option<Self>, CoreError> {
        if !Self::can_count(ctx, window, stripe) {
            return Ok(None);
        }
        let order = PrecedenceOrder::default_for_class(VariantClass::Snv);
        let request = window_request(window, order);
        let alleles = tile.alleles().iter().copied().zip(0_u32..);
        let alleles: Vec<(u32, TileAllele)> = alleles
            .filter(|(allele, _)| request.range.contains(&allele.pos_0based))
            .map(|(allele, idx)| (idx, allele))
            .collect();
        let sections: Vec<_> = tile.into_sections().collect();
        let modalities = sections.iter().fold(0, |bits, s| bits | s.modality.bit());
        let scan = StripeScan::load_with(ctx, window, stripe, &request, Some(sections))?;
        let Some(scan) = scan else {
            return Ok(None);
        };
        let counts = count_scan(scan, &request, &alleles, modalities)?;
        let ordered = in_order(window, &alleles);
        let mut w = WireWriter::new();
        w.write_u8(modalities);
        counts.track.write(&mut w)?;
        let mut carried = counts.alleles.iter().peekable();
        for &(pos, uid) in &ordered {
            let own = carried.next_if(|(p, u, _)| (*p, *u) == (pos, uid));
            w.write_u8(u8::from(own.is_some()));
            if let Some((_, _, own)) = own {
                for (own, others) in own.iter().zip(counts.track.levels_at(pos)) {
                    w.write_varint_u64(zigzag(own.wrapping_sub(others)));
                }
            }
        }
        Ok(carried.next().is_none().then_some(Self {
            inputs: window_digest(ctx, window, order, u8::MAX)?,
            modalities,
            alleles: CompactAlleles::from_ordered(&ordered),
            counts: w.into_bytes(),
        }))
    }

    fn read_ordered(
        &self,
        alleles: impl Iterator<Item = (u32, AlleleUid)>,
    ) -> Result<StripeCounts, CoreError> {
        let mut r = WireCursor::new(&self.counts);
        let modalities = r.read_u8()?;
        let track = CallableTrack::read(&mut r)?;
        let (mut listed, mut own) = (Vec::new(), Vec::new());
        for (pos, uid) in alleles {
            listed.push(uid);
            if r.read_u8()? != 0 {
                let mut counts = track.levels_at(pos);
                for count in &mut counts {
                    *count = count.wrapping_add(unzigzag(r.read_varint_u64()?));
                }
                own.push((pos, uid, counts));
            }
        }
        Ok(StripeCounts {
            track,
            alleles: own,
            modalities,
            listed,
        })
    }
}

impl CountedTiles {
    /// Whether the counts byte budget is already saturated.
    pub(crate) const fn is_full(&self) -> bool {
        self.saturated || self.bytes >= self.max_bytes
    }

    /// Notes the counts of the present tile of a window, or that there are none.
    pub(crate) fn set(
        &mut self,
        window: WindowId,
        stripe: SubjectStripeId,
        tile: Option<CountedTile>,
    ) {
        if let Some((old, _)) = self.tiles.remove(&(window, stripe)) {
            self.bytes = self.bytes.saturating_sub(old.counts.len());
            self.allele_bytes = self.allele_bytes.saturating_sub(old.allele_byte_size());
            self.saturated = false;
        }
        let Some(mut tile) = tile else { return };
        let bytes = self.bytes.saturating_add(tile.counts.len());
        if bytes > self.max_bytes {
            self.saturated = true;
            return;
        }
        let a_bytes = tile.allele_byte_size();
        if self.allele_bytes.saturating_add(a_bytes) <= self.max_allele_bytes {
            self.allele_bytes = self.allele_bytes.saturating_add(a_bytes);
        } else {
            // Preserve `counts` and `modalities` under allele-budget pressure; fallback reads only
            // the `.wtl` allele directory instead of re-decoding genotypes.
            tile.alleles = None;
        }
        self.bytes = bytes;
        self.tiles.insert((window, stripe), (tile, String::new()));
    }

    /// Notes the name of a tile.
    pub(crate) fn name(
        &mut self,
        window: WindowId,
        stripe: SubjectStripeId,
        tile: &StripeStateRef,
    ) {
        if let Some((_, name)) = self.tiles.get_mut(&(window, stripe)) {
            *name = tile.data_key().into_owned();
        }
    }

    /// Notes whom the tiles of a stripe were counted for.
    pub(crate) fn counted_for(&mut self, vector: &StripeMvccVector) {
        self.vectors.insert(vector.stripe, vector.clone());
    }

    /// Returns the modality bitmask of a handover-counted tile without reading `.wtl` from storage.
    pub(crate) fn modalities_of(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
        stripe: SubjectStripeId,
    ) -> Option<u8> {
        let (counted, name) = self.tiles.get(&(window, stripe))?;
        let tile = ctx.partitions.tile_stripe_ref(window, stripe)?;
        (tile.data_key() == name.as_str() && self.vectors.get(&stripe) == ctx.vectors.get(&stripe))
            .then_some(counted.modalities)
    }

    fn get(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
        stripe: SubjectStripeId,
        order: PrecedenceOrder,
    ) -> Result<Option<StripeCounts>, CoreError> {
        let Some((counted, name)) = self.tiles.get(&(window, stripe)) else {
            return Ok(None);
        };
        let tile = ctx.partitions.tile_stripe_ref(window, stripe);
        let Some(tile) = tile.filter(|tile| tile.data_key() == name.as_str()) else {
            return Ok(None);
        };
        if self.vectors.get(&stripe) != ctx.vectors.get(&stripe)
            || ctx.call_filter.is_some()
            || order != PrecedenceOrder::default_for_class(VariantClass::Snv)
            || counted.inputs != window_digest(ctx, window, order, u8::MAX)?
        {
            return Ok(None);
        }
        if let Some(alleles) = &counted.alleles {
            return counted.read_ordered(alleles.iter()).map(Some);
        }
        let range = window_request(window, order).range;
        let view = ctx.tile_cache.get_or_load_view(tile)?;
        let alleles = view.alleles_in_range(range.start, range.end)?;
        counted
            .read_ordered(in_order(window, &alleles).into_iter())
            .map(Some)
    }
}

impl WarptileEngine {
    /// The counts of a compacted window and stripe, as [`count_stripe`] makes them.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub(crate) fn count_tile(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
        stripe: SubjectStripeId,
        order: PrecedenceOrder,
    ) -> Result<StripeCounts, CoreError> {
        match self.counted_tiles.get(ctx, window, stripe, order)? {
            Some(counts) => Ok(counts),
            None => count_stripe(ctx, window, stripe, order),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use warptile_core::{AllelePayload, ContigId, LocusAnchor};

    fn make_uid(pos: u32) -> AlleleUid {
        AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38-handover-test"),
            &LocusAnchor::Linear {
                contig: ContigId(1),
                pos_0based: pos,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
            },
        )
    }

    #[test]
    fn allele_budget_overflow_drops_alleles_but_preserves_counts_and_modalities() {
        let mut tiles = CountedTiles {
            max_bytes: 1024,
            max_allele_bytes: 88, // Fits at most 2 compact alleles (2 * 44 B).
            ..CountedTiles::default()
        };
        let ordered = vec![(100, make_uid(100)), (200, make_uid(200))];
        let compact = CompactAlleles::from_ordered(&ordered).unwrap();
        assert_eq!(compact.byte_size(), 88);
        assert_eq!(compact.iter().collect::<Vec<_>>(), ordered);

        let w0 = WindowId::from_linear_pos(ContigId(1), 0).0;
        let w1 = WindowId::from_linear_pos(ContigId(1), 65_536).0;
        let s0 = SubjectStripeId(0);
        tiles.set(
            w0,
            s0,
            Some(CountedTile {
                inputs: [0; 32],
                modalities: 1,
                alleles: CompactAlleles::from_ordered(&ordered),
                counts: vec![1, 2, 3, 4],
            }),
        );
        tiles.set(
            w1,
            s0,
            Some(CountedTile {
                inputs: [0; 32],
                modalities: 2,
                alleles: CompactAlleles::from_ordered(&ordered),
                counts: vec![5, 6, 7, 8],
            }),
        );

        // Both tiles keep their counts & modalities; only the overflowing second tile drops alleles.
        assert_eq!(tiles.tiles.len(), 2);
        assert_eq!(tiles.bytes, 8);
        assert_eq!(tiles.allele_bytes, 88);
        assert!(tiles.tiles.get(&(w0, s0)).unwrap().0.alleles.is_some());
        assert!(tiles.tiles.get(&(w1, s0)).unwrap().0.alleles.is_none());
        assert_eq!(tiles.tiles.get(&(w1, s0)).unwrap().0.modalities, 2);

        // Replacing w0 releases its allele bytes cleanly.
        tiles.set(w0, s0, None);
        assert_eq!(tiles.bytes, 4);
        assert_eq!(tiles.allele_bytes, 0);
    }
}
