//! Counts of a new tile, made while its writer has it in hand, for the window summary.
//!
//! An import would otherwise decode every tile again right after it was written. The counts only
//! apply as long as everything they depend on is as it was; [`WarptileEngine`] counts all other tiles
//! from what is stored.

use std::collections::BTreeMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, CallabilityBand, ContigPloidyKind, CoreError, PrecedenceOrder, SubjectStripeId,
    VariantClass, WindowId,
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

/// Bytes of counts that wait for the summaries at most. The tiles of a larger import are read again.
const MAX_BYTES: usize = 64 << 20;

/// Counts of one tile.
#[derive(Debug)]
pub(crate) struct CountedTile {
    /// Digest of what the counts depend on apart from the tile and the subjects.
    inputs: [u8; 32],
    counts: Vec<u8>,
}

/// Counted tiles with their [name](StripeStateRef::data_key) as soon as they have one.
#[derive(Debug, Default)]
pub(crate) struct CountedTiles {
    tiles: BTreeMap<(WindowId, SubjectStripeId), (CountedTile, String)>,
    bytes: usize,
    /// The subjects that were counted.
    vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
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
        let kind = ctx.manifest.contig_kind(window.contig);
        if matches!(kind, ContigPloidyKind::ChrX | ContigPloidyKind::ChrY)
            || ctx.policy.min_ref_band == CallabilityBand::Band0Uncallable
            || ctx.partitions.tile_stripe_ref(window, stripe).is_some()
            || ctx.wal.has_entries(window, stripe)
        {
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
        let mut w = WireWriter::new();
        w.write_u8(modalities);
        counts.track.write(&mut w)?;
        let mut carried = counts.alleles.iter().peekable();
        for (pos, uid) in in_order(window, &alleles) {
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
            counts: w.into_bytes(),
        }))
    }

    /// `alleles` are those that the tile has in the range of `window`.
    fn read(
        &self,
        window: WindowId,
        alleles: &[(u32, TileAllele)],
    ) -> Result<StripeCounts, CoreError> {
        let mut r = WireCursor::new(&self.counts);
        let modalities = r.read_u8()?;
        let track = CallableTrack::read(&mut r)?;
        let (mut listed, mut own) = (Vec::new(), Vec::new());
        for (pos, uid) in in_order(window, alleles) {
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
    /// Notes the counts of the present tile of a window, or that there are none.
    pub(crate) fn set(
        &mut self,
        window: WindowId,
        stripe: SubjectStripeId,
        tile: Option<CountedTile>,
    ) {
        if let Some((old, _)) = self.tiles.remove(&(window, stripe)) {
            self.bytes = self.bytes.saturating_sub(old.counts.len());
        }
        let Some(tile) = tile else { return };
        let bytes = self.bytes.saturating_add(tile.counts.len());
        if bytes <= MAX_BYTES {
            self.bytes = bytes;
            self.tiles.insert((window, stripe), (tile, String::new()));
        }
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
        let range = window_request(window, order).range;
        let view = ctx.tile_cache.get_or_load_view(tile)?;
        let alleles = view.alleles_in_range(range.start, range.end)?;
        counted.read(window, &alleles).map(Some)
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
