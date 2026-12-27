//! What a storage profile keeps of the facts of a callset.

use std::collections::BTreeSet;

use bytes::Bytes;
use rayon::prelude::*;
use warptile_core::{CoreError, StorageProfile};
use warptile_stripe::{SuperTileView, TileView};

use crate::facts::{Fact, WindowFact};
use crate::tile_codec::{
    TileBuildOptions, build_wtl_supertile_with_options, extract_facts_from_tile_view,
};

/// What the tiles of a store with `profile` keep of `facts`, so that a callset loses what the profile
/// does not store no later than when it is set aside.
///
/// # Errors
/// Returns tile encoding and decoding errors.
pub fn facts_kept_by(
    profile: StorageProfile,
    facts: BTreeSet<WindowFact>,
) -> Result<BTreeSet<WindowFact>, CoreError> {
    if !profile.is_gt_only() {
        return Ok(facts);
    }
    let sorted: Vec<WindowFact> = facts.into_iter().collect();
    let windows: Vec<&[WindowFact]> = sorted.chunk_by(|a, b| a.0 == b.0).collect();
    let options = TileBuildOptions {
        compute_planes: false,
        skip_aux: true,
    };
    let kept: Vec<Vec<WindowFact>> = windows
        .par_iter()
        .map(|group| {
            let Some((window, first)) = group.first() else {
                return Ok(Vec::new());
            };
            let stripe = first.subject().stripe_id()?;
            let live: Vec<Fact> = group.iter().map(|(_, fact)| *fact).collect();
            let tile = build_wtl_supertile_with_options(*window, stripe, 0, &live, options)?;
            let view = TileView::from(SuperTileView::open(Bytes::from(tile.wtl_bytes))?);
            let facts = extract_facts_from_tile_view(stripe, &view, tile.aux_data.as_ref())?;
            Ok(facts.into_keys().map(|fact| (*window, fact)).collect())
        })
        .collect::<Result<_, CoreError>>()?;
    Ok(kept.into_iter().flatten().collect())
}
