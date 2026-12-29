//! Facts of one modality on their way into the section of a tile.

use std::collections::BTreeMap;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{PhasePlane, PhaseRun, PhaseRunKind, bitmap_from_u16s};
use warptile_core::{AssayScope, CoreError, LocalSubjectId, WindowId};
use warptile_stripe::{
    CallabilityPlane, ComplementBsiBuilder, HeteroplasmyEntry, PloidyExceptionEntry,
    SpanningDeletionBuilder, SpanningDeletionPlane, WitnessEntry,
};

use crate::carriers::LocalSet;
use crate::columns::CallColumn;
use crate::facts::{BandFact, CallFact};
use crate::facts_runs::combine_bands;
use crate::facts_star::StarSpan;

/// Window offsets of an inferred `*`, whether it is `*/*`, and who has it.
pub(crate) type SharedStar<'a> = (u32, u32, bool, &'a Bitmap);

#[derive(Default)]
pub(crate) struct ModalityBucket<'a> {
    pub(crate) active: LocalSet,
    /// Calls without quality, by allele index. An allele is either here or in `calls`.
    pub(crate) columns: Vec<(u32, &'a CallColumn)>,
    pub(crate) calls: BTreeMap<u32, Vec<&'a CallFact>>,
    pub(crate) bands: Vec<BandFact>,
    /// Bands that count at `covered` positions only.
    pub(crate) runs: Vec<BandFact>,
    /// Such bands that many subjects share.
    pub(crate) shared_runs: Vec<(BandFact, &'a Bitmap)>,
    pub(crate) covered: Bitmap,
    /// Inferred `*` pieces.
    pub(crate) stars: Vec<(StarSpan, bool)>,
    /// Inferred `*` that many subjects share.
    pub(crate) shared_stars: Vec<SharedStar<'a>>,
    /// Explicit `*` genotypes per position: `(*/x, */*)` subjects.
    pub(crate) explicit_stars: BTreeMap<u32, (Bitmap, Bitmap)>,
    pub(crate) witnesses: Vec<(u32, WitnessEntry)>,
    pub(crate) ploidy: Vec<PloidyExceptionEntry>,
    pub(crate) het: Vec<HeteroplasmyEntry>,
    pub(crate) phase: PhaseBuilder,
    /// Subjects called on no / one copy on the record of an allele, by allele index.
    pub(crate) own: BTreeMap<u32, [Vec<u16>; 2]>,
}

/// Phase of one section under construction.
#[derive(Default)]
pub(crate) struct PhaseBuilder {
    pub(crate) first: BTreeMap<u32, Bitmap>,
    pub(crate) star_first: BTreeMap<u32, Vec<u16>>,
    /// Subjects one by one, and those who came as a set.
    pub(crate) runs: BTreeMap<(PhaseRunKind, u32, u32), (Vec<u16>, Bitmap)>,
}

impl PhaseBuilder {
    pub(crate) fn build(self) -> PhasePlane {
        let star_first = self.star_first.into_iter();
        let mut first = self.first;
        first.retain(|_, ids| !ids.is_empty());
        let run = |((kind, start, end), (ids, mut subjects)): (_, (Vec<u16>, Bitmap))| {
            subjects.or_inplace(&bitmap_from_u16s(&ids));
            PhaseRun {
                kind,
                start,
                end,
                subjects,
            }
        };
        PhasePlane {
            first,
            star_first: star_first
                .map(|(key, ids)| (key, bitmap_from_u16s(&ids)))
                .collect(),
            runs: self.runs.into_iter().map(run).collect(),
        }
    }
}

/// Callability of the `active` subjects by exact bands, and by runs of one or many subjects that
/// count at `covered` positions only.
pub(crate) fn callability_plane(
    window: WindowId,
    active: Bitmap,
    bands: Vec<BandFact>,
    (runs, shared, covered): (&[BandFact], &[(BandFact, &Bitmap)], &Bitmap),
) -> Result<CallabilityPlane, CoreError> {
    let (win_start, win_end) = (window.start_pos_0based(), window.end_pos_0based());
    let mut builder = ComplementBsiBuilder::new(window, &AssayScope::FullGenome, active)?;
    let shared_runs: Vec<BandFact> = shared.iter().map(|(run, _)| *run).collect();
    let combined = combine_bands(bands, (runs, &shared_runs), covered);
    if let Some(coverage) = combined.coverage {
        let offset = i64::try_from(win_start).unwrap_or(0);
        builder = builder.with_coverage(coverage.add_offset(-offset));
    }
    let inside = |b: &BandFact| {
        let start = u64::from(b.start_0based).max(win_start);
        let end = u64::from(b.end_0based_excl).min(win_end);
        let offset = |pos: u64| u32::try_from(pos - win_start).unwrap_or(0);
        (start < end).then(|| (offset(start), offset(end), b.band))
    };
    for b in combined.bands {
        if let Some((start, end, band)) = inside(&b) {
            builder.add_offsets(b.subject.local_id(), start, end, band)?;
        }
    }
    for (pieces, (_, subjects)) in combined.shared.iter().zip(shared) {
        let pieces: Vec<_> = pieces.iter().filter_map(inside).collect();
        builder.add_offsets_of_all((*subjects).clone(), &pieces)?;
    }
    Ok(CallabilityPlane::from_bsi(window, builder.build()?))
}

pub(crate) fn deletion_plane(
    window: WindowId,
    stars: &[(StarSpan, bool)],
    shared: &[SharedStar<'_>],
) -> Result<SpanningDeletionPlane, CoreError> {
    let mut builder = SpanningDeletionBuilder::new(window);
    let mut own = LocalSet::default();
    for ((local, ..), _) in stars {
        own.add(local.0);
    }
    let own = own.to_bitmap();
    for &(start, end, is_hom, subjects) in shared {
        // All spans of one subject have to come the same way.
        for local in subjects.and(&own).iter() {
            let local = LocalSubjectId(u16::try_from(local).unwrap_or(u16::MAX));
            builder.add_offsets(local, start, end, is_hom)?;
        }
        builder.add_offsets_of_all(subjects.andnot(&own), (start, end), is_hom)?;
    }
    for ((local, start, end, _), is_hom) in stars {
        builder.add_offsets(*local, *start, *end, *is_hom)?;
    }
    builder.build()
}

#[cfg(test)]
#[path = "tile_bucket_tests.rs"]
mod tests;
