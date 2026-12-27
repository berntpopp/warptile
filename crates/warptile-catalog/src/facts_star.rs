//! Distinguishes `*` genotypes written in a VCF from `*` inferred from an upstream deletion.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CallabilityBand, ContigId, CoordSystemDigest, CoreError, GlobalSubjectId,
    LocalSubjectId, LocusAnchor, ModalitySlot,
};

use warptile_stripe::section::PloidyExceptionEntry;

use crate::facts::{Fact, copies_to_exception};

/// Window-clipped spanning deletion (`*`) interval.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct StarFact {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Inclusive start.
    pub start_0based: u32,
    /// Exclusive end.
    pub end_0based_excl: u32,
    /// `*/*` (hom) vs. `*/x` (het).
    pub is_hom: bool,
    /// Originating deletion allele.
    pub origin_allele: AlleleUid,
    /// The single `*` of an explicit genotype is written first: `*/1`.
    pub written_first: bool,
    /// Alleles called in the genotype of the deletion behind an inferred `*`, if that is not what
    /// the contig implies. `None` leaves the ploidy to the karyotype, as in stores that did not
    /// record it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub called_ploidy: Option<u8>,
}

/// Coordinate-system marker of [`StarFact`]s that come from an explicit `*` genotype.
///
/// It is not a valid digest of any assembly, so inferred stars (whose origin is the upstream
/// deletion allele) can never carry it.
const EXPLICIT_STAR_COORD: CoordSystemDigest = CoordSystemDigest(*b"warptile:explicit-star:1");

/// Synthetic origin of an explicit `*` genotype called at `(contig, pos)`.
///
/// It depends on the position only, so the same call always yields the same fact, before and
/// after compaction.
#[must_use]
pub fn explicit_star_origin(contig: ContigId, pos_0based: u32) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: 1,
    };
    AlleleUid {
        coord_system: EXPLICIT_STAR_COORD,
        anchor_sort_key: anchor.sort_key(),
        vrs_digest: [0; 24],
    }
}

/// Returns `true` for a `*` genotype written in the VCF, `false` for a `*` inferred from an
/// upstream deletion.
#[must_use]
pub fn is_explicit_star(star: &StarFact) -> bool {
    star.origin_allele.coord_system == EXPLICIT_STAR_COORD
}

/// One inferred `*` of a stripe-local subject with window offsets, as
/// `(local, start, end, called_ploidy)`.
pub(crate) type StarSpan = (LocalSubjectId, u32, u32, Option<u8>);

/// Ploidy entries of the inferred stars `spans` of one section, in absolute coordinates.
///
/// Where deletions of one subject overlap, the highest ploidy counts. One without a recorded ploidy
/// has the usual one of the contig, which is at least one copy and at most two: it leaves no entry
/// unless a deletion called on two copies covers the same position.
pub(crate) fn star_ploidy_entries(
    mut spans: Vec<StarSpan>,
    win_start: u32,
) -> Result<Vec<PloidyExceptionEntry>, CoreError> {
    let mut out: Vec<PloidyExceptionEntry> = Vec::new();
    spans.sort_unstable();
    for own in spans.chunk_by(|a, b| a.0 == b.0) {
        let Some(&(local, ..)) = own.first() else {
            continue;
        };
        if own.iter().all(|s| s.3.is_none()) {
            continue;
        }
        // Slot 0 counts spans without a ploidy, the others those with 0, 1 and 2 copies.
        let slot = |ploidy: Option<u8>| ploidy.map_or(0, |c| usize::from(c.min(2)) + 1);
        let mut edges: Vec<(u32, bool, usize)> = Vec::with_capacity(own.len().saturating_mul(2));
        for &(_, start, end, ploidy) in own {
            edges.push((start, true, slot(ploidy)));
            edges.push((end, false, slot(ploidy)));
        }
        edges.sort_unstable();
        let mut open = [0_u32; 4];
        let mut from = 0_u32;
        for (at, begins, slot) in edges {
            let copies = match open {
                [_, _, _, two] if two > 0 => Some(2),
                [0, _, one, _] if one > 0 => Some(1),
                [0, zero, ..] if zero > 0 => Some(0),
                _ => None,
            };
            if let Some(copies) = copies.filter(|_| from < at) {
                let entry = PloidyExceptionEntry {
                    local,
                    start_0based: win_start.saturating_add(from),
                    end_0based_excl: win_start.saturating_add(at),
                    exception: copies_to_exception(copies)?,
                };
                match out.last_mut().filter(|last| {
                    last.local == local
                        && last.end_0based_excl == entry.start_0based
                        && last.exception == entry.exception
                }) {
                    Some(last) => last.end_0based_excl = entry.end_0based_excl,
                    None => out.push(entry),
                }
            }
            from = at;
            if let Some(count) = open.get_mut(slot) {
                *count = if begins {
                    count.saturating_add(1)
                } else {
                    count.saturating_sub(1)
                };
            }
        }
    }
    Ok(out)
}

/// Splits `star`, which a tile stores without its ploidy, at the borders of the subject's `entries`
/// and gives the pieces the ploidy these say.
pub(crate) fn with_star_ploidy(star: StarFact, entries: &[PloidyExceptionEntry]) -> Vec<StarFact> {
    let mut pieces = Vec::new();
    let mut from = star.start_0based;
    for e in entries {
        let start = e.start_0based.max(from);
        let end = e.end_0based_excl.min(star.end_0based_excl);
        if start >= end {
            continue;
        }
        pieces.push(StarFact {
            start_0based: from,
            end_0based_excl: start,
            ..star
        });
        pieces.push(StarFact {
            start_0based: start,
            end_0based_excl: end,
            called_ploidy: Some(e.exception.copy_count()),
            ..star
        });
        from = end;
    }
    pieces.push(StarFact {
        start_0based: from,
        ..star
    });
    pieces.retain(|p| p.start_0based < p.end_0based_excl);
    pieces
}

/// Splits `star` around the `[start, end)` intervals of `no_calls`.
///
/// An explicit no-call says that the genotype is unknown, so it contributes neither `*` nor
/// anything else to `AN`.
pub(crate) fn cut_star(star: StarFact, no_calls: &[(u32, u32)]) -> Vec<StarFact> {
    if is_explicit_star(&star) {
        return vec![star];
    }
    let overlaps = |hole: &&(u32, u32)| hole.0 < star.end_0based_excl && star.start_0based < hole.1;
    let mut holes: Vec<(u32, u32)> = no_calls.iter().filter(overlaps).copied().collect();
    holes.sort_unstable();
    let mut pieces = Vec::with_capacity(holes.len().saturating_add(1));
    let mut from = star.start_0based;
    for (start, end) in holes {
        pieces.push(StarFact {
            start_0based: from,
            end_0based_excl: start,
            ..star
        });
        from = from.max(end);
    }
    pieces.push(StarFact {
        start_0based: from,
        ..star
    });
    pieces.retain(|piece| piece.start_0based < piece.end_0based_excl);
    pieces
}

/// Sorts `intervals` and joins those that overlap or touch.
fn join_intervals(intervals: &mut Vec<(u32, u32)>) {
    intervals.sort_unstable();
    intervals.dedup_by(|next, last| {
        let joins = next.0 <= last.1;
        if joins {
            last.1 = last.1.max(next.1);
        }
        joins
    });
}

/// Cuts the inferred stars in the facts of one window at the no-call blocks (`Band0`) of the same
/// subject and modality.
///
/// Streaming ingest needs this for a deletion that reaches into a window read later.
pub fn cut_stars_at_no_calls(facts: &mut Vec<Fact>) {
    let mut no_calls: BTreeMap<_, Vec<(u32, u32)>> = BTreeMap::new();
    for fact in facts.iter() {
        if let Fact::Band(b) = fact
            && b.band == CallabilityBand::Band0Uncallable
        {
            no_calls
                .entry((b.subject, b.modality))
                .or_default()
                .push((b.start_0based, b.end_0based_excl));
        }
    }
    if no_calls.is_empty() {
        return;
    }
    no_calls.values_mut().for_each(join_intervals);
    let mut cut = Vec::new();
    facts.retain(|fact| {
        let Fact::Star(star) = fact else {
            return true;
        };
        let Some(holes) = no_calls.get(&(star.subject, star.modality)) else {
            return true;
        };
        let first = holes.partition_point(|hole| hole.1 <= star.start_0based);
        let holes = holes.get(first..).unwrap_or(&[]);
        let near = holes.partition_point(|hole| hole.0 < star.end_0based_excl);
        let holes = holes.get(..near).unwrap_or(holes);
        cut.extend(cut_star(*star, holes).into_iter().map(Fact::Star));
        false
    });
    facts.append(&mut cut);
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use bytes::Bytes;
    use warptile_core::{SubjectStripeId, WindowId};
    use warptile_stripe::{FLAG_STAR_PLOIDY, SuperTileView};

    use super::*;
    use crate::tile_codec::{TileAuxData, build_wtl_supertile, extract_facts_from_tile_view};

    #[test]
    fn only_the_marker_origin_is_explicit() {
        let mut star = StarFact {
            subject: GlobalSubjectId(3),
            modality: ModalitySlot::SrsWgs,
            start_0based: 7,
            end_0based_excl: 8,
            is_hom: false,
            origin_allele: explicit_star_origin(ContigId(22), 7),
            written_first: false,
            called_ploidy: None,
        };
        assert!(is_explicit_star(&star));
        star.origin_allele.coord_system = CoordSystemDigest([0; 24]);
        assert!(!is_explicit_star(&star));
    }

    #[test]
    fn overlapping_deletions_count_with_the_highest_ploidy() {
        let spans = [
            (1, 10, 20, Some(1)),
            (1, 15, 30, Some(2)),
            (1, 30, 40, Some(2)),
            // Without a ploidy the karyotype decides, also where the haploid one overlaps.
            (2, 10, 40, Some(1)),
            (2, 20, 30, None),
            (3, 0, 9, None),
            (4, 5, 6, Some(0)),
            // Two copies are never fewer than the usual number, which is one on chrM.
            (5, 10, 40, None),
            (5, 20, 30, Some(2)),
        ];
        let spans = spans.map(|(id, start, end, copies)| (LocalSubjectId(id), start, end, copies));
        let entries = star_ploidy_entries(spans.to_vec(), 1000).unwrap();
        let got: Vec<_> = entries
            .iter()
            .map(|e| {
                (
                    e.local.0,
                    e.start_0based,
                    e.end_0based_excl,
                    e.exception.copy_count(),
                )
            })
            .collect();
        let want = [
            (1, 1010, 1015, 1),
            (1, 1015, 1040, 2),
            (2, 1010, 1020, 1),
            (2, 1030, 1040, 1),
            (4, 1005, 1006, 0),
            (5, 1020, 1030, 2),
        ];
        assert_eq!(got, want);

        let star = StarFact {
            subject: GlobalSubjectId(1),
            modality: ModalitySlot::SrsWgs,
            start_0based: 1005,
            end_0based_excl: 1050,
            is_hom: true,
            origin_allele: explicit_star_origin(ContigId(1), 0),
            written_first: false,
            called_ploidy: None,
        };
        let pieces: Vec<_> = with_star_ploidy(star, entries.get(..2).unwrap())
            .iter()
            .map(|s| (s.start_0based, s.end_0based_excl, s.called_ploidy))
            .collect();
        let want = [
            (1005, 1010, None),
            (1010, 1015, Some(1)),
            (1015, 1040, Some(2)),
            (1040, 1050, None),
        ];
        assert_eq!(pieces, want);
        assert_eq!(with_star_ploidy(star, &[]), [star]);
    }

    #[test]
    fn tiles_keep_the_called_ploidy_with_and_without_the_sidecar() {
        let window = WindowId::from_linear_pos(ContigId(1), 70_000).0;
        let stripe = SubjectStripeId(0);
        let star = |id, start, end, called_ploidy| {
            Fact::Star(StarFact {
                subject: GlobalSubjectId(id),
                modality: ModalitySlot::SrsWgs,
                start_0based: start,
                end_0based_excl: end,
                is_hom: id == 2,
                origin_allele: AlleleUid {
                    coord_system: CoordSystemDigest([0; 24]),
                    anchor_sort_key: [0; 16],
                    vrs_digest: [0; 24],
                },
                written_first: false,
                called_ploidy,
            })
        };
        let facts = [
            star(1, 70_001, 70_005, Some(1)),
            star(1, 70_005, 70_009, None),
            star(2, 70_001, 70_009, Some(2)),
            star(3, 65_536, 131_072, None),
        ];
        let built = build_wtl_supertile(window, stripe, 1, &facts).unwrap();
        let view = SuperTileView::open(Bytes::from(built.wtl_bytes)).unwrap();
        assert_ne!(view.header().flags & FLAG_STAR_PLOIDY, 0);
        for aux in [None, built.aux_data.as_ref()] {
            let got = extract_facts_from_tile_view(stripe, &view.clone().into(), aux).unwrap();
            assert_eq!(
                got.into_keys().collect::<Vec<_>>(),
                facts,
                "{}",
                aux.is_some()
            );
        }
        let col = TileAuxData::decode_from_detached_column(&built.aux_col_bytes.unwrap()).unwrap();
        assert_eq!(Some(col), built.aux_data);

        // Nothing changes for a tile that has none.
        let built = build_wtl_supertile(window, stripe, 1, &facts[3..]).unwrap();
        let view = SuperTileView::open(Bytes::from(built.wtl_bytes)).unwrap();
        assert_eq!(view.header().flags & FLAG_STAR_PLOIDY, 0);
    }

    #[test]
    fn stars_are_cut_at_no_calls_only() {
        let star = StarFact {
            subject: GlobalSubjectId(3),
            modality: ModalitySlot::SrsWgs,
            start_0based: 10,
            end_0based_excl: 20,
            is_hom: false,
            origin_allele: AlleleUid {
                coord_system: CoordSystemDigest([0; 24]),
                anchor_sort_key: [0; 16],
                vrs_digest: [0; 24],
            },
            written_first: false,
            called_ploidy: None,
        };
        let spans = |holes: &[(u32, u32)]| -> Vec<(u32, u32)> {
            let pieces = cut_star(star, holes);
            pieces
                .iter()
                .map(|p| (p.start_0based, p.end_0based_excl))
                .collect()
        };
        assert_eq!(spans(&[]), [(10, 20)]);
        assert_eq!(spans(&[(0, 10), (20, 30)]), [(10, 20)]);
        assert_eq!(spans(&[(12, 13), (12, 13), (15, 25)]), [(10, 12), (13, 15)]);
        assert_eq!(spans(&[(5, 11), (19, 20)]), [(11, 19)]);
        assert_eq!(spans(&[(0, 30)]), []);
    }

    #[test]
    fn only_the_no_calls_of_the_subject_cut_its_stars() {
        use crate::facts::BandFact;
        let star = |subject: u64, start_0based, end_0based_excl| StarFact {
            subject: GlobalSubjectId(subject),
            modality: ModalitySlot::SrsWgs,
            start_0based,
            end_0based_excl,
            is_hom: false,
            origin_allele: AlleleUid {
                coord_system: CoordSystemDigest([0; 24]),
                anchor_sort_key: [0; 16],
                vrs_digest: [0; 24],
            },
            written_first: false,
            called_ploidy: None,
        };
        let no_call = |subject: u64, start_0based, end_0based_excl| {
            Fact::Band(BandFact {
                subject: GlobalSubjectId(subject),
                modality: ModalitySlot::SrsWgs,
                start_0based,
                end_0based_excl,
                band: CallabilityBand::Band0Uncallable,
            })
        };
        // Out of order, overlapping, touching, and nested.
        let holes = [(40, 45), (2, 20), (12, 13), (44, 50), (28, 29), (29, 30)];
        for (start, end) in (0..60).flat_map(|s| (s + 1..61).map(move |e| (s, e))) {
            let mut facts = vec![
                Fact::Star(star(1, start, end)),
                Fact::Star(star(2, start, end)),
            ];
            facts.extend(holes.map(|(s, e)| no_call(1, s, e)));
            cut_stars_at_no_calls(&mut facts);
            let covered = |subject: u64| -> Vec<u32> {
                let own = facts.iter().filter_map(|f| match f {
                    Fact::Star(s) if s.subject.0 == subject => {
                        Some(s.start_0based..s.end_0based_excl)
                    }
                    _ => None,
                });
                own.flatten().collect()
            };
            let called = |p: &u32| !holes.iter().any(|h| (h.0..h.1).contains(p));
            assert_eq!(covered(1), (start..end).filter(called).collect::<Vec<_>>());
            assert_eq!(covered(2), (start..end).collect::<Vec<_>>());
        }
    }
}
