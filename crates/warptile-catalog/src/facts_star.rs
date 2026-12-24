//! Distinguishes `*` genotypes written in a VCF from `*` inferred from an upstream deletion.

use std::collections::BTreeMap;

use warptile_core::{AlleleUid, CallabilityBand, ContigId, CoordSystemDigest, LocusAnchor};

use crate::facts::{Fact, StarFact};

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

/// Splits `star` around the `[start, end)` intervals of `no_calls`.
///
/// An explicit no-call says that the genotype is unknown, so it contributes neither `*` nor
/// anything else to `AN`.
pub(crate) fn cut_star(star: StarFact, no_calls: &[(u32, u32)]) -> Vec<StarFact> {
    let mut pieces = vec![star];
    if is_explicit_star(&star) {
        return pieces;
    }
    for &(start, end) in no_calls {
        pieces = pieces
            .into_iter()
            .flat_map(|piece| {
                let left = StarFact {
                    end_0based_excl: piece.end_0based_excl.min(start),
                    ..piece
                };
                let right = StarFact {
                    start_0based: piece.start_0based.max(end),
                    ..piece
                };
                let overlaps = start < piece.end_0based_excl && piece.start_0based < end;
                let parts = if overlaps {
                    [Some(left), Some(right)]
                } else {
                    [Some(piece), None]
                };
                parts.into_iter().flatten()
            })
            .filter(|piece| piece.start_0based < piece.end_0based_excl)
            .collect();
    }
    pieces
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
    let mut cut = Vec::new();
    facts.retain(|fact| {
        let Fact::Star(star) = fact else {
            return true;
        };
        let Some(holes) = no_calls.get(&(star.subject, star.modality)) else {
            return true;
        };
        cut.extend(cut_star(*star, holes).into_iter().map(Fact::Star));
        false
    });
    facts.append(&mut cut);
}

#[cfg(test)]
mod tests {
    use warptile_core::{GlobalSubjectId, ModalitySlot};

    use super::*;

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
        };
        assert!(is_explicit_star(&star));
        star.origin_allele.coord_system = CoordSystemDigest([0; 24]);
        assert!(!is_explicit_star(&star));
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
}
