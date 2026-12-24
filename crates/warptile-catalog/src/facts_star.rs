//! Distinguishes `*` genotypes written in a VCF from `*` inferred from an upstream deletion.

use warptile_core::{AlleleUid, ContigId, CoordSystemDigest, LocusAnchor};

use crate::facts::StarFact;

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
        };
        assert!(is_explicit_star(&star));
        star.origin_allele.coord_system = CoordSystemDigest([0; 24]);
        assert!(!is_explicit_star(&star));
    }
}
