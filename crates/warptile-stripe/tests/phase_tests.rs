//! Phase blocks inside `.wtl` tiles.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use croaring::Bitmap;
use warptile_codec::{PhasePlane, PhaseRun, PhaseRunKind};
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, ContigId, CoordSystemDigest, LocusAnchor, ModalitySlot,
    SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{
    CallabilityPlane, ComplementBsiBuilder, FLAG_PHASE, ModalitySection, SectionPhase, SitePlane,
    SuperTile, SuperTileBuilder, SuperTileHeader, SuperTileView,
};

const SLOT: ModalitySlot = ModalitySlot::SrsWgs;
const STRIPE: SubjectStripeId = SubjectStripeId(0);

fn uid(pos: u32) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(1),
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"C".to_vec(),
    };
    AlleleUid::compute(CoordSystemDigest([1; 24]), &anchor, &payload)
}

/// Subjects 1 (`0|1`), 2 (`1|0`), 3 (`1|1`), 4 (`1/0`) at one site; 2 alone at a second one.
fn tile(phased: &[u32], first: &[(u32, &[u32])], runs: Vec<PhaseRun>) -> SuperTile {
    let window = WindowId::from_linear_pos(ContigId(1), 10).0;
    let mut builder = SuperTileBuilder::new(SuperTileId::from_window_and_stripe(window, STRIPE));
    let a = builder.add_allele(uid(10), 10).unwrap();
    let b = builder.add_allele(uid(20), 20).unwrap();
    let active = Bitmap::of(&[1, 2, 3, 4, 5]);
    let bsi = ComplementBsiBuilder::new(window, &AssayScope::FullGenome, active).unwrap();
    let callability = CallabilityPlane::from_bsi(window, bsi.build().unwrap());
    let mut section = ModalitySection::new(STRIPE, SLOT, callability);
    let site = |idx, carriers: &[u32], hom: &[u32]| {
        let carriers = Bitmap::of(carriers);
        let phased = Bitmap::of(phased).and(&carriers);
        SitePlane::new(
            idx,
            carriers.clone(),
            Bitmap::of(hom),
            phased,
            carriers,
            vec![],
        )
        .unwrap()
    };
    section.sites = vec![site(a, &[1, 2, 3, 4], &[3]), site(b, &[2], &[])];
    let plane = PhasePlane {
        first: first.iter().map(|(k, s)| (*k, Bitmap::of(s))).collect(),
        star_first: BTreeMap::new(),
        runs,
    };
    let section = section.with_phase(plane);
    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();
    builder.build().unwrap()
}

fn mixed() -> SuperTile {
    let run = PhaseRun {
        kind: PhaseRunKind::Phased,
        start: 0,
        end: 65_536,
        subjects: Bitmap::of(&[2, 5]),
    };
    tile(&[1, 2, 3], &[(0, &[2, 4]), (1, &[2])], vec![run])
}

#[test]
fn phase_round_trips_and_is_only_loaded_on_request() {
    let tile = mixed();
    let bytes = tile.encode_wire().unwrap();
    assert_eq!(SuperTile::decode_wire(&bytes).unwrap(), tile);
    let view = SuperTileView::open(bytes).unwrap();
    assert_ne!(view.header().flags & FLAG_PHASE, 0);
    let plain = view.decode_section(STRIPE, SLOT).unwrap().unwrap();
    assert_eq!(plain.phase, SectionPhase::NotLoaded);
    plain.phase.plane().unwrap_err();
    let full = view
        .decode_section_with_phase(STRIPE, SLOT)
        .unwrap()
        .unwrap();
    let plane = full.phase.plane().unwrap().unwrap();
    assert_eq!(plane.first[&0].to_vec(), [2, 4]);
    assert_eq!(plane.first[&1].to_vec(), [2]);
    assert_eq!(plane.runs[0].subjects.to_vec(), [2, 5]);
}

#[test]
fn a_tile_without_phase_is_written_as_before() {
    let tile = tile(&[], &[], vec![]);
    let bytes = tile.encode_wire().unwrap();
    let view = SuperTileView::open(bytes).unwrap();
    assert_eq!(view.header().flags & FLAG_PHASE, 0);
    let section = view
        .decode_section_with_phase(STRIPE, SLOT)
        .unwrap()
        .unwrap();
    assert_eq!(section.phase, SectionPhase::Unknown);
}

#[test]
fn phase_needs_its_header_flag() {
    let mut bytes = mixed().encode_wire().unwrap();
    let mut header = SuperTileHeader::decode(&bytes).unwrap();
    header.flags &= !FLAG_PHASE;
    bytes.splice(..64, header.encode());
    let view = SuperTileView::open(bytes).unwrap();
    view.decode_section(STRIPE, SLOT).unwrap_err();
}

#[test]
fn scrubbing_removes_subjects_and_renumbers_alleles() {
    let run = PhaseRun {
        kind: PhaseRunKind::Phased,
        start: 0,
        end: 65_536,
        subjects: Bitmap::of(&[1, 3, 5]),
    };
    // Subjects 1, 3 and 4 carry the first allele, subject 2 both.
    let mut scrubbed = tile(&[1, 2, 3], &[(0, &[4]), (1, &[2])], vec![run]);
    let stored = scrubbed.encode_wire().unwrap();
    scrubbed.scrub_subjects(&Bitmap::of(&[1, 3, 4, 5])).unwrap();
    let bytes = scrubbed.encode_wire().unwrap();
    // The same without decoding the phase.
    let mut undecoded = SuperTile::decode_for_rewrite(&stored).unwrap();
    assert_eq!(undecoded.encode_wire().unwrap(), stored);
    undecoded
        .scrub_subjects(&Bitmap::of(&[1, 3, 4, 5]))
        .unwrap();
    assert_eq!(undecoded.encode_wire().unwrap(), bytes);
    let back = SuperTile::decode_wire(&bytes).unwrap();
    let section = back.sections().next().unwrap();
    let plane = section.phase.plane().unwrap().unwrap();
    assert_eq!(plane.runs, []);
    assert_eq!(plane.first.keys().collect::<Vec<_>>(), [&1]);

    // Now the first allele loses all carriers, so the second one becomes number 0.
    let mut only_second = tile(&[2], &[(1, &[2])], vec![]);
    let mut section = only_second.sections().next().unwrap().clone();
    section.sites.remove(0);
    let window = WindowId::from_linear_pos(ContigId(1), 10).0;
    let mut builder = SuperTileBuilder::new(SuperTileId::from_window_and_stripe(window, STRIPE));
    builder.add_allele(uid(10), 10).unwrap();
    builder.add_allele(uid(20), 20).unwrap();
    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();
    only_second = builder.build().unwrap();
    only_second.scrub_subjects(&Bitmap::of(&[1])).unwrap();
    let back = SuperTile::decode_wire(&only_second.encode_wire().unwrap()).unwrap();
    let section = back.sections().next().unwrap();
    let plane = section.phase.plane().unwrap().unwrap();
    assert_eq!(plane.first[&0].to_vec(), [2]);
}
