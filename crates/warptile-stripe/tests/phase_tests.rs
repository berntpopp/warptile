//! Phase blocks inside `.wtl` tiles.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{PhasePlane, PhaseRun, PhaseRunKind};
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest,
    LocalSubjectId, LocusAnchor, ModalitySlot, SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{
    CallabilityPlane, ComplementBsiBuilder, FLAG_HAPLOTYPES, FLAG_PHASE, ModalitySection,
    SectionPhase, SitePlane, SuperTile, SuperTileBuilder, SuperTileHeader, SuperTileView,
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

/// A tile with sites and callability all over the window.
fn random_tile(rng: &mut fastrand::Rng) -> (SuperTile, Vec<u32>) {
    let window = WindowId::from_linear_pos(ContigId(1), 10).0;
    let mut builder = SuperTileBuilder::new(SuperTileId::from_window_and_stripe(window, STRIPE));
    let persons = rng.u32(5..900);
    let active = Bitmap::from_range(0..persons);
    let scope = AssayScope::FullGenome;
    let mut bsi = ComplementBsiBuilder::new(window, &scope, active).unwrap();
    for person in 0..persons {
        let mut pos = 0;
        while pos < 65_000 {
            let end = (pos + rng.u32(1..30_000)).min(65_536);
            let band = CallabilityBand::from_bits(rng.u8(0..4));
            let local = LocalSubjectId(u16::try_from(person).unwrap());
            bsi.add_offsets(local, pos, end, band).unwrap();
            pos = end + rng.u32(0..2) * rng.u32(0..9_000);
        }
    }
    let callability = CallabilityPlane::from_bsi(window, bsi.build().unwrap());
    let mut section = ModalitySection::new(STRIPE, SLOT, callability);
    let mut positions = Vec::new();
    let mut first = BTreeMap::new();
    let (is_phased, has_order, has_gq) = (rng.bool(), rng.bool(), rng.u8(0..3));
    for _ in 0..rng.usize(1..400) {
        positions.push(rng.u32(0..65_536));
    }
    positions.sort_unstable();
    positions.dedup();
    for pos in &positions {
        let idx = builder.add_allele(uid(*pos), *pos).unwrap();
        let share = [0.002, 0.05, 0.8][rng.usize(0..3)];
        let mut some = |share: f64| {
            let picked = (0..persons).filter(|_| rng.f64() < share);
            Bitmap::from_iter(picked)
        };
        let carriers = some(share);
        let hom = some(0.2).and(&carriers);
        let phased = some(if is_phased { 0.9 } else { 0.0 }).and(&carriers);
        let order = some(if has_order { 0.5 } else { 0.0 });
        let order = order.and(&carriers).andnot(&hom);
        if !order.is_empty() {
            first.insert(idx, order);
        }
        let count = usize::try_from(carriers.cardinality()).unwrap();
        let with_gq = count < 512 && (has_gq == 1 || has_gq == 2 && rng.bool());
        let gq = vec![rng.u8(0..16); if with_gq { count } else { 0 }];
        let pass = carriers.clone();
        section
            .sites
            .push(SitePlane::new(idx, carriers, hom, phased, pass, gq).unwrap());
    }
    let run = PhaseRun {
        kind: PhaseRunKind::Phased,
        start: 7,
        end: 9_000,
        subjects: Bitmap::of(&[2, 4]),
    };
    let section = section.with_phase(PhasePlane {
        first,
        star_first: BTreeMap::new(),
        runs: vec![run],
    });
    builder.add_section(section, &scope).unwrap();
    (builder.build().unwrap(), positions)
}

#[test]
fn a_section_decoded_at_some_positions_equals_the_whole_there() {
    let mut rng = fastrand::Rng::with_seed(8);
    for _ in 0..25 {
        let (tile, positions) = random_tile(&mut rng);
        let view = SuperTileView::open(tile.encode_wire().unwrap()).unwrap();
        let all = view.decode_section_with_phase(STRIPE, SLOT);
        let all = all.unwrap().unwrap();
        let share = [0.01, 0.1, 1.0][rng.usize(0..3)];
        let mut wanted: Vec<u32> = positions;
        wanted.push(65_535);
        wanted.dedup();
        wanted.retain(|_| rng.f64() < share);
        let part = view.decode_section_at(STRIPE, SLOT, &wanted, true);
        let part = part.unwrap().unwrap();
        let (part_plane, all_plane) = (part.phase.plane().unwrap(), all.phase.plane().unwrap());
        assert_eq!(part_plane.map(|p| &p.runs), all_plane.map(|p| &p.runs));
        for pos in wanted {
            for bits in 0..4 {
                let band = CallabilityBand::from_bits(bits);
                let at = |s: &ModalitySection| s.callability.callable_bitmap_at(pos, band);
                assert_eq!(at(&part).unwrap(), at(&all).unwrap());
            }
            for (idx, _) in view.alleles_at_pos(pos).unwrap() {
                assert_eq!(part.site(idx), all.site(idx));
                let first = |p: Option<&PhasePlane>| p.and_then(|p| p.first.get(&idx).cloned());
                assert_eq!(first(part_plane), first(all_plane));
            }
        }
        let outside = view.decode_section_at(STRIPE, SLOT, &[65_536], true);
        outside.unwrap_err();
    }
}

/// Tile of `people` with a site every seven positions, of which every fifth is rare. One in `unphased_in`
/// genotypes is not phased.
fn cohort_tile(people: u32, sites: u32, unphased_in: u32) -> (SuperTile, Vec<u32>) {
    let window = WindowId::from_linear_pos(ContigId(1), 10).0;
    let id = SuperTileId::from_window_and_stripe(window, STRIPE);
    let mut builder = SuperTileBuilder::new(id);
    let active = Bitmap::from_range(0..people);
    let bsi = ComplementBsiBuilder::new(window, &AssayScope::FullGenome, active).unwrap();
    let callability = CallabilityPlane::from_bsi(window, bsi.build().unwrap());
    let mut section = ModalitySection::new(STRIPE, SLOT, callability);
    let mut state = 4_u64;
    let mut below = |n: u32| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        u32::try_from(state >> 33).unwrap() % n
    };
    let mut first = BTreeMap::new();
    let mut positions = Vec::new();
    for nth in 0..sites {
        let pos = 10 + 7 * nth;
        let idx = builder.add_allele(uid(pos), pos).unwrap();
        let share = if nth % 5 == 0 { 2 } else { 60 };
        let sets: [Bitmap; 2] =
            std::array::from_fn(|_| (0..people).filter(|_| below(100) < share).collect());
        let [a, b] = sets;
        let carriers = a.or(&b);
        let phased = carriers.iter().filter(|_| below(unphased_in) != 0);
        let phased = phased.collect();
        let pass = carriers.clone();
        first.insert(idx, a.andnot(&b));
        let site = SitePlane::new(idx, carriers, a.and(&b), phased, pass, vec![]);
        section.sites.push(site.unwrap());
        positions.push(pos);
    }
    let section = section.with_phase(PhasePlane {
        first,
        star_first: BTreeMap::new(),
        runs: vec![],
    });
    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();
    (builder.build().unwrap(), positions)
}

/// Checks every way to read `bytes` against the `tile` they were written from.
fn assert_reads(bytes: &[u8], mut tile: SuperTile, positions: &[u32]) {
    assert_eq!(SuperTile::decode_wire(bytes).unwrap(), tile);
    SuperTile::decode_without_phase(bytes).unwrap();
    let view = SuperTileView::open(bytes.to_vec()).unwrap();
    for pos in positions {
        let part = view.decode_section_at(STRIPE, SLOT, &[*pos], true);
        let part = part.unwrap().unwrap();
        let all = tile.sections().next().unwrap();
        for (idx, _) in view.alleles_at_pos(*pos).unwrap() {
            assert_eq!(part.site(idx), all.site(idx));
            let first =
                |s: &ModalitySection| s.phase.plane().unwrap().unwrap().first.get(&idx).cloned();
            assert_eq!(first(&part), first(all));
        }
    }
    let people = tile.sections().next().unwrap().callability.active().clone();
    let removed: Bitmap = people.iter().step_by(7).collect();
    let mut stored = SuperTile::decode_for_rewrite(bytes).unwrap();
    assert!(stored.encode_wire().unwrap() == bytes);
    stored.scrub_subjects(&removed).unwrap();
    tile.scrub_subjects(&removed).unwrap();
    let stored = SuperTile::decode_wire(&stored.encode_wire().unwrap());
    assert_eq!(stored.unwrap(), tile);
}

/// Common sites of a mostly phased tile are stored as haplotypes, of a mostly unphased one as carriers.
#[test]
fn phased_common_sites_are_stored_as_haplotypes() {
    for (unphased_in, is_stored) in [(20, true), (1, false)] {
        let (tile, positions) = cohort_tile(2_000, 90, unphased_in);
        let bytes = tile.encode_wire().unwrap();
        let flags = SuperTileHeader::decode(&bytes).unwrap().flags;
        assert_eq!(flags & FLAG_HAPLOTYPES != 0, is_stored);
        assert_reads(&bytes, tile, &positions);
    }
}

/// The file was written before common sites could be stored as haplotypes.
#[test]
fn older_tiles_with_phase_are_read() {
    let bytes = include_bytes!("golden/tile_phased_carriers.golden");
    let flags = SuperTileHeader::decode(bytes).unwrap().flags;
    assert_eq!(flags & (FLAG_HAPLOTYPES | FLAG_PHASE), FLAG_PHASE);
    let (tile, positions) = cohort_tile(700, 11, 20);
    assert_reads(bytes, tile, &positions);
}
