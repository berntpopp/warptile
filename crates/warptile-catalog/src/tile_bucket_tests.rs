#![allow(clippy::unwrap_used)]

use warptile_core::{
    AllelePayload, AlleleUid, CallabilityBand, ContigId, CoordSystemDigest, GlobalSubjectId,
    LocalSubjectId, LocusAnchor, ModalitySlot, SubjectStripeId,
};

use super::*;
use crate::carriers::{Carrier, CarrierPlanes, Carriers};
use crate::columns::{CallColumn, ColumnarWindow, SharedFact};
use crate::facts::{CoverFact, Fact, PhaseFact, PhaseKind};
use crate::facts_star::StarFact;
use crate::tile_codec::{TileBuildOptions, assemble_columnar_tile, assemble_tile};

const STRIPE: SubjectStripeId = SubjectStripeId(0);
const MODALITY: ModalitySlot = ModalitySlot::SrsWgs;

/// Small deterministic generator.
struct Random(u64);

impl Random {
    fn below(&mut self, bound: u32) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        u32::try_from(self.0 >> 40).unwrap() % bound
    }
}

fn window() -> WindowId {
    WindowId {
        contig: ContigId(24),
        window_idx: 1,
    }
}

fn uid(pos_0based: u32) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(24),
        pos_0based,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"C".to_vec(),
    };
    AlleleUid::compute(CoordSystemDigest([0; 24]), &anchor, &payload)
}

fn run(local: u16, start_0based: u32, end_0based_excl: u32) -> Fact {
    Fact::Run(BandFact {
        subject: GlobalSubjectId::from_stripe_and_local(STRIPE, LocalSubjectId(local)),
        modality: MODALITY,
        start_0based,
        end_0based_excl,
        band: CallabilityBand::Band3HighPass,
    })
}

fn phase(local: u16, start_0based: u32, end_0based_excl: u32) -> Fact {
    Fact::Phase(PhaseFact {
        subject: GlobalSubjectId::from_stripe_and_local(STRIPE, LocalSubjectId(local)),
        modality: MODALITY,
        start_0based,
        end_0based_excl,
        kind: PhaseKind::Phased,
    })
}

fn star(
    local: u16,
    (start_0based, end_0based_excl): (u32, u32),
    is_hom: bool,
    origin: u32,
) -> Fact {
    Fact::Star(StarFact {
        subject: GlobalSubjectId::from_stripe_and_local(STRIPE, LocalSubjectId(local)),
        modality: MODALITY,
        start_0based,
        end_0based_excl,
        is_hom,
        origin_allele: uid(origin),
        written_first: false,
        called_ploidy: None,
    })
}

fn cover(start_0based: u32) -> Fact {
    Fact::Cover(CoverFact {
        subject: GlobalSubjectId(0),
        modality: MODALITY,
        start_0based,
        end_0based_excl: start_0based + 1,
    })
}

/// Tiles of `columnar` and of the same as single facts.
fn assert_same_tile(columnar: ColumnarWindow) {
    let opts = TileBuildOptions {
        compute_planes: false,
        skip_aux: true,
    };
    let tile = assemble_columnar_tile(window(), STRIPE, &columnar, true).unwrap();
    let tile = tile.encode(1).unwrap();
    let mut facts = columnar.into_facts(STRIPE);
    facts.sort_unstable();
    let expected = assemble_tile(window(), STRIPE, None, &facts, opts).unwrap();
    assert_eq!(tile.wtl_bytes, expected.encode(1).unwrap().wtl_bytes);
}

/// Without a carrier, everything about the people of a window can be shared.
#[test]
fn a_window_without_carriers_has_the_tile_of_its_facts() {
    let subjects = Bitmap::of(&[65_527, 65_528, 65_529]);
    let shared = [run(0, 105_480, 106_178), phase(0, 65_536, 131_072)];
    assert_same_tile(ColumnarWindow {
        modality: MODALITY,
        columns: Vec::new(),
        shared: shared
            .map(|fact| SharedFact {
                fact,
                subjects: subjects.clone(),
            })
            .to_vec(),
        facts: vec![cover(105_480), cover(106_177)],
    });
}

#[test]
fn shared_facts_and_planes_give_the_tile_of_single_facts() {
    let mut rng = Random(3);
    for _ in 0..40 {
        let people = 1 + rng.below(1_500);
        let mut facts: Vec<Fact> = Vec::new();
        for _ in 0..rng.below(20) {
            facts.push(cover(65_536 + rng.below(65_536)));
        }
        let mut shared = Vec::new();
        let common = rng.below(3) > 0;
        let subjects: Bitmap = (0..people)
            .filter(|_| common || rng.below(2) == 0)
            .collect();
        let mut start = 65_536;
        for _ in 0..rng.below(4) {
            let from = start + rng.below(9_000);
            start = from + 1 + rng.below(9_000);
            shared.push((run(0, from, start), subjects.clone()));
        }
        if common && !subjects.is_empty() {
            shared.push((phase(0, 65_536, 131_072), subjects.clone()));
        }
        // Deletions that overlap, touch or leave the window, and some of one person alone.
        for nth in 0..rng.below(7) {
            let from = 65_536 + rng.below(30) * 100;
            let origin = if rng.below(4) == 0 {
                65_000 + nth
            } else {
                from - 1
            };
            let end = if rng.below(5) == 0 {
                131_072
            } else {
                from + (1 + rng.below(9)) * 100
            };
            let of = 1 + rng.below(4);
            let (one, two): (Vec<u32>, Vec<u32>) = (0..people)
                .filter(|_| rng.below(6) < of)
                .partition(|id| id % 5 != of);
            for (is_hom, ids) in [(false, one), (true, two)] {
                if !ids.is_empty() {
                    shared.push((star(0, (from, end), is_hom, origin), Bitmap::of(&ids)));
                }
            }
            let single = u16::try_from(rng.below(people)).unwrap();
            let own = star(single, (from + 50, end), rng.below(2) == 0, 64_000 + nth);
            facts.push(own);
        }
        for id in (0..people).filter(|id| !subjects.contains(*id)) {
            let from = 65_536 + rng.below(60_000);
            facts.push(run(
                id.try_into().unwrap(),
                from,
                from + 1 + rng.below(5_000),
            ));
        }
        let columns = (0..rng.below(6)).map(|nth| {
            let words = usize::try_from(people.div_ceil(64)).unwrap();
            let mut planes = CarrierPlanes::new(vec![0; words], vec![0; words], true);
            let mut list = Vec::new();
            for id in 0..people {
                let local = LocalSubjectId(id.try_into().unwrap());
                let (first, second) = match rng.below(9) {
                    0 => (true, false),
                    1 => (false, true),
                    2 => (true, true),
                    _ => continue,
                };
                planes.add(local, first, second, true);
                let both = first && second;
                let carrier = Carrier::new(local, both, both, true);
                list.push(carrier.with_written_first(first && !second));
            }
            CallColumn {
                allele_uid: uid(70_000 + nth * 7),
                carriers: if nth % 2 == 0 {
                    Carriers::Planes(planes)
                } else {
                    Carriers::List(list)
                },
                pass: true,
            }
        });
        let columns = columns.filter(|c| !c.carriers.is_empty()).collect();
        let shared = shared.into_iter();
        let mut input = ColumnarWindow {
            modality: MODALITY,
            columns,
            shared: shared
                .map(|(fact, subjects)| SharedFact { fact, subjects })
                .collect(),
            facts,
        };
        input.normalize().unwrap();
        assert_same_tile(input);
    }
}
