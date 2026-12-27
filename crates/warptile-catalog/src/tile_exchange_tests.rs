#![allow(clippy::unwrap_used)]

use warptile_core::{GlobalSubjectId, LocalSubjectId, ModalitySlot};

use super::*;
use crate::compactor::{WindowInput, compact_window};
use crate::facts::SlotKind;
use crate::memwal::WalShardKey;
use crate::slot_swaps::CallsetFacts;
use crate::tile_assembled::tests::{
    Form, PEOPLE, Random, STRIPE, WINDOW, encoded, everybody, facts_in, facts_of,
};

fn part(tile: &EncodedStripeTile, skip_aux: bool) -> Part {
    let aux = tile.aux_col_bytes.clone().map(Bytes::from);
    Part::decode(Bytes::from(tile.wtl_bytes.clone()), aux, skip_aux).unwrap()
}

/// People leave, come back with other calls, or have changes in the log. The planes of the others
/// must end up as if the tile had been built from the facts of everybody.
#[test]
fn exchanging_people_gives_the_tile_built_from_facts() {
    let mut random = Random(17);
    for round in 0..24 {
        let skip_aux = round % 4 == 3;
        let form = if round & 2 != 0 {
            Form::Runs
        } else {
            Form::Bands
        };
        let opts = TileBuildOptions {
            compute_planes: true,
            skip_aux,
        };
        // Few enough that some alleles of nearly everybody stop being common.
        let ids: Vec<u16> = (0..PEOPLE).filter(|id| id % 4 != 1).collect();
        let n_parts = 1 + round % 2;
        let stored: Vec<EncodedStripeTile> = (0..n_parts)
            .map(|n| {
                let ids: Vec<u16> = ids.iter().copied().filter(|id| id % n_parts == n).collect();
                encoded(&facts_of(&mut random, &ids, form, |_| true), opts)
            })
            .collect();
        let mut vector = everybody();
        let mut swaps = SlotSwaps::default();
        let mut wal = Vec::new();
        if round % 3 != 0 {
            for id in ids.iter().filter(|id| *id % 19 == 0) {
                vector.tombstone(LocalSubjectId(*id));
            }
            vector.deactivate(LocalSubjectId(11), ModalitySlot::HiFiWgs);
        }
        let mut change = |id: u16| {
            let facts = facts_of(&mut random, &[id], Form::Bands, |n| n % 3 != 0);
            facts
                .into_iter()
                .map(|f| (WINDOW, f))
                .collect::<BTreeMap<_, _>>()
        };
        if round % 3 != 1 {
            // One of them is new.
            for id in [2, 6, 33, 44, 401] {
                let subject = GlobalSubjectId::from_stripe_and_local(STRIPE, LocalSubjectId(id));
                let modality = if id % 11 == 0 {
                    ModalitySlot::HiFiWgs
                } else {
                    ModalitySlot::SrsWgs
                };
                let facts = change(id).into_iter().collect();
                let facts = CallsetFacts::new(facts).unwrap();
                let slot = (subject, modality, SlotKind::Germline);
                swaps.add(slot, facts).unwrap();
            }
        }
        if round >= 12 {
            for (lsn, (window, fact)) in (1..).zip(change(8).into_iter().chain(change(405))) {
                let shard = WalShardKey {
                    window,
                    stripe: STRIPE,
                };
                let sign = if lsn % 5 == 0 { -1 } else { 1 };
                let record = fact.to_record(window, sign).unwrap();
                wal.push(WalEntry { lsn, shard, record });
            }
        }
        let changes = Changes {
            vector: &vector,
            wal: &wal,
            swaps: Some(&swaps),
        };
        let parts: Vec<Part> = stored.iter().map(|tile| part(tile, skip_aux)).collect();
        assert!(parts.iter().all(Part::can_exchange));
        let done = changes.apply((STRIPE, WINDOW, 3), parts, skip_aux);
        let done = done.unwrap();

        let input = WindowInput {
            stripe: STRIPE,
            window: WINDOW,
            generation: 3,
            base: stored.iter().flat_map(facts_in).collect(),
            wal: &wal,
            swaps: Some(&swaps),
        };
        let expected = compact_window(input, &vector, skip_aux).unwrap();
        let sorted = |mut counts: Vec<SwapCount>| {
            counts.sort_unstable_by_key(|c| c.slot);
            counts
        };
        assert_eq!(sorted(done.swapped), sorted(expected.swapped));
        let (new, expected) = (done.encoded.unwrap(), expected.encoded.unwrap());
        assert!(facts_in(&new) == facts_in(&expected), "round {round}");
        assert_eq!(new.planes, expected.planes);
        assert!(new.aux_data == expected.aux_data, "round {round}");
    }
}

#[test]
fn a_tile_that_everybody_left_is_gone() {
    let facts = facts_of(&mut Random(1), &[3, 5], Form::Bands, |_| true);
    let old = part(&encoded(&facts, TileBuildOptions::default()), false);
    let mut vector = everybody();
    vector.tombstone(LocalSubjectId(3));
    vector.tombstone(LocalSubjectId(5));
    let changes = Changes {
        vector: &vector,
        wal: &[],
        swaps: None,
    };
    let done = changes.apply((STRIPE, WINDOW, 3), vec![old], false);
    assert!(done.unwrap().encoded.is_none());
}
