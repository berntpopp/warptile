#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use bytes::Bytes;
use std::collections::BTreeSet;
use std::sync::Arc;
use warptile_core::{
    AllelePayload, CallabilityBand, ContigId, CoordSystemDigest, GlobalSubjectId, LocalSubjectId,
    LocusAnchor, LogHeteroplasmy, LogMicroVaf, ModalitySlot, WindowId,
};
use warptile_stripe::{SuperTileView, TileAllele};

use super::*;
use crate::compactor::compact_window_direct_facts;
use crate::facts::{
    BandFact, CallFact, CoverFact, Fact, OwnFact, PhaseFact, PhaseKind, PloidyFact, SlotKind,
    StarFact, WitnessFact, explicit_star_origin,
};
use crate::tile_codec::{TileBuildOptions, assemble_tile, extract_facts_from_tile_view};

pub(crate) const STRIPE: SubjectStripeId = SubjectStripeId(5);
pub(crate) const WINDOW: WindowId = WindowId {
    contig: ContigId(7),
    window_idx: 2,
};
const START: u32 = 2 * 65_536;
pub(crate) const PEOPLE: u16 = 700;

pub(crate) struct Random(pub(crate) u64);

impl Random {
    fn below(&mut self, bound: u32) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        u32::try_from(self.0 >> 40).unwrap() % bound
    }

    fn one_in(&mut self, n: u32) -> bool {
        self.below(n) == 0
    }
}

fn allele(pos: u32, ref_len: usize, alt: &[u8]) -> AlleleUid {
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("unite"),
        &LocusAnchor::Linear {
            contig: WINDOW.contig,
            pos_0based: pos,
            ref_len: u32::try_from(ref_len).unwrap(),
        },
        &AllelePayload::LinearAlt {
            ref_bases: vec![b'A'; ref_len],
            alt_bases: alt.to_vec(),
        },
    )
}

/// How the callability of a file is given.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Form {
    Bands,
    Runs,
}

/// Everything one file says about `ids`. `sites` picks the alleles of the file.
pub(crate) fn facts_of(
    random: &mut Random,
    ids: &[u16],
    form: Form,
    sites: impl Fn(u32) -> bool,
) -> Vec<Fact> {
    let mut facts = BTreeSet::new();
    let sites: Vec<u32> = (0..48).filter(|n| sites(*n)).collect();
    let position = |n: u32| START + 700 + n * 1_361;
    for local in ids {
        let subject = GlobalSubjectId::from_stripe_and_local(STRIPE, LocalSubjectId(*local));
        let modality = if local % 11 == 0 {
            ModalitySlot::HiFiWgs
        } else {
            ModalitySlot::SrsWgs
        };
        let call = |random: &mut Random, uid, gq: u8| {
            let two = random.one_in(4);
            let phased = !random.one_in(5);
            CallFact {
                allele_uid: uid,
                subject,
                modality,
                slot: SlotKind::Germline,
                dosage: 1 + u8::from(two),
                hom: two || random.one_in(30),
                phased,
                written_first: !two && random.one_in(2),
                pass: !random.one_in(9),
                gq,
                zero_gq: gq == 0 && random.one_in(2),
                somatic: false,
                somatic_vaf: None,
                heteroplasmy: random.one_in(40).then_some(LogHeteroplasmy(9)),
            }
        };
        for &n in &sites {
            // From singletons to alleles that nearly everybody has.
            let is_carrier = match n % 4 {
                0 => random.one_in(300),
                1 => random.one_in(10),
                2 => !random.one_in(4),
                _ => !random.one_in(40),
            };
            let long = n % 5 == 0;
            let uid = allele(position(n), if long { 30 } else { 1 }, b"C");
            let gq = u8::try_from(random.below(100)).unwrap();
            if is_carrier {
                facts.insert(Fact::Call(call(random, uid, if gq < 9 { 0 } else { gq })));
            } else if random.one_in(60) {
                facts.insert(Fact::Call(CallFact {
                    dosage: 0,
                    hom: false,
                    ..call(random, uid, gq)
                }));
            } else if random.one_in(50) {
                facts.insert(Fact::Own(OwnFact {
                    subject,
                    modality,
                    allele_uid: uid,
                    copies: u8::from(random.one_in(2)),
                }));
            }
            if random.one_in(200) {
                facts.insert(Fact::Witness(WitnessFact {
                    subject,
                    modality,
                    allele_uid: allele(position(n), 1, if random.one_in(2) { b"C" } else { b"G" }),
                    contig: WINDOW.contig,
                    pos_0based: position(n),
                    ad_alt: 3,
                    dp: 40,
                    vaf_bps: 750,
                }));
            }
            let star = random.below(90);
            if star == 0 {
                facts.insert(Fact::Star(StarFact {
                    subject,
                    modality,
                    start_0based: position(n) + 1,
                    end_0based_excl: position(n) + 30,
                    is_hom: random.one_in(3),
                    origin_allele: allele(position(n), 30, b"A"),
                    written_first: false,
                    called_ploidy: random.one_in(2).then_some(1),
                }));
            } else if star == 1 {
                facts.insert(Fact::Star(StarFact {
                    subject,
                    modality,
                    start_0based: position(n),
                    end_0based_excl: position(n) + 1,
                    is_hom: random.one_in(3),
                    origin_allele: explicit_star_origin(WINDOW.contig, position(n)),
                    written_first: random.one_in(2),
                    called_ploidy: None,
                }));
            }
            if random.one_in(100) {
                facts.insert(Fact::Ploidy(PloidyFact {
                    subject,
                    modality,
                    start_0based: position(n),
                    end_0based_excl: position(n) + 1,
                    copies: u8::try_from(random.below(2)).unwrap(),
                }));
            }
            if random.one_in(80) {
                facts.insert(Fact::Phase(PhaseFact {
                    subject,
                    modality,
                    start_0based: position(n),
                    end_0based_excl: position(n) + 1 + random.below(3),
                    kind: PhaseKind::Phased,
                }));
            }
        }
        if random.one_in(50) {
            facts.insert(Fact::Call(CallFact {
                slot: SlotKind::Somatic,
                somatic: true,
                somatic_vaf: Some(LogMicroVaf(40)),
                heteroplasmy: None,
                ..call(random, allele(START + 5_000, 1, b"T"), 40)
            }));
        }
        let mut at = START;
        while at < START + 65_536 {
            let end = (at + 1 + random.below(30_000)).min(START + 65_536);
            let band = BandFact {
                subject,
                modality,
                start_0based: at,
                end_0based_excl: end,
                band: CallabilityBand::from_bits(u8::try_from(random.below(4)).unwrap()),
            };
            if form == Form::Bands {
                facts.insert(Fact::Band(band));
            } else if band.band != CallabilityBand::Band0Uncallable {
                facts.insert(Fact::Run(band));
            }
            at = end;
        }
    }
    if form == Form::Runs {
        for modality in [ModalitySlot::SrsWgs, ModalitySlot::HiFiWgs] {
            for n in &sites {
                let (from, to) = (position(*n), position(*n) + 1);
                facts.insert(Fact::Cover(CoverFact::new(STRIPE, modality, from, to)));
            }
        }
    }
    facts.into_iter().collect()
}

pub(crate) fn encoded(facts: &[Fact], opts: TileBuildOptions) -> EncodedStripeTile {
    let tile = assemble_tile(WINDOW, STRIPE, None, facts, opts).unwrap();
    tile.encode(3).unwrap()
}

pub(crate) fn cached(tile: &EncodedStripeTile) -> CachedSuperTile {
    let aux = tile.aux_col_bytes.as_ref();
    let aux = aux.map(|raw| Arc::new(TileAuxData::decode_from_detached_column(raw).unwrap()));
    CachedSuperTile {
        view: SuperTileView::open(Bytes::from(tile.wtl_bytes.clone()))
            .unwrap()
            .into(),
        aux,
    }
}

pub(crate) fn everybody() -> StripeMvccVector {
    let mut vector = StripeMvccVector::new(STRIPE);
    for local in 0..PEOPLE {
        vector.activate(LocalSubjectId(local), ModalitySlot::SrsWgs);
        vector.activate(LocalSubjectId(local), ModalitySlot::HiFiWgs);
    }
    vector
}

pub(crate) fn facts_in(tile: &EncodedStripeTile) -> BTreeMap<Fact, i64> {
    let tile = cached(tile);
    extract_facts_from_tile_view(STRIPE, &tile.view, tile.aux.as_deref()).unwrap()
}

#[test]
fn adding_people_gives_the_tile_of_everybody() {
    let mut random = Random(99);
    let vector = everybody();
    for round in 0..16 {
        let skip_aux = round % 2 == 0;
        let opts = TileBuildOptions {
            compute_planes: false,
            skip_aux,
        };
        let form = |runs: bool| if runs { Form::Runs } else { Form::Bands };
        let forms = [form(round & 2 != 0), form(round & 4 != 0)];
        let same_sites = round < 8;
        // People in two blocks, or mixed.
        let is_new = |id: &u16| {
            if round % 3 == 0 {
                id.is_multiple_of(3)
            } else {
                *id > 460
            }
        };
        let (new, old): (Vec<u16>, Vec<u16>) = (0..PEOPLE).partition(is_new);
        let before = facts_of(&mut random, &old, forms[0], |n| same_sites || n % 3 != 0);
        let added = facts_of(&mut random, &new, forms[1], |n| same_sites || n % 7 != 0);

        let stored = encoded(&before, opts);
        let stored_tile = AssembledTile::of_stored(cached(&stored), &vector, !skip_aux);
        let stored_tile = stored_tile.unwrap().unwrap();
        let new_tile = assemble_tile(WINDOW, STRIPE, None, &added, opts).unwrap();
        assert!(!stored_tile.shares_subjects(&new_tile));
        assert!(stored_tile.shares_subjects(&stored_tile));
        let united = stored_tile.unite(new_tile).unwrap().encode(3).unwrap();

        // The way through facts, which does not depend on how both sides give their callability.
        let base = Some(facts_in(&stored));
        let expected =
            compact_window_direct_facts(STRIPE, WINDOW, 3, base, added.clone(), &vector, opts);
        let expected = expected.unwrap().encoded.unwrap();
        assert!(facts_in(&united) == facts_in(&expected), "round {round}");

        if same_sites && forms[0] == forms[1] {
            let all: BTreeSet<Fact> = before.iter().chain(&added).copied().collect();
            let all: Vec<Fact> = all.into_iter().collect();
            let at_once = encoded(&all, opts);
            assert!(united.wtl_bytes == at_once.wtl_bytes, "round {round}");
            assert!(united.aux_data == at_once.aux_data, "round {round}");
            assert_eq!(united.aux_col_bytes, at_once.aux_col_bytes);
        }
    }
}

#[test]
fn tiles_with_hidden_people_are_built_again() {
    let mut random = Random(3);
    let ids: Vec<u16> = (0..40).collect();
    let opts = TileBuildOptions::default();
    let facts = facts_of(&mut random, &ids, Form::Bands, |_| true);
    let stored = cached(&encoded(&facts, opts));
    let mut vector = everybody();
    let usable = |vector: &StripeMvccVector| {
        let tile = AssembledTile::of_stored(stored.clone(), vector, true);
        tile.unwrap().is_some()
    };
    assert!(usable(&vector));
    vector.deactivate(LocalSubjectId(12), ModalitySlot::SrsWgs);
    assert!(!usable(&vector));
    vector.activate(LocalSubjectId(12), ModalitySlot::SrsWgs);
    vector.tombstone(LocalSubjectId(13));
    assert!(!usable(&vector));
}

/// Three parts viewed as one are the tile that has all their people.
#[test]
fn parts_look_like_their_union() {
    let mut random = Random(5);
    let opts = TileBuildOptions {
        compute_planes: false,
        skip_aux: false,
    };
    for round in 0..6 {
        let mut part = |third: u16| {
            let people: Vec<u16> = (0..PEOPLE).filter(|id| id % 3 == third).collect();
            let form = if round % 2 == 0 {
                Form::Runs
            } else {
                Form::Bands
            };
            let part = u32::from(third) + 2;
            let facts = facts_of(&mut random, &people, form, |n| round < 2 || n % part != 0);
            encoded(&facts, opts)
        };
        let parts = [part(0), part(1), part(2)];
        let union = parts.iter().rev().map(|p| {
            let stored = AssembledTile::of_stored(cached(p), &everybody(), true);
            stored.unwrap().unwrap()
        });
        let union = union.reduce(|later, part| part.unite(later).unwrap());
        let union = cached(&union.unwrap().encode(3).unwrap());

        let views = parts.iter().map(|p| cached(p).view.parts()[0].clone());
        let view = TileView::of_parts(views.collect()).unwrap();
        let aux = parts.iter().map(|p| cached(p).aux.unwrap());
        let aux = aux.map(Arc::unwrap_or_clone).collect();
        let aux = unite_aux(STRIPE, &view, aux).unwrap();
        assert!(Some(&aux) == union.aux.as_deref(), "round {round}");
        assert_eq!(view.window(), union.view.window());
        assert_eq!(view.has_somatic(), union.view.has_somatic());
        assert_eq!(view.allele_count(), union.view.allele_count());
        let sorted = |v: &TileView, start: u32, end: u32| {
            let mut found = v.alleles_in_range(start, end).unwrap();
            found.sort_unstable_by_key(|(_, allele)| allele.uid);
            found
        };
        let uids = |found: &[(u32, TileAllele)]| -> Vec<AlleleUid> {
            found.iter().map(|(_, allele)| allele.uid).collect()
        };
        let all = sorted(&view, 0, u32::MAX);
        let expected = sorted(&union.view, 0, u32::MAX);
        assert_eq!(uids(&all), uids(&expected));
        for (idx, allele) in &all {
            assert_eq!(view.allele(*idx).unwrap(), Some(*allele));
            assert_eq!(view.allele_index(&allele.uid), Some(*idx));
            let pos = allele.pos_0based;
            let here = view.alleles_at_pos(pos).unwrap();
            assert_eq!(here, view.alleles_in_range(pos, pos + 1).unwrap());
            assert!(here.contains(&(*idx, *allele)));
        }
        let sections = union.view.section_directory().unwrap();
        assert_eq!(view.section_directory().unwrap(), sections);
        for key in sections {
            let section = view.decode_section(key.stripe, key.modality).unwrap();
            assert!(section.is_some());
        }
        // The alleles have other numbers, so the sections are compared by what they say.
        let facts = |view, aux| extract_facts_from_tile_view(STRIPE, view, aux).unwrap();
        let expected = facts(&union.view, union.aux.as_deref());
        assert!(facts(&view, Some(&aux)) == expected, "round {round}");
        assert_eq!(view.decode().unwrap(), union.view.decode().unwrap());
    }
}

/// The calls of `ids` for one allele, with a `GQ` of 37 if `has_gq` says so.
fn calls_of(ids: std::ops::Range<u16>, has_gq: impl Fn(u16) -> bool) -> Vec<Fact> {
    let call = |local: u16| {
        let two = local.is_multiple_of(5);
        Fact::Call(CallFact {
            allele_uid: allele(START + 9, 1, b"C"),
            subject: GlobalSubjectId::from_stripe_and_local(STRIPE, LocalSubjectId(local)),
            modality: ModalitySlot::SrsWgs,
            slot: SlotKind::Germline,
            dosage: 1 + u8::from(two),
            // As of a haploid call, which the tile does not tell from `0/1`.
            hom: two || local == 1,
            phased: false,
            written_first: false,
            pass: true,
            gq: if has_gq(local) { 37 } else { 0 },
            zero_gq: local == 2,
            somatic: false,
            somatic_vaf: None,
            heteroplasmy: None,
        })
    };
    ids.map(call).collect()
}

/// Around the number of carriers from which the tile itself has no `GQ`.
#[test]
fn sidecar_has_only_calls_that_the_tile_does_not_tell() {
    let opts = TileBuildOptions::default();
    let key = (ModalitySlot::SrsWgs, allele(START + 9, 1, b"C"));
    let some = |local: u16| local % 7 == 3;
    for carriers in [511, 512, 513] {
        let without = encoded(&calls_of(0..carriers, |_| false), opts);
        let aux = without.aux_data.as_ref().unwrap();
        assert_eq!(aux.exact_call_attrs[&key], [(1, 0, true)], "{carriers}");

        let all = calls_of(0..carriers, some);
        let at_once = encoded(&all, opts);
        let kept = &at_once.aux_data.as_ref().unwrap().exact_call_attrs[&key];
        assert!(kept.iter().all(|(local, ..)| some(*local) || *local == 1));
        let facts = facts_in(&at_once);
        assert!(all.iter().all(|f| facts.contains_key(f)), "{carriers}");

        // One more person; the sidecar of older versions lists every call.
        let first = encoded(&calls_of(0..carriers - 1, some), opts);
        let last = calls_of(carriers - 1..carriers, some);
        for is_old in [false, true] {
            let mut stored = cached(&first);
            if is_old && carriers > 512 {
                let mut aux = TileAuxData::clone(stored.aux.as_ref().unwrap());
                for local in (0..carriers - 1).filter(|l| !some(*l) && *l != 1) {
                    aux.insert_exact_call_attr(key.0, key.1, local, 0, local.is_multiple_of(5));
                }
                assert_eq!(aux.exact_call_attrs[&key].len(), usize::from(carriers - 1));
                stored.aux = Some(Arc::new(aux));
            }
            let stored = AssembledTile::of_stored(stored, &everybody(), true);
            let last = assemble_tile(WINDOW, STRIPE, None, &last, opts).unwrap();
            let united = stored.unwrap().unwrap().unite(last).unwrap();
            let united = united.encode(3).unwrap();
            assert!(facts_in(&united) == facts, "{carriers} {is_old}");
            if !is_old {
                assert_eq!(united.aux_data, at_once.aux_data, "{carriers}");
            }
        }
    }
}
