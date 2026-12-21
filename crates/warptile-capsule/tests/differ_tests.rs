//! Algebraic `proptest` and unit tests for the streaming `CapsuleDiffer`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::missing_panics_doc,
    clippy::assert_is_empty
)]

mod common;

use common::{basic_record, empty_capsule, ref_block, span, witness};
use proptest::prelude::*;
use warptile_capsule::{CapsuleDiffer, CapsuleMode, WarpCapsuleData, canonical_event_key};
use warptile_core::{
    CallabilityBand, CapsuleDeltaEvent, CapsuleVariantRecord, GenotypeCall, WINDOW_SIZE_BP,
};

const BANDS: [CallabilityBand; 4] = [
    CallabilityBand::Band0Uncallable,
    CallabilityBand::Band1Low,
    CallabilityBand::Band2Medium,
    CallabilityBand::Band3HighPass,
];

fn gt_for(code: u8) -> GenotypeCall {
    match code % 6 {
        0 => GenotypeCall::diploid(Some(0), Some(1), false),
        1 => GenotypeCall::diploid(Some(1), Some(1), false),
        2 => GenotypeCall::diploid(Some(1), Some(0), true),
        3 => GenotypeCall::haploid(Some(1)),
        4 => GenotypeCall::hom_ref(false),
        _ => GenotypeCall::diploid(None, Some(1), false),
    }
}

fn record_strategy() -> impl Strategy<Value = CapsuleVariantRecord> {
    (0_u16..3, 0_u32..400_000, 0_usize..3, any::<u8>(), 0_u8..100).prop_map(
        |(contig, pos, alt, gt_code, gq)| {
            let alt_base = [b"C", b"G", b"T"][alt];
            let mut rec = basic_record(contig, pos, b"A", alt_base, gt_for(gt_code));
            rec.gq = gq;
            rec
        },
    )
}

fn capsule_strategy() -> impl Strategy<Value = WarpCapsuleData> {
    (
        prop::collection::vec(record_strategy(), 0..12),
        prop::collection::vec((0_u16..3, 0_u32..300_000, 0_u32..200_000, 0_usize..4), 0..6),
        prop::collection::vec(
            (0_u16..3, 0_u32..300_000, 0_u32..150_000, any::<bool>()),
            0..4,
        ),
        prop::collection::vec((0_u16..3, 0_u32..300_000), 0..4),
    )
        .prop_map(|(records, blocks, spans, witnesses)| {
            let mut data = empty_capsule(CapsuleMode::LosslessClinical);
            let origin = records
                .first()
                .map_or_else(|| [3_u8; 64], |r| r.allele_uid.to_bytes());
            let origin = warptile_core::AlleleUid::from_bytes(origin).unwrap();
            data.ref_blocks = blocks
                .into_iter()
                .map(|(c, s, l, b)| ref_block(c, s, s + l, BANDS[b]))
                .collect();
            data.spanning_deletions = spans
                .into_iter()
                .map(|(c, s, l, hom)| {
                    let mut sd = span(c, s, s + l, origin);
                    sd.is_hom = hom;
                    sd
                })
                .collect();
            data.witnesses = witnesses
                .into_iter()
                .map(|(c, p)| witness(c, p, origin))
                .collect();
            data.records = records;
            data
        })
}

/// Shares a random prefix of `v1` with `v2` so cancellation is exercised.
fn related_pair() -> impl Strategy<Value = (WarpCapsuleData, WarpCapsuleData)> {
    (
        capsule_strategy(),
        capsule_strategy(),
        0_usize..12,
        0_usize..6,
    )
        .prop_map(|(v1, mut v2, keep_records, keep_blocks)| {
            let mut shared: Vec<_> = v1.records.iter().take(keep_records).cloned().collect();
            shared.append(&mut v2.records);
            v2.records = shared;
            let mut blocks: Vec<_> = v1.ref_blocks.iter().take(keep_blocks).copied().collect();
            blocks.append(&mut v2.ref_blocks);
            v2.ref_blocks = blocks;
            (v1, v2)
        })
}

fn assert_window_clipped(events: &[CapsuleDeltaEvent]) {
    for event in events {
        if let CapsuleDeltaEvent::CallabilityBandDelta {
            window,
            start_0based,
            end_0based_excl,
            ..
        }
        | CapsuleDeltaEvent::SpanningDeletionDelta {
            window,
            start_0based,
            end_0based_excl,
            ..
        } = event
        {
            assert!(start_0based < end_0based_excl);
            assert!(u64::from(*start_0based) >= window.start_pos_0based());
            assert!(u64::from(*end_0based_excl) <= window.end_pos_0based());
        }
    }
}

fn assert_sorted(events: &[CapsuleDeltaEvent]) {
    let keys: Vec<Vec<u8>> = events.iter().map(|e| canonical_event_key(e).0).collect();
    assert!(
        keys.windows(2).all(|w| w[0] <= w[1]),
        "events must be key-sorted"
    );
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(128))]

    #[test]
    fn replace_with_self_is_empty(v in capsule_strategy()) {
        prop_assert!(CapsuleDiffer::diff_replace(&v, &v).unwrap().is_empty());
    }

    #[test]
    fn insert_replace_delete_sums_to_zero((v1, v2) in related_pair()) {
        let ins = CapsuleDiffer::diff_insert(&v1).unwrap();
        let rep = CapsuleDiffer::diff_replace(&v1, &v2).unwrap();
        let del = CapsuleDiffer::diff_delete(&v2).unwrap();
        let net = CapsuleDiffer::net_multiplicity([ins.as_slice(), rep.as_slice(), del.as_slice()]);
        prop_assert!(net.is_empty(), "non-zero residual: {} keys", net.len());
        // Replace is exactly insert(v2) - insert(v1) per canonical key.
        let ins2 = CapsuleDiffer::diff_insert(&v2).unwrap();
        let del1 = CapsuleDiffer::diff_delete(&v1).unwrap();
        prop_assert_eq!(
            CapsuleDiffer::net_multiplicity([rep.as_slice()]),
            CapsuleDiffer::net_multiplicity([ins2.as_slice(), del1.as_slice()])
        );
        // Replace never emits more than the naive delete + insert, and only cancels pairs.
        prop_assert!(rep.len() <= ins2.len() + del1.len());
        prop_assert_eq!((ins2.len() + del1.len() - rep.len()) % 2, 0);
        assert_window_clipped(&rep);
        assert_window_clipped(&ins);
        assert_sorted(&rep);
        assert_sorted(&del);
    }

    #[test]
    fn delete_negates_insert(v in capsule_strategy()) {
        let ins = CapsuleDiffer::diff_insert(&v).unwrap();
        let del = CapsuleDiffer::diff_delete(&v).unwrap();
        prop_assert_eq!(ins.len(), del.len());
        for (a, b) in ins.iter().zip(&del) {
            let (ka, sa) = canonical_event_key(a);
            let (kb, sb) = canonical_event_key(b);
            prop_assert_eq!(ka, kb);
            prop_assert_eq!(sa, 1);
            prop_assert_eq!(sb, -1);
        }
    }
}

#[test]
fn unchanged_sites_emit_zero_deltas_and_changes_are_minimal() {
    let mut v1 = empty_capsule(CapsuleMode::LosslessClinical);
    for i in 0..50_u32 {
        v1.records.push(basic_record(
            1,
            1_000 + i * 5_000,
            b"A",
            b"G",
            GenotypeCall::diploid(Some(0), Some(1), false),
        ));
    }
    v1.ref_blocks.push(ref_block(
        1,
        0,
        3 * WINDOW_SIZE_BP + 17,
        CallabilityBand::Band3HighPass,
    ));
    let mut v2 = v1.clone();
    v2.records[10].gt = GenotypeCall::diploid(Some(1), Some(1), false);
    let events = CapsuleDiffer::diff_replace(&v1, &v2).unwrap();
    assert_eq!(events.len(), 2);
    let deltas: Vec<(i8, i8)> = events
        .iter()
        .map(|e| match e {
            CapsuleDeltaEvent::AlleleCountDelta {
                delta_ac,
                delta_hom,
                allele_uid,
                ..
            } => {
                assert_eq!(*allele_uid, v1.records[10].allele_uid);
                (*delta_ac, *delta_hom)
            }
            other => panic!("unexpected event {other:?}"),
        })
        .collect();
    assert!(deltas.contains(&(-1, 0)));
    assert!(deltas.contains(&(2, 1)));

    // A reference block spanning four windows clips into four band deltas.
    let blocks = CapsuleDiffer::diff_insert(&v1).unwrap();
    let band_events = blocks
        .iter()
        .filter(|e| matches!(e, CapsuleDeltaEvent::CallabilityBandDelta { .. }))
        .count();
    assert_eq!(band_events, 4);

    // Hom-ref records carry no allele dosage and emit nothing.
    let mut hom_ref = empty_capsule(CapsuleMode::LosslessClinical);
    hom_ref
        .records
        .push(basic_record(1, 5, b"A", b"C", GenotypeCall::hom_ref(false)));
    assert!(CapsuleDiffer::diff_insert(&hom_ref).unwrap().is_empty());

    // Inverted intervals are rejected.
    let mut bad = empty_capsule(CapsuleMode::LosslessClinical);
    bad.ref_blocks
        .push(ref_block(1, 10, 5, CallabilityBand::Band1Low));
    assert!(CapsuleDiffer::diff_insert(&bad).is_err());

    // Haploid hemizygote ALT (`GT=1`) has all called copies equal to ALT (`is_hom_alt == true`),
    // emitting `delta_ac = +1, delta_hom = +1` consistently with `GenotypeCall::is_hom_alt`.
    let mut hap = empty_capsule(CapsuleMode::LosslessClinical);
    hap.records.push(basic_record(
        1,
        50,
        b"A",
        b"C",
        GenotypeCall::haploid(Some(1)),
    ));
    let hap_events = CapsuleDiffer::diff_insert(&hap).unwrap();
    assert_eq!(hap_events.len(), 1);
    match &hap_events[0] {
        CapsuleDeltaEvent::AlleleCountDelta {
            delta_ac,
            delta_hom,
            ..
        } => {
            assert_eq!(*delta_ac, 1);
            assert_eq!(*delta_hom, 1);
        }
        other => panic!("expected AlleleCountDelta, got {other:?}"),
    }
}

#[test]
fn streaming_diff_readers_matches_in_memory_diff_replace() {
    let mut v1 = empty_capsule(CapsuleMode::LosslessClinical);
    v1.records.push(basic_record(
        1,
        1_000,
        b"A",
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
    ));
    v1.records.push(basic_record(
        2,
        2_000,
        b"C",
        b"T",
        GenotypeCall::diploid(Some(1), Some(1), true),
    ));
    v1.ref_blocks
        .push(ref_block(1, 0, 100_000, CallabilityBand::Band3HighPass));
    let mut v2 = v1.clone();
    v2.records[0].gt = GenotypeCall::diploid(Some(1), Some(1), false);
    v2.records.push(basic_record(
        3,
        500,
        b"G",
        b"A",
        GenotypeCall::diploid(Some(0), Some(1), false),
    ));

    let b1 = warptile_capsule::WarpCapsuleWriter::write(&v1, None).unwrap();
    let b2 = warptile_capsule::WarpCapsuleWriter::write(&v2, None).unwrap();
    let r1 = warptile_capsule::WarpCapsuleReader::open(&b1, None).unwrap();
    let r2 = warptile_capsule::WarpCapsuleReader::open(&b2, None).unwrap();
    let streamed = CapsuleDiffer::diff_readers(&r1, &r2).unwrap();
    let direct = CapsuleDiffer::diff_replace(&v1, &v2).unwrap();
    assert_eq!(streamed, direct);
    assert_eq!(r1.groups_decoded(), 2);
    assert_eq!(r2.groups_decoded(), 3);
}

#[test]
fn preserves_strelka2_uncalled_somatic_and_chrm_hom_ref_heteroplasmy() {
    let mut cap = empty_capsule(CapsuleMode::LosslessClinical);

    // 1) Strelka2 somatic Tier1/Tier2 call with `GT = ./.` (`dosage == 0`) + `somatic_vaf`.
    let mut strelka = basic_record(
        1,
        12_345,
        b"G",
        b"A",
        GenotypeCall::diploid(None, None, false),
    );
    strelka.partition = warptile_core::PartitionKind::SomaticDisjoint;
    let vaf = warptile_core::LogMicroVaf::from_fraction(0.075);
    strelka.somatic_vaf = Some(vaf);

    // 2) `chrM` low-level heteroplasmy call with `GT = 0/0` (`dosage == 0`) + `heteroplasmy`.
    let mut chrm = basic_record(25, 3_243, b"A", b"G", GenotypeCall::hom_ref(false));
    let het = warptile_core::LogHeteroplasmy(14);
    chrm.heteroplasmy = Some(het);

    cap.records = vec![strelka.clone(), chrm.clone()];
    let events = CapsuleDiffer::diff_insert(&cap).unwrap();
    assert_eq!(events.len(), 2);
    assert!(CapsuleDiffer::diff_replace(&cap, &cap).unwrap().is_empty());

    assert!(events.iter().any(|e| matches!(
        e,
        CapsuleDeltaEvent::AlleleCountDelta {
            allele_uid,
            delta_ac: 0,
            delta_hom: 0,
            partition: warptile_core::PartitionKind::SomaticDisjoint,
            somatic_vaf: Some(v),
            heteroplasmy: None,
            ..
        } if *allele_uid == strelka.allele_uid && *v == vaf
    )));
    assert!(events.iter().any(|e| matches!(
        e,
        CapsuleDeltaEvent::AlleleCountDelta {
            allele_uid,
            delta_ac: 0,
            delta_hom: 0,
            somatic_vaf: None,
            heteroplasmy: Some(h),
            ..
        } if *allele_uid == chrm.allele_uid && *h == het
    )));
}

#[test]
fn spanning_deletion_trims_shared_prefix_and_suffix_via_parsimony() {
    // Un-trimmed VCF deletion at pos 100: REF="AACGTG" (6 bp), ALT="AAG" (3 bp).
    // Shared suffix "G" and shared prefix "A" trim via `normalize_linear_allele` to
    // `(pos = 101, REF = "ACGT", ALT = "A")`, so the 3 deleted bases "CGT" span `[102, 105)`,
    // NOT the naive untrimmed `[101, 106)`.
    let padded_del = basic_record(
        1,
        100,
        b"AACGTG",
        b"AAG",
        GenotypeCall::diploid(Some(0), Some(1), false),
    );
    let derived = warptile_capsule::record_spanning_deletion(&padded_del).unwrap();
    assert_eq!((derived.start_0based, derived.end_0based_excl), (102, 105));
    assert!(!derived.is_hom);

    // Right-anchored POS=1 (`pos_0based = 0`) deletion: REF="ACG", ALT="G" -> `[0, 2)`.
    let pos0_del = basic_record(1, 0, b"ACG", b"G", GenotypeCall::haploid(Some(1)));
    let pos0_span = warptile_capsule::record_spanning_deletion(&pos0_del).unwrap();
    assert_eq!((pos0_span.start_0based, pos0_span.end_0based_excl), (0, 2));
    assert!(pos0_span.is_hom);

    // `CapsuleDiffer` also tightens a naively stored `[101, 106)` interval linked to `padded_del`.
    let mut cap = empty_capsule(CapsuleMode::LosslessClinical);
    cap.spanning_deletions
        .push(span(1, 101, 106, padded_del.allele_uid));
    cap.records.push(padded_del);
    let events = CapsuleDiffer::diff_insert(&cap).unwrap();
    let span_bounds: Vec<(u32, u32)> = events
        .iter()
        .filter_map(|e| match e {
            CapsuleDeltaEvent::SpanningDeletionDelta {
                start_0based,
                end_0based_excl,
                ..
            } => Some((*start_0based, *end_0based_excl)),
            _ => None,
        })
        .collect();
    assert_eq!(span_bounds, vec![(102, 105)]);
}
