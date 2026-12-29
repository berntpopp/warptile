//! Stripe bitset algebra, boundary surrogates, detached columns, overlays, and annotations.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_possible_truncation
)]

use std::collections::BTreeSet;
use std::sync::Arc;

use proptest::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AllelePayload, AlleleUid, CallabilityBand, ContigId, CoordSystemDigest, CoreError, FieldId,
    LocalSubjectId, LocusAnchor, SubjectStripeId, WindowId,
};
use warptile_stripe::{
    AlleleAnnotationTable, BandInterval, BoundaryIndex, BoundarySurrogate, CallabilityPlane,
    ColumnValue, ColumnValues, ConsequenceClass, DetachedColumn, DetachedColumnKind,
    DetachedColumnStore, FIRST_CUSTOM_FIELD_ID, RankCellOverlay, StripeBitset, cell_offset,
    register_spanning_variant,
};

fn uid(contig: u16, pos: u32, alt: &[u8]) -> AlleleUid {
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38"),
        &LocusAnchor::Linear {
            contig: ContigId(contig),
            pos_0based: pos,
            ref_len: 1,
        },
        &AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        },
    )
}

fn win(idx: u32) -> WindowId {
    WindowId {
        contig: ContigId(1),
        window_idx: idx,
    }
}

fn bits(ids: &[u16]) -> StripeBitset {
    StripeBitset::from_ids(ids.iter().copied().map(LocalSubjectId))
}

// ---------------------------------------------------------------- StripeBitset

#[test]
fn stripe_bitset_is_exactly_8_kib_and_covers_65536_subjects() {
    assert_eq!(std::mem::size_of::<StripeBitset>(), 8192);
    let full = StripeBitset::full();
    assert_eq!(full.popcnt(), 65_536);
    assert!(full.contains(LocalSubjectId(u16::MAX)));
    assert!(full.not().is_empty());
    assert!(StripeBitset::new().is_empty());
}

#[test]
fn stripe_bitset_set_clear_contains_and_iter() {
    let mut b = StripeBitset::new();
    for id in [0_u16, 63, 64, 1000, 65_535] {
        b.set(LocalSubjectId(id));
    }
    assert_eq!(b.popcnt(), 5);
    b.clear(LocalSubjectId(64));
    assert!(!b.contains(LocalSubjectId(64)));
    let ids: Vec<u16> = b.iter_ones().map(|i| i.0).collect();
    assert_eq!(ids, vec![0, 63, 1000, 65_535]);
    let range = StripeBitset::from_range(10, 20);
    assert_eq!(range.popcnt(), 10);
    assert_eq!(StripeBitset::from_range(65_530, 70_000).popcnt(), 6);
}

#[test]
fn stripe_bitset_roaring_round_trip_and_rejects_out_of_stripe() {
    let b = bits(&[1, 2, 3, 40_000, 65_535]);
    let roaring = b.to_roaring();
    assert_eq!(roaring.cardinality(), 5);
    assert_eq!(StripeBitset::from_roaring(&roaring).unwrap(), b);
    let bad = Bitmap::of(&[1, 70_000]);
    assert!(StripeBitset::from_roaring(&bad).is_err());
}

proptest! {
    #[test]
    fn stripe_bitset_matches_btreeset(
        a in proptest::collection::vec(any::<u16>(), 0..300),
        b in proptest::collection::vec(any::<u16>(), 0..300),
    ) {
        let sa: BTreeSet<u16> = a.iter().copied().collect();
        let sb: BTreeSet<u16> = b.iter().copied().collect();
        let ba = bits(&a);
        let bb = bits(&b);
        let collect = |x: &StripeBitset| x.iter_ones().map(|i| i.0).collect::<Vec<_>>();
        prop_assert_eq!(collect(&ba.and(&bb)), sa.intersection(&sb).copied().collect::<Vec<_>>());
        prop_assert_eq!(collect(&ba.or(&bb)), sa.union(&sb).copied().collect::<Vec<_>>());
        prop_assert_eq!(collect(&ba.andnot(&bb)), sa.difference(&sb).copied().collect::<Vec<_>>());
        prop_assert_eq!(
            collect(&ba.xor(&bb)),
            sa.symmetric_difference(&sb).copied().collect::<Vec<_>>()
        );
        prop_assert_eq!(ba.popcnt(), sa.len() as u64);
        prop_assert_eq!(ba.not().popcnt(), 65_536 - sa.len() as u64);
        prop_assert_eq!(ba.and_popcnt(&bb), sa.intersection(&sb).count() as u64);
        prop_assert_eq!(ba.intersects(&bb), sa.intersection(&sb).next().is_some());
        prop_assert_eq!(ba.is_empty(), sa.is_empty());
        for id in &b {
            prop_assert_eq!(ba.contains(LocalSubjectId(*id)), sa.contains(id));
            prop_assert_eq!(ba.not().contains(LocalSubjectId(*id)), !sa.contains(id));
        }
        prop_assert_eq!(StripeBitset::from_roaring(&ba.to_roaring()).unwrap(), ba);
    }
}

// ---------------------------------------------------------------- BoundaryIndex

#[test]
fn spanning_deletion_registers_surrogate_in_every_overlapped_window() {
    let del = uid(1, 10 * 65_536 + 65_000, b"*");
    let start = 10 * 65_536 + 65_000;
    let end = 12 * 65_536 + 100;
    let regs = register_spanning_variant(ContigId(1), start, end, del, true).unwrap();
    let windows: Vec<u32> = regs.iter().map(|(w, _)| w.window_idx).collect();
    assert_eq!(windows, vec![10, 11, 12]);
    assert!(regs.iter().all(|(_, s)| s.origin_window == win(10)));

    let other = uid(1, 11 * 65_536 + 5, b"T");
    let mut all = regs.clone();
    all.extend(
        register_spanning_variant(ContigId(1), 11 * 65_536 + 5, 11 * 65_536 + 6, other, false)
            .unwrap(),
    );

    // Each window's index is built only from its own registrations: zero leftward lookback.
    let idx12 = BoundaryIndex::from_registrations(win(12), all.clone()).unwrap();
    assert_eq!(idx12.len(), 1);
    let hits = idx12.query_point(12 * 65_536 + 50);
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].allele_uid, del);
    assert!(hits[0].is_spanning_del);
    assert!(
        idx12.query_point(12 * 65_536 + 100).is_empty(),
        "end is exclusive"
    );

    let idx11 = BoundaryIndex::from_registrations(win(11), all).unwrap();
    assert_eq!(idx11.len(), 2);
    assert_eq!(idx11.query_point(11 * 65_536 + 5).len(), 2);
    assert_eq!(idx11.query_point(11 * 65_536 + 6).len(), 1);
    assert_eq!(idx11.query_interval(11 * 65_536, 11 * 65_536 + 10).len(), 2);
    assert_eq!(idx11.query_interval(5, 5), Vec::new());
}

#[test]
fn boundary_index_wire_round_trip_and_validation() {
    let del = uid(1, 65_530, b"*");
    let regs = register_spanning_variant(ContigId(1), 65_530, 65_600, del, true).unwrap();
    let idx = BoundaryIndex::from_registrations(win(1), regs).unwrap();
    let bytes = idx.encode().unwrap();
    let back = BoundaryIndex::decode(&bytes).unwrap();
    assert_eq!(back, idx);
    assert_eq!(back.query_point(65_540), idx.query_point(65_540));

    let mut corrupt = bytes.clone();
    corrupt[8] ^= 0xFF;
    assert!(matches!(
        BoundaryIndex::decode(&corrupt),
        Err(CoreError::ChecksumMismatch { .. })
    ));

    let far = BoundarySurrogate {
        start_0based: 10,
        end_0based_excl: 20,
        origin_window: win(0),
        allele_uid: del,
        is_spanning_del: false,
    };
    assert!(BoundaryIndex::build(win(5), vec![far]).is_err());
    assert!(register_spanning_variant(ContigId(1), 10, 10, del, false).is_err());
    assert!(register_spanning_variant(ContigId(1), u32::MAX - 5, u32::MAX, del, false).is_err());
}

// ---------------------------------------------------------------- Detached columns

#[test]
fn detached_column_rank_lookup_and_wire_round_trip() {
    let o1 = cell_offset(0, LocalSubjectId(5)).unwrap();
    let o2 = cell_offset(3, LocalSubjectId(7)).unwrap();
    assert_eq!(o2, (3 << 16) | 7);
    assert!(cell_offset(65_536, LocalSubjectId(0)).is_none());
    let col = DetachedColumn::from_cells(
        FieldId::GQ,
        DetachedColumnKind::Gq,
        1,
        win(2),
        SubjectStripeId(9),
        &[
            (o2, ColumnValue::U8(40)),
            (o1, ColumnValue::U8(10)),
            (o2, ColumnValue::U8(45)),
        ],
    )
    .unwrap();
    assert_eq!(col.get(o1), Some(ColumnValue::U8(10)));
    assert_eq!(
        col.get(o2),
        Some(ColumnValue::U8(45)),
        "later duplicate wins"
    );
    assert_eq!(col.get(o1 + 1), None);
    assert_eq!(col.coverage().cardinality(), 2);
    let back = DetachedColumn::decode(&col.encode().unwrap()).unwrap();
    assert_eq!(back, col);

    let vaf = DetachedColumn::from_cells(
        FieldId::VAF,
        DetachedColumnKind::Vaf,
        1,
        win(2),
        SubjectStripeId(9),
        &[(1, ColumnValue::F32(0.25)), (9, ColumnValue::F32(0.5))],
    )
    .unwrap();
    assert_eq!(DetachedColumn::decode(&vaf.encode().unwrap()).unwrap(), vaf);
    let filter = DetachedColumn::new(
        FieldId::FILTER,
        DetachedColumnKind::Filter,
        1,
        win(2),
        SubjectStripeId(9),
        Bitmap::of(&[4]),
        ColumnValues::Bytes(vec![b"LowQual".to_vec()]),
    )
    .unwrap();
    assert_eq!(filter.get(4), Some(ColumnValue::Bytes(b"LowQual")));
    assert_eq!(
        DetachedColumn::decode(&filter.encode().unwrap()).unwrap(),
        filter
    );

    let mismatch = DetachedColumn::new(
        FieldId::DP,
        DetachedColumnKind::Dp,
        1,
        win(2),
        SubjectStripeId(9),
        Bitmap::of(&[1, 2]),
        ColumnValues::U32(vec![3]),
    );
    assert!(mismatch.is_err());
    let wrong_type = DetachedColumn::new(
        FieldId::DP,
        DetachedColumnKind::Dp,
        1,
        win(2),
        SubjectStripeId(9),
        Bitmap::of(&[1]),
        ColumnValues::U8(vec![3]),
    );
    assert!(wrong_type.is_err());
}

#[test]
fn detached_column_store_zero_copy_generation_swaps() {
    let mut store = DetachedColumnStore::new();
    let make = |generation: u64, value: u8| {
        DetachedColumn::from_cells(
            FieldId::GQ,
            DetachedColumnKind::Gq,
            generation,
            win(3),
            SubjectStripeId(1),
            &[(7, ColumnValue::U8(value))],
        )
        .unwrap()
    };
    assert!(store.swap(make(1, 10)).unwrap().is_none());
    let reader_snapshot = store.get(win(3), SubjectStripeId(1), FieldId::GQ).unwrap();
    let previous = store.swap(make(2, 20)).unwrap().unwrap();
    assert!(Arc::ptr_eq(&previous, &reader_snapshot));
    assert_eq!(
        reader_snapshot.get(7),
        Some(ColumnValue::U8(10)),
        "old readers unaffected"
    );
    let current = store.get(win(3), SubjectStripeId(1), FieldId::GQ).unwrap();
    assert_eq!(current.get(7), Some(ColumnValue::U8(20)));
    assert!(matches!(
        store.swap(make(2, 30)),
        Err(CoreError::CasConflict { .. })
    ));
    assert_eq!(store.len(), 1);

    let f1 = store.allocate_field_id().unwrap();
    let f2 = store.allocate_field_id().unwrap();
    assert_eq!(f1, FIRST_CUSTOM_FIELD_ID);
    assert!(f2 > f1);
    assert!(
        store
            .remove(win(3), SubjectStripeId(1), FieldId::GQ)
            .is_some()
    );
    assert!(store.is_empty());
}

#[test]
fn rank_cell_overlay_lookup_merge_and_round_trip() {
    let overlay = RankCellOverlay::from_cells(
        FieldId::LPL,
        3,
        vec![(100, vec![1, 2]), (5, vec![9]), (100, vec![7])],
    );
    assert_eq!(overlay.len(), 2);
    assert_eq!(overlay.lookup(5), Some(&[9_u8][..]));
    assert_eq!(overlay.lookup(100), Some(&[7_u8][..]));
    assert_eq!(overlay.lookup(6), None);
    let base = [0_u8, 0, 0];
    assert_eq!(overlay.resolve(6, &base), &base);
    assert_eq!(overlay.resolve(5, &base), &[9]);
    let newer = RankCellOverlay::from_cells(FieldId::LPL, 4, vec![(5, vec![1]), (200, vec![2])]);
    let merged = overlay.merged_with(&newer);
    assert_eq!(merged.generation, 4);
    assert_eq!(merged.lookup(5), Some(&[1_u8][..]));
    assert_eq!(merged.lookup(100), Some(&[7_u8][..]));
    assert_eq!(merged.lookup(200), Some(&[2_u8][..]));
    let back = RankCellOverlay::decode(&merged.encode().unwrap()).unwrap();
    assert_eq!(back, merged);
    let mut bad = merged.encode().unwrap();
    let last = bad.len() - 1;
    bad[last] ^= 1;
    assert!(RankCellOverlay::decode(&bad).is_err());
}

// ---------------------------------------------------------------- Annotation table

#[test]
fn annotation_consequence_pushdown_and_column_swaps() {
    use ConsequenceClass::{LossOfFunction, Missense, Splice, Synonymous};
    let mut table = AlleleAnnotationTable::new(win(4));
    let uid_a = uid(1, 4 * 65_536 + 1, b"G");
    let uid_b = uid(1, 4 * 65_536 + 2, b"T");
    let uid_c = uid(1, 4 * 65_536 + 3, b"C");
    let uid_d = uid(1, 4 * 65_536 + 4, b"G");
    assert_eq!(table.insert_allele(uid_a, &[Missense]).unwrap(), 0);
    assert_eq!(table.insert_allele(uid_b, &[Missense, Splice]).unwrap(), 1);
    assert_eq!(table.insert_allele(uid_c, &[LossOfFunction]).unwrap(), 2);
    assert_eq!(table.insert_allele(uid_d, &[Synonymous]).unwrap(), 3);
    assert_eq!(
        table.insert_allele(uid_a, &[Splice]).unwrap(),
        0,
        "re-insert merges"
    );
    assert_eq!(table.len(), 4);

    assert_eq!(table.query_by_consequence(Missense), vec![uid_a, uid_b]);
    assert_eq!(
        table.query_by_consequences_or(&[LossOfFunction, Synonymous]),
        vec![uid_c, uid_d]
    );
    assert_eq!(
        table.query_by_consequences_and(&[Missense, Splice]),
        vec![uid_a, uid_b]
    );
    assert_eq!(table.query_by_consequences_and(&[]), Vec::new());
    assert_eq!(
        table.query_by_consequence(ConsequenceClass::RepeatExpansion),
        Vec::new()
    );
    assert_eq!(table.consequence_bitmap(Splice).cardinality(), 2);
    assert!(table.consequences(0).unwrap().contains(Splice));

    let gene = FieldId(FieldId::ANNOTATION_BASE.0 + 1);
    let values = vec![
        "MUC1".to_owned(),
        "MUC1".to_owned(),
        "BRCA2".to_owned(),
        "TP53".to_owned(),
    ];
    assert!(table.swap_column(gene, values).unwrap().is_none());
    let previous = table
        .swap_column(gene, vec!["A".into(), "B".into(), "C".into(), "D".into()])
        .unwrap();
    assert_eq!(previous.unwrap()[2], "BRCA2");
    assert_eq!(table.column_value(gene, 3), Some("D"));
    assert_eq!(table.column(gene).unwrap().generation, 2);
    assert!(table.swap_column(gene, vec!["x".into()]).is_err());
    assert!(
        table
            .swap_column(FieldId::GQ, vec![String::new(); 4])
            .is_err()
    );

    let uid_e = uid(1, 4 * 65_536 + 5, b"A");
    table
        .insert_allele(uid_e, &[ConsequenceClass::Structural])
        .unwrap();
    assert_eq!(
        table.column_value(gene, 4),
        Some(""),
        "new rows extend columns"
    );

    let bytes = table.encode().unwrap();
    let back = AlleleAnnotationTable::decode(&bytes).unwrap();
    assert_eq!(back, table);
    assert_eq!(back.row_id(&uid_c), Some(2));
    assert_eq!(back.allele_uid(4), Some(uid_e));
    let mut corrupt = bytes;
    corrupt[20] ^= 0x10;
    assert!(matches!(
        AlleleAnnotationTable::decode(&corrupt),
        Err(CoreError::ChecksumMismatch { .. })
    ));
}

#[test]
fn detached_column_methylation_and_custom_bytes_round_trip() {
    for (kind, field) in [
        (DetachedColumnKind::M5mC, FieldId::M5MC),
        (DetachedColumnKind::M5hmC, FieldId::M5HMC),
    ] {
        assert_eq!(kind.default_field_id(), Some(field));
        let col = DetachedColumn::from_cells(
            field,
            kind,
            1,
            win(0),
            SubjectStripeId(0),
            &[(10, ColumnValue::U8(220)), (40, ColumnValue::U8(15))],
        )
        .unwrap();
        let back = DetachedColumn::decode(&col.encode().unwrap()).unwrap();
        assert_eq!(back, col);
        assert_eq!(back.get(10), Some(ColumnValue::U8(220)));
    }
    assert_eq!(DetachedColumnKind::CustomBytes.default_field_id(), None);
    let custom = DetachedColumn::from_cells(
        FIRST_CUSTOM_FIELD_ID,
        DetachedColumnKind::CustomBytes,
        1,
        win(0),
        SubjectStripeId(0),
        &[(5, ColumnValue::Bytes(b"payload"))],
    )
    .unwrap();
    assert_eq!(
        DetachedColumn::decode(&custom.encode().unwrap()).unwrap(),
        custom
    );
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn callability_plane_matches_naive_per_base_array(
        // Per-subject non-overlapping segments across 16_384 bp (4 sub-blocks of 4 kb).
        subject_runs in proptest::collection::vec(
            proptest::collection::vec((1_u16..3000, 0_u8..4), 1..8),
            1..=12,
        ),
        probes in proptest::collection::vec(0_u32..16_384, 1..24),
    ) {
        let w = win(3);
        let ws = w.start_pos_0based() as u32;
        let n_subj = subject_runs.len() as u32;
        let active = Bitmap::from_range(0..n_subj);
        let mut naive = vec![vec![CallabilityBand::Band0Uncallable; 16_384]; subject_runs.len()];
        let mut intervals = Vec::new();
        for (s_idx, runs) in subject_runs.iter().enumerate() {
            let mut cursor = 0_u32;
            for &(len, band_bits) in runs {
                if cursor >= 16_384 {
                    break;
                }
                let end = (cursor + u32::from(len)).min(16_384);
                let band = CallabilityBand::from_bits(band_bits);
                if band != CallabilityBand::Band0Uncallable {
                    intervals.push(BandInterval {
                        local: LocalSubjectId(s_idx as u16),
                        start_0based: ws + cursor,
                        end_0based_excl: ws + end,
                        band,
                    });
                    for slot in &mut naive[s_idx][cursor as usize..end as usize] {
                        *slot = band;
                    }
                }
                cursor = end;
            }
        }

        let plane = CallabilityPlane::build(w, &active, &intervals).unwrap();
        let mut writer = WireWriter::new();
        plane.encode_into(&mut writer).unwrap();
        let decoded = CallabilityPlane::decode_from(&mut WireCursor::new(writer.as_slice())).unwrap();
        prop_assert_eq!(&decoded, &plane);

        // Probe sub-block boundaries (0, 4095, 4096, 8192, 12288) plus random positions.
        let mut check_offsets = vec![0_u32, 4095, 4096, 8191, 8192, 12288, 16383];
        check_offsets.extend(probes);
        for off in check_offsets {
            let pos = ws + off;
            for min_band in [
                CallabilityBand::Band0Uncallable,
                CallabilityBand::Band1Low,
                CallabilityBand::Band2Medium,
                CallabilityBand::Band3HighPass,
            ] {
                let mask = decoded.ref_pass_mask(pos, min_band).unwrap();
                for (s_idx, row) in naive.iter().enumerate() {
                    let expected = row[off as usize].meets(min_band);
                    prop_assert_eq!(mask.contains(LocalSubjectId(s_idx as u16)), expected);
                }
            }
        }
    }
}
