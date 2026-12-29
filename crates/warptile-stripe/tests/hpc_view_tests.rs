//! Parity & integration tests for canonical `ConsequenceClass`, single-framed `DetachedColumn`,
//! full-stripe register-fused `evaluate_stripe_cascade_counts` vs. `evaluate_stripe_cascade`,
//! `rayon` parallel cohort counts, `SpanningDeletionPlane`, `WitnessPlane` `allele_idx` framing,
//! slim `COITree<u32, u32>`, and zero-copy `SuperTileView<Bytes>` over `32,768`-allele tiles.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_possible_truncation
)]

use std::any::TypeId;

use bytes::Bytes;
use proptest::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::wire::{MAGIC_COLUMN_V1, WireWriter};
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, CallabilityBand, ContigId, ContigPloidyKind,
    CoordSystemDigest, FieldId, LocalSubjectId, LocusAnchor, ModalitySlot, ParIntervals,
    PloidyException, PrecedenceOrder, STRIPE_WIDTH, SpanningDeletionInterval, SubjectStripeId,
    SubthresholdWitness, SuperTileId, VariantClass, WindowId,
};
use warptile_stripe::{
    BandInterval, BoundaryIndex, CallabilityPlane, CascadeConfig, ColumnValue,
    ConsequenceClass as StripeConsequenceClass, ConsequenceSet as StripeConsequenceSet,
    DetachedColumn, DetachedColumnKind, KaryotypeMasks, LocusQuery, ModalityCallabilityInputs,
    ModalitySection, PloidyExceptionEntry, STRIPE_WORDS, SitePlane, SomaticPlane,
    SpanningDeletionBuilder, StarEntry, StripeBitset, StripeCascadeBenchUnit, SuperTile,
    SuperTileBuilder, SuperTileView, TargetedResolution, WitnessEntry, evaluate_stripe_cascade,
    evaluate_stripe_cascade_bitsets, evaluate_stripe_cascade_counts, register_spanning_variant,
};

fn make_uid(coord: CoordSystemDigest, contig: u16, pos: u32, alt: &[u8]) -> AlleleUid {
    AlleleUid::compute(
        coord,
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

#[test]
fn canonical_consequence_types_are_identical_to_warptile_core() {
    assert_eq!(
        TypeId::of::<StripeConsequenceClass>(),
        TypeId::of::<warptile_core::ConsequenceClass>()
    );
    assert_eq!(
        TypeId::of::<StripeConsequenceSet>(),
        TypeId::of::<warptile_core::ConsequenceSet>()
    );
    let set = StripeConsequenceSet::of(&[
        StripeConsequenceClass::Missense,
        StripeConsequenceClass::LossOfFunction,
    ]);
    assert!(set.contains(warptile_core::ConsequenceClass::Missense));
    assert_eq!(
        StripeConsequenceClass::LossOfFunction.as_str(),
        "loss_of_function"
    );
}

#[test]
fn detached_column_frames_magic_once_and_rejects_double_framing() {
    let win = WindowId {
        contig: ContigId(1),
        window_idx: 7,
    };
    let col = DetachedColumn::from_cells(
        FieldId::M5MC,
        DetachedColumnKind::M5mC,
        3,
        win,
        SubjectStripeId(2),
        &[(12, ColumnValue::U8(200)), (99, ColumnValue::U8(42))],
    )
    .unwrap();
    let encoded = col.encode().unwrap();
    assert!(DetachedColumn::is_framed(&encoded));
    assert_eq!(&encoded[..8], &MAGIC_COLUMN_V1);
    assert_ne!(&encoded[8..16], &MAGIC_COLUMN_V1);
    assert_ne!(&encoded[16..24], &MAGIC_COLUMN_V1);
    assert_eq!(DetachedColumn::decode(&encoded).unwrap(), col);

    // Simulate catalog double-framing: MAGIC_COLUMN_V1 | u64_len | encoded | crc32
    let mut double_framed = WireWriter::new();
    double_framed.write_raw(&MAGIC_COLUMN_V1);
    double_framed.write_u64(encoded.len() as u64);
    double_framed.write_raw(&encoded);
    let crc = double_framed.crc32();
    double_framed.write_u32(crc);
    let bad_bytes = double_framed.into_bytes();
    assert!(!DetachedColumn::is_framed(&bad_bytes));
    let err = DetachedColumn::decode(&bad_bytes).unwrap_err();
    assert!(err.to_string().contains("double-framed"));
}

#[test]
fn slim_boundary_coitree_refs_match_owned_queries() {
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let del_a = make_uid(coord, 1, 65_500, b"*");
    let del_b = make_uid(coord, 1, 65_520, b"G");
    let mut regs = register_spanning_variant(ContigId(1), 65_500, 131_200, del_a, true).unwrap();
    regs.extend(register_spanning_variant(ContigId(1), 65_520, 65_600, del_b, false).unwrap());
    let win1 = WindowId {
        contig: ContigId(1),
        window_idx: 1,
    };
    let idx = BoundaryIndex::from_registrations(win1, regs).unwrap();
    let owned = idx.query_point(65_550);
    let borrowed_hits: Vec<_> = idx.query_point_refs(65_550).into_iter().copied().collect();
    assert_eq!(owned.len(), 2);
    assert_eq!(owned, borrowed_hits);
}

#[test]
fn bench_unit_1t_and_rayon_parallel_produce_identical_totals() {
    for mods in [1_u8, 4, 8] {
        let unit = StripeCascadeBenchUnit::synthetic(0xABCD_0000 + u64::from(mods), mods, 30);
        let full = unit.run_once_with_concordance().unwrap();
        let bitsets = unit.run_once().unwrap();
        let counts = unit.run_once_counts().unwrap();
        assert_eq!(counts, full.counts());
        assert_eq!(counts, bitsets.counts());
        assert_eq!(bitsets.concordance_matrix, Vec::new());
        if mods >= 2 {
            assert_eq!(
                full.concordance_matrix.len(),
                usize::from(mods) * usize::from(mods - 1) / 2
            );
        }

        let seq = unit.run_cohort_counts(128).unwrap();
        let par = unit.run_cohort_counts_parallel(128).unwrap();
        let legacy = unit.run_cohort(128).unwrap();
        assert_eq!(seq, par);
        assert_eq!(seq, legacy);
        assert_eq!(seq.stripe_evaluations, 128);
        assert_eq!(seq.ac.0, 128 * counts.ac);
        assert_eq!(seq.an_non_star.0, 128 * counts.an_non_star);
        assert_eq!(seq.callable_subjects.0, 128 * counts.callable_subjects);
    }
}

fn pseudo_bitset(seed: u64, density_mask: u64) -> StripeBitset {
    let mut words = [0_u64; STRIPE_WORDS];
    let mut z = seed ^ 0x9E37_79B9_7F4A_7C15;
    for w in &mut words {
        z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut x = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        *w = (x ^ (x >> 31)) & density_mask;
    }
    StripeBitset::from_words(words)
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    #[test]
    fn fused_counts_match_full_cascade_across_full_65536_subject_stripe(
        seed in any::<u64>(),
        kind_idx in 0_u8..4,
        pos_in_par in any::<bool>(),
        include_xo_in_par in any::<bool>(),
        with_ploidy_exc in any::<bool>(),
        mod_count in 1_usize..=8,
        qc_bits in any::<u8>(),
        locus_mask_bits in any::<u8>(),
        probed_bits in any::<u8>(),
    ) {
        let kind = match kind_idx {
            0 => ContigPloidyKind::Autosome,
            1 => ContigPloidyKind::ChrX,
            2 => ContigPloidyKind::ChrY,
            _ => ContigPloidyKind::Mitochondrial,
        };
        let pos = if pos_in_par { 150_000 } else { 42_000_000 };
        let precedence = PrecedenceOrder::default_for_class(VariantClass::Snv);
        let mut cfg = CascadeConfig::autosomal(precedence, pos);
        cfg.contig_ploidy_kind = kind;
        cfg.par = ParIntervals::grch38();
        cfg.cohort_mask = pseudo_bitset(seed ^ 1, u64::MAX);
        cfg.karyotypes = KaryotypeMasks {
            xx: pseudo_bitset(seed ^ 2, 0x5555_5555_5555_5555),
            xy: pseudo_bitset(seed ^ 3, 0xAAAA_AAAA_AAAA_AAAA),
            xo: if include_xo_in_par {
                pseudo_bitset(seed ^ 4, 0x0101_0101_0101_0101)
            } else {
                StripeBitset::new()
            },
            xxy: pseudo_bitset(seed ^ 5, 0x0010_0010_0010_0010),
            xyy: pseudo_bitset(seed ^ 6, 0x0001_0001_0001_0001),
        };

        let mut inputs = Vec::with_capacity(mod_count);
        for (idx, &slot) in precedence.0.iter().take(mod_count).enumerate() {
            let s = seed.wrapping_add((idx as u64 + 1) * 0x1000_0003);
            let mut m = ModalityCallabilityInputs::new(slot);
            m.tech_mappability_and_site_pass = (qc_bits >> idx) & 1 != 0;
            m.assay_scope_mask = pseudo_bitset(s ^ 0x11, u64::MAX);
            m.sample_ref_pass_mask = pseudo_bitset(s ^ 0x22, u64::MAX);
            if (locus_mask_bits >> idx) & 1 != 0 {
                m.locus_pass_mask = Some(pseudo_bitset(s ^ 0x33, u64::MAX));
            }
            if slot.is_targeted() && ((probed_bits >> idx) & 1 != 0) {
                m.is_targeted_resolution_pass = Some(pseudo_bitset(s ^ 0x44, u64::MAX));
            }
            m.het_carriers = pseudo_bitset(s ^ 0x55, 0x0F0F_0F0F_0F0F_0F0F);
            m.hom_alt_carriers = pseudo_bitset(s ^ 0x66, 0x0303_0303_0303_0303);
            m.star_het = pseudo_bitset(s ^ 0x77, 0x0111_0111_0111_0111);
            m.star_hom = pseudo_bitset(s ^ 0x88, 0x0011_0011_0011_0011);
            if with_ploidy_exc {
                m.ploidy_zero = pseudo_bitset(s ^ 0x99, 0x0001_0000_0001_0000);
                m.ploidy_haploid = pseudo_bitset(s ^ 0xAA, 0x0000_0010_0000_0010);
                m.ploidy_diploid = pseudo_bitset(s ^ 0xBB, 0x0000_0100_0000_0100);
            }
            inputs.push(m);
        }

        let counts = evaluate_stripe_cascade_counts(&cfg, &inputs).unwrap();
        let bitsets = evaluate_stripe_cascade_bitsets(&cfg, &inputs).unwrap();
        let full = evaluate_stripe_cascade(&cfg, &inputs).unwrap();

        prop_assert_eq!(counts, full.counts());
        prop_assert_eq!(counts, bitsets.counts());
        prop_assert_eq!(counts.an_non_star + counts.star_ac, counts.an_total_with_star);
        prop_assert!(counts.ac <= counts.an_non_star);
        prop_assert_eq!(bitsets.claimed_by_modality, full.claimed_by_modality);
        prop_assert_eq!(bitsets.effective_het_carriers, full.effective_het_carriers);
        prop_assert_eq!(bitsets.effective_hom_carriers, full.effective_hom_carriers);
        prop_assert_eq!(bitsets.effective_star_carriers, full.effective_star_carriers);
    }
}

fn build_test_sdp(
    win: WindowId,
    ws: u32,
    origin_allele: AlleleUid,
) -> warptile_stripe::SpanningDeletionPlane {
    let mut sdp_builder = SpanningDeletionBuilder::new(win);
    for (subj, end_off, is_hom) in [(10_u16, 9_500_u32, false), (11_u16, 600_u32, true)] {
        sdp_builder
            .add_interval(
                LocalSubjectId(subj),
                &SpanningDeletionInterval {
                    contig: ContigId(1),
                    start_0based: ws + 400,
                    end_0based_excl: ws + end_off,
                    is_hom,
                    origin_allele,
                    called_ploidy: None,
                },
            )
            .unwrap();
    }
    sdp_builder.build().unwrap()
}

fn build_multi_section_view_fixture() -> (SuperTile, [AlleleUid; 3], CoordSystemDigest, u32) {
    let win = WindowId {
        contig: ContigId(1),
        window_idx: 5,
    };
    let ws = win.start_pos_0based() as u32;
    let we = win.end_pos_0based() as u32;
    let coord = CoordSystemDigest::from_descriptor("GRCh38.p14");
    let uid_late = make_uid(coord, 1, ws + 9_000, b"T");
    let uid_early_a = make_uid(coord, 1, ws + 500, b"C");
    let uid_early_b = make_uid(coord, 1, ws + 500, b"G");

    let mut builder = SuperTileBuilder::new(SuperTileId {
        window: win,
        stripe_group: 0,
    });
    let idx_late = builder.add_allele(uid_late, ws + 9_000).unwrap();
    let idx_early_a = builder.add_allele(uid_early_a, ws + 500).unwrap();
    let idx_early_b = builder.add_allele(uid_early_b, ws + 500).unwrap();

    let bands: Vec<BandInterval> = (0..2_000_u16)
        .map(|i| BandInterval {
            local: LocalSubjectId(i),
            start_0based: ws,
            end_0based_excl: we,
            band: CallabilityBand::Band3HighPass,
        })
        .collect();
    let callability = CallabilityPlane::build(win, &Bitmap::from_range(0..2_000), &bands).unwrap();
    let sdp = build_test_sdp(win, ws, uid_early_a);
    let mut hifi = ModalitySection::new(SubjectStripeId(0), ModalitySlot::HiFiWgs, callability)
        .with_spanning_deletions(sdp);
    let common = Bitmap::from_range(100..750);
    hifi.sites.push(
        SitePlane::new(
            idx_early_b,
            common.clone(),
            Bitmap::from_range(100..150),
            common.clone(),
            common,
            Vec::new(),
        )
        .unwrap(),
    );
    hifi.sites.push(
        SitePlane::new(
            idx_late,
            Bitmap::of(&[1, 25, 999]),
            Bitmap::of(&[25]),
            Bitmap::new(),
            Bitmap::of(&[1, 25, 999]),
            vec![4, 12, 15],
        )
        .unwrap(),
    );
    hifi.sites.push(
        SitePlane::new(
            idx_early_a,
            Bitmap::of(&[7, 8]),
            Bitmap::new(),
            Bitmap::new(),
            Bitmap::of(&[7, 8]),
            Vec::new(),
        )
        .unwrap(),
    );
    hifi.ploidy.push(PloidyExceptionEntry {
        local: LocalSubjectId(1_999),
        start_0based: ws,
        end_0based_excl: ws + 10_000,
        exception: PloidyException::Haploid,
    });
    for subj in 20..50_u16 {
        hifi.witnesses.push(WitnessEntry {
            local: LocalSubjectId(subj),
            witness: SubthresholdWitness {
                allele_uid: uid_early_a,
                contig: ContigId(1),
                pos_0based: ws + 500,
                ad_alt: 3,
                dp: 40,
                vaf_bps: 750,
            },
        });
    }
    builder.add_section(hifi, &AssayScope::FullGenome).unwrap();
    add_secondary_sections(&mut builder, win, ws, we, idx_early_a, idx_early_b);
    (
        builder.build().unwrap(),
        [uid_late, uid_early_a, uid_early_b],
        coord,
        ws,
    )
}

fn add_secondary_sections(
    builder: &mut SuperTileBuilder,
    win: WindowId,
    ws: u32,
    we: u32,
    idx_early_a: u32,
    idx_early_b: u32,
) {
    let mut amp = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::TargetedAmplicon,
        CallabilityPlane::build(
            win,
            &Bitmap::from_range(1_800..2_200),
            &(1_800..2_200_u16)
                .map(|i| BandInterval {
                    local: LocalSubjectId(i),
                    start_0based: ws,
                    end_0based_excl: we,
                    band: CallabilityBand::Band3HighPass,
                })
                .collect::<Vec<_>>(),
        )
        .unwrap(),
    );
    amp.targeted.push(TargetedResolution {
        pos_0based: ws + 500,
        resolved: Bitmap::from_range(1_900..2_150),
    });
    amp.sites.push(
        SitePlane::new(
            idx_early_b,
            Bitmap::of(&[2_050, 2_100]),
            Bitmap::of(&[2_100]),
            Bitmap::new(),
            Bitmap::of(&[2_050, 2_100]),
            Vec::new(),
        )
        .unwrap(),
    );
    amp.stars.push(StarEntry {
        pos_0based: ws + 500,
        star_het: Bitmap::of(&[2_120]),
        star_hom: Bitmap::new(),
    });
    builder.add_section(amp, &AssayScope::FullGenome).unwrap();

    let mut s3 = ModalitySection::new(
        SubjectStripeId(3),
        ModalitySlot::SrsWgs,
        CallabilityPlane::empty(win),
    );
    s3.site_qc_fail = Bitmap::of(&[500]);
    builder.add_section(s3, &AssayScope::FullGenome).unwrap();
    builder
        .add_somatic(
            SomaticPlane::new(
                SubjectStripeId(0),
                ModalitySlot::HiFiWgs,
                idx_early_a,
                vec![(
                    LocalSubjectId(55),
                    warptile_core::LogMicroVaf::from_fraction(0.05),
                )],
            )
            .unwrap(),
        )
        .unwrap();
}

#[test]
fn supertile_view_zero_copy_matches_supertile_with_spanning_del_and_compact_witnesses() {
    let (tile, [uid_late, uid_early_a, uid_early_b], coord, ws) =
        build_multi_section_view_fixture();
    assert_eq!(tile.allele_soa().shared_coord, Some(coord));
    assert_eq!(tile.alleles_at_pos(ws + 500).len(), 2);

    let wire = Bytes::from(tile.encode_wire().unwrap());
    let decoded_tile = SuperTile::decode_wire(&wire).unwrap();
    assert_eq!(decoded_tile, tile);

    let view = SuperTileView::open(wire.clone()).unwrap();
    let trusted = SuperTileView::open_trusted(wire).unwrap();
    assert_eq!(view.shared_coord_system(), Some(coord));
    assert_eq!(trusted.allele_count(), 3);
    assert_eq!(view.alleles_at_pos(ws + 500).unwrap().len(), 2);
    assert_eq!(view.allele_index(&uid_late), Some(0));
    assert_eq!(view.allele_index(&uid_early_a), Some(1));
    assert_eq!(view.allele_index(&uid_early_b), Some(2));
    assert!(
        view.section_bytes(SubjectStripeId(0), ModalitySlot::HiFiWgs)
            .is_some()
    );
    assert_eq!(
        view.decode_section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
            .unwrap()
            .as_ref(),
        tile.section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
    );

    let cfg = CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), 0);
    let mut mvcc = StripeBitset::full();
    mvcc.clear(LocalSubjectId(100));

    for uid in [uid_late, uid_early_a, uid_early_b] {
        for stripe in [SubjectStripeId(0), SubjectStripeId(3)] {
            for mask in [None, Some(&mvcc)] {
                let q = LocusQuery {
                    stripe,
                    allele_uid: uid,
                    min_band: CallabilityBand::Band3HighPass,
                    active_mask: mask,
                };
                assert_eq!(
                    view.query_locus_an(&q, &cfg).unwrap(),
                    tile.query_locus_an(&q, &cfg).unwrap()
                );
                assert_eq!(
                    view.query_locus_an_with_concordance(&q, &cfg).unwrap(),
                    tile.query_locus_an_with_concordance(&q, &cfg).unwrap()
                );
                let got_cnt = view.query_locus_counts(&q, &cfg).unwrap();
                assert_eq!(got_cnt, tile.query_locus_counts(&q, &cfg).unwrap());
                assert_eq!(got_cnt, view.query_locus_an(&q, &cfg).unwrap().counts());
            }
        }
    }
}

#[test]
fn supertile_32k_alleles_o1_build_and_zero_copy_view_lookup() {
    let win = WindowId {
        contig: ContigId(2),
        window_idx: 0,
    };
    let tile_id = SuperTileId {
        window: win,
        stripe_group: 0,
    };
    let coord = CoordSystemDigest::from_descriptor("GRCh38.p14");
    let allele_total: u32 = 32_768;

    let mut builder = SuperTileBuilder::with_allele_capacity(tile_id, allele_total as usize);
    let mut section = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::HiFiWgs,
        CallabilityPlane::build(
            win,
            &Bitmap::from_range(0..4_096),
            &(0..4_096_u16)
                .map(|i| BandInterval {
                    local: LocalSubjectId(i),
                    start_0based: 0,
                    end_0based_excl: STRIPE_WIDTH,
                    band: CallabilityBand::Band3HighPass,
                })
                .collect::<Vec<_>>(),
        )
        .unwrap(),
    );

    let mut target_uid = None;
    for i in 0..allele_total {
        let pos = i * 2;
        let alt: &[u8] = match i % 3 {
            0 => b"C",
            1 => b"G",
            _ => b"T",
        };
        let uid = make_uid(coord, 2, pos, alt);
        let idx = builder.add_allele(uid, pos).unwrap();
        let carrier = i % 4_096;
        section.sites.push(
            SitePlane::new(
                idx,
                Bitmap::of(&[carrier]),
                Bitmap::new(),
                Bitmap::new(),
                Bitmap::of(&[carrier]),
                Vec::new(),
            )
            .unwrap(),
        );
        if i == 21_345 {
            target_uid = Some(uid);
        }
    }
    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();

    let tile = builder.build().unwrap();
    let bytes = Bytes::from(tile.encode_wire().unwrap());
    let decoded = SuperTile::decode_wire(&bytes).unwrap();
    assert_eq!(decoded.alleles().len(), allele_total as usize);

    let view = SuperTileView::open_trusted(bytes).unwrap();
    let probe = target_uid.unwrap();
    assert_eq!(view.allele_index(&probe), Some(21_345));

    let q = LocusQuery {
        stripe: SubjectStripeId(0),
        allele_uid: probe,
        min_band: CallabilityBand::Band3HighPass,
        active_mask: None,
    };
    let cfg = CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), 0);
    let counts = view.query_locus_counts(&q, &cfg).unwrap();
    assert_eq!(counts.callable_subjects, 4_096);
    assert_eq!(counts.an_non_star, 8_192);
    assert_eq!(counts.ac, 1);
    assert_eq!(counts, tile.query_locus_counts(&q, &cfg).unwrap());
}
