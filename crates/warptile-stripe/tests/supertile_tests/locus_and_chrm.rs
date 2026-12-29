use super::*;

#[test]
fn query_locus_an_respects_mvcc_masks_rare_stars_and_scope() {
    let fx = fixture(true, false);
    let cfg = snv_config();
    let query = LocusQuery {
        stripe: SubjectStripeId(0),
        allele_uid: fx.common,
        min_band: CallabilityBand::Band3HighPass,
        active_mask: None,
    };
    let mut live = StripeBitset::full();
    for id in 0..50_u16 {
        live.clear(LocalSubjectId(id));
    }
    let masked = fx
        .tile
        .query_locus_an(
            &LocusQuery {
                active_mask: Some(&live),
                ..query
            },
            &cfg,
        )
        .unwrap();
    assert_eq!(masked.callable_subjects, 1949);
    assert_eq!(masked.ac, 500 + 2 * 50);

    let rare = fx
        .tile
        .query_locus_an(
            &LocusQuery {
                allele_uid: fx.rare,
                ..query
            },
            &cfg,
        )
        .unwrap();
    assert_eq!(rare.ac, 4 + 2 - 1, "1999 is ZeroCopy, 1500 hom-alt");
    assert!(!rare.effective_het_carriers.contains(LocalSubjectId(1999)));
    assert_eq!(rare.star_ac, 1 + 2);
    assert_eq!(rare.an_non_star + rare.star_ac, rare.an_total_with_star);
    assert_eq!(
        rare.callable_subjects,
        1999 - 10 + 1,
        "carrier 3 is callable via its call"
    );

    let srs = fx
        .tile
        .query_locus_an(
            &LocusQuery {
                stripe: SubjectStripeId(1),
                ..query
            },
            &cfg,
        )
        .unwrap();
    assert_eq!(
        srs.callable_subjects, 2,
        "targeted panel gated by its resolution pass"
    );
    let outside = fx
        .tile
        .query_locus_an(
            &LocusQuery {
                stripe: SubjectStripeId(1),
                allele_uid: fx.rare,
                ..query
            },
            &cfg,
        )
        .unwrap();
    assert_eq!(outside.an_total_with_star, 0);
    assert!(matches!(
        fx.tile.query_locus_an(
            &LocusQuery {
                allele_uid: uid(WS + 1, b"C"),
                ..query
            },
            &cfg
        ),
        Err(CoreError::NotFound(_))
    ));
    assert!(
        fx.tile
            .query_locus_an(
                &LocusQuery {
                    stripe: SubjectStripeId(300),
                    ..query
                },
                &cfg
            )
            .is_err()
    );
}

#[test]
fn chrm_heteroplasmy_plane_round_trips_behind_header_flag() {
    let mt = WindowId {
        contig: ContigId(25),
        window_idx: 0,
    };
    let id = SuperTileId {
        window: mt,
        stripe_group: 1,
    };
    let mut b = SuperTileBuilder::new(id);
    let allele = uid(3242, b"G");
    let idx = b.add_allele(allele, 3242).unwrap();
    let stripe = SubjectStripeId(256);
    let mut section =
        ModalitySection::new(stripe, ModalitySlot::HiFiWgs, CallabilityPlane::empty(mt));
    section
        .sites
        .push(site(idx, Bitmap::of(&[7, 9]), Bitmap::of(&[9])));
    section.heteroplasmy.push(HeteroplasmyEntry {
        allele_idx: idx,
        local: LocalSubjectId(7),
        level: LogHeteroplasmy::from_fraction(0.15),
    });
    b.add_section(section, &AssayScope::FullGenome).unwrap();
    let tile = b.build().unwrap();
    let bytes = tile.encode_wire().unwrap();
    assert_eq!(
        SuperTileHeader::decode(&bytes).unwrap().flags,
        FLAG_HETEROPLASMY | FLAG_SECTION_SUBTOC
    );
    let back = SuperTile::decode_wire(&bytes).unwrap();
    let het = &back
        .section(stripe, ModalitySlot::HiFiWgs)
        .unwrap()
        .heteroplasmy;
    assert_eq!(het.len(), 1);
    assert!((het[0].level.to_fraction() - 0.15).abs() < 0.01);

    let mut wrong = SuperTileBuilder::new(id);
    let s = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::HiFiWgs,
        CallabilityPlane::empty(mt),
    );
    assert!(
        wrong.add_section(s, &AssayScope::FullGenome).is_err(),
        "stripe outside group"
    );
    assert!(wrong.add_allele(allele, 70_000).is_err());
}
