//! `.wtl` Super-Tile wire round-trip, sparse `AssayScope`, Common/Rare split, callability,
//! somatic isolation, `chrM` heteroplasmy, and `query_locus_an`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_possible_truncation
)]

use croaring::Bitmap;
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, CoreError,
    LocalSubjectId, LocusAnchor, LogHeteroplasmy, LogMicroVaf, ModalitySlot, PloidyException,
    PrecedenceOrder, SubjectStripeId, SubthresholdWitness, SuperTileId, VariantClass, WindowId,
};
use warptile_stripe::{
    BandInterval, BoundaryIndex, CallabilityPlane, CascadeConfig, FLAG_HETEROPLASMY,
    FLAG_SECTION_SUBTOC, FLAG_SOMATIC, HeteroplasmyEntry, LocusQuery, ModalitySection, PlaneKind,
    PloidyExceptionEntry, SitePlane, SomaticPlane, StarEntry, StripeBitset, SuperTile,
    SuperTileBuilder, SuperTileHeader, TargetedResolution, WTL_HEADER_LEN, WitnessEntry, gq_to_bin,
    register_spanning_variant,
};

const WIN_IDX: u32 = 10;
const WS: u32 = WIN_IDX * 65_536;

fn window() -> WindowId {
    WindowId {
        contig: ContigId(1),
        window_idx: WIN_IDX,
    }
}

fn tile_id() -> SuperTileId {
    SuperTileId {
        window: window(),
        stripe_group: 0,
    }
}

fn uid(pos: u32, alt: &[u8]) -> AlleleUid {
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38"),
        &LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: pos,
            ref_len: 1,
        },
        &AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        },
    )
}

/// Deterministic scattered subject set of size `n` inside `0..limit`.
fn scattered(n: u32, limit: u32, seed: u32) -> Bitmap {
    let mut out = Bitmap::new();
    let mut x = seed;
    while out.cardinality() < u64::from(n) {
        x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        out.add((x >> 8) % limit);
    }
    out
}

fn full_band_plane(active: u32) -> CallabilityPlane {
    let act = Bitmap::from_range(0..active);
    let iv = |i: u32, start: u32, end: u32, band: CallabilityBand| BandInterval {
        local: LocalSubjectId(i as u16),
        start_0based: start,
        end_0based_excl: end,
        band,
    };
    let mut intervals = Vec::new();
    for i in 0..active {
        if i < 10 {
            // Subjects 0..10 drop to Band1 over [WS + 150, WS + 250).
            intervals.push(iv(i, 0, WS + 150, CallabilityBand::Band3HighPass));
            intervals.push(iv(i, WS + 150, WS + 250, CallabilityBand::Band1Low));
            intervals.push(iv(i, WS + 250, u32::MAX, CallabilityBand::Band3HighPass));
        } else {
            intervals.push(iv(i, 0, u32::MAX, CallabilityBand::Band3HighPass));
        }
    }
    CallabilityPlane::build(window(), &act, &intervals).unwrap()
}

fn site(idx: u32, carriers: Bitmap, hom: Bitmap) -> SitePlane {
    let pass = carriers.clone();
    let phased = hom.clone();
    SitePlane::new(idx, carriers, hom, phased, pass, Vec::new()).unwrap()
}

struct Fixture {
    tile: SuperTile,
    common: AlleleUid,
    rare: AlleleUid,
}

fn fixture(with_somatic: bool, with_wes: bool) -> Fixture {
    let common = uid(WS + 100, b"G");
    let rare = uid(WS + 200, b"T");
    let mut b = SuperTileBuilder::new(tile_id());
    let del = uid(WS - 10, b"*");
    let regs = register_spanning_variant(ContigId(1), WS - 10, WS + 300, del, true).unwrap();
    b.set_boundary(BoundaryIndex::from_registrations(window(), regs).unwrap())
        .unwrap();
    let ci = b.add_allele(common, WS + 100).unwrap();
    let ri = b.add_allele(rare, WS + 200).unwrap();

    let mut hifi = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::HiFiWgs,
        full_band_plane(2000),
    );
    let carriers = Bitmap::from_range(0..600);
    hifi.sites
        .push(site(ci, carriers, Bitmap::from_range(0..100)));
    let rare_carriers = Bitmap::of(&[3, 50, 700, 1500, 1999]);
    let bins = vec![gq_to_bin(10), gq_to_bin(99), 0, 5, 15];
    hifi.sites.push(
        SitePlane::new(
            ri,
            rare_carriers.clone(),
            Bitmap::of(&[1500]),
            Bitmap::new(),
            rare_carriers,
            bins,
        )
        .unwrap(),
    );
    hifi.stars.push(StarEntry {
        pos_0based: WS + 200,
        star_het: Bitmap::of(&[800]),
        star_hom: Bitmap::of(&[801]),
    });
    hifi.ploidy.push(PloidyExceptionEntry {
        local: LocalSubjectId(1999),
        start_0based: WS,
        end_0based_excl: WS + 1000,
        exception: PloidyException::ZeroCopy,
    });
    hifi.witnesses.push(WitnessEntry {
        local: LocalSubjectId(4),
        witness: SubthresholdWitness {
            allele_uid: rare,
            contig: ContigId(1),
            pos_0based: WS + 200,
            ad_alt: 2,
            dp: 30,
            vaf_bps: 660,
        },
    });
    hifi.site_qc_fail = Bitmap::of(&[5000]);
    assert!(b.add_section(hifi, &AssayScope::FullGenome).unwrap());

    let mut srs = ModalitySection::new(
        SubjectStripeId(1),
        ModalitySlot::TargetedAmplicon,
        full_band_plane(100),
    );
    srs.targeted.push(TargetedResolution {
        pos_0based: WS + 100,
        resolved: Bitmap::of(&[1, 2]),
    });
    let partial = AssayScope::Intervals(vec![(ContigId(1), WS + 50, WS + 150)]);
    assert!(b.add_section(srs, &partial).unwrap());

    if with_wes {
        let wes = ModalitySection::new(
            SubjectStripeId(0),
            ModalitySlot::SrsWes,
            full_band_plane(2000),
        );
        let off_window =
            AssayScope::Intervals(vec![(ContigId(1), 0, 1000), (ContigId(2), WS, WS + 10)]);
        assert!(
            !b.add_section(wes, &off_window).unwrap(),
            "outside AssayScope writes nothing"
        );
    }
    if with_somatic {
        let plane = SomaticPlane::new(
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            ci,
            vec![
                (LocalSubjectId(1700), LogMicroVaf::from_fraction(0.002)),
                (LocalSubjectId(5), LogMicroVaf(200)),
            ],
        )
        .unwrap();
        b.add_somatic(plane).unwrap();
    }
    Fixture {
        tile: b.build().unwrap(),
        common,
        rare,
    }
}

#[test]
fn supertile_wire_round_trip_with_full_crc_verification() {
    let fx = fixture(true, true);
    let bytes = fx.tile.encode_wire().unwrap();
    let header = SuperTileHeader::decode(&bytes).unwrap();
    assert_eq!(header.flags, FLAG_SOMATIC | FLAG_SECTION_SUBTOC);
    assert_eq!(header.stripe_count, 2);
    assert_eq!(header.allele_count, 2);
    assert_eq!(header.boundary_surrogate_count, 1);
    assert_eq!(&bytes[32..WTL_HEADER_LEN], &[0_u8; 32]);
    let back = SuperTile::decode_wire(&bytes).unwrap();
    assert_eq!(back, fx.tile);
    assert_eq!(back.encode_wire().unwrap(), bytes, "deterministic encoding");
    assert_eq!(back.boundary().query_point(WS + 5).len(), 1);
    let hifi = back
        .section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
        .unwrap();
    assert_eq!(hifi.witnesses.len(), 1);
    assert_eq!(hifi.sites[1].gq_bins(), &[1, 15, 0, 5, 15]);

    let mut body = bytes.clone();
    body[WTL_HEADER_LEN + 3] ^= 0x01;
    assert!(matches!(
        SuperTile::decode_wire(&body),
        Err(CoreError::ChecksumMismatch { .. })
    ));
    let mut head = bytes.clone();
    head[12] ^= 0x01;
    assert!(matches!(
        SuperTile::decode_wire(&head),
        Err(CoreError::ChecksumMismatch { .. })
    ));
    let mut magic = bytes;
    magic[0] = b'X';
    assert!(matches!(
        SuperTile::decode_wire(&magic),
        Err(CoreError::InvalidMagic { .. })
    ));
}

#[test]
fn zero_bytes_written_outside_assay_scope() {
    let with = fixture(false, true).tile.encode_wire().unwrap();
    let without = fixture(false, false).tile.encode_wire().unwrap();
    assert_eq!(with, without);
    let tile = SuperTile::decode_wire(&with).unwrap();
    assert!(
        tile.section(SubjectStripeId(0), ModalitySlot::SrsWes)
            .is_none()
    );
    let srs = tile
        .section(SubjectStripeId(1), ModalitySlot::TargetedAmplicon)
        .unwrap();
    assert_eq!(srs.scope, vec![(WS + 50, WS + 150)]);
}

#[test]
fn common_rare_split_at_512_carriers() {
    assert_eq!(PlaneKind::classify(511), PlaneKind::Rare);
    assert_eq!(PlaneKind::classify(512), PlaneKind::Common);
    let at = site(0, Bitmap::from_range(0..512), Bitmap::new());
    let below = SitePlane::new(
        1,
        Bitmap::from_range(0..511),
        Bitmap::new(),
        Bitmap::new(),
        Bitmap::new(),
        vec![3; 511],
    )
    .unwrap();
    assert_eq!(at.kind(), PlaneKind::Common);
    assert_eq!(below.kind(), PlaneKind::Rare);
    let dropped = SitePlane::new(
        2,
        Bitmap::from_range(0..512),
        Bitmap::new(),
        Bitmap::new(),
        Bitmap::new(),
        vec![3; 512],
    )
    .unwrap();
    assert!(
        dropped.gq_bins().is_empty(),
        "common planes do not store GQ bins"
    );
    assert!(
        SitePlane::new(
            3,
            Bitmap::of(&[1]),
            Bitmap::of(&[2]),
            Bitmap::new(),
            Bitmap::new(),
            vec![]
        )
        .is_err()
    );

    let mut b = SuperTileBuilder::new(tile_id());
    let mut section = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::HiFiWgs,
        CallabilityPlane::empty(window()),
    );
    for (i, carriers) in [scattered(512, 65_536, 1), scattered(511, 65_536, 2)]
        .into_iter()
        .enumerate()
    {
        let idx = b
            .add_allele(uid(WS + i as u32, b"C"), WS + i as u32)
            .unwrap();
        section.sites.push(site(idx, carriers, Bitmap::new()));
    }
    b.add_section(section, &AssayScope::FullGenome).unwrap();
    let tile = SuperTile::decode_wire(&b.build().unwrap().encode_wire().unwrap()).unwrap();
    let census = tile.census();
    assert_eq!(
        (census.sections, census.common_sites, census.rare_sites),
        (1, 1, 1)
    );
}

#[test]
fn common_plane_picks_compact_ld_and_pbwt_encodings() {
    let dense = scattered(6000, 65_536, 77);
    let build = |copies: u32| {
        let mut b = SuperTileBuilder::new(tile_id());
        let mut section = ModalitySection::new(
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            CallabilityPlane::empty(window()),
        );
        for i in 0..copies {
            let idx = b.add_allele(uid(WS + i, b"G"), WS + i).unwrap();
            let mut carriers = dense.clone();
            carriers.add(60_000 + i);
            let plane = SitePlane::new(
                idx,
                carriers,
                Bitmap::new(),
                Bitmap::new(),
                Bitmap::new(),
                vec![],
            );
            section.sites.push(plane.unwrap());
        }
        b.add_section(section, &AssayScope::FullGenome).unwrap();
        b.build().unwrap()
    };
    let one = build(1).encode_wire().unwrap().len();
    let tile = build(40);
    let bytes = tile.encode_wire().unwrap();
    assert!(
        bytes.len() < one * 4,
        "near-identical common sites must encode as diffs ({} vs {one})",
        bytes.len()
    );
    assert_eq!(
        SuperTile::decode_wire(&bytes).unwrap(),
        tile,
        "spans a PBWT block reset"
    );
}

#[test]
fn callability_plane_bands_polarity_and_round_trip() {
    let plane = full_band_plane(2000);
    assert!(
        plane.blocks()[0].slice0.is_complement,
        "dense Band3 stored as complement"
    );
    assert!(plane.blocks()[0].slice0.stored.is_empty());
    assert_eq!(plane.blocks()[0].deltas.len(), 2);
    assert_eq!(
        plane.band_of(LocalSubjectId(3), WS + 149).unwrap(),
        CallabilityBand::Band3HighPass
    );
    assert_eq!(
        plane.band_of(LocalSubjectId(3), WS + 150).unwrap(),
        CallabilityBand::Band1Low
    );
    assert_eq!(
        plane.band_of(LocalSubjectId(3), WS + 250).unwrap(),
        CallabilityBand::Band3HighPass
    );
    assert_eq!(
        plane.band_of(LocalSubjectId(2500), WS + 1).unwrap(),
        CallabilityBand::Band0Uncallable
    );
    assert_eq!(
        plane
            .ref_pass_mask(WS + 200, CallabilityBand::Band3HighPass)
            .unwrap()
            .popcnt(),
        1990
    );
    assert_eq!(
        plane
            .ref_pass_mask(WS + 200, CallabilityBand::Band1Low)
            .unwrap()
            .popcnt(),
        2000
    );
    assert!(plane.slices_at(WS - 1).is_err());

    let gappy = CallabilityPlane::build(
        window(),
        &Bitmap::from_range(0..4),
        &[
            BandInterval {
                local: LocalSubjectId(0),
                start_0based: WS + 4096,
                end_0based_excl: WS + 9000,
                band: CallabilityBand::Band2Medium,
            },
            BandInterval {
                local: LocalSubjectId(1),
                start_0based: WS + 10,
                end_0based_excl: WS + 20,
                band: CallabilityBand::Band3HighPass,
            },
        ],
    )
    .unwrap();
    assert_eq!(
        gappy.band_of(LocalSubjectId(0), WS + 4096).unwrap(),
        CallabilityBand::Band2Medium
    );
    assert_eq!(
        gappy.band_of(LocalSubjectId(0), WS + 9000).unwrap(),
        CallabilityBand::Band0Uncallable
    );
    assert_eq!(
        gappy.band_of(LocalSubjectId(1), WS + 15).unwrap(),
        CallabilityBand::Band3HighPass
    );
    assert!(
        gappy.blocks()[1].deltas.is_empty(),
        "start at block boundary folds into checkpoint"
    );
    let mut w = warptile_core::wire::WireWriter::new();
    gappy.encode_into(&mut w).unwrap();
    let back =
        CallabilityPlane::decode_from(&mut warptile_core::wire::WireCursor::new(w.as_slice()))
            .unwrap();
    assert_eq!(back, gappy);
    let bad = [BandInterval {
        local: LocalSubjectId(9),
        start_0based: WS,
        end_0based_excl: WS + 1,
        band: CallabilityBand::Band1Low,
    }];
    assert!(CallabilityPlane::build(window(), &Bitmap::from_range(0..4), &bad).is_err());
}

fn snv_config() -> CascadeConfig {
    CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), 0)
}

#[test]
fn query_locus_an_bridges_planes_and_isolates_somatic() {
    let fx = fixture(true, false);
    let cfg = snv_config();
    let query = LocusQuery {
        stripe: SubjectStripeId(0),
        allele_uid: fx.common,
        min_band: CallabilityBand::Band3HighPass,
        active_mask: None,
    };
    let r = fx.tile.query_locus_an(&query, &cfg).unwrap();
    // 2000 assayed, subject 1999 ZeroCopy -> 1999 diploid subjects.
    assert_eq!(r.callable_subjects, 1999);
    assert_eq!(r.an_non_star, 3998);
    assert_eq!(r.ac, 500 + 2 * 100);
    assert_eq!(r.hom_alt_count, 100);
    assert!(
        !r.effective_het_carriers.contains(LocalSubjectId(1700)),
        "somatic never enters germline"
    );

    let no_somatic = fixture(false, false)
        .tile
        .query_locus_an(&query, &cfg)
        .unwrap();
    assert_eq!(no_somatic, r);
    let som = fx.tile.somatic_for(SubjectStripeId(0), &fx.common);
    assert_eq!(som.len(), 1);
    assert_eq!(som[0].vaf_of(LocalSubjectId(5)), Some(LogMicroVaf(200)));
    assert_eq!(som[0].carriers().cardinality(), 2);
}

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
