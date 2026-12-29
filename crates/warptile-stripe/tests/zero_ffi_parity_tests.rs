//! Parity tests verifying that zero-FFI [`SitePlane`] inline rare lists and zero-copy
//! `RoaringStripeView` callability/section wire readers match legacy `warptile_codec::RoaringBitmap` semantics
//! bit-for-bit across `SuperTile`, `SuperTileView`, and `GetRange` leaf evaluation.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::SpanningDeletionBuilder;
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId,
    ModalitySlot, PrecedenceOrder, SubjectStripeId, SuperTileId, VariantClass, WindowId,
};
use warptile_stripe::{
    BandInterval, CallabilityPlane, CascadeConfig, LocusQuery, ModalitySection, RareCarrierCall,
    RareSiteEntry, SitePlane, StarEntry, StripeBitset, SuperTile, SuperTileBuilder, SuperTileView,
    TargetedResolution,
};

fn uid(tag: u8) -> AlleleUid {
    AlleleUid {
        coord_system: CoordSystemDigest([tag; 24]),
        anchor_sort_key: [tag; 16],
        vrs_digest: [tag.wrapping_add(3); 24],
    }
}

#[test]
fn inline_rare_site_plane_matches_bitmap_across_ops_and_scrub() {
    for k in [1_usize, 2, 8, 9, 64, 511] {
        let calls: Vec<RareCarrierCall> = (0..k)
            .map(|i| RareCarrierCall {
                subject: LocalSubjectId(u16::try_from(i * 113 + 5).unwrap()),
                hom_alt: i % 5 == 0,
                phased: i % 3 != 0,
                pass: i % 7 != 0,
                gq: 20 + u8::try_from((i % 8) * 10).unwrap(),
            })
            .collect();
        let entry = RareSiteEntry::new(42, &calls).unwrap();
        let inline = SitePlane::from_rare_entry(&entry, true).unwrap();
        assert_eq!(inline.rare_carriers().unwrap().len(), k);
        assert_eq!(inline.k_stripe(), u64::try_from(k).unwrap());

        let carriers: Bitmap = calls.iter().map(|c| u32::from(c.subject.0)).collect();
        let hom_alt: Bitmap = calls
            .iter()
            .filter(|c| c.hom_alt)
            .map(|c| u32::from(c.subject.0))
            .collect();
        let phased: Bitmap = calls
            .iter()
            .filter(|c| c.phased)
            .map(|c| u32::from(c.subject.0))
            .collect();
        let pass: Bitmap = calls
            .iter()
            .filter(|c| c.pass)
            .map(|c| u32::from(c.subject.0))
            .collect();
        let gq_bins: Vec<u8> = calls
            .iter()
            .map(|c| warptile_stripe::quantize_gq(c.gq))
            .collect();
        let legacy = SitePlane::new(42, carriers, hom_alt, phased, pass, gq_bins).unwrap();

        for c in &calls {
            assert!(inline.contains_carrier(c.subject.0));
        }
        assert!(!inline.contains_carrier(0));

        let (mut het_i, mut hom_i) = (StripeBitset::full(), StripeBitset::full());
        let (mut het_l, mut hom_l) = (StripeBitset::full(), StripeBitset::full());
        assert_eq!(
            inline.fill_het_hom_words(&mut het_i, &mut hom_i).unwrap(),
            legacy.fill_het_hom_words(&mut het_l, &mut hom_l).unwrap()
        );
        assert_eq!(het_i, het_l);
        assert_eq!(hom_i, hom_l);
        // Empty site also clears reused buffers cleanly.
        let empty = SitePlane::empty(99);
        assert_eq!(
            empty.fill_het_hom_words(&mut het_i, &mut hom_i).unwrap(),
            (false, false)
        );
        assert!(het_i.is_empty());
        assert!(hom_i.is_empty());
        assert_eq!(inline.to_rare_entry().unwrap(), entry);
        assert_eq!(inline, legacy);
    }
}

fn build_rich_wire_tile(win: WindowId, pos_ok: u32, pos_qc: u32) -> (SuperTile, u32) {
    let mut builder = SuperTileBuilder::new(SuperTileId {
        window: win,
        stripe_group: 0,
    });
    let a_common = builder.add_allele(uid(1), pos_ok).unwrap();
    let a_rare = builder.add_allele(uid(2), pos_ok).unwrap();
    let a_qc = builder.add_allele(uid(3), pos_qc).unwrap();

    let active: Bitmap = (0_u32..10_000).filter(|x| x % 2 == 0).collect();
    let ivs: Vec<BandInterval> = active
        .iter()
        .map(|s| BandInterval {
            local: LocalSubjectId(u16::try_from(s).unwrap()),
            start_0based: 4_000,
            end_0based_excl: 6_000,
            band: match (s / 2) % 4 {
                0 => CallabilityBand::Band3HighPass,
                1 => CallabilityBand::Band2Medium,
                2 => CallabilityBand::Band1Low,
                _ => CallabilityBand::Band0Uncallable,
            },
        })
        .collect();
    let cal = CallabilityPlane::build(win, &active, &ivs).unwrap();
    let mut sdp = SpanningDeletionBuilder::new(win);
    sdp.add_offsets(LocalSubjectId(4), 4_900, 5_050, false)
        .unwrap();

    let mut sec = ModalitySection::new(SubjectStripeId(0), ModalitySlot::TargetedAmplicon, cal)
        .with_spanning_deletions(sdp.build().unwrap());
    sec.site_qc_fail = Bitmap::of(&[pos_qc]);
    sec.targeted.push(TargetedResolution {
        pos_0based: pos_ok,
        resolved: active.clone(),
    });
    sec.stars.push(StarEntry {
        pos_0based: pos_ok,
        star_het: Bitmap::of(&[10, 20]),
        star_hom: Bitmap::of(&[30]),
    });

    let c_carriers: Bitmap = active.iter().take(1_200).collect();
    let c_hom: Bitmap = active.iter().take(300).collect();
    sec.sites.push(
        SitePlane::new(
            a_common,
            c_carriers.clone(),
            c_hom,
            c_carriers.clone(),
            c_carriers,
            Vec::new(),
        )
        .unwrap(),
    );
    let r_carriers = Bitmap::of(&[0, 6, 12, 100, 200]);
    let r_hom = Bitmap::of(&[6, 200]);
    sec.sites.push(
        SitePlane::new(
            a_rare,
            r_carriers.clone(),
            r_hom,
            r_carriers.clone(),
            r_carriers,
            vec![10, 12, 14, 15, 11],
        )
        .unwrap(),
    );
    sec.sites.push(SitePlane::empty(a_qc));
    builder.add_section(sec, &AssayScope::FullGenome).unwrap();
    (builder.build().unwrap(), a_rare)
}

#[test]
fn zero_copy_wire_view_matches_full_tile_across_qc_targeted_stars_and_bands() {
    let win = WindowId {
        contig: ContigId(21),
        window_idx: 0,
    };
    let (pos_ok, pos_qc) = (5_000_u32, 5_100_u32);
    let (tile, a_rare) = build_rich_wire_tile(win, pos_ok, pos_qc);
    let wire = tile.encode_wire().unwrap();
    let roundtrip = SuperTile::decode_wire(&wire).unwrap();
    let view = SuperTileView::open(wire.as_slice()).unwrap();

    let decoded_sec = roundtrip
        .section(SubjectStripeId(0), ModalitySlot::TargetedAmplicon)
        .unwrap();
    assert!(decoded_sec.site(a_rare).unwrap().rare_carriers().is_some());

    for (allele, pos) in [(uid(1), pos_ok), (uid(2), pos_ok), (uid(3), pos_qc)] {
        let cfg_pos =
            CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), pos);
        for band in [
            CallabilityBand::Band0Uncallable,
            CallabilityBand::Band1Low,
            CallabilityBand::Band2Medium,
            CallabilityBand::Band3HighPass,
        ] {
            let q = LocusQuery {
                stripe: SubjectStripeId(0),
                allele_uid: allele,
                min_band: band,
                active_mask: None,
            };
            assert_eq!(
                view.query_locus_counts(&q, &cfg_pos).unwrap(),
                tile.query_locus_counts(&q, &cfg_pos).unwrap()
            );
            assert_eq!(
                view.query_locus_an(&q, &cfg_pos).unwrap(),
                tile.query_locus_an(&q, &cfg_pos).unwrap()
            );
        }
    }
}
