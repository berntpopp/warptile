//! Tiles written by released encoders must keep decoding, and mutated input must never panic.
//!
//! `tile_wbsi` was written at commit `1b59c5c`, `tile_wbs2` at `0536fc7`, `tile_wbs3` at
//! `d524428`. Never regenerate an existing file.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::ptr_arg
)]

#[path = "../../warptile-core/tests/support/mutate.rs"]
mod mutate;

use mutate::{check_never_panics, crc32, fix_trailing_crc};
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{RareCarrierCall, RareSiteEntry, dequantize_gq};
use warptile_core::{
    CallabilityBand, ContigId, CoreError, FieldId, LocalSubjectId, ModalitySlot, PrecedenceOrder,
    SubjectStripeId, VariantClass, WindowId,
};
use warptile_stripe::{
    AlleleAnnotationTable, CascadeConfig, CascadeCounts, ConsequenceClass, DosageColumn,
    DosageEntry, LocusQuery, SectionSubToc, SiteBlockKind, SitePlane, SuperTile, SuperTileView,
    plan_rare_site_block_range,
};

const WIN: WindowId = WindowId {
    contig: ContigId(1),
    window_idx: 4,
};
const TILES: [(&str, &[u8]); 3] = [
    ("WBSI", include_bytes!("golden/tile_wbsi.golden")),
    ("WBS2", include_bytes!("golden/tile_wbs2.golden")),
    ("WBS3", include_bytes!("golden/tile_wbs3.golden")),
];

/// The fixtures hold 600 subjects, callable at Band 3 on `[0, 12000)` and Band 2 on
/// `[12000, 32000)`, a common allele at offset 100, a rare one at 5000, and `*` for subject 7
/// (het, `[4900, 5200)`) and subject 9 (hom, `[4000, 4200)`).
#[test]
fn tiles_of_every_version_decode_to_the_documented_content() {
    for (name, bytes) in TILES {
        let tile = SuperTile::decode_wire(bytes).expect(name);
        let start = WIN.window_idx * 65_536;
        let positions: Vec<_> = tile.alleles().iter().map(|a| a.pos_0based).collect();
        assert_eq!(positions, [start + 100, start + 5_000], "{name}");
        let sections: Vec<_> = tile.sections().collect();
        assert_eq!(sections.len(), 1, "{name}");
        let section = sections[0];
        assert_eq!(section.stripe, SubjectStripeId(0));
        assert_eq!(section.modality, ModalitySlot::HiFiWgs);

        let common = &section.sites[0];
        assert_eq!(*common.carriers(), Bitmap::from_range(0..550), "{name}");
        assert_eq!(*common.hom_alt(), Bitmap::from_range(0..100), "{name}");
        let rare = &section.sites[1];
        assert_eq!(*rare.carriers(), Bitmap::of(&[5, 50, 500]), "{name}");
        assert_eq!(*rare.hom_alt(), Bitmap::of(&[50]), "{name}");
        // GQ 99, 30, 20 on the scale of the writer: `min(gq / 5, 15)` before WBS3.
        let gq: Vec<_> = rare.gq_bins().iter().map(|&b| dequantize_gq(b)).collect();
        let want = if name == "WBS3" {
            [99, 30, 20]
        } else {
            [75, 30, 20]
        };
        assert_eq!(gq, want, "{name}");

        for (offset, het, hom) in [
            (3_999, None, None),
            (4_000, None, Some(9)),
            (4_200, None, None),
            (4_900, Some(7), None),
            (5_199, Some(7), None),
            (5_200, None, None),
        ] {
            let (got_het, got_hom) = section.spanning_deletions.star_at(offset);
            assert_eq!(
                got_het,
                het.into_iter().collect::<Bitmap>(),
                "{name} {offset}"
            );
            assert_eq!(
                got_hom,
                hom.into_iter().collect::<Bitmap>(),
                "{name} {offset}"
            );
        }

        // AN by hand: 600 callable diploids. The `*` of subject 7 is inferred from an upstream
        // deletion, so its own Band 3 call at 5000 wins and it keeps both reference copies.
        let view = SuperTileView::open(bytes).expect(name);
        for (allele, an, ac) in [(0, 1200, 650), (1, 1200, 4)] {
            let got = counts(&view, allele, CallabilityBand::Band3HighPass)
                .expect(name)
                .expect(name);
            assert_eq!(
                (got.an_non_star, got.ac),
                (an, ac),
                "{name} allele {allele}"
            );
        }
    }
}

fn counts(
    view: &SuperTileView<&[u8]>,
    allele_idx: u32,
    min_band: CallabilityBand,
) -> Result<Option<CascadeCounts>, CoreError> {
    let Some(allele) = view.allele(allele_idx)? else {
        return Ok(None);
    };
    let precedence = PrecedenceOrder::default_for_class(VariantClass::Snv);
    let query = LocusQuery {
        stripe: SubjectStripeId(0),
        allele_uid: allele.uid,
        min_band,
        active_mask: None,
    };
    view.query_locus_counts(
        &query,
        &CascadeConfig::autosomal(precedence, allele.pos_0based),
    )
    .map(Some)
}

/// Partial reads see single blocks only, so the plan must carry the `GQ` scale.
#[test]
fn range_plans_name_the_gq_scale() {
    for (name, want) in [
        ("WBS2", SiteBlockKind::RareLegacyGq),
        ("WBS3", SiteBlockKind::Rare),
    ] {
        let bytes = TILES.iter().find(|t| t.0 == name).unwrap().1;
        let view = SuperTileView::open(bytes).unwrap();
        let section = view
            .section_slice(SubjectStripeId(0), ModalitySlot::HiFiWgs)
            .unwrap();
        let subtoc = SectionSubToc::parse(section).unwrap();
        let dir = &section[usize::try_from(subtoc.sites_off).unwrap()..];
        let plan = plan_rare_site_block_range(0, &subtoc, dir, 1).unwrap();
        assert_eq!(plan.unwrap().kind, want, "{name}");
    }
}

/// Rewriting a tile, as shredding does, must not move its `GQ` values to another scale.
#[test]
fn rewriting_a_legacy_tile_keeps_its_content() {
    for (name, bytes) in TILES {
        let tile = SuperTile::decode_wire(bytes).expect(name);
        let rewritten = tile.encode_wire().expect(name);
        assert_eq!(
            SuperTile::decode_wire(&rewritten).expect(name),
            tile,
            "{name}"
        );
    }
}

#[test]
fn legacy_scale_is_exact_where_the_current_one_is_not() {
    let call = |gq| RareCarrierCall {
        subject: LocalSubjectId(1),
        hom_alt: false,
        phased: false,
        pass: true,
        gq,
    };
    for gq in (0..=75_u8).step_by(5) {
        let entry = RareSiteEntry::new_legacy_gq(0, &[call(gq)]).unwrap();
        let plane = SitePlane::from_rare_entry(&entry, true).unwrap();
        assert_eq!(dequantize_gq(plane.gq_bins()[0]), gq);
        assert_eq!(plane.to_rare_entry().unwrap(), entry);
    }
}

fn fix_tile_crcs(bytes: &mut Vec<u8>) {
    if bytes.len() < 68 {
        return;
    }
    let header = crc32(&bytes[..28]).to_le_bytes();
    bytes[28..32].copy_from_slice(&header);
    let body = bytes.len() - 4;
    let crc = crc32(&bytes[64..body]).to_le_bytes();
    bytes[body..].copy_from_slice(&crc);
}

#[test]
fn tile_readers_survive_mutation() {
    for (name, bytes) in TILES {
        check_never_panics(name, bytes, fix_tile_crcs, |b| {
            if let Ok(view) = SuperTileView::open(b) {
                for allele in [0, 1] {
                    let _ = counts(&view, allele, CallabilityBand::Band2Medium);
                }
            }
            SuperTile::decode_wire(b).is_ok()
        });
    }
}

#[test]
fn column_decoders_survive_mutation() {
    let mut dosage = DosageColumn::new(WIN, SubjectStripeId(0), FieldId(10), 1);
    let entries = (0..20_u16)
        .map(|i| DosageEntry {
            local: LocalSubjectId(i * 3),
            ds_q100: 100,
            gp_q255: Some([10, 235, 10]),
        })
        .collect();
    dosage.insert_sparse(3, entries).unwrap();
    dosage.insert_dense(8, vec![0, 100, 200], None).unwrap();
    check_never_panics("dosage", &dosage.encode().unwrap(), fix_trailing_crc, |b| {
        DosageColumn::decode(b).is_ok()
    });

    let mut table = AlleleAnnotationTable::new(WIN);
    for allele in SuperTile::decode_wire(TILES[2].1).unwrap().alleles() {
        table
            .insert_allele(allele.uid, &[ConsequenceClass::Missense])
            .unwrap();
    }
    check_never_panics(
        "annotation",
        &table.encode().unwrap(),
        fix_trailing_crc,
        |b| AlleleAnnotationTable::decode(b).is_ok(),
    );
}
