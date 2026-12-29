//! Mutated input must never panic a codec decoder.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::ptr_arg
)]

#[path = "../../warptile-core/tests/support/mutate.rs"]
mod mutate;

use mutate::{check_never_panics, no_repair};
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    CommonPlaneBlock, CommonSitePosting, ComplementBsiBuilder, ComplementBsiWindow, IndelAllele,
    IndelDictionaryCodec, LocusPloidyMasks, RareCarrierCall, RarePlaneCodec, RareSiteEntry,
    SpanningDeletionBuilder, SpanningDeletionPlane, WitnessEntry, WitnessPlane,
    locus_an_summary_masked,
};
use warptile_core::{AssayScope, CallabilityBand, ContigId, LocalSubjectId, WindowId};

const BAND: CallabilityBand = CallabilityBand::Band2Medium;

fn window() -> WindowId {
    WindowId::from_linear_pos(ContigId(1), 0).0
}

fn callability() -> ComplementBsiWindow {
    let active: Bitmap = (0..200_u32).collect();
    let mut b = ComplementBsiBuilder::new(window(), &AssayScope::FullGenome, active).unwrap();
    for i in 0..200_u16 {
        let end = 65_536 - u32::from(i) * 40;
        b.add_offsets(LocalSubjectId(i), 0, end, CallabilityBand::Band3HighPass)
            .unwrap();
    }
    b.build().unwrap()
}

#[test]
fn callability_and_spanning_planes_survive_mutation() {
    let bsi = callability();
    let active: Bitmap = (0..200_u32).collect();
    for bytes in [bsi.encode_wire().unwrap(), bsi.encode_wire_v2().unwrap()] {
        check_never_panics("callability", &bytes, no_repair, |b| {
            let _ = ComplementBsiWindow::decode_subblock_at(b, 5_000);
            ComplementBsiWindow::decode_wire(b)
                .map(|p| p.callable_bitmap_at(77, BAND, &active))
                .is_ok()
        });
    }

    let mut spans = SpanningDeletionBuilder::new(window());
    for i in 0..30_u16 {
        let start = u32::from(i) * 50;
        spans
            .add_offsets(LocalSubjectId(i * 3), start, start + 4_000, i % 2 == 0)
            .unwrap();
    }
    let plane = spans.build().unwrap();
    for bytes in [
        plane.encode_wire().unwrap(),
        plane.encode_wire_v1().unwrap(),
    ] {
        check_never_panics("spanning deletions", &bytes, no_repair, |b| {
            let Ok(plane) = SpanningDeletionPlane::decode_wire(b) else {
                return false;
            };
            for offset in [0, 120, 1_000, 3_000, 5_000] {
                let ploidy = LocusPloidyMasks::UniformDiploid;
                let an =
                    locus_an_summary_masked(&bsi, Some(&plane), offset, BAND, &active, &ploidy);
                assert!(an.an_non_star <= 400, "AN wrapped: {an:?}");
            }
            true
        });
    }
}

#[test]
fn genotype_planes_survive_mutation() {
    let mut common = CommonPlaneBlock::new(65_536).unwrap();
    for i in 0..6_u32 {
        let carriers: Bitmap = (0..60_000_u32).filter(|x| x % (7 + i) < 1 + i).collect();
        common.sites.push(CommonSitePosting::new(i * 5, carriers));
    }
    let bytes = common.encode_wire().unwrap();
    check_never_panics("common plane", &bytes, no_repair, |b| {
        CommonPlaneBlock::decode_wire(b).is_ok()
    });

    let rare: Vec<_> = (0..60_u16)
        .map(|i| {
            let calls: Vec<_> = (0..=i % 20)
                .map(|c| RareCarrierCall {
                    subject: LocalSubjectId(c * 11 + i),
                    hom_alt: c % 3 == 0,
                    phased: c % 2 == 0,
                    pass: true,
                    gq: 30,
                })
                .collect();
            RareSiteEntry::new(u32::from(i) * 7, &calls).unwrap()
        })
        .collect();
    let bytes = RarePlaneCodec::encode(&rare).unwrap();
    check_never_panics("rare plane", &bytes, no_repair, |b| {
        for key in [0, 7, 413] {
            let _ = RarePlaneCodec::lookup(b, key);
        }
        RarePlaneCodec::decode(b).is_ok()
    });

    let witnesses =
        (0..100_u16).map(|i| WitnessEntry::from_depths(u32::from(i / 3), LocalSubjectId(i), 5, 30));
    let bytes = WitnessPlane::build(witnesses)
        .unwrap()
        .encode_wire()
        .unwrap();
    check_never_panics("witness plane", &bytes, no_repair, |b| {
        WitnessPlane::decode_wire(b).is_ok()
    });

    let alleles: Vec<_> = (0..60_usize)
        .map(|i| {
            IndelAllele::new(
                &b"ACGTACGTTTGACCA"[..=i % 14],
                &b"GGGACATTACAGATT"[i % 7..8 + i % 7],
            )
        })
        .collect();
    let bytes = IndelDictionaryCodec::build(&alleles)
        .unwrap()
        .encode_wire()
        .unwrap();
    check_never_panics("indel dictionary", &bytes, no_repair, |b| {
        IndelDictionaryCodec::decode_wire(b).is_ok()
    });
}
