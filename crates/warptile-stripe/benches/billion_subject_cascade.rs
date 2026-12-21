//! Criterion benchmarks for the billion-subject (`N = 10^9`) multi-technology
//! Complement-BSI `AN` + 8-KiB L1-cache bitwise `ANDNOT` precedence cascade.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use std::hint::black_box;
use std::sync::Once;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use croaring::Bitmap;
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, BILLION_SUBJECT_STRIPES, CallabilityBand, ContigId,
    CoordSystemDigest, LocalSubjectId, LocusAnchor, ModalitySlot, PrecedenceOrder, STRIPE_WIDTH,
    SubjectStripeId, SuperTileId, VariantClass, WindowId,
};
use warptile_stripe::{
    BandInterval, CallabilityPlane, CascadeConfig, LocusQuery, ModalitySection, SitePlane,
    StarEntry, StripeCascadeBenchUnit, SuperTile, SuperTileBuilder,
};

/// Exact subject count covered by `15,259` stripes × `65,536` humans/stripe.
const BILLION_SUBJECTS: u64 = (BILLION_SUBJECT_STRIPES as u64) * (STRIPE_WIDTH as u64);

fn bench_single_stripe_cascade(c: &mut Criterion) {
    let unit_4m = StripeCascadeBenchUnit::synthetic(0xC001, 4, 25);
    let unit_8m = StripeCascadeBenchUnit::synthetic(0xC002, 8, 25);

    let mut group = c.benchmark_group("single_stripe_l1_cascade");
    group.throughput(Throughput::Elements(u64::from(STRIPE_WIDTH)));
    for (label, unit) in [
        ("4_modalities_65k", &unit_4m),
        ("8_modalities_65k", &unit_8m),
    ] {
        group.bench_with_input(BenchmarkId::new("run_once", label), unit, |b, u| {
            b.iter(|| black_box(u).run_once().unwrap());
        });
    }
    group.finish();
}

fn build_supertile_fixture() -> (SuperTile, AlleleUid, CascadeConfig) {
    let window = WindowId {
        contig: ContigId(1),
        window_idx: 10,
    };
    let locus_pos = (window.start_pos_0based() as u32) + 12_345;
    let stripe = SubjectStripeId(0);
    let tile_id = SuperTileId::from_window_and_stripe(window, stripe);

    let coord = CoordSystemDigest::from_descriptor("GRCh38.p14");
    let anchor = LocusAnchor::Linear {
        contig: ContigId(1),
        pos_0based: locus_pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
    };
    let allele_uid = AlleleUid::compute(coord, &anchor, &payload);

    let mut builder = SuperTileBuilder::new(tile_id);
    let allele_idx = builder.add_allele(allele_uid, locus_pos).unwrap();
    let win_start = window.start_pos_0based() as u32;
    let win_end = window.end_pos_0based() as u32;

    for (slot_idx, modality) in [
        ModalitySlot::HiFiWgs,
        ModalitySlot::SrsWgs,
        ModalitySlot::SrsWes,
        ModalitySlot::SnpArray,
    ]
    .into_iter()
    .enumerate()
    {
        let start_id = (slot_idx as u32) * 10_000;
        let end_id = (start_id + 32_000).min(STRIPE_WIDTH);
        let active: Bitmap = (start_id..end_id).collect();
        let intervals: Vec<BandInterval> = (start_id..end_id)
            .filter(|id| !id.is_multiple_of(40))
            .map(|id| BandInterval {
                local: LocalSubjectId(id as u16),
                start_0based: win_start,
                end_0based_excl: win_end,
                band: CallabilityBand::Band3HighPass,
            })
            .collect();
        let callability = CallabilityPlane::build(window, &active, &intervals).unwrap();
        let mut carriers = Bitmap::new();
        let mut hom_alt = Bitmap::new();
        let mut phased = Bitmap::new();
        let mut pass = Bitmap::new();
        for id in (start_id..end_id).step_by(31) {
            carriers.add(id);
            if id.is_multiple_of(4) {
                hom_alt.add(id);
            }
            phased.add(id);
            pass.add(id);
        }
        let site = SitePlane::new(allele_idx, carriers, hom_alt, phased, pass, Vec::new()).unwrap();
        let mut section = ModalitySection::new(stripe, modality, callability);
        section.sites.push(site);
        section.stars.push(StarEntry {
            pos_0based: locus_pos,
            star_het: (start_id..start_id + 64).collect(),
            star_hom: Bitmap::new(),
        });
        builder
            .add_section(section, &AssayScope::FullGenome)
            .unwrap();
    }

    let tile = builder.build().unwrap();
    let precedence = PrecedenceOrder::default_for_class(VariantClass::Snv);
    let config = CascadeConfig::autosomal(precedence, locus_pos);
    (tile, allele_uid, config)
}

fn bench_supertile_bsi_cascade(c: &mut Criterion) {
    let (tile, allele_uid, config) = build_supertile_fixture();
    let query = LocusQuery {
        stripe: SubjectStripeId(0),
        allele_uid,
        min_band: CallabilityBand::Band3HighPass,
        active_mask: None,
    };

    let mut group = c.benchmark_group("supertile_bsi_plus_cascade");
    group.throughput(Throughput::Elements(u64::from(STRIPE_WIDTH)));
    group.bench_function("query_locus_an_4_modalities_65k", |b| {
        b.iter(|| {
            tile.query_locus_an(black_box(&query), black_box(&config))
                .unwrap()
        });
    });
    group.finish();
}

fn bench_billion_subject_cascade(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();
    let unit_4m = StripeCascadeBenchUnit::synthetic(0xB111_0001, 4, 25);
    let unit_8m = StripeCascadeBenchUnit::synthetic(0xB111_0002, 8, 25);

    SUMMARY_ONCE.call_once(|| {
        let totals_4m = unit_4m.run_billion().unwrap();
        let totals_8m = unit_8m.run_billion().unwrap();
        assert_eq!(totals_4m.stripes, u64::from(BILLION_SUBJECT_STRIPES));
        assert_eq!(totals_8m.stripes, u64::from(BILLION_SUBJECT_STRIPES));
        eprintln!(
            "\n=== Billion-Subject Cascade Verification ({BILLION_SUBJECT_STRIPES} stripes x \
             {STRIPE_WIDTH} = {BILLION_SUBJECTS} humans) ==="
        );
        eprintln!(
            "  4 modalities: callable_subjects={}, AC={}, AN_non_star={}",
            totals_4m.callable_subjects.0, totals_4m.ac.0, totals_4m.an_non_star.0,
        );
        eprintln!(
            "  8 modalities: callable_subjects={}, AC={}, AN_non_star={}\n",
            totals_8m.callable_subjects.0, totals_8m.ac.0, totals_8m.an_non_star.0,
        );
    });

    let mut group = c.benchmark_group("billion_subject_cascade");
    group.sample_size(10);
    group.throughput(Throughput::Elements(BILLION_SUBJECTS));
    for (label, unit) in [
        ("15259_stripes_4_modalities_1B", &unit_4m),
        ("15259_stripes_8_modalities_1B", &unit_8m),
    ] {
        group.bench_with_input(BenchmarkId::new("run_billion", label), unit, |b, u| {
            b.iter(|| black_box(u).run_billion().unwrap());
        });
    }
    group.finish();
}

criterion_group!(
    benches,
    bench_single_stripe_cascade,
    bench_supertile_bsi_cascade,
    bench_billion_subject_cascade,
);
criterion_main!(benches);
