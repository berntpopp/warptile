//! Criterion kernel micro-benchmarks: the `billion_subject_cascade` group repeats one synthetic
//! stripe `15,259` times (the slot count of `N = 10^9`), not a real cohort. Covers the
//! Complement-BSI `AN` + register-fused L1-cache bitwise `ANDNOT` precedence cascade
//! (`1T` & `rayon` parallel) and zero-copy `SuperTileView` `32,768`-allele point queries.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use std::hint::black_box;
use std::sync::Once;

use bytes::Bytes;
use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, BILLION_SUBJECT_STRIPES, CallabilityBand, ContigId,
    CoordSystemDigest, LocalSubjectId, LocusAnchor, ModalitySlot, PrecedenceOrder, STRIPE_WIDTH,
    SubjectStripeId, SuperTileId, VariantClass, WindowId,
};
use warptile_stripe::{
    BandInterval, CallabilityPlane, CascadeConfig, LocusQuery, ModalitySection, SitePlane,
    StarEntry, StripeCascadeBenchUnit, SuperTile, SuperTileBuilder, SuperTileView,
};

/// Exact subject count covered by `15,259` stripes × `65,536` humans/stripe (`1,000,013,824`).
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
        group.bench_with_input(BenchmarkId::new("run_once_counts", label), unit, |b, u| {
            b.iter(|| black_box(u).run_once_counts().unwrap());
        });
        group.bench_with_input(BenchmarkId::new("run_once", label), unit, |b, u| {
            b.iter(|| black_box(u).run_once().unwrap());
        });
    }
    group.finish();
}

fn build_supertile_32k_fixture() -> (SuperTile, SuperTileView<Bytes>, AlleleUid, CascadeConfig) {
    let window = WindowId {
        contig: ContigId(1),
        window_idx: 10,
    };
    let win_start = window.start_pos_0based() as u32;
    let stripe = SubjectStripeId(0);
    let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
    let coord = CoordSystemDigest::from_descriptor("GRCh38.p14");

    let allele_total: u32 = 32_768;
    let target_ordinal: u32 = 16_384;
    let locus_pos = win_start + target_ordinal * 2;
    let mut builder = SuperTileBuilder::with_allele_capacity(tile_id, allele_total as usize);
    let mut target_uid = None;
    let mut target_idx = 0_u32;

    for i in 0..allele_total {
        let pos = win_start + i * 2;
        let alt: &[u8] = match i % 3 {
            0 => b"C",
            1 => b"G",
            _ => b"T",
        };
        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        };
        let uid = AlleleUid::compute(coord, &anchor, &payload);
        let idx = builder.add_allele(uid, pos).unwrap();
        if i == target_ordinal {
            target_uid = Some(uid);
            target_idx = idx;
        }
    }

    for (slot_idx, modality) in [
        ModalitySlot::HiFiWgs,
        ModalitySlot::SrsWgs,
        ModalitySlot::SrsWes,
        ModalitySlot::OntWgs,
    ]
    .into_iter()
    .enumerate()
    {
        let section = build_bench_modality_section(
            window,
            stripe,
            modality,
            slot_idx,
            allele_total,
            target_ordinal,
            target_idx,
            locus_pos,
        );
        builder
            .add_section(section, &AssayScope::FullGenome)
            .unwrap();
    }

    let tile = builder.build().unwrap();
    let wire = Bytes::from(tile.encode_wire().unwrap());
    let view = SuperTileView::open_trusted(wire).unwrap();
    let precedence = PrecedenceOrder::default_for_class(VariantClass::Snv);
    let config = CascadeConfig::autosomal(precedence, locus_pos);
    (tile, view, target_uid.unwrap(), config)
}

#[allow(clippy::too_many_arguments)]
fn build_bench_modality_section(
    window: WindowId,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    slot_idx: usize,
    allele_total: u32,
    target_ordinal: u32,
    target_idx: u32,
    locus_pos: u32,
) -> ModalitySection {
    let win_start = window.start_pos_0based() as u32;
    let win_end = window.end_pos_0based() as u32;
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
    let mut section = ModalitySection::new(stripe, modality, callability);

    for i in 0..allele_total {
        if i == target_ordinal {
            let mut carriers = Bitmap::new();
            let mut hom_alt = Bitmap::new();
            for id in (start_id..end_id).step_by(31) {
                carriers.add(id);
                if id.is_multiple_of(4) {
                    hom_alt.add(id);
                }
            }
            let phased = carriers.clone();
            let pass = carriers.clone();
            section
                .sites
                .push(SitePlane::new(target_idx, carriers, hom_alt, phased, pass, vec![]).unwrap());
        } else if slot_idx == 0 {
            let s_id = start_id + (i % (end_id - start_id));
            let carriers = Bitmap::of(&[s_id]);
            section.sites.push(
                SitePlane::new(
                    i,
                    carriers.clone(),
                    Bitmap::new(),
                    Bitmap::new(),
                    carriers,
                    vec![],
                )
                .unwrap(),
            );
        }
    }
    section.stars.push(StarEntry {
        pos_0based: locus_pos,
        star_het: (start_id..start_id + 64).collect(),
        star_hom: Bitmap::new(),
    });
    section
}

fn bench_supertile_bsi_cascade(c: &mut Criterion) {
    let (tile, view, allele_uid, config) = build_supertile_32k_fixture();
    let query = LocusQuery {
        stripe: SubjectStripeId(0),
        allele_uid,
        min_band: CallabilityBand::Band3HighPass,
        active_mask: None,
    };

    assert_eq!(
        view.query_locus_counts(&query, &config).unwrap(),
        tile.query_locus_counts(&query, &config).unwrap()
    );

    let rare_uid = view.allele(20_000).unwrap().unwrap().uid;
    let rare_query = LocusQuery {
        stripe: SubjectStripeId(0),
        allele_uid: rare_uid,
        min_band: CallabilityBand::Band3HighPass,
        active_mask: None,
    };
    assert_eq!(
        view.query_locus_counts(&rare_query, &config).unwrap(),
        tile.query_locus_counts(&rare_query, &config).unwrap()
    );

    let mut group = c.benchmark_group("supertile_bsi_plus_cascade");
    group.throughput(Throughput::Elements(u64::from(STRIPE_WIDTH)));
    group.bench_function("query_locus_an_4_modalities_65k", |b| {
        b.iter(|| {
            tile.query_locus_an(black_box(&query), black_box(&config))
                .unwrap()
        });
    });
    group.bench_function("view_query_locus_an_32k_alleles_4_mod", |b| {
        b.iter(|| {
            view.query_locus_an(black_box(&query), black_box(&config))
                .unwrap()
        });
    });
    group.bench_function("view_query_locus_counts_32k_alleles_4_mod", |b| {
        b.iter(|| {
            view.query_locus_counts(black_box(&query), black_box(&config))
                .unwrap()
        });
    });
    group.bench_function("view_query_locus_counts_32k_rare_4_mod", |b| {
        b.iter(|| {
            view.query_locus_counts(black_box(&rare_query), black_box(&config))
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
        let totals_4m_1t = unit_4m.run_cohort_counts(BILLION_SUBJECT_STRIPES).unwrap();
        let totals_4m_par = unit_4m
            .run_cohort_counts_parallel(BILLION_SUBJECT_STRIPES)
            .unwrap();
        let totals_8m_1t = unit_8m.run_cohort_counts(BILLION_SUBJECT_STRIPES).unwrap();
        let totals_8m_par = unit_8m
            .run_cohort_counts_parallel(BILLION_SUBJECT_STRIPES)
            .unwrap();
        assert_eq!(totals_4m_1t, totals_4m_par);
        assert_eq!(totals_8m_1t, totals_8m_par);
        assert_eq!(
            totals_4m_1t.stripe_evaluations,
            u64::from(BILLION_SUBJECT_STRIPES)
        );
        assert_eq!(
            totals_8m_1t.stripe_evaluations,
            u64::from(BILLION_SUBJECT_STRIPES)
        );
        eprintln!(
            "\n=== Cascade kernel: one synthetic stripe repeated {BILLION_SUBJECT_STRIPES} times \
             ({BILLION_SUBJECTS} subject slots) ==="
        );
        eprintln!(
            "  4 modalities: callable_subjects={}, AC={}, AN_non_star={}",
            totals_4m_1t.callable_subjects.0, totals_4m_1t.ac.0, totals_4m_1t.an_non_star.0,
        );
        eprintln!(
            "  8 modalities: callable_subjects={}, AC={}, AN_non_star={}\n",
            totals_8m_1t.callable_subjects.0, totals_8m_1t.ac.0, totals_8m_1t.an_non_star.0,
        );
    });

    let mut group = c.benchmark_group("billion_subject_cascade");
    group.sample_size(10);
    group.throughput(Throughput::Elements(BILLION_SUBJECTS));
    for (label, unit) in [
        ("15259_stripes_4_modalities_1B", &unit_4m),
        ("15259_stripes_8_modalities_1B", &unit_8m),
    ] {
        group.bench_with_input(
            BenchmarkId::new("run_cohort_counts_1T", label),
            unit,
            |b, u| {
                b.iter(|| {
                    black_box(u)
                        .run_cohort_counts(BILLION_SUBJECT_STRIPES)
                        .unwrap()
                });
            },
        );
        group.bench_with_input(
            BenchmarkId::new("run_cohort_counts_parallel", label),
            unit,
            |b, u| {
                b.iter(|| {
                    black_box(u)
                        .run_cohort_counts_parallel(BILLION_SUBJECT_STRIPES)
                        .unwrap()
                });
            },
        );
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
