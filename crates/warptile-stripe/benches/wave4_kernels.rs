//! Criterion benchmarks for Wave 4 `.wtl` Super-Tile kernels:
//! - In-place GDPR subject scrubbing ([`SuperTile::scrub_subjects`])
//! - Compressive linear algebra ([`score_batch_xw_wire`], [`gwas_xty_wire`]) vs dense `f64`
//!   baseline (`K = 16` traits)
//! - Partial `GetRange` single-locus planning + evaluation ([`parse_tile_prefix`],
//!   [`plan_section_dir_ranges`], [`plan_locus_leaf_ranges`], [`eval_locus_counts_from_leaf_bytes`])
//!   vs full [`SuperTileView::open`] + query.

#![forbid(unsafe_code)]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use std::hint::black_box;
use std::ops::Range;
use std::sync::Once;

use criterion::{BatchSize, Criterion, Throughput, criterion_group, criterion_main};
use croaring::Bitmap;
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest,
    LocalSubjectId, LocusAnchor, ModalitySlot, PrecedenceOrder, SubjectStripeId, SuperTileId,
    VariantClass, WindowId,
};
use warptile_stripe::{
    BandInterval, CallabilityPlane, CascadeConfig, CascadeCounts, LocusQuery, ModalitySection,
    PrefixParseOutcome, SECTION_SUBTOC_LEN, SectionLeafBytes, SectionSubToc, SitePlane, StarEntry,
    SuperTile, SuperTileBuilder, SuperTileView, TraitWeights, eval_locus_counts_from_leaf_bytes,
    gwas_xty_wire, parse_tile_prefix, plan_locus_leaf_ranges, plan_section_dir_ranges,
    score_batch_xw_wire, wstp_dir_required_range,
};

const SUBJECT_COUNT: usize = 4_096;
const SUBJECT_COUNT_U32: u32 = 4_096;
const SITE_COUNT: usize = 512;
const COMMON_SITE_COUNT: usize = 64;
const TRAIT_COUNT: usize = 16;

#[derive(Clone)]
struct SplitMix64(u64);

impl SplitMix64 {
    const fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_u32(&mut self, bound: u32) -> u32 {
        (self.next_u64() % u64::from(bound)) as u32
    }

    fn next_unit_f64(&mut self) -> f64 {
        let bits = (self.next_u64() >> 48) as u16;
        f64::from(bits) / 65_536.0 - 0.5
    }
}

struct Wave4Fixture {
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    tile: SuperTile,
    wire: Vec<u8>,
    dense_x: Vec<f64>,
    common_uid: AlleleUid,
    common_pos: u32,
    rare_uid: AlleleUid,
    rare_pos: u32,
}

fn build_callability(window: WindowId) -> CallabilityPlane {
    let win_start = window.start_pos_0based() as u32;
    let win_end = window.end_pos_0based() as u32;
    let mid = win_start + 32_768;
    let active: Bitmap = (0..SUBJECT_COUNT_U32).collect();
    let mut intervals = Vec::with_capacity(SUBJECT_COUNT + 256);
    for id in 0..SUBJECT_COUNT_U32 {
        let local = LocalSubjectId(id as u16);
        if id.is_multiple_of(50) {
            // Uncallable (~2%)
            continue;
        }
        if id.is_multiple_of(25) {
            intervals.push(BandInterval {
                local,
                start_0based: win_start,
                end_0based_excl: win_end,
                band: CallabilityBand::Band2Medium,
            });
        } else if id.is_multiple_of(16) {
            let dip_end = mid + ((id % 8) * 512 + 512);
            intervals.push(BandInterval {
                local,
                start_0based: win_start,
                end_0based_excl: mid,
                band: CallabilityBand::Band3HighPass,
            });
            intervals.push(BandInterval {
                local,
                start_0based: mid,
                end_0based_excl: dip_end,
                band: CallabilityBand::Band2Medium,
            });
            intervals.push(BandInterval {
                local,
                start_0based: dip_end,
                end_0based_excl: win_end,
                band: CallabilityBand::Band3HighPass,
            });
        } else {
            intervals.push(BandInterval {
                local,
                start_0based: win_start,
                end_0based_excl: win_end,
                band: CallabilityBand::Band3HighPass,
            });
        }
    }
    CallabilityPlane::build(window, &active, &intervals).unwrap()
}

fn build_common_sites(section: &mut ModalitySection, rng: &mut SplitMix64, dense_x: &mut [f64]) {
    // Two 32-site LD blocks (64 common sites, ~1,200 carriers/site) exercising LdDifflist.
    for block_idx in 0..2_usize {
        let mut anchor = Bitmap::new();
        for s in 0..SUBJECT_COUNT_U32 {
            if rng.next_u32(1000) < 295 {
                anchor.add(s);
            }
        }
        for offset in 0..32_usize {
            let site_idx = block_idx * 32 + offset;
            let mut carriers = anchor.clone();
            if offset > 0 {
                for _ in 0..24 {
                    let s = rng.next_u32(SUBJECT_COUNT_U32);
                    if carriers.contains(s) {
                        carriers.remove(s);
                    } else {
                        carriers.add(s);
                    }
                }
            }
            let mut hom_alt = Bitmap::new();
            let row_off = site_idx * SUBJECT_COUNT;
            for (rank, s) in carriers.iter().enumerate() {
                let is_hom = rank.is_multiple_of(8);
                if is_hom {
                    hom_alt.add(s);
                    dense_x[row_off + s as usize] = 2.0;
                } else {
                    dense_x[row_off + s as usize] = 1.0;
                }
            }
            let phased = carriers.clone();
            let pass = carriers.clone();
            section.sites.push(
                SitePlane::new(site_idx as u32, carriers, hom_alt, phased, pass, vec![]).unwrap(),
            );
        }
    }
}

fn build_rare_sites(section: &mut ModalitySection, rng: &mut SplitMix64, dense_x: &mut [f64]) {
    for site_idx in COMMON_SITE_COUNT..SITE_COUNT {
        let rare_ord = site_idx - COMMON_SITE_COUNT;
        let k_target = if rare_ord < 128 {
            1
        } else if rare_ord < 288 {
            8
        } else {
            48
        };
        let mut carriers = Bitmap::new();
        while (carriers.cardinality() as usize) < k_target {
            carriers.add(rng.next_u32(SUBJECT_COUNT_U32));
        }
        let mut hom_alt = Bitmap::new();
        let mut gq_bins = Vec::with_capacity(k_target);
        let row_off = site_idx * SUBJECT_COUNT;
        for (rank, s) in carriers.iter().enumerate() {
            let is_hom = k_target >= 8 && rank.is_multiple_of(16);
            if is_hom {
                hom_alt.add(s);
                dense_x[row_off + s as usize] = 2.0;
            } else {
                dense_x[row_off + s as usize] = 1.0;
            }
            gq_bins.push(10 + (rank % 5) as u8);
        }
        let phased = carriers.clone();
        let pass = carriers.clone();
        section.sites.push(
            SitePlane::new(site_idx as u32, carriers, hom_alt, phased, pass, gq_bins).unwrap(),
        );
    }
}

fn build_wave4_fixture() -> Wave4Fixture {
    let mut rng = SplitMix64(0x0004_0960_0512);
    let window = WindowId {
        contig: ContigId(1),
        window_idx: 20,
    };
    let win_start = window.start_pos_0based() as u32;
    let stripe = SubjectStripeId(0);
    let modality = ModalitySlot::SrsWgs;
    let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
    let coord = CoordSystemDigest::from_descriptor("GRCh38.p14");

    let mut builder = SuperTileBuilder::with_allele_capacity(tile_id, SITE_COUNT);
    let common_target = 20_usize;
    let rare_target = 300_usize;
    let mut common_uid = None;
    let mut common_pos = 0_u32;
    let mut rare_uid = None;
    let mut rare_pos = 0_u32;

    for i in 0..SITE_COUNT {
        let pos = win_start + (i as u32) * 120;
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
        assert_eq!(idx, i as u32);
        if i == common_target {
            common_uid = Some(uid);
            common_pos = pos;
        }
        if i == rare_target {
            rare_uid = Some(uid);
            rare_pos = pos;
        }
    }

    let callability = build_callability(window);
    let mut section = ModalitySection::new(stripe, modality, callability);
    let mut dense_x = vec![0.0_f64; SITE_COUNT * SUBJECT_COUNT];
    build_common_sites(&mut section, &mut rng, &mut dense_x);
    build_rare_sites(&mut section, &mut rng, &mut dense_x);
    section.stars.push(StarEntry {
        pos_0based: common_pos,
        star_het: (0..32_u32).collect(),
        star_hom: Bitmap::new(),
    });
    section.stars.push(StarEntry {
        pos_0based: rare_pos,
        star_het: (64..96_u32).collect(),
        star_hom: Bitmap::new(),
    });

    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();
    let tile = builder.build().unwrap();
    let wire = tile.encode_wire().unwrap();

    Wave4Fixture {
        stripe,
        modality,
        tile,
        wire,
        dense_x,
        common_uid: common_uid.unwrap(),
        common_pos,
        rare_uid: rare_uid.unwrap(),
        rare_pos,
    }
}

fn dense_xw(dense_x: &[f64], weights: &[f64], out_scores: &mut [f64]) {
    out_scores.fill(0.0);
    for site in 0..SITE_COUNT {
        let x_row = &dense_x[site * SUBJECT_COUNT..(site + 1) * SUBJECT_COUNT];
        let w_row = &weights[site * TRAIT_COUNT..(site + 1) * TRAIT_COUNT];
        for (s, &x) in x_row.iter().enumerate() {
            let dst = &mut out_scores[s * TRAIT_COUNT..(s + 1) * TRAIT_COUNT];
            for (d, &w) in dst.iter_mut().zip(w_row.iter()) {
                *d += x * w;
            }
        }
    }
}

fn dense_xty(dense_x: &[f64], phenotypes: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0_f64; SITE_COUNT * TRAIT_COUNT];
    for site in 0..SITE_COUNT {
        let x_row = &dense_x[site * SUBJECT_COUNT..(site + 1) * SUBJECT_COUNT];
        let dst = &mut out[site * TRAIT_COUNT..(site + 1) * TRAIT_COUNT];
        for (s, &x) in x_row.iter().enumerate() {
            let y_row = &phenotypes[s * TRAIT_COUNT..(s + 1) * TRAIT_COUNT];
            for (d, &y) in dst.iter_mut().zip(y_row.iter()) {
                *d += x * y;
            }
        }
    }
    out
}

fn slice_u64<'a>(wire: &'a [u8], range: &Range<u64>) -> &'a [u8] {
    &wire[range.start as usize..range.end as usize]
}

fn range_read_single_locus(
    wire: &[u8],
    stripe: SubjectStripeId,
    allele_uid: AlleleUid,
    min_band: CallabilityBand,
    config: &CascadeConfig,
) -> (CascadeCounts, u64) {
    let file_len = wire.len() as u64;
    let init_len = wire.len().min(4_096);
    let (prefix, mut fetched) = match parse_tile_prefix(&wire[..init_len], file_len).unwrap() {
        PrefixParseOutcome::Ready(idx) => (idx, init_len as u64),
        PrefixParseOutcome::NeedMoreBytes { required_len } => {
            let req = required_len as usize;
            let PrefixParseOutcome::Ready(idx) = parse_tile_prefix(&wire[..req], file_len).unwrap()
            else {
                panic!("prefix did not converge");
            };
            (idx, required_len)
        }
    };

    let allele_idx = prefix.allele_index(&allele_uid).unwrap();
    let pos = prefix.allele_pos(allele_idx).unwrap();
    let entries = prefix.section_entries_for_stripe(stripe).unwrap();
    let mut leaf_slices = Vec::with_capacity(entries.len());

    for entry in &entries {
        let sec_off = u64::from(entry.file_offset);
        let subtoc_bytes = slice_u64(wire, &(sec_off..sec_off + SECTION_SUBTOC_LEN as u64));
        fetched += subtoc_bytes.len() as u64;
        let subtoc = SectionSubToc::parse(subtoc_bytes).unwrap();

        let dirs = plan_section_dir_ranges(sec_off, &subtoc);
        let header_prefix = slice_u64(wire, &dirs.header_prefix);
        let mut sites_dir = slice_u64(wire, &dirs.sites_dir);
        if let Some(exact) = wstp_dir_required_range(sec_off, &subtoc, sites_dir).unwrap() {
            sites_dir = slice_u64(wire, &exact);
        }
        let tail = slice_u64(wire, &dirs.tail);
        fetched += (header_prefix.len() + sites_dir.len() + tail.len()) as u64;

        let plan =
            plan_locus_leaf_ranges(sec_off, &subtoc, header_prefix, sites_dir, pos, allele_idx)
                .unwrap();
        let wbsi_subblock = plan.wbsi_subblock.as_ref().map_or(&[][..], |r| {
            let b = slice_u64(wire, &r.range);
            fetched += b.len() as u64;
            b
        });
        let site_block = plan.site_block.as_ref().map(|r| {
            let b = slice_u64(wire, &r.range);
            fetched += b.len() as u64;
            (r.kind, b)
        });
        leaf_slices.push(SectionLeafBytes {
            subtoc,
            header_prefix,
            wbsi_subblock,
            site_block,
            tail,
        });
    }

    let counts = eval_locus_counts_from_leaf_bytes(
        prefix.window(),
        stripe,
        pos,
        allele_idx,
        min_band,
        None,
        config,
        &leaf_slices,
    )
    .unwrap();
    (counts, fetched)
}

fn shared_fixture() -> &'static Wave4Fixture {
    static FIXTURE: std::sync::OnceLock<Wave4Fixture> = std::sync::OnceLock::new();
    FIXTURE.get_or_init(build_wave4_fixture)
}

fn bench_wave4_scrub(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();
    let fixture = shared_fixture();
    let single_shred = Bitmap::of(&[64]);
    let batch_shred: Bitmap = (0..SUBJECT_COUNT_U32).step_by(64).collect();

    SUMMARY_ONCE.call_once(|| {
        let mut copy = fixture.tile.clone();
        let report = copy.scrub_subjects(&batch_shred).unwrap();
        assert_eq!(report.scrubbed_subjects, batch_shred.cardinality());
        eprintln!(
            "\n=== Wave 4 GDPR Scrub (4,096 subjects x 512 sites, .wtl = {} B) ===\n  \
             batch(64): scrubbed={}, pruned_alleles={}, remaining_alleles={}",
            fixture.wire.len(),
            report.scrubbed_subjects,
            report.pruned_alleles.len(),
            report.remaining_alleles,
        );
    });

    let mut group = c.benchmark_group("wave4_gdpr_scrub");
    group.sample_size(10);
    group.throughput(Throughput::Elements(SITE_COUNT as u64));
    for (label, mask) in [
        ("scrub_1_subject_4096x512", &single_shred),
        ("scrub_64_subjects_4096x512", &batch_shred),
    ] {
        group.bench_function(label, |b| {
            b.iter_batched(
                || fixture.tile.clone(),
                |mut tile| tile.scrub_subjects(black_box(mask)).unwrap(),
                BatchSize::LargeInput,
            );
        });
    }
    group.finish();
}

fn verify_matmul_parity(
    fixture: &Wave4Fixture,
    view: &SuperTileView<&[u8]>,
    weights_flat: &[f64],
    trait_weights: &[TraitWeights<'_>],
    phenotypes: &[f64],
) -> (f64, f64) {
    let mut xw_wire = vec![0.0_f64; SUBJECT_COUNT * TRAIT_COUNT];
    score_batch_xw_wire(
        view,
        fixture.stripe,
        fixture.modality,
        trait_weights,
        TRAIT_COUNT,
        SUBJECT_COUNT,
        &mut xw_wire,
    )
    .unwrap();
    let mut xw_dense = vec![0.0_f64; SUBJECT_COUNT * TRAIT_COUNT];
    dense_xw(&fixture.dense_x, weights_flat, &mut xw_dense);
    let max_xw_err = xw_wire
        .iter()
        .zip(&xw_dense)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0_f64, f64::max);
    assert!(max_xw_err < 1e-9, "XW mismatch: max_err={max_xw_err}");

    let xty_wire = gwas_xty_wire(
        view,
        fixture.stripe,
        fixture.modality,
        phenotypes,
        TRAIT_COUNT,
        SUBJECT_COUNT,
    )
    .unwrap();
    let xty_dense = dense_xty(&fixture.dense_x, phenotypes);
    assert_eq!(xty_wire.len(), SITE_COUNT);
    let mut max_xty_err = 0.0_f64;
    for (site_idx, row) in &xty_wire {
        let base = (*site_idx as usize) * TRAIT_COUNT;
        for (t, &v) in row.iter().enumerate() {
            max_xty_err = max_xty_err.max((v - xty_dense[base + t]).abs());
        }
    }
    assert!(max_xty_err < 1e-9, "X^TY mismatch: max_err={max_xty_err}");
    (max_xw_err, max_xty_err)
}

fn bench_wave4_matmul(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();
    let fixture = shared_fixture();
    let view = SuperTileView::open_trusted(fixture.wire.as_slice()).unwrap();

    let mut rng = SplitMix64(0xBEEF_0016);
    let weights_flat: Vec<f64> = (0..SITE_COUNT * TRAIT_COUNT)
        .map(|_| rng.next_unit_f64())
        .collect();
    let trait_weights: Vec<TraitWeights<'_>> = (0..SITE_COUNT)
        .map(|idx| TraitWeights {
            allele_idx: idx as u32,
            weights: &weights_flat[idx * TRAIT_COUNT..(idx + 1) * TRAIT_COUNT],
        })
        .collect();
    let phenotypes: Vec<f64> = (0..SUBJECT_COUNT * TRAIT_COUNT)
        .map(|_| rng.next_unit_f64())
        .collect();

    let (max_xw_err, max_xty_err) =
        verify_matmul_parity(fixture, &view, &weights_flat, &trait_weights, &phenotypes);

    SUMMARY_ONCE.call_once(|| {
        eprintln!(
            "=== Wave 4 Compressive Matmul Parity (4,096 subjects x 512 sites x K={TRAIT_COUNT}) ===\n  \
             max |XW_wire - XW_dense| = {max_xw_err:.2e}, max |X^TY_wire - X^TY_dense| = {max_xty_err:.2e}"
        );
    });

    let mut group = c.benchmark_group("wave4_compressive_matmul");
    group.sample_size(10);
    group.throughput(Throughput::Elements(
        (SUBJECT_COUNT * SITE_COUNT * TRAIT_COUNT) as u64,
    ));
    group.bench_function("score_batch_xw_wire_k16", |b| {
        let mut out = vec![0.0_f64; SUBJECT_COUNT * TRAIT_COUNT];
        b.iter(|| {
            out.fill(0.0);
            score_batch_xw_wire(
                black_box(&view),
                fixture.stripe,
                fixture.modality,
                black_box(&trait_weights),
                TRAIT_COUNT,
                SUBJECT_COUNT,
                &mut out,
            )
            .unwrap();
            out[0]
        });
    });
    group.bench_function("score_batch_xw_dense_f64_k16", |b| {
        let mut out = vec![0.0_f64; SUBJECT_COUNT * TRAIT_COUNT];
        b.iter(|| {
            dense_xw(
                black_box(&fixture.dense_x),
                black_box(&weights_flat),
                &mut out,
            );
            out[0]
        });
    });
    group.bench_function("gwas_xty_wire_k16", |b| {
        b.iter(|| {
            gwas_xty_wire(
                black_box(&view),
                fixture.stripe,
                fixture.modality,
                black_box(&phenotypes),
                TRAIT_COUNT,
                SUBJECT_COUNT,
            )
            .unwrap()
        });
    });
    group.bench_function("gwas_xty_dense_f64_k16", |b| {
        b.iter(|| dense_xty(black_box(&fixture.dense_x), black_box(&phenotypes)));
    });
    group.finish();
}

fn bench_wave4_range_read(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();
    let fixture = shared_fixture();
    let prec = PrecedenceOrder::default_for_class(VariantClass::Snv);
    let full_view = SuperTileView::open(fixture.wire.as_slice()).unwrap();

    let targets = [
        ("common", fixture.common_uid, fixture.common_pos),
        ("rare", fixture.rare_uid, fixture.rare_pos),
    ];

    let mut group = c.benchmark_group("wave4_range_read_single_locus");
    group.throughput(Throughput::Elements(u64::from(SUBJECT_COUNT_U32)));
    for (label, uid, pos) in targets {
        let cfg = CascadeConfig::autosomal(prec, pos);
        let query = LocusQuery {
            stripe: fixture.stripe,
            allele_uid: uid,
            min_band: CallabilityBand::Band3HighPass,
            active_mask: None,
        };
        let full_counts = full_view.query_locus_counts(&query, &cfg).unwrap();
        let (rr_counts, fetched_bytes) = range_read_single_locus(
            &fixture.wire,
            fixture.stripe,
            uid,
            CallabilityBand::Band3HighPass,
            &cfg,
        );
        assert_eq!(rr_counts, full_counts);

        if label == "common" {
            SUMMARY_ONCE.call_once(|| {
                eprintln!(
                    "=== Wave 4 Range-Read Partial Single-Locus I/O (full .wtl = {} B, common fetched = {fetched_bytes} B) ===",
                    fixture.wire.len(),
                );
            });
        }

        group.bench_function(format!("range_read_plan_and_eval_{label}"), |b| {
            b.iter(|| {
                range_read_single_locus(
                    black_box(&fixture.wire),
                    fixture.stripe,
                    uid,
                    CallabilityBand::Band3HighPass,
                    black_box(&cfg),
                )
            });
        });
        group.bench_function(format!("full_view_open_and_query_{label}"), |b| {
            b.iter(|| {
                let view = SuperTileView::open(black_box(fixture.wire.as_slice())).unwrap();
                view.query_locus_counts(black_box(&query), black_box(&cfg))
                    .unwrap()
            });
        });
    }
    group.finish();
}

criterion_group!(
    benches,
    bench_wave4_scrub,
    bench_wave4_matmul,
    bench_wave4_range_read,
);
criterion_main!(benches);
