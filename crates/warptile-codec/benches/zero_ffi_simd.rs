//! Criterion benchmarks for Issue #21 (zero-copy `RoaringStripeView`, Harley-Seal 15:4 CSA,
//! Four-Russians `NibbleLut` + fused QC/dot) and Issue #22 (`WSYL` 64-site haplotype syllables).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss
)]

use std::hint::black_box;
use std::sync::Once;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use warptile_codec::{
    BitSlicedProjection, CommonPlaneBlock, CommonSiteRef, NibbleLut, RoaringStripeView,
    STRIPE_WORD_COUNT, WsylBlock, WsylSiteInput, bitmap_from_words, harley_seal_and_popcnt,
    harley_seal_diploid_dot, harley_seal_diploid_gram, harley_seal_popcnt,
};
use warptile_codec::{Portable, RoaringBitmap as Bitmap};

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
}

fn rand_words(seed: u64, len: usize) -> Vec<u64> {
    let mut rng = SplitMix64(seed);
    (0..len).map(|_| rng.next_u64()).collect()
}

fn bench_roaring_view_vs_croaring(c: &mut Criterion) {
    let mut group = c.benchmark_group("roaring_view_vs_croaring");
    let array_bm: Bitmap = (0_u32..512).map(|i| i * 127).collect();
    let mut bitmap_bm: Bitmap = (0_u32..65_536).filter(|x| x % 3 == 0).collect();
    bitmap_bm.run_optimize();
    let mut run_bm = Bitmap::new();
    run_bm.add_range(0..65_000);
    run_bm.run_optimize();

    let active = vec![u64::MAX; STRIPE_WORD_COUNT];
    let mut out = vec![0_u64; STRIPE_WORD_COUNT];

    for (name, bm) in [
        ("array_512", &array_bm),
        ("bitmap_21k", &bitmap_bm),
        ("run_65k", &run_bm),
    ] {
        let wire = bm.serialize::<Portable>();
        group.throughput(Throughput::Elements(65_536));
        group.bench_with_input(
            BenchmarkId::new("croaring_ffi_fill", name),
            &wire,
            |b, w| {
                b.iter(|| {
                    let decoded = Bitmap::try_deserialize::<Portable>(black_box(w)).unwrap();
                    out.fill(0);
                    decoded.word_range_to_bitset(0, &mut out);
                    black_box(out[0])
                });
            },
        );
        group.bench_with_input(
            BenchmarkId::new("roaring_view_zero_copy_fill", name),
            &wire,
            |b, w| {
                b.iter(|| {
                    let view = RoaringStripeView::parse(black_box(w)).unwrap();
                    view.fill_words(&mut out);
                    black_box(out[0])
                });
            },
        );
        group.bench_with_input(
            BenchmarkId::new("roaring_view_complement", name),
            &wire,
            |b, w| {
                b.iter(|| {
                    let view = RoaringStripeView::parse(black_box(w)).unwrap();
                    view.fill_complement_words(&active, &mut out);
                    black_box(out[0])
                });
            },
        );
        group.bench_with_input(
            BenchmarkId::new("roaring_view_contains", name),
            &wire,
            |b, w| {
                b.iter(|| {
                    let view = RoaringStripeView::parse(black_box(w)).unwrap();
                    black_box(view.contains(black_box(32_768)))
                });
            },
        );
    }
    group.finish();
}

fn bench_harley_seal_csa(c: &mut Criterion) {
    let mut group = c.benchmark_group("harley_seal_csa_65536");
    let a = rand_words(11, STRIPE_WORD_COUNT);
    let b = rand_words(22, STRIPE_WORD_COUNT);
    let pairs_a: Vec<[u64; 2]> = a.iter().zip(&b).map(|(&x, &y)| [x, y]).collect();
    let pairs_b: Vec<[u64; 2]> = b
        .iter()
        .zip(rand_words(33, STRIPE_WORD_COUNT))
        .map(|(&x, y)| [x, y])
        .collect();
    let a_het: Vec<u64> = a.iter().zip(&b).map(|(&x, &y)| x & !y).collect();
    let b_het: Vec<u64> = b.iter().zip(&a).map(|(&x, &y)| x & !y).collect();
    let b_hom: Vec<u64> = b.iter().zip(&a).map(|(&x, &y)| x & y).collect();

    group.throughput(Throughput::Elements(65_536));
    group.bench_function("scalar_popcnt", |bench| {
        bench.iter(|| {
            black_box(
                black_box(&a)
                    .iter()
                    .map(|w| u64::from(w.count_ones()))
                    .sum::<u64>(),
            )
        });
    });
    group.bench_function("harley_seal_popcnt", |bench| {
        bench.iter(|| black_box(harley_seal_popcnt(black_box(&a))));
    });
    group.bench_function("scalar_and_popcnt", |bench| {
        bench.iter(|| {
            black_box(
                black_box(&a)
                    .iter()
                    .zip(black_box(&b))
                    .map(|(&x, &y)| u64::from((x & y).count_ones()))
                    .sum::<u64>(),
            )
        });
    });
    group.bench_function("harley_seal_and_popcnt", |bench| {
        bench.iter(|| black_box(harley_seal_and_popcnt(black_box(&a), black_box(&b))));
    });
    group.bench_function("scalar_ld_diploid_dot", |bench| {
        bench.iter(|| {
            let (mut both, mut unlike) = (0_u64, 0_u64);
            for (&[ha, ta], &[hb, tb]) in black_box(&pairs_a).iter().zip(black_box(&pairs_b)) {
                let m = ha & hb;
                both += u64::from(m.count_ones());
                unlike += u64::from((m & (ta ^ tb)).count_ones());
            }
            black_box((both, unlike))
        });
    });
    group.bench_function("harley_seal_ld_diploid_dot", |bench| {
        bench.iter(|| {
            black_box(harley_seal_diploid_dot(
                black_box(&pairs_a),
                black_box(&pairs_b),
            ))
        });
    });
    group.bench_function("harley_seal_diploid_gram", |bench| {
        bench.iter(|| {
            black_box(harley_seal_diploid_gram(
                black_box(&a_het),
                black_box(&b),
                black_box(&b_het),
                black_box(&b_hom),
            ))
        });
    });
    group.finish();
}

fn bench_nibble_lut_vs_tzcnt(c: &mut Criterion) {
    let mut group = c.benchmark_group("nibble_lut_vs_tzcnt_65536");
    let n = 65_536_usize;
    let ys1: Vec<[f64; 1]> = (0..n).map(|i| [(i as f64 * 0.017).sin()]).collect();
    let ys4: Vec<[f64; 4]> = (0..n)
        .map(|i| {
            let f = i as f64;
            [(f * 0.017).sin(), (f * 0.031).cos(), (f % 11.0) - 5.0, 1.0]
        })
        .collect();
    let lut1 = NibbleLut::new(&ys1);
    let lut4 = NibbleLut::new(&ys4);
    let col0: Vec<f64> = ys1.iter().map(|r| r[0]).collect();
    let bitsliced = BitSlicedProjection::from_column(&col0);

    let mut rng = SplitMix64(9_001);
    let mut het = vec![0_u64; STRIPE_WORD_COUNT];
    let mut hom = vec![0_u64; STRIPE_WORD_COUNT];
    let called = vec![u64::MAX; STRIPE_WORD_COUNT];
    // MAF = 0.35 -> ~45.5% het, ~12.25% hom_alt
    for s in 0..n {
        let r = rng.next_u64() % 1000;
        let (w, bit) = (s >> 6, 1_u64 << (s & 63));
        if r < 122 {
            hom[w] |= bit;
        } else if r < 577 {
            het[w] |= bit;
        }
    }

    group.throughput(Throughput::Elements(n as u64));
    group.bench_function("scalar_tzcnt_1trait_maf35", |bench| {
        bench.iter(|| {
            let mut sum = 0.0_f64;
            for (w_idx, (&hw, &dw)) in black_box(&het).iter().zip(black_box(&hom)).enumerate() {
                let base = w_idx * 64;
                let mut m = hw;
                while m != 0 {
                    let b = m.trailing_zeros() as usize;
                    m &= m - 1;
                    sum += ys1[base + b][0];
                }
                let mut m = dw;
                while m != 0 {
                    let b = m.trailing_zeros() as usize;
                    m &= m - 1;
                    sum += 2.0 * ys1[base + b][0];
                }
            }
            black_box(sum)
        });
    });
    group.bench_function("nibble_lut_1trait_maf35", |bench| {
        bench.iter(|| black_box(lut1.dot_diploid(black_box(&het), black_box(&hom))));
    });
    group.bench_function("nibble_lut_1trait_fused_qc_dot", |bench| {
        bench.iter(|| {
            black_box(lut1.fused_qc_and_dot(black_box(&het), black_box(&hom), black_box(&called)))
        });
    });
    group.bench_function("nibble_lut_4trait_fused_qc_dot", |bench| {
        bench.iter(|| {
            black_box(lut4.fused_qc_and_dot(black_box(&het), black_box(&hom), black_box(&called)))
        });
    });
    group.bench_function("bitsliced_16bit_csa_screen", |bench| {
        bench.iter(|| black_box(bitsliced.dot_diploid(black_box(&het), black_box(&hom))));
    });
    group.finish();
}

fn build_wsyl_fixture(universe: u32, n_sites: usize) -> (Vec<Vec<u64>>, Vec<Vec<u64>>) {
    let words = (universe as usize).div_ceil(64);
    let n_founders = 128_usize;
    let mut rng = SplitMix64(0xCAFE_BABE_1234_5678);
    let founders: Vec<u64> = (0..n_founders).map(|_| rng.next_u64()).collect();
    let mut h0_words = vec![vec![0_u64; words]; n_sites];
    let mut h1_words = vec![vec![0_u64; words]; n_sites];
    for s in 0..universe as usize {
        let mut f0 = founders[(rng.next_u64() as usize) % n_founders];
        let mut f1 = founders[(rng.next_u64() as usize) % n_founders];
        if rng.next_u64().is_multiple_of(50) {
            f0 ^= 1_u64 << (rng.next_u64() % 64);
        }
        if rng.next_u64().is_multiple_of(50) {
            f1 ^= 1_u64 << (rng.next_u64() % 64);
        }
        let (w, mask) = (s >> 6, 1_u64 << (s & 63));
        for b in 0..n_sites {
            if (f0 >> b) & 1 != 0 {
                h0_words[b][w] |= mask;
            }
            if (f1 >> b) & 1 != 0 {
                h1_words[b][w] |= mask;
            }
        }
    }
    (h0_words, h1_words)
}

fn bench_wsyl_vs_wcmp(c: &mut Criterion) {
    static PRINT_ONCE: Once = Once::new();
    let mut group = c.benchmark_group("wsyl_vs_wcmp_64sites_3202");
    let universe = 3_202_u32;
    let n_sites = 64_usize;
    let (h0_words, h1_words) = build_wsyl_fixture(universe, n_sites);

    let wsyl_inputs: Vec<WsylSiteInput<'_>> = (0..n_sites)
        .map(|b| WsylSiteInput {
            site_key: b as u32,
            hap0: &h0_words[b],
            hap1: &h1_words[b],
            unphased: &[],
        })
        .collect();
    let wsyl_block = WsylBlock::encode(universe, &wsyl_inputs).unwrap();
    let wsyl_wire = wsyl_block.encode_wire().unwrap();

    // Build equivalent two 32-site phased-haplotype WCMP CommonPlaneBlocks for size comparison.
    let bitmaps: Vec<(Bitmap, Bitmap, Bitmap)> = (0..n_sites)
        .map(|b| {
            let car_w: Vec<u64> = h0_words[b]
                .iter()
                .zip(&h1_words[b])
                .map(|(&a, &c)| a | c)
                .collect();
            let hom_w: Vec<u64> = h0_words[b]
                .iter()
                .zip(&h1_words[b])
                .map(|(&a, &c)| a & c)
                .collect();
            let first_w: Vec<u64> = h0_words[b]
                .iter()
                .zip(&h1_words[b])
                .map(|(&a, &c)| a & !c)
                .collect();
            (
                bitmap_from_words(&car_w),
                bitmap_from_words(&hom_w),
                bitmap_from_words(&first_w),
            )
        })
        .collect();
    let refs: Vec<CommonSiteRef<'_>> = bitmaps
        .iter()
        .enumerate()
        .map(|(b, (carriers, hom_alt, first))| CommonSiteRef {
            site_key: b as u32,
            carriers,
            hom_alt,
            phased: carriers,
            pass: carriers,
            first: Some(first),
        })
        .collect();
    let wcmp_b0 = CommonPlaneBlock::encode_refs(universe, &refs[..32])
        .unwrap()
        .bytes;
    let wcmp_b1 = CommonPlaneBlock::encode_refs(universe, &refs[32..])
        .unwrap()
        .bytes;
    let zstd_first = warptile_codec::compress_plane_block(&wcmp_b0).unwrap();
    let zstd_second = warptile_codec::compress_plane_block(&wcmp_b1).unwrap();
    let wcmp_total = zstd_first.len() + zstd_second.len();

    PRINT_ONCE.call_once(|| {
        let pct = 100.0 * (1.0 - (wsyl_wire.len() as f64) / (wcmp_total as f64));
        eprintln!(
            "[WSYL vs WCMP+Zstd (3,202 subjects x 64 phased LD sites, U={})]: WSYL={} B vs WCMP={} B ({pct:.1}% smaller)",
            wsyl_block.dict().len(),
            wsyl_wire.len(),
            wcmp_total,
        );
    });

    let ys: Vec<[f64; 1]> = (0..universe as usize)
        .map(|s| [(s as f64 * 0.13).sin()])
        .collect();
    let sub10: Vec<u16> = (0..universe as u16).step_by(10).collect();
    let ys_sub10: Vec<[f64; 1]> = sub10.iter().map(|&s| ys[usize::from(s)]).collect();

    group.throughput(Throughput::Elements(u64::from(universe) * (n_sites as u64)));
    group.bench_function("wsyl_decode_wire", |bench| {
        bench.iter(|| black_box(WsylBlock::decode_wire(black_box(&wsyl_wire)).unwrap()));
    });
    group.bench_function("wsyl_mailman_xty_100pct", |bench| {
        bench.iter(|| black_box(wsyl_block.mailman_xty(black_box(&ys)).unwrap()));
    });
    group.bench_function("wsyl_mailman_xty_10pct_samples", |bench| {
        bench.iter(|| {
            black_box(
                wsyl_block
                    .mailman_xty_subset(black_box(&sub10), black_box(&ys_sub10))
                    .unwrap(),
            )
        });
    });
    group.bench_function("wcmp_decode_sites_2x32", |bench| {
        bench.iter(|| {
            let a = CommonPlaneBlock::decode_sites(black_box(&zstd_first)).unwrap();
            let b = CommonPlaneBlock::decode_sites(black_box(&zstd_second)).unwrap();
            black_box((a.1.len(), b.1.len()))
        });
    });
    group.finish();
}

criterion_group!(
    benches,
    bench_roaring_view_vs_croaring,
    bench_harley_seal_csa,
    bench_nibble_lut_vs_tzcnt,
    bench_wsyl_vs_wcmp
);
criterion_main!(benches);
