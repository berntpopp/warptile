//! Parity and property tests for zero-copy [`RoaringStripeView`], [`InlineRareList`],
//! Harley-Seal 15:4 CSA SIMD kernels, [`NibbleLut`], [`BitSlicedProjection`], and [`WsylBlock`].

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use croaring::{Bitmap, Portable};
use proptest::prelude::*;
use warptile_codec::{
    BitSlicedProjection, EMPTY_PORTABLE_ROARING, InlineRareList, NibbleLut, RoaringStripeView,
    STRIPE_WORD_COUNT, WsylBlock, WsylSiteInput, harley_seal_and_popcnt,
    harley_seal_diploid_counts, harley_seal_diploid_dot, harley_seal_diploid_gram,
    harley_seal_popcnt,
};

fn rand_words(seed: u64, len: usize) -> Vec<u64> {
    let mut state = seed;
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            state
        })
        .collect()
}

fn check_view_parity(mut bm: Bitmap) {
    for optimize in [false, true] {
        if optimize {
            bm.run_optimize();
        }
        let wire = bm.serialize::<Portable>();
        let view = RoaringStripeView::parse(&wire).unwrap();
        assert_eq!(view.is_empty(), bm.is_empty());
        assert_eq!(u64::from(view.cardinality()), bm.cardinality());
        assert_eq!(view.minimum().map(u32::from), bm.minimum());
        assert_eq!(view.maximum().map(u32::from), bm.maximum());

        let mut expected_words = vec![0_u64; STRIPE_WORD_COUNT];
        bm.word_range_to_bitset(0, &mut expected_words);
        let mut got_words = vec![u64::MAX; STRIPE_WORD_COUNT];
        view.fill_words(&mut got_words);
        assert_eq!(got_words, expected_words);

        let mut ids = Vec::new();
        view.for_each_id(|id| ids.push(u32::from(id)));
        assert_eq!(ids, bm.to_vec());

        for probe in [0_u16, 1, 63, 64, 511, 4096, 32767, 65534, 65535] {
            assert_eq!(view.contains(probe), bm.contains(u32::from(probe)));
        }

        let active: Vec<u64> = (0..STRIPE_WORD_COUNT)
            .map(|i| 0xA5A5_5A5A_F00F_0FF0_u64.rotate_left(u32::try_from(i % 64).unwrap()))
            .collect();
        let mut comp = vec![0_u64; STRIPE_WORD_COUNT];
        view.fill_complement_words(&active, &mut comp);
        let want_comp: Vec<u64> = active
            .iter()
            .zip(&expected_words)
            .map(|(&a, &e)| a & !e)
            .collect();
        assert_eq!(comp, want_comp);

        let mut or_words = active.clone();
        view.or_into_words(&mut or_words);
        let want_union: Vec<u64> = active
            .iter()
            .zip(&expected_words)
            .map(|(&a, &e)| a | e)
            .collect();
        assert_eq!(or_words, want_union);

        let mut xor_words = active.clone();
        view.xor_into_words(&mut xor_words);
        let want_symdiff: Vec<u64> = active
            .iter()
            .zip(&expected_words)
            .map(|(&a, &e)| a ^ e)
            .collect();
        assert_eq!(xor_words, want_symdiff);

        let want_and_card: u64 = active
            .iter()
            .zip(&expected_words)
            .map(|(&a, &e)| u64::from((a & e).count_ones()))
            .sum();
        assert_eq!(view.and_cardinality_words(&active), want_and_card);
    }
}

#[test]
fn roaring_stripe_view_matches_croaring_across_all_container_types() {
    check_view_parity(Bitmap::new());
    check_view_parity(Bitmap::of(&[0, 5, 63, 64, 1_000, 65_535]));
    let arr_max: Bitmap = (0_u32..4_096).map(|i| i * 16).collect();
    check_view_parity(arr_max);
    let dense: Bitmap = (0_u32..65_536).filter(|x| x % 3 == 0).collect();
    check_view_parity(dense);
    check_view_parity(Bitmap::from_range(0..65_536));
    let mut multi_run = Bitmap::new();
    multi_run.add_range(10..200);
    multi_run.add(500);
    multi_run.add_range(1_024..2_048);
    multi_run.add_range(65_500..65_536);
    check_view_parity(multi_run);
}

#[test]
fn rejects_out_of_stripe_and_corrupt_payloads() {
    let mut out_of_stripe = Bitmap::of(&[0, 65_536]);
    assert!(RoaringStripeView::parse(&out_of_stripe.serialize::<Portable>()).is_err());
    out_of_stripe.run_optimize();
    assert!(RoaringStripeView::parse(&out_of_stripe.serialize::<Portable>()).is_err());

    let high_only = Bitmap::of(&[65_536, 65_537]);
    assert!(RoaringStripeView::parse(&high_only.serialize::<Portable>()).is_err());
    assert!(RoaringStripeView::parse(&[]).is_err());
    assert!(RoaringStripeView::parse(&[0, 1, 2, 3]).is_err());
    let mut trailing = EMPTY_PORTABLE_ROARING.to_vec();
    trailing.push(0);
    assert!(RoaringStripeView::parse(&trailing).is_err());

    // H1: Reject unsorted Array container.
    let mut arr_wire = Bitmap::of(&[10, 20, 30]).serialize::<Portable>();
    arr_wire[16..18].copy_from_slice(&25_u16.to_le_bytes()); // [25, 20, 30]
    assert!(RoaringStripeView::parse(&arr_wire).is_err());

    // H1: Reject duplicate elements in Array container.
    let mut dup_wire = Bitmap::of(&[10, 20, 30]).serialize::<Portable>();
    dup_wire[18..20].copy_from_slice(&10_u16.to_le_bytes()); // [10, 10, 30]
    assert!(RoaringStripeView::parse(&dup_wire).is_err());

    // H1: Reject Bitmap container whose popcount != header cardinality.
    let dense: Bitmap = (0_u32..65_536).filter(|x| x % 3 == 0).collect();
    let mut bad_bm = dense.serialize::<Portable>();
    bad_bm[16] ^= 0xFF; // flip 8 bits without changing header card_m1
    assert!(RoaringStripeView::parse(&bad_bm).is_err());
}

#[test]
fn inline_rare_list_ops_match_bitmap() {
    let list = InlineRareList::from_sorted_u16s(&[0, 7, 63, 64, 511, 65_535]).unwrap();
    let sub = InlineRareList::from_sorted_u16s(&[7, 64, 65_535]).unwrap();
    assert!(sub.is_subset_of(&list));
    assert!(!list.is_subset_of(&sub));
    assert!(list.contains(64));
    assert!(!list.contains(65));
    assert_eq!(list.to_bitmap(), Bitmap::of(&[0, 7, 63, 64, 511, 65_535]));
}

#[test]
fn harley_seal_matches_scalar_across_all_lengths() {
    for len in [0, 1, 7, 15, 16, 17, 63, 64, 65, 128, 257, 1_024] {
        let lhs = rand_words(101 + len as u64, len);
        let rhs = rand_words(909 + len as u64, len);
        let mask = rand_words(555 + len as u64, len);

        let exp_pop: u64 = lhs.iter().map(|w| u64::from(w.count_ones())).sum();
        assert_eq!(harley_seal_popcnt(&lhs), exp_pop, "len={len}");

        let exp_and: u64 = lhs
            .iter()
            .zip(&rhs)
            .map(|(&x, &y)| u64::from((x & y).count_ones()))
            .sum();
        assert_eq!(harley_seal_and_popcnt(&lhs, &rhs), exp_and, "len={len}");

        let exp_c1: u64 = lhs
            .iter()
            .zip(&mask)
            .map(|(&x, &y)| u64::from((x & y).count_ones()))
            .sum();
        let exp_c2: u64 = rhs
            .iter()
            .zip(&mask)
            .map(|(&x, &y)| u64::from((x & y).count_ones()))
            .sum();
        assert_eq!(
            harley_seal_diploid_counts(&lhs, &rhs, &mask),
            [exp_c1, exp_c2],
            "len={len}"
        );

        let pairs_a: Vec<[u64; 2]> = lhs.iter().zip(&rhs).map(|(&x, &y)| [x, y]).collect();
        let pairs_b: Vec<[u64; 2]> = rhs.iter().zip(&mask).map(|(&x, &y)| [x, y]).collect();
        let (mut exp_both, mut exp_unlike) = (0_u64, 0_u64);
        for (&[ha, ta], &[hb, tb]) in pairs_a.iter().zip(&pairs_b) {
            let mm = ha & hb;
            exp_both += u64::from(mm.count_ones());
            exp_unlike += u64::from((mm & (ta ^ tb)).count_ones());
        }
        assert_eq!(
            harley_seal_diploid_dot(&pairs_a, &pairs_b),
            (exp_both, exp_unlike),
            "len={len}"
        );

        let a_het: Vec<u64> = lhs.iter().zip(&rhs).map(|(&x, &y)| x & !y).collect();
        let a_hom = rhs.clone();
        let b_het: Vec<u64> = mask.iter().zip(&lhs).map(|(&x, &y)| x & !y).collect();
        let b_hom: Vec<u64> = mask.iter().zip(&lhs).map(|(&x, &y)| x & y).collect();
        let mut exp_gram = 0_u64;
        for i in 0..len {
            for bit in 0..64 {
                let ga = ((a_het[i] >> bit) & 1) + 2 * ((a_hom[i] >> bit) & 1);
                let gb = ((b_het[i] >> bit) & 1) + 2 * ((b_hom[i] >> bit) & 1);
                exp_gram += ga * gb;
            }
        }
        assert_eq!(
            harley_seal_diploid_gram(&a_het, &a_hom, &b_het, &b_hom),
            exp_gram,
            "len={len}"
        );
    }
}

#[test]
fn nibble_lut_and_bitsliced_match_exact_dot_products() {
    let n = 3_202_usize;
    let words = n.div_ceil(64);
    let ys: Vec<[f64; 4]> = (0..n)
        .map(|i| {
            let f = f64::from(u32::try_from(i).unwrap());
            [
                (f * 0.13).sin(),
                (f * 0.27).cos() * 2.5,
                (f % 17.0) - 8.0,
                1.0,
            ]
        })
        .collect();
    let raw_het = rand_words(42, words);
    let raw_hom = rand_words(99, words);
    let mut called = rand_words(777, words);
    let rem = n % 64;
    if rem != 0 {
        *called.last_mut().unwrap() &= (1_u64 << rem) - 1;
    }
    let het: Vec<u64> = raw_het
        .iter()
        .zip(&raw_hom)
        .map(|(&h, &d)| h & !d)
        .collect();
    let hom = raw_hom;

    let lut = NibbleLut::new(&ys);
    let (stats, got) = lut.fused_qc_and_dot(&het, &hom, &called);
    let mut exp_dot = [0.0_f64; 4];
    let (mut exp_called, mut exp_het, mut exp_hom) = (0_u64, 0_u64, 0_u64);
    for (s, y) in ys.iter().enumerate() {
        let w = s >> 6;
        let bit = 1_u64 << (s & 63);
        if called[w] & bit == 0 {
            continue;
        }
        exp_called += 1;
        let d = if hom[w] & bit != 0 {
            exp_hom += 1;
            2.0
        } else if het[w] & bit != 0 {
            exp_het += 1;
            1.0
        } else {
            0.0
        };
        for t in 0..4 {
            exp_dot[t] += d * y[t];
        }
    }
    assert_eq!(stats.n_called, exp_called);
    assert_eq!(stats.n_het, exp_het);
    assert_eq!(stats.n_hom_alt, exp_hom);
    assert_eq!(stats.n_hom_ref, exp_called - exp_het - exp_hom);
    for t in 0..4 {
        assert!((got[t] - exp_dot[t]).abs() < 1e-10);
    }

    let col0: Vec<f64> = ys.iter().map(|r| r[0]).collect();
    let proj = BitSlicedProjection::from_column(&col0);
    let masked_het: Vec<u64> = het.iter().zip(&called).map(|(&h, &m)| h & m).collect();
    let masked_hom: Vec<u64> = hom.iter().zip(&called).map(|(&d, &m)| d & m).collect();
    let approx = proj.dot_diploid(&masked_het, &masked_hom);
    assert!((approx - exp_dot[0]).abs() < 0.05);

    // M3: Tail-word masking past n_subjects + mixed diploid/haploid AN & haploid 1/1 folding.
    let ys_tail: Vec<[f64; 1]> = vec![[1.0]; 100];
    let lut_tail = NibbleLut::new(&ys_tail);
    let all_ones = [u64::MAX; 2];
    let hap_mask = [0x0000_0000_0000_00FF_u64, 0]; // 8 haploid subjects (ids 0..8)
    // Mark all 8 haploid subjects as hom_alt (`1/1`) to verify they fold to 1 copy (not 2).
    let hom_hap = [0x0000_0000_0000_00FF_u64, 0];
    let het_dip = [0xFFFF_FFFF_FFFF_FF00_u64, u64::MAX];
    let (tail_stats, tail_dot) =
        lut_tail.fused_qc_and_dot_with_haploid(&het_dip, &hom_hap, &all_ones, &hap_mask);
    assert_eq!(tail_stats.n_called, 100);
    assert_eq!(tail_stats.n_haploid, 8);
    assert_eq!(tail_stats.n_het, 100);
    assert_eq!(tail_stats.n_hom_alt, 0);
    assert_eq!(tail_stats.an(), 192); // 2 * (100 - 8) + 8
    assert_eq!(tail_stats.ac(), 100); // 92 diploid het + 8 folded haploid 1/1 -> 1
    assert!((tail_dot[0] - 100.0).abs() < 1e-12);
    // Single haploid 1/1 subject: AC = 1, AN = 1, AF = 1.0, MAC = 0, dot = 1.0 * y[0].
    let (single_hap, single_dot) =
        lut_tail.fused_qc_and_dot_with_haploid(&[0, 0], &[1, 0], &[1, 0], &[1, 0]);
    assert_eq!(single_hap.n_called, 1);
    assert_eq!(single_hap.n_haploid, 1);
    assert_eq!(single_hap.ac(), 1);
    assert_eq!(single_hap.an(), 1);
    assert_eq!(single_hap.mac(), 0);
    assert!((single_hap.af() - 1.0).abs() < 1e-12);
    assert!((single_dot[0] - 1.0).abs() < 1e-12);

    // M5: BitSlicedProjection handles NaN, Inf, and subnormal values cleanly.
    let non_finite = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 3.0, -1.0];
    let nf_proj = BitSlicedProjection::from_column(&non_finite);
    assert!(nf_proj.scale().is_finite());
    assert!((nf_proj.dot_words(&[0b11111]) - 2.0).abs() < 1e-3);
    let tiny_proj = BitSlicedProjection::from_column(&[f64::MIN_POSITIVE, 0.0]);
    assert_eq!(tiny_proj.dot_words(&[0b11]), 0.0);
}

type SyntheticSite = (u32, Vec<u64>, Vec<u64>, Vec<u16>);

fn synthetic_founder_cohort(
    universe: u32,
    n_sites: usize,
    n_founders: usize,
) -> Vec<SyntheticSite> {
    let words = usize::try_from(universe).unwrap().div_ceil(64);
    let mut seed = 0x1234_5678_9abc_def0_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        seed ^ (seed >> 21)
    };
    let founders: Vec<u64> = (0..n_founders).map(|_| next()).collect();
    let mut h0_words = vec![vec![0_u64; words]; n_sites];
    let mut h1_words = vec![vec![0_u64; words]; n_sites];
    let mut unphased = vec![Vec::new(); n_sites];
    for s in 0..usize::try_from(universe).unwrap() {
        let mut f0 = founders[usize::try_from(next() % (n_founders as u64)).unwrap()];
        let mut f1 = founders[usize::try_from(next() % (n_founders as u64)).unwrap()];
        if next() % 100 == 0 {
            f0 ^= 1_u64 << (next() % (n_sites as u64));
        }
        if next() % 100 == 0 {
            f1 ^= 1_u64 << (next() % (n_sites as u64));
        }
        let w = s >> 6;
        let mask = 1_u64 << (s & 63);
        for b in 0..n_sites {
            if (f0 >> b) & 1 != 0 {
                h0_words[b][w] |= mask;
            }
            if (f1 >> b) & 1 != 0 {
                h1_words[b][w] |= mask;
            }
            if s % 97 == b && ((f0 ^ f1) >> b) & 1 != 0 {
                unphased[b].push(u16::try_from(s).unwrap());
            }
        }
    }
    (0..n_sites)
        .map(|b| {
            (
                u32::try_from(b * 3 + 10).unwrap(),
                h0_words[b].clone(),
                h1_words[b].clone(),
                unphased[b].clone(),
            )
        })
        .collect()
}

#[test]
fn wsyl_roundtrip_phase_mailman_subset_and_gdpr_scrub() {
    let universe = 3_202_u32;
    let raw = synthetic_founder_cohort(universe, 64, 64);
    let inputs: Vec<WsylSiteInput<'_>> = raw
        .iter()
        .map(|(k, h0, h1, u)| WsylSiteInput {
            site_key: *k,
            hap0: h0,
            hap1: h1,
            unphased: u,
        })
        .collect();

    let block = WsylBlock::encode(universe, &inputs).unwrap();
    let wire = block.encode_wire().unwrap();
    let decoded = WsylBlock::decode_wire(&wire).unwrap();
    assert_eq!(decoded, block);

    let expanded = decoded.decode_site_haplotypes();
    for (b, (key, h0, h1, unph)) in raw.iter().enumerate() {
        let (got0, got1) = expanded.get(key).unwrap();
        assert_eq!(got0, h0);
        assert_eq!(got1, h1);
        let b_u8 = u8::try_from(b).unwrap();
        for &s in unph {
            assert!(!decoded.is_phased(b_u8, s));
        }
    }

    let ys: Vec<[f64; 3]> = (0..usize::try_from(universe).unwrap())
        .map(|s| {
            let f = f64::from(u32::try_from(s).unwrap());
            [(f * 0.17).sin(), (f * 0.31).cos(), 1.0]
        })
        .collect();
    let mailman = decoded.mailman_xty(&ys).unwrap();
    for (b, row) in mailman.iter().enumerate() {
        let b_u8 = u8::try_from(b).unwrap();
        let mut exp = [0.0_f64; 3];
        for (s, y) in ys.iter().enumerate() {
            let d = f64::from(decoded.dosage(b_u8, u16::try_from(s).unwrap()));
            for t in 0..3 {
                exp[t] += d * y[t];
            }
        }
        for t in 0..3 {
            assert!((row[t] - exp[t]).abs() < 1e-12);
        }
    }
    assert!(decoded.mailman_xty(&ys[..10]).is_err());

    let subset: Vec<u16> = (0..3_202_u16).step_by(10).collect();
    let y_sub: Vec<[f64; 3]> = subset.iter().map(|&s| ys[usize::from(s)]).collect();
    let sub_mm = decoded.mailman_xty_subset(&subset, &y_sub).unwrap();
    assert!(decoded.mailman_xty_subset(&subset, &y_sub[..1]).is_err());
    let mut buf = Vec::new();
    for b in 0..64_u8 {
        decoded.subset_dosages(b, &subset, &mut buf);
        let mut exp = [0.0_f64; 3];
        for (&d, y) in buf.iter().zip(&y_sub) {
            for t in 0..3 {
                exp[t] += f64::from(d) * y[t];
            }
        }
        for t in 0..3 {
            assert!((sub_mm[usize::from(b)][t] - exp[t]).abs() < 1e-12);
        }
    }
    // LOW: Out-of-range site_bit (including >= 64) never panics.
    assert_eq!(decoded.haplotypes(64, 0), (false, false));
    assert_eq!(decoded.dosage(255, 0), 0);

    // H2: Unsorted GDPR scrub leaves zero unphased genotype residue.
    let mut scrubbed = decoded;
    let shredded: Vec<u16> = (0..500_u16).rev().collect();
    scrubbed.scrub_subjects(&shredded);
    for &s in &shredded {
        for b in 0..64_u8 {
            assert_eq!(scrubbed.dosage(b, s), 0);
            assert!(scrubbed.is_phased(b, s));
        }
    }
}

#[test]
fn wsyl_gray_order_and_corrupt_wire_invariants() {
    // M2: All 16 4-bit haplotype patterns must be ordered with Hamming distance 1 between
    // adjacent entries in the dictionary.
    let mut h0 = vec![vec![0_u64; 1]; 4];
    let h1 = vec![vec![0_u64; 1]; 4];
    for s in 0..16_usize {
        for (b, row) in h0.iter_mut().enumerate() {
            if (s >> b) & 1 != 0 {
                row[0] |= 1_u64 << s;
            }
        }
    }
    let inputs: Vec<WsylSiteInput<'_>> = (0..4)
        .map(|b| WsylSiteInput {
            site_key: u32::try_from(b).unwrap(),
            hap0: &h0[b],
            hap1: &h1[b],
            unphased: if b == 0 { &[3, 7] } else { &[] },
        })
        .collect();
    let blk = WsylBlock::encode(16, &inputs).unwrap();
    assert_eq!(blk.dict().len(), 16);
    assert_eq!(blk.dict()[0], 0);
    for pair in blk.dict().windows(2) {
        assert_eq!((pair[0] ^ pair[1]).count_ones(), 1);
    }

    // M1: Corrupt bits_per_id rejected.
    let mut bad_bits = blk.encode_wire().unwrap();
    bad_bits[13] = 8; // expected 4
    assert!(WsylBlock::decode_wire(&bad_bits).is_err());

    // M1: Corrupt unsorted unphased tail rejected (swap (0, 3) and (0, 7)).
    let mut bad_unph = blk.encode_wire().unwrap();
    let len = bad_unph.len();
    let e0 = bad_unph[len - 6..len - 3].to_vec();
    let e1 = bad_unph[len - 3..len].to_vec();
    bad_unph[len - 6..len - 3].copy_from_slice(&e1);
    bad_unph[len - 3..len].copy_from_slice(&e0);
    assert!(WsylBlock::decode_wire(&bad_unph).is_err());

    // M1: Unconditionally construct raw (COMP_FLAG_RAW = 0) WSYL frames to test dict[0] != 0
    // and stray high bits (>= site_count) regardless of Zstd compression decisions.
    let make_raw_wsyl = |dict_entries: &[u32]| -> Vec<u8> {
        let mut w = warptile_core::wire::WireWriter::new();
        w.write_raw(&warptile_codec::WSYL_TAG);
        w.write_u8(warptile_codec::WSYL_VERSION);
        w.write_u8(0); // flags
        w.write_u32(2); // universe = 2
        w.write_u8(4); // site_count = 4 (dict_width = 4)
        w.write_u16(u16::try_from(dict_entries.len()).unwrap());
        w.write_u8(1); // bits_per_id = 1 for dict_len = 2
        for k in [0_u64, 1, 1, 1] {
            w.write_varint_u64(k);
        }
        let mut dict_raw = vec![warptile_codec::COMP_FLAG_RAW];
        let mut prev = 0_u32;
        for &pat in dict_entries {
            dict_raw.extend_from_slice(&(pat ^ prev).to_le_bytes());
            prev = pat;
        }
        w.write_bytes_u32(&dict_raw).unwrap();
        // 2 subjects x 1 bit = 1 byte per haplotype -> 2 bytes total (all zeros).
        w.write_bytes_u32(&[warptile_codec::COMP_FLAG_RAW, 0, 0])
            .unwrap();
        w.write_varint_u64(0); // 0 unphased exceptions
        w.into_bytes()
    };
    // Sanity: valid raw WSYL decodes cleanly.
    assert!(WsylBlock::decode_wire(&make_raw_wsyl(&[0, 0b0101])).is_ok());
    // dict[0] != 0 MUST be rejected.
    assert!(WsylBlock::decode_wire(&make_raw_wsyl(&[1, 0b0101])).is_err());
    // Stray high bit (bit 4 >= site_count 4) MUST be rejected.
    assert!(WsylBlock::decode_wire(&make_raw_wsyl(&[0, 0b1_0001])).is_err());

    // Out-of-range unphased subject rejected on encode.
    let bad_inp = [WsylSiteInput {
        site_key: 0,
        hap0: &h0[0],
        hap1: &h1[0],
        unphased: &[16],
    }];
    assert!(WsylBlock::encode(16, &bad_inp).is_err());
}

#[test]
fn adaptive_split_handles_over_u16_max_unique_64bit_haplotypes() {
    // H3: Deterministically generate 70,000 strictly distinct 64-bit haplotypes (> u16::MAX =
    // 65,535) across 35,000 subjects so single-block WsylBlock::encode overflows u16::MAX while
    // WsylBlock::encode_adaptive splits recursively and round-trips every genotype.
    let universe = 35_000_u32;
    let words = usize::try_from(universe).unwrap().div_ceil(64);
    let mut h0 = vec![vec![0_u64; words]; 64];
    let mut h1 = vec![vec![0_u64; words]; 64];
    let mut distinct = std::collections::HashSet::with_capacity(70_000);
    for s in 0..usize::try_from(universe).unwrap() {
        let k0 = u64::try_from(s * 2 + 1).unwrap();
        let k1 = u64::try_from(s * 2 + 2).unwrap();
        // Spread pattern bits across both low (0..17) and high (32..49) halves.
        let p0 = (k0 & 0x1_FFFF) | ((k0.wrapping_mul(2_654_435_761) & 0x1_FFFF) << 32);
        let p1 = (k1 & 0x1_FFFF) | ((k1.wrapping_mul(2_654_435_761) & 0x1_FFFF) << 32);
        distinct.insert(p0);
        distinct.insert(p1);
        let (w, mask) = (s >> 6, 1_u64 << (s & 63));
        for b in 0..64_usize {
            if (p0 >> b) & 1 != 0 {
                h0[b][w] |= mask;
            }
            if (p1 >> b) & 1 != 0 {
                h1[b][w] |= mask;
            }
        }
    }
    assert!(
        distinct.len() > usize::from(u16::MAX),
        "precondition failed: only {} unique 64-bit patterns",
        distinct.len()
    );
    let inputs: Vec<WsylSiteInput<'_>> = (0..64_usize)
        .map(|b| WsylSiteInput {
            site_key: u32::try_from(b).unwrap(),
            hap0: &h0[b],
            hap1: &h1[b],
            unphased: &[],
        })
        .collect();
    // Direct 64-site encode MUST fail because unique patterns exceed u16::MAX.
    assert!(WsylBlock::encode(universe, &inputs).is_err());
    // Adaptive encode MUST split cleanly before failing and preserve all 64 sites.
    let blocks = WsylBlock::encode_adaptive(universe, &inputs).unwrap();
    assert!(blocks.len() >= 2);
    let total_sites: usize = blocks.iter().map(|b| b.site_keys().len()).sum();
    assert_eq!(total_sites, 64);
    // Spot-check round-trip dosage parity on first and last subject across all blocks.
    let mut site_offset = 0_usize;
    for blk in &blocks {
        for (bit_idx, &key) in blk.site_keys().iter().enumerate() {
            assert_eq!(usize::try_from(key).unwrap(), site_offset + bit_idx);
            let b_u8 = u8::try_from(bit_idx).unwrap();
            for s in [0_u16, 17, 19_999, 34_999] {
                let s_idx = usize::from(s);
                let exp0 = (h0[site_offset + bit_idx][s_idx >> 6] >> (s_idx & 63)) & 1 != 0;
                let exp1 = (h1[site_offset + bit_idx][s_idx >> 6] >> (s_idx & 63)) & 1 != 0;
                assert_eq!(blk.haplotypes(b_u8, s), (exp0, exp1));
            }
        }
        site_offset += blk.site_keys().len();
    }
}

#[test]
fn adaptive_split_triggers_when_dictionary_exceeds_limit() {
    let universe = 5_000_u32;
    let raw = synthetic_founder_cohort(universe, 64, 5_000);
    let inputs: Vec<WsylSiteInput<'_>> = raw
        .iter()
        .map(|(k, h0, h1, u)| WsylSiteInput {
            site_key: *k,
            hap0: h0,
            hap1: h1,
            unphased: u,
        })
        .collect();
    let blocks = WsylBlock::encode_adaptive(universe, &inputs).unwrap();
    assert_eq!(blocks.len(), 2);
    assert_eq!(blocks[0].site_keys().len(), 32);
    assert_eq!(blocks[1].site_keys().len(), 32);
}

proptest! {
    #[test]
    fn prop_roaring_view_matches_croaring_for_random_sets(
        ranges in proptest::collection::vec((0_u16..=65_000, 1_u16..=500), 0..24),
        points in proptest::collection::vec(any::<u16>(), 0..64),
    ) {
        let mut bm = Bitmap::new();
        for (start, len) in ranges {
            let end = u32::from(start).saturating_add(u32::from(len)).min(65_536);
            bm.add_range(u32::from(start)..end);
        }
        for p in points {
            bm.add(u32::from(p));
        }
        check_view_parity(bm);
    }
}
