//! Exhaustive tests for pure-Rust zero-FFI [`RoaringBitmap`] (Array, Bitmap, and Run
//! containers, Portable Format v1 wire compatibility, multi-container `u32` ops) and [`WsylBlock`]
//! `pass_fail` + dynamic Mailman `X^T Y` / `X · W` / GWAS kernels.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::collections::BTreeSet;

use proptest::prelude::*;
use warptile_codec::{
    EMPTY_PORTABLE_ROARING, Portable, RoaringBitmap, RoaringStripeView, WsylBlock, WsylSiteInput,
};

#[test]
fn portable_roaring_wire_parity_across_all_container_counts_and_types() {
    // 0 containers -> exact EMPTY_PORTABLE_ROARING.
    let empty = RoaringBitmap::new();
    assert_eq!(empty.serialize::<Portable>(), EMPTY_PORTABLE_ROARING);
    assert_eq!(empty.get_serialized_size_in_bytes::<Portable>(), 8);
    assert_eq!(
        RoaringBitmap::try_deserialize::<Portable>(&EMPTY_PORTABLE_ROARING),
        Some(empty)
    );

    // 1..=6 containers covering NO_OFFSET_THRESHOLD (= 4) with and without Run containers.
    for n_containers in 1_u32..=6 {
        let mut bm = RoaringBitmap::new();
        for c in 0..n_containers {
            let base = c * 65_536;
            match c % 3 {
                0 => {
                    // Array container (sparse)
                    for i in (0..500_u32).step_by(7) {
                        bm.add(base + i);
                    }
                }
                1 => {
                    // Run container candidate (long contiguous runs)
                    bm.add_range(base + 100..base + 5_000);
                    bm.add_range(base + 60_000..base + 65_536);
                }
                _ => {
                    // Dense bitmap container (every 2nd bit -> 32,768 runs -> stays Bitmap!)
                    for i in (0..65_536_u32).step_by(2) {
                        bm.add(base + i);
                    }
                }
            }
        }
        let unopt_bytes = bm.serialize::<Portable>();
        assert_eq!(
            unopt_bytes.len(),
            bm.get_serialized_size_in_bytes::<Portable>()
        );
        let round_unopt = RoaringBitmap::try_deserialize::<Portable>(&unopt_bytes).unwrap();
        assert_eq!(round_unopt, bm);

        let mut opt = bm.clone();
        let has_run = opt.run_optimize();
        assert_eq!(has_run, n_containers >= 2);
        // Logical equality holds across Array/Bitmap/Run representations!
        assert_eq!(opt, bm);

        let opt_bytes = opt.serialize::<Portable>();
        assert_eq!(
            opt_bytes.len(),
            opt.get_serialized_size_in_bytes::<Portable>()
        );
        if n_containers >= 2 {
            assert!(opt_bytes.len() < unopt_bytes.len());
        }
        let round_opt = RoaringBitmap::try_deserialize::<Portable>(&opt_bytes).unwrap();
        assert_eq!(round_opt, bm);
        assert_eq!(round_opt.to_vec(), bm.to_vec());

        // Single-stripe bitmaps must also parse identically with zero-copy RoaringStripeView.
        if n_containers == 1 {
            let view = RoaringStripeView::parse(&opt_bytes).unwrap();
            assert_eq!(u64::from(view.cardinality()), bm.cardinality());
            let mut words = [0_u64; 1024];
            let mut view_words = [0_u64; 1024];
            bm.word_range_to_bitset(0, &mut words);
            view.fill_words(&mut view_words);
            assert_eq!(words, view_words);
        }
    }
}

#[test]
fn cursor_rank_select_add_offset_and_next_many_match_btreeset() {
    let mut bm = RoaringBitmap::new();
    bm.add_range(10..25);
    bm.add_range(65_530..65_545); // crosses container boundary 0 -> 1
    bm.add_range(131_072..140_000); // container 2 dense/run
    bm.run_optimize();
    let expected: Vec<u32> = bm.iter().collect();
    assert_eq!(bm.cardinality(), u64::try_from(expected.len()).unwrap());
    assert_eq!(bm.minimum(), expected.first().copied());
    assert_eq!(bm.maximum(), expected.last().copied());

    // next_many in odd chunk sizes
    let mut chunked = Vec::new();
    let mut it = bm.iter();
    let mut buf = [0_u32; 37];
    loop {
        let n = it.next_many(&mut buf);
        if n == 0 {
            break;
        }
        chunked.extend_from_slice(&buf[..n]);
    }
    assert_eq!(chunked, expected);

    // rank & select
    for (idx, &val) in expected.iter().enumerate().step_by(19) {
        assert_eq!(bm.rank(val), u64::try_from(idx + 1).unwrap());
        assert_eq!(bm.select(u32::try_from(idx).unwrap()), Some(val));
    }
    assert_eq!(bm.select(u32::try_from(expected.len()).unwrap()), None);

    // cursor reset_at_or_after
    let mut cur = bm.cursor();
    for probe in [0_u32, 10, 17, 25, 65_530, 65_536, 131_072, 139_999, 200_000] {
        cur.reset_at_or_after(probe);
        let want = expected.iter().copied().find(|&x| x >= probe);
        assert_eq!(cur.current(), want, "probe={probe}");
        if want.is_some() {
            cur.move_next();
            let want_next = expected.iter().copied().find(|&x| x > want.unwrap());
            assert_eq!(cur.current(), want_next);
        }
    }

    // add_offset positive and negative clipping
    let shifted_pos = bm.add_offset(500);
    assert_eq!(
        shifted_pos.to_vec(),
        expected.iter().map(|&x| x + 500).collect::<Vec<_>>()
    );
    let shifted_neg = bm.add_offset(-15);
    assert_eq!(
        shifted_neg.to_vec(),
        expected
            .iter()
            .filter_map(|&x| x.checked_sub(15))
            .collect::<Vec<_>>()
    );

    // add_checked idempotence
    let mut checked = bm.clone();
    assert!(!checked.add_checked(15));
    assert!(checked.add_checked(50));
    assert!(!checked.add_checked(50));
}

#[test]
fn corrupted_portable_payloads_return_none() {
    assert!(RoaringBitmap::try_deserialize::<Portable>(&[]).is_none());
    assert!(RoaringBitmap::try_deserialize::<Portable>(&[0, 1, 2, 3, 4, 5, 6, 7]).is_none());
    let mut bm = RoaringBitmap::from_range(0..5_000);
    bm.run_optimize();
    let mut bytes = bm.serialize::<Portable>();
    // Truncated payload
    assert!(RoaringBitmap::try_deserialize::<Portable>(&bytes[..bytes.len() - 1]).is_none());
    // Corrupt cookie
    bytes[0] ^= 0xFF;
    assert!(RoaringBitmap::try_deserialize::<Portable>(&bytes).is_none());
}

proptest! {
    #[test]
    fn prop_set_ops_match_btreeset_across_containers(
        a_vals in prop::collection::vec(0_u32..200_000, 0..300),
        b_vals in prop::collection::vec(0_u32..200_000, 0..300),
        opt_a in any::<bool>(),
        opt_b in any::<bool>(),
    ) {
        let mut a = RoaringBitmap::of(&a_vals);
        let mut b = RoaringBitmap::of(&b_vals);
        if opt_a { a.run_optimize(); }
        if opt_b { b.run_optimize(); }
        let sa: BTreeSet<u32> = a_vals.into_iter().collect();
        let sb: BTreeSet<u32> = b_vals.into_iter().collect();

        let inter: Vec<u32> = sa.intersection(&sb).copied().collect();
        let union: Vec<u32> = sa.union(&sb).copied().collect();
        let diff: Vec<u32> = sa.difference(&sb).copied().collect();
        let sym: Vec<u32> = sa.symmetric_difference(&sb).copied().collect();

        prop_assert_eq!(a.and(&b).to_vec(), inter.clone());
        prop_assert_eq!(a.and_cardinality(&b), u64::try_from(inter.len()).unwrap());
        prop_assert_eq!(a.intersect(&b), !inter.is_empty());
        prop_assert_eq!(a.or(&b).to_vec(), union.clone());
        prop_assert_eq!(RoaringBitmap::fast_or(&[&a, &b]).to_vec(), union);
        prop_assert_eq!(a.andnot(&b).to_vec(), diff.clone());
        prop_assert_eq!(a.andnot_cardinality(&b), u64::try_from(diff.len()).unwrap());
        prop_assert_eq!(a.xor(&b).to_vec(), sym.clone());
        prop_assert_eq!(a.xor_cardinality(&b), u64::try_from(sym.len()).unwrap());
        prop_assert_eq!(a.is_subset(&b), sa.is_subset(&sb));

        // Flip over [1000..70000)
        let flipped = a.flip(1_000..70_000);
        for probe in [0_u32, 999, 1_000, 50_000, 65_535, 65_536, 69_999, 70_000, 150_000] {
            let in_range = (1_000..70_000).contains(&probe);
            prop_assert_eq!(flipped.contains(probe), sa.contains(&probe) ^ in_range);
        }
    }
}

#[test]
fn wsyl_pass_fail_and_dynamic_mailman_kernels_match_dense_oracle() {
    let universe = 128_u32;
    let words = 2_usize;
    let n_sites = 40_usize;
    let mut h0s = Vec::new();
    let mut h1s = Vec::new();
    let mut unphs = Vec::new();
    let mut pfs = Vec::new();
    for s_idx in 0..n_sites {
        let mut h0 = vec![0_u64; words];
        let mut h1 = vec![0_u64; words];
        let mut unph = Vec::new();
        let mut pf = Vec::new();
        for subj in 0..usize::try_from(universe).unwrap() {
            let a = (subj * 3 + s_idx * 7) % 5 == 0;
            let b = (subj * 5 + s_idx * 11) % 7 == 0;
            if a {
                h0[subj >> 6] |= 1_u64 << (subj & 63);
            }
            if b {
                h1[subj >> 6] |= 1_u64 << (subj & 63);
            }
            if (a || b) && (subj + s_idx) % 13 == 0 {
                unph.push(u16::try_from(subj).unwrap());
            }
            if (a || b) && (subj + s_idx) % 17 == 0 {
                pf.push(u16::try_from(subj).unwrap());
            }
        }
        h0s.push(h0);
        h1s.push(h1);
        unphs.push(unph);
        pfs.push(pf);
    }
    let inputs: Vec<WsylSiteInput<'_>> = (0..n_sites)
        .map(|i| WsylSiteInput {
            site_key: u32::try_from(i * 3 + 10).unwrap(),
            hap0: &h0s[i],
            hap1: &h1s[i],
            unphased: &unphs[i],
        })
        .collect();
    let pf_refs: Vec<&[u16]> = pfs.iter().map(Vec::as_slice).collect();
    let blocks = WsylBlock::encode_adaptive_with_pass_fail(universe, &inputs, &pf_refs).unwrap();
    assert_eq!(blocks.len(), 1);
    let wire = blocks[0].encode_wire().unwrap();
    let decoded = WsylBlock::decode_wire(&wire).unwrap();
    assert_eq!(decoded, blocks[0]);

    // Verify pass_fail roundtrip + GDPR scrub removes shredded from pass_fail too.
    for (bit_i, pf) in pfs.iter().enumerate() {
        let bit = u8::try_from(bit_i).unwrap();
        for &subj in pf {
            assert!(!decoded.is_pass(bit, subj));
        }
    }
    let mut scrubbed = decoded.clone();
    scrubbed.scrub_subjects(&[0, 17, 34]);
    assert!(
        scrubbed
            .pass_fail()
            .iter()
            .all(|&(_, s)| s != 0 && s != 17 && s != 34)
    );

    // Dynamic Mailman X^T Y, X W, and GWAS subset parity (< 1e-12)
    let n_traits = 3_usize;
    let n = usize::try_from(universe).unwrap();
    let y: Vec<f64> = (0..n * n_traits)
        .map(|i| ((f64::from(u32::try_from(i).unwrap())) * 0.37).sin())
        .collect();
    let xty = decoded.mailman_xty_dynamic(&y, n_traits, n).unwrap();
    for (site_i, &(key, ref row)) in xty.iter().enumerate() {
        assert_eq!(key, inputs[site_i].site_key);
        let bit = u8::try_from(site_i).unwrap();
        for t in 0..n_traits {
            let expected: f64 = (0..n)
                .map(|s| {
                    f64::from(decoded.dosage(bit, u16::try_from(s).unwrap())) * y[s * n_traits + t]
                })
                .sum();
            assert!((row[t] - expected).abs() < 1e-11);
        }
    }

    // Subset GWAS stats + subset X W
    let subset: Vec<u16> = (0..u16::try_from(n).unwrap()).step_by(3).collect();
    let y_sub: Vec<f64> = subset
        .iter()
        .flat_map(|&s| {
            let base = usize::from(s) * n_traits;
            y[base..base + n_traits].iter().copied()
        })
        .collect();
    let stats = decoded
        .mailman_gwas_subset(&subset, &y_sub, n_traits)
        .unwrap();
    for site_i in 0..n_sites {
        let bit = u8::try_from(site_i).unwrap();
        let exp_ac: u64 = subset
            .iter()
            .map(|&s| u64::from(decoded.dosage(bit, s)))
            .sum();
        let exp_xx: u64 = subset
            .iter()
            .map(|&s| {
                let d = u64::from(decoded.dosage(bit, s));
                d * d
            })
            .sum();
        assert_eq!(stats.ac[site_i], exp_ac);
        assert_eq!(stats.xx[site_i], exp_xx);
        for t in 0..n_traits {
            let exp_xty: f64 = subset
                .iter()
                .enumerate()
                .map(|(r, &s)| f64::from(decoded.dosage(bit, s)) * y_sub[r * n_traits + t])
                .sum();
            assert!((stats.xty[site_i * n_traits + t] - exp_xty).abs() < 1e-11);
        }
    }

    let weights: Vec<Vec<f64>> = (0..n_sites)
        .map(|i| {
            (0..n_traits)
                .map(|t| (f64::from(u32::try_from(i * n_traits + t + 1).unwrap()) * 0.19).cos())
                .collect()
        })
        .collect();
    let sw: Vec<(u8, &[f64])> = weights
        .iter()
        .enumerate()
        .map(|(i, w)| (u8::try_from(i).unwrap(), w.as_slice()))
        .collect();
    let mut sub_scores = vec![0.0_f64; subset.len() * n_traits];
    decoded
        .mailman_xw_subset_dynamic(&subset, &sw, n_traits, &mut sub_scores)
        .unwrap();
    for (r, &s) in subset.iter().enumerate() {
        for t in 0..n_traits {
            let exp: f64 = (0..n_sites)
                .map(|i| f64::from(decoded.dosage(u8::try_from(i).unwrap(), s)) * weights[i][t])
                .sum();
            assert!((sub_scores[r * n_traits + t] - exp).abs() < 1e-11);
        }
    }

    // Verify GDPR compact_subjects remaps strictly to live subjects and purges dead syllables.
    let live = vec![0_u16, 2, 5, 11];
    let compacted = decoded.compact_subjects(&live).unwrap();
    assert_eq!(compacted.universe(), u32::try_from(live.len()).unwrap());
    for (new_s, &old_s) in live.iter().enumerate() {
        let new_u16 = u16::try_from(new_s).unwrap();
        for site_i in 0..n_sites {
            let bit = u8::try_from(site_i).unwrap();
            assert_eq!(
                compacted.haplotypes(bit, new_u16),
                decoded.haplotypes(bit, old_s)
            );
            assert_eq!(
                compacted.is_phased(bit, new_u16),
                decoded.is_phased(bit, old_s)
            );
            assert_eq!(compacted.is_pass(bit, new_u16), decoded.is_pass(bit, old_s));
        }
    }
}

/// Regression test for B1 (`extract_runs` with gap at top of word before an all-ones `u64::MAX`
/// word in a dense Bitmap container `> 4,096` members) + rejecting adjacent unmerged runs.
#[test]
fn run_optimize_preserves_word_boundary_gaps_and_rejects_adjacent_runs() {
    // Exact counterexample from audit #56 B1: `{0} ∪ 64..=8191`.
    let mut bm = RoaringBitmap::new();
    bm.add(0);
    bm.add_range(64..=8191);
    let expected = bm.to_vec();
    assert_eq!(expected.len(), 1 + (8191 - 64 + 1));
    assert!(bm.run_optimize());
    assert_eq!(bm.to_vec(), expected);
    let rt = RoaringBitmap::try_deserialize::<Portable>(&bm.serialize::<Portable>()).unwrap();
    assert_eq!(rt.to_vec(), expected);

    // Additional word-boundary gap patterns (gap at bit 63, bit 127, multiple all-ones words).
    let mut bm2 = RoaringBitmap::new();
    for x in [0_u32, 5, 62] {
        bm2.add(x);
    }
    bm2.add_range(64..=255);
    bm2.add(300);
    bm2.add_range(384..=9000);
    let expected2 = bm2.to_vec();
    assert!(bm2.run_optimize());
    assert_eq!(bm2.to_vec(), expected2);
    let rt2 = RoaringBitmap::try_deserialize::<Portable>(&bm2.serialize::<Portable>()).unwrap();
    assert_eq!(rt2.to_vec(), expected2);

    // Adjacent unmerged runs `[0..=1]` followed immediately by `[2..=3]` must be rejected.
    let mut adj = Vec::new();
    adj.extend_from_slice(&12_347_u32.to_le_bytes()); // SERIAL_COOKIE_RUN | (0 << 16) -> 1 container
    adj.push(0x01); // run bitset: container 0 is Run
    adj.extend_from_slice(&0_u16.to_le_bytes()); // key 0
    adj.extend_from_slice(&3_u16.to_le_bytes()); // card - 1 = 3 (4 elements)
    adj.extend_from_slice(&2_u16.to_le_bytes()); // 2 runs
    adj.extend_from_slice(&0_u16.to_le_bytes()); // run 0 start = 0
    adj.extend_from_slice(&1_u16.to_le_bytes()); // run 0 len-1 = 1 -> [0..=1]
    adj.extend_from_slice(&2_u16.to_le_bytes()); // run 1 start = 2 (adjacent!)
    adj.extend_from_slice(&1_u16.to_le_bytes()); // run 1 len-1 = 1 -> [2..=3]
    assert!(RoaringBitmap::try_deserialize::<Portable>(&adj).is_none());
}

proptest! {
    #[test]
    fn prop_dense_bitmap_run_optimize_preserves_exact_elements(
        gaps in prop::collection::vec((0_u32..16_384, 1_u32..128), 1..24),
        word_boundary_dots in prop::collection::vec(0_u32..256, 0..16),
    ) {
        let mut bm = RoaringBitmap::new();
        bm.add_range(0..12_288);
        for (start, len) in gaps {
            for x in start..start.saturating_add(len).min(12_288) {
                bm.remove(x);
            }
        }
        // Force bit 63 gaps right before u64::MAX words!
        for w in word_boundary_dots {
            let edge = w.saturating_mul(64);
            if edge >= 64 && edge + 64 < 12_288 {
                bm.remove(edge - 1);
                bm.add_range(edge..edge + 64);
            }
        }
        let before = bm.to_vec();
        let _ = bm.run_optimize();
        prop_assert_eq!(bm.to_vec(), before.clone());
        let bytes = bm.serialize::<Portable>();
        let decoded = RoaringBitmap::try_deserialize::<Portable>(&bytes).unwrap();
        prop_assert_eq!(decoded.to_vec(), before);
    }
}
