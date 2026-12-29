use super::*;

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
