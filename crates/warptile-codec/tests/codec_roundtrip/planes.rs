//! Common Plane (PBWT / LD-difflist / Roaring), Rare Plane mini-blocks, and witness tests.

use proptest::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    CommonPlaneBlock, CommonSitePosting, MAX_RARE_MINIBLOCK_BYTES, PostingEncoding,
    RareCarrierCall, RareMiniBlock, RarePlaneCodec, RareSiteEntry, WitnessEntry, WitnessPlane,
    dequantize_gq, quantize_gq,
};
use warptile_core::LocalSubjectId;

use super::Lcg;

fn random_subset(rng: &mut Lcg, universe: u32, permille: u64) -> Bitmap {
    (0..universe)
        .filter(|_| rng.chance(permille, 1000))
        .collect()
}

fn random_sub_of(rng: &mut Lcg, set: &Bitmap, permille: u64) -> Bitmap {
    set.iter().filter(|_| rng.chance(permille, 1000)).collect()
}

fn site_with_attrs(rng: &mut Lcg, key: u32, carriers: Bitmap) -> CommonSitePosting {
    CommonSitePosting {
        site_key: key,
        hom_alt: random_sub_of(rng, &carriers, 200),
        phased: random_sub_of(rng, &carriers, 700),
        pass: random_sub_of(rng, &carriers, 950),
        carriers,
    }
}

// ---------------------------------------------------------------------------------------------
// Common Plane
// ---------------------------------------------------------------------------------------------

#[test]
fn common_plane_auto_selects_each_encoding() {
    let mut rng = Lcg::new(11);
    let universe = 65_536;
    let haplotype: Bitmap = (0..30_000).collect();
    let mut near = haplotype.clone();
    for s in [100, 500, 900] {
        near.remove(s);
    }
    let noisy = random_subset(&mut rng, universe, 460);
    let mut noisy_near = noisy.clone();
    for s in [7, 40_000, 65_535] {
        if noisy_near.contains(s) {
            noisy_near.remove(s);
        } else {
            noisy_near.add(s);
        }
    }
    let mut block = CommonPlaneBlock::new(universe).unwrap();
    for (key, carriers) in [(10, haplotype), (11, near), (40, noisy), (41, noisy_near)] {
        block.sites.push(site_with_attrs(&mut rng, key, carriers));
    }
    let encoded = block.encode().unwrap();
    assert_eq!(
        encoded.encodings,
        vec![
            PostingEncoding::PbwtRle,
            PostingEncoding::LdDifflist,
            PostingEncoding::Roaring,
            PostingEncoding::LdDifflist,
        ]
    );
    let (decoded, encodings) = CommonPlaneBlock::decode_with_encodings(&encoded.bytes).unwrap();
    assert_eq!(decoded, block);
    assert_eq!(encodings, encoded.encodings);
    assert_eq!(decoded.site(40).unwrap().carriers, block.sites[2].carriers);
    assert!(decoded.site(12).is_none());
    assert_eq!(
        CommonPlaneBlock::decode_wire(&block.encode_wire().unwrap()).unwrap(),
        block
    );
}

#[test]
fn common_plane_pbwt_exploits_haplotype_structure() {
    // Two founder haplotypes mosaicked across sites: PBWT order groups carriers into few runs.
    let mut rng = Lcg::new(5);
    let universe = 4096;
    let founders: Vec<bool> = (0..universe).map(|_| rng.chance(1, 2)).collect();
    let mut block = CommonPlaneBlock::new(universe).unwrap();
    for key in 0..24_u32 {
        let flip = rng.chance(1, 2);
        let carriers: Bitmap = (0..universe)
            .filter(|&s| founders[s as usize] ^ flip ^ (s % 7 == (key % 7)))
            .collect();
        block.sites.push(CommonSitePosting::new(key * 3, carriers));
    }
    let encoded = block.encode().unwrap();
    assert!(encoded.encodings.contains(&PostingEncoding::PbwtRle));
    assert_eq!(
        CommonPlaneBlock::decode_wire(&encoded.bytes).unwrap(),
        block
    );
    let roaring_total: usize = block
        .sites
        .iter()
        .map(|s| {
            s.carriers
                .get_serialized_size_in_bytes::<warptile_codec::Portable>()
        })
        .sum();
    assert!(encoded.bytes.len() < roaring_total);
}

#[test]
fn common_plane_validation_errors() {
    assert!(CommonPlaneBlock::new(0).is_err());
    assert!(CommonPlaneBlock::new(65_537).is_err());
    let dense: Bitmap = (0..600).collect();
    let mut block = CommonPlaneBlock::new(1000).unwrap();
    block
        .sites
        .push(CommonSitePosting::new(5, (0..511).collect()));
    assert!(
        block.encode().is_err(),
        "k_stripe < 512 belongs to the Rare Plane"
    );
    block.sites[0] = CommonSitePosting::new(5, dense.clone());
    block.sites.push(CommonSitePosting::new(5, dense.clone()));
    assert!(block.encode().is_err(), "duplicate site keys");
    block.sites.pop();
    block.sites[0].hom_alt.add(999);
    assert!(block.encode().is_err(), "attribute plane outside carriers");
    block.sites[0].hom_alt = Bitmap::new();
    block.sites[0].carriers.add(1000);
    assert!(block.encode().is_err(), "carrier outside universe");
    block.sites[0].carriers.remove(1000);
    let bytes = block.encode_wire().unwrap();
    assert!(CommonPlaneBlock::decode_wire(&bytes[..bytes.len() - 1]).is_err());
    let mut trailing = bytes.clone();
    trailing.push(0);
    assert!(CommonPlaneBlock::decode_wire(&trailing).is_err());
    let empty = CommonPlaneBlock::new(1).unwrap();
    assert_eq!(
        CommonPlaneBlock::decode_wire(&empty.encode_wire().unwrap()).unwrap(),
        empty
    );
}

fn random_block(seed: u64, universe: u32, sites: usize) -> CommonPlaneBlock {
    let mut rng = Lcg::new(seed);
    let mut block = CommonPlaneBlock::new(universe).unwrap();
    let mut key = rng.below(100) as u32;
    for _ in 0..sites {
        let carriers = match (block.sites.last(), rng.below(3)) {
            (Some(prev), 0) => {
                let mut c = prev.carriers.clone();
                for _ in 0..rng.below(8) {
                    let s = rng.below(u64::from(universe)) as u32;
                    if c.contains(s) { c.remove(s) } else { c.add(s) }
                }
                c
            }
            (_, 1) => {
                let start = rng.below(u64::from(universe - 512)) as u32;
                (start..universe).collect()
            }
            _ => {
                let permille = 550 + rng.below(400);
                random_subset(&mut rng, universe, permille)
            }
        };
        let mut carriers = carriers;
        let mut fill = 0;
        while carriers.cardinality() < 512 {
            carriers.add(fill);
            fill += 1;
        }
        block.sites.push(site_with_attrs(&mut rng, key, carriers));
        key += 1 + rng.below(50) as u32;
    }
    block
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]

    #[test]
    fn common_plane_round_trip_property(seed in any::<u64>(), universe in 600_u32..1600, n in 0_usize..7) {
        let block = random_block(seed, universe, n);
        let encoded = block.encode().unwrap();
        let (decoded, encodings) = CommonPlaneBlock::decode_with_encodings(&encoded.bytes).unwrap();
        prop_assert_eq!(&decoded, &block);
        prop_assert_eq!(encodings, encoded.encodings);
    }

    #[test]
    fn common_plane_decoder_never_panics(seed in any::<u64>(), pos in any::<usize>(), byte in any::<u8>()) {
        let mut bytes = random_block(seed, 700, 3).encode_wire().unwrap();
        let idx = pos % bytes.len();
        bytes[idx] ^= byte | 1;
        let _ = CommonPlaneBlock::decode_wire(&bytes);
        let _ = CommonPlaneBlock::decode_wire(&bytes[..idx]);
    }
}

// ---------------------------------------------------------------------------------------------
// Rare Plane
// ---------------------------------------------------------------------------------------------

fn call(subject: u16, gq: u8, flags: u8) -> RareCarrierCall {
    RareCarrierCall {
        subject: LocalSubjectId(subject),
        hom_alt: flags & 1 == 1,
        phased: flags & 2 == 2,
        pass: flags & 4 == 4,
        gq,
    }
}

fn random_entry(rng: &mut Lcg, key: u32, max_k: u64) -> RareSiteEntry {
    let k = 1 + rng.below(max_k) as usize;
    let mut subjects: Vec<u16> = Vec::new();
    while subjects.len() < k {
        let s = rng.below(65_536) as u16;
        if !subjects.contains(&s) {
            subjects.push(s);
        }
    }
    let calls: Vec<RareCarrierCall> = subjects
        .iter()
        .map(|&s| call(s, rng.below(100) as u8, rng.below(8) as u8))
        .collect();
    RareSiteEntry::new(key, &calls).unwrap()
}

#[test]
fn gq_nibble_quantization_preserves_band_thresholds() {
    assert_eq!(quantize_gq(0), 0);
    assert_eq!(dequantize_gq(quantize_gq(0)), 0);
    assert_eq!(quantize_gq(19), 7);
    assert_eq!(quantize_gq(20), 8);
    assert_eq!(dequantize_gq(quantize_gq(20)), 20);
    assert_eq!(quantize_gq(30), 10);
    assert_eq!(dequantize_gq(quantize_gq(30)), 30);
    assert_eq!(quantize_gq(99), 15);
    assert_eq!(dequantize_gq(quantize_gq(99)), 99);
    assert_eq!(quantize_gq(255), 15);
    assert_eq!(dequantize_gq(quantize_gq(255)), 99);
    let mut prev = 0_u8;
    for gq in 0..=u8::MAX {
        let bin = quantize_gq(gq);
        assert!(bin >= prev, "quantize_gq must be monotonic at {gq}");
        prev = bin;
        let back = dequantize_gq(bin);
        assert!(back <= gq);
        assert_eq!(back >= 20, gq >= 20);
        assert_eq!(back >= 30, gq >= 30);
    }
    for (i, &floor) in warptile_codec::GQ_BIN_FLOORS.iter().enumerate() {
        assert_eq!(quantize_gq(floor), i as u8);
        assert_eq!(dequantize_gq(i as u8), floor);
    }
}

#[test]
fn rare_site_entry_sorts_and_exposes_rank_aligned_planes() {
    let calls = [
        call(900, 47, 0b101),
        call(3, 12, 0b010),
        call(65_535, 99, 0b111),
    ];
    let entry = RareSiteEntry::new(42, &calls).unwrap();
    assert_eq!(entry.carriers(), &[3, 900, 65_535]);
    assert_eq!(entry.carrier_count(), 3);
    assert_eq!(entry.rank_of(LocalSubjectId(900)), Some(1));
    assert_eq!(entry.call_for(LocalSubjectId(4)), None);
    let c = entry.call_for(LocalSubjectId(900)).unwrap();
    assert!(c.hom_alt && !c.phased && c.pass);
    assert_eq!(c.gq, 40);
    let c_hi = entry.call_for(LocalSubjectId(65_535)).unwrap();
    assert_eq!(c_hi.gq, 99);
    assert_eq!(entry.gq_nibble(0), Some(5));
    assert_eq!(entry.gq_nibble(2), Some(15));
    assert_eq!(entry.gq_nibble(3), None);
    assert_eq!(entry.calls().len(), 3);
    assert_eq!(entry.carrier_bitmap().to_vec(), vec![3, 900, 65_535]);

    assert!(RareSiteEntry::new(1, &[]).is_err());
    assert!(RareSiteEntry::new(1, &[call(5, 0, 0), call(5, 1, 1)]).is_err());
    let many: Vec<RareCarrierCall> = (0..512).map(|s| call(s, 30, 4)).collect();
    assert!(RareSiteEntry::new(1, &many).is_err());
    assert!(RareSiteEntry::new(1, &many[..511]).is_ok());
}

#[test]
fn rare_miniblock_offset_index_round_trip() {
    let mut rng = Lcg::new(21);
    let entries: Vec<RareSiteEntry> = (0..64)
        .map(|i| random_entry(&mut rng, i * 10 + 1, 6))
        .collect();
    let block = RareMiniBlock {
        entries: entries.clone(),
    };
    let bytes = block.encode_wire().unwrap();
    assert!(bytes.len() < MAX_RARE_MINIBLOCK_BYTES);
    assert_eq!(RareMiniBlock::decode_wire(&bytes).unwrap(), block);
    for e in &entries {
        assert_eq!(
            RareMiniBlock::lookup_in_wire(&bytes, e.site_key())
                .unwrap()
                .as_ref(),
            Some(e)
        );
        assert_eq!(
            RareMiniBlock::lookup_in_wire(&bytes, e.site_key() + 1).unwrap(),
            None
        );
    }
    assert_eq!(RareMiniBlock::lookup_in_wire(&bytes, 0).unwrap(), None);
    let unsorted = RareMiniBlock {
        entries: vec![entries[1].clone(), entries[0].clone()],
    };
    assert!(unsorted.encode_wire().is_err());
    let empty = RareMiniBlock::default();
    assert_eq!(
        RareMiniBlock::decode_wire(&empty.encode_wire().unwrap()).unwrap(),
        empty
    );
}

#[test]
fn rare_plane_splits_into_sub_32k_miniblocks_and_looks_up() {
    let mut rng = Lcg::new(77);
    let entries: Vec<RareSiteEntry> = (0..3000_u32)
        .map(|i| random_entry(&mut rng, i * 3, if i % 10 == 0 { 300 } else { 4 }))
        .collect();
    let blocks = RarePlaneCodec::pack_miniblocks(&entries).unwrap();
    assert!(
        blocks.len() > 3,
        "expected several mini-blocks, got {}",
        blocks.len()
    );
    for b in &blocks {
        assert!(b.encode_wire().unwrap().len() < MAX_RARE_MINIBLOCK_BYTES);
    }
    let bytes = RarePlaneCodec::encode(&entries).unwrap();
    assert_eq!(RarePlaneCodec::decode(&bytes).unwrap(), entries);
    for e in entries.iter().step_by(7) {
        assert_eq!(
            RarePlaneCodec::lookup(&bytes, e.site_key())
                .unwrap()
                .as_ref(),
            Some(e)
        );
        assert_eq!(
            RarePlaneCodec::lookup(&bytes, e.site_key() + 1).unwrap(),
            None
        );
        let subject = LocalSubjectId(e.carriers()[0]);
        assert_eq!(
            RarePlaneCodec::carrier_call(&bytes, e.site_key(), subject).unwrap(),
            e.call_for(subject)
        );
    }
    assert_eq!(RarePlaneCodec::lookup(&bytes, u32::MAX).unwrap(), None);
    assert!(RarePlaneCodec::decode(&bytes[..bytes.len() - 1]).is_err());
    let empty = RarePlaneCodec::encode(&[]).unwrap();
    assert_eq!(RarePlaneCodec::decode(&empty).unwrap(), Vec::new());
    assert_eq!(RarePlaneCodec::lookup(&empty, 5).unwrap(), None);
}

#[test]
fn rare_plane_singletons_beat_roaring_headers() {
    let mut rng = Lcg::new(1);
    let entries: Vec<RareSiteEntry> = (0..5000).map(|i| random_entry(&mut rng, i, 1)).collect();
    let bytes = RarePlaneCodec::encode(&entries).unwrap();
    let roaring: usize = entries
        .iter()
        .map(|e| {
            e.carrier_bitmap()
                .get_serialized_size_in_bytes::<warptile_codec::Portable>()
        })
        .sum();
    assert!(bytes.len() <= 16 * entries.len(), "{} bytes", bytes.len());
    assert!(
        bytes.len() < roaring,
        "{} vs roaring {roaring}",
        bytes.len()
    );
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    #[test]
    fn rare_plane_round_trip_property(seed in any::<u64>(), n in 0_usize..200, max_k in 1_u64..40) {
        let mut rng = Lcg::new(seed);
        let mut key = 0_u32;
        let entries: Vec<RareSiteEntry> = (0..n)
            .map(|_| {
                key += 1 + rng.below(1000) as u32;
                random_entry(&mut rng, key, max_k)
            })
            .collect();
        let bytes = RarePlaneCodec::encode(&entries).unwrap();
        prop_assert_eq!(RarePlaneCodec::decode(&bytes).unwrap(), entries.clone());
        for e in &entries {
            prop_assert_eq!(RarePlaneCodec::lookup(&bytes, e.site_key()).unwrap(), Some(e.clone()));
        }
    }

    #[test]
    fn rare_decoders_never_panic(seed in any::<u64>(), pos in any::<usize>(), byte in any::<u8>()) {
        let mut rng = Lcg::new(seed);
        let entries: Vec<RareSiteEntry> = (0..20).map(|i| random_entry(&mut rng, i * 2, 5)).collect();
        let mut bytes = RarePlaneCodec::encode(&entries).unwrap();
        let idx = pos % bytes.len();
        bytes[idx] ^= byte | 1;
        let _ = RarePlaneCodec::decode(&bytes);
        let _ = RarePlaneCodec::lookup(&bytes, 10);
        let _ = RareMiniBlock::decode_wire(&bytes[idx..]);
        let _ = WitnessPlane::decode_wire(&bytes);
    }
}

// ---------------------------------------------------------------------------------------------
// SubthresholdAltWitness plane
// ---------------------------------------------------------------------------------------------

fn witness(site: u32, subject: u16, ad_alt: u16, dp: u16) -> WitnessEntry {
    WitnessEntry::from_depths(site, LocalSubjectId(subject), ad_alt, dp)
}

#[test]
fn witness_plane_filters_and_looks_up_trio() {
    let candidates = vec![
        witness(100, 7, 1, 100),   // AD 1, VAF 1% -> dropped
        witness(100, 3, 2, 200),   // AD 2 -> kept
        witness(100, 9, 1, 30),    // VAF 3.33% -> kept
        witness(200, 3, 1, 34),    // VAF 2.94% -> dropped
        witness(50, 65_535, 4, 0), // DP 0 but AD 4 -> kept
    ];
    assert_eq!(witness(1, 1, 1, 30).vaf_bps, 333);
    assert_eq!(witness(1, 1, 9, 3).vaf_bps, 10_000);
    let plane = WitnessPlane::build(candidates).unwrap();
    assert_eq!(plane.len(), 3);
    assert!(plane.lookup(100, LocalSubjectId(7)).is_none());
    assert_eq!(plane.lookup(100, LocalSubjectId(3)).unwrap().ad_alt, 2);
    assert_eq!(plane.site_witnesses(100).len(), 2);
    assert_eq!(plane.site_witnesses(150), []);
    let trio = plane.lookup_many(
        100,
        &[LocalSubjectId(1), LocalSubjectId(3), LocalSubjectId(9)],
    );
    assert_eq!(trio[0], None);
    assert!(trio[1].is_some() && trio[2].is_some());
    let decoded = WitnessPlane::decode_wire(&plane.encode_wire().unwrap()).unwrap();
    assert_eq!(decoded, plane);

    assert!(WitnessPlane::build(vec![witness(1, 1, 5, 10), witness(1, 1, 6, 10)]).is_err());
    let bad_vaf = WitnessEntry {
        vaf_bps: 10_001,
        ..witness(1, 1, 5, 10)
    };
    assert!(WitnessPlane::build(vec![bad_vaf]).is_err());
    let empty = WitnessPlane::build(Vec::new()).unwrap();
    assert!(empty.is_empty());
    assert_eq!(
        WitnessPlane::decode_wire(&empty.encode_wire().unwrap()).unwrap(),
        empty
    );
}

proptest! {
    #[test]
    fn witness_lookup_matches_linear_scan(
        raw in prop::collection::vec((0_u32..50, 0_u16..40, 0_u16..12, 0_u16..200), 0..150),
        probes in prop::collection::vec((0_u32..50, 0_u16..40), 0..60),
    ) {
        let mut seen = std::collections::BTreeSet::new();
        let candidates: Vec<WitnessEntry> = raw
            .into_iter()
            .filter(|&(s, sub, _, _)| seen.insert((s, sub)))
            .map(|(s, sub, ad, dp)| witness(s, sub, ad, dp))
            .collect();
        let plane = WitnessPlane::build(candidates.clone()).unwrap();
        let decoded = WitnessPlane::decode_wire(&plane.encode_wire().unwrap()).unwrap();
        prop_assert_eq!(&decoded, &plane);
        for (site, subject) in probes {
            let brute = candidates
                .iter()
                .find(|e| e.site_key == site && e.subject.0 == subject && e.qualifies());
            prop_assert_eq!(decoded.lookup(site, LocalSubjectId(subject)), brute);
        }
    }
}
