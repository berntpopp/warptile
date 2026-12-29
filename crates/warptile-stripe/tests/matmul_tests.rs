//! Integration and property tests for compressive linear algebra kernels
//! (`score_batch_xw_section`, `score_batch_xw_wire`, `gwas_xty_wire`) verified against a
//! brute-force dense `f64` matrix oracle, including direct and 1-bit complement `LdDifflist` sites.

use proptest::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{CommonCarriersWire, CommonPlaneBlock, CommonSitePosting};
use warptile_core::{
    AlleleUid, AssayScope, ContigId, CoordSystemDigest, ModalitySlot, STRIPE_WIDTH,
    SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{
    CallabilityPlane, ModalitySection, SitePlane, SuperTile, SuperTileBuilder, SuperTileView,
    TraitWeights, gwas_xty_wire, score_batch_xw_section, score_batch_xw_wire,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const WIN: WindowId = WindowId {
    contig: ContigId(3),
    window_idx: 0,
};

fn uid(pos: u32, salt: u8) -> AlleleUid {
    let mut vrs = [0_u8; 24];
    vrs[..4].copy_from_slice(&pos.to_le_bytes());
    vrs[4] = salt;
    let mut skey = [0_u8; 16];
    skey[..4].copy_from_slice(&pos.to_be_bytes());
    skey[4] = salt;
    AlleleUid {
        coord_system: CoordSystemDigest([0x33; 24]),
        anchor_sort_key: skey,
        vrs_digest: vrs,
    }
}

fn dense_xw_oracle(
    section: &ModalitySection,
    allele_weights: &[TraitWeights<'_>],
    n_traits: usize,
    subject_count: usize,
) -> Vec<f64> {
    let mut out = vec![0.0_f64; subject_count * n_traits];
    for tw in allele_weights {
        let Some(site) = section.site(tw.allele_idx) else {
            continue;
        };
        for s in 0..subject_count {
            let raw = u32::try_from(s).unwrap_or(u32::MAX);
            if site.carriers().contains(raw) {
                let d = if site.hom_alt().contains(raw) {
                    2.0
                } else {
                    1.0
                };
                for (t, &w) in tw.weights.iter().enumerate() {
                    if let Some(slot) = out.get_mut(s * n_traits + t) {
                        *slot += d * w;
                    }
                }
            }
        }
    }
    out
}

fn dense_xty_oracle(
    section: &ModalitySection,
    phenotypes: &[f64],
    n_traits: usize,
    subject_count: usize,
) -> Vec<(u32, Vec<f64>)> {
    let mut out = Vec::with_capacity(section.sites.len());
    for site in &section.sites {
        let mut dot = vec![0.0_f64; n_traits];
        for s in 0..subject_count {
            let raw = u32::try_from(s).unwrap_or(u32::MAX);
            if site.carriers().contains(raw) {
                let d = if site.hom_alt().contains(raw) {
                    2.0
                } else {
                    1.0
                };
                for (t, dst) in dot.iter_mut().enumerate() {
                    if let Some(&y) = phenotypes.get(s * n_traits + t) {
                        *dst += d * y;
                    }
                }
            }
        }
        out.push((site.allele_idx(), dot));
    }
    out.sort_unstable_by_key(|&(idx, _)| idx);
    out
}

fn assert_block_uses_both_ld_modes(
    anchor: &Bitmap,
    anchor_hom: &Bitmap,
    direct_ld: &Bitmap,
    comp_ld: &Bitmap,
    comp_hom: &Bitmap,
) -> Result<(), Box<dyn std::error::Error>> {
    let check_block = CommonPlaneBlock {
        universe: STRIPE_WIDTH,
        sites: vec![
            CommonSitePosting {
                site_key: 0,
                carriers: anchor.clone(),
                hom_alt: anchor_hom.clone(),
                phased: Bitmap::new(),
                pass: anchor.clone(),
            },
            CommonSitePosting {
                site_key: 1,
                carriers: direct_ld.clone(),
                hom_alt: Bitmap::new(),
                phased: Bitmap::new(),
                pass: direct_ld.clone(),
            },
            CommonSitePosting {
                site_key: 2,
                carriers: comp_ld.clone(),
                hom_alt: comp_hom.clone(),
                phased: Bitmap::new(),
                pass: comp_ld.clone(),
            },
        ],
    };
    let encoded_block = check_block.encode_wire()?;
    let (_, wire_recs) = CommonPlaneBlock::decode_wire_records(&encoded_block)?;
    assert!(
        wire_recs.iter().any(|r| matches!(
            r.carriers,
            CommonCarriersWire::LdDifflist {
                is_complement: false,
                ..
            }
        )),
        "expected direct LdDifflist site in CommonPlaneBlock"
    );
    assert!(
        wire_recs.iter().any(|r| matches!(
            r.carriers,
            CommonCarriersWire::LdDifflist {
                is_complement: true,
                ..
            }
        )),
        "expected 1-bit complement LdDifflist site in CommonPlaneBlock"
    );
    Ok(())
}

fn build_ld_and_rare_tile() -> Result<SuperTile, Box<dyn std::error::Error>> {
    let stripe = SubjectStripeId(0);
    let mut b = SuperTileBuilder::new(SuperTileId {
        window: WIN,
        stripe_group: 0,
    });
    let mut sec = ModalitySection::new(stripe, ModalitySlot::HiFiWgs, CallabilityPlane::empty(WIN));

    let mut anchor_ids = Vec::with_capacity(32_768);
    let mut state = 0x1234_5678_9ABC_DEF1_u64;
    for s in 0..STRIPE_WIDTH {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        if (state >> 63) == 1 {
            anchor_ids.push(s);
        }
    }
    let anchor = Bitmap::of(&anchor_ids);
    let anchor_hom = Bitmap::of(&anchor_ids.iter().step_by(5).copied().collect::<Vec<_>>());

    let direct_diff = Bitmap::of(&[0, 5, 19, 42, 100, 300, 777, 1_499, 2_000, 10_000, 65_000]);
    let direct_ld = anchor.xor(&direct_diff);

    let comp_diff = Bitmap::of(&[1, 8, 55, 250, 999, 1_400, 5_000, 30_000, 65_535]);
    let comp_ld = Bitmap::from_range(0..STRIPE_WIDTH)
        .andnot(&anchor)
        .xor(&comp_diff);
    let comp_hom = comp_ld.andnot(&Bitmap::of(&[2, 10, 20, 40, 80]));

    let full_hom_ld = anchor.xor(&Bitmap::of(&[3, 17, 88, 1_200, 4_444]));
    let direct_hom_ld = anchor.xor(&Bitmap::of(&[4, 21, 99, 1_333]));
    let direct_hom_sub: Bitmap = direct_hom_ld.iter().take(40).collect();

    assert_block_uses_both_ld_modes(&anchor, &anchor_hom, &direct_ld, &comp_ld, &comp_hom)?;

    let common_specs = [
        (100_u32, anchor, anchor_hom),
        (200_u32, direct_ld, Bitmap::new()),
        (300_u32, comp_ld, comp_hom),
        (400_u32, full_hom_ld.clone(), full_hom_ld),
        (500_u32, direct_hom_ld, direct_hom_sub),
    ];
    for (i, (pos, carriers, hom)) in common_specs.into_iter().enumerate() {
        let idx = b.add_allele(uid(pos, u8::try_from(i).unwrap_or(0)), pos)?;
        sec.sites.push(SitePlane::new(
            idx,
            carriers.clone(),
            hom,
            Bitmap::new(),
            carriers,
            Vec::new(),
        )?);
    }

    // Add Rare sites across cardinalities 1, 3, 25, 120.
    let rare_specs = [
        (1_000_u32, vec![42_u32], vec![42_u32]),
        (1_100_u32, vec![0, 500, 1_499], vec![500]),
        (
            1_200_u32,
            (0..25).map(|i| i * 53 + 7).collect(),
            vec![7, 60, 1_279],
        ),
        (
            1_300_u32,
            (0..120).map(|i| i * 11 + 2).collect(),
            (0..20).map(|i| i * 66 + 2).collect(),
        ),
    ];
    for (i, (pos, car, hom)) in rare_specs.into_iter().enumerate() {
        let idx = b.add_allele(uid(pos, u8::try_from(10 + i).unwrap_or(10)), pos)?;
        let c_bm = Bitmap::of(&car);
        let h_bm = Bitmap::of(&hom);
        sec.sites.push(SitePlane::new(
            idx,
            c_bm.clone(),
            h_bm,
            Bitmap::new(),
            c_bm,
            Vec::new(),
        )?);
    }

    b.add_section(sec, &AssayScope::FullGenome)?;
    Ok(b.build()?)
}

#[test]
fn compressed_xw_and_xty_match_dense_oracle_including_direct_and_complement_ld() -> TestResult {
    let tile = build_ld_and_rare_tile()?;
    let wire = tile.encode_wire()?;
    let view = SuperTileView::open(wire.as_slice())?;
    let sec = tile
        .section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
        .ok_or("missing section")?;

    let n_traits = 4_usize;
    let w_rows: Vec<[f64; 4]> = (0..tile.alleles().len())
        .map(|i| {
            let f = f64::from(u32::try_from(i).unwrap_or(0) + 1);
            [0.25 * f, -0.5 * f, 0.125 * f + 0.3, -1.2 / f]
        })
        .collect();
    let weights: Vec<TraitWeights<'_>> = w_rows
        .iter()
        .enumerate()
        .map(|(i, w)| TraitWeights {
            allele_idx: u32::try_from(i).unwrap_or(0),
            weights: w.as_slice(),
        })
        .collect();

    // Test both truncated subject_count < STRIPE_WIDTH AND a wider slice.
    for subject_count in [1_500_usize, 4_096_usize] {
        let oracle_xw = dense_xw_oracle(sec, &weights, n_traits, subject_count);

        let mut sec_scores = vec![0.0_f64; subject_count * n_traits];
        score_batch_xw_section(sec, &weights, n_traits, subject_count, &mut sec_scores)?;
        let mut wire_scores = vec![0.0_f64; subject_count * n_traits];
        score_batch_xw_wire(
            &view,
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            &weights,
            n_traits,
            subject_count,
            &mut wire_scores,
        )?;

        for ((&o, &s), &w) in oracle_xw
            .iter()
            .zip(sec_scores.iter())
            .zip(wire_scores.iter())
        {
            assert!((o - s).abs() < 1e-12, "section XW mismatch: {o} vs {s}");
            assert!((o - w).abs() < 1e-12, "wire XW mismatch: {o} vs {w}");
        }

        // Synthetic multi-trait phenotypes Y.
        let mut pheno = Vec::with_capacity(subject_count * n_traits);
        let mut st = 0xDEAD_BEEF_CAFE_BABE_u64;
        for _ in 0..(subject_count * n_traits) {
            st = st.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let frac = f64::from(u32::try_from(st >> 40).unwrap_or(0)) / f64::from(1_u32 << 24);
            pheno.push(frac * 2.0 - 1.0);
        }
        let oracle_xty = dense_xty_oracle(sec, &pheno, n_traits, subject_count);
        let wire_xty = gwas_xty_wire(
            &view,
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            &pheno,
            n_traits,
            subject_count,
        )?;
        assert_eq!(wire_xty.len(), oracle_xty.len());
        for ((o_idx, o_vec), (w_idx, w_vec)) in oracle_xty.iter().zip(wire_xty.iter()) {
            assert_eq!(o_idx, w_idx);
            for (&o, &w) in o_vec.iter().zip(w_vec.iter()) {
                assert!(
                    (o - w).abs() < 1e-11,
                    "X^T Y mismatch at allele {o_idx}: oracle={o} wire={w}"
                );
            }
        }
    }
    Ok(())
}

proptest! {
    #[test]
    fn prop_matmul_wire_matches_dense_oracle(
        subject_count in 16usize..128,
        n_traits in 1usize..5,
        seed in any::<u64>(),
    ) {
        let mut st = seed.wrapping_add(1);
        let mut next = || {
            st = st.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            st
        };
        let mut b = SuperTileBuilder::new(SuperTileId {
            window: WIN,
            stripe_group: 0,
        });
        let mut sec = ModalitySection::new(
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            CallabilityPlane::empty(WIN),
        );
        let n_sites = 6_usize;
        for i in 0..n_sites {
            let pos = u32::try_from(i * 100 + 5).unwrap_or(5);
            let mut carriers = Bitmap::new();
            let mut hom = Bitmap::new();
            for s in 0..subject_count {
                if next() % 4 == 0 {
                    let raw = u32::try_from(s).unwrap_or(0);
                    carriers.add(raw);
                    if next() % 3 == 0 {
                        hom.add(raw);
                    }
                }
            }
            if !carriers.is_empty() {
                let idx = b
                    .add_allele(uid(pos, u8::try_from(i).unwrap_or(0)), pos)
                    .map_err(|e| TestCaseError::fail(e.to_string()))?;
                sec.sites.push(
                    SitePlane::new(idx, carriers.clone(), hom, Bitmap::new(), carriers, Vec::new())
                        .map_err(|e| TestCaseError::fail(e.to_string()))?,
                );
            }
        }
        b.add_section(sec, &AssayScope::FullGenome)
            .map_err(|e| TestCaseError::fail(e.to_string()))?;
        let tile = b.build().map_err(|e| TestCaseError::fail(e.to_string()))?;
        let wire = tile
            .encode_wire()
            .map_err(|e| TestCaseError::fail(e.to_string()))?;
        let view = SuperTileView::open(wire.as_slice())
            .map_err(|e| TestCaseError::fail(e.to_string()))?;
        let section = tile
            .section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
            .ok_or_else(|| TestCaseError::fail("missing section"))?;

        let mut w_storage: Vec<Vec<f64>> = Vec::new();
        for _ in 0..tile.alleles().len() {
            let mut row = Vec::with_capacity(n_traits);
            for _ in 0..n_traits {
                let f = f64::from(u16::try_from(next() & 0xFFFF).unwrap_or(0)) / 32_768.0 - 1.0;
                row.push(f);
            }
            w_storage.push(row);
        }
        let tws: Vec<TraitWeights<'_>> = w_storage
            .iter()
            .enumerate()
            .map(|(i, w)| TraitWeights {
                allele_idx: u32::try_from(i).unwrap_or(0),
                weights: w.as_slice(),
            })
            .collect();

        let oracle_xw = dense_xw_oracle(section, &tws, n_traits, subject_count);
        let mut wire_xw = vec![0.0_f64; subject_count * n_traits];
        score_batch_xw_wire(
            &view,
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            &tws,
            n_traits,
            subject_count,
            &mut wire_xw,
        )
        .map_err(|e| TestCaseError::fail(e.to_string()))?;
        for (&o, &w) in oracle_xw.iter().zip(wire_xw.iter()) {
            prop_assert!((o - w).abs() < 1e-11);
        }

        let mut pheno = Vec::with_capacity(subject_count * n_traits);
        for _ in 0..(subject_count * n_traits) {
            let f = f64::from(u16::try_from(next() & 0xFFFF).unwrap_or(0)) / 32_768.0 - 1.0;
            pheno.push(f);
        }
        let oracle_xty = dense_xty_oracle(section, &pheno, n_traits, subject_count);
        let wire_xty = gwas_xty_wire(
            &view,
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            &pheno,
            n_traits,
            subject_count,
        )
        .map_err(|e| TestCaseError::fail(e.to_string()))?;
        prop_assert_eq!(wire_xty.len(), oracle_xty.len());
        for ((oi, ov), (wi, wv)) in oracle_xty.iter().zip(wire_xty.iter()) {
            prop_assert_eq!(oi, wi);
            for (&o, &w) in ov.iter().zip(wv.iter()) {
                prop_assert!((o - w).abs() < 1e-11);
            }
        }
    }
}
