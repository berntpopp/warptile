//! Multi-technology `ANDNOT` cascade, Three-Factor Callability, ploidy, and `*` accounting.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_possible_truncation
)]

use proptest::prelude::*;
use warptile_core::{
    ContigPloidyKind, LocalSubjectId, ModalitySlot, ParIntervals, PrecedenceOrder, SexKaryotype,
    VariantClass, expected_ploidy,
};
use warptile_stripe::cascade::{
    CascadeConfig, KaryotypeMasks, ModalityCallabilityInputs, StripeBitset, StripeCascadeBenchUnit,
    evaluate_stripe_cascade,
};

fn bits(ids: &[u16]) -> StripeBitset {
    StripeBitset::from_ids(ids.iter().copied().map(LocalSubjectId))
}

fn range(a: u16, b: u32) -> StripeBitset {
    StripeBitset::from_range(a, b)
}

fn snv_config(cohort: StripeBitset) -> CascadeConfig {
    let mut cfg =
        CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), 1_000);
    cfg.cohort_mask = cohort;
    cfg
}

fn wgs(slot: ModalitySlot, scope: StripeBitset, pass: StripeBitset) -> ModalityCallabilityInputs {
    let mut m = ModalityCallabilityInputs::new(slot);
    m.assay_scope_mask = scope;
    m.sample_ref_pass_mask = pass;
    m
}

#[test]
fn andnot_cascade_never_double_counts_and_reports_concordance() {
    let mut hifi = wgs(ModalitySlot::HiFiWgs, range(0, 100), range(0, 100));
    hifi.het_carriers = bits(&[1, 2]);
    let mut srs = wgs(ModalitySlot::SrsWgs, range(0, 100), range(0, 100));
    srs.het_carriers = bits(&[1, 2, 3]);
    srs.hom_alt_carriers = bits(&[4]);
    let inputs = vec![srs, hifi];
    let result = evaluate_stripe_cascade(&snv_config(range(0, 100)), &inputs).unwrap();

    assert_eq!(result.claimed_by(ModalitySlot::HiFiWgs).popcnt(), 100);
    assert!(result.claimed_by(ModalitySlot::SrsWgs).is_empty());
    assert!(
        !result
            .claimed_by(ModalitySlot::HiFiWgs)
            .intersects(result.claimed_by(ModalitySlot::SrsWgs))
    );
    assert_eq!(result.ac, 2);
    assert_eq!(result.hom_alt_count, 0);
    assert_eq!(result.an_non_star, 200);
    assert_eq!(result.callable_subjects, 100);
    assert_eq!(*result.effective_het_carriers, bits(&[1, 2]));

    let cell = result
        .concordance(ModalitySlot::SrsWgs, ModalitySlot::HiFiWgs)
        .unwrap();
    assert_eq!(
        cell.first,
        ModalitySlot::HiFiWgs,
        "cells follow precedence order"
    );
    assert_eq!(cell.overlap_callable, 100);
    assert_eq!(cell.concordant_carriers, bits(&[1, 2]));
    assert_eq!(cell.discordant, bits(&[3, 4]));
}

#[test]
fn per_locus_dropout_falls_back_to_next_modality() {
    let hifi = wgs(ModalitySlot::HiFiWgs, range(0, 100), range(0, 50));
    let mut ont = wgs(ModalitySlot::OntWgs, range(0, 100), range(40, 100));
    ont.het_carriers = bits(&[60, 45]);
    let mut srs = wgs(ModalitySlot::SrsWgs, range(0, 100), range(0, 100));
    srs.hom_alt_carriers = bits(&[60, 70]);
    let inputs = vec![hifi, ont, srs];
    let result = evaluate_stripe_cascade(&snv_config(range(0, 100)), &inputs).unwrap();
    // SNV precedence: HiFi > DeNovo > SRS-WGS > Giraffe > ONT.
    assert_eq!(result.claimed_by(ModalitySlot::HiFiWgs).popcnt(), 50);
    assert_eq!(result.claimed_by(ModalitySlot::SrsWgs).popcnt(), 50);
    assert!(result.claimed_by(ModalitySlot::OntWgs).is_empty());
    assert_eq!(result.callable_subjects, 100);
    assert_eq!(result.an_non_star, 200);
    assert_eq!(
        result.ac, 4,
        "two SRS hom-alt subjects in the dropout region"
    );
    assert_eq!(result.hom_alt_count, 2);
    let total: u64 = result
        .claimed_by_modality
        .iter()
        .map(StripeBitset::popcnt)
        .sum();
    assert_eq!(
        total, result.callable_subjects,
        "every human counted at most once"
    );
}

#[test]
fn site_qc_failed_modality_is_excluded_from_joint_an() {
    let mut hifi = wgs(ModalitySlot::HiFiWgs, range(0, 100), range(0, 100));
    hifi.tech_mappability_and_site_pass = false;
    hifi.hom_alt_carriers = bits(&[1, 2, 3]);
    let mut srs = wgs(ModalitySlot::SrsWgs, range(0, 60), range(0, 60));
    srs.het_carriers = bits(&[5]);
    let inputs = vec![hifi, srs];
    let result = evaluate_stripe_cascade(&snv_config(range(0, 100)), &inputs).unwrap();
    assert!(result.claimed_by(ModalitySlot::HiFiWgs).is_empty());
    assert_eq!(result.an_non_star, 120);
    assert_eq!(result.ac, 1);

    let mut locus_masked = wgs(ModalitySlot::HiFiWgs, range(0, 10), range(0, 10));
    locus_masked.locus_pass_mask = Some(range(0, 4));
    let r = evaluate_stripe_cascade(
        &snv_config(StripeBitset::full()),
        std::slice::from_ref(&locus_masked),
    )
    .unwrap();
    assert_eq!(r.callable_subjects, 4);
}

#[test]
fn targeted_assay_requires_resolution_pass() {
    let mut amplicon = wgs(ModalitySlot::TargetedAmplicon, range(0, 10), range(0, 10));
    let unprobed = evaluate_stripe_cascade(
        &snv_config(StripeBitset::full()),
        std::slice::from_ref(&amplicon),
    )
    .unwrap();
    assert_eq!(
        unprobed.an_total_with_star, 0,
        "unprobed targeted alleles never enter AN"
    );

    amplicon.is_targeted_resolution_pass = Some(range(0, 5));
    amplicon.het_carriers = bits(&[2, 7]);
    let probed = evaluate_stripe_cascade(
        &snv_config(StripeBitset::full()),
        std::slice::from_ref(&amplicon),
    )
    .unwrap();
    assert_eq!(probed.callable_subjects, 5);
    assert_eq!(probed.an_non_star, 10);
    assert_eq!(probed.ac, 1, "carrier 7 failed resolution");
}

#[test]
fn cohort_mask_restricts_contributions() {
    let mut hifi = wgs(ModalitySlot::HiFiWgs, range(0, 100), range(0, 100));
    hifi.het_carriers = bits(&[10, 90]);
    let result =
        evaluate_stripe_cascade(&snv_config(range(0, 50)), std::slice::from_ref(&hifi)).unwrap();
    assert_eq!(result.callable_subjects, 50);
    assert_eq!(result.ac, 1);
}

fn chrx_config(pos: u32) -> CascadeConfig {
    let mut cfg = snv_config(range(0, 20));
    cfg.contig_ploidy_kind = ContigPloidyKind::ChrX;
    cfg.pos_0based = pos;
    cfg.par = ParIntervals::grch38();
    cfg.karyotypes = KaryotypeMasks {
        xy: range(0, 10),
        xx: range(10, 20),
        ..KaryotypeMasks::default()
    };
    cfg
}

#[test]
fn chrx_par_non_par_and_ploidy_exceptions() {
    let mut hifi = wgs(ModalitySlot::HiFiWgs, range(0, 20), range(0, 20));
    hifi.hom_alt_carriers = bits(&[0]);
    hifi.het_carriers = bits(&[15]);

    let non_par =
        evaluate_stripe_cascade(&chrx_config(50_000_000), std::slice::from_ref(&hifi)).unwrap();
    assert_eq!(non_par.an_non_star, 10 + 20);
    assert_eq!(non_par.ac, 2);
    assert_eq!(non_par.hemizygous_count, 1);
    assert_eq!(non_par.hom_alt_count, 0);

    let par = evaluate_stripe_cascade(&chrx_config(100_000), std::slice::from_ref(&hifi)).unwrap();
    assert_eq!(par.an_non_star, 40);
    assert_eq!(par.ac, 3);
    assert_eq!(par.hom_alt_count, 1);

    hifi.ploidy_zero = bits(&[12]);
    hifi.ploidy_haploid = bits(&[13]);
    hifi.ploidy_diploid = bits(&[3]);
    let exc =
        evaluate_stripe_cascade(&chrx_config(50_000_000), std::slice::from_ref(&hifi)).unwrap();
    assert_eq!(exc.an_non_star, 30 - 2 - 1 + 1);
    assert_eq!(exc.callable_subjects, 19);

    let mut chry = chrx_config(20_000_000);
    chry.contig_ploidy_kind = ContigPloidyKind::ChrY;
    let males_only = wgs(ModalitySlot::HiFiWgs, range(0, 20), range(0, 20));
    let y = evaluate_stripe_cascade(&chry, std::slice::from_ref(&males_only)).unwrap();
    assert_eq!(y.an_non_star, 10);
    assert_eq!(y.callable_subjects, 10);
}

#[test]
fn spanning_deletion_star_accounting_is_exact() {
    let mut hifi = wgs(ModalitySlot::HiFiWgs, range(0, 10), range(0, 10));
    hifi.het_carriers = bits(&[1]);
    hifi.star_het = bits(&[1, 4]);
    hifi.star_hom = bits(&[2]);
    hifi.hom_alt_carriers = bits(&[3]);
    let r =
        evaluate_stripe_cascade(&snv_config(range(0, 10)), std::slice::from_ref(&hifi)).unwrap();
    assert_eq!(r.an_total_with_star, 20);
    assert_eq!(r.star_ac, 1 + 1 + 2);
    assert_eq!(r.an_non_star, 16);
    assert_eq!(r.ac, 3);
    assert_eq!(r.an_non_star + r.star_ac, r.an_total_with_star);
    let summary = r.an_summary();
    assert_eq!(
        summary.an_non_star + summary.star_ac,
        summary.an_total_with_star
    );
    assert_eq!(*r.effective_star_carriers, bits(&[1, 2, 4]));

    let mut cfg = chrx_config(50_000_000);
    cfg.cohort_mask = range(0, 10);
    let mut male = wgs(ModalitySlot::HiFiWgs, range(0, 10), range(0, 10));
    male.star_hom = bits(&[5]);
    male.star_het = bits(&[6]);
    let hemi = evaluate_stripe_cascade(&cfg, std::slice::from_ref(&male)).unwrap();
    assert_eq!(hemi.an_total_with_star, 10);
    assert_eq!(hemi.star_ac, 2);
    assert_eq!(hemi.an_non_star + hemi.star_ac, hemi.an_total_with_star);
}

#[test]
fn cascade_rejects_duplicate_inputs_and_bad_precedence() {
    let a = wgs(ModalitySlot::HiFiWgs, range(0, 10), range(0, 10));
    let dup = vec![a.clone(), a.clone()];
    assert!(evaluate_stripe_cascade(&snv_config(StripeBitset::full()), &dup).is_err());
    let mut cfg = snv_config(StripeBitset::full());
    cfg.precedence = PrecedenceOrder([ModalitySlot::HiFiWgs; 8]);
    assert!(evaluate_stripe_cascade(&cfg, std::slice::from_ref(&a)).is_err());
    let empty = evaluate_stripe_cascade(&snv_config(StripeBitset::full()), &[]).unwrap();
    assert_eq!(empty.an_total_with_star, 0);
    assert_eq!(empty.concordance_matrix, Vec::new());
}

#[test]
fn bench_unit_is_deterministic_and_scales_linearly() {
    let unit = StripeCascadeBenchUnit::synthetic(42, 3, 20);
    assert_eq!(unit.inputs.len(), 3);
    let once = unit.run_once().unwrap();
    assert!(once.callable_subjects > 0);
    assert_eq!(once.an_non_star + once.star_ac, once.an_total_with_star);
    let again = StripeCascadeBenchUnit::synthetic(42, 3, 20)
        .run_once()
        .unwrap();
    assert_eq!(once, again);
    let totals = unit.run_stripes(3).unwrap();
    assert_eq!(totals.stripe_evaluations, 3);
    assert_eq!(totals.ac.0, 3 * once.ac);
    assert_eq!(totals.an_non_star.0, 3 * once.an_non_star);
    let all = StripeCascadeBenchUnit::synthetic(7, 8, 5);
    assert_eq!(all.inputs.len(), 8);
    let r = all.run_once().unwrap();
    let claimed: u64 = r.claimed_by_modality.iter().map(StripeBitset::popcnt).sum();
    assert!(claimed >= r.callable_subjects);
}

#[test]
fn karyotypes_from_iter_and_mitochondrial_ploidy() {
    let km = KaryotypeMasks::from_karyotypes([
        (LocalSubjectId(0), SexKaryotype::XX),
        (LocalSubjectId(1), SexKaryotype::XY),
        (LocalSubjectId(2), SexKaryotype::XO),
        (LocalSubjectId(3), SexKaryotype::XXY),
        (LocalSubjectId(4), SexKaryotype::XYY),
        (LocalSubjectId(5), SexKaryotype::Unknown),
    ]);
    let mut cfg = snv_config(range(0, 6));
    cfg.contig_ploidy_kind = ContigPloidyKind::Mitochondrial;
    cfg.karyotypes = km;
    let mut hifi = wgs(ModalitySlot::HiFiWgs, range(0, 6), range(0, 6));
    hifi.het_carriers = bits(&[1]);
    hifi.hom_alt_carriers = bits(&[3]);
    let r = evaluate_stripe_cascade(&cfg, std::slice::from_ref(&hifi)).unwrap();
    assert_eq!(r.callable_subjects, 6);
    assert_eq!(r.an_non_star, 6);
    assert_eq!(r.ac, 2);
    assert_eq!(r.hemizygous_count, 2);
    assert_eq!(r.hom_alt_count, 0);
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]

    #[test]
    fn cascade_matches_per_subject_scalar_oracle(
        kind_idx in 0_u8..4,
        pos_in_par in any::<bool>(),
        cohort_bits in any::<u64>(),
        karyo_codes in proptest::collection::vec(0_u8..6, 64),
        mod_specs in proptest::collection::vec(
            (any::<bool>(), any::<u64>(), any::<u64>(), any::<u64>(), any::<u64>(), any::<u64>(), any::<u64>(), any::<u64>(), any::<u64>(), any::<u64>()),
            1..=4
        ),
    ) {
        let slots = [
            ModalitySlot::HiFiWgs,
            ModalitySlot::SrsWgs,
            ModalitySlot::OntWgs,
            ModalitySlot::TargetedAmplicon,
        ];
        let kind = match kind_idx {
            0 => ContigPloidyKind::Autosome,
            1 => ContigPloidyKind::ChrX,
            2 => ContigPloidyKind::ChrY,
            _ => ContigPloidyKind::Mitochondrial,
        };
        let pos = if pos_in_par { 100_000 } else { 50_000_000 };
        let par = ParIntervals::grch38();
        let to_karyo = |code: u8| match code {
            0 => SexKaryotype::XX,
            1 => SexKaryotype::XY,
            2 => SexKaryotype::XO,
            3 => SexKaryotype::XXY,
            4 => SexKaryotype::XYY,
            _ => SexKaryotype::Unknown,
        };
        let mask64 = |bits_u64: u64| {
            StripeBitset::from_ids(
                (0..64_u16).filter(|&i| (bits_u64 >> i) & 1 != 0).map(LocalSubjectId),
            )
        };
        let mut cfg = CascadeConfig::autosomal(
            PrecedenceOrder::default_for_class(VariantClass::Snv),
            pos,
        );
        cfg.contig_ploidy_kind = kind;
        cfg.par = par.clone();
        cfg.cohort_mask = mask64(cohort_bits);
        cfg.karyotypes = KaryotypeMasks::from_karyotypes(
            karyo_codes.iter().enumerate().map(|(i, &c)| (LocalSubjectId(i as u16), to_karyo(c))),
        );

        let mut inputs = Vec::new();
        for (idx, &(qc, scope, pass, res, het, hom, shet, shom, p0, p1)) in mod_specs.iter().enumerate() {
            let slot = slots[idx];
            let mut m = ModalityCallabilityInputs::new(slot);
            m.tech_mappability_and_site_pass = qc;
            m.assay_scope_mask = mask64(scope);
            m.sample_ref_pass_mask = mask64(pass);
            if slot.is_targeted() {
                m.is_targeted_resolution_pass = Some(mask64(res));
            }
            m.het_carriers = mask64(het);
            m.hom_alt_carriers = mask64(hom);
            m.star_het = mask64(shet);
            m.star_hom = mask64(shom);
            m.ploidy_zero = mask64(p0);
            m.ploidy_haploid = mask64(p1);
            inputs.push(m);
        }

        let got = evaluate_stripe_cascade(&cfg, &inputs).unwrap();

        // Pairwise disjointness across all 8 modality claims (zero double-counting).
        for a in 0..8 {
            for b in (a + 1)..8 {
                prop_assert!(!got.claimed_by_modality[a].intersects(&got.claimed_by_modality[b]));
            }
        }

        // Independent scalar per-subject reference oracle.
        let (mut ac, mut hom_cnt, mut hemi_cnt, mut star_ac, mut an_tot, mut subj) = (0_u64, 0, 0, 0, 0, 0);
        for s in 0..64_u16 {
            let id = LocalSubjectId(s);
            if !cfg.cohort_mask.contains(id) {
                continue;
            }
            let winner = cfg.precedence.0.iter().find_map(|&slot| {
                let m = inputs.iter().find(|i| i.modality == slot)?;
                if !m.tech_mappability_and_site_pass || !m.assay_scope_mask.contains(id) {
                    return None;
                }
                if let Some(res) = &m.is_targeted_resolution_pass
                    && !res.contains(id)
                {
                    return None;
                }
                let has_call = m.sample_ref_pass_mask.contains(id)
                    || m.het_carriers.contains(id)
                    || m.hom_alt_carriers.contains(id)
                    || m.star_het.contains(id)
                    || m.star_hom.contains(id);
                has_call.then_some(m)
            });
            let Some(m) = winner else { continue };
            let ploidy = if m.ploidy_zero.contains(id) {
                0
            } else if m.ploidy_haploid.contains(id) {
                1
            } else if m.ploidy_diploid.contains(id) {
                2
            } else {
                expected_ploidy(to_karyo(karyo_codes[usize::from(s)]), kind, pos, &par)
            };
            if ploidy == 0 {
                continue;
            }
            subj += 1;
            an_tot += u64::from(ploidy);
            let is_hom = m.hom_alt_carriers.contains(id);
            let is_het = !is_hom && m.het_carriers.contains(id);
            let is_alt = is_hom || is_het;
            let is_shom = !is_alt && m.star_hom.contains(id);
            let is_shet = !is_hom && !is_shom && m.star_het.contains(id);
            if ploidy == 2 {
                if is_hom {
                    ac += 2;
                    hom_cnt += 1;
                } else if is_het {
                    ac += 1;
                }
                if is_shom {
                    star_ac += 2;
                } else if is_shet {
                    star_ac += 1;
                }
            } else if is_alt {
                ac += 1;
                hemi_cnt += 1;
            } else if is_shom || is_shet {
                star_ac += 1;
            }
        }
        prop_assert_eq!(got.ac, ac);
        prop_assert_eq!(got.hom_alt_count, hom_cnt);
        prop_assert_eq!(got.hemizygous_count, hemi_cnt);
        prop_assert_eq!(got.star_ac, star_ac);
        prop_assert_eq!(got.an_total_with_star, an_tot);
        prop_assert_eq!(got.an_non_star, an_tot - star_ac);
        prop_assert_eq!(got.callable_subjects, subj);
        prop_assert!(got.ac <= got.an_non_star);
    }
}
