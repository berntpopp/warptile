//! Unit tests for [`super`] (`analytics_roh`): multiallelic genotype preservation, `chrX`
//! carriers-only guard with haploid males, `F_ROH` bounds, and finite-sample bias-corrected `r^2`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::ld::pairwise_r2_adjusted;
use super::*;

fn collector(params: &RohParams, persons: usize, copies_in_store: u64) -> Collector<'_> {
    Collector {
        params,
        persons,
        copies_in_store,
        without_two_x: &[],
        req_slots: &[],
        ld_slots: &[],
        pos: 0,
        alleles: Vec::new(),
        pos_called: 0,
        sum_with_copies: 0,
        pos_has_one_x: false,
        has_carriers_only: false,
        classes: Vec::new(),
        out: Vec::new(),
    }
}

#[test]
fn multiallelic_hom_call_does_not_overwrite_heterozygous() {
    let params = RohParams {
        min_af: 0.01,
        ..RohParams::default()
    };
    let mut c = collector(&params, 6, 200);
    let alt1 = SiteGenotypes {
        pos: 500,
        ac: 3,
        an: 12,
        with_copies: 2,
        carriers: vec![(0, 1), (1, 2)],
        ..SiteGenotypes::default()
    };
    let alt2 = SiteGenotypes {
        pos: 500,
        ac: 4,
        an: 12,
        with_copies: 3,
        carriers: vec![(0, 2), (1, 1), (2, 1)],
        ..SiteGenotypes::default()
    };
    c.add(&alt1, false);
    c.add(&alt2, false);
    c.finish();
    assert!(!c.has_carriers_only);
    assert_eq!(c.out.len(), 1);
    assert_eq!(c.out[0].classes[0], HETEROZYGOUS);
    assert_eq!(c.out[0].classes[1], HETEROZYGOUS);
    assert_eq!(c.out[0].classes[2], HETEROZYGOUS);
}

#[test]
fn chrx_never_triggers_carriers_only_when_haploid_males_lower_an() {
    let params = RohParams::for_preset(RohPreset::Exome);
    let mut c = collector(&params, 4, 20);
    // Haploid males lower AN below 2*live so pos_called <= 2 * with_copies on non-PAR chrX;
    // B-B1: carriers-only mode must NEVER activate on chrX non-PAR.
    let site = SiteGenotypes {
        pos: 1000,
        ac: 6,
        an: 12,
        with_copies: 6,
        carriers: vec![(0, 2)],
        ..SiteGenotypes::default()
    };
    c.add(&site, true);
    c.finish();
    assert!(!c.has_carriers_only);
}

#[test]
fn f_roh_handles_zero_denominator_and_overflow_bounds() {
    let report = RohReport {
        autosomal_covered_bp: 0,
        ..RohReport::default()
    };
    assert_eq!(report.f_roh(0, None).unwrap(), None);
    assert!(report.f_roh(0, Some(0)).is_err());
    assert!(report.f_roh(2_000, Some(1_000)).is_err());
    let f = report.f_roh(250, Some(1_000)).unwrap().unwrap();
    assert!((f - 0.25).abs() < 1e-12);
}

#[test]
fn pairwise_r2_bias_correction_keeps_linked_at_one_and_unlinked_low() {
    let a = vec![0, 0, 1, 1, 2, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 2];
    let linked = a.clone();
    assert!((pairwise_r2_adjusted(&a, &linked, 20).unwrap() - 1.0).abs() < 1e-9);
    // Orthogonal pattern across 20 subjects.
    let unlinked = vec![0, 2, 0, 2, 0, 2, 1, 1, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 1, 1];
    assert!(pairwise_r2_adjusted(&a, &unlinked, 20).unwrap() < 0.05);
    // Fewer than min_cohort usable diploid genotypes returns None (skipped).
    let short = vec![0, 1, 2, 0, 1];
    assert!(pairwise_r2_adjusted(&short, &short, 20).is_none());
}
