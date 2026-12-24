//! Per-allele region summary row and cohort-wide population-genetics finalization for
//! [`crate::WarptileEngine::query_region_summary`].

use serde::{Deserialize, Serialize};
use warptile_core::AlleleUid;
use warptile_core::popgen::SitePopgenStats;

use crate::query_eval::{AlleleDose, LocusState};

/// Per-allele summary row produced by [`crate::WarptileEngine::query_region_summary`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RegionSiteSummary {
    /// Zero-based genomic anchor position of the allele.
    pub pos_0based: u32,
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Germline allele count.
    pub ac: u64,
    /// Germline allele count restricted to `FILTER == PASS` calls.
    pub ac_pass: u64,
    /// Non-star allele number (`an_total_with_star - star_ac`).
    pub an_non_star: u64,
    /// Spanning-deletion (`*`) allele count.
    pub star_ac: u64,
    /// Total callable allele number including spanning deletions (`*`).
    pub an_total_with_star: u64,
    /// Distinct callable subjects with effective ploidy `> 0`.
    pub callable_subjects: u64,
    /// Subjects with clamped allele dosage `> 0`.
    pub carrier_subjects: u64,
    /// Subjects with homozygous alternate calls (`dosage >= 2`).
    pub hom_alt_subjects: u64,
    /// Subjects without the allele among those eligible for Hardy-Weinberg statistics: called
    /// diploid without `*`, and not known to be male on non-pseudoautosomal chrX.
    pub hwe_hom_ref: u64,
    /// Eligible subjects with one copy.
    pub hwe_het: u64,
    /// Eligible subjects with two copies.
    pub hwe_hom_alt: u64,
    /// Exact two-sided Hardy-Weinberg equilibrium mid-p value over the eligible subjects (`1.0` if
    /// there are none).
    pub hwe_mid_p: f64,
    /// Wright's inbreeding coefficient `F` over the eligible subjects (`None` if there are
    /// none or the site is monomorphic).
    pub inbreeding_f: Option<f64>,
}

impl RegionSiteSummary {
    /// Genotype counts of the subjects eligible for Hardy-Weinberg statistics.
    #[must_use]
    pub const fn popgen_stats(&self) -> SitePopgenStats {
        SitePopgenStats {
            n_hom_ref: self.hwe_hom_ref,
            n_het: self.hwe_het,
            n_hom_alt: self.hwe_hom_alt,
            ab_het_alt_sum: 0,
            ab_het_dp_sum: 0,
        }
    }

    pub(super) const fn empty(pos_0based: u32, allele_uid: AlleleUid) -> Self {
        Self {
            pos_0based,
            allele_uid,
            ac: 0,
            ac_pass: 0,
            an_non_star: 0,
            star_ac: 0,
            an_total_with_star: 0,
            callable_subjects: 0,
            carrier_subjects: 0,
            hom_alt_subjects: 0,
            hwe_hom_ref: 0,
            hwe_het: 0,
            hwe_hom_alt: 0,
            hwe_mid_p: 1.0,
            inbreeding_f: None,
        }
    }

    /// Adds the counts of one stripe.
    pub(super) fn add_stripe(&mut self, state: &LocusState, dose: &AlleleDose) {
        let add = |slot: &mut u64, value: u64| *slot = slot.saturating_add(value);
        add(&mut self.callable_subjects, state.callable);
        add(&mut self.an_total_with_star, state.an_total);
        add(&mut self.star_ac, state.star_ac);
        add(
            &mut self.an_non_star,
            state.an_total.saturating_sub(state.star_ac),
        );
        let counts = dose.counts();
        let (mut het, mut hom) = (0, 0);
        if counts.carriers > 0 {
            add(&mut self.ac, counts.ac);
            add(&mut self.ac_pass, counts.ac_pass);
            add(&mut self.carrier_subjects, counts.carriers);
            add(&mut self.hom_alt_subjects, counts.hom_alt);
            het = dose.one.and_popcnt(&state.hwe);
            hom = dose.two.and_popcnt(&state.hwe);
        }
        add(&mut self.hwe_het, het);
        add(&mut self.hwe_hom_alt, hom);
        add(
            &mut self.hwe_hom_ref,
            state.hwe_subjects.saturating_sub(het).saturating_sub(hom),
        );
    }
}
