//! Per-allele region summary row and cohort-wide population-genetics finalization for
//! [`crate::WarptileEngine::query_region_summary`].

use serde::{Deserialize, Serialize};
use warptile_core::AlleleUid;
use warptile_core::popgen::SitePopgenStats;

use crate::query::ResolvedSubject;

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
    /// Exact two-sided Hardy-Weinberg equilibrium mid-p value across the global cohort.
    pub hwe_mid_p: f64,
    /// Wright's inbreeding coefficient `F` across the global cohort (`None` if empty/monomorphic).
    pub inbreeding_f: Option<f64>,
}

impl RegionSiteSummary {
    /// Derives diploid genotype sufficient statistics from the aggregated cohort counts.
    #[must_use]
    pub const fn popgen_stats(&self) -> SitePopgenStats {
        SitePopgenStats {
            n_hom_ref: self.callable_subjects.saturating_sub(self.carrier_subjects),
            n_het: self.carrier_subjects.saturating_sub(self.hom_alt_subjects),
            n_hom_alt: self.hom_alt_subjects,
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
            hwe_mid_p: 1.0,
            inbreeding_f: None,
        }
    }

    pub(super) fn add_an(&mut self, callable: u64, an_total: u64, star: u64) {
        self.callable_subjects = self.callable_subjects.saturating_add(callable);
        self.an_total_with_star = self.an_total_with_star.saturating_add(an_total);
        self.star_ac = self.star_ac.saturating_add(star);
        self.an_non_star = self
            .an_non_star
            .saturating_add(an_total.saturating_sub(star));
    }

    pub(super) fn add_resolved(&mut self, r: &ResolvedSubject) {
        self.add_an(1, u64::from(r.ploidy), u64::from(r.star));
        if let Some((call, dosage)) = r.call {
            self.ac = self.ac.saturating_add(u64::from(dosage));
            if call.pass {
                self.ac_pass = self.ac_pass.saturating_add(u64::from(dosage));
            }
            if dosage > 0 {
                self.carrier_subjects = self.carrier_subjects.saturating_add(1);
                if call.hom && dosage >= 2 {
                    self.hom_alt_subjects = self.hom_alt_subjects.saturating_add(1);
                }
            }
        }
    }

    pub(super) fn finalize_popgen(&mut self) {
        let stats = self.popgen_stats();
        self.hwe_mid_p = stats.hwe_mid_p();
        self.inbreeding_f = stats.inbreeding_f();
    }
}
