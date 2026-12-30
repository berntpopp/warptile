//! Cohort outlier queries and per-locus distribution statistics for [`TrCatalog`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::GlobalSubjectId;

use crate::analytics::usize_to_f64;

use super::clinical::{robust_scale_loo_sums, sorted_median, sorted_median_f64, sorted_quantile};
use super::{
    TrCatalog, TrClinicalClass, TrLocusRecord, TrLocusStats, TrOutlierHit, TrOutlierQuery,
};

impl TrLocusRecord {
    /// Computes cohort-wide allele length & repeat-unit summary statistics at this locus.
    #[must_use]
    pub fn stats(
        &self,
        min_span_reads: u16,
        live_subjects: Option<&BTreeSet<GlobalSubjectId>>,
    ) -> TrLocusStats {
        let mut lengths: Vec<u32> = Vec::with_capacity(self.calls.len().saturating_mul(2));
        let mut n_samples = 0_u32;
        for call in &self.calls {
            if live_subjects.is_some_and(|live| !live.contains(&call.subject_id)) {
                continue;
            }
            if call.meets_span_reads(min_span_reads) && call.called_alleles().next().is_some() {
                n_samples = n_samples.saturating_add(1);
            }
            for a in call.called_alleles() {
                if min_span_reads == 0 || a.span_reads.is_some_and(|sd| sd >= min_span_reads) {
                    lengths.push(a.length_bp);
                }
            }
        }
        lengths.sort_unstable();
        let n_alleles = u32::try_from(lengths.len()).unwrap_or(u32::MAX);
        if lengths.is_empty() {
            return TrLocusStats {
                trid: self.trid.clone(),
                contig: self.contig.clone(),
                start_0based: self.start_0based,
                end_0based_excl: self.end_0based_excl,
                motif: self.primary_motif().to_owned(),
                n_samples: 0,
                n_alleles: 0,
                median_bp: 0.0,
                mad_bp: 0.0,
                mean_bp: 0.0,
                std_bp: 0.0,
                p95_bp: 0,
                p99_bp: 0,
                max_bp: 0,
                median_units: 0.0,
                pathogenic_units: self.pathogenic_units,
            };
        }
        let median_bp = sorted_median(&lengths);
        let mut abs_devs: Vec<f64> = lengths
            .iter()
            .map(|&v| (f64::from(v) - median_bp).abs())
            .collect();
        abs_devs.sort_by(f64::total_cmp);
        let mad_bp = sorted_median_f64(&abs_devs);
        let mean_bp = lengths.iter().map(|&v| f64::from(v)).sum::<f64>() / f64::from(n_alleles);
        let var = lengths
            .iter()
            .map(|&v| (f64::from(v) - mean_bp).powi(2))
            .sum::<f64>()
            / f64::from(n_alleles);
        TrLocusStats {
            trid: self.trid.clone(),
            contig: self.contig.clone(),
            start_0based: self.start_0based,
            end_0based_excl: self.end_0based_excl,
            motif: self.primary_motif().to_owned(),
            n_samples,
            n_alleles,
            median_bp,
            mad_bp,
            mean_bp,
            std_bp: var.sqrt(),
            p95_bp: sorted_quantile(&lengths, 0.95),
            p99_bp: sorted_quantile(&lengths, 0.99),
            max_bp: lengths.last().copied().unwrap_or(0),
            median_units: median_bp / f64::from(self.primary_motif_bp()),
            pathogenic_units: self.pathogenic_units,
        }
    }
}

impl TrCatalog {
    /// Queries cohort repeat outliers matching `query`, sorted by clinical class then Z-score.
    #[must_use]
    #[expect(
        clippy::too_many_lines,
        reason = "locus filtering + O(N) LOO Z-score + motif/inheritance classification"
    )]
    pub fn query_outliers(&self, query: &TrOutlierQuery) -> Vec<TrOutlierHit> {
        let mut hits = Vec::new();
        for locus in self.loci.values() {
            if query.trid.as_deref().is_some_and(|t| t != locus.trid)
                || query.contig_id.is_some_and(|cid| cid != locus.contig_id)
                || (query.contig_id.is_none()
                    && query.contig.as_deref().is_some_and(|c| c != locus.contig))
                || query
                    .start_0based
                    .is_some_and(|s| locus.end_0based_excl <= s)
                || query
                    .end_0based_excl
                    .is_some_and(|e| locus.start_0based >= e)
            {
                continue;
            }
            let stats = locus.stats(query.min_span_reads, query.live_subjects.as_ref());
            let motif_idx = locus.target_motif_idx();
            let mut sorted_bps: Vec<u32> = Vec::with_capacity(locus.calls.len().saturating_mul(2));
            let mut total_sums = (0_usize, 0.0_f64, 0.0_f64);
            let mut per_sub_sums: BTreeMap<GlobalSubjectId, (usize, f64, f64)> = BTreeMap::new();
            for c in &locus.calls {
                if query
                    .live_subjects
                    .as_ref()
                    .is_some_and(|live| !live.contains(&c.subject_id))
                {
                    continue;
                }
                for a in c.called_alleles() {
                    if query.min_span_reads == 0
                        || a.span_reads.is_some_and(|sd| sd >= query.min_span_reads)
                    {
                        sorted_bps.push(a.length_bp);
                        let d = f64::from(a.length_bp) - stats.median_bp;
                        total_sums.0 = total_sums.0.saturating_add(1);
                        total_sums.1 += d;
                        total_sums.2 += d * d;
                        let entry = per_sub_sums.entry(c.subject_id).or_insert((0, 0.0, 0.0));
                        entry.0 = entry.0.saturating_add(1);
                        entry.1 += d;
                        entry.2 += d * d;
                    }
                }
            }
            sorted_bps.sort_unstable();
            let motif_floor = f64::from(locus.primary_motif_bp()).max(1.0);
            for call in &locus.calls {
                if query
                    .live_subjects
                    .as_ref()
                    .is_some_and(|live| !live.contains(&call.subject_id))
                    || !call.meets_span_reads(query.min_span_reads)
                    || call.called_alleles().next().is_none()
                    || query
                        .samples
                        .as_ref()
                        .is_some_and(|set| !set.contains(&call.sample_name))
                {
                    continue;
                }
                let sub_sum = per_sub_sums
                    .get(&call.subject_id)
                    .copied()
                    .unwrap_or((0, 0.0, 0.0));
                let scale = robust_scale_loo_sums(stats.mad_bp, total_sums, sub_sum, motif_floor);
                let max_bp = call.max_bp();
                let max_units = call.max_units_for(motif_idx);
                let z_score = (f64::from(max_bp) - stats.median_bp) / scale;
                let rank = sorted_bps.partition_point(|&v| v <= max_bp);
                let empirical_percentile = if sorted_bps.is_empty() {
                    0.0
                } else {
                    usize_to_f64(rank) / usize_to_f64(sorted_bps.len())
                };
                let is_one_x = query
                    .subject_is_one_x
                    .as_ref()
                    .and_then(|m| m.get(&call.subject_id).copied());
                let clinical_class = locus.classify_call(call, is_one_x);
                let pathogenic_flag = clinical_class == TrClinicalClass::Pathogenic;
                if query.min_repeat_units.is_some_and(|m| max_units < m)
                    || query.min_repeat_bp.is_some_and(|m| max_bp < m)
                    || query.min_z_score.is_some_and(|z| z_score < z)
                    || query
                        .min_percentile
                        .is_some_and(|p| empirical_percentile < p)
                    || (query.pathogenic_only && !pathogenic_flag)
                {
                    continue;
                }
                hits.push(TrOutlierHit {
                    trid: locus.trid.clone(),
                    contig: locus.contig.clone(),
                    start_0based: locus.start_0based,
                    end_0based_excl: locus.end_0based_excl,
                    motif: locus.primary_motif().to_owned(),
                    sample_name: call.sample_name.clone(),
                    subject_id: call.subject_id,
                    hap1_bp: call.hap1().map(|a| a.length_bp),
                    hap2_bp: call.hap2().map(|a| a.length_bp),
                    hap1_units: call.hap1().and_then(|a| a.units_for(motif_idx)),
                    hap2_units: call.hap2().and_then(|a| a.units_for(motif_idx)),
                    max_bp,
                    max_units,
                    min_span_reads: call.min_span_reads(),
                    hap1_meth: call
                        .hap1()
                        .and_then(|a| a.meth_bps)
                        .map(|b| f64::from(b) / 10_000.0),
                    hap2_meth: call
                        .hap2()
                        .and_then(|a| a.meth_bps)
                        .map(|b| f64::from(b) / 10_000.0),
                    z_score,
                    empirical_percentile,
                    cohort_median_bp: stats.median_bp,
                    cohort_p99_bp: stats.p99_bp,
                    clinical_class,
                    pathogenic_flag,
                });
            }
        }
        hits.sort_by(|a, b| {
            b.clinical_class
                .cmp(&a.clinical_class)
                .then_with(|| b.z_score.total_cmp(&a.z_score))
                .then_with(|| b.max_units.cmp(&a.max_units))
                .then_with(|| a.trid.cmp(&b.trid))
                .then_with(|| a.sample_name.cmp(&b.sample_name))
        });
        hits
    }

    /// Computes summary statistics for every locus (optionally filtered to `trid` and `live_subjects`).
    #[must_use]
    pub fn locus_stats(
        &self,
        trid: Option<&str>,
        min_span_reads: u16,
        live_subjects: Option<&BTreeSet<GlobalSubjectId>>,
    ) -> Vec<TrLocusStats> {
        self.loci
            .values()
            .filter(|l| trid.is_none_or(|wanted| wanted == l.trid))
            .map(|l| l.stats(min_span_reads, live_subjects))
            .collect()
    }
}
