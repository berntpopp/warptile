//! Native `TRGT` / `ExpansionHunter` / `GangSTR` tandem-repeat allele length & per-motif catalog
//! with robust leave-one-out cohort outlier queries and motif/inheritance-aware clinical thresholds.

#[path = "analytics_tr_clinical.rs"]
mod clinical;
#[path = "analytics_tr_vcf.rs"]
mod vcf;

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use warptile_core::{AllelePayload, ContigId, GlobalSubjectId, LocusAnchor};

use crate::analytics::usize_to_f64;
pub use clinical::{
    ClinicalRepeatThreshold, RepeatInheritance, TrClinicalClass, UNMEASURED_MOTIF_COUNT,
    canonical_motif, known_pathogenic_units, match_clinical_threshold,
};
use clinical::{
    classify_with_threshold, remap_incoming_motifs, robust_scale_loo_sums, sorted_median,
    sorted_median_f64, sorted_quantile,
};
pub use vcf::{parse_trgt_vcf, parse_trgt_vcf_reader};

/// Magic header for multi-chunk binary `.wtr` tandem-repeat catalog files.
pub const MAGIC_TR_V1: [u8; 8] = *b"WTRG\x01\x00\x00\x00";

/// Computes an 8-byte truncated SHA-256 digest of `trid` + primary motif for [`LocusAnchor::RegionRepeat`].
#[must_use]
pub fn repeat_motif_digest(trid: &str, primary_motif: &str) -> [u8; 8] {
    let mut hasher = Sha256::new();
    hasher.update(trid.as_bytes());
    hasher.update(b":");
    hasher.update(primary_motif.as_bytes());
    let digest = hasher.finalize();
    let mut out = [0_u8; 8];
    if let Some(prefix) = digest.get(..8) {
        out.copy_from_slice(prefix);
    }
    out
}

/// One haplotype's called tandem-repeat allele at a [`TrLocusRecord`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrAlleleCall {
    /// Allele length in base pairs.
    pub length_bp: u32,
    /// Per-motif repeat unit counts aligned to [`TrLocusRecord::motifs`].
    pub motif_counts: Vec<u32>,
    /// Spanning read depth (`FORMAT/SD` or `FORMAT/ADSP`), if reported.
    pub span_reads: Option<u16>,
    /// Mean `CpG` methylation in basis points (`0..=10_000`, from `FORMAT/AM`).
    pub meth_bps: Option<u16>,
}

impl TrAlleleCall {
    /// Repeat unit count for `motif_idx` (`None` if that motif was not measured on this allele).
    #[must_use]
    pub fn units_for(&self, motif_idx: usize) -> Option<u32> {
        self.motif_counts
            .get(motif_idx)
            .copied()
            .filter(|&v| v != UNMEASURED_MOTIF_COUNT)
    }
}

/// One sample's tandem-repeat genotype call at a [`TrLocusRecord`], preserving missing alleles
/// (`None`) so per-haplotype methylation (`AM`) and spanning depth (`SD`/`ADSP`) stay aligned.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrSampleCall {
    pub subject_id: GlobalSubjectId,
    /// Sample name (cleared to empty string in persisted `.wtr` shards; hydrated on query).
    pub sample_name: String,
    /// Per-haplotype allele calls (`None` for missing `.` allele slot).
    pub alleles: Vec<Option<TrAlleleCall>>,
    /// Whether the genotype was phased (`|`).
    pub phased: bool,
}

impl TrSampleCall {
    /// Haplotype 1 call, if called.
    #[must_use]
    pub fn hap1(&self) -> Option<&TrAlleleCall> {
        self.alleles.first().and_then(Option::as_ref)
    }

    /// Haplotype 2 call, if present and called.
    #[must_use]
    pub fn hap2(&self) -> Option<&TrAlleleCall> {
        self.alleles.get(1).and_then(Option::as_ref)
    }

    /// Iterator over called (non-missing) alleles.
    pub fn called_alleles(&self) -> impl Iterator<Item = &TrAlleleCall> {
        self.alleles.iter().filter_map(Option::as_ref)
    }

    /// Longest called allele length in base pairs.
    #[must_use]
    pub fn max_bp(&self) -> u32 {
        self.called_alleles()
            .map(|a| a.length_bp)
            .max()
            .unwrap_or(0)
    }

    /// Longest called repeat-unit count for `motif_idx` (`0` if unmeasured).
    #[must_use]
    pub fn max_units_for(&self, motif_idx: usize) -> u32 {
        self.called_alleles()
            .filter_map(|a| a.units_for(motif_idx))
            .max()
            .unwrap_or(0)
    }

    /// Minimum reported spanning read depth across called alleles (`None` if unreported).
    #[must_use]
    pub fn min_span_reads(&self) -> Option<u16> {
        let mut min_sd: Option<u16> = None;
        for a in self.called_alleles() {
            let sd = a.span_reads?;
            min_sd = Some(min_sd.map_or(sd, |prev| prev.min(sd)));
        }
        min_sd
    }

    /// Whether all called alleles satisfy `min_sd` (always true when `min_sd == 0`).
    #[must_use]
    pub fn meets_span_reads(&self, min_sd: u16) -> bool {
        min_sd == 0 || self.min_span_reads().is_some_and(|sd| sd >= min_sd)
    }

    /// Canonical [`AllelePayload::RepeatDiplotype`] representation for `motif_idx`.
    #[must_use]
    pub fn as_repeat_diplotype(&self, trid: &str, motif_idx: usize) -> AllelePayload {
        let counts = self
            .called_alleles()
            .map(|a| u16::try_from(a.units_for(motif_idx).unwrap_or(0)).unwrap_or(u16::MAX))
            .collect();
        AllelePayload::RepeatDiplotype {
            repeat_unit_counts: counts,
            star_allele_tag: Some(trid.to_owned()),
        }
    }
}

/// One tandem-repeat locus with all ingested cohort sample calls.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrLocusRecord {
    pub trid: String,
    pub contig: String,
    pub contig_id: ContigId,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub motifs: Vec<String>,
    pub pathogenic_units: Option<u32>,
    /// Per-sample calls sorted by `subject_id`.
    pub calls: Vec<TrSampleCall>,
}

impl TrLocusRecord {
    /// Clinical threshold and target motif index for this locus, if recognized.
    #[must_use]
    pub fn clinical_threshold(&self) -> Option<(ClinicalRepeatThreshold, usize)> {
        match_clinical_threshold(&self.trid, &self.motifs)
    }

    /// Target motif index (pathogenic motif when recognized, else primary motif `0`).
    #[must_use]
    pub fn target_motif_idx(&self) -> usize {
        self.clinical_threshold().map_or(0, |(_, idx)| idx)
    }

    /// Primary or target pathogenic repeat motif.
    #[must_use]
    pub fn primary_motif(&self) -> &str {
        self.motifs
            .get(self.target_motif_idx())
            .or_else(|| self.motifs.first())
            .map_or("N", String::as_str)
    }

    /// Target motif length in base pairs (at least `1`).
    #[must_use]
    pub fn primary_motif_bp(&self) -> u32 {
        u32::try_from(self.primary_motif().len().max(1)).unwrap_or(1)
    }

    /// Canonical [`LocusAnchor::RegionRepeat`] anchor for this locus.
    #[must_use]
    pub fn locus_anchor(&self) -> LocusAnchor {
        LocusAnchor::RegionRepeat {
            contig: self.contig_id,
            start_0based: self.start_0based,
            end_0based: self.end_0based_excl,
            motif_digest: repeat_motif_digest(&self.trid, self.primary_motif()),
        }
    }

    /// Classifies `call` against this locus's motif-specific threshold, inheritance mode, and
    /// optional subject X-chromosome ploidy (`is_one_x == Some(true)` for XY/XYY/XO).
    #[must_use]
    pub fn classify_call(&self, call: &TrSampleCall, is_one_x: Option<bool>) -> TrClinicalClass {
        let Some((thresh, motif_idx)) = self.clinical_threshold() else {
            return match self.pathogenic_units {
                Some(t) if call.max_units_for(0) >= t => TrClinicalClass::Pathogenic,
                Some(_) => TrClinicalClass::Benign,
                None => TrClinicalClass::Unknown,
            };
        };
        let counts: Vec<u32> = call
            .called_alleles()
            .filter_map(|a| a.units_for(motif_idx))
            .collect();
        classify_with_threshold(thresh, &counts, is_one_x)
    }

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

/// Cohort-wide tandem-repeat distribution statistics for one locus.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TrLocusStats {
    pub trid: String,
    pub contig: String,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub motif: String,
    pub n_samples: u32,
    pub n_alleles: u32,
    pub median_bp: f64,
    pub mad_bp: f64,
    pub mean_bp: f64,
    pub std_bp: f64,
    pub p95_bp: u32,
    pub p99_bp: u32,
    pub max_bp: u32,
    pub median_units: f64,
    pub pathogenic_units: Option<u32>,
}

/// Filter criteria for [`TrCatalog::query_outliers`].
#[derive(Debug, Clone, Default)]
pub struct TrOutlierQuery {
    pub trid: Option<String>,
    /// Preferred canonical contig ID filter (immune to `X` vs `chrX` aliases).
    pub contig_id: Option<ContigId>,
    pub contig: Option<String>,
    pub start_0based: Option<u32>,
    pub end_0based_excl: Option<u32>,
    pub min_repeat_units: Option<u32>,
    pub min_repeat_bp: Option<u32>,
    pub min_z_score: Option<f64>,
    pub min_percentile: Option<f64>,
    pub pathogenic_only: bool,
    pub min_span_reads: u16,
    pub samples: Option<BTreeSet<String>>,
    /// If set, excludes erased/inactive subjects from both background stats and hits.
    pub live_subjects: Option<BTreeSet<GlobalSubjectId>>,
    /// Optional subject X-chromosome hemizygosity map (`true` for XY/XYY/XO, `false` for XX/XXY)
    /// used to distinguish X-linked recessive (`AR`) female carriers from hemizygous males.
    pub subject_is_one_x: Option<BTreeMap<GlobalSubjectId, bool>>,
}

/// One tandem-repeat outlier or query hit.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TrOutlierHit {
    pub trid: String,
    pub contig: String,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub motif: String,
    pub sample_name: String,
    pub subject_id: GlobalSubjectId,
    pub hap1_bp: Option<u32>,
    pub hap2_bp: Option<u32>,
    pub hap1_units: Option<u32>,
    pub hap2_units: Option<u32>,
    pub max_bp: u32,
    pub max_units: u32,
    pub min_span_reads: Option<u16>,
    pub hap1_meth: Option<f64>,
    pub hap2_meth: Option<f64>,
    pub z_score: f64,
    pub empirical_percentile: f64,
    pub cohort_median_bp: f64,
    pub cohort_p99_bp: u32,
    pub clinical_class: TrClinicalClass,
    pub pathogenic_flag: bool,
}

/// Persistent tandem-repeat catalog storing loci keyed by `TRID`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrCatalog {
    pub loci: BTreeMap<String, TrLocusRecord>,
}

impl TrCatalog {
    /// Creates an empty tandem-repeat catalog.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of tandem-repeat loci stored.
    #[must_use]
    pub fn len(&self) -> usize {
        self.loci.len()
    }

    /// Returns `true` if the catalog has no loci.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.loci.is_empty()
    }

    /// Total number of per-sample calls across all loci.
    #[must_use]
    pub fn total_calls(&self) -> usize {
        self.loci.values().map(|locus| locus.calls.len()).sum()
    }

    /// Clears `sample_name` from all calls prior to persisting on disk.
    pub fn strip_sample_names(&mut self) {
        for locus in self.loci.values_mut() {
            for call in &mut locus.calls {
                call.sample_name.clear();
            }
        }
    }

    /// Populates `sample_name` on all calls using `resolve(subject_id)`.
    pub fn hydrate_sample_names(&mut self, resolve: impl Fn(GlobalSubjectId) -> Option<String>) {
        for locus in self.loci.values_mut() {
            for call in &mut locus.calls {
                if let Some(name) = resolve(call.subject_id) {
                    call.sample_name = name;
                }
            }
        }
    }

    /// Retains only calls belonging to subjects where `keep(subject_id)` returns `true`, dropping empty loci.
    pub fn retain_subjects_where(&mut self, keep: impl Fn(GlobalSubjectId) -> bool) -> bool {
        let mut changed = false;
        self.loci.retain(|_, locus| {
            let before = locus.calls.len();
            locus.calls.retain(|c| keep(c.subject_id));
            if locus.calls.len() != before {
                changed = true;
            }
            !locus.calls.is_empty()
        });
        changed
    }

    /// Retains only calls belonging to subjects in `keep`, dropping empty loci.
    pub fn retain_subjects(&mut self, keep: &BTreeSet<GlobalSubjectId>) -> bool {
        self.retain_subjects_where(|sid| keep.contains(&sid))
    }

    /// Merges `other` into `self`, remapping incoming per-motif counts by canonical motif onto
    /// the union motif list so cross-caller merges (e.g. `ExpansionHunter` `GAA` + TRGT `A,GAA`)
    /// never misalign motif indices.
    pub fn merge(&mut self, other: Self) {
        for (trid, mut incoming) in other.loci {
            if let Some(existing) = self.loci.get_mut(&trid) {
                remap_incoming_motifs(&mut existing.motifs, &incoming.motifs, &mut incoming.calls);
                let mut by_sub: BTreeMap<GlobalSubjectId, TrSampleCall> = existing
                    .calls
                    .drain(..)
                    .map(|c| (c.subject_id, c))
                    .collect();
                for call in incoming.calls {
                    by_sub.insert(call.subject_id, call);
                }
                existing.calls = by_sub.into_values().collect();
                existing.pathogenic_units =
                    known_pathogenic_units(&existing.trid, &existing.motifs)
                        .or(existing.pathogenic_units)
                        .or(incoming.pathogenic_units);
            } else {
                self.loci.insert(trid, incoming);
            }
        }
    }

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
