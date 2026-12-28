//! Native `TRGT` / `ExpansionHunter` / `GangSTR` tandem-repeat allele length & motif catalog
//! with robust cohort outlier queries and clinical pathogenic expansion thresholds.

#[path = "analytics_tr_vcf.rs"]
mod vcf;

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use warptile_core::{AllelePayload, ContigId, GlobalSubjectId, LocusAnchor};

pub use vcf::parse_trgt_vcf;

/// Magic header for binary `.wtr` tandem-repeat catalog files.
pub const MAGIC_TR_V1: [u8; 8] = *b"WTRG\x01\x00\x00\x00";
const MAD_TO_SIGMA: f64 = 1.482_602_218_505_602;

/// Well-known clinical pathogenic tandem-repeat expansion thresholds (repeat units).
const CLINICAL_TR_THRESHOLDS: &[(&str, u32)] = &[
    ("FMR1", 200),
    ("HTT", 40),
    ("C9ORF72", 60),
    ("RFC1", 400),
    ("ATXN1", 39),
    ("ATXN2", 33),
    ("ATXN3", 60),
    ("CACNA1A", 20),
    ("ATXN7", 37),
    ("ATXN8OS", 80),
    ("ATXN10", 800),
    ("DMPK", 50),
    ("CNBP", 75),
    ("FXN", 66),
    ("PABPN1", 11),
    ("AR", 38),
    ("ATN1", 48),
    ("NOTCH2NLC", 60),
    ("FGF14", 250),
    ("PRDM12", 18),
    ("CSTB", 30),
    ("EPM1", 30),
    ("JPH3", 41),
    ("TBP", 47),
];

/// Returns the built-in clinical pathogenic threshold (repeat units) for a `TRID` if recognized.
#[must_use]
pub fn known_pathogenic_units(trid: &str) -> Option<u32> {
    let upper = trid.trim().to_ascii_uppercase();
    CLINICAL_TR_THRESHOLDS.iter().find_map(|(gene, units)| {
        let exact = upper == *gene;
        let prefixed = upper.strip_prefix(gene).is_some_and(|rest| {
            rest.starts_with('_') || rest.starts_with('-') || rest.starts_with(':')
        });
        (exact || prefixed).then_some(*units)
    })
}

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

/// One sample's tandem-repeat genotype call at a [`TrLocusRecord`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrSampleCall {
    /// Subject identifier.
    pub subject_id: GlobalSubjectId,
    /// Sample name (from VCF header).
    pub sample_name: String,
    /// Haplotype 1 allele length in base pairs.
    pub hap1_bp: u32,
    /// Haplotype 2 allele length in base pairs (`None` for hemizygous/haploid loci).
    pub hap2_bp: Option<u32>,
    /// Haplotype 1 repeat unit copy count.
    pub hap1_units: u32,
    /// Haplotype 2 repeat unit copy count (`None` for hemizygous/haploid loci).
    pub hap2_units: Option<u32>,
    /// Spanning read depth for haplotype 1 (`FORMAT/SD`).
    pub hap1_span_reads: u16,
    /// Spanning read depth for haplotype 2 (`FORMAT/SD`).
    pub hap2_span_reads: Option<u16>,
    /// Mean `CpG` methylation on haplotype 1 in basis points (`0..=10_000`, from `FORMAT/AM`).
    pub hap1_meth_bps: Option<u16>,
    /// Mean `CpG` methylation on haplotype 2 in basis points (`0..=10_000`, from `FORMAT/AM`).
    pub hap2_meth_bps: Option<u16>,
    /// Whether the genotype was phased (`|`).
    pub phased: bool,
}

impl TrSampleCall {
    /// Longest allele length in base pairs across haplotypes.
    #[must_use]
    pub fn max_bp(&self) -> u32 {
        self.hap2_bp.map_or(self.hap1_bp, |h2| self.hap1_bp.max(h2))
    }

    /// Longest allele repeat-unit count across haplotypes.
    #[must_use]
    pub fn max_units(&self) -> u32 {
        self.hap2_units
            .map_or(self.hap1_units, |h2| self.hap1_units.max(h2))
    }

    /// Minimum spanning read support across called haplotypes.
    #[must_use]
    pub fn min_span_reads(&self) -> u16 {
        self.hap2_span_reads
            .map_or(self.hap1_span_reads, |h2| self.hap1_span_reads.min(h2))
    }

    /// Canonical [`AllelePayload::RepeatDiplotype`] representation.
    #[must_use]
    pub fn as_repeat_diplotype(&self, trid: &str) -> AllelePayload {
        let mut counts = vec![u16::try_from(self.hap1_units).unwrap_or(u16::MAX)];
        if let Some(h2) = self.hap2_units {
            counts.push(u16::try_from(h2).unwrap_or(u16::MAX));
        }
        AllelePayload::RepeatDiplotype {
            repeat_unit_counts: counts,
            star_allele_tag: Some(trid.to_owned()),
        }
    }
}

/// One tandem-repeat locus with all ingested cohort sample calls.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrLocusRecord {
    /// Tandem repeat locus identifier (`INFO/TRID` or `contig:start-end`).
    pub trid: String,
    /// Contig name (e.g., `chrX`, `chr4`).
    pub contig: String,
    /// Contig identifier.
    pub contig_id: ContigId,
    /// Inclusive 0-based start coordinate.
    pub start_0based: u32,
    /// Exclusive 0-based end coordinate.
    pub end_0based_excl: u32,
    /// Repeat motif sequences (`INFO/MOTIFS` or `INFO/RU`).
    pub motifs: Vec<String>,
    /// Optional pathogenic threshold in repeat units.
    pub pathogenic_units: Option<u32>,
    /// Per-sample calls sorted by `sample_name`.
    pub calls: Vec<TrSampleCall>,
}

impl TrLocusRecord {
    /// Primary repeat motif (or `"N"` if unspecified).
    #[must_use]
    pub fn primary_motif(&self) -> &str {
        self.motifs.first().map_or("N", String::as_str)
    }

    /// Primary motif length in base pairs (at least `1`).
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

    /// Computes cohort-wide allele length & repeat-unit summary statistics at this locus.
    #[must_use]
    pub fn stats(&self, min_span_reads: u16) -> TrLocusStats {
        let mut lengths: Vec<u32> = Vec::with_capacity(self.calls.len().saturating_mul(2));
        for call in &self.calls {
            if call.hap1_span_reads >= min_span_reads {
                lengths.push(call.hap1_bp);
            }
            if let Some(h2) = call.hap2_bp
                && call.hap2_span_reads.unwrap_or(call.hap1_span_reads) >= min_span_reads
            {
                lengths.push(h2);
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
        let n_samples = u32::try_from(
            self.calls
                .iter()
                .filter(|c| c.min_span_reads() >= min_span_reads)
                .count(),
        )
        .unwrap_or(u32::MAX);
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
    pub hap1_bp: u32,
    pub hap2_bp: Option<u32>,
    pub hap1_units: u32,
    pub hap2_units: Option<u32>,
    pub max_bp: u32,
    pub max_units: u32,
    pub min_span_reads: u16,
    pub hap1_meth: Option<f64>,
    pub hap2_meth: Option<f64>,
    pub z_score: f64,
    pub empirical_percentile: f64,
    pub cohort_median_bp: f64,
    pub cohort_p99_bp: u32,
    pub pathogenic_flag: bool,
}

/// Persistent tandem-repeat catalog storing loci keyed by `TRID`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrCatalog {
    /// Loci keyed deterministically by `TRID`.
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

    /// Merges `other` into `self`, replacing calls with matching `sample_name` at existing loci.
    pub fn merge(&mut self, other: Self) {
        for (trid, incoming) in other.loci {
            if let Some(existing) = self.loci.get_mut(&trid) {
                let mut by_sample: BTreeMap<String, TrSampleCall> = existing
                    .calls
                    .drain(..)
                    .map(|c| (c.sample_name.clone(), c))
                    .collect();
                for call in incoming.calls {
                    by_sample.insert(call.sample_name.clone(), call);
                }
                existing.calls = by_sample.into_values().collect();
                if existing.pathogenic_units.is_none() {
                    existing.pathogenic_units = incoming.pathogenic_units;
                }
            } else {
                self.loci.insert(trid, incoming);
            }
        }
    }

    /// Queries cohort repeat outliers matching `query`, sorted by pathogenic flag then Z-score.
    #[must_use]
    pub fn query_outliers(&self, query: &TrOutlierQuery) -> Vec<TrOutlierHit> {
        let mut hits = Vec::new();
        for locus in self.loci.values() {
            if query.trid.as_deref().is_some_and(|t| t != locus.trid)
                || query.contig.as_deref().is_some_and(|c| c != locus.contig)
                || query
                    .start_0based
                    .is_some_and(|s| locus.end_0based_excl <= s)
                || query
                    .end_0based_excl
                    .is_some_and(|e| locus.start_0based >= e)
            {
                continue;
            }
            let stats = locus.stats(query.min_span_reads);
            let mut all_alleles: Vec<u32> = Vec::with_capacity(locus.calls.len().saturating_mul(2));
            for c in &locus.calls {
                if c.hap1_span_reads >= query.min_span_reads {
                    all_alleles.push(c.hap1_bp);
                }
                if let Some(h2) = c.hap2_bp
                    && c.hap2_span_reads.unwrap_or(c.hap1_span_reads) >= query.min_span_reads
                {
                    all_alleles.push(h2);
                }
            }
            all_alleles.sort_unstable();
            let scale = robust_scale(
                stats.mad_bp,
                stats.std_bp,
                f64::from(locus.primary_motif_bp()),
            );
            for call in &locus.calls {
                if call.min_span_reads() < query.min_span_reads
                    || query
                        .samples
                        .as_ref()
                        .is_some_and(|set| !set.contains(&call.sample_name))
                {
                    continue;
                }
                let max_bp = call.max_bp();
                let max_units = call.max_units();
                let z_score = (f64::from(max_bp) - stats.median_bp) / scale;
                let rank = all_alleles.partition_point(|&v| v <= max_bp);
                let empirical_percentile = if all_alleles.is_empty() {
                    0.0
                } else {
                    u32_to_f64_len(rank) / u32_to_f64_len(all_alleles.len())
                };
                let pathogenic_flag = locus
                    .pathogenic_units
                    .is_some_and(|thresh| max_units >= thresh);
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
                    hap1_bp: call.hap1_bp,
                    hap2_bp: call.hap2_bp,
                    hap1_units: call.hap1_units,
                    hap2_units: call.hap2_units,
                    max_bp,
                    max_units,
                    min_span_reads: call.min_span_reads(),
                    hap1_meth: call.hap1_meth_bps.map(|b| f64::from(b) / 10_000.0),
                    hap2_meth: call.hap2_meth_bps.map(|b| f64::from(b) / 10_000.0),
                    z_score,
                    empirical_percentile,
                    cohort_median_bp: stats.median_bp,
                    cohort_p99_bp: stats.p99_bp,
                    pathogenic_flag,
                });
            }
        }
        hits.sort_by(|a, b| {
            b.pathogenic_flag
                .cmp(&a.pathogenic_flag)
                .then_with(|| b.z_score.total_cmp(&a.z_score))
                .then_with(|| b.max_units.cmp(&a.max_units))
                .then_with(|| a.trid.cmp(&b.trid))
                .then_with(|| a.sample_name.cmp(&b.sample_name))
        });
        hits
    }

    /// Computes summary statistics for every locus (optionally filtered to `trid`).
    #[must_use]
    pub fn locus_stats(&self, trid: Option<&str>, min_span_reads: u16) -> Vec<TrLocusStats> {
        self.loci
            .values()
            .filter(|l| trid.is_none_or(|wanted| wanted == l.trid))
            .map(|l| l.stats(min_span_reads))
            .collect()
    }
}

fn robust_scale(mad_bp: f64, std_bp: f64, motif_bp: f64) -> f64 {
    let mad_sigma = MAD_TO_SIGMA * mad_bp;
    if mad_sigma > 1e-6 {
        mad_sigma
    } else if std_bp > 1e-6 {
        std_bp
    } else {
        motif_bp.max(1.0)
    }
}

fn sorted_median(sorted: &[u32]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    let mid = n / 2;
    if n.is_multiple_of(2) {
        let a = sorted.get(mid.saturating_sub(1)).copied().unwrap_or(0);
        let b = sorted.get(mid).copied().unwrap_or(0);
        f64::midpoint(f64::from(a), f64::from(b))
    } else {
        f64::from(sorted.get(mid).copied().unwrap_or(0))
    }
}

fn sorted_median_f64(sorted: &[f64]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    let mid = n / 2;
    if n.is_multiple_of(2) {
        let a = sorted.get(mid.saturating_sub(1)).copied().unwrap_or(0.0);
        let b = sorted.get(mid).copied().unwrap_or(0.0);
        f64::midpoint(a, b)
    } else {
        sorted.get(mid).copied().unwrap_or(0.0)
    }
}

fn sorted_quantile(sorted: &[u32], q: f64) -> u32 {
    if sorted.is_empty() {
        return 0;
    }
    let max_idx = sorted.len().saturating_sub(1);
    let pos = (u32_to_f64_len(max_idx) * q.clamp(0.0, 1.0)).round();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped within 0..=sorted.len()-1"
    )]
    let idx = (pos as usize).min(max_idx);
    sorted.get(idx).copied().unwrap_or(0)
}

fn u32_to_f64_len(n: usize) -> f64 {
    f64::from(u32::try_from(n).unwrap_or(u32::MAX))
}
