//! Public types and variant-classification helpers for filtered `warptile stats`.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{AlleleUid, GlobalSubjectId, ModalitySlot, WindowId};

use crate::analytics_qc::classify_ts_tv;

/// Variant allele class matching `bcftools stats` / `bcftools +counts` + SV split.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum VariantAlleleClass {
    /// Single-nucleotide substitution (`|REF| == 1, |ALT| == 1`).
    Snv,
    /// Small insertion or deletion (`|REF| != |ALT|` and `|Δlen| < 50`).
    Indel,
    /// Multi-nucleotide variant (`|REF| == |ALT| > 1`).
    Mnv,
    /// Structural variant (`<...>`, breakend, or `|Δlen| >= 50`).
    Sv,
    /// Other / non-standard allele.
    Other,
}

/// Classifies an allele from its `REF` and `ALT` byte sequences.
#[must_use]
pub fn classify_allele(ref_bases: &[u8], alt_bases: &[u8]) -> VariantAlleleClass {
    if alt_bases.is_empty()
        || alt_bases == b"*"
        || alt_bases.starts_with(b"<")
        || alt_bases.contains(&b'[')
        || alt_bases.contains(&b']')
    {
        return VariantAlleleClass::Sv;
    }
    let rlen = ref_bases.len();
    let alen = alt_bases.len();
    if rlen == 1 && alen == 1 {
        let r = ref_bases.first().copied().unwrap_or(0).to_ascii_uppercase();
        let a = alt_bases.first().copied().unwrap_or(0).to_ascii_uppercase();
        if matches!(r, b'A' | b'C' | b'G' | b'T')
            && matches!(a, b'A' | b'C' | b'G' | b'T')
            && r != a
        {
            return VariantAlleleClass::Snv;
        }
        return VariantAlleleClass::Other;
    }
    if rlen != alen {
        if rlen.abs_diff(alen) >= 50 {
            return VariantAlleleClass::Sv;
        }
        return VariantAlleleClass::Indel;
    }
    if rlen > 1 {
        return VariantAlleleClass::Mnv;
    }
    VariantAlleleClass::Other
}

/// Zygosity filter for `warptile stats --zygosity`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum StatsZygosity {
    /// Heterozygous (`0/1` or `1/0`).
    Het,
    /// Homozygous alternate (`1/1`).
    HomAlt,
    /// Any alternate carrier (`het` or `hom-alt`).
    Carrier,
    /// Homozygous reference (`0/0`).
    HomRef,
}

/// Pre-filtered site metadata supplied per window to [`crate::AnalyticsEngine::stats_counts`].
#[derive(Debug, Clone)]
pub struct StatsSiteInput {
    /// 0-based genomic position.
    pub pos_0based: u32,
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Allele class (`Snv`, `Indel`, `Mnv`, `Sv`, `Other`).
    pub class: VariantAlleleClass,
    /// Whether this indel is an insertion (`alt.len() > ref.len()`).
    pub is_insertion: bool,
    /// Transition (`Some(true)`), transversion (`Some(false)`), or non-SNV (`None`).
    pub ts_tv: Option<bool>,
    /// Consequence label (from annotation layer / `AlleleAnnotationTable`, or `"unannotated"`).
    pub consequence: String,
    /// Optional index of this site in the window's stored `.wsum` summary table.
    pub wsum_index: Option<usize>,
}

/// One window's site list plus contig name and optional `.wsum` digest.
#[derive(Debug, Clone)]
pub struct StatsWindowInput {
    /// Window identifier.
    pub window: WindowId,
    /// Display contig name (e.g. `"chr1"`).
    pub contig_name: String,
    /// Digest of the full window site list (for `.wsum` fast-path lookup).
    pub wsum_digest: Option<[u8; 32]>,
    /// Full ordered allele list for `.wsum` verification (only needed when `.wsum` is eligible).
    pub wsum_alleles: Vec<AlleleUid>,
    /// Sites passing region/BED/gene/consequence/class pre-filters.
    pub sites: Vec<StatsSiteInput>,
}

/// Configuration for [`crate::AnalyticsEngine::stats_counts`].
#[derive(Debug, Clone)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent composable filter and breakdown switches"
)]
pub struct StatsCountConfig {
    /// Evaluated subjects (ascending, live only — GDPR erased subjects excluded).
    pub subjects: Vec<GlobalSubjectId>,
    /// Whether `subjects` equals all live subjects of the store (enables `.wsum` fast path).
    pub is_full_cohort: bool,
    /// Optional single modality filter.
    pub modality: Option<ModalitySlot>,
    /// Minimum allele frequency (`[0.0, 1.0]`).
    pub min_af: Option<f64>,
    /// Maximum allele frequency (`[0.0, 1.0]`).
    pub max_af: Option<f64>,
    /// Minimum allele count.
    pub min_ac: Option<u64>,
    /// Maximum allele count.
    pub max_ac: Option<u64>,
    /// Minimum allele number (`AN`).
    pub min_an: Option<u64>,
    /// Require cohort singleton (`AC == 1`).
    pub singleton: bool,
    /// Require cohort doubleton (`AC == 2`).
    pub doubleton: bool,
    /// Optional zygosity filter.
    pub zygosity: Option<StatsZygosity>,
    /// Optional private-to-group subject indices (site passes iff `AC_in > 0 && AC_out == 0`).
    pub private_group: Option<Vec<usize>>,
    /// Named sample groups (`(group_name, subject_indices)`) for `--group-by`.
    pub groups: Vec<(String, Vec<usize>)>,
    /// Emit per-sample statistics (`--by-sample`).
    pub by_sample: bool,
    /// Emit per-contig statistics (`--by-contig`).
    pub by_contig: bool,
    /// Emit per-consequence statistics (`--by-consequence`).
    pub by_consequence: bool,
    /// Optional per-allele rejected subject indices (from `--pass-only`, `--min-dp`, or non-band
    /// `--min-gq`). Empty/absent means zero capsule reads were needed.
    pub rejected_calls: Option<BTreeMap<AlleleUid, Vec<u32>>>,
    /// Optional alleles completely rejected at site-level (e.g. non-PASS site with `--pass-only`).
    pub rejected_sites: Option<BTreeSet<AlleleUid>>,
}

/// Core summary counts matching `bcftools stats` / `bcftools +counts`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct StatsSummary {
    /// Total variant records passing all filters.
    pub records: u64,
    /// SNV count.
    pub snvs: u64,
    /// Small indel count (`insertions + deletions`).
    pub indels: u64,
    /// Small insertion count.
    pub insertions: u64,
    /// Small deletion count.
    pub deletions: u64,
    /// Multi-nucleotide variant count.
    pub mnvs: u64,
    /// Structural variant count.
    pub svs: u64,
    /// Other variant count.
    pub others: u64,
    /// Distinct genomic positions with >= 2 passing alternate alleles.
    pub multiallelic_sites: u64,
    /// Transition SNV count.
    pub ts: u64,
    /// Transversion SNV count.
    pub tv: u64,
    /// `ts / tv` ratio (`None` when `tv == 0`).
    pub ts_tv: Option<f64>,
    /// Passing alleles with `AC == 1`.
    pub singletons: u64,
    /// Passing alleles with `AC == 2`.
    pub doubletons: u64,
    /// Sum of `AC` across passing alleles.
    pub total_ac: u64,
    /// Sum of `AN` across passing alleles.
    pub total_an: u64,
    /// Mean allele frequency across passing alleles.
    pub mean_af: f64,
}

impl StatsSummary {
    pub(crate) fn add_site(&mut self, site: &StatsSiteInput, ac: u64, an: u64) {
        self.records = self.records.saturating_add(1);
        match site.class {
            VariantAlleleClass::Snv => self.snvs = self.snvs.saturating_add(1),
            VariantAlleleClass::Indel => {
                self.indels = self.indels.saturating_add(1);
                if site.is_insertion {
                    self.insertions = self.insertions.saturating_add(1);
                } else {
                    self.deletions = self.deletions.saturating_add(1);
                }
            }
            VariantAlleleClass::Mnv => self.mnvs = self.mnvs.saturating_add(1),
            VariantAlleleClass::Sv => self.svs = self.svs.saturating_add(1),
            VariantAlleleClass::Other => self.others = self.others.saturating_add(1),
        }
        if let Some(is_ts) = site.ts_tv {
            if is_ts {
                self.ts = self.ts.saturating_add(1);
            } else {
                self.tv = self.tv.saturating_add(1);
            }
        }
        if ac == 1 {
            self.singletons = self.singletons.saturating_add(1);
        } else if ac == 2 {
            self.doubletons = self.doubletons.saturating_add(1);
        }
        self.total_ac = self.total_ac.saturating_add(ac);
        self.total_an = self.total_an.saturating_add(an);
        if an > 0 {
            self.mean_af += f64_u64(ac) / f64_u64(an);
        }
    }

    pub(crate) fn merge(&mut self, other: &Self) {
        self.records = self.records.saturating_add(other.records);
        self.snvs = self.snvs.saturating_add(other.snvs);
        self.indels = self.indels.saturating_add(other.indels);
        self.insertions = self.insertions.saturating_add(other.insertions);
        self.deletions = self.deletions.saturating_add(other.deletions);
        self.mnvs = self.mnvs.saturating_add(other.mnvs);
        self.svs = self.svs.saturating_add(other.svs);
        self.others = self.others.saturating_add(other.others);
        self.multiallelic_sites = self
            .multiallelic_sites
            .saturating_add(other.multiallelic_sites);
        self.ts = self.ts.saturating_add(other.ts);
        self.tv = self.tv.saturating_add(other.tv);
        self.singletons = self.singletons.saturating_add(other.singletons);
        self.doubletons = self.doubletons.saturating_add(other.doubletons);
        self.total_ac = self.total_ac.saturating_add(other.total_ac);
        self.total_an = self.total_an.saturating_add(other.total_an);
        self.mean_af += other.mean_af;
    }

    pub(crate) fn finalize(&mut self) {
        self.ts_tv = (self.tv > 0).then(|| f64_u64(self.ts) / f64_u64(self.tv));
        self.mean_af = if self.records > 0 {
            self.mean_af / f64_u64(self.records)
        } else {
            0.0
        };
    }
}

/// Per-sample statistics row (`warptile stats --by-sample`, `bcftools stats` PSC parity).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StatsSampleRow {
    /// Subject identifier.
    pub subject: GlobalSubjectId,
    /// Total passing sites evaluated.
    pub n_sites: u64,
    /// Called genotypes at passing sites.
    pub n_called: u64,
    /// Missing genotypes at passing sites.
    pub n_missing: u64,
    /// Call rate (`n_called / n_sites`).
    pub call_rate: f64,
    /// Homozygous reference calls (`0/0`).
    pub n_hom_ref: u64,
    /// Heterozygous calls (`0/1`).
    pub n_het: u64,
    /// Homozygous alternate calls (`1/1`).
    pub n_hom_alt: u64,
    /// Transitions carried by this sample.
    pub n_ts: u64,
    /// Transversions carried by this sample.
    pub n_tv: u64,
    /// `n_ts / n_tv` ratio.
    pub ts_tv: Option<f64>,
    /// `n_het / n_hom_alt` ratio.
    pub het_hom_ratio: Option<f64>,
    /// SNVs carried by this sample.
    pub n_snv: u64,
    /// Indels carried by this sample.
    pub n_indel: u64,
    /// MNVs carried by this sample.
    pub n_mnv: u64,
    /// SVs carried by this sample.
    pub n_sv: u64,
    /// Cohort singletons carried by this sample.
    pub n_singletons: u64,
    /// Cohort doubletons carried by this sample.
    pub n_doubletons: u64,
}

/// Per-group summary row (`warptile stats --group-by`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StatsGroupRow {
    /// Group label (e.g. `"XX"`, `"EUR"`, `"cases"`).
    pub group: String,
    /// Number of live subjects in this group.
    pub n_samples: u64,
    /// Summary counts over alleles observed in this group.
    pub summary: StatsSummary,
}

/// Per-contig summary row (`warptile stats --by-contig`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StatsContigRow {
    /// Contig display name.
    pub contig: String,
    /// Summary counts on this contig.
    pub summary: StatsSummary,
}

/// Per-consequence summary row (`warptile stats --by-consequence`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StatsConsequenceRow {
    /// Consequence label.
    pub consequence: String,
    /// Summary counts for this consequence class.
    pub summary: StatsSummary,
}

/// Complete report returned by [`crate::AnalyticsEngine::stats_counts`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct StatsCountReport {
    /// Number of live subjects evaluated.
    pub n_samples: u64,
    /// Whether `.wsum` precomputed summaries were used for at least one window.
    pub wsum_windows_used: u64,
    /// Number of windows scanned directly from `.wtl` Super-Tiles.
    pub wtl_windows_scanned: u64,
    /// Cohort-wide summary.
    pub cohort: StatsSummary,
    /// Per-contig breakdown (`--by-contig`).
    pub by_contig: Vec<StatsContigRow>,
    /// Per-group breakdown (`--group-by`).
    pub by_group: Vec<StatsGroupRow>,
    /// Per-consequence breakdown (`--by-consequence`).
    pub by_consequence: Vec<StatsConsequenceRow>,
    /// Per-sample breakdown (`--by-sample`).
    pub by_sample: Vec<StatsSampleRow>,
}

/// Convenience helper for building a [`StatsSiteInput`] from raw site fields.
#[must_use]
pub fn make_stats_site(
    pos_0based: u32,
    allele_uid: AlleleUid,
    ref_bases: &[u8],
    alt_bases: &[u8],
    consequence: String,
    wsum_index: Option<usize>,
) -> StatsSiteInput {
    StatsSiteInput {
        pos_0based,
        allele_uid,
        class: classify_allele(ref_bases, alt_bases),
        is_insertion: alt_bases.len() > ref_bases.len(),
        ts_tv: classify_ts_tv(ref_bases, alt_bases),
        consequence,
        wsum_index,
    }
}

pub(crate) fn f64_u64(v: u64) -> f64 {
    let hi = u32::try_from(v >> 32).unwrap_or(u32::MAX);
    let lo = u32::try_from(v & u64::from(u32::MAX)).unwrap_or(u32::MAX);
    f64::from(hi) * 4_294_967_296.0 + f64::from(lo)
}
