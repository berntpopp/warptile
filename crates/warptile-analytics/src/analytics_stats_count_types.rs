//! Public types and variant-classification helpers for filtered `warptile stats`.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use serde::{Deserialize, Serialize};
use warptile_catalog::query::QueryContext;
use warptile_catalog::query_window::{RegionRequest, Visit, WindowScan};
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, ModalitySlot, SubjectStripeId, WindowId,
};

use crate::analytics_depth::DepthFilter;
use crate::analytics_qc::classify_ts_tv;
use crate::analytics_sites::SiteGenotypes;

/// Bitmask for raw ALT allele dosage (`0`, `1`, or `2`) inside shared per-subject genotype bytes.
pub(crate) const GT_DOSAGE_MASK: u8 = 0x03;
/// Flag bit: subject has a missing genotype (`./.`) or failed call-level filter.
pub(crate) const GT_MISSING: u8 = 0x04;
/// Flag bit: subject has zero copies of the locus (e.g. XX female on chrY).
pub(crate) const GT_ABSENT: u8 = 0x08;
/// Flag bit: subject has one copy of the locus (haploid/hemizygous: male chrX/chrY, chrM, assembly).
pub(crate) const GT_HAPLOID: u8 = 0x10;
/// Flag bit: subject carries at least one spanning deletion (`*`) copy.
pub(crate) const GT_STAR: u8 = 0x20;
/// Flag bit: subject carries two spanning deletion (`*/*`) copies (exact from `LocusState::star_two`).
pub(crate) const GT_STAR_TWO: u8 = 0x40;

/// Populates `buf` with ploidy- and star-aware genotype state bytes for all indexed subjects.
///
/// Shared between filtered `warptile stats` and single-pass `warptile qc`.
pub(crate) fn fill_site_gt_states(site: &SiteGenotypes, buf: &mut [u8]) {
    buf.fill(0);
    for &(idx, dosage) in &site.carriers {
        if let Some(slot) = buf.get_mut(usize::try_from(idx).unwrap_or(usize::MAX)) {
            *slot = dosage.min(2);
        }
    }
    for (plane_idx, plane) in site.planes.iter().enumerate() {
        let code = if plane_idx == 0 { 1_u8 } else { 2_u8 };
        for (word_idx, &word) in plane.iter().enumerate() {
            let mut w = word;
            let base = word_idx.saturating_mul(64);
            while w != 0 {
                let bit = usize::try_from(w.trailing_zeros()).unwrap_or(0);
                if let Some(slot) = buf.get_mut(base.saturating_add(bit)) {
                    *slot = code;
                }
                w &= w - 1;
            }
        }
    }
    for &idx in &site.missing {
        if let Some(slot) = buf.get_mut(usize::try_from(idx).unwrap_or(usize::MAX)) {
            *slot |= GT_MISSING;
        }
    }
    for &idx in &site.absent {
        if let Some(slot) = buf.get_mut(usize::try_from(idx).unwrap_or(usize::MAX)) {
            *slot |= GT_ABSENT;
        }
    }
    for &idx in &site.haploid {
        if let Some(slot) = buf.get_mut(usize::try_from(idx).unwrap_or(usize::MAX)) {
            *slot |= GT_HAPLOID;
        }
    }
    for &idx in &site.star {
        if let Some(slot) = buf.get_mut(usize::try_from(idx).unwrap_or(usize::MAX)) {
            *slot |= GT_STAR;
        }
    }
}

/// Computes exact `(alt_copies, non_star_copies)` for one subject's state byte (with exact
/// [`GT_STAR_TWO`] resolved from [`warptile_catalog::query_eval::LocusState::star_two`]).
#[must_use]
pub(crate) const fn subject_ac_an(state: u8) -> (u64, u64) {
    if (state & (GT_ABSENT | GT_MISSING)) != 0 {
        return (0, 0);
    }
    let dosage = (state & GT_DOSAGE_MASK) as u64;
    let is_hap = (state & GT_HAPLOID) != 0;
    let has_star = (state & GT_STAR) != 0;
    if is_hap {
        if has_star && dosage == 0 {
            (0, 0)
        } else {
            let ac = if dosage >= 1 { 1 } else { 0 };
            (ac, 1)
        }
    } else if has_star {
        if dosage >= 1 {
            (1, 1)
        } else if (state & GT_STAR_TWO) != 0 {
            (0, 0)
        } else {
            (0, 1)
        }
    } else {
        (dosage, 2)
    }
}

/// Per-window lazy cache of exact `*/*` (`star_two`) subject indices keyed per `AlleleUid`.
///
/// Loads `WindowScan::load_stripes` **at most once per window**, and only when a site in that
/// window contains an ambiguous zero-dosage diploid `GT_STAR` subject (zero overhead on windows
/// without `*` calls, and exact per-allele `star_two` lookup across split-line multiallelic sites).
#[derive(Default)]
pub(crate) struct WindowStarTwoCache {
    loaded: bool,
    by_uid: HashMap<AlleleUid, Vec<usize>>,
}

impl WindowStarTwoCache {
    /// Marks exact per-subject `*/*` (`GT_STAR_TWO`) bits in `gt_buf` for `uid` in `window`.
    pub(crate) fn resolve(
        &mut self,
        ctx: QueryContext<'_>,
        subjects: &[GlobalSubjectId],
        window: WindowId,
        request: &RegionRequest<'_>,
        uid: AlleleUid,
        gt_buf: &mut [u8],
    ) -> Result<(), CoreError> {
        let has_ambiguous = gt_buf.iter().any(|&s| {
            (s & (GT_ABSENT | GT_MISSING | GT_HAPLOID)) == 0
                && (s & GT_STAR) != 0
                && (s & GT_DOSAGE_MASK) == 0
        });
        if !has_ambiguous {
            return Ok(());
        }
        if !self.loaded {
            self.load_window(ctx, subjects, window, request)?;
        }
        if let Some(indices) = self.by_uid.get(&uid) {
            for &sidx in indices {
                if let Some(slot) = gt_buf.get_mut(sidx)
                    && (*slot & (GT_ABSENT | GT_MISSING | GT_HAPLOID)) == 0
                    && (*slot & GT_STAR) != 0
                    && (*slot & GT_DOSAGE_MASK) == 0
                {
                    *slot |= GT_STAR_TWO;
                }
            }
        }
        Ok(())
    }

    fn load_window(
        &mut self,
        ctx: QueryContext<'_>,
        subjects: &[GlobalSubjectId],
        window: WindowId,
        request: &RegionRequest<'_>,
    ) -> Result<(), CoreError> {
        let mut by_stripe: HashMap<SubjectStripeId, Vec<(u16, usize)>> = HashMap::new();
        for (sidx, &sub) in subjects.iter().enumerate() {
            by_stripe
                .entry(sub.stripe_id()?)
                .or_default()
                .push((sub.local_id().0, sidx));
        }
        let wanted_stripes: HashSet<SubjectStripeId> = by_stripe.keys().copied().collect();
        let mut ws =
            WindowScan::load_stripes(ctx, window, request, |st| wanted_stripes.contains(&st))?;
        let site_uids: Vec<AlleleUid> = ws.sites.iter().map(|&(_, uid)| uid).collect();
        ws.visit(|visit| {
            if let Visit::Stripe { site, scan, .. } = visit
                && scan.state.has_star
                && let Some(&uid) = site_uids.get(site)
                && let Some(members) = by_stripe.get(&scan.stripe)
            {
                for &(local, sidx) in members {
                    if scan.state.star_two.contains(local) {
                        self.by_uid.entry(uid).or_default().push(sidx);
                    }
                }
            }
            Ok(())
        })?;
        self.loaded = true;
        Ok(())
    }
}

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
    if alt_bases.is_empty() || alt_bases == b"*" {
        return VariantAlleleClass::Other;
    }
    if alt_bases.starts_with(b"<") || alt_bases.contains(&b'[') || alt_bases.contains(&b']') {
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

/// Sorted half-open `[start, end)` intervals rejected per `(subject_idx, contig)` for hom-ref calls.
pub type RejectedRefIntervals = BTreeMap<(u32, ContigId), Vec<(u32, u32)>>;

/// Configuration for [`crate::AnalyticsEngine::stats_counts`].
#[derive(Clone)]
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
    /// Optional per-allele rejected subject indices (from `--pass-only`, `--min-dp`, or `--min-gq`).
    /// Empty/absent means zero capsule reads were needed.
    pub rejected_calls: Option<BTreeMap<AlleleUid, Vec<u32>>>,
    /// Optional per-`(subject_idx, contig)` sorted `[start, end)` intervals where reference blocks
    /// failed `--min-dp` or `--min-gq` (masks hom-ref calls consistently with variant records).
    pub rejected_ref_intervals: Option<RejectedRefIntervals>,
    /// Optional alleles completely rejected at site-level (e.g. non-PASS site with `--pass-only`).
    pub rejected_sites: Option<BTreeSet<AlleleUid>>,
    /// Optional `.wcov` coverage depth filter (`--min-depth`).
    pub depth_filter: Option<DepthFilter>,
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
    /// Sum of `AC / AN` in units of `2^-64`: exact, so the order of merging does not matter.
    #[serde(skip)]
    pub(crate) af_sum: u128,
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
            let af = (u128::from(ac) << 64) / u128::from(an);
            self.af_sum = self.af_sum.saturating_add(af);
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
        self.af_sum = self.af_sum.saturating_add(other.af_sum);
    }

    pub(crate) fn finalize(&mut self) {
        self.ts_tv = (self.tv > 0).then(|| f64_u64(self.ts) / f64_u64(self.tv));
        self.mean_af = if self.records > 0 {
            let whole = u64::try_from(self.af_sum >> 64).unwrap_or(u64::MAX);
            let part = u64::try_from(self.af_sum & u128::from(u64::MAX)).unwrap_or(u64::MAX);
            (f64_u64(whole) + f64_u64(part) / f64_u64(1 << 32).powi(2)) / f64_u64(self.records)
        } else {
            0.0
        };
    }
}

/// Per-sample statistics row (`warptile stats --by-sample`). Missing calls, `Ts` and `Tv` match `PSC`
/// of `bcftools stats`; the other counts are per `ALT` allele of any class.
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

pub(crate) fn passes_freq_filters(config: &StatsCountConfig, ac: u64, an: u64) -> bool {
    if config.min_an.is_some_and(|v| an < v)
        || config.min_ac.is_some_and(|v| ac < v)
        || config.max_ac.is_some_and(|v| ac > v)
        || (config.singleton && ac != 1)
        || (config.doubleton && ac != 2)
    {
        return false;
    }
    let af = if an > 0 {
        f64_u64(ac) / f64_u64(an)
    } else {
        0.0
    };
    !config.min_af.is_some_and(|v| an == 0 || af < v)
        && !config.max_af.is_some_and(|v| an == 0 || af > v)
}

pub(crate) const fn matches_zygosity(
    state: u8,
    alt_c: u64,
    called_n: u64,
    zygosity: Option<StatsZygosity>,
) -> bool {
    if (state & (GT_ABSENT | GT_MISSING)) != 0 {
        return false;
    }
    let is_dip_non_star = (state & (GT_HAPLOID | GT_STAR)) == 0;
    let dosage = state & GT_DOSAGE_MASK;
    match zygosity {
        None => false,
        Some(StatsZygosity::Het) => is_dip_non_star && dosage == 1,
        Some(StatsZygosity::HomAlt) => is_dip_non_star && dosage == 2,
        Some(StatsZygosity::Carrier) => alt_c >= 1,
        Some(StatsZygosity::HomRef) => alt_c == 0 && called_n > 0,
    }
}

pub(crate) fn apply_capsule_rejections(
    cfg: &StatsCountConfig,
    uid: AlleleUid,
    contig: ContigId,
    pos_0based: u32,
    gt_buf: &mut [u8],
) {
    if let Some(rej_map) = &cfg.rejected_calls
        && let Some(rej_list) = rej_map.get(&uid)
    {
        for &sidx in rej_list {
            if let Some(slot) = gt_buf.get_mut(usize::try_from(sidx).unwrap_or(usize::MAX)) {
                *slot |= GT_MISSING;
            }
        }
    }
    if let Some(ref_rej) = &cfg.rejected_ref_intervals {
        for (sidx, slot) in gt_buf.iter_mut().enumerate() {
            if (*slot & (GT_ABSENT | GT_MISSING)) != 0 {
                continue;
            }
            let Ok(sidx_u32) = u32::try_from(sidx) else {
                continue;
            };
            if let Some(spans) = ref_rej.get(&(sidx_u32, contig))
                && interval_contains(spans, pos_0based)
            {
                *slot |= GT_MISSING;
            }
        }
    }
}

fn interval_contains(sorted_spans: &[(u32, u32)], pos: u32) -> bool {
    let idx = sorted_spans.partition_point(|&(s, _)| s <= pos);
    idx > 0 && sorted_spans.get(idx - 1).is_some_and(|&(_, end)| pos < end)
}
