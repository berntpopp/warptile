//! Tests of all rare alleles of a gene together: a burden test, SKAT and ACAT-V, and their
//! combination.
//!
//! - **Burden**: the largest dosage over the alleles is tested like the dosage of one allele. It has
//!   power if most alleles act in the same direction, and it gives an effect size.
//! - **SKAT** (Wu et al. 2011): the weighted sum of squared scores. It allows opposite effects.
//! - **ACAT-V** (Liu et al. 2019): combines the p-values of the alleles. It has power if few of them
//!   matter.
//!
//! Alleles with few copies are collapsed into one marker for SKAT and ACAT-V, as in SAIGE-GENE+
//! (Zhou et al. 2022), because their scores are far from normal. For case-control traits the
//! variance of each marker is that implied by Firth's test (as SPA does in Zhao et al. 2020), and the
//! null distribution of SKAT has the variance that follows from the kurtosis of the trait, as in Lee
//! et al. (2012). Without this, few cases make rejections several times too frequent. All work is in
//! proportion to the carriers.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_case_control::{Trait, TraitKind, fit_traits};
use crate::analytics_covariates::GwasCovariates;
use crate::analytics_null::Null;
use crate::analytics_sites::{SubjectIndex, expected_copies, for_each_site};
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::query_stripe::window_phased_hets;
use warptile_catalog::query_window::RegionRequest;

/// Sentinel phase-set identifier assigned to phased heterozygous calls (`0|1`, `1|0`) decoded
/// from tile `PhasePlane` (`WPHS`), which stores contig-wide haplotype order without per-call `PS`.
const CONTIG_PHASE_SET_SENTINEL: u64 = u64::MAX;

#[path = "analytics_genes_export.rs"]
mod export;
#[path = "analytics_genes_kernel.rs"]
mod kernel;
#[path = "analytics_genes_staar.rs"]
mod staar;

/// Settings of the gene tests.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent gene-test feature toggles"
)]
pub struct GeneTestOptions {
    /// Alleles with at most this many copies are collapsed into one marker for SKAT and ACAT-V.
    pub collapse_copies: u64,
    /// Markers are weighted by the Beta density with these parameters at their frequency. The
    /// default gives rarer alleles more weight; `[1, 1]` weights all alike.
    pub weights: [f64; 2],
    /// Smallest part of the subjects, for case-control traits of each group, with a genotype.
    pub min_call_rate: f64,
    /// Largest difference of that part between cases and controls.
    pub max_call_rate_difference: f64,
    /// Corrects for the distribution of traits that are far from normal, such as those with few
    /// cases.
    pub calibrate: bool,
    /// Whether to calculate SKAT-O.
    pub skat_o: bool,
    /// Whether to test the burdens of all sets of a gene together, for quantitative traits.
    pub sbat: bool,
    /// Use fast logistic CGF Saddlepoint Approximation (`SPA`) for binary marker calibration.
    #[serde(default)]
    pub spa: bool,
    /// Recessive / compound-het biallelic burden collapse (`hom | hemi | >=2 alleles`).
    #[serde(default)]
    pub recessive_compound_het: bool,
    /// Compute multi-annotation `STAAR-O` omnibus test.
    #[serde(default)]
    pub staar_o: bool,
}

impl Default for GeneTestOptions {
    fn default() -> Self {
        Self {
            // Collapse singletons (`MAC == 1`) only by default so `MAC >= 2` bidirectional signals
            // are preserved on clinical WES cohorts (`0` disables collapsing; `10` reproduces
            // legacy biobank collapsing, `#76`).
            collapse_copies: 1,
            weights: [1.0, 25.0],
            min_call_rate: 0.9,
            max_call_rate_difference: 1.0,
            calibrate: true,
            skat_o: false,
            sbat: false,
            spa: false,
            recessive_compound_het: false,
            staar_o: false,
        }
    }
}

/// Phase-loading mode for [`GenePlan`]: off by default so non-recessive gene tests do not decode
/// tile `PhasePlane` (`M1`), or enabled for subjects whose callsets declare no explicit phase sets
/// (`PS`/`PSL`/`PID`) so contig-wide phased contigs can exclude confirmed cis pairs without
/// falsely collapsing distinct read-backed `PS` blocks (`B2`).
#[derive(Debug, Clone, Default)]
pub(super) enum GenePhaseMode {
    #[default]
    Off,
    ContigWideAll,
    ContigWideSubjects(BTreeSet<GlobalSubjectId>),
}

/// Subjects, traits and covariates of gene tests.
pub struct GenePlan {
    pub(crate) index: SubjectIndex,
    modality: Option<ModalitySlot>,
    pub(crate) traits: Vec<Trait>,
    /// Per trait, the covariates left out because all its subjects share one value.
    pub constant_covariates: Vec<Vec<String>>,
    pub(super) phase_mode: GenePhaseMode,
}

impl GenePlan {
    /// Enables tile `PhasePlane` loading for `--recessive-compound-het`, treating all subjects as
    /// contig-wide phased (callsets with no explicit `PS`/`PSL`/`PID` headers, `#71` B2 + M1).
    pub fn enable_contig_wide_phase_all(&mut self) {
        self.phase_mode = GenePhaseMode::ContigWideAll;
    }

    /// Enables tile `PhasePlane` loading for `--recessive-compound-het`, assigning the contig-wide
    /// phase-set sentinel ONLY to subjects in `subjects` (those whose active callsets declare no
    /// `PS`/`PSL`/`PID` headers; subjects with explicit `PS` headers remain unphased here so
    /// cross-`PS` `0|1` pairs are never falsely excluded as cis, `#71` B2 + M1).
    pub fn enable_contig_wide_phase(&mut self, subjects: BTreeSet<GlobalSubjectId>) {
        self.phase_mode = if subjects.is_empty() {
            GenePhaseMode::Off
        } else {
            GenePhaseMode::ContigWideSubjects(subjects)
        };
    }
}

/// Genotypes of an allele, to be tested with others.
#[derive(Debug, Clone)]
pub struct GeneAllele {
    /// Zero-based position.
    pub pos_0based: u32,
    /// Identifier.
    pub allele_uid: AlleleUid,
    pub(super) carriers: Vec<(u32, u8)>,
    /// Subjects without a genotype and the copies of the locus they have.
    pub(super) missing: Vec<(u32, u8)>,
    pub(super) absent: Vec<u32>,
    pub(super) haploid: Vec<u32>,
    /// Carrier subjects whose expected locus ploidy is 1 (chrX non-PAR males, chrY), excluding
    /// autosomal `./1` half-calls (`#35 B-H1`).
    pub(super) true_haploid: Vec<u32>,
    /// Optional phased heterozygous haplotype `(subject_idx, hap_bit, phase_set_id)` sorted by
    /// subject index (`#51 B-H5`: `cis` exclusion requires matching `Some(phase_set)`).
    pub(super) phased_hap: Vec<(u32, u8, Option<u64>)>,
}

/// Subjects of one group and those who carry any allele of the set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct GeneGroup {
    /// Subjects in the test.
    pub n: u64,
    /// Subjects with at least one of the alleles.
    pub carriers: u64,
}

/// Result for one set of alleles and one trait. A p-value is `None` if there is nothing to test.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct GeneTest {
    /// Alleles in the test.
    pub alleles: u64,
    /// Those among them collapsed into one marker.
    pub collapsed: u64,
    /// Alleles left out because of missing genotypes.
    pub low_call_rate: u64,
    /// Cases, or all subjects for a quantitative trait.
    pub cases: GeneGroup,
    /// Controls; empty for a quantitative trait.
    pub controls: GeneGroup,
    /// Effect of the burden, a log odds ratio for case-control traits.
    pub beta: Option<f64>,
    /// Standard error of `beta`.
    pub se: Option<f64>,
    /// Burden test.
    pub p_burden: Option<f64>,
    /// Sequence kernel association test.
    pub p_skat: Option<f64>,
    /// Aggregated Cauchy association test over the markers.
    pub p_acatv: Option<f64>,
    /// SKAT-O, if asked for.
    pub p_skato: Option<f64>,
    /// Multi-annotation `STAAR-O`, if asked for.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub p_staar_o: Option<f64>,
    /// Cauchy combination of burden, SKAT and ACAT-V.
    pub p: Option<f64>,
}

/// One column of the genotype matrix, tested alone.
struct Marker {
    /// Subject and dosage, ascending.
    entries: Vec<(usize, f64)>,
    frequency: f64,
    score: f64,
    variance: f64,
    /// The part of its variance that the covariates explain is the square of this vector.
    explained: Vec<f64>,
    p: f64,
    /// Effect and standard error.
    effect: (f64, f64),
    /// Variance under which the score has the p-value of Firth's test, relative to its own.
    correction: f64,
}

/// An allele within one trait.
struct Usable<'a> {
    allele: &'a GeneAllele,
    frequency: f64,
    copies: u64,
}

/// Implementation of [`crate::AnalyticsEngine::gene_plan`].
pub(crate) fn gene_plan(
    engine: &WarptileEngine,
    kind: TraitKind,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    own: &[Vec<Option<f64>>],
    modality: Option<ModalitySlot>,
) -> Result<GenePlan, CoreError> {
    let index = SubjectIndex::live(engine, modality)?;
    let (traits, constant_covariates) =
        fit_traits(kind, phenotypes, covariates, own, index.subjects.len())?;
    Ok(GenePlan {
        index,
        modality,
        traits,
        constant_covariates,
        phase_mode: GenePhaseMode::Off,
    })
}

/// Implementation of [`crate::AnalyticsEngine::gene_alleles`].
pub(crate) fn gene_alleles(
    engine: &WarptileEngine,
    plan: &GenePlan,
    window: WindowId,
    alleles: &BTreeSet<AlleleUid>,
) -> Result<Vec<GeneAllele>, CoreError> {
    let mut out = Vec::new();
    if alleles.is_empty() {
        return Ok(out);
    }
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: plan.modality,
        alleles: Some(alleles),
    };
    let need_phase = !matches!(plan.phase_mode, GenePhaseMode::Off);
    let ctx = engine.query_context();
    let phased_hets = engine.leaving_tile_cache(window, || {
        for_each_site(ctx, &plan.index, window, &request, |site| {
            let copies = |subject: u32| {
                let id = plan.index.subjects.get(usize::try_from(subject).ok()?)?;
                Some((subject, expected_copies(ctx, window, site.pos, *id)))
            };
            out.extend(GeneAllele::new(site, copies));
            Ok(())
        })?;
        if !need_phase || out.is_empty() {
            return Ok(std::collections::BTreeMap::new());
        }
        window_phased_hets(ctx, window, request.order, plan.modality, alleles)
    })?;
    if !phased_hets.is_empty() {
        kernel::attach_phased_hets(
            &plan.index,
            &phased_hets,
            &mut out,
            CONTIG_PHASE_SET_SENTINEL,
            |subject| match &plan.phase_mode {
                GenePhaseMode::Off => false,
                GenePhaseMode::ContigWideAll => true,
                GenePhaseMode::ContigWideSubjects(set) => set.contains(&subject),
            },
        );
    }
    Ok(out)
}

impl GeneAllele {
    /// Frequency among all subjects of the plan with a genotype.
    #[must_use]
    pub fn frequency(&self, plan: &GenePlan) -> f64 {
        let without = self.missing.len().saturating_add(self.absent.len());
        let called = plan.index.subjects.len().saturating_sub(without);
        let number = called.saturating_mul(2).saturating_sub(self.haploid.len());
        let copies: u64 = self.carriers.iter().map(|c| u64::from(c.1)).sum();
        u64_to_f64(copies) / u64_to_f64(u64::try_from(number).unwrap_or(u64::MAX)).max(1.0)
    }
}

/// Null models of one trait, kept between the sets of a gene.
struct Fitted<'a> {
    of: &'a Trait,
    refitted: Option<Null>,
    excluded: Vec<u32>,
    groups: [u64; 2],
    /// Residual variance, 1 for case-control traits.
    dispersion: f64,
    /// Excess kurtosis of the residuals of a quantitative trait.
    kurtosis: f64,
    /// Sum of per-subject 4th cumulants `sum_i kappa_{4,i}` over all active subjects (`#51 B-H1`).
    sum_kappa4_all: f64,
}

impl GenePlan {
    /// Number of traits.
    #[must_use]
    pub fn n_traits(&self) -> usize {
        self.traits.len()
    }

    /// Tests the alleles of `sets`, indices into `alleles`, with the trait at index `of`. The sets
    /// belong to one gene.
    ///
    /// The second result is the p-value of the sparse burden association test of the sets.
    ///
    /// Missing genotypes get the expected dosage. Subjects that have no copy of the locus at one of
    /// the alleles are left out.
    #[must_use]
    pub fn test_sets(
        &self,
        of: usize,
        alleles: &[&GeneAllele],
        sets: &[Vec<usize>],
        options: &GeneTestOptions,
    ) -> (Vec<GeneTest>, Option<f64>) {
        self.test_sets_with_annotations(of, alleles, sets, &[], &[], options)
    }
}

impl<'a> Fitted<'a> {
    fn new(of: &'a Trait, alleles: &[&GeneAllele]) -> Option<Self> {
        let mut excluded: Vec<u32> = Vec::new();
        for allele in alleles {
            excluded.extend(allele.absent.iter().filter(|s| of.y(**s).is_some()));
        }
        excluded.sort_unstable();
        excluded.dedup();
        let refitted = if excluded.is_empty() {
            None
        } else {
            Some(of.null_without(&excluded)?)
        };
        let mut out = Self {
            of,
            refitted,
            excluded,
            groups: [0; 2],
            dispersion: 1.0,
            kurtosis: 0.0,
            sum_kappa4_all: 0.0,
        };
        let everyone = 0..u32::try_from(of.y.len()).ok()?;
        let mut groups = [0_u64; 2];
        for group in everyone.filter_map(|s| out.group(s)) {
            if let Some(n) = groups.get_mut(group) {
                *n = n.saturating_add(1);
            }
        }
        out.groups = groups;
        if of.kind == TraitKind::Quantitative {
            let null = out.null();
            let dispersion = null.squares() / out.freedom(0)?;
            // The variance of a residual is in proportion to the precision.
            let residuals = null.residual.iter().zip(null.precisions());
            let parts = residuals.filter(|(_, precision)| **precision > 0.0);
            let (mut squares, mut fourth) = (0.0, 0.0);
            for (r, precision) in parts {
                squares += r * r / precision;
                fourth += (r * r / precision).powi(2);
            }
            out.dispersion = dispersion;
            let n = u64_to_f64(out.groups.iter().sum());
            out.kurtosis = if squares > 0.0 {
                n * fourth / (squares * squares) - 3.0
            } else {
                0.0
            };
        }
        let null = out.null();
        let mut sum_k4 = 0.0_f64;
        for (id, (&weight, &precision)) in null.weight.iter().zip(null.precisions()).enumerate() {
            if precision <= 0.0 {
                continue;
            }
            if let Ok(s) = u32::try_from(id)
                && out.group(s).is_some()
            {
                sum_k4 += match of.kind {
                    TraitKind::CaseControl => weight * 6.0_f64.mul_add(-weight, 1.0),
                    TraitKind::Quantitative => out.kurtosis * precision * precision,
                };
            }
        }
        out.sum_kappa4_all = sum_k4;
        Some(out)
    }

    fn null(&self) -> &Null {
        self.refitted.as_ref().unwrap_or(&self.of.null)
    }

    /// Residual degrees of freedom with `more` predictors than the covariates.
    fn freedom(&self, more: u64) -> Option<f64> {
        let used = u64::try_from(self.of.width).ok()?.saturating_add(more);
        let left = self.groups.iter().sum::<u64>().checked_sub(used)?;
        (left > 0).then(|| u64_to_f64(left))
    }

    /// 0 for cases and all subjects of a quantitative trait, 1 for controls, `None` for subjects
    /// that do not take part.
    fn group(&self, subject: u32) -> Option<usize> {
        let y = self.of.y(subject)?;
        if self.excluded.binary_search(&subject).is_ok() {
            return None;
        }
        Some(usize::from(
            self.of.kind == TraitKind::CaseControl && y < 0.5,
        ))
    }

    /// `Err(true)` if too many genotypes are missing, `Err(false)` if nobody carries the allele.
    fn usable<'b>(
        &self,
        allele: &'b GeneAllele,
        options: &GeneTestOptions,
    ) -> Result<Usable<'b>, bool> {
        let carriers = allele.carriers.iter();
        let carriers = carriers.filter(|c| self.group(c.0).is_some());
        let copies: u64 = carriers.map(|c| u64::from(c.1)).sum();
        if copies == 0 {
            return Err(false);
        }
        let mut called = self.groups;
        for group in allele.missing.iter().filter_map(|m| self.group(m.0)) {
            if let Some(n) = called.get_mut(group) {
                *n = n.saturating_sub(1);
            }
        }
        if !options.accepts(called, self.groups) {
            return Err(true);
        }
        let haploid = allele.haploid.iter();
        let haploid = haploid.filter(|s| self.group(**s).is_some()).count();
        let haploid = u64::try_from(haploid).unwrap_or(u64::MAX);
        let number = called.iter().sum::<u64>().saturating_mul(2);
        let number = number.saturating_sub(haploid);
        Ok(Usable {
            allele,
            frequency: u64_to_f64(copies) / u64_to_f64(number.max(1)),
            copies,
        })
    }

    #[allow(clippy::too_many_lines)]
    fn test_set(
        &self,
        set: &[usize],
        usable: &[Result<Usable<'_>, bool>],
        single: &[Option<Marker>],
        tracks: &[Vec<Option<f64>>],
        scales: &[crate::analytics_staar::AnnotationScale],
        options: &GeneTestOptions,
    ) -> (GeneTest, Option<Marker>) {
        let [cases, controls] = self.groups;
        let mut out = GeneTest::default();
        (out.cases.n, out.controls.n) = (cases, controls);
        let (mut all, mut few, mut markers, mut marker_indices) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for &i in set {
            match usable.get(i) {
                Some(Ok(u)) => {
                    all.push(u);
                    if u.copies <= options.collapse_copies {
                        few.push((i, u));
                    } else if let Some(m) = single.get(i).and_then(Option::as_ref) {
                        markers.push(m);
                        marker_indices.push(Some(i));
                    }
                }
                Some(Err(true)) => out.low_call_rate = out.low_call_rate.saturating_add(1),
                _ => {}
            }
        }
        out.alleles = u64::try_from(all.len()).unwrap_or(u64::MAX);
        out.collapsed = u64::try_from(few.len()).unwrap_or(u64::MAX);
        if all.is_empty() {
            return (out, None);
        }
        let frequency = |entries: &[(usize, f64)]| {
            let copies: f64 = entries.iter().map(|e| e.1).sum();
            copies / (2.0 * u64_to_f64(cases.saturating_add(controls)))
        };
        let use_spa = self.uses_spa(options);
        if options.recessive_compound_het {
            // Pure biallelic recessive / compound-het burden test without mixing additive SKAT/ACAT
            // into `P` (#35 Part B M9), tallying biallelic carriers directly (#71).
            let (entries, biallelic_carriers) = self.combine_recessive(&all);
            if biallelic_carriers.is_empty() {
                // Never emit a BETA / P-value purely from imputed missingness probabilities when
                // zero observed biallelic carriers exist (`#71` H3).
                return (out, None);
            }
            for group in biallelic_carriers.iter().filter_map(|&s| self.group(s)) {
                let group = if group == 0 {
                    &mut out.cases
                } else {
                    &mut out.controls
                };
                group.carriers = group.carriers.saturating_add(1);
            }
            let f = frequency(&entries);
            let burden = self.marker(entries, f, options.calibrate, use_spa);
            if let Some(b) = &burden {
                (out.beta, out.se) = (Some(b.effect.0), Some(b.effect.1));
                out.p_burden = Some(b.p);
                out.p = Some(b.p);
            }
            return (out, burden);
        }
        let mut carriers: Vec<u32> = Vec::new();
        for u in &all {
            carriers.extend(u.allele.carriers.iter().map(|c| c.0));
        }
        carriers.sort_unstable();
        carriers.dedup();
        for group in carriers.iter().filter_map(|&s| self.group(s)) {
            let group = if group == 0 {
                &mut out.cases
            } else {
                &mut out.controls
            };
            group.carriers = group.carriers.saturating_add(1);
        }
        let entries = kernel::combine(self, &all);
        let f = frequency(&entries);
        let burden = self.marker(entries, f, options.calibrate, use_spa);
        let few_usable: Vec<&Usable<'_>> = few.iter().map(|&(_, u)| u).collect();
        let collapsed = if few_usable.is_empty() {
            None
        } else {
            let entries = kernel::combine(self, &few_usable);
            let f = frequency(&entries);
            self.marker_with_firth(entries, f, options.calibrate, use_spa, false)
        };
        if let Some(c) = &collapsed {
            markers.push(c);
            marker_indices.push(None);
        }
        if let Some(burden) = &burden {
            (out.beta, out.se) = (Some(burden.effect.0), Some(burden.effect.1));
            out.p_burden = Some(burden.p);
        }
        let mut kept_markers = Vec::with_capacity(markers.len());
        let mut kept_common: Vec<(&Marker, usize)> = Vec::new();
        for (m, idx) in markers.into_iter().zip(marker_indices) {
            if m.frequency > 0.0 && m.frequency < 1.0 {
                kept_markers.push(m);
                if let Some(i) = idx {
                    kept_common.push((m, i));
                }
            }
        }
        let weights: Vec<f64> = kept_markers
            .iter()
            .map(|m| beta_density(m.frequency.min(1.0 - m.frequency), options.weights))
            .collect();
        (out.p_skat, out.p_skato) = self.skat(&kept_markers, &weights, options);
        let single_p = kept_markers.iter().zip(&weights).map(|(m, w)| {
            let f = m.frequency;
            (m.p, w * w * f * (1.0 - f))
        });
        out.p_acatv = cauchy_combination(single_p);
        if options.staar_o {
            out.p_staar_o = self.staar_o(&kept_common, &few, tracks, scales, options);
        }
        let three = [out.p_burden, out.p_skat, out.p_acatv];
        out.p = cauchy_combination(three.into_iter().flatten().map(|p| (p, 1.0)));
        (out, burden)
    }
}

/// Beta density at `x` up to a constant, which no test depends on.
fn beta_density(x: f64, [a, b]: [f64; 2]) -> f64 {
    x.powf(a - 1.0) * (1.0 - x).powf(b - 1.0)
}

/// Combines p-values of any dependence by the Cauchy distribution (Liu and Xie 2020). Pairs are
/// p-values and weights. `None` without a p-value that has weight.
///
/// P-values near 1 would cancel small ones. They are common for rare alleles, whose tests are
/// discrete, so that those above 0.99 count as 0.99 (truncated Cauchy, Fang et al. 2023).
#[must_use]
pub fn cauchy_combination(pairs: impl IntoIterator<Item = (f64, f64)>) -> Option<f64> {
    let (mut sum, mut total) = (0.0, 0.0);
    let mut only = None;
    for (count, (p, weight)) in pairs.into_iter().filter(|(_, w)| *w > 0.0).enumerate() {
        only = (count == 0).then_some(p);
        total += weight;
        // Near 0 the tangent is 1 / (pi p), where the subtraction from 1/2 would lose p.
        let p = p.clamp(f64::MIN_POSITIVE, 0.99);
        sum += weight / (std::f64::consts::PI * p).tan();
    }
    if only.is_some() {
        return only;
    }
    let mean = sum / total;
    if mean.is_nan() {
        return None;
    }
    let tail = mean.abs().recip().atan() / std::f64::consts::PI;
    Some(if mean > 0.0 { tail } else { 1.0 - tail })
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss,
    clippy::float_cmp
)]
#[path = "analytics_genes_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "analytics_genes_collapse_tests.rs"]
mod collapse_tests;
