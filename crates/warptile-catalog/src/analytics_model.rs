//! Genetic models of association tests: how a genotype is coded.
//!
//! The regressions take any numbers of 0, 1 and 2. Another model than the additive one therefore only
//! codes the genotypes of an allele anew, as `plink2 --glm dominant`, `recessive` and `hetonly` do.
//! `plink2` has no such tests on chrX, chrY and MT. There, one copy counts like two equal ones, as
//! the filter language does with `hom`.

use std::borrow::Cow;

use warptile_core::{ContigPloidyKind, SexKaryotype, WindowId};

use crate::analytics::u64_to_f64;
use crate::analytics_case_control::{CaseControlCounts, CaseControlModel, NullCache, TraitKind};
use crate::analytics_dosages::Difference;
use crate::analytics_gwas::{GwasPlan, GwasTraitResult, Model};
use crate::analytics_sites::{SiteGenotypes, expected_copies};
use crate::analytics_stats::regularized_beta;
use crate::query::QueryContext;

/// What an allele is tested for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GeneticModel {
    /// The number of its copies.
    #[default]
    Additive,
    /// At least one copy.
    Dominant,
    /// No other allele: two copies, or one where a person has only one.
    Recessive,
    /// One copy and another allele.
    HetOnly,
    /// 2-df joint genotypic model (`additive + dominance deviation`, matching `plink2 --glm genotypic`).
    Genotypic,
}

impl GeneticModel {
    /// The genotypes with 1 for those who have what the model asks for.
    fn code(self, site: &SiteGenotypes) -> SiteGenotypes {
        let mut single = site.haploid.clone();
        single.sort_unstable();
        let is_coded = |&&(s, copies): &&(u32, u8)| {
            let is_hom = copies > 1 || single.binary_search(&s).is_ok();
            match self {
                Self::Additive | Self::Dominant | Self::Genotypic => true,
                Self::Recessive => is_hom,
                Self::HetOnly => !is_hom,
            }
        };
        let coded = site.carriers.iter().filter(is_coded);
        let mut planes = site.planes.clone();
        let [one, two] = &mut planes;
        for (one, two) in one.iter_mut().zip(two.iter_mut()) {
            match self {
                Self::Additive | Self::Dominant | Self::Genotypic => *one |= *two,
                Self::Recessive => *one = *two,
                Self::HetOnly => {}
            }
            *two = 0;
        }
        if self != Self::Dominant {
            // One copy counts like two.
            let [had_one, _] = &site.planes;
            for &s in &single {
                let word = usize::try_from(s / 64).ok();
                let word = word.and_then(|nth| one.get_mut(nth).zip(had_one.get(nth)));
                if let Some((one, had_one)) = word {
                    let bit = 1 << (s % 64);
                    *one &= !bit;
                    if self == Self::Recessive {
                        *one |= had_one & bit;
                    }
                }
            }
        }
        SiteGenotypes {
            carriers: coded.map(|(s, _)| (*s, 1)).collect(),
            planes,
            missing: site.missing.clone(),
            absent: site.absent.clone(),
            differences: self.code_dosages(site, &single),
            ..SiteGenotypes::default()
        }
    }

    /// Encodes `g_sum = g_add + g_het` (`0/0 -> 0`, `0/1 -> 2`, `1/1 -> 2`, haploid `1 -> 1`) so
    /// polarization yields exact covariate/weight/relatives-adjusted `Cov(g_add, g_het | X)`.
    fn code_sum_add_het(site: &SiteGenotypes) -> SiteGenotypes {
        let mut single = site.haploid.clone();
        single.sort_unstable();
        let carriers = site
            .carriers
            .iter()
            .map(|&(s, copies)| {
                let is_hap = single.binary_search(&s).is_ok();
                let coded = if is_hap { copies.min(1) } else { 2 };
                (s, coded)
            })
            .collect();
        let mut planes = site.planes.clone();
        let [one, two] = &mut planes;
        for (one, two) in one.iter_mut().zip(two.iter_mut()) {
            *two |= *one;
            *one = 0;
        }
        let [had_one, _] = &site.planes;
        for &s in &single {
            let word = usize::try_from(s / 64).ok();
            if let Some(idx) = word
                && let (Some(o), Some(t), Some(ho)) =
                    (one.get_mut(idx), two.get_mut(idx), had_one.get(idx))
            {
                let bit = 1 << (s % 64);
                *t &= !bit;
                *o |= ho & bit;
            }
        }
        let differences = site
            .differences
            .iter()
            .filter_map(|d| {
                let is_hap = single.binary_search(&d.subject).is_ok();
                let of = |x: f64| if is_hap { x } else { (2.0 * x).min(2.0) };
                let copies = of(d.copies);
                let more = of(d.copies + d.more) - copies;
                (more != 0.0).then_some(Difference { copies, more, ..*d })
            })
            .collect();
        SiteGenotypes {
            carriers,
            planes,
            missing: site.missing.clone(),
            absent: site.absent.clone(),
            haploid: site.haploid.clone(),
            differences,
            ..SiteGenotypes::default()
        }
    }

    /// The dosages of the model, where they are not those of the coded genotypes: between whole copies on
    /// the line through these, as in `plink2`. With one copy of the locus, they are the probability of
    /// the allele. `single` are the subjects with one copy, ascending.
    fn code_dosages(self, site: &SiteGenotypes, single: &[u32]) -> Vec<Difference> {
        let code = |d: &Difference| {
            let is_single = single.binary_search(&d.subject).is_ok();
            let of = |dosage: f64| match (self, is_single) {
                (Self::HetOnly, true) => 0.0,
                (Self::Additive | Self::Genotypic, _) | (_, true) => dosage,
                (Self::Dominant, false) => dosage.min(1.0),
                (Self::Recessive, false) => (dosage - 1.0).max(0.0),
                (Self::HetOnly, false) => dosage.min(2.0 - dosage),
            };
            let copies = of(d.copies);
            let more = of(d.copies + d.more) - copies;
            (more != 0.0).then_some(Difference { copies, more, ..*d })
        };
        site.differences.iter().filter_map(code).collect()
    }
}

/// `site` with missing genotypes of `subjects`, ascending, who have one of two copies called.
fn without(site: &SiteGenotypes, subjects: &[u32]) -> SiteGenotypes {
    let mut out = site.clone();
    let stays = |s: &u32| subjects.binary_search(s).is_err();
    out.carriers.retain(|(s, _)| stays(s));
    out.haploid.retain(stays);
    out.differences.retain(|d| stays(&d.subject));
    out.missing.extend(subjects);
    for &s in subjects {
        for plane in &mut out.planes {
            let word = usize::try_from(s / 64).ok();
            if let Some(word) = word.and_then(|nth| plane.get_mut(nth)) {
                *word &= !(1 << (s % 64));
            }
        }
    }
    out
}

impl GwasPlan {
    /// Sets what alleles are tested for. `XTY`, the effect and its error are then about this, while the
    /// counts of the allele stay those of its copies.
    pub const fn set_genetic_model(&mut self, model: GeneticModel) {
        self.genetic_model = model;
    }

    /// Sets the `SPA` p-value threshold below which `FirthAccuracy::Spa` escalates to exact Firth.
    pub fn set_firth_p_threshold(&mut self, threshold: f64) {
        if let Ok(model) = self.related_model_mut() {
            model.firth_p_threshold = threshold;
        }
    }

    /// Tests an allele of `window`.
    pub(crate) fn test(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
        site: &SiteGenotypes,
        cache: &mut NullCache,
    ) -> (Vec<GwasTraitResult>, Vec<CaseControlCounts>) {
        let id = |subject: u32| {
            let subject = usize::try_from(subject).ok()?;
            self.index.subjects.get(subject).copied()
        };
        let copies = |s: u32| id(s).map_or(0, |s| expected_copies(ctx, window, site.pos, s));
        if self.genetic_model == GeneticModel::Additive {
            return self.regress(site, copies, cache);
        }
        // Without a karyotype, nobody can say if a second copy is missing outside of the autosomes.
        let is_autosome = ctx.manifest.contig_kind(window.contig) == ContigPloidyKind::Autosome;
        let is_known = |s: u32| {
            let karyotype = id(s).and_then(|s| ctx.partitions.karyotype(s).ok());
            is_autosome || karyotype.is_some_and(|k| k != SexKaryotype::Unknown)
        };
        let half = site.haploid.iter().copied();
        let mut half: Vec<u32> = half.filter(|s| is_known(*s) && copies(*s) > 1).collect();
        half.sort_unstable();
        let site = if half.is_empty() {
            Cow::Borrowed(site)
        } else {
            Cow::Owned(without(site, &half))
        };
        if self.genetic_model == GeneticModel::Genotypic {
            return self.test_genotypic(&site, copies, cache);
        }
        // Missing dosages count as the mean of the others, not by copies.
        let coded = self.genetic_model.code(&site);
        let (mut traits, mut groups) = self.regress(&coded, |_| 2, cache);
        for (nth, (of_copies, counts)) in self.count(&site).into_iter().enumerate() {
            if let Some(result) = traits.get_mut(nth) {
                (result.ac, result.an) = (of_copies.ac, of_copies.an);
                result.dosage = of_copies.dosage;
            }
            if let Some(group) = groups.get_mut(nth) {
                let test = group.test;
                *group = CaseControlCounts { test, ..counts };
            }
        }
        (traits, groups)
    }

    /// Exact 2-df joint genotypic test (`additive + dominance deviation`) accounting for
    /// covariate, weight, missing-genotype, and relatedness adjustment (`#35 A-H1 & M5`).
    ///
    /// Uses polarization over `(g_add, g_het, g_add + g_het)` to obtain the exact adjusted
    /// partial correlation `rho`, returning `F(2, df)` for quantitative traits and score
    /// `ChiSq_2` for case-control traits. Leaves `beta`/`se` as `None` (no marginal additive
    /// mixing) and returns `p_value = None` when fewer than 3 genotype classes exist.
    fn test_genotypic(
        &self,
        site: &SiteGenotypes,
        copies: impl Fn(u32) -> u8 + Copy,
        cache: &mut NullCache,
    ) -> (Vec<GwasTraitResult>, Vec<CaseControlCounts>) {
        let het_site = GeneticModel::HetOnly.code(site);
        let sum_site = GeneticModel::code_sum_add_het(site);
        if let Model::CaseControl(model) | Model::Related(model) = &self.model {
            let is_binary = matches!(self.model, Model::CaseControl(_));
            return test_genotypic_model(model, site, &het_site, &sum_site, copies, is_binary);
        }
        let (mut add_traits, groups) = self.regress(site, copies, cache);
        let (het_traits, _) = self.regress(&het_site, |_| 2, cache);
        let (sum_traits, _) = self.regress(&sum_site, copies, cache);
        let ranks = self.predictor_ranks(add_traits.len());
        for (idx, ((add, het), sum)) in add_traits
            .iter_mut()
            .zip(&het_traits)
            .zip(&sum_traits)
            .enumerate()
        {
            let rank = ranks.get(idx).copied().unwrap_or(1);
            let joint = linear_genotypic_from_regress(add, het, sum, rank);
            add.beta = None;
            add.se = None;
            let Some((stat, p_2df)) = joint else {
                add.t_stat = None;
                add.p_value = None;
                continue;
            };
            add.t_stat = Some(stat);
            add.p_value = Some(p_2df);
        }
        (add_traits, groups)
    }

    fn predictor_ranks(&self, n_traits: usize) -> Vec<usize> {
        let mut ranks = vec![1_usize; n_traits];
        if let Model::Adjusted(model) = &self.model {
            for design in &model.designs {
                for &t in &design.traits {
                    if let Some(slot) = ranks.get_mut(t) {
                        *slot = design.rank;
                    }
                }
            }
        }
        ranks
    }
}

/// Exact covariate-adjusted 2-df `F(2, n - rank - 2)` test reconstructed via polarization from the
/// three 1-df regressions `(g_add, g_het, g_add + g_het)`.
fn linear_genotypic_from_regress(
    add: &GwasTraitResult,
    het: &GwasTraitResult,
    sum: &GwasTraitResult,
    rank: usize,
) -> Option<(f64, f64)> {
    let (t_a, se_a) = (add.t_stat?, add.se?);
    let (t_h, se_h) = (het.t_stat?, het.se?);
    let (t_s, se_s) = (sum.t_stat?, sum.se?);
    let rank_u64 = u64::try_from(rank).ok()?;
    let df_2_u64 = add.n.checked_sub(rank_u64.saturating_add(2))?;
    if df_2_u64 < 1 {
        return None;
    }
    let df_2 = u64_to_f64(df_2_u64);
    let df_1 = df_2 + 1.0;
    // Exact residualized genotype variance up to the shared null constant `RSS_0 / df_1`.
    let norm_var = |se: f64, t: f64| -> Option<f64> {
        let denom = se * se * (1.0 + t * t / df_1);
        (denom.is_finite() && denom > 0.0).then(|| denom.recip())
    };
    let v_a = norm_var(se_a, t_a)?;
    let v_h = norm_var(se_h, t_h)?;
    let v_s = norm_var(se_s, t_s)?;
    let rho = (v_s - v_a - v_h) / (2.0 * (v_a * v_h).sqrt());
    let one_minus_r2 = 1.0 - rho * rho;
    if !rho.is_finite() || one_minus_r2 <= 1e-8 {
        return None;
    }
    let r_a = (t_a * t_a / (t_a * t_a + df_1)).sqrt().copysign(t_a);
    let r_h = (t_h * t_h / (t_h * t_h + df_1)).sqrt().copysign(t_h);
    let r2_joint = ((r_a * r_a - 2.0 * rho * r_a * r_h + r_h * r_h) / one_minus_r2).clamp(0.0, 1.0);
    if r2_joint >= 1.0 - 1e-15 {
        return Some((f64::INFINITY, 0.0));
    }
    let f_stat = (0.5 * r2_joint) / ((1.0 - r2_joint) / df_2);
    let x = df_2 / (df_2 + 2.0 * f_stat);
    let y = (2.0 * f_stat) / (df_2 + 2.0 * f_stat);
    let p_2df = regularized_beta(0.5 * df_2, 1.0, x, y).clamp(0.0, 1.0);
    Some(((2.0 * f_stat).sqrt(), p_2df))
}

/// Exact 2-df joint genotypic test directly on `CaseControlModel` (`Related` quantitative `F(2, df)`
/// or `CaseControl` logistic/mixed score `ChiSq_2`) via `Null::project` polarization.
fn test_genotypic_model(
    model: &CaseControlModel,
    add_site: &SiteGenotypes,
    het_site: &SiteGenotypes,
    sum_site: &SiteGenotypes,
    copies: impl Fn(u32) -> u8 + Copy,
    is_binary: bool,
) -> (Vec<GwasTraitResult>, Vec<CaseControlCounts>) {
    let counts = model.count(add_site);
    let mut results = Vec::with_capacity(model.traits.len());
    let mut groups = Vec::with_capacity(if is_binary { model.traits.len() } else { 0 });
    for (trait_ref, (mut res, mut cc)) in model.traits.iter().zip(counts) {
        res.beta = None;
        res.se = None;
        res.t_stat = None;
        res.p_value = None;
        let tested = project_genotypic_trait(trait_ref, add_site, het_site, sum_site, copies);
        if let Some((stat, p_val)) = tested {
            res.t_stat = Some(stat);
            res.p_value = Some(p_val);
            if is_binary {
                cc.test = crate::CaseControlTest::Score;
            }
        }
        results.push(res);
        if is_binary {
            groups.push(cc);
        }
    }
    (results, groups)
}

fn project_genotypic_trait(
    t: &crate::analytics_case_control::Trait,
    add_site: &SiteGenotypes,
    het_site: &SiteGenotypes,
    sum_site: &SiteGenotypes,
    copies: impl Fn(u32) -> u8 + Copy,
) -> Option<(f64, f64)> {
    let mut excluded: Vec<u32> = add_site
        .missing
        .iter()
        .chain(&add_site.absent)
        .copied()
        .filter(|&s| t.y(s).is_some())
        .collect();
    excluded.sort_unstable();
    excluded.dedup();
    let refit;
    let null = if excluded.is_empty() {
        &t.null
    } else {
        refit = t.null_without(&excluded)?;
        &refit
    };
    let collect = |site: &SiteGenotypes, cp: &dyn Fn(u32) -> u8| -> Vec<(usize, f64)> {
        let mut out = Vec::with_capacity(site.carriers.len());
        for &(s, d) in &site.carriers {
            if t.y(s).is_some()
                && excluded.binary_search(&s).is_err()
                && let Ok(idx) = usize::try_from(s)
            {
                out.push((idx, f64::from(d)));
            }
        }
        let _ = cp;
        out
    };
    let pa = null.project(&collect(add_site, &copies), &t.rows)?;
    let ph = null.project(&collect(het_site, &|_| 2), &t.rows)?;
    let ps = null.project(&collect(sum_site, &copies), &t.rows)?;
    let a11 = pa.variance()?;
    let a22 = ph.variance()?;
    let a12 = 0.5 * (ps.left() - a11 - a22);
    let det = a11 * a22 - a12 * a12;
    if !det.is_finite() || det <= 1e-8 * a11 * a22 {
        return None;
    }
    let (b1, b2) = (pa.score, ph.score);
    let quad = ((a22 * b1 * b1 - 2.0 * a12 * b1 * b2 + a11 * b2 * b2) / det).max(0.0);
    if t.kind == TraitKind::CaseControl {
        let p = (-0.5 * quad).exp().clamp(0.0, 1.0);
        return Some((quad.sqrt(), p));
    }
    let n_active =
        t.y.iter()
            .enumerate()
            .filter(|&(i, y)| {
                !y.is_nan() && u32::try_from(i).is_ok_and(|u| excluded.binary_search(&u).is_err())
            })
            .count();
    let df_2_usize = n_active.checked_sub(t.width.saturating_add(2))?;
    if df_2_usize < 1 {
        return None;
    }
    let df_2 = crate::analytics::usize_to_f64(df_2_usize);
    let rss0 = null.squares();
    if rss0 <= 0.0 {
        return None;
    }
    let sse = (rss0 - quad).max(0.0);
    if sse <= 0.0 {
        return Some((f64::INFINITY, 0.0));
    }
    let f_stat = (0.5 * quad) / (sse / df_2);
    let x = df_2 / (df_2 + 2.0 * f_stat);
    let y = (2.0 * f_stat) / (df_2 + 2.0 * f_stat);
    let p_2df = regularized_beta(0.5 * df_2, 1.0, x, y).clamp(0.0, 1.0);
    Some(((2.0 * f_stat).sqrt(), p_2df))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    #[test]
    fn genotypes_are_coded_alike_in_lists_and_planes() {
        // 0/0, 0/1, 1/1, haploid 1, half-called 1, missing, and the same from 70 on.
        let mut listed = SiteGenotypes {
            haploid: vec![73, 74, 4, 3],
            missing: vec![5, 75],
            ..SiteGenotypes::default()
        };
        listed.carriers = vec![
            (1, 1),
            (3, 1),
            (4, 1),
            (71, 1),
            (73, 1),
            (74, 1),
            (2, 2),
            (72, 2),
        ];
        let mut planes = SiteGenotypes {
            planes: [vec![0; 2], vec![0; 2]],
            carriers: Vec::new(),
            ..listed.clone()
        };
        for &(s, copies) in &listed.carriers {
            let word = usize::try_from(s / 64).unwrap();
            planes.planes[usize::from(copies - 1)][word] |= 1 << (s % 64);
        }
        for (model, expected) in [
            (GeneticModel::Dominant, vec![1, 2, 3, 71, 72, 73]),
            (GeneticModel::Recessive, vec![2, 3, 72, 73]),
            (GeneticModel::HetOnly, vec![1, 71]),
        ] {
            let [a, b] = [&listed, &planes].map(|site| model.code(&without(site, &[4, 74])));
            let mut found: Vec<u32> = a.carriers.iter().map(|c| c.0).collect();
            found.sort_unstable();
            assert_eq!(found, expected, "{model:?}");
            assert!(a.carriers.iter().all(|c| c.1 == 1));
            let bits = |s: &u32| b.planes[0][usize::try_from(s / 64).unwrap()] >> (s % 64) & 1 == 1;
            assert_eq!((0..128).filter(bits).collect::<Vec<_>>(), expected);
            assert_eq!(b.planes[1], [0, 0]);
            for site in [a, b] {
                assert_eq!(site.missing, [5, 75, 4, 74]);
                assert_eq!(site.haploid, [] as [u32; 0]);
            }
        }
    }

    #[test]
    fn dosages_are_coded_between_whole_copies() {
        let difference = |subject, copies, more| Difference {
            subject,
            copies,
            more,
        };
        let site = SiteGenotypes {
            haploid: vec![9],
            differences: vec![
                difference(0, 0.0, 0.25),
                difference(1, 1.0, 0.25),
                difference(2, 1.0, -0.25),
                difference(3, 2.0, -0.25),
                difference(9, 1.0, -0.25),
            ],
            ..SiteGenotypes::default()
        };
        for (model, expected) in [
            (
                GeneticModel::Dominant,
                vec![(0, 0.0, 0.25), (2, 1.0, -0.25), (9, 1.0, -0.25)],
            ),
            (
                GeneticModel::Recessive,
                vec![(1, 0.0, 0.25), (3, 1.0, -0.25), (9, 1.0, -0.25)],
            ),
            (
                GeneticModel::HetOnly,
                vec![
                    (0, 0.0, 0.25),
                    (1, 1.0, -0.25),
                    (2, 1.0, -0.25),
                    (3, 0.0, 0.25),
                ],
            ),
        ] {
            let expected = expected.into_iter().map(|(s, c, m)| difference(s, c, m));
            let found = model.code(&site).differences;
            assert_eq!(found, expected.collect::<Vec<_>>(), "{model:?}");
        }
    }

    #[test]
    #[allow(clippy::cast_precision_loss, clippy::too_many_lines)]
    fn genotypic_2df_is_calibrated_under_stratification_and_rejects_degenerate_loci() {
        use crate::analytics_case_control::fit_traits;
        use crate::analytics_covariates::GwasCovariates;

        let n = 400_usize;
        let hash = |seed: usize| {
            (((seed as f64 + 1.0) * 12.9898).sin() * 43_758.545)
                .fract()
                .abs()
        };
        let gauss = |seed: usize| {
            let u1 = hash(seed * 7 + 3).clamp(1e-4, 0.9999);
            let u2 = hash(seed * 11 + 19);
            (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
        };
        // Strong ancestry stratification (PC1 separates 2 populations with different MAF and trait mean).
        let pc1: Vec<Option<f64>> = (0..n)
            .map(|i| Some(if i < n / 2 { 0.0 } else { 1.0 }))
            .collect();
        let y: Vec<Option<f64>> = (0..n)
            .map(|i| Some(3.0 * pc1[i].unwrap() + gauss(i + 50)))
            .collect();
        let covs = GwasCovariates {
            names: vec!["pc1".to_owned()],
            columns: vec![pc1],
        };
        let (traits, _) = fit_traits(TraitKind::Quantitative, &[y], Some(&covs), &[], n).unwrap();
        let t = &traits[0];

        // 1. 400 null stratified sites with wildly different pop1 vs pop2 allele frequencies.
        let mut fp_01 = 0_usize;
        let mut fp_1e4 = 0_usize;
        for rep in 0..400_usize {
            let mut carriers = Vec::new();
            for s in 0..n {
                let af = if s < n / 2 { 0.05 } else { 0.65 };
                let a1 = u8::from(hash(rep * 997 + s * 13 + 1) < af);
                let a2 = u8::from(hash(rep * 997 + s * 17 + 2) < af);
                if a1 + a2 > 0 {
                    carriers.push((u32::try_from(s).unwrap(), a1 + a2));
                }
            }
            let site = SiteGenotypes {
                carriers,
                ..SiteGenotypes::default()
            };
            let het = GeneticModel::HetOnly.code(&site);
            let sum = GeneticModel::code_sum_add_het(&site);
            if let Some((_, p)) = project_genotypic_trait(t, &site, &het, &sum, |_| 2) {
                if p < 0.01 {
                    fp_01 += 1;
                }
                if p < 1e-4 {
                    fp_1e4 += 1;
                }
            }
        }
        assert_eq!(fp_1e4, 0, "stratified genotypic 2-df inflated at 1e-4");
        assert!(
            fp_01 <= 12,
            "stratified genotypic 2-df FP at 0.01: {fp_01}/400"
        );

        // 2. Degenerate chrX-male-only haploid locus (no heterozygotes) must return None.
        let hap = SiteGenotypes {
            haploid: (0..n).map(|i| u32::try_from(i).unwrap()).collect(),
            carriers: (0..n)
                .step_by(5)
                .map(|i| (u32::try_from(i).unwrap(), 1))
                .collect(),
            ..SiteGenotypes::default()
        };
        assert!(
            project_genotypic_trait(
                t,
                &hap,
                &GeneticModel::HetOnly.code(&hap),
                &GeneticModel::code_sum_add_het(&hap),
                |_| 1
            )
            .is_none()
        );
    }
}
