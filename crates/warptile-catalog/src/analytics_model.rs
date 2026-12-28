//! Genetic models of association tests: how a genotype is coded.
//!
//! The regressions take any numbers of 0, 1 and 2. Another model than the additive one therefore only
//! codes the genotypes of an allele anew, as `plink2 --glm dominant`, `recessive` and `hetonly` do.
//! `plink2` has no such tests on chrX, chrY and MT. There, one copy counts like two equal ones, as
//! the filter language does with `hom`.

use std::borrow::Cow;

use warptile_core::{ContigPloidyKind, SexKaryotype, WindowId};

use crate::analytics::u64_to_f64;
use crate::analytics_case_control::{CaseControlCounts, NullCache};
use crate::analytics_dosages::Difference;
use crate::analytics_gwas::{GwasPlan, GwasTraitResult};
use crate::analytics_sites::{SiteGenotypes, expected_copies};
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

    /// 2-df joint genotypic test (`additive + dominance deviation`): accounts for exact sample
    /// correlation `rho = Corr(g_add, g_het)` between additive and heterozygous encodings via the
    /// 2-df quadratic form `Q_2 = (z_a^2 - 2 rho z_a z_h + z_h^2) / (1 - rho^2) ~ ChiSq_2`.
    fn test_genotypic(
        &self,
        site: &SiteGenotypes,
        copies: impl Fn(u32) -> u8 + Copy,
        cache: &mut NullCache,
    ) -> (Vec<GwasTraitResult>, Vec<CaseControlCounts>) {
        let (mut add_traits, groups) = self.regress(site, copies, cache);
        let het_site = GeneticModel::HetOnly.code(site);
        let (het_traits, _) = self.regress(&het_site, |_| 2, cache);
        // Combine additive and het-only test statistics using exact per-trait genotype counts.
        for (add, het) in add_traits.iter_mut().zip(&het_traits) {
            let (Some(z_a), Some(z_h)) = (add.t_stat, het.t_stat) else {
                continue;
            };
            // n1 = heterozygous count (from het_site AC), n2 = (add.ac - n1) / 2.
            let n = add.n;
            let n1 = het.ac;
            let n2 = add.ac.saturating_sub(n1) / 2;
            if n < 4 || n1 == 0 || n2 == 0 || n1.saturating_add(n2) >= n {
                // Only two genotype classes exist: 1-df additive test is exact.
                continue;
            }
            let total_n = u64_to_f64(n);
            let het_n = u64_to_f64(n1);
            let hom_n = u64_to_f64(n2);
            let mean_a = (het_n + 2.0 * hom_n) / total_n;
            let mean_h = het_n / total_n;
            let var_add = het_n + 4.0 * hom_n - total_n * mean_a * mean_a;
            let var_het = het_n * (1.0 - mean_h);
            let cov_add_het = het_n * (1.0 - mean_a);
            let denom = (var_add * var_het).sqrt();
            if !denom.is_finite() || denom <= 0.0 {
                continue;
            }
            let rho = (cov_add_het / denom).clamp(-0.999_999, 0.999_999);
            let one_minus_r2 = 1.0 - rho * rho;
            if one_minus_r2 <= 1e-8 {
                continue;
            }
            let q = ((z_a * z_a - 2.0 * rho * z_a * z_h + z_h * z_h) / one_minus_r2).max(0.0);
            // Exact survival function of ChiSq_2 is exp(-q / 2).
            let p_2df = (-0.5 * q).exp().clamp(0.0, 1.0);
            add.t_stat = Some(q.sqrt());
            add.p_value = Some(p_2df);
        }
        (add_traits, groups)
    }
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
}
