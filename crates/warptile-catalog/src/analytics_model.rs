//! Genetic models of association tests: how a genotype is coded.
//!
//! The regressions take any numbers of 0, 1 and 2. Another model than the additive one therefore only
//! codes the genotypes of an allele anew, as `plink2 --glm dominant`, `recessive` and `hetonly` do.
//! `plink2` has no such tests on chrX, chrY and MT. There, one copy counts like two equal ones, as
//! the filter language does with `hom`.

use std::borrow::Cow;

use warptile_core::{ContigPloidyKind, SexKaryotype, WindowId};

use crate::analytics_case_control::{CaseControlCounts, NullCache};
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
}

impl GeneticModel {
    /// The genotypes with 1 for those who have what the model asks for.
    fn code(self, site: &SiteGenotypes) -> SiteGenotypes {
        let mut single = site.haploid.clone();
        single.sort_unstable();
        let is_coded = |&&(s, copies): &&(u32, u8)| {
            let is_hom = copies > 1 || single.binary_search(&s).is_ok();
            match self {
                Self::Additive | Self::Dominant => true,
                Self::Recessive => is_hom,
                Self::HetOnly => !is_hom,
            }
        };
        let coded = site.carriers.iter().filter(is_coded);
        let mut planes = site.planes.clone();
        let [one, two] = &mut planes;
        for (one, two) in one.iter_mut().zip(two.iter_mut()) {
            match self {
                Self::Additive | Self::Dominant => *one |= *two,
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
            ..SiteGenotypes::default()
        }
    }
}

/// `site` with missing genotypes of `subjects`, ascending, who have one of two copies called.
fn without(site: &SiteGenotypes, subjects: &[u32]) -> SiteGenotypes {
    let mut out = site.clone();
    let stays = |s: &u32| subjects.binary_search(s).is_err();
    out.carriers.retain(|(s, _)| stays(s));
    out.haploid.retain(stays);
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
        // Missing dosages count as the mean of the others, not by copies.
        let coded = self.genetic_model.code(&site);
        let (mut traits, mut groups) = self.regress(&coded, |_| 2, cache);
        for (nth, (n_alleles, counts)) in self.count(&site).into_iter().enumerate() {
            if let Some(result) = traits.get_mut(nth) {
                (result.ac, result.an) = n_alleles;
            }
            if let Some(group) = groups.get_mut(nth) {
                let test = group.test;
                *group = CaseControlCounts { test, ..counts };
            }
        }
        (traits, groups)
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
}
