//! Prediction of traits from the alleles of all chromosomes but one (LOCO).
//!
//! Many small effects, ancestry and distant relatives make people alike in a trait, which a test of
//! one allele takes for an effect of that allele. As in REGENIE (Mbatchou et al. 2021), a ridge
//! regression in two steps predicts the trait from common alleles, and the test accounts for the
//! prediction without the chromosome of the allele. [`crate::analytics_ridge`] has the regressions.
//! They read genotypes as bit planes, so that nothing has to be converted or written.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::usize_to_f64;
use crate::analytics_covariates::GwasCovariates;
use crate::analytics_depth::DepthFilter;
use crate::analytics_folds::{Cohort, Folds, Variant};
use crate::analytics_gwas::GwasRegion;
use crate::analytics_ridge::predict;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site, map_windows_in_order};
use crate::engine::WarptileEngine;
use crate::query_window::RegionRequest;

/// Which sites predict.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LocoOptions {
    /// Smallest frequency of the rarer allele.
    pub min_maf: f64,
    /// Smallest part of the subjects with a genotype.
    pub min_call_rate: f64,
    /// With more sites, every second one is left out until fewer remain. 0 means no limit.
    pub max_sites: usize,
}

impl Default for LocoOptions {
    fn default() -> Self {
        Self {
            min_maf: 0.01,
            min_call_rate: 0.95,
            max_sites: 100_000,
        }
    }
}

/// Predictions of [`WarptileEngine::loco_prediction`].
#[derive(Debug, Clone)]
pub struct LocoPrediction {
    /// Sites that predict.
    pub sites: usize,
    /// Sites that passed the limits on frequency and call rate.
    pub usable_sites: usize,
    /// Per trait, the part of its variance (after covariates) that all chromosomes together predict.
    /// It is a little too high, because the second step of the fit to other people saw predictions
    /// that knew everybody: 0.02 for random traits of 4,000 people.
    pub explained: Vec<f64>,
    contigs: Vec<ContigId>,
    /// Per trait, contig and subject, the part of the prediction that comes from the contig; `NaN`
    /// for subjects who took no part.
    parts: Vec<Vec<Vec<f32>>>,
}

impl LocoPrediction {
    /// Autosomes whose sites predict.
    #[must_use]
    pub fn chromosomes(&self) -> usize {
        self.contigs.len()
    }

    /// Prediction of a trait by subject without the alleles of `contig`; `None` for subjects who took
    /// no part. Only differences between subjects matter.
    #[must_use]
    pub fn without(&self, contig: ContigId, nth: usize) -> Vec<Option<f64>> {
        let empty = Vec::new();
        let parts = self.parts.get(nth).unwrap_or(&empty);
        let mut out = vec![0.0; parts.first().map_or(0, Vec::len)];
        let others = self
            .contigs
            .iter()
            .zip(parts)
            .filter(|(c, _)| **c != contig);
        for (_, part) in others {
            for (sum, x) in out.iter_mut().zip(part) {
                *sum += f64::from(*x);
            }
        }
        out.into_iter()
            .map(|x| (!x.is_nan()).then_some(x))
            .collect()
    }

    /// The quantitative traits `columns` less what the other chromosomes than `contig` predict.
    #[must_use]
    pub fn remove_from(
        &self,
        columns: &[Vec<Option<f64>>],
        contig: ContigId,
    ) -> Vec<Vec<Option<f64>>> {
        let columns = columns.iter().enumerate();
        columns
            .map(|(nth, column)| {
                let values = column.iter().zip(self.without(contig, nth));
                values
                    .map(|(y, x)| Some((*y)? - x.unwrap_or(0.0)))
                    .collect()
            })
            .collect()
    }
}

/// Usable sites of a contig or window.
type Found = (ContigId, Vec<Variant>);

impl WarptileEngine {
    /// Predicts `phenotypes` from common alleles of the autosomes, for people with all covariates.
    /// Arguments are those of [`Self::gwas_plan`]; cases and controls are 1 and 0.
    ///
    /// Everybody's prediction comes from a fit to other people.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are too few people or no usable sites on two autosomes,
    /// and `.wtl` storage or decoding errors.
    pub fn loco_prediction(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        options: &LocoOptions,
        modality: Option<ModalitySlot>,
        depth: Option<DepthFilter>,
    ) -> Result<LocoPrediction, CoreError> {
        let mut index = SubjectIndex::live(self, modality)?;
        if let Some(depth) = depth {
            index.require_depth(depth);
        }
        let none = GwasCovariates::default();
        let covariates = &covariates.unwrap_or(&none).columns;
        let has = |c: &[Option<f64>], s: usize| matches!(c.get(s), Some(Some(_)));
        let taking_part: Vec<bool> = (0..index.subjects.len())
            .map(|s| covariates.iter().all(|c| has(c, s)) && phenotypes.iter().any(|y| has(y, s)))
            .collect();
        let folds = Folds::new(&taking_part).ok_or_else(|| {
            CoreError::Codec("a LOCO prediction needs more people with a trait".to_owned())
        })?;
        let cohort = Cohort::new(folds, phenotypes, covariates);
        let (variants, usable_sites) = self.loco_sites(&index, &cohort.folds, options, modality)?;
        let mut contigs: Vec<ContigId> = variants.iter().map(|(contig, _)| *contig).collect();
        contigs.dedup();
        if contigs.len() < 2 {
            return Err(CoreError::Codec(format!(
                "a LOCO prediction needs sites on at least two autosomes with a frequency of the \
                 rarer allele of {} or more, a call rate of {} or more and one alternative allele",
                options.min_maf, options.min_call_rate
            )));
        }
        let sites = variants.iter().map(|(_, v)| v.len()).sum();
        let predicted = predict(&cohort, &variants);
        Ok(LocoPrediction {
            sites,
            usable_sites,
            explained: predicted.iter().map(|p| p.explained).collect(),
            contigs,
            parts: predicted.into_iter().map(|p| p.parts).collect(),
        })
    }

    /// Usable sites by contig, and how many there were before every second one was left out.
    fn loco_sites(
        &self,
        index: &SubjectIndex,
        folds: &Folds,
        options: &LocoOptions,
        modality: Option<ModalitySlot>,
    ) -> Result<(Vec<Found>, usize), CoreError> {
        let ctx = self.query_context();
        let mut windows = self.gwas_windows(GwasRegion::default());
        windows.retain(|w| ctx.manifest.contig_kind(w.contig) == ContigPloidyKind::Autosome);
        let limit = match options.max_sites {
            0 => usize::MAX,
            limit => limit,
        };
        // Sites whose number is a multiple of `step` are kept.
        let (mut usable, mut kept, mut step) = (0_usize, 0_usize, 1_usize);
        let mut by_contig: BTreeMap<ContigId, Vec<(usize, Variant)>> = BTreeMap::new();
        map_windows_in_order(
            &windows,
            |&window| {
                Ok((
                    window.contig,
                    self.loco_window(index, folds, options, modality, window)?,
                ))
            },
            |(contig, variants)| {
                for variant in variants {
                    if usable.is_multiple_of(step) {
                        by_contig.entry(contig).or_default().push((usable, variant));
                        kept = kept.saturating_add(1);
                    }
                    usable = usable.saturating_add(1);
                    if kept > limit {
                        step = step.saturating_mul(2);
                        kept = 0;
                        for variants in by_contig.values_mut() {
                            variants.retain(|(nth, _)| nth.is_multiple_of(step));
                            kept = kept.saturating_add(variants.len());
                        }
                    }
                }
            },
        )?;
        let by_contig = by_contig.into_iter().filter(|(_, v)| !v.is_empty());
        let by_contig = by_contig.map(|(c, v)| (c, v.into_iter().map(|(_, v)| v).collect()));
        Ok((by_contig.collect(), usable))
    }

    /// Usable sites of a window that have one alternative allele.
    fn loco_window(
        &self,
        index: &SubjectIndex,
        folds: &Folds,
        options: &LocoOptions,
        modality: Option<ModalitySlot>,
        window: WindowId,
    ) -> Result<Vec<Variant>, CoreError> {
        let request = RegionRequest {
            contig: window.contig,
            range: GwasRegion::default().range(),
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: modality,
            alleles: None,
        };
        let mut out: Vec<Variant> = Vec::new();
        // The position before, and whether its only allele is the last of `out`.
        let mut before: Option<(u32, bool)> = None;
        self.leaving_tile_cache(window, || {
            for_each_site(self.query_context(), index, window, &request, |site| {
                if let Some((pos, kept)) = &mut before
                    && *pos == site.pos
                {
                    if std::mem::take(kept) {
                        out.pop();
                    }
                    return Ok(());
                }
                let found = usable(site, folds, options);
                before = Some((site.pos, found.is_some()));
                out.extend(found);
                Ok(())
            })
        })?;
        Ok(out)
    }
}

fn usable(site: &SiteGenotypes, folds: &Folds, options: &LocoOptions) -> Option<Variant> {
    // Most alleles are too rare, which their carriers alone show.
    let everybody = usize_to_f64(folds.subjects());
    if usize_to_f64(site.carriers.len()) < options.min_maf * options.min_call_rate * everybody {
        return None;
    }
    let without = [&site.missing, &site.absent, &site.haploid, &site.star];
    let without = without.into_iter().flatten().copied();
    let variant = Variant::new(folds, &site.carriers, without)?;
    let called = everybody - usize_to_f64(variant.missing());
    (called >= options.min_call_rate * everybody && 0.5 * variant.mean() >= options.min_maf)
        .then_some(variant)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_contig_does_not_take_part_in_its_own_prediction() {
        let loco = LocoPrediction {
            sites: 3,
            usable_sites: 3,
            explained: vec![0.5],
            contigs: [1, 2, 5].map(ContigId).to_vec(),
            parts: vec![vec![
                vec![0.5, f32::NAN, 1.0],
                vec![0.25, f32::NAN, 2.0],
                vec![-2.0, f32::NAN, 4.0],
            ]],
        };
        let without = |contig| loco.without(ContigId(contig), 0);
        assert_eq!(without(1), [Some(-1.75), None, Some(6.0)]);
        assert_eq!(without(5), [Some(0.75), None, Some(3.0)]);
        // Such as the X chromosome.
        assert_eq!(without(23), [Some(-1.25), None, Some(7.0)]);
        let trait_values = [vec![Some(1.0), Some(2.0), None]];
        let left = loco.remove_from(&trait_values, ContigId(2));
        assert_eq!(left, [[Some(2.5), Some(2.0), None]]);
    }
}
