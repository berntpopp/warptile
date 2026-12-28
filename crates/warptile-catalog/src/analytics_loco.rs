//! Prediction of traits from the alleles of all chromosomes but one (LOCO).
//!
//! Many small effects, ancestry and distant relatives make people alike in a trait, which a test of
//! one allele takes for an effect of that allele. As in REGENIE (Mbatchou et al. 2021), a ridge
//! regression in two steps predicts the trait from common alleles, and the test accounts for the
//! prediction without the chromosome of the allele. [`crate::analytics_ridge`] has the regressions.
//! They read genotypes as bit planes, so that nothing has to be converted or written.

use serde::{Deserialize, Serialize};
use warptile_core::{ContigId, CoreError, ModalitySlot};

use crate::analytics_covariates::GwasCovariates;
use crate::analytics_depth::DepthFilter;
use crate::analytics_folds::{Cohort, Folds};
use crate::analytics_loco_memory::{Size, as_u64, half_of_free_memory};
use crate::analytics_loco_sites::Sites;
use crate::analytics_ridge::predict;
use crate::analytics_sites::SubjectIndex;
use crate::engine::WarptileEngine;

/// Which sites predict.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LocoOptions {
    /// Smallest frequency of the rarer allele.
    pub min_maf: f64,
    /// Smallest part of the subjects with a genotype.
    pub min_call_rate: f64,
    /// The genome is cut into up to this many parts, and the first sites of each are taken. 0 means
    /// no limit.
    pub max_sites: usize,
    /// Most bytes of memory; `None` for half of what is free. The result does not depend on it: what
    /// does not fit is read twice, or written to the directory for temporary files.
    pub memory: Option<u64>,
}

impl Default for LocoOptions {
    fn default() -> Self {
        Self {
            min_maf: 0.05,
            min_call_rate: 0.95,
            max_sites: 100_000,
            memory: None,
        }
    }
}

/// Predictions of [`WarptileEngine::loco_prediction`].
#[derive(Debug, Clone)]
pub struct LocoPrediction {
    /// Sites that predict.
    pub sites: usize,
    /// Sites within the limits on frequency and call rate; `None` if not all were looked at.
    pub usable_sites: Option<usize>,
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

impl WarptileEngine {
    /// Predicts `phenotypes` from common alleles of the autosomes, for people with all covariates.
    /// Arguments are those of [`Self::gwas_plan`]; cases and controls are 1 and 0.
    ///
    /// Everybody's prediction comes from a fit to other people.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are too few people, no usable sites on two autosomes or too
    /// little memory, and `.wtl` storage or decoding errors.
    pub fn loco_prediction(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        options: &LocoOptions,
        modality: Option<ModalitySlot>,
        depth: Option<DepthFilter>,
    ) -> Result<LocoPrediction, CoreError> {
        let live = SubjectIndex::live(self, modality)?;
        let none = GwasCovariates::default();
        let covariates = &covariates.unwrap_or(&none).columns;
        let has = |c: &[Option<f64>], s: usize| matches!(c.get(s), Some(Some(_)));
        let taking_part: Vec<bool> = (0..live.subjects.len())
            .map(|s| covariates.iter().all(|c| has(c, s)) && phenotypes.iter().any(|y| has(y, s)))
            .collect();
        let folds = Folds::new(&taking_part).ok_or_else(|| {
            CoreError::Codec("a LOCO prediction needs more people with a trait".to_owned())
        })?;
        // Index only participating subjects and decode common alleles directly into bit planes.
        let active: Vec<_> = live
            .subjects
            .into_iter()
            .zip(&taking_part)
            .filter_map(|(subject, part)| part.then_some(subject))
            .collect();
        let mut index = SubjectIndex::new(active)?;
        index.accept_planes();
        if let Some(depth) = depth {
            index.require_depth(depth);
        }
        let cohort = Cohort::new(folds, phenotypes, covariates);
        let memory = options.memory.unwrap_or_else(half_of_free_memory);
        let mut size = Size {
            people: as_u64(cohort.folds.subjects()),
            slots: as_u64(cohort.folds.n_slots()),
            covariates: as_u64(cohort.covariates),
            traits: as_u64(phenotypes.len()),
            contigs: 22,
        };
        let for_genotypes = size.for_genotypes(memory);
        let folds = &cohort.folds;
        let mut sites = Sites::find(self, &index, folds, options, modality, for_genotypes)?;
        let contigs = sites.contigs();
        if contigs.len() < 2 {
            return Err(CoreError::Codec(format!(
                "a LOCO prediction needs sites on at least two autosomes with a frequency of the \
                 rarer allele of {} or more, a call rate of {} or more and one alternative allele",
                options.min_maf, options.min_call_rate
            )));
        }
        size.contigs = as_u64(contigs.len());
        let count = as_u64(sites.count());
        let plan = size.plan(count, sites.held(), memory).or_else(|| {
            sites.forget();
            size.plan(count, 0, memory)
        });
        let plan = plan.ok_or_else(|| size.too_little(count, memory))?;
        let read = |contig: usize, wanted: &_| sites.genotypes(folds, contig, wanted);
        let predicted = predict(&cohort, &sites.counts(), read, plan)?;
        Ok(LocoPrediction {
            sites: sites.count(),
            usable_sites: sites.usable,
            explained: predicted.iter().map(|p| p.explained).collect(),
            contigs,
            parts: predicted.into_iter().map(|p| p.parts).collect(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_contig_does_not_take_part_in_its_own_prediction() {
        let loco = LocoPrediction {
            sites: 3,
            usable_sites: Some(3),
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
