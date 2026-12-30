//! Counts of alleles over some of the samples, for the summary of `query --samples`.

use warptile_analytics::{GroupPlan, GroupTest};
use warptile_catalog::{AlleleGenotype, GenotypeCondition, SiteCounts, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, hwe_mid_p};

use super::Counted;
use super::window::{WindowCounts, WindowInput, count_samples};
use crate::coverage_layer::Coverage;
use crate::store_meta::StoreMeta;
use crate::store_meta_v2::PendingSite;

/// Counts the genotypes of some samples.
pub struct ChosenCounts {
    counted: Counted,
}

impl ChosenCounts {
    /// `chosen` are live subjects, ascending.
    ///
    /// # Errors
    /// Returns errors of the subject registry.
    pub fn new(engine: &WarptileEngine, chosen: &[GlobalSubjectId]) -> Result<Self, CoreError> {
        let is_called = |genotype: AlleleGenotype| {
            !matches!(genotype, AlleleGenotype::NoCall | AlleleGenotype::NoCopy)
        };
        let test = GroupTest {
            group: 0,
            technology: None,
            condition: GenotypeCondition::new(|genotype, _| is_called(genotype)),
            alleles: true,
        };
        Ok(Self {
            counted: (GroupPlan::new(engine, &[chosen.to_vec()])?, vec![test]),
        })
    }

    /// Same as [`Self::new`], treating genotypes below `min_depth` reads (`.wcov`) as missing.
    ///
    /// # Errors
    /// Returns errors of the subject registry or coverage layer.
    pub fn with_depth(
        engine: &WarptileEngine,
        meta: &StoreMeta,
        chosen: &[GlobalSubjectId],
        min_depth: u32,
    ) -> Result<Self, CoreError> {
        let is_called = |genotype: AlleleGenotype| {
            !matches!(genotype, AlleleGenotype::NoCall | AlleleGenotype::NoCopy)
        };
        let test = GroupTest {
            group: 0,
            technology: None,
            condition: GenotypeCondition::new(|genotype, reached| {
                reached.unwrap_or(0) >= 1 && is_called(genotype)
            }),
            alleles: true,
        };
        let mut plan = GroupPlan::new(engine, &[chosen.to_vec()])?;
        let coverage = Coverage::open(&meta.coverage_dir())?;
        plan.set_depth(coverage.into_levels(&[min_depth])?)?;
        Ok(Self {
            counted: (plan, vec![test]),
        })
    }

    /// Counts for the alleles of a window at these indices, which are ascending. The others get none.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub fn of_window(
        &self,
        engine: &WarptileEngine,
        input: &WindowInput<'_>,
        sites: impl Iterator<Item = usize>,
    ) -> Result<WindowCounts, CoreError> {
        let labels = input.sites.labels()?;
        let wanted = sites.filter_map(|index| Some((index, labels.get(index)?)));
        let wanted: Vec<(usize, &PendingSite<'_>)> = wanted.collect();
        let found = count_samples(&self.counted, engine, input, &wanted, None)?;
        let mut rows = vec![None; labels.len()];
        for ((index, _), allele) in wanted.iter().zip(found) {
            let (Some(row), Some(count)) = (rows.get_mut(*index), allele.counts.first()) else {
                continue;
            };
            let of = &count.alleles;
            let hwe = of.hwe.map(u64::from);
            let [reference, het, hom] = hwe;
            *row = Some(SiteCounts {
                ac: of.ac.into(),
                // Not counted, and not in the table.
                ac_pass: 0,
                an_non_star: of.an.saturating_sub(of.star).into(),
                star_ac: of.star.into(),
                callable_subjects: count.holds.into(),
                carrier_subjects: of.ac.saturating_sub(of.two).into(),
                hom_alt_subjects: of.two.into(),
                hwe,
                hwe_mid_p: hwe_mid_p(reference, het, hom),
            });
        }
        Ok(WindowCounts {
            rows,
            unreadable_summary: false,
        })
    }
}
