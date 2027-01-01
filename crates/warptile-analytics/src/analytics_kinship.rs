//! Kinship of all pairs of subjects by the robust estimator of KING (Manichaikul et al. 2010).
//!
//! The estimator needs, over the sites where both subjects have a genotype, the heterozygous sites
//! of each, those they share, and those where they are homozygous for different alleles. Sites where
//! few subjects differ from the reference are counted from the lists of these subjects, and the
//! others with bit operations ([`crate::analytics_kinship_tile`]). Both give exact counts.

use std::collections::BTreeSet;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{ContigId, CoreError, GlobalSubjectId, ModalitySlot};

use crate::analytics::u64_to_f64;
use crate::analytics_depth::DepthFilter;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_kinship_tile::{Block, Dense, PairCounts, SUBJECTS_PER_BLOCK};
use crate::analytics_site_planes::{AllelesByWindow, SiteLimits, SitePlan, SitePlanes};
use crate::analytics_sites::SubjectIndex;
use warptile_catalog::AssumeHomRef;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::ordered::map_in_order;

/// Sites whose number is a multiple of a power of two up to this one are kept apart.
const LEVELS: usize = 24;
/// Lists are used if fewer than one in this many subjects is in them.
const DENSE_FROM: f64 = 10.0;

/// Which sites and pairs count.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct KinshipOptions {
    /// Smallest frequency of the rarer allele.
    pub min_maf: f64,
    /// Smallest part of the subjects with a genotype.
    pub min_call_rate: f64,
    /// With more sites, every second one is left out until fewer remain. 0 means no limit.
    pub max_sites: usize,
    /// Pairs below this kinship are not returned.
    pub min_kinship: f64,
}

impl Default for KinshipOptions {
    fn default() -> Self {
        Self {
            min_maf: 0.01,
            min_call_rate: 0.95,
            max_sites: 500_000,
            // Between relatives of third and fourth degree.
            min_kinship: 0.5_f64.powf(4.5),
        }
    }
}

/// Two subjects and what their genotypes share.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct KinshipPair {
    /// Indices into [`Kinship::subjects`], the smaller first.
    pub pair: (u32, u32),
    /// Sites where both have a genotype.
    pub sites: u32,
    /// Sites where both are heterozygous.
    pub het_het: u32,
    /// Sites where they are homozygous for different alleles.
    pub ibs0: u32,
    /// Kinship coefficient: 0.5 for the same person, 0.25 for first-degree relatives.
    pub kinship: f64,
}

/// Kinship of a cohort.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Kinship {
    /// Subjects in ascending order.
    pub subjects: Vec<GlobalSubjectId>,
    /// Sites used per subject with a genotype.
    pub called: Vec<u32>,
    /// Sites in the calculation.
    pub sites: usize,
    /// Sites that passed the limits on frequency and call rate.
    pub usable_sites: usize,
    /// Autosomes with such sites.
    pub chromosomes: usize,
    /// Part of the sites at which two unrelated people are homozygous for different alleles.
    pub expected_ibs0: f64,
    /// Pairs from the smallest kinship on, ascending.
    pub pairs: Vec<KinshipPair>,
}

/// Preparation of [`crate::AnalyticsEngine::kinship`].
pub struct KinshipPlan {
    sites: SitePlan,
    options: KinshipOptions,
    wanted: BTreeSet<(u32, u32)>,
}

impl KinshipPlan {
    /// Uses only the positions of `region`.
    pub fn restrict(&mut self, region: GwasRegion) {
        self.sites.restrict(region, None);
    }

    /// Uses only the alleles in `alleles` (e.g. from `--where` or `--alleles`, `#72.1`).
    pub fn keep_alleles(&mut self, alleles: AllelesByWindow) {
        self.sites.keep_alleles(alleles);
    }

    /// Restricts kinship calculation to `contigs` (e.g. canonical autosomes `1..=22`, `#72.1`).
    pub fn restrict_contigs(&mut self, contigs: BTreeSet<ContigId>) {
        self.sites.restrict_contigs(contigs);
    }

    /// Restricts kinship calculation to loci covered by `intervals` (e.g. `--bed`, `#72.1`).
    pub fn restrict_intervals(&mut self, intervals: AssumeHomRef) {
        self.sites.restrict_intervals(intervals);
    }

    /// Subjects in the order of the results.
    #[must_use]
    pub fn subjects(&self) -> &[GlobalSubjectId] {
        self.sites.subjects()
    }

    /// Leaves out all subjects but `chosen`, which are ascending. Call this before the other methods.
    ///
    /// # Errors
    /// Returns errors of the subject registry.
    pub fn keep_only(&mut self, chosen: &[GlobalSubjectId]) -> Result<(), CoreError> {
        let mut subjects = std::mem::take(&mut self.sites.index.subjects);
        subjects.retain(|subject| chosen.binary_search(subject).is_ok());
        self.sites.index = SubjectIndex::new(subjects)?;
        self.sites.index.accept_planes();
        Ok(())
    }

    /// Returns these pairs, the smaller index first, whatever their kinship is.
    pub fn always_return(&mut self, pairs: BTreeSet<(u32, u32)>) {
        self.wanted = pairs;
    }

    /// Treats genotypes without enough reads as missing.
    pub fn require_depth(&mut self, filter: DepthFilter) {
        self.sites.index.require_depth(filter);
    }
}

/// Genotypes at a site.
struct Site {
    expected_ibs0: f64,
    genotypes: Genotypes,
}

enum Genotypes {
    /// The subjects that are not homozygous for the reference, ascending, each times four plus 1 if
    /// heterozygous, 2 if homozygous for the other allele, and 3 without a genotype.
    Listed(Vec<u32>),
    /// One bit per subject, first for heterozygous and then for homozygous for the other allele.
    Complete(Vec<u64>),
    /// The same, and then the subjects without a genotype.
    Incomplete(Vec<u64>),
}

/// Sites kept or dropped together.
#[derive(Default)]
struct Level {
    sites: usize,
    expected_ibs0: f64,
    lists: Vec<Vec<u32>>,
    complete: Dense<2>,
    incomplete: Dense<3>,
}

impl From<SitePlanes> for Site {
    fn from(mut site: SitePlanes) -> Self {
        let words = site.planes.len() / 3;
        let [_, _, missing] = site.counts;
        let subjects = f64::from(site.called) + f64::from(missing);
        let without: f64 = site.counts.map(f64::from).iter().sum();
        Self {
            expected_ibs0: 2.0 * (site.frequency * (1.0 - site.frequency)).powi(2),
            genotypes: if without * DENSE_FROM < subjects {
                Genotypes::Listed(list(&site.planes, words))
            } else if missing > 0 {
                Genotypes::Incomplete(site.planes)
            } else {
                site.planes.truncate(words.saturating_mul(2));
                Genotypes::Complete(site.planes)
            },
        }
    }
}

/// The subjects of three planes, as in [`Genotypes::Listed`].
pub(crate) fn list(planes: &[u64], words: usize) -> Vec<u32> {
    let plane = |nth: usize| planes.iter().skip(nth.saturating_mul(words)).take(words);
    let mut out = Vec::new();
    for (start, ((het, hom), missing)) in (0_u32..)
        .step_by(64)
        .zip(plane(0).zip(plane(1)).zip(plane(2)))
    {
        let mut left = het | hom | missing;
        while left != 0 {
            let bit = left.trailing_zeros();
            left &= left - 1;
            let has = |word: &u64| u32::from(word >> bit & 1 == 1);
            let genotype = has(het) + 2 * has(hom) + 3 * has(missing);
            out.push((start + bit) << 2 | genotype);
        }
    }
    out
}

/// Implementation of [`crate::AnalyticsEngine::kinship_plan`].
pub(crate) fn kinship_plan(
    engine: &WarptileEngine,
    options: KinshipOptions,
    modality: Option<ModalitySlot>,
) -> Result<KinshipPlan, CoreError> {
    Ok(KinshipPlan {
        sites: SitePlan::new(engine.live_subjects(modality)?, modality)?,
        options,
        wanted: BTreeSet::new(),
    })
}

/// Implementation of [`crate::AnalyticsEngine::kinship`].
pub(crate) fn kinship(engine: &WarptileEngine, plan: &KinshipPlan) -> Result<Kinship, CoreError> {
    let subjects = plan.sites.subjects().len();
    if u32::try_from(subjects).map_or(true, |n| n >= 1 << 30) {
        return Err(CoreError::IntegerOverflow {
            context: "subjects of a kinship matrix (30 bits)",
        });
    }
    let windows = crate::analytics_site_planes::common_windows(engine, &plan.sites)?;
    let limits = SiteLimits {
        min_maf: plan.options.min_maf,
        min_call_rate: plan.options.min_call_rate,
    };
    let limit = match plan.options.max_sites {
        0 => usize::MAX,
        limit => limit,
    };
    let mut levels: Vec<Level> = Vec::new();
    levels.resize_with(LEVELS, Level::default);
    let (mut usable_sites, mut kept, mut lowest) = (0_usize, 0_usize, 0_usize);
    let mut contigs = BTreeSet::new();
    map_in_order(
        &windows,
        |&window| {
            let sites =
                crate::analytics_site_planes::common_sites(engine, &plan.sites, window, |site| {
                    SitePlanes::within(limits, site, subjects).map(Site::from)
                });
            Ok((window.contig, sites?))
        },
        |(contig, sites)| {
            if !sites.is_empty() {
                contigs.insert(contig);
            }
            for site in sites {
                let level = usize::try_from(usable_sites.trailing_zeros()).unwrap_or(LEVELS);
                usable_sites = usable_sites.saturating_add(1);
                let level = level.min(LEVELS.saturating_sub(1));
                if level < lowest {
                    continue;
                }
                if let Some(level) = levels.get_mut(level) {
                    level.add(site, subjects);
                    kept = kept.saturating_add(1);
                }
                while kept > limit && lowest < LEVELS.saturating_sub(1) {
                    if let Some(level) = levels.get_mut(lowest) {
                        kept = kept.saturating_sub(level.sites);
                        *level = Level::default();
                    }
                    lowest = lowest.saturating_add(1);
                }
            }
            Ok(())
        },
    )?;
    // Coalesce partial trailing waiting buffers across all surviving levels into one shared tail
    // level so high thinning levels do not allocate up to 48 mostly-empty chunks (`#67.5`).
    let mut tail = Level::default();
    for level in &mut levels {
        for row in level.complete.take_waiting() {
            tail.complete.push(row, subjects);
        }
        for row in level.incomplete.take_waiting() {
            tail.incomplete.push(row, subjects);
        }
    }
    tail.complete.finish(subjects);
    tail.incomplete.finish(subjects);
    levels.push(tail);
    Ok(Kinship {
        chromosomes: contigs.len(),
        ..summarise(plan, &levels, usable_sites)
    })
}

impl Level {
    fn add(&mut self, site: Site, subjects: usize) {
        self.sites = self.sites.saturating_add(1);
        self.expected_ibs0 += site.expected_ibs0;
        match site.genotypes {
            Genotypes::Listed(entries) => self.lists.push(entries),
            Genotypes::Complete(row) => self.complete.push(row, subjects),
            Genotypes::Incomplete(row) => self.incomplete.push(row, subjects),
        }
    }
}

fn summarise(plan: &KinshipPlan, levels: &[Level], usable_sites: usize) -> Kinship {
    let n = plan.sites.subjects().len();
    let sites: usize = levels.iter().map(|l| l.sites).sum();
    let blocks = n.div_ceil(SUBJECTS_PER_BLOCK);
    let lists = levels.iter().flat_map(|l| &l.lists).map(Vec::as_slice);
    let mut blocks: Vec<Block> = Block::from_lists(&lists.collect::<Vec<_>>(), blocks);
    blocks.par_iter_mut().enumerate().for_each(|(nth, block)| {
        for level in levels {
            block.add_totals(nth, &level.complete);
            block.add_totals(nth, &level.incomplete);
        }
    });
    let tiles: Vec<(usize, usize)> = (0..blocks.len())
        .flat_map(|a| (a..blocks.len()).map(move |b| (a, b)))
        .collect();
    let pairs = tiles
        .par_iter()
        .map_init(PairCounts::default, |counts, &(a, b)| {
            let mut found = Vec::new();
            let (Some(first), Some(second)) = (blocks.get(a), blocks.get(b)) else {
                return found;
            };
            counts.reset();
            counts.add_lists(first, second);
            for level in levels {
                counts.add_dense(a, b, &level.complete);
                counts.add_dense(a, b, &level.incomplete);
            }
            let end = u32::try_from(n).unwrap_or(u32::MAX);
            counts.for_each(first, second, |(i, j), shared| {
                let base = |block: usize| u32::try_from(block.saturating_mul(SUBJECTS_PER_BLOCK));
                let (Ok(i), Ok(j)) = (base(a).map(|x| x + i), base(b).map(|x| x + j)) else {
                    return;
                };
                if i >= j || j >= end {
                    return;
                }
                let [het_i, het_j] = shared.het;
                let min_het = het_i.min(het_j);
                let kinship = if min_het == 0 {
                    // Undefined KING kinship when `min(het_i, het_j) == 0`; formatted as `NA` in
                    // `--pedigree` tables rather than a synthetic `0.0` or `-inf` (`#67.5`).
                    f64::NAN
                } else {
                    let least = f64::from(min_het);
                    // Sum of the squared differences of the dosages.
                    let apart = f64::from(het_i) + f64::from(het_j)
                        - 2.0 * f64::from(shared.het_het)
                        + 4.0 * f64::from(shared.ibs0);
                    0.5 - apart / (4.0 * least)
                };
                let wanted = || !plan.wanted.is_empty() && plan.wanted.contains(&(i, j));
                if (min_het > 0 && kinship >= plan.options.min_kinship) || wanted() {
                    let without = shared.missing;
                    let sites = u32::try_from(sites).unwrap_or(u32::MAX);
                    found.push(KinshipPair {
                        pair: (i, j),
                        sites: sites.saturating_sub(without),
                        het_het: shared.het_het,
                        ibs0: shared.ibs0,
                        kinship,
                    });
                }
            });
            found
        });
    let mut pairs: Vec<KinshipPair> = pairs.flatten_iter().collect();
    pairs.par_sort_unstable_by_key(|p| p.pair);
    let missing = blocks.iter().flat_map(|b| &b.missing).take(n);
    let all = u32::try_from(sites).unwrap_or(u32::MAX);
    let expected: f64 = levels.iter().map(|l| l.expected_ibs0).sum();
    Kinship {
        subjects: plan.sites.subjects().to_vec(),
        called: missing.map(|m| all.saturating_sub(*m)).collect(),
        sites,
        usable_sites,
        chromosomes: 0,
        expected_ibs0: expected / u64_to_f64(u64::try_from(sites).unwrap_or(1)).max(1.0),
        pairs,
    }
}
