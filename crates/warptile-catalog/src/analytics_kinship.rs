//! Kinship of all pairs of subjects by the robust estimator of KING (Manichaikul et al. 2010).
//!
//! The estimator needs, over the sites where both subjects have a genotype, the heterozygous sites
//! of each, those they share, and those where they are homozygous for different alleles. Sites where
//! few subjects differ from the reference are counted from the lists of these subjects, and the
//! others with bit operations ([`crate::analytics_kinship_tile`]). Both give exact counts.

use std::collections::BTreeSet;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{
    ContigPloidyKind, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, VariantClass,
    WindowId,
};

use crate::analytics::{u64_to_f64, usize_to_f64};
use crate::analytics_depth::DepthFilter;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_kinship_tile::{Block, Dense, PairCounts, SUBJECTS_PER_BLOCK};
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site, map_windows_in_order};
use crate::engine::WarptileEngine;
use crate::query_window::RegionRequest;

/// Sites whose number is a multiple of a power of two up to this one are kept apart.
const LEVELS: usize = 24;
/// Lists are used if fewer than one in this many subjects is in them.
const DENSE_FROM: usize = 10;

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

/// Preparation of [`WarptileEngine::kinship`].
pub struct KinshipPlan {
    index: SubjectIndex,
    modality: Option<ModalitySlot>,
    options: KinshipOptions,
    wanted: BTreeSet<(u32, u32)>,
}

impl KinshipPlan {
    /// Subjects in the order of the results.
    #[must_use]
    pub fn subjects(&self) -> &[GlobalSubjectId] {
        &self.index.subjects
    }

    /// Returns these pairs, the smaller index first, whatever their kinship is.
    pub fn always_return(&mut self, pairs: BTreeSet<(u32, u32)>) {
        self.wanted = pairs;
    }

    /// Treats genotypes without enough reads as missing.
    pub fn require_depth(&mut self, filter: DepthFilter) {
        self.index.require_depth(filter);
    }
}

/// Subjects that are not homozygous for the reference at a site, ascending, each times four plus 1
/// if heterozygous, 2 if homozygous for the other allele, and 3 without a genotype.
struct Site {
    entries: Vec<u32>,
    has_missing: bool,
    expected_ibs0: f64,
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

impl Site {
    fn new(site: &SiteGenotypes, subjects: usize, options: &KinshipOptions) -> Option<Self> {
        // Most alleles are too rare, which their carriers alone show.
        let without = site.missing.len().saturating_add(site.absent.len());
        let called = usize_to_f64(subjects.saturating_sub(without));
        if usize_to_f64(site.carriers.len()) < options.min_maf * called * 0.99 {
            return None;
        }
        // Half of a genotype and `*` say too little about a pair.
        let without = site.missing.iter().chain(&site.absent);
        let without = without.chain(&site.haploid).chain(&site.star);
        let mut entries: Vec<u32> = without.map(|s| s << 2 | 3).collect();
        entries.extend(site.carriers.iter().map(|&(s, d)| s << 2 | u32::from(d)));
        entries.sort_unstable();
        // The missing genotype comes last of the entries of a subject and counts.
        entries.reverse();
        entries.dedup_by_key(|e| *e >> 2);
        entries.reverse();
        let count = |state: u32| entries.iter().filter(|e| *e & 3 == state).count();
        let (het, hom, missing) = (count(1), count(2), count(3));
        let called = usize_to_f64(subjects.saturating_sub(missing));
        let frequency = (0.5 * usize_to_f64(het) + usize_to_f64(hom)) / called;
        let rarer = frequency.min(1.0 - frequency);
        let usable = called >= options.min_call_rate * usize_to_f64(subjects)
            && rarer >= options.min_maf
            && rarer > 0.0;
        usable.then(|| Self {
            has_missing: missing > 0,
            expected_ibs0: 2.0 * (frequency * (1.0 - frequency)).powi(2),
            entries,
        })
    }
}

impl WarptileEngine {
    /// Prepares [`Self::kinship`] of the live subjects.
    ///
    /// # Errors
    /// Returns errors of the subject registry.
    pub fn kinship_plan(
        &self,
        options: KinshipOptions,
        modality: Option<ModalitySlot>,
    ) -> Result<KinshipPlan, CoreError> {
        Ok(KinshipPlan {
            index: SubjectIndex::live(self, modality)?,
            modality,
            options,
            wanted: BTreeSet::new(),
        })
    }

    /// Kinship of all pairs, from the positions of `region` on autosomes that have one alternative
    /// allele.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::IntegerOverflow`] for more than
    /// 2^30 subjects.
    pub fn kinship(&self, plan: &KinshipPlan, region: GwasRegion) -> Result<Kinship, CoreError> {
        let subjects = plan.index.subjects.len();
        if u32::try_from(subjects).map_or(true, |n| n >= 1 << 30) {
            return Err(CoreError::IntegerOverflow {
                context: "subjects of a kinship matrix (30 bits)",
            });
        }
        let ctx = self.query_context();
        let mut windows = self.gwas_windows(region);
        windows.retain(|w| ctx.manifest.contig_kind(w.contig) == ContigPloidyKind::Autosome);
        let limit = match plan.options.max_sites {
            0 => usize::MAX,
            limit => limit,
        };
        let mut levels: Vec<Level> = Vec::new();
        levels.resize_with(LEVELS, Level::default);
        let (mut usable_sites, mut kept, mut lowest) = (0_usize, 0_usize, 0_usize);
        let mut contigs = BTreeSet::new();
        map_windows_in_order(
            &windows,
            |&window| Ok((window.contig, self.kinship_sites(plan, region, window)?)),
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
            },
        )?;
        Ok(Kinship {
            chromosomes: contigs.len(),
            ..summarise(plan, &levels, usable_sites)
        })
    }

    fn kinship_sites(
        &self,
        plan: &KinshipPlan,
        region: GwasRegion,
        window: WindowId,
    ) -> Result<Vec<Site>, CoreError> {
        let request = RegionRequest {
            contig: window.contig,
            range: region.range(),
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: plan.modality,
            alleles: None,
        };
        let subjects = plan.index.subjects.len();
        let mut out: Vec<Site> = Vec::new();
        // The position before, and whether its only allele is the last of `out`.
        let mut before: Option<(u32, bool)> = None;
        self.leaving_tile_cache(window, || {
            for_each_site(
                self.query_context(),
                &plan.index,
                window,
                &request,
                |site| {
                    if let Some((pos, kept)) = &mut before
                        && *pos == site.pos
                    {
                        if std::mem::take(kept) {
                            out.pop();
                        }
                        return Ok(());
                    }
                    let found = Site::new(site, subjects, &plan.options);
                    before = Some((site.pos, found.is_some()));
                    out.extend(found);
                    Ok(())
                },
            )
        })?;
        Ok(out)
    }
}

impl Level {
    fn add(&mut self, site: Site, subjects: usize) {
        self.sites = self.sites.saturating_add(1);
        self.expected_ibs0 += site.expected_ibs0;
        if site.entries.len().saturating_mul(DENSE_FROM) < subjects {
            self.lists.push(site.entries);
        } else if site.has_missing {
            self.incomplete.push(&site.entries, subjects);
        } else {
            self.complete.push(&site.entries, subjects);
        }
    }
}

fn summarise(plan: &KinshipPlan, levels: &[Level], usable_sites: usize) -> Kinship {
    let n = plan.index.subjects.len();
    let sites: usize = levels.iter().map(|l| l.sites).sum();
    let blocks = n.div_ceil(SUBJECTS_PER_BLOCK);
    let lists = || levels.iter().flat_map(|l| &l.lists).map(Vec::as_slice);
    let mut blocks: Vec<Block> = Block::from_lists(lists(), blocks);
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
                let least = f64::from(het_i.min(het_j));
                // Sum of the squared differences of the dosages.
                let apart = f64::from(het_i) + f64::from(het_j) - 2.0 * f64::from(shared.het_het)
                    + 4.0 * f64::from(shared.ibs0);
                let kinship = 0.5 - apart / (4.0 * least);
                let wanted = || !plan.wanted.is_empty() && plan.wanted.contains(&(i, j));
                if kinship >= plan.options.min_kinship || wanted() {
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
        subjects: plan.index.subjects.clone(),
        called: missing.map(|m| all.saturating_sub(*m)).collect(),
        sites,
        usable_sites,
        chromosomes: 0,
        expected_ibs0: expected / u64_to_f64(u64::try_from(sites).unwrap_or(1)).max(1.0),
        pairs,
    }
}
