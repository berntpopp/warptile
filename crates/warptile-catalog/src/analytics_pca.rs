//! Principal components of the genotypes of a cohort, from passes over the store.
//!
//! The components are the leading eigenvectors of `X X' / M`, where `X` has the copies of `M` alleles,
//! less their mean and divided by the standard deviation expected from their frequency (Patterson,
//! Price and Reich 2006). A missing genotype counts as the mean. Neither `X` nor the matrix of all
//! pairs is ever held: a pass adds up `X (X' v)` for a block of vectors, some sites at a time.

use rayon::prelude::*;
use warptile_core::{AlleleUid, CoreError};

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::vectorised;
use crate::analytics_dense::single;
use crate::analytics_loco_memory::{as_u64, half_of_free_memory};
use crate::analytics_pca_basis::{Search, Wide, leading, people_per_part};
use crate::analytics_site_planes::{SitePlan, SitePlanes, transpose};
use crate::analytics_subset_sums::{COLUMNS, Row, SubsetSums, add_few};
use crate::engine::WarptileEngine;
use crate::ordered::map_few_in_order;

/// Memory for the genotypes of the sites that are multiplied together.
const BATCH_BYTES: u64 = 128 << 20;
/// Most groups of 64 such sites.
const MOST_GROUPS: u64 = 8;
/// Passes after which the search gives up.
const MOST_PASSES: usize = 200;

/// What to calculate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PcaOptions {
    /// Number of components.
    pub components: usize,
    /// Largest accepted error: the length of `A u - value u` as a part of `value`, where `A` is the
    /// matrix, `u` a component of length 1 and `value` its eigenvalue.
    pub tolerance: f64,
    /// Most bytes for genotypes that are kept from one pass to the next instead of being read again. Only
    /// as many are taken as there are genotypes, and at most a quarter of the free memory. The result
    /// does not depend on it.
    pub keep: u64,
}

/// What an allele adds to each component.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PcaLoadings {
    /// Number of alleles that the components were calculated from.
    pub count: usize,
    /// Those of them that a store can have.
    pub alleles: Vec<AlleleUid>,
    /// Frequency of each among the people of the components.
    pub frequencies: Vec<f64>,
    /// By allele, one value for each component. Those of a component have length 1.
    pub values: Vec<f64>,
    /// People that the components were calculated from.
    pub people: usize,
    /// Sum of all eigenvalues.
    pub total: f64,
    /// Of each component, as in [`Pca::eigenvalues`].
    pub eigenvalues: Vec<f64>,
}

/// Principal components of some people.
#[derive(Debug, Clone, PartialEq)]
pub struct Pca {
    /// By person, in the order of [`SitePlan::subjects`], one value for each component. Those of a
    /// component have length 1.
    pub scores: Vec<f64>,
    /// Eigenvalues of `X X' / M`, descending.
    pub eigenvalues: Vec<f64>,
    /// Sum of all eigenvalues.
    pub total: f64,
    /// Alleles used.
    pub alleles: usize,
    /// Passes over the genotypes.
    pub passes: usize,
    /// Largest error of a component, see [`PcaOptions::tolerance`].
    pub error: f64,
}

/// A window by its number, and how many of its sites to pass over.
type Place = (usize, usize);

/// A site with what its genotypes count.
pub(crate) struct Scaled {
    pub(crate) uid: AlleleUid,
    pub(crate) planes: SitePlanes,
    pub(crate) frequency: f64,
    /// Without a copy, with one and with two copies.
    pub(crate) values: [f64; 3],
}

impl Scaled {
    pub(crate) fn new(uid: AlleleUid, planes: SitePlanes, frequency: f64) -> Self {
        let deviation = (2.0 * frequency * (1.0 - frequency)).sqrt();
        Self {
            uid,
            planes,
            frequency,
            values: [0.0, 1.0, 2.0].map(|copies| 2.0_f64.mul_add(-frequency, copies) / deviation),
        }
    }

    /// Sum of the squares over the people.
    fn squares(&self) -> f64 {
        let [ones, twos, _] = self.planes.counts;
        let none = self.planes.called.saturating_sub(ones).saturating_sub(twos);
        let counts = [none, ones, twos].map(f64::from);
        let values = self.values.iter().zip(counts);
        values.map(|(x, count)| x * x * count).sum()
    }
}

/// What the genotypes of a site add to each column of a person.
#[derive(Clone, Copy, Default)]
pub(crate) struct Terms {
    /// For everybody.
    pub(crate) all: Wide,
    /// And in addition with one copy, with two and without a genotype.
    pub(crate) more: [Row; 3],
}

impl Terms {
    /// From the terms of people without a copy, with one, with two, and without a genotype.
    pub(crate) fn new([none, one, two, missing]: [Wide; 4]) -> Self {
        let more = |of: Wide| std::array::from_fn(|c| single(at(&of, c) - at(&none, c)));
        Self {
            all: none,
            more: [more(one), more(two), more(missing)],
        }
    }
}

pub(crate) fn at(row: &Wide, column: usize) -> f64 {
    row.get(column).copied().unwrap_or(0.0)
}

impl SitePlan {
    /// Sites that are multiplied together. It must not depend on the machine.
    fn batch(&self) -> usize {
        let group = self.bytes_per_site().saturating_mul(64).max(1);
        let groups = (BATCH_BYTES / group).clamp(1, MOST_GROUPS);
        usize::try_from(groups.saturating_mul(64)).unwrap_or(64)
    }

    /// Most alleles in a window.
    fn most_alleles(&self) -> usize {
        let windows = self.alleles.iter().flat_map(|all| all.values());
        windows
            .map(std::collections::BTreeSet::len)
            .max()
            .unwrap_or(0)
    }

    /// Refuses a calculation that needs `own` bytes besides the genotypes, if that is too much.
    /// Returns how many windows can be read ahead.
    pub(crate) fn check_memory(&self, own: u64) -> Result<usize, CoreError> {
        let free = half_of_free_memory();
        let batch = self.bytes_per_site().saturating_mul(as_u64(self.batch()));
        let window = self.most_alleles();
        let least = as_u64(window).saturating_mul(self.bytes_per_site());
        let needed = own.saturating_add(batch).saturating_add(least);
        if needed > free {
            let gigabytes =
                |bytes: u64| usize_to_f64(usize::try_from(bytes).unwrap_or(usize::MAX)) / 1e9;
            return Err(CoreError::Codec(format!(
                "principal components of {} people need {:.2} GB of memory, and half of what is free \
                 are {:.2} GB: ask for fewer components",
                self.subjects().len(),
                gigabytes(needed),
                gigabytes(free),
            )));
        }
        let left = free.saturating_sub(own).saturating_sub(batch);
        Ok(self.windows_ahead(left.min(free / 4), window))
    }
}

/// Products of the genotypes of some sites with vectors that have a value for each person.
/// `total` is the sum of the vectors.
fn site_products(sites: &[Scaled], vectors: &[Row], total: &Wide) -> Vec<Wide> {
    let size = people_per_part(vectors.len());
    let parts = vectors.par_chunks(size).enumerate();
    let parts = parts.map(|(nth, vectors)| {
        let first = nth.saturating_mul(size / 64);
        let mut sums = vec![[[0.0; COLUMNS]; 3]; sites.len()];
        vectorised(
            #[inline(always)]
            || {
                let mut subsets = SubsetSums::new();
                for (nth, people) in vectors.chunks(64).enumerate() {
                    subsets.set(people);
                    let nth = first.saturating_add(nth);
                    for (site, sums) in sites.iter().zip(&mut sums) {
                        let words = site.planes.split();
                        let words = words.map(|plane| plane.get(nth).copied().unwrap_or(0));
                        let ([one, two, missing], [to_one, to_two, to_missing]) = (words, sums);
                        subsets.add(one, to_one);
                        subsets.add(two, to_two);
                        add_few(people, missing, to_missing);
                    }
                }
            },
        );
        sums
    });
    // There are at most 64 parts.
    let parts: Vec<Vec<[Row; 3]>> = parts.collect();
    let sites = sites.par_iter().enumerate();
    let products = sites.map(|(nth, site)| {
        let mut sums = [[0.0; COLUMNS]; 3];
        for part in parts.iter().filter_map(|part| part.get(nth)) {
            for (to, row) in sums.iter_mut().zip(part) {
                for (to, x) in to.iter_mut().zip(row) {
                    *to += f64::from(*x);
                }
            }
        }
        let [none, one, two] = site.values;
        let [ones, twos, missing] = sums;
        std::array::from_fn(|c| {
            let called = at(total, c) - at(&ones, c) - at(&twos, c) - at(&missing, c);
            none * called + one * at(&ones, c) + two * at(&twos, c)
        })
    });
    products.collect()
}

/// Adds the terms of some sites to the columns of each person.
pub(crate) fn add_to_people(sites: &[Scaled], terms: &[Terms], people: &mut [Wide]) {
    let mut all = [0.0; COLUMNS];
    for terms in terms {
        for (all, x) in all.iter_mut().zip(&terms.all) {
            *all += x;
        }
    }
    // By 64 sites: sums for one copy and for two copies, and rows for a missing genotype.
    let groups: Vec<([SubsetSums; 2], Vec<Row>)> = terms
        .par_chunks(64)
        .map(|terms| {
            let rows = |nth: usize| -> Vec<Row> {
                let rows = terms.iter().filter_map(|t| t.more.get(nth).copied());
                rows.collect()
            };
            let sums = [0, 1].map(|nth| {
                let mut sums = SubsetSums::new();
                sums.set(&rows(nth));
                sums
            });
            (sums, rows(2))
        })
        .collect();
    let size = people_per_part(people.len()).min(1_024);
    let parts = people.par_chunks_mut(size).enumerate();
    parts.for_each(|(nth, people)| {
        let first = nth.saturating_mul(size / 64);
        let mut sums = vec![[0.0; COLUMNS]; people.len()];
        for ((subsets, missing), sites) in groups.iter().zip(sites.chunks(64)) {
            vectorised(
                #[inline(always)]
                || {
                    for (word, sums) in sums.chunks_mut(64).enumerate() {
                        let word = first.saturating_add(word);
                        let mut planes = [[0_u64; 64]; 3];
                        for (nth, site) in sites.iter().enumerate() {
                            for (plane, words) in planes.iter_mut().zip(site.planes.split()) {
                                if let (Some(to), Some(word)) =
                                    (plane.get_mut(nth), words.get(word))
                                {
                                    *to = *word;
                                }
                            }
                        }
                        planes.iter_mut().for_each(transpose);
                        let [ones, twos, without] = &planes;
                        let words = ones.iter().zip(twos).zip(without);
                        let [of_one, of_two] = subsets;
                        for (sum, ((one, two), without)) in sums.iter_mut().zip(words) {
                            of_one.add(*one, sum);
                            of_two.add(*two, sum);
                            add_few(missing, *without, sum);
                        }
                    }
                },
            );
        }
        for (person, sums) in people.iter_mut().zip(sums) {
            for ((to, x), all) in person.iter_mut().zip(sums).zip(all) {
                *to += f64::from(x) + all;
            }
        }
    });
}

fn sum_of(vectors: &[Row]) -> Wide {
    let mut total = [0.0; COLUMNS];
    for row in vectors {
        for (to, x) in total.iter_mut().zip(row) {
            *to += f64::from(*x);
        }
    }
    total
}

impl WarptileEngine {
    /// Calls `visit` with the alleles of `plan` from `start` on in the order of the store, some at a time,
    /// and with the place after them. `frequency` gives the one that an allele is scaled with, if the
    /// allele is wanted.
    pub(crate) fn scaled_sites(
        &self,
        plan: &SitePlan,
        ahead: usize,
        start: Place,
        frequency: impl Fn(&AlleleUid, &SitePlanes) -> Option<f64> + Sync,
        mut visit: impl FnMut(Vec<Scaled>, Place) + Send,
    ) -> Result<(), CoreError> {
        let people = plan.subjects().len();
        let batch = plan.batch();
        let mut waiting: Vec<Scaled> = Vec::with_capacity(batch);
        let windows = self.common_windows(plan)?;
        let (mut nth, mut skip) = start;
        map_few_in_order(
            windows.get(nth..).unwrap_or_default(),
            ahead,
            |&window| {
                self.common_sites(plan, window, |site| {
                    let uid = site.uid?;
                    let planes = SitePlanes::new(site, people);
                    let frequency = frequency(&uid, &planes)?;
                    Some(Scaled::new(uid, planes, frequency))
                })
            },
            |sites| {
                let all = sites.len();
                let sites = sites
                    .into_iter()
                    .enumerate()
                    .skip(std::mem::take(&mut skip));
                for (before, site) in sites {
                    waiting.push(site);
                    if waiting.len() == batch {
                        let used = before.saturating_add(1);
                        let is_done = used == all;
                        let next = (
                            nth.saturating_add(usize::from(is_done)),
                            if is_done { 0 } else { used },
                        );
                        let full = std::mem::replace(&mut waiting, Vec::with_capacity(batch));
                        visit(full, next);
                    }
                }
                nth = nth.saturating_add(1);
                Ok(())
            },
        )?;
        if !waiting.is_empty() {
            visit(waiting, (windows.len(), 0));
        }
        Ok(())
    }

    /// The leading principal components of the people of `plan`, from its alleles.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are too few people, alleles or components, if they are not
    /// found, or if there is too little memory, and storage and decoding errors.
    pub fn pca(&self, plan: &SitePlan, options: PcaOptions) -> Result<Pca, CoreError> {
        let people = plan.subjects().len();
        let search = Search {
            people,
            components: options.components,
            tolerance: options.tolerance,
            most_products: MOST_PASSES,
        };
        if options.components == 0 || options.components >= people {
            return Err(CoreError::Codec(format!(
                "{people} people have at most {} components, and {} are asked for",
                people.saturating_sub(1),
                options.components
            )));
        }
        // The space, a block in single and three in double precision, and the result.
        let numbers = search.dimensions().saturating_mul(4);
        let numbers = numbers.saturating_add(COLUMNS.saturating_mul(4 + 3 * 8));
        let numbers = numbers.saturating_add(options.components.saturating_mul(8));
        let own = as_u64(people).saturating_mul(as_u64(numbers));
        let genotypes = as_u64(plan.count_alleles()).saturating_mul(plan.bytes_per_site());
        let free = half_of_free_memory().saturating_sub(own);
        let mut keep = options.keep.min(genotypes).min(free / 2);
        let ahead = plan.check_memory(own.saturating_add(keep)).or_else(|_| {
            keep = 0;
            plan.check_memory(own)
        })?;
        // The first batches, and what is left to read in each pass.
        let mut kept: Vec<Vec<Scaled>> = Vec::new();
        let (mut start, mut room) = ((0, 0), keep);
        let (mut alleles, mut total) = (0_usize, 0.0);
        let found = leading(search, |vectors| {
            let sum = sum_of(vectors);
            let mut out = vec![[0.0; COLUMNS]; people];
            (alleles, total) = (0, 0.0);
            let mut add = |sites: &[Scaled]| {
                alleles = alleles.saturating_add(sites.len());
                total += sites.iter().map(Scaled::squares).sum::<f64>();
                let products = site_products(sites, vectors, &sum);
                let terms = sites.iter().zip(&products).map(|(site, row)| {
                    let [none, one, two] = site.values.map(|value| row.map(|x| x * value));
                    Terms::new([none, one, two, [0.0; COLUMNS]])
                });
                add_to_people(sites, &terms.collect::<Vec<Terms>>(), &mut out);
            };
            for sites in &kept {
                add(sites);
            }
            let from = start;
            self.scaled_sites(plan, ahead, from, own_frequency, |sites, next| {
                add(&sites);
                let bytes = plan.bytes_per_site().saturating_mul(as_u64(sites.len()));
                if let Some(left) = room.checked_sub(bytes) {
                    (start, room) = (next, left);
                    kept.push(sites);
                } else {
                    room = 0;
                }
            })?;
            room = 0;
            if alleles == 0 {
                return Err(CoreError::Codec(
                    "none of the alleles varies among the people of the components".to_owned(),
                ));
            }
            let by = usize_to_f64(alleles);
            out.par_iter_mut()
                .for_each(|row| row.iter_mut().for_each(|x| *x /= by));
            Ok(out)
        })?;
        let mut scores = found.vectors;
        point_up(&mut scores, options.components);
        Ok(Pca {
            scores,
            eigenvalues: found.values,
            total: total / usize_to_f64(alleles),
            alleles,
            passes: found.products,
            error: found.residual,
        })
    }

    /// The loadings of `pca`, which has to be of the same `plan`.
    ///
    /// # Errors
    /// Returns storage and decoding errors, and [`CoreError::Codec`] if there is too little memory.
    pub fn pca_loadings(&self, plan: &SitePlan, pca: &Pca) -> Result<PcaLoadings, CoreError> {
        let width = pca.eigenvalues.len();
        let blocks: Vec<Vec<Row>> = (0..width)
            .step_by(COLUMNS)
            .map(|first| {
                let rows = pca.scores.chunks_exact(width);
                let row = |row: &[f64]| {
                    let mut out = [0.0; COLUMNS];
                    for (to, x) in out.iter_mut().zip(row.iter().skip(first)) {
                        *to = single(*x);
                    }
                    out
                };
                rows.map(row).collect()
            })
            .collect();
        let bytes = as_u64(plan.subjects().len()).saturating_mul(64);
        let ahead = plan.check_memory(bytes.saturating_mul(as_u64(blocks.len())))?;
        let sums: Vec<Wide> = blocks.iter().map(|block| sum_of(block)).collect();
        let lengths = pca.eigenvalues.iter();
        let lengths: Vec<f64> = lengths
            .map(|value| (value * usize_to_f64(pca.alleles)).sqrt())
            .collect();
        let mut out = PcaLoadings {
            count: pca.alleles,
            people: plan.subjects().len(),
            total: pca.total,
            eigenvalues: pca.eigenvalues.clone(),
            ..PcaLoadings::default()
        };
        self.scaled_sites(plan, ahead, (0, 0), own_frequency, |sites, _| {
            let products: Vec<Vec<Wide>> = blocks
                .iter()
                .zip(&sums)
                .map(|(block, sum)| site_products(&sites, block, sum))
                .collect();
            for (nth, site) in sites.iter().enumerate() {
                out.alleles.push(site.uid);
                out.frequencies.push(site.frequency);
                let row = products.iter().filter_map(|block| block.get(nth)).flatten();
                out.values
                    .extend(row.zip(&lengths).map(|(x, length)| x / length));
            }
        })?;
        Ok(out)
    }
}

/// Frequency of an allele that varies among the people.
fn own_frequency(_: &AlleleUid, planes: &SitePlanes) -> Option<f64> {
    let frequency = planes.frequency;
    (frequency > 0.0 && frequency < 1.0).then_some(frequency)
}

/// Chooses the sign of each component so that its value furthest from 0 is above it.
fn point_up(scores: &mut [f64], width: usize) {
    for component in 0..width {
        let own = scores.iter().skip(component).step_by(width);
        let furthest = own.fold(0.0_f64, |a, x| if x.abs() > a.abs() { *x } else { a });
        if furthest < 0.0 {
            let own = scores.iter_mut().skip(component).step_by(width);
            own.for_each(|x| *x = -*x);
        }
    }
}
