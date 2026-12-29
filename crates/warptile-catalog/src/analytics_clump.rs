//! Groups associated alleles by linkage disequilibrium, so that each signal is listed once.
//!
//! The rule is that of `plink2 --clump --clump-unphased`, see `docs/spec/ld-pruning.md`.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use rayon::prelude::*;
use warptile_core::{AlleleUid, ContigId, CoreError};

use crate::analytics_blocks::vectorised;
use crate::analytics_loco_memory::half_of_free_memory;
use crate::analytics_prune::{Correlated, SITES_PER_WINDOW, too_long};
use crate::analytics_site_planes::{AllelesByWindow, SitePlan, SitePlanes, allele_window};
use crate::engine::WarptileEngine;
use crate::facts::allele_linear_locus;
use crate::ordered::map_few_in_order;

/// Which alleles make a group.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClumpRule {
    /// Largest p-value of the allele that a group is named after.
    pub index_p: f64,
    /// The others are less than this away from it.
    pub bases: u32,
    /// And their squared correlation with it is above this.
    pub min_r2: f64,
}

/// An associated allele with others that it may explain.
#[derive(Debug, Clone, PartialEq)]
pub struct Clump {
    /// The allele with the smallest p-value.
    pub index: AlleleUid,
    /// The others in the order of the store.
    pub members: Vec<AlleleUid>,
}

/// Alleles near the last one that was read.
#[derive(Default)]
struct Near {
    contig: Option<ContigId>,
    sites: VecDeque<(u32, usize, Correlated)>,
}

impl WarptileEngine {
    /// Groups the alleles of `p_values`, which `plan` has to have. Returns the groups by ascending p-value
    /// and the number of alleles that were found on autosomes.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::Codec`] if the alleles within the
    /// distance need more than half of the free memory.
    pub fn clump(
        &self,
        mut plan: SitePlan,
        p_values: &BTreeMap<AlleleUid, f64>,
        rule: &ClumpRule,
    ) -> Result<(Vec<Clump>, usize), CoreError> {
        let alleles = self.alleles_read(&plan)?;
        plan.keep_alleles(near_an_index(p_values, rule));
        let plan = &plan;
        let people = plan.subjects().len();
        let memory = half_of_free_memory();
        let ahead = plan.windows_ahead(memory / 4, SITES_PER_WINDOW);
        let mut found: Vec<(AlleleUid, f64)> = Vec::new();
        // For each allele, those that belong to it if it names a group.
        let mut linked: Vec<Vec<usize>> = Vec::new();
        let mut near = Near::default();
        let windows = self.common_windows(plan)?;
        map_few_in_order(
            &windows,
            ahead,
            |&window| {
                let sites = self.common_sites(plan, window, |site| {
                    let planes = SitePlanes::new(site, people);
                    Some((site.pos, site.uid?, Correlated::from(&planes)))
                });
                Ok((window.contig, sites?))
            },
            |(contig, sites)| {
                if near.contig != Some(contig) {
                    near.sites.clear();
                    near.contig = Some(contig);
                }
                for (pos, uid, site) in sites {
                    let Some(&p) = p_values.get(&uid) else {
                        continue;
                    };
                    let is_near = |start: u32| pos.saturating_sub(start) < rule.bases;
                    while near
                        .sites
                        .front()
                        .is_some_and(|(start, ..)| !is_near(*start))
                    {
                        near.sites.pop_front();
                    }
                    let is_index = p <= rule.index_p;
                    let is_linked = |other: usize| {
                        is_index || found.get(other).is_some_and(|(_, p)| *p <= rule.index_p)
                    };
                    let others: Vec<usize> = if near.sites.len() >= 32 {
                        near.sites
                            .par_iter()
                            .filter(|(_, other, _)| is_linked(*other))
                            .filter(|(.., other)| site.is_above(other, rule.min_r2))
                            .map(|(_, other, _)| *other)
                            .collect()
                    } else {
                        vectorised(
                            #[inline(always)]
                            || {
                                near.sites
                                    .iter()
                                    .filter(|(_, other, _)| is_linked(*other))
                                    .filter(|(.., other)| site.is_above_inner(other, rule.min_r2))
                                    .map(|(_, other, _)| *other)
                                    .collect()
                            },
                        )
                    };
                    let own = found.len();
                    for other in &others {
                        if let Some(linked) = linked.get_mut(*other) {
                            linked.push(own);
                        }
                    }
                    found.push((uid, p));
                    linked.push(others);
                    near.sites.push_back((pos, own, site));
                }
                let held: u64 = near.sites.iter().map(|(.., site)| site.bytes()).sum();
                if held > memory / 2 {
                    return Err(too_long(near.sites.len(), people, held));
                }
                Ok(())
            },
        )?;
        Ok((group(&found, &linked, rule.index_p), alleles))
    }
}

/// The alleles that can name a group, and those close to one of them. No others are in a group.
fn near_an_index(p_values: &BTreeMap<AlleleUid, f64>, rule: &ClumpRule) -> AllelesByWindow {
    let place = |uid| allele_linear_locus(uid).map(|(contig, pos, _)| (contig, pos));
    let indices = p_values.iter().filter(|(_, p)| **p <= rule.index_p);
    let indices: BTreeSet<(ContigId, u32)> = indices.filter_map(|(uid, _)| place(uid)).collect();
    let span = rule.bases.saturating_sub(1);
    let mut out = AllelesByWindow::new();
    for uid in p_values.keys() {
        let (Some((contig, pos)), Some(window)) = (place(uid), allele_window(uid)) else {
            continue;
        };
        // Members must be strictly less than `rule.bases` away (`|pos - index| <= bases - 1`).
        let around = pos.saturating_sub(span)..=pos.saturating_add(span);
        let mut near = indices.range((contig, *around.start())..=(contig, *around.end()));
        if near.next().is_some() {
            out.entry(window).or_default().insert(*uid);
        }
    }
    out
}

/// Each allele, by ascending p-value, takes those linked to it that no other has taken.
fn group(found: &[(AlleleUid, f64)], linked: &[Vec<usize>], index_p: f64) -> Vec<Clump> {
    let mut order: Vec<(usize, &(AlleleUid, f64))> = found.iter().enumerate().collect();
    order.retain(|(_, (_, p))| *p <= index_p);
    order.sort_by(|(_, (_, a)), (_, (_, b))| a.total_cmp(b));
    let mut taken = vec![false; found.len()];
    let mut take = |nth: usize| {
        let taken = taken.get_mut(nth);
        taken.is_some_and(|taken| !std::mem::replace(taken, true))
    };
    let mut out = Vec::new();
    for (nth, (index, _)) in order {
        if !take(nth) {
            continue;
        }
        let members = linked.get(nth).into_iter().flatten();
        let members = members.filter(|other| take(**other));
        let members = members.filter_map(|other| found.get(*other));
        out.push(Clump {
            index: *index,
            members: members.map(|(uid, _)| *uid).collect(),
        });
    }
    out
}
