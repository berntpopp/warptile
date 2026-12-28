//! Runs of homozygosity (ROH) of many persons in one pass, as segments that a person inherited twice
//! from one ancestor.
//!
//! A hidden Markov model with two states: in the usual one the two copies of a site are independent, in
//! the other they are the same. Both allow the same genotype errors.

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::bits::numbers;
use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, PrecedenceOrder,
    SexKaryotype, VariantClass, WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_depth::DepthFilter;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use crate::engine::WarptileEngine;
use crate::hmm::{Chain, Evidence, Run, Steps};
use crate::ordered::map_in_order;
use crate::query::QueryContext;
use crate::query_window::RegionRequest;

/// Persons in one pass, which bounds the memory.
const PERSONS_AT_ONCE: usize = 1 << 14;
/// Persons whose chains a thread extends together.
const PERSONS_PER_TASK: usize = 128;

/// Parameters of the hidden Markov model and of the segments to report.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RohParams {
    /// Runs that begin per base pair outside of runs (default: `5e-9`).
    pub begin_per_bp: f64,
    /// Runs that end per base pair in a run, one by their mean length (default: `1e-7`).
    pub end_per_bp: f64,
    /// Probability of a wrong genotype (default: `2e-3`).
    pub default_error_rate: f64,
    /// Lowest number of sites of a segment (default: `10`).
    pub min_sites: usize,
    /// Lowest length of a segment in base pairs (default: `100_000`).
    pub min_length_bp: u32,
    /// Segments end where a person has no genotype for more base pairs, as at centromeres
    /// (default: `3_000_000`).
    pub max_gap_bp: u32,
    /// Positions where all alleles but the most frequent one are rarer are left out (default: `0.01`).
    pub min_af: f64,
    /// Frequency of the alternate alleles to use instead of those of the store. All positions with an
    /// alternate allele are then used.
    pub fixed_af: Option<f64>,
}

impl Default for RohParams {
    fn default() -> Self {
        Self {
            begin_per_bp: 5e-9,
            end_per_bp: 1e-7,
            default_error_rate: 2e-3,
            min_sites: 10,
            min_length_bp: 100_000,
            max_gap_bp: 3_000_000,
            min_af: 0.01,
            fixed_af: None,
        }
    }
}

/// One run of homozygosity.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RohSegment {
    /// Contig.
    pub contig: ContigId,
    /// Inclusive 0-based start coordinate (first site in the segment).
    pub start_0based: u32,
    /// Exclusive 0-based end coordinate (`last_site_pos + 1`).
    pub end_0based_excl: u32,
    /// Segment length in base pairs (`end_0based_excl - start_0based`).
    pub length_bp: u32,
    /// Number of sites with a genotype of two copies.
    pub site_count: usize,
    /// Number of them that are homozygous for an alternate allele.
    pub hom_alt_count: usize,
    /// Number of heterozygous ones, by genotype errors or new mutations.
    pub het_count: usize,
    /// How much more likely the genotypes are in a run of homozygosity than outside, as
    /// `10 * log10(ratio)`.
    pub phred_quality: f64,
}

/// What to look at in [`WarptileEngine::call_roh`].
#[derive(Default)]
pub struct RohRequest<'a> {
    /// The persons.
    pub subjects: Vec<GlobalSubjectId>,
    /// Region.
    pub region: GwasRegion,
    /// Only these alleles, by window.
    pub alleles: Option<&'a BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
    /// Treats genotypes without enough reads as missing.
    pub depth: Option<DepthFilter>,
}

fn validate_roh_params(params: &RohParams) -> Result<(), CoreError> {
    let error = |what: &str| Err(CoreError::Codec(format!("invalid ROH {what}")));
    let is_inside = |value: f64, end: f64| value > 0.0 && value < end;
    if !is_inside(params.begin_per_bp, 1.0) || !is_inside(params.end_per_bp, 1.0) {
        return error("begin_per_bp and end_per_bp: must lie in (0, 1)");
    }
    if !is_inside(params.default_error_rate, 0.5) {
        return error("default_error_rate: must lie in (0, 0.5)");
    }
    if !(0.0..=0.5).contains(&params.min_af) {
        return error("min_af: must lie in [0, 0.5]");
    }
    if params.fixed_af.is_some_and(|af| !is_inside(af, 1.0)) {
        return error("fixed_af: must lie in (0, 1)");
    }
    Ok(())
}

/// Genotype of a person at a position: 0 without an alternate allele, 1 with two different ones, and
/// from 2 on with two copies of an alternate allele.
type Class = u8;
/// No genotype of two copies.
const UNUSABLE: Class = Class::MAX;
const HETEROZYGOUS: Class = 1;

/// Genotypes of all persons at a position.
struct Position {
    pos: u32,
    /// By [`Class`], logarithms of the probabilities outside and inside a run of homozygosity.
    logs: Vec<[f64; 2]>,
    classes: Vec<Class>,
}

/// Per-alternate counts collected at one genomic position.
#[derive(Clone, Copy)]
struct AltCounts {
    ac: u64,
    called: u64,
}

/// Collects the alleles of a position, which come one after the other.
struct Collector<'a> {
    params: &'a RohParams,
    persons: usize,
    /// Copies of a locus in all persons of the store.
    copies_in_store: u64,
    /// Persons who have one copy of X as far as is known, for positions outside the pseudoautosomal
    /// regions.
    without_two_x: &'a [u32],
    pos: u32,
    /// Per-alternate counts at `pos`.
    alleles: Vec<AltCounts>,
    /// Position-wide called non-star allele copies at `pos`.
    pos_called: u64,
    /// Sum of carrier counts (`with_copies`) across all alternate alleles at `pos`.
    sum_with_copies: u64,
    /// Whether `pos` lies on non-PAR `chrX`.
    pos_has_one_x: bool,
    /// Whether persons without an alternate allele have no genotype, as in a store of files that
    /// list only the variants of a person. Decided in `finish()` across all ALTs at `pos`.
    has_carriers_only: bool,
    classes: Vec<Class>,
    out: Vec<Position>,
}

impl Collector<'_> {
    fn set(&mut self, persons: &[u32], class: Class) {
        for person in persons {
            let slot = usize::try_from(*person).ok();
            if let Some(slot) = slot.and_then(|person| self.classes.get_mut(person)) {
                *slot = class;
            }
        }
    }

    /// One person with one or two copies of the allele whose homozygous class is `hom`.
    fn carry(&mut self, person: u32, hom: Option<Class>) {
        let slot = usize::try_from(person).ok();
        let slot = slot.and_then(|person| self.classes.get_mut(person));
        if let Some(slot) = slot.filter(|slot| **slot != UNUSABLE) {
            *slot = match (*slot, hom) {
                (0, Some(class)) => class,
                (existing, Some(class)) if existing == class => class,
                _ => HETEROZYGOUS,
            };
        }
    }

    fn add(&mut self, site: &SiteGenotypes, has_one_x: bool) {
        if site.pos != self.pos || self.alleles.is_empty() {
            self.finish();
            self.pos = site.pos;
            self.pos_has_one_x = has_one_x;
            self.pos_called = 0;
            self.sum_with_copies = 0;
            self.classes.clear();
            self.classes.resize(self.persons, 0);
            if has_one_x {
                self.set(self.without_two_x, UNUSABLE);
            }
        }
        let called = site.an.saturating_sub(site.star_ac);
        self.pos_called = self.pos_called.max(called);
        self.sum_with_copies = self.sum_with_copies.saturating_add(site.with_copies);
        self.alleles.push(AltCounts {
            ac: site.ac,
            called,
        });
        for list in [&site.missing, &site.absent, &site.haploid, &site.star] {
            self.set(list, UNUSABLE);
        }
        // Too many alleles for the numbers are found in `finish`.
        let hom = Class::try_from(self.alleles.len().saturating_add(1)).unwrap_or(UNUSABLE);
        for (person, copies) in &site.carriers {
            self.carry(*person, (*copies == 2).then_some(hom));
        }
        for (plane, hom) in site.planes.iter().zip([None, Some(hom)]) {
            for person in numbers(plane) {
                self.carry(person, hom);
            }
        }
    }

    /// Adds the position, if it says anything.
    fn finish(&mut self) {
        let alleles = std::mem::take(&mut self.alleles);
        let pos_called = std::mem::take(&mut self.pos_called);
        let sum_with_copies = std::mem::take(&mut self.sum_with_copies);
        let has_one_x = std::mem::take(&mut self.pos_has_one_x);
        if alleles.is_empty() {
            return;
        }
        // Per `docs/spec/roh.md`: carriers-only correction applies to single-ALT autosomal/PAR
        // positions where `AN < copies_in_store` and `AN <= 2 * carriers`.
        self.has_carriers_only = alleles.len() == 1
            && !has_one_x
            && pos_called < self.copies_in_store
            && pos_called <= sum_with_copies.saturating_mul(2);
        let mut frequencies: Vec<f64> = alleles
            .into_iter()
            .map(|alt| {
                let p = if alt.called == 0 {
                    0.0
                } else {
                    u64_to_f64(alt.ac) / u64_to_f64(alt.called)
                };
                if self.has_carriers_only && self.params.fixed_af.is_none() {
                    if p > 0.0 {
                        (2.0 - p.recip()).max(0.0)
                    } else {
                        0.0
                    }
                } else {
                    p
                }
            })
            .collect();
        // Alleles on lines of their own can have genotypes of other persons, so that their parts add up to
        // more than 1. The probability to be heterozygous must not be negative.
        let above = frequencies.iter().sum::<f64>().max(1.0);
        for p in &mut frequencies {
            *p /= above;
        }
        let sum: f64 = frequencies.iter().sum();
        let largest = frequencies.iter().fold(1.0 - sum, |a, b| a.max(*b));
        let is_rare = self.params.fixed_af.is_none() && 1.0 - largest < self.params.min_af;
        if sum <= 0.0 || is_rare || frequencies.len() >= usize::from(UNUSABLE - 2) {
            return;
        }
        if let Some(fixed) = self.params.fixed_af {
            for p in &mut frequencies {
                *p *= fixed / sum;
            }
        }
        let reference = (1.0 - frequencies.iter().sum::<f64>()).max(0.0);
        let same = |p: f64| [p * p, p];
        let all = frequencies
            .iter()
            .fold(reference * reference, |s, p| p.mul_add(*p, s));
        let probabilities = [same(reference), [1.0 - all, 0.0]].into_iter();
        let probabilities = probabilities.chain(frequencies.iter().map(|p| same(*p)));
        let error = self.params.default_error_rate;
        let with_errors = |p: f64| (1.0 - error).mul_add(p, error / 2.0 * (1.0 - p));
        // Where only carriers have a genotype, how probable it is to be one says nothing of a person.
        let is_seen = if self.has_carriers_only {
            same(reference).map(|p| 1.0 - with_errors(p))
        } else {
            [1.0; 2]
        };
        let logs = probabilities.map(|[outside, inside]| {
            let [seen_outside, seen_inside] = is_seen;
            [
                (with_errors(outside) / seen_outside).ln(),
                (with_errors(inside) / seen_inside).ln(),
            ]
        });
        self.out.push(Position {
            pos: self.pos,
            logs: logs.collect(),
            classes: std::mem::take(&mut self.classes),
        });
    }
}

/// The usable positions of a window.
fn read_window(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    request: &RohRequest<'_>,
    params: &RohParams,
    without_two_x: &[u32],
    copies_in_store: u64,
) -> Result<Vec<Position>, CoreError> {
    let alleles = request.alleles.map(|all| all.get(&window));
    if alleles == Some(None) {
        return Ok(Vec::new());
    }
    let region = RegionRequest {
        contig: window.contig,
        range: request.region.range(),
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: None,
        alleles: alleles.flatten(),
    };
    let mut collector = Collector {
        params,
        persons: index.subjects.len(),
        copies_in_store,
        without_two_x,
        pos: 0,
        alleles: Vec::new(),
        pos_called: 0,
        sum_with_copies: 0,
        pos_has_one_x: false,
        has_carriers_only: false,
        classes: Vec::new(),
        out: Vec::new(),
    };
    let is_x = ctx.manifest.contig_kind(window.contig) == ContigPloidyKind::ChrX;
    for_each_site(ctx, index, window, &region, |site| {
        if site.uid.is_some() {
            collector.add(site, is_x && !ctx.in_par(window.contig, site.pos));
        }
        Ok(())
    })?;
    collector.finish();
    Ok(collector.out)
}

impl WarptileEngine {
    /// Runs of homozygosity of one person in a region, see [`WarptileEngine::call_roh`].
    ///
    /// # Errors
    /// As [`WarptileEngine::call_roh`].
    pub fn call_roh_subject(
        &self,
        subject: GlobalSubjectId,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        params: &RohParams,
    ) -> Result<Vec<RohSegment>, CoreError> {
        let request = RohRequest {
            subjects: vec![subject],
            region: GwasRegion {
                contig: Some(contig),
                start_0based: Some(start_0based),
                end_0based_excl: Some(end_0based_excl),
            },
            ..RohRequest::default()
        };
        let calls = self.call_roh(&request, params)?;
        Ok(calls
            .into_iter()
            .flat_map(|(_, segments)| segments)
            .collect())
    }

    /// Runs of homozygosity of each person on the autosomes and `chrX`, where persons who are not known
    /// to have two copies are left out outside the pseudoautosomal regions. Persons ascend, and so do
    /// their segments.
    ///
    /// The frequencies of alleles are those of the whole store unless `params` has one.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for invalid [`RohParams`], [`CoreError::IntegerOverflow`] if a
    /// person cannot map to a stripe, or `.wtl` storage or decoding errors.
    pub fn call_roh(
        &self,
        request: &RohRequest<'_>,
        params: &RohParams,
    ) -> Result<Vec<(GlobalSubjectId, Vec<RohSegment>)>, CoreError> {
        validate_roh_params(params)?;
        let mut subjects = request.subjects.clone();
        subjects.sort_unstable();
        subjects.dedup();
        let mut out = Vec::new();
        for subjects in subjects.chunks(PERSONS_AT_ONCE) {
            let segments = self.roh_of(subjects, request, params)?;
            out.extend(subjects.iter().copied().zip(segments));
        }
        Ok(out)
    }

    fn roh_of(
        &self,
        subjects: &[GlobalSubjectId],
        request: &RohRequest<'_>,
        params: &RohParams,
    ) -> Result<Vec<Vec<RohSegment>>, CoreError> {
        let mut index = SubjectIndex::new(subjects.to_vec())?;
        index.accept_planes();
        if let Some(depth) = &request.depth {
            index.require_depth(depth.clone());
        }
        let mut without_two_x = Vec::new();
        for (subject, nth) in subjects.iter().zip(0_u32..) {
            let karyotype = self.subject_karyotype(*subject)?;
            if !matches!(karyotype, SexKaryotype::XX | SexKaryotype::XXY) {
                without_two_x.push(nth);
            }
        }
        let live = u64::try_from(self.live_subjects(None)?.len()).unwrap_or(u64::MAX);
        let copies_in_store = live.saturating_mul(2);
        let ctx = self.query_context();
        let mut out = vec![Vec::new(); subjects.len()];
        let windows = self.gwas_windows(request.region);
        for windows in windows.chunk_by(|a, b| a.contig == b.contig) {
            let Some(contig) = windows.first().map(|window| window.contig) else {
                continue;
            };
            let kind = ctx.manifest.contig_kind(contig);
            if !matches!(kind, ContigPloidyKind::Autosome | ContigPloidyKind::ChrX) {
                continue;
            }
            let mut chains = vec![Chain::new(); subjects.len()];
            map_in_order(
                windows,
                |&window| {
                    self.leaving_tile_cache(window, || {
                        let without_two_x = &without_two_x;
                        read_window(
                            ctx,
                            &index,
                            window,
                            request,
                            params,
                            without_two_x,
                            copies_in_store,
                        )
                    })
                },
                |positions| {
                    extend(&mut chains, &mut out, &positions, contig, params);
                    Ok::<(), CoreError>(())
                },
            )?;
            for (chain, out) in chains.iter_mut().zip(&mut out) {
                chain.finish(|_, run| out.extend(segment(contig, run, params)));
            }
        }
        Ok(out)
    }
}

/// Counts of a run: sites, homozygous for an alternate allele, heterozygous.
type RohChain = Chain<2, 3>;

fn extend(
    chains: &mut [RohChain],
    out: &mut [Vec<RohSegment>],
    positions: &[Position],
    contig: ContigId,
    params: &RohParams,
) {
    let (begin, end) = (params.begin_per_bp, params.end_per_bp);
    let start = [end, begin].map(|rate| (rate / (begin + end)).ln());
    let rates = [[0.0, begin], [end, 0.0]];
    let tasks = chains.par_chunks_mut(PERSONS_PER_TASK);
    let tasks = tasks.zip(out.par_chunks_mut(PERSONS_PER_TASK)).enumerate();
    tasks.for_each(|(task, (chains, out))| {
        let mut steps = Steps::new(rates);
        let first = task.saturating_mul(PERSONS_PER_TASK);
        for position in positions {
            let classes = position.classes.iter().skip(first);
            for ((chain, out), class) in chains.iter_mut().zip(out.iter_mut()).zip(classes) {
                // There are no logarithms for `UNUSABLE`.
                let Some(logs) = position.logs.get(usize::from(*class)) else {
                    continue;
                };
                if chain.has_gap(position.pos, params.max_gap_bp) {
                    chain.finish(|_, run| out.extend(segment(contig, run, params)));
                }
                let counts = [
                    1,
                    (*class > HETEROZYGOUS).into(),
                    (*class == HETEROZYGOUS).into(),
                ];
                let site = Evidence {
                    pos: position.pos,
                    logs,
                    counts,
                };
                chain.add(&site, &mut steps, &start);
            }
        }
    });
}

/// The run as a segment, unless it is too short.
fn segment(contig: ContigId, run: &Run<3>, params: &RohParams) -> Option<RohSegment> {
    let end = run.last.saturating_add(1);
    let length = end.saturating_sub(run.first);
    let [sites, hom_alt, het] = run.counts.map(|n| usize::try_from(n).unwrap_or(usize::MAX));
    (sites >= params.min_sites && length >= params.min_length_bp).then(|| RohSegment {
        contig,
        start_0based: run.first,
        end_0based_excl: end,
        length_bp: length,
        site_count: sites,
        hom_alt_count: hom_alt,
        het_count: het,
        phred_quality: run.phred(),
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    fn collector(params: &RohParams, persons: usize, copies_in_store: u64) -> Collector<'_> {
        Collector {
            params,
            persons,
            copies_in_store,
            without_two_x: &[],
            pos: 0,
            alleles: Vec::new(),
            pos_called: 0,
            sum_with_copies: 0,
            pos_has_one_x: false,
            has_carriers_only: false,
            classes: Vec::new(),
            out: Vec::new(),
        }
    }

    #[test]
    fn multiallelic_hom_call_does_not_overwrite_heterozygous() {
        let params = RohParams {
            min_af: 0.01,
            ..RohParams::default()
        };
        let mut c = collector(&params, 6, 200);
        let alt1 = SiteGenotypes {
            pos: 500,
            ac: 3,
            an: 12,
            with_copies: 2,
            carriers: vec![(0, 1), (1, 2)],
            ..SiteGenotypes::default()
        };
        // Person 0 has a hom call on ALT2 (must NOT overwrite HETEROZYGOUS from ALT1).
        let alt2 = SiteGenotypes {
            pos: 500,
            ac: 4,
            an: 12,
            with_copies: 3,
            carriers: vec![(0, 2), (1, 1), (2, 1)],
            ..SiteGenotypes::default()
        };
        c.add(&alt1, false);
        c.add(&alt2, false);
        c.finish();
        assert!(!c.has_carriers_only);
        assert_eq!(c.out.len(), 1);
        assert_eq!(c.out[0].classes[0], HETEROZYGOUS);
        assert_eq!(c.out[0].classes[1], HETEROZYGOUS);
        assert_eq!(c.out[0].classes[2], HETEROZYGOUS);
    }
}
