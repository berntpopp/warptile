//! Uniparental disomy: segments of autosomes that a child has twice from one parent and not at all from
//! the other.
//!
//! A hidden Markov model along each autosome with a state for the usual inheritance and, for each
//! parent, one for two copies of the same chromosome (isodisomy) and one for both chromosomes of the
//! parent (heterodisomy).
//!
//! What counts is whether the other parent shares an allele with the child everywhere. That a child is
//! homozygous where one parent is heterozygous, or equal to one parent, over a long segment is no
//! evidence: this is also so if the parents are related and have a chromosome in common.

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::bits::numbers;
use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, CoreError, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SiteGenotypes, for_each_site};
use crate::analytics_trios::TrioPlan;
use crate::engine::WarptileEngine;
use crate::hmm::{Chain, Evidence, Run, Steps};
use crate::ordered::map_in_order;
use crate::query::QueryContext;
use crate::query_window::RegionRequest;

/// Usual inheritance, then isodisomy and heterodisomy from the father, and the same from the mother.
const STATES: usize = 5;
/// Probability that a chromosome begins in one of the other states: about one of 2,000 persons has a
/// uniparental disomy.
const AT_START: f64 = 5e-6;
/// Probability per base pair to go from the usual inheritance to one of the others. Segments within a
/// chromosome are rarer than whole chromosomes.
const BEGINS: f64 = 1e-12;
/// Probability per base pair of a crossover, by which isodisomy and heterodisomy alternate, and of the
/// end of a segment.
const CROSSES: f64 = 1e-8;
/// Trios whose chains a thread extends together.
const TRIOS_PER_TASK: usize = 64;

/// Parameters of [`WarptileEngine::uniparental_disomy`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UpdParams {
    /// Probability that a genotype of the three persons at a site is wrong.
    pub error_rate: f64,
    /// Lowest number of sites that only one parent explains.
    pub min_evidence: u32,
    /// Lowest length in base pairs.
    pub min_length_bp: u32,
}

impl Default for UpdParams {
    fn default() -> Self {
        Self {
            error_rate: 0.01,
            min_evidence: 10,
            min_length_bp: 5_000_000,
        }
    }
}

/// Which copies of the parent a child has.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum UpdKind {
    /// The same one twice.
    Isodisomy,
    /// Both.
    Heterodisomy,
    /// The parent has too few heterozygous sites there to tell.
    Unclear,
}

/// Counts of sites of a segment. A site has whole genotypes of all three, not all equal and homozygous.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct UpdCounts {
    /// All sites.
    pub sites: u32,
    /// The child cannot have its genotype from both parents.
    pub impossible: u32,
    /// Those that this parent alone can explain.
    pub only_this_parent: u32,
    /// The child can have its genotype from both parents, but not from this one alone.
    pub against: u32,
    /// The parent is heterozygous and the child homozygous.
    pub child_hom: u32,
    /// The parent and the child are heterozygous.
    pub child_het: u32,
}

/// A part of a chromosome with uniparental disomy of one kind.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct UpdSegment {
    /// Number of the trio in [`TrioPlan::trios`].
    pub trio: u32,
    /// Contig.
    pub contig: ContigId,
    /// First site, zero-based.
    pub start_0based: u32,
    /// Position after the last site.
    pub end_0based_excl: u32,
    /// Whether both copies are from the father, else they are from the mother.
    pub is_paternal: bool,
    /// Which copies.
    pub kind: UpdKind,
    /// What it rests on.
    pub counts: UpdCounts,
    /// How much more likely the genotypes are than with the usual inheritance, as `10 * log10(ratio)`.
    pub phred_quality: f64,
    /// Part of the sites of the chromosome in this segment and those next to it from the same parent.
    pub part_of_contig: f64,
}

/// Sites of a trio on all autosomes, outside of its segments.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct TrioSites {
    /// Sites as in [`UpdCounts::sites`].
    pub sites: u64,
    /// Those with a genotype that the child cannot have from both parents.
    pub impossible: u64,
    /// Autosomes with segments.
    pub contigs: u32,
}

/// Result of [`WarptileEngine::uniparental_disomy`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct UpdCalls {
    /// Ascending by trio and position.
    pub segments: Vec<UpdSegment>,
    /// By trio.
    pub trios: Vec<TrioSites>,
}

/// Copies of the allele in child, father and mother as one number below [`CODES`].
type Code = u8;
const CODES: usize = 27;
/// Copies of a person without a whole genotype of two copies.
const UNUSABLE: u8 = u8::MAX;
/// Counts for a run: sites and impossible ones, and for each parent the sites that only it explains,
/// those against it, and those where it is heterozygous and the child is homozygous or heterozygous.
type Counts = [u32; 10];
type UpdChain = Chain<STATES, 10>;

/// What a combination of genotypes says.
#[derive(Clone, Copy, Default)]
struct Meaning {
    logs: [f64; STATES],
    counts: Counts,
}

/// Whether a child can have its genotype with both copies from a parent: the same one twice, or both.
const fn from_one(child: u8, parent: u8) -> [bool; 2] {
    let has_allele = match child {
        0 => parent < 2,
        1 => false,
        _ => parent > 0,
    };
    [has_allele, child == parent]
}

/// Whether the other parent, whose chromosome the child does not have, is homozygous like the child or
/// for the other allele. `None` if this says nothing. Without a copy in `this` parent and the child, the
/// store may only know the site because the other parent has the allele, so such sites do not count.
fn is_opposite(child: u8, this: u8, other: u8) -> Option<bool> {
    (child != 1 && other != 1 && (child == 2 || this > 0)).then_some(child != other)
}

/// Frequencies of the allele are rounded to one of so many steps.
const FREQUENCY_STEPS: u8 = 50;

/// `frequency` is that of the allele among others.
fn meaning(code: usize, frequency: f64, error: f64) -> Meaning {
    let digit = |by: usize| u8::try_from(code / by % 3).unwrap_or(0);
    let (child, father, mother) = (digit(9), digit(3), digit(1));
    let is_possible = match child {
        0 => father < 2 && mother < 2,
        1 => (father, mother) != (0, 0) && (father, mother) != (2, 2),
        _ => father > 0 && mother > 0,
    };
    let with_errors = |p: f64| (1.0 - error).mul_add(p, error / 2.0 * (1.0 - p)).ln();
    let usual = with_errors(if is_possible { 1.0 } else { 0.0 });
    let own = if child == 2 {
        frequency
    } else {
        1.0 - frequency
    };
    let opposite = (1.0 - own).powi(2) / own.mul_add(own, (1.0 - own).powi(2));
    let of_parent = |this: u8, other: u8| {
        let from_this = from_one(child, this);
        let logs = from_this.map(|is_from_this| match is_opposite(child, this, other) {
            _ if !is_from_this => with_errors(0.0),
            Some(true) => with_errors(opposite),
            Some(false) => with_errors(1.0 - opposite),
            None => usual,
        });
        let explains = from_this.contains(&true);
        let counts = [
            !is_possible && explains,
            is_possible && !explains,
            this == 1 && child != 1,
            this == 1 && child == 1,
        ];
        (logs, counts.map(u32::from))
    };
    let ([f_iso, f_het], f_counts) = of_parent(father, mother);
    let ([m_iso, m_het], m_counts) = of_parent(mother, father);
    let counts = [1, u32::from(!is_possible)].into_iter();
    let mut counts = counts.chain(f_counts).chain(m_counts);
    Meaning {
        logs: [usual, f_iso, f_het, m_iso, m_het],
        counts: std::array::from_fn(|_| counts.next().unwrap_or(0)),
    }
}

/// Step of the frequency of an allele among all persons but a trio with `copies`, of which the store may
/// have none.
fn frequency_step(ac: u64, an: u64, copies: u8) -> u8 {
    let others = ac.saturating_sub(copies.into()).saturating_add(1);
    let all = an.saturating_sub(6).saturating_add(2);
    let doubled = others.saturating_mul(2 * u64::from(FREQUENCY_STEPS));
    let step = doubled.saturating_add(all) / all.saturating_mul(2);
    u8::try_from(step).map_or(FREQUENCY_STEPS, |step| step.min(FREQUENCY_STEPS))
}

/// The trios that a site says something of, ascending.
struct Site {
    pos: u32,
    /// Copies of the allele in the whole store, to choose one allele of a position.
    ac: u64,
    /// With the step of the frequency of the allele among others.
    trios: Vec<(u32, Code, u8)>,
}

fn read_window(
    ctx: QueryContext<'_>,
    plan: &TrioPlan,
    window: WindowId,
    alleles: Option<&BTreeSet<AlleleUid>>,
) -> Result<Vec<Site>, CoreError> {
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: None,
        alleles,
    };
    let mut out: Vec<Site> = Vec::new();
    let mut copies: Vec<u8> = Vec::new();
    for_each_site(ctx, &plan.index, window, &request, |site| {
        let has_carriers = !site.carriers.is_empty() || !site.planes.iter().all(Vec::is_empty);
        if site.uid.is_none() || !has_carriers {
            return Ok(());
        }
        let before = out.last().filter(|last| last.pos == site.pos);
        if before.is_some_and(|before| before.ac >= site.ac) {
            return Ok(());
        }
        if before.is_some() {
            out.pop();
        }
        set_copies(site, plan.index.subjects.len(), &mut copies);
        let copies_of = |person: u32| {
            let copies = usize::try_from(person).ok().and_then(|p| copies.get(p));
            copies.copied().filter(|copies| *copies != UNUSABLE)
        };
        let trios = plan
            .places
            .iter()
            .zip(0_u32..)
            .filter_map(|(places, trio)| {
                let [child, father, mother] = places.map(copies_of);
                let (child, father, mother) = (child?, father?, mother?);
                let is_same = child == father && child == mother && child != 1;
                (!is_same).then(|| {
                    let step = frequency_step(site.ac, site.an, child + father + mother);
                    (trio, child * 9 + father * 3 + mother, step)
                })
            });
        out.push(Site {
            pos: site.pos,
            ac: site.ac,
            trios: trios.collect(),
        });
        Ok(())
    })?;
    Ok(out)
}

/// Replaces `out` by the copies of the allele that each person has.
fn set_copies(site: &SiteGenotypes, persons: usize, out: &mut Vec<u8>) {
    out.clear();
    out.resize(persons, 0);
    let mut set = |person: u32, copies: u8| {
        let slot = usize::try_from(person).ok();
        if let Some(slot) = slot.and_then(|person| out.get_mut(person)) {
            *slot = copies;
        }
    };
    for (person, copies) in &site.carriers {
        set(*person, *copies);
    }
    for (plane, copies) in site.planes.iter().zip([1, 2]) {
        for person in numbers(plane) {
            set(person, copies);
        }
    }
    for list in [&site.missing, &site.absent, &site.haploid, &site.star] {
        for person in list {
            set(*person, UNUSABLE);
        }
    }
}

/// The model with the meanings of all combinations by the step of the frequency.
struct Model {
    meanings: Vec<[Meaning; CODES]>,
    start: [f64; STATES],
    rates: [[f64; STATES]; STATES],
}

impl Model {
    fn new(error: f64) -> Self {
        let mut start = [AT_START.ln(); STATES];
        if let Some(usual) = start.first_mut() {
            *usual = (-4.0 * AT_START).ln_1p();
        }
        let (b, x) = (BEGINS, CROSSES);
        Self {
            meanings: (0..=FREQUENCY_STEPS)
                .map(|step| {
                    let frequency = f64::from(step) / f64::from(FREQUENCY_STEPS);
                    std::array::from_fn(|code| meaning(code, frequency, error))
                })
                .collect(),
            start,
            rates: [
                [0.0, b, b, b, b],
                [x, 0.0, x, 0.0, 0.0],
                [x, x, 0.0, 0.0, 0.0],
                [x, 0.0, 0.0, 0.0, x],
                [x, 0.0, 0.0, x, 0.0],
            ],
        }
    }

    fn meaning(&self, code: Code, step: u8) -> Option<&Meaning> {
        let of_step = self.meanings.get(usize::from(step))?;
        of_step.get(usize::from(code))
    }

    fn extend(&self, trios: &mut [OfTrio], sites: &[Site]) {
        let tasks = trios.par_chunks_mut(TRIOS_PER_TASK).enumerate();
        tasks.for_each(|(task, trios)| {
            let first = u32::try_from(task.saturating_mul(TRIOS_PER_TASK)).unwrap_or(u32::MAX);
            let mut steps = Steps::new(self.rates);
            for site in sites {
                let from = site.trios.partition_point(|(trio, ..)| *trio < first);
                for (trio, code, step) in site.trios.iter().skip(from) {
                    let nth = usize::try_from(trio.saturating_sub(first)).ok();
                    // Ends at the first trio of the next task.
                    let Some(of_trio) = nth.and_then(|nth| trios.get_mut(nth)) else {
                        break;
                    };
                    let Some(meaning) = self.meaning(*code, *step) else {
                        continue;
                    };
                    let evidence = Evidence {
                        pos: site.pos,
                        logs: &meaning.logs,
                        counts: meaning.counts,
                    };
                    of_trio.chain.add(&evidence, &mut steps, &self.start);
                    of_trio.here.add(&meaning.counts);
                }
            }
        });
    }
}

/// A trio on the current contig.
#[derive(Clone)]
struct OfTrio {
    chain: UpdChain,
    here: TrioSites,
}

impl TrioSites {
    fn add(&mut self, counts: &Counts) {
        let [sites, impossible, ..] = counts;
        self.sites = self.sites.saturating_add(u64::from(*sites));
        self.impossible = self.impossible.saturating_add(u64::from(*impossible));
    }
}

impl WarptileEngine {
    /// Uniparental disomy of the children of `plan` on the autosomes, from the genotypes of all alleles
    /// or only of `alleles`. Of a position with several alleles, the most frequent one counts, against
    /// all others.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an error rate outside of 0 to 0.5, or `.wtl` storage or decoding
    /// errors.
    pub fn uniparental_disomy(
        &self,
        plan: &TrioPlan,
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        params: &UpdParams,
    ) -> Result<UpdCalls, CoreError> {
        self.uniparental_disomy_in_region(plan, alleles, GwasRegion::default(), params)
    }

    /// Like [`Self::uniparental_disomy`], restricted to the contig/window span of `region`.
    ///
    /// # Errors
    /// Same as [`Self::uniparental_disomy`].
    pub fn uniparental_disomy_in_region(
        &self,
        plan: &TrioPlan,
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        region: GwasRegion,
        params: &UpdParams,
    ) -> Result<UpdCalls, CoreError> {
        if !(params.error_rate > 0.0 && params.error_rate < 0.5) {
            return Err(CoreError::Codec(
                "the error rate must lie between 0 and 0.5".to_owned(),
            ));
        }
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let model = Model::new(params.error_rate);
        let mut out = UpdCalls {
            segments: Vec::new(),
            trios: vec![TrioSites::default(); plan.places.len()],
        };
        let contig_only = GwasRegion {
            contig: region.contig,
            start_0based: None,
            end_0based_excl: None,
        };
        let mut windows = self.gwas_windows(contig_only);
        windows.retain(|window| {
            let is_autosome = ctx.manifest.contig_kind(window.contig) == ContigPloidyKind::Autosome;
            is_autosome && alleles.is_none_or(|all| all.contains_key(window))
        });
        for windows in windows.chunk_by(|a, b| a.contig == b.contig) {
            let Some(contig) = windows.first().map(|window| window.contig) else {
                continue;
            };
            let new = OfTrio {
                chain: Chain::new(),
                here: TrioSites::default(),
            };
            let mut trios = vec![new; plan.places.len()];
            map_in_order(
                windows,
                |&window| {
                    let alleles = alleles.and_then(|all| all.get(&window));
                    self.leaving_tile_cache(window, || read_window(ctx, plan, window, alleles))
                },
                |sites| {
                    model.extend(&mut trios, &sites);
                    Ok::<(), CoreError>(())
                },
            )?;
            for ((of_trio, all), nth) in trios.iter_mut().zip(&mut out.trios).zip(0_u32..) {
                let mut runs = Vec::new();
                of_trio.chain.finish(|state, run| runs.push((state, *run)));
                let mut here = of_trio.here;
                let found = segments(&runs, here.sites, nth, contig, params);
                for segment in &found {
                    let counts = segment.counts;
                    here.sites = here.sites.saturating_sub(counts.sites.into());
                    here.impossible = here.impossible.saturating_sub(counts.impossible.into());
                }
                all.sites = all.sites.saturating_add(here.sites);
                all.impossible = all.impossible.saturating_add(here.impossible);
                all.contigs = all.contigs.saturating_add((!found.is_empty()).into());
                out.segments.extend(found);
            }
        }
        out.segments
            .sort_by_key(|s| (s.trio, s.contig, s.start_0based));
        Ok(out)
    }
}

/// Parental heterozygous sites below which isodisomy and heterodisomy are not told apart.
const FEW_HET_SITES: u32 = 5;

/// The runs as segments, without neighbours from the same parent that together have too little evidence.
fn segments(
    runs: &[(usize, Run<10>)],
    sites_of_contig: u64,
    trio: u32,
    contig: ContigId,
    params: &UpdParams,
) -> Vec<UpdSegment> {
    let is_paternal = |state: usize| state < 3;
    let sites_of = |run: &Run<10>| run.counts.first().copied().unwrap_or(0);
    let joined = runs.chunk_by(|(a, first), (b, second)| {
        let end = first.nth.saturating_add(sites_of(first));
        is_paternal(*a) == is_paternal(*b) && end == second.nth
    });
    let mut out = Vec::new();
    for joined in joined {
        let (Some((state, first)), Some((_, last))) = (joined.first(), joined.last()) else {
            continue;
        };
        let is_paternal = is_paternal(*state);
        let counts_of = |run: &Run<10>| {
            let [sites, impossible, by_parent @ ..] = run.counts;
            let by_parent = by_parent.as_chunks::<4>().0;
            let own = by_parent.get(usize::from(!is_paternal)).copied();
            let [only_this_parent, against, child_hom, child_het] = own.unwrap_or_default();
            UpdCounts {
                sites,
                impossible,
                only_this_parent,
                against,
                child_hom,
                child_het,
            }
        };
        let evidence = joined
            .iter()
            .map(|(_, run)| counts_of(run).only_this_parent);
        let length = last.last.saturating_sub(first.first).saturating_add(1);
        if evidence.sum::<u32>() < params.min_evidence || length < params.min_length_bp {
            continue;
        }
        let sites = joined.iter().map(|(_, run)| f64::from(sites_of(run)));
        let part = sites.sum::<f64>() / u64_to_f64(sites_of_contig.max(1));
        for (state, run) in joined {
            let counts = counts_of(run);
            let kind = if counts.child_hom.saturating_add(counts.child_het) < FEW_HET_SITES {
                UpdKind::Unclear
            } else if matches!(state, 1 | 3) {
                UpdKind::Isodisomy
            } else {
                UpdKind::Heterodisomy
            };
            out.push(UpdSegment {
                trio,
                contig,
                start_0based: run.first,
                end_0based_excl: run.last.saturating_add(1),
                is_paternal,
                kind,
                counts,
                phred_quality: run.phred(),
                part_of_contig: part,
            });
        }
    }
    out
}
