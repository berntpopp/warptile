//! Alleles that children have and their parents do not (de novo), for all trios in one pass.
//!
//! The genotypes are those of association tests ([`for_each_site`]). Only for the few alleles that
//! remain, the quality, the ploidy and the reads of the three persons are looked up.

use std::collections::BTreeSet;

use warptile_core::bits::{has_bit, numbers, set_bit};
use warptile_core::{
    AlleleUid, ContigPloidyKind, CoreError, GlobalSubjectId, PrecedenceOrder, SexKaryotype,
    VariantClass, WindowId,
};

use crate::analytics_depth::DepthFilter;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use crate::engine::WarptileEngine;
use crate::query::QueryContext;
use crate::query_people::{PersonCall, Wanted, calls_of_people};
use crate::query_window::RegionRequest;

/// A child and the parents.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Trio {
    /// The child.
    pub child: GlobalSubjectId,
    /// The father.
    pub father: GlobalSubjectId,
    /// The mother.
    pub mother: GlobalSubjectId,
}

impl Trio {
    /// Child, father, mother.
    #[must_use]
    pub const fn persons(&self) -> [GlobalSubjectId; 3] {
        [self.child, self.father, self.mother]
    }
}

/// Which parents a child has its copies of a locus from, the father first.
pub type Sources = [bool; 2];

/// Trios for [`WarptileEngine::new_alleles`].
pub struct TrioPlan {
    pub(crate) index: SubjectIndex,
    trios: Vec<Trio>,
    /// Positions of child, father and mother in the index, by trio.
    pub(crate) places: Vec<[u32; 3]>,
    /// Trios by the position of their child in the index, [`u32::MAX`] for others.
    pub(crate) by_child: Vec<u32>,
    karyotypes: Vec<SexKaryotype>,
}

impl TrioPlan {
    /// Prepares `trios`, each with another child.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a child is in two trios, [`CoreError::IntegerOverflow`] if a
    /// subject cannot map to a stripe, and errors of reading the karyotypes.
    pub fn new(engine: &WarptileEngine, trios: Vec<Trio>) -> Result<Self, CoreError> {
        let everyone = trios.iter().flat_map(Trio::persons).collect();
        let mut index = SubjectIndex::new(everyone)?;
        index.accept_planes();
        let place = |person: GlobalSubjectId| {
            let place = index.subjects.binary_search(&person).ok();
            place
                .and_then(|place| u32::try_from(place).ok())
                .ok_or(CoreError::IntegerOverflow {
                    context: "persons of trios",
                })
        };
        let mut by_child = vec![u32::MAX; index.subjects.len()];
        let (mut places, mut karyotypes) = (Vec::new(), Vec::new());
        for (trio, nth) in trios.iter().zip(0_u32..) {
            let [child, father, mother] = trio.persons().map(&place);
            let child = child?;
            let slot = usize::try_from(child).ok();
            let slot = slot.and_then(|child| by_child.get_mut(child));
            if let Some(slot) = slot {
                if *slot != u32::MAX {
                    let child = trio.child.0;
                    return Err(CoreError::Codec(format!("subject {child} is in two trios")));
                }
                *slot = nth;
            }
            places.push([child, father?, mother?]);
            karyotypes.push(engine.subject_karyotype(trio.child)?);
        }
        Ok(Self {
            index,
            trios,
            places,
            by_child,
            karyotypes,
        })
    }

    /// Treats genotypes without enough reads as missing.
    pub fn require_depth(&mut self, filter: DepthFilter) {
        self.index.require_depth(filter);
    }

    /// The trios as they were given.
    #[must_use]
    pub fn trios(&self) -> &[Trio] {
        &self.trios
    }

    /// The parents of whom the child `nth` has its copies of a locus. `None` in the pseudoautosomal
    /// regions of Y: a father can pass on what is on his X there, and callers write both to X.
    fn sources(&self, nth: u32, kind: ContigPloidyKind, in_par: bool) -> Option<Sources> {
        let karyotype = usize::try_from(nth)
            .ok()
            .and_then(|nth| self.karyotypes.get(nth));
        match (kind, in_par) {
            (ContigPloidyKind::Autosome, _) | (ContigPloidyKind::ChrX, true) => Some([true; 2]),
            // The X of a son is from his mother. The only one of a girl with X0 can be from either.
            (ContigPloidyKind::ChrX, false) => {
                let is_son = matches!(karyotype, Some(SexKaryotype::XY | SexKaryotype::XYY));
                Some([!is_son, true])
            }
            (ContigPloidyKind::ChrY, true) => None,
            (ContigPloidyKind::ChrY, false) => Some([true, false]),
            (ContigPloidyKind::Mitochondrial, _) => Some([false, true]),
        }
    }
}

/// An allele of a child that none of the parents has who could have passed it on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NewAllele {
    /// Zero-based position.
    pub pos_0based: u32,
    /// Identifier.
    pub allele_uid: AlleleUid,
    /// Number of the trio in [`TrioPlan::trios`].
    pub trio: u32,
    /// Whose genotypes were asked for. The other parent can have the allele.
    pub sources: Sources,
    /// Child, father and mother.
    pub calls: [PersonCall; 3],
    /// Copies of the allele in the whole store.
    pub ac: u64,
    /// Called copies of the locus in the whole store.
    pub an: u64,
}

/// Result of [`WarptileEngine::new_alleles`] for a window.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct NewAlleles {
    /// Ascending by position and allele.
    pub found: Vec<NewAllele>,
    /// By trio, the alleles of the child that no parent has, but of which a parent has no whole
    /// genotype. Empty if there are none.
    pub parent_not_called: Vec<u32>,
    /// Alleles of children in the pseudoautosomal regions of Y, which are left out.
    pub on_y_par: u64,
}

impl NewAlleles {
    fn add_not_called(&mut self, trio: u32, trios: usize) {
        self.parent_not_called.resize(trios, 0);
        let count = usize::try_from(trio).ok();
        if let Some(count) = count.and_then(|nth| self.parent_not_called.get_mut(nth)) {
            *count = count.saturating_add(1);
        }
    }
}

/// An allele that remains after the first look.
struct Candidate {
    trio: u32,
    sources: Sources,
    ac: u64,
    an: u64,
}

/// Sets of persons at one site, as bits by their position in the index.
#[derive(Default)]
struct SiteSets {
    carriers: Vec<u64>,
    without_call: Vec<u64>,
}

fn fill(words: &mut Vec<u64>, size: usize, persons: impl Iterator<Item = u32>) {
    words.clear();
    words.resize(size, 0);
    persons.for_each(|person| set_bit(words, person));
}

impl WarptileEngine {
    /// The alleles in `window` that children of `plan` have and their parents do not, of all alleles
    /// or only of `alleles`. Every parent who could have passed the allele on must have a whole
    /// genotype without it. On autosomes these are both, on X of a son the mother, on Y the father,
    /// and on the mitochondrial genome the mother.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn new_alleles(
        &self,
        plan: &TrioPlan,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<NewAlleles, CoreError> {
        let ctx = self.query_context();
        self.leaving_tile_cache(window, || {
            let mut out = NewAlleles::default();
            let (wanted, candidates) = find(ctx, plan, window, alleles, &mut out)?;
            if wanted.is_empty() {
                return Ok(out);
            }
            let calls = calls_of_people(ctx, window, &wanted)?;
            for ((allele, candidates), calls) in wanted.iter().zip(candidates).zip(calls) {
                for (candidate, calls) in candidates.into_iter().zip(calls.as_chunks::<3>().0) {
                    let parents = calls.iter().skip(1).zip(candidate.sources);
                    let mut asked = parents.filter(|(_, is_asked)| *is_asked);
                    if !asked.all(|(call, _)| call.is_whole && call.copies.is_none()) {
                        out.add_not_called(candidate.trio, plan.trios.len());
                        continue;
                    }
                    out.found.push(NewAllele {
                        pos_0based: allele.pos,
                        allele_uid: allele.uid,
                        trio: candidate.trio,
                        sources: candidate.sources,
                        calls: *calls,
                        ac: candidate.ac,
                        an: candidate.an,
                    });
                }
            }
            Ok(out)
        })
    }
}

/// Alleles of children that no parent has by the dosages, with the persons to look up: three for each
/// candidate.
fn find(
    ctx: QueryContext<'_>,
    plan: &TrioPlan,
    window: WindowId,
    alleles: Option<&BTreeSet<AlleleUid>>,
    out: &mut NewAlleles,
) -> Result<(Vec<Wanted>, Vec<Vec<Candidate>>), CoreError> {
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: None,
        alleles,
    };
    let kind = ctx.manifest.contig_kind(window.contig);
    let words = plan.index.subjects.len().div_ceil(64);
    let mut sets = SiteSets::default();
    let (mut wanted, mut candidates) = (Vec::new(), Vec::new());
    let mut here: Vec<Candidate> = Vec::new();
    for_each_site(ctx, &plan.index, window, &request, |site| {
        let Some(uid) = site.uid else {
            return Ok(());
        };
        let in_par = ctx.in_par(window.contig, site.pos);
        set_carriers(site, words, &mut sets.carriers);
        for child in numbers(&sets.carriers) {
            let nth = usize::try_from(child).ok();
            let trio = nth.and_then(|nth| plan.by_child.get(nth).copied());
            let Some(trio) = trio.filter(|trio| *trio != u32::MAX) else {
                continue;
            };
            let Some(sources) = plan.sources(trio, kind, in_par) else {
                out.on_y_par = out.on_y_par.saturating_add(1);
                continue;
            };
            if !asked_parents(plan, trio, sources).any(|p| has_bit(&sets.carriers, p)) {
                here.push(Candidate {
                    trio,
                    sources,
                    ac: site.ac,
                    an: site.an,
                });
            }
        }
        if here.is_empty() {
            return Ok(());
        }
        let without = site.missing.iter().chain(&site.absent).copied();
        fill(&mut sets.without_call, words, without);
        here.retain(|candidate| {
            let mut parents = asked_parents(plan, candidate.trio, candidate.sources);
            let is_called = !parents.any(|p| has_bit(&sets.without_call, p));
            if !is_called {
                out.add_not_called(candidate.trio, plan.trios.len());
            }
            is_called
        });
        if !here.is_empty() {
            let trios = here.iter().filter_map(|candidate| {
                let nth = usize::try_from(candidate.trio).ok()?;
                plan.trios.get(nth)
            });
            wanted.push(Wanted {
                pos: site.pos,
                uid,
                persons: trios.flat_map(Trio::persons).collect(),
            });
            candidates.push(std::mem::take(&mut here));
        }
        Ok(())
    })?;
    Ok((wanted, candidates))
}

/// Replaces `out` by everyone with a copy of the allele.
fn set_carriers(site: &SiteGenotypes, words: usize, out: &mut Vec<u64>) {
    fill(out, words, site.carriers.iter().map(|(person, _)| *person));
    for plane in &site.planes {
        for (all, more) in out.iter_mut().zip(plane) {
            *all |= more;
        }
    }
}

/// The places of the parents who could have passed an allele on.
fn asked_parents(plan: &TrioPlan, trio: u32, sources: Sources) -> impl Iterator<Item = u32> {
    let places = usize::try_from(trio)
        .ok()
        .and_then(|nth| plan.places.get(nth));
    let [_, father, mother] = places.copied().unwrap_or([u32::MAX; 3]);
    let parents = [father, mother].into_iter().zip(sources);
    parents.filter(|(_, is_asked)| *is_asked).map(|(p, _)| p)
}
