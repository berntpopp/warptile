//! Fractions of mitochondrial alleles in children and their mothers.

use std::collections::{BTreeMap, BTreeSet};

use croaring::Bitmap;
use warptile_core::{
    AlleleUid, ContigPloidyKind, CoreError, GlobalSubjectId, LogHeteroplasmy, ModalitySlot,
    SubjectStripeId, WindowId,
};

use crate::analytics_gwas::GwasRegion;
use crate::engine::WarptileEngine;
use crate::facts::{Fact, allele_linear_locus};
use crate::query_people::{PersonCall, Wanted, calls_of_people};
use crate::subject_facts::load_live_facts_of;

/// A mitochondrial allele in a child and the mother.
#[derive(Debug, Clone, PartialEq)]
pub struct PairFractions {
    /// Window of the allele.
    pub window: WindowId,
    /// Zero-based position.
    pub pos_0based: u32,
    /// Identifier.
    pub allele_uid: AlleleUid,
    /// Number of the pair.
    pub pair: u32,
    /// Fractions of the allele in child and mother in steps of 3.7 %. `None` if the file had none, or
    /// had 0.
    pub fractions: [Option<f64>; 2],
    /// Genotypes of child and mother.
    pub calls: [PersonCall; 2],
}

/// Fractions of an allele by person and technology.
type Fractions = BTreeMap<GlobalSubjectId, Vec<(ModalitySlot, LogHeteroplasmy)>>;

impl WarptileEngine {
    /// The mitochondrial alleles, or those of `alleles`, of which the child or the mother of a pair has
    /// a fraction of at least `least`, ascending by position, allele and pair.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn mitochondrial_fractions(
        &self,
        pairs: &[[GlobalSubjectId; 2]],
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        least: f64,
    ) -> Result<Vec<PairFractions>, CoreError> {
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let mut stripes: BTreeMap<SubjectStripeId, Bitmap> = BTreeMap::new();
        let mut pairs_of: BTreeMap<GlobalSubjectId, Vec<u32>> = BTreeMap::new();
        for (pair, nth) in pairs.iter().zip(0_u32..) {
            for person in pair {
                let members = stripes.entry(person.stripe_id()?).or_default();
                members.add(person.local_id().0.into());
                pairs_of.entry(*person).or_default().push(nth);
            }
        }
        let mut out = Vec::new();
        for window in self.gwas_windows(GwasRegion::default()) {
            if ctx.manifest.contig_kind(window.contig) != ContigPloidyKind::Mitochondrial {
                continue;
            }
            self.leaving_tile_cache(window, || -> Result<(), CoreError> {
                let selected = alleles.map(|all| all.get(&window));
                let mut known: BTreeMap<(u32, AlleleUid), Fractions> = BTreeMap::new();
                for (stripe, members) in &stripes {
                    for fact in load_live_facts_of(ctx, window, *stripe, members)? {
                        let Fact::Call(call) = fact else {
                            continue;
                        };
                        let uid = call.allele_uid;
                        let is_selected =
                            selected.is_none_or(|all| all.is_some_and(|all| all.contains(&uid)));
                        let locus = allele_linear_locus(&uid).filter(|_| is_selected);
                        if let (Some((_, pos, _)), Some(level)) = (locus, call.heteroplasmy) {
                            let allele = known.entry((pos, uid)).or_default();
                            let person = allele.entry(call.subject).or_default();
                            person.push((call.modality, level));
                        }
                    }
                }
                let (wanted, numbers) = people_to_read(pairs, &pairs_of, &known);
                let calls = calls_of_people(ctx, window, &wanted)?;
                for (((allele, calls), numbers), of_allele) in
                    wanted.iter().zip(calls).zip(numbers).zip(known.values())
                {
                    let persons = allele.persons.as_chunks::<2>().0.iter();
                    let calls = calls.as_chunks::<2>().0;
                    for ((persons, calls), pair) in persons.zip(calls).zip(numbers) {
                        let [child, mother] = persons;
                        let [of_child, of_mother] = calls;
                        let fractions = [(child, of_child), (mother, of_mother)]
                            .map(|(person, call)| fraction(of_allele.get(person)?, call));
                        if fractions.iter().flatten().any(|f| *f >= least) {
                            out.push(PairFractions {
                                window,
                                pos_0based: allele.pos,
                                allele_uid: allele.uid,
                                pair,
                                fractions,
                                calls: *calls,
                            });
                        }
                    }
                }
                Ok(())
            })?;
        }
        Ok(out)
    }
}

/// For each allele of `known`, child and mother of every pair of which one has a fraction, and the
/// numbers of these pairs.
fn people_to_read(
    pairs: &[[GlobalSubjectId; 2]],
    pairs_of: &BTreeMap<GlobalSubjectId, Vec<u32>>,
    known: &BTreeMap<(u32, AlleleUid), Fractions>,
) -> (Vec<Wanted>, Vec<BTreeSet<u32>>) {
    let of_allele = known.iter().map(|((pos, uid), persons)| {
        let here = persons.keys().filter_map(|person| pairs_of.get(person));
        let here: BTreeSet<u32> = here.flatten().copied().collect();
        let of_pair = |nth: &u32| pairs.get(usize::try_from(*nth).ok()?);
        let wanted = Wanted {
            pos: *pos,
            uid: *uid,
            persons: here.iter().filter_map(of_pair).flatten().copied().collect(),
        };
        (wanted, here)
    });
    of_allele.unzip()
}

/// The fraction by the technology that the genotype comes from, or by any if there is no genotype.
fn fraction(known: &[(ModalitySlot, LogHeteroplasmy)], call: &PersonCall) -> Option<f64> {
    let mut known = known.iter();
    let found = known.find(|(modality, _)| call.modality.is_none_or(|own| own == *modality));
    found.map(|(_, level)| level.to_fraction())
}
