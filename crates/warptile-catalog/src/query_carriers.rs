//! Carriers of chosen alleles with the copy that has the allele, to find persons with two of them in
//! one gene.
//!
//! Work and result are in proportion to the carriers, not to the cohort. The genotypes are those of
//! exports: they come from the same [`StripeScan`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, OneCopy, PrecedenceOrder,
    SubjectStripeId, VariantClass, WindowId,
};

use crate::analytics_sites::expected_copies;
use crate::engine::WarptileEngine;
use crate::facts::allele_linear_locus;
use crate::query_bits::Bits;
use crate::query_genotypes::GenotypeCell;
use crate::query_stripe::{ScanRequest, StripeScan};

/// Which copies of the locus have an allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum CarriedCopies {
    /// One of two. The other one has another allele, or is not called as in `./1`.
    One,
    /// Both of two.
    Both,
    /// The only one, as on `chrX` of a male. This also holds if the caller wrote `1/1` there.
    Only,
    /// One of two called ones, where the person has only one, as `0/1` on `chrX` of a male.
    Impossible,
}

/// A person with an allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlleleCarrier {
    /// The person.
    pub subject: GlobalSubjectId,
    /// Technology that the genotype comes from.
    pub modality: ModalitySlot,
    /// Copies with the allele.
    pub copies: CarriedCopies,
    /// For [`CarriedCopies::One`] of a phased genotype, whether the allele is written first. Phase
    /// sets are only in the capsule.
    pub first: Option<bool>,
    /// The other copy is `*`: a deletion that begins before the position removes it.
    pub other_deleted: bool,
}

/// An allele and who has it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CarriedAllele {
    /// Identifier.
    pub allele_uid: AlleleUid,
    /// Ascending by person.
    pub carriers: Vec<AlleleCarrier>,
    /// Those of [`CarrierRequest::parents`], ascending, who have no complete genotype at the
    /// position. All others who are not among the carriers are known not to have the allele.
    pub uncertain: Vec<GlobalSubjectId>,
}

/// Persons to look at.
#[derive(Debug, Clone, Default)]
pub struct CarrierRequest {
    /// Persons whose genotypes are wanted; `None` for all.
    pub persons: Option<BTreeSet<GlobalSubjectId>>,
    /// Persons of whom it matters whether they are known not to have an allele.
    pub parents: BTreeSet<GlobalSubjectId>,
    /// Genotypes with an `ALT` allele and a lower quality are missing. For those without one, see
    /// [`WarptileEngine::set_query_override`].
    pub min_gq: u8,
}

impl WarptileEngine {
    /// Who has each of `alleles`, which are those of `window`, ascending by position. Alleles without
    /// a position on a contig, and those that nobody of the request has, are left out.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn allele_carriers(
        &self,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
        request: &CarrierRequest,
    ) -> Result<Vec<CarriedAllele>, CoreError> {
        let located = alleles.iter().filter_map(|uid| {
            let (contig, pos, _) = allele_linear_locus(uid)?;
            (WindowId::from_linear_pos(contig, pos).0 == window).then_some((pos, *uid))
        });
        let mut located: Vec<(u32, AlleleUid)> = located.collect();
        located.sort_unstable();
        let (Some(&(first, _)), Some(&(last, _))) = (located.first(), located.last()) else {
            return Ok(Vec::new());
        };
        let mut positions: Vec<u32> = located.iter().map(|(pos, _)| *pos).collect();
        positions.dedup();
        let scan = ScanRequest {
            contig: window.contig,
            range: first..last.saturating_add(1),
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: None,
            phase: true,
            positions: Some(positions),
        };
        let mut parents: BTreeMap<SubjectStripeId, Vec<GlobalSubjectId>> = BTreeMap::new();
        for &parent in &request.parents {
            parents.entry(parent.stripe_id()?).or_default().push(parent);
        }
        let empty = |&(_, allele_uid): &(u32, AlleleUid)| CarriedAllele {
            allele_uid,
            carriers: Vec::new(),
            uncertain: Vec::new(),
        };
        let mut out: Vec<CarriedAllele> = located.iter().map(empty).collect();
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let mut stripes = ctx.stripes_in_window(window);
        stripes.extend(parents.keys());
        self.leaving_tile_cache(window, || {
            for stripe in stripes {
                let parents = parents.get(&stripe).map(Vec::as_slice).unwrap_or_default();
                let copies = |pos, person| expected_copies(ctx, window, pos, person);
                let Some(mut loaded) = StripeScan::load(ctx, window, stripe, &scan)? else {
                    for ((pos, _), out) in located.iter().zip(&mut out) {
                        let some = parents.iter().filter(|p| copies(*pos, **p) > 0);
                        out.uncertain.extend(some);
                    }
                    continue;
                };
                if request.min_gq > 0 {
                    loaded.load_exact_quality()?;
                }
                let persons = Persons {
                    wanted: request.persons.as_ref(),
                    watched: Watched::new(parents, loaded.words),
                    min_gq: request.min_gq,
                };
                persons.read(&mut loaded, &located, &copies, &mut out)?;
            }
            ctx.partitions.karyotypes.ensure_read()
        })?;
        out.retain(|allele| !allele.carriers.is_empty());
        Ok(out)
    }
}

/// Parents in one stripe.
struct Watched<'a> {
    all: &'a [GlobalSubjectId],
    bits: Bits,
}

impl<'a> Watched<'a> {
    fn new(all: &'a [GlobalSubjectId], words: usize) -> Self {
        let mut bits = Bits::new(words);
        for parent in all {
            bits.set(parent.local_id().0);
        }
        Self { all, bits }
    }
}

/// Parents at one position whose genotype has an `ALT` allele other than `*`.
#[derive(Default)]
struct ParentQuality {
    with_alt: BTreeSet<LocalSubjectId>,
    /// Those of them with a quality that is too low.
    poor: BTreeSet<LocalSubjectId>,
}

struct Persons<'a> {
    wanted: Option<&'a BTreeSet<GlobalSubjectId>>,
    watched: Watched<'a>,
    min_gq: u8,
}

impl Persons<'_> {
    /// Adds the persons of the stripe of `scan` to `out`, which has an entry per allele.
    fn read(
        &self,
        scan: &mut StripeScan<'_>,
        alleles: &[(u32, AlleleUid)],
        copies: &impl Fn(u32, GlobalSubjectId) -> u8,
        out: &mut [CarriedAllele],
    ) -> Result<(), CoreError> {
        let mut indices: Vec<u32> = Vec::new();
        let mut here: Vec<(u32, AlleleUid)> = Vec::new();
        let mut quality = ParentQuality::default();
        let mut at = None;
        for (&(pos, uid), out) in alleles.iter().zip(out) {
            if at != Some(pos) {
                at = Some(pos);
                here.clear();
                if let Some(view) = &scan.view {
                    let known = view.alleles_at_pos(pos)?.into_iter();
                    here.extend(known.map(|(index, allele)| (index, allele.uid)));
                }
                indices.clear();
                indices.extend(here.iter().map(|(index, _)| *index));
                scan.seek(pos, &indices)?;
                self.find_poor(scan, &here, &mut quality);
            }
            let target = here.iter().find(|(_, known)| *known == uid);
            let target = target.map(|(index, _)| *index);
            scan.load_dose(target, &uid);
            scan.load_order(target, &uid);
            self.add_carriers(scan, uid, &|person| copies(pos, person), out);
            self.add_uncertain(scan, &quality, &|person| copies(pos, person), out);
        }
        Ok(())
    }

    /// Reads the quality of the parents with any `ALT` allele of the position.
    fn find_poor(
        &self,
        scan: &StripeScan<'_>,
        here: &[(u32, AlleleUid)],
        quality: &mut ParentQuality,
    ) {
        quality.poor.clear();
        quality.with_alt.clear();
        if self.min_gq == 0 || self.watched.all.is_empty() {
            return;
        }
        let hot = scan.hot_alleles().iter();
        let hot = hot.filter(|(pos, _)| *pos == scan.pos).map(|(_, uid)| uid);
        for uid in here.iter().map(|(_, uid)| uid).chain(hot) {
            scan.stripe_locus(Some(*uid))
                .for_each_call(&scan.state, |_, local, gq, _| {
                    if self.watched.bits.contains(local.0) {
                        quality.with_alt.insert(local);
                        if self.is_poor(gq) {
                            quality.poor.insert(local);
                        }
                    }
                });
        }
    }

    fn is_poor(&self, gq: Option<u8>) -> bool {
        gq.is_some_and(|gq| gq < self.min_gq)
    }

    fn add_carriers(
        &self,
        scan: &StripeScan<'_>,
        uid: AlleleUid,
        copies: &impl Fn(GlobalSubjectId) -> u8,
        out: &mut CarriedAllele,
    ) {
        let (state, stripe) = (&scan.state, scan.stripe);
        let first = out.carriers.len();
        scan.stripe_locus(Some(uid))
            .for_each_call(state, |_, local, gq, _| {
                let subject = GlobalSubjectId::from_stripe_and_local(stripe, local);
                let dosage = scan.dose.dosage_of(local.0);
                if dosage == 0
                    || self.is_poor(gq)
                    || self.wanted.is_some_and(|w| !w.contains(&subject))
                {
                    return;
                }
                let claimed = state.claimed.iter().zip(&scan.evidence);
                let mut claimed = claimed.filter(|(claimed, _)| claimed.contains(local.0));
                let Some((_, evidence)) = claimed.next() else {
                    return;
                };
                let ploidy = state.ploidy_of(local.0);
                let phase = scan.phase.as_ref();
                let phase = phase.map(|p| p.cell(local.0, ploidy, true));
                let cell = GenotypeCell {
                    ploidy,
                    dosage,
                    phase: phase.unwrap_or_default(),
                    ..GenotypeCell::default()
                };
                let carried = carried_copies(cell, copies(subject));
                let is_ordered = carried == CarriedCopies::One && cell.phase.is_phased();
                out.carriers.push(AlleleCarrier {
                    subject,
                    modality: evidence.modality,
                    copies: carried,
                    first: is_ordered.then(|| cell.phase.is_allele_first()),
                    other_deleted: carried == CarriedCopies::One && state.star_of(local.0) == 1,
                });
            });
        if let Some(new) = out.carriers.get_mut(first..) {
            new.sort_unstable_by_key(|c| c.subject);
        }
    }

    /// Adds parents without a complete genotype.
    fn add_uncertain(
        &self,
        scan: &StripeScan<'_>,
        quality: &ParentQuality,
        copies: &impl Fn(GlobalSubjectId) -> u8,
        out: &mut CarriedAllele,
    ) {
        let state = &scan.state;
        let has_star = self.min_gq > 0 && scan.evidence.iter().any(|evidence| evidence.has_star);
        // Tiles keep the quality of `*` as that of the reference.
        let is_poor_star = |local: LocalSubjectId| {
            let claimed = state.claimed.iter().zip(&scan.evidence);
            let mut claimed = claimed.filter(|(claimed, _)| claimed.contains(local.0));
            let evidence = claimed.next().map(|(_, evidence)| evidence);
            !quality.with_alt.contains(&local)
                && evidence.is_some_and(|e| {
                    (e.star_het.contains(local.0) || e.star_hom.contains(local.0))
                        && !e.ref_pass.contains(local.0)
                })
        };
        if quality.poor.is_empty()
            && !has_star
            && self.watched.bits.and_popcnt(&state.dip) == count(self.watched.all)
        {
            return;
        }
        for &parent in self.watched.all {
            let local = parent.local_id().0;
            let is_poor = quality.poor.contains(&parent.local_id())
                || (has_star && is_poor_star(parent.local_id()));
            let is_known = !is_poor && has_whole_genotype(scan, local, copies(parent));
            if !is_known {
                out.uncertain.push(parent);
            }
        }
    }
}

/// Whether it is known of every copy of the locus which allele it has. `expected` is the number of
/// copies that the person has.
pub(crate) fn has_whole_genotype(scan: &StripeScan<'_>, local: u16, expected: u8) -> bool {
    match scan.state.ploidy_of(local) {
        0 => expected == 0,
        1 => {
            scan.phase
                .as_ref()
                .is_some_and(|phase| match phase.cell(local, 1, false).one_copy() {
                    OneCopy::Haploid => true,
                    OneCopy::Half => false,
                    OneCopy::Unknown => expected == 1,
                })
        }
        _ => true,
    }
}

fn count<T>(list: &[T]) -> u64 {
    u64::try_from(list.len()).unwrap_or(u64::MAX)
}

/// `expected` is the number of copies of the locus that the person has.
pub(crate) fn carried_copies(cell: GenotypeCell, expected: u8) -> CarriedCopies {
    let is_whole = cell.ploidy >= 2 || cell.phase.one_copy() == OneCopy::Haploid;
    match (cell.dosage >= cell.ploidy, expected) {
        (true, 1) => CarriedCopies::Only,
        (true, _) if is_whole && cell.ploidy == 1 => CarriedCopies::Only,
        (true, _) if is_whole => CarriedCopies::Both,
        (false, 1) => CarriedCopies::Impossible,
        _ => CarriedCopies::One,
    }
}
