//! Everything the tiles know about the genotypes of a few chosen persons at chosen alleles.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, SubjectStripeId,
    VariantClass, WindowId,
};

use crate::query::{QueryContext, expected_copies};
use crate::query_carriers::{CarriedCopies, carried_copies, has_whole_genotype};
use crate::query_genotypes::GenotypeCell;
use crate::query_stripe::{ScanRequest, StripeScan};

/// Genotype of a person as seen from one allele. The default is that of a person without one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct PersonCall {
    /// Technology that the genotype comes from.
    pub modality: Option<ModalitySlot>,
    /// Which copies have the allele, if any.
    pub copies: Option<CarriedCopies>,
    /// Whether the person has the locus and every copy of it is called. Without an `ALT` allele other
    /// than `*`, the quality must also reach that of the query policy.
    pub is_whole: bool,
    /// Lowest quality of the calls of any `ALT` allele at the position. Tiles only have a rough one of
    /// other genotypes, see [`crate::WarptileEngine::set_query_override`].
    pub gq: Option<u8>,
    /// Reads of the allele and of all alleles, for a person without it of whom a tile knows some.
    pub witness: Option<(u32, u32)>,
}

/// An allele and the persons whose genotypes are wanted.
pub struct Wanted {
    /// Zero-based genomic position.
    pub pos: u32,
    /// Allele identifier.
    pub uid: AlleleUid,
    /// Subjects whose genotypes are requested.
    pub persons: Vec<GlobalSubjectId>,
}

/// The genotypes of the persons of each of `wanted`, which must ascend by position and lie in `window`.
///
/// # Errors
/// Returns `.wtl` storage or decoding errors.
pub fn calls_of_people(
    ctx: QueryContext<'_>,
    window: WindowId,
    wanted: &[Wanted],
) -> Result<Vec<Vec<PersonCall>>, CoreError> {
    let empty = |w: &Wanted| vec![PersonCall::default(); w.persons.len()];
    let mut out: Vec<Vec<PersonCall>> = wanted.iter().map(empty).collect();
    let mut stripes: BTreeMap<SubjectStripeId, BTreeSet<usize>> = BTreeMap::new();
    for (nth, allele) in wanted.iter().enumerate() {
        for person in &allele.persons {
            stripes.entry(person.stripe_id()?).or_default().insert(nth);
        }
    }
    for (stripe, alleles) in stripes {
        let here = || alleles.iter().filter_map(|nth| wanted.get(*nth));
        let mut positions: Vec<u32> = here().map(|allele| allele.pos).collect();
        positions.dedup();
        let (Some(first), Some(last)) = (positions.first(), positions.last()) else {
            continue;
        };
        let request = ScanRequest {
            contig: window.contig,
            range: *first..last.saturating_add(1),
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: None,
            phase: true,
            positions: Some(positions),
        };
        let Some(mut scan) = StripeScan::load(ctx, window, stripe, &request)? else {
            continue;
        };
        scan.load_exact_quality()?;
        scan.load_witnesses()?;
        for nth in alleles {
            if let (Some(allele), Some(out)) = (wanted.get(nth), out.get_mut(nth)) {
                read(&mut scan, allele, out)?;
            }
        }
    }
    ctx.partitions.karyotypes.ensure_read()?;
    Ok(out)
}

/// Fills in the persons of the stripe of `scan`.
fn read(
    scan: &mut StripeScan<'_>,
    allele: &Wanted,
    out: &mut [PersonCall],
) -> Result<(), CoreError> {
    let (pos, uid) = (allele.pos, allele.uid);
    let mut known: Vec<(u32, AlleleUid)> = Vec::new();
    if let Some(view) = &scan.view {
        let here = view.alleles_at_pos(pos)?.into_iter();
        known.extend(here.map(|(index, allele)| (index, allele.uid)));
    }
    let indices: Vec<u32> = known.iter().map(|(index, _)| *index).collect();
    scan.seek(pos, &indices)?;
    let target = known.iter().find(|(_, other)| *other == uid);
    let target = target.map(|(index, _)| *index);
    scan.load_dose(target, &uid);
    scan.load_order(target, &uid);

    let persons = allele.persons.iter().zip(out);
    let persons = persons.filter(|(p, _)| p.stripe_id().is_ok_and(|id| id == scan.stripe));
    let mut persons: Vec<(GlobalSubjectId, &mut PersonCall)> =
        persons.map(|(person, call)| (*person, call)).collect();
    let hot = scan.hot_alleles().iter();
    let hot = hot.filter(|(at, _)| *at == pos).map(|(_, uid)| *uid);
    let mut has_alt: BTreeSet<GlobalSubjectId> = BTreeSet::new();
    let all: BTreeSet<AlleleUid> = known.iter().map(|(_, uid)| *uid).chain(hot).collect();
    for other in all {
        let calls = scan.stripe_locus(Some(other));
        calls.for_each_call(&scan.state, |_, local, gq, _| {
            for (person, call) in &mut persons {
                if person.local_id() == local {
                    has_alt.insert(*person);
                    call.gq = match (call.gq, gq) {
                        (Some(a), Some(b)) => Some(a.min(b)),
                        (a, b) => a.or(b),
                    };
                }
            }
        });
    }
    let state = &scan.state;
    for (person, call) in persons {
        let local = person.local_id().0;
        let copies = expected_copies(scan.ctx, scan.window, pos, person);
        let claimed = state.claimed.iter().zip(&scan.evidence);
        let mut claimed = claimed.filter(|(claimed, _)| claimed.contains(local));
        let Some((_, evidence)) = claimed.next() else {
            continue;
        };
        call.modality = Some(evidence.modality);
        // Tiles keep the quality of `*` as that of the reference. A position that is only known to lie in
        // a deletion of the person has none.
        let is_good = has_alt.contains(&person) || evidence.ref_pass.contains(local);
        call.is_whole = is_good && copies > 0 && has_whole_genotype(scan, local, copies);
        let (ploidy, dosage) = (state.ploidy_of(local), scan.dose.dosage_of(local));
        if dosage > 0 {
            let phase = scan.phase.as_ref();
            let phase = phase.map(|phase| phase.cell(local, ploidy, true));
            let cell = GenotypeCell {
                ploidy,
                dosage,
                phase: phase.unwrap_or_default(),
                ..GenotypeCell::default()
            };
            call.copies = Some(carried_copies(cell, copies));
        } else {
            let of_allele = scan.witnesses.get(&evidence.modality);
            let of_allele = of_allele.and_then(|by_allele| by_allele.get(&uid));
            let witness = of_allele.and_then(|by_person| by_person.get(&person.local_id()));
            call.witness = witness.map(|w| (w.ad_alt.into(), w.dp.into()));
        }
    }
    Ok(())
}
