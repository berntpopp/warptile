//! Reads of the persons of trios at the alleles that only the child has.

use warptile_analytics::{KnownReads, NewAllele, Trio};
use warptile_capsule::{CallReads, ReadCount};
use warptile_catalog::{PersonCall, WarptileEngine};
use warptile_core::bits::has_bit;
use warptile_core::{ContigId, CoreError, GlobalSubjectId, WindowId};

use crate::filter::MAX_CASES;
use crate::selection::{OpenCalls, OtherReads, Question};
use crate::site_lists::SiteLists;

/// What is known of the reads of a genotype.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Reads {
    /// Nothing, or not yet.
    #[default]
    Unknown,
    /// Less than two of the allele, and no depth.
    Few,
    /// `DP` and `AD`, as far as the file had them.
    Counted(CallReads),
}

impl Reads {
    /// `DP`
    pub const fn depth(&self) -> Option<ReadCount> {
        match self {
            Self::Counted(reads) => reads.depth,
            _ => None,
        }
    }

    /// Whether there are more than `limit` reads of the allele, if that is known.
    pub const fn has_more_than(&self, limit: u32) -> Option<bool> {
        match self {
            Self::Counted(CallReads {
                allele: Some(ReadCount::Exact(reads)),
                ..
            }) => Some(*reads > limit),
            Self::Counted(CallReads {
                allele: Some(ReadCount::AtLeast(reads)),
                ..
            }) if *reads > limit => Some(true),
            Self::Few if limit > 0 => Some(false),
            _ => None,
        }
    }

    /// Text of a column with the reads of the allele.
    pub fn allele_text(&self) -> String {
        match self {
            Self::Few => "<2".to_owned(),
            Self::Counted(reads) => count_text(reads.allele),
            Self::Unknown => count_text(None),
        }
    }
}

/// Text of a column with a number of reads.
pub fn count_text(count: Option<ReadCount>) -> String {
    match count {
        Some(ReadCount::Exact(reads)) => reads.to_string(),
        Some(ReadCount::AtLeast(reads)) => format!(">={reads}"),
        None => "NA".to_owned(),
    }
}

/// An allele of a child with what the reads say.
pub struct ReadAllele {
    pub allele: NewAllele,
    pub ref_bases: Vec<u8>,
    pub alt_bases: Vec<u8>,
    /// Child, father and mother.
    pub reads: [Reads; 3],
}

/// Where the reads of a store are.
pub struct TrioReads<'e> {
    calls: OpenCalls<'e>,
    others: OtherReads,
    /// Whether capsules have the reads of carriers.
    has_carriers: bool,
}

impl<'e> TrioReads<'e> {
    pub fn new(engine: &'e WarptileEngine, lists: &SiteLists) -> Result<Self, CoreError> {
        let calls = OpenCalls::new(engine)?;
        Ok(Self {
            others: OtherReads::of_store(lists, engine, &calls)?,
            calls,
            has_carriers: !engine.storage_profile().is_locus_only(),
        })
    }

    /// Fills in what the tiles and site lists know of persons without the allele, for the alleles of a
    /// window.
    pub fn read_tiles(
        &self,
        window: WindowId,
        trios: &[Trio],
        found: &mut [ReadAllele],
    ) -> Result<(), CoreError> {
        if found.is_empty() {
            return Ok(());
        }
        let alleles = found.iter().map(|found| &found.allele.allele_uid);
        let known = self.others.of_window(window, alleles)?;
        for found in found {
            let known = known.get(&found.allele.allele_uid);
            for (nth, person) in persons_of(trios, &found.allele).into_iter().enumerate() {
                let (Some(call), Some(reads)) =
                    (found.allele.calls.get(nth), found.reads.get_mut(nth))
                else {
                    continue;
                };
                if call.copies.is_none() {
                    *reads = without_allele(person, call, known.into_iter().flatten())?;
                }
            }
        }
        Ok(())
    }

    /// Looks up in the capsules what is not known yet. All alleles are on `contig`, ascending.
    pub fn read_capsules(
        &mut self,
        contig: ContigId,
        trios: &[Trio],
        found: &mut [ReadAllele],
    ) -> Result<(), CoreError> {
        for (found, row) in found.iter().zip(0_u32..) {
            let persons = persons_of(trios, &found.allele).into_iter();
            let persons = persons.zip(&found.allele.calls).zip(&found.reads);
            for (((person, call), reads), test) in persons.zip(0_u16..) {
                let (Some(modality), Reads::Unknown) = (call.modality, reads) else {
                    continue;
                };
                let local = u32::from(person.local_id().0);
                let nth = usize::try_from(local / 64).unwrap_or(usize::MAX);
                let place = (person.stripe_id()?, modality);
                let is_there = if call.copies.is_some() {
                    self.has_carriers
                } else {
                    has_bit(&[self.others.has_lines(place, nth)], local % 64)
                };
                if is_there {
                    let case = if call.copies.is_some() { 0 } else { MAX_CASES };
                    let callset = self.calls.place(person, modality)?;
                    self.calls.add(row, callset, Question { test, case })?;
                }
            }
        }
        let allele_of = |row: u32| {
            let found = found.get(usize::try_from(row).ok()?)?;
            Some((found.allele.pos_0based, &found.allele.allele_uid))
        };
        let each = |out: &mut Vec<_>, row, question: Question, reads: Option<&CallReads>| {
            out.extend(reads.map(|reads| (row, question.test, *reads)));
        };
        let read = self.calls.decide(contig, allele_of, each)?;
        for (row, person, reads) in read.into_iter().flatten() {
            let found = usize::try_from(row).ok().and_then(|row| found.get_mut(row));
            let slot = found.and_then(|found| found.reads.get_mut(usize::from(person)));
            if let Some(slot) = slot {
                *slot = Reads::Counted(reads);
            }
        }
        Ok(())
    }
}

fn persons_of(trios: &[Trio], allele: &NewAllele) -> Vec<GlobalSubjectId> {
    let trio = usize::try_from(allele.trio)
        .ok()
        .and_then(|nth| trios.get(nth));
    trio.map_or_else(Vec::new, |trio| trio.persons().to_vec())
}

fn without_allele<'k>(
    person: GlobalSubjectId,
    call: &PersonCall,
    mut known: impl Iterator<Item = &'k KnownReads>,
) -> Result<Reads, CoreError> {
    if let Some((allele, depth)) = call.witness {
        // A witness does not tell a `DP` of 0 from a missing one.
        let depth = Some(depth).filter(|depth| *depth > 0);
        return Ok(Reads::Counted(CallReads::of_counts(depth, Some(allele))));
    }
    let (stripe, local) = (person.stripe_id()?, person.local_id().0.into());
    let is_known = known.any(|known| {
        known.stripe == stripe
            && Some(known.modality) == call.modality
            && has_bit(&known.depths, local)
    });
    Ok(if is_known { Reads::Few } else { Reads::Unknown })
}
