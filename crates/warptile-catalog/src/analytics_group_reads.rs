//! Reads of calls without the allele, as far as the tiles know them.
//!
//! A call without the allele that has two or more of its reads, or 3 % of all, has a witness. Who has
//! none is known to have fewer reads only if the file gives the reads of the line, which the caller
//! has to tell.

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_core::{
    AlleleUid, AlleleUidHashMap, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot,
    SubjectStripeId, SubthresholdWitness,
};

use crate::analytics_group_condition::{ConditionRow, GroupVerdict};
use crate::analytics_group_members::{Members, insert, is_in};
use crate::analytics_groups::OpenGenotype;
use crate::facts::Fact;
use crate::query_bits::Bits;
use crate::query_stripe::{StripeScan, load_live_facts};

/// Subjects of one stripe and technology whose file gives the reads of an allele. Each mask has one bit
/// per stripe-local subject, from the lowest bit of the first word on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KnownReads {
    /// The stripe.
    pub stripe: SubjectStripeId,
    /// Technology of the callsets.
    pub modality: ModalitySlot,
    /// Subjects with `AD`: without a witness they have fewer than 2 reads of the allele.
    pub depths: Arc<[u64]>,
    /// Those of them who also have a `DP` above 0: without a witness, less than 3 % of it.
    pub shares: Arc<[u64]>,
}

/// Known reads by allele.
pub type KnownReadsByAllele = AlleleUidHashMap<Vec<KnownReads>>;

/// Subjects without the allele for whom [`GroupVerdict::Open`] leaves a test undecided.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OpenSubjects {
    /// Index of the test.
    pub test: usize,
    /// Number that the condition gave.
    pub case: u16,
    /// The stripe.
    pub stripe: SubjectStripeId,
    /// Technology of the callsets with the genotypes.
    pub modality: ModalitySlot,
    /// One bit per stripe-local subject.
    pub subjects: Vec<u64>,
}

/// Witnesses of a stripe by evidence entry and allele. A repeated one is the one with most reads.
pub(crate) type Witnesses =
    BTreeMap<ModalitySlot, AlleleUidHashMap<BTreeMap<LocalSubjectId, SubthresholdWitness>>>;

impl StripeScan<'_> {
    /// Loads the live witnesses of the stripe.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub(crate) fn load_witnesses(&mut self) -> Result<(), CoreError> {
        let mut found = Witnesses::new();
        let mut add = |modality, local, witness: SubthresholdWitness| {
            let of_allele = found.entry(modality).or_default();
            let of_allele = of_allele.entry(witness.allele_uid).or_default();
            let slot = of_allele.entry(local).or_insert(witness);
            if (witness.ad_alt, witness.dp) > (slot.ad_alt, slot.dp) {
                *slot = witness;
            }
        };
        let hot = self.hot_subjects.as_ref();
        for section in self.sections() {
            for entry in &section.witnesses {
                if hot.is_none_or(|hot| !hot.contains(entry.local.0.into())) {
                    add(section.modality, entry.local, entry.witness);
                }
            }
        }
        if let Some(hot) = hot {
            for fact in load_live_facts(self.ctx, self.window, self.stripe)? {
                if let Fact::Witness(fact) = fact
                    && hot.contains(fact.subject.local_id().0.into())
                {
                    add(fact.modality, fact.subject.local_id(), fact.witness());
                }
            }
        }
        self.witnesses = found;
        Ok(())
    }

    /// Subjects whose genotype comes from the evidence `entry` and lacks the allele.
    fn without_allele(&self, entry: usize) -> Vec<u64> {
        let Some(claimed) = self.state.claimed.get(entry) else {
            return Vec::new();
        };
        let (state, dose) = (&self.state, &self.dose);
        let masks = [&state.dip, &state.hap, &dose.one, &dose.two].map(Bits::as_words);
        let of = |mask: &[u64], nth: usize| mask.get(nth).copied().unwrap_or(0);
        let [dip, hap, one, two] = masks;
        let words = claimed.as_words().iter().enumerate().map(|(nth, claimed)| {
            let hap = if state.has_hap { of(hap, nth) } else { 0 };
            claimed & (of(dip, nth) | hap) & !of(one, nth) & !of(two, nth)
        });
        words.collect()
    }
}

/// Undecided subjects of one allele.
pub(crate) struct OpenLists<'o> {
    pub(crate) genotypes: &'o mut Vec<OpenGenotype>,
    pub(crate) subjects: &'o mut Vec<OpenSubjects>,
}

/// Part of a test that asks for the reads of calls without the allele.
pub(crate) struct ReadsPart<'p> {
    pub(crate) test: usize,
    pub(crate) row: &'p ConditionRow,
    pub(crate) members: &'p Members,
    pub(crate) among: Option<&'p [u64]>,
}

/// Lists the subjects without the allele that `parts` leave open, and passes the number of those that
/// meet a condition to `met`, with the index of the test.
pub(crate) fn add_others(
    scan: &StripeScan<'_>,
    uid: AlleleUid,
    known: Option<&Vec<KnownReads>>,
    parts: &[ReadsPart<'_>],
    open: &mut OpenLists<'_>,
    mut met: impl FnMut(usize, u32),
) {
    for (entry, evidence) in scan.evidence.iter().enumerate() {
        let modality = evidence.modality;
        let others = scan.without_allele(entry);
        if others.iter().all(|word| *word == 0) {
            continue;
        }
        let witnesses = scan.witnesses.get(&modality);
        let witnesses = witnesses.and_then(|by_allele| by_allele.get(&uid));
        let mut with_witness = Vec::new();
        for &local in witnesses.into_iter().flat_map(BTreeMap::keys) {
            insert(&mut with_witness, local);
        }
        let known = known.into_iter().flatten();
        let known: Vec<&KnownReads> = known
            .filter(|k| k.stripe == scan.stripe && k.modality == modality)
            .collect();
        for part in parts {
            // Without a witness: nothing known, few reads, and also a small share.
            let mut masks = [const { Vec::new() }; 3];
            for (nth, others) in others.iter().enumerate() {
                let of = |mask: &[u64]| mask.get(nth).copied().unwrap_or(0);
                let mut left = others & part.members.word(nth) & part.among.map_or(u64::MAX, of);
                left &= !of(&with_witness);
                let all = |of_one: fn(&KnownReads) -> &[u64]| {
                    known.iter().fold(0, |all, k| all | of(of_one(k)))
                };
                let depths = left & all(|k| &k.depths);
                let shares = depths & all(|k| &k.shares);
                for (mask, word) in masks
                    .iter_mut()
                    .zip([left & !depths, depths & !shares, shares])
                {
                    mask.push(word);
                }
            }
            for (subjects, verdict) in masks.into_iter().zip(part.row.without_witness()) {
                let count: u32 = subjects.iter().map(|word| word.count_ones()).sum();
                match verdict {
                    GroupVerdict::Open(case) if count > 0 => open.subjects.push(OpenSubjects {
                        test: part.test,
                        case,
                        stripe: scan.stripe,
                        modality,
                        subjects,
                    }),
                    GroupVerdict::Holds => met(part.test, count),
                    _ => {}
                }
            }
            for (&local, witness) in witnesses.into_iter().flatten() {
                let is_counted = is_in(&others, local)
                    && part.members.contains(local)
                    && part.among.is_none_or(|among| is_in(among, local));
                if is_counted && let GroupVerdict::Open(case) = part.row.noncarrier() {
                    open.genotypes.push(OpenGenotype {
                        test: part.test,
                        subject: GlobalSubjectId::from_stripe_and_local(scan.stripe, local),
                        modality,
                        case,
                        witness: Some(*witness),
                    });
                }
            }
        }
    }
}
