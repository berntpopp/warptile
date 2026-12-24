//! Calls on the record of an allele that are less complete than the call at its position.
//!
//! A file can describe one position on several lines. Callability is kept per position, where the
//! most complete call counts, but the line of an allele alone decides who was called for that allele.
//! An [`OwnFact`] is written for each subject and allele where the two differ.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleFlags, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId, GlobalSubjectId,
    ModalitySlot, PartitionKind, PloidyException, WindowId,
};

use crate::facts::{Fact, SlotKind, WindowFact, record_locus};
use crate::model::CallsetSubmission;

/// Called copies on the record of an allele, where the position has a call of more copies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct OwnFact {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Allele of the record.
    pub allele_uid: AlleleUid,
    /// Called copies, `0` or `1`.
    pub copies: u8,
}

/// Calls at one position that has a record with fewer than two called copies.
#[derive(Default)]
struct Site {
    /// Copies of the most complete genotype.
    most: u8,
    /// A reference block without recorded ploidy covers the position.
    usual: bool,
    /// Copies called on the records of each allele, and whether a single one is recorded as unusual.
    alleles: BTreeMap<AlleleUid, (u8, bool)>,
}

/// The [`Fact::Own`]s of a complete germline callset.
pub(crate) fn own_facts(sub: &CallsetSubmission) -> Vec<WindowFact> {
    if SlotKind::of(sub.partition) != SlotKind::Germline {
        return Vec::new();
    }
    let records = || {
        let germline =
            |rec: &&CapsuleVariantRecord| rec.partition == PartitionKind::GermlineDiploid;
        sub.records.iter().filter(germline).filter_map(|rec| {
            let (contig, pos, _) = record_locus(rec)?;
            Some((rec, (contig, pos), rec.gt.called_ploidy().min(2)))
        })
    };
    let mut sites: BTreeMap<(ContigId, u32), Site> = BTreeMap::new();
    for (rec, locus, copies) in records() {
        if copies < 2 && !rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            let site = sites.entry(locus).or_default();
            site.alleles.entry(rec.allele_uid).or_default();
        }
    }
    if sites.is_empty() {
        return Vec::new();
    }
    for (rec, locus, copies) in records() {
        let Some(site) = sites.get_mut(&locus) else {
            continue;
        };
        site.most = site.most.max(copies);
        if let Some(own) = site.alleles.get_mut(&rec.allele_uid) {
            let unusual = rec.ploidy_override == Some(PloidyException::Haploid);
            *own = (*own).max((copies, unusual));
        }
    }
    let called = sub.ref_blocks.iter();
    for block in called.filter(|b| b.band != CallabilityBand::Band0Uncallable) {
        if block.start_0based >= block.end_0based_excl {
            continue;
        }
        let span = (block.contig, block.start_0based)..(block.contig, block.end_0based_excl);
        for (_, site) in sites.range_mut(span) {
            match block.attrs.ploidy {
                Some(p) => site.most = site.most.max(p.copy_count()),
                None => site.usual = true,
            }
        }
    }
    let mut out = Vec::new();
    for ((contig, pos), site) in sites {
        for (allele_uid, (copies, unusual)) in site.alleles {
            let beaten = site.most > copies || (site.usual && (copies == 0 || unusual));
            if beaten && copies < 2 {
                let own = OwnFact {
                    subject: sub.subject,
                    modality: sub.modality,
                    allele_uid,
                    copies,
                };
                out.push((WindowId::from_linear_pos(contig, pos).0, Fact::Own(own)));
            }
        }
    }
    out
}
