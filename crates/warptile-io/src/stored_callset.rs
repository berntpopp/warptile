//! Genotypes of a stored callset, read from its capsule.
//!
//! The tiles only have the current callset of each person and technology. Any other one is read here,
//! contig by contig: for a comparison, to look up chosen alleles, or to make it the current one.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use warptile_capsule::{CapsuleContigData, CapsuleMode, SiteCalls, WarpCapsuleReader};
use warptile_catalog::{CallsetSubmission, Fact, allele_linear_locus, derive_callset_facts};
use warptile_core::{
    AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord, ContigId, ContigPloidyKind,
    CoreError, LocusAnchor, PartitionKind, PloidyException, ReferenceBlockInterval,
};

use crate::site_list::SiteList;
use crate::vcf_ingest::ploidy_exception;

/// Positions of the lines of a site list, to be used for all capsules of its bulk load.
#[derive(Debug, Clone)]
pub struct ListedPositions {
    list_id: u64,
    lines: u32,
    callsets: BTreeSet<CallsetId>,
    /// Ascending and distinct.
    by_contig: BTreeMap<ContigId, Vec<u32>>,
}

impl ListedPositions {
    /// Collects the positions of `list`.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn of(list: &SiteList<'_>) -> Result<Self, CoreError> {
        let mut by_contig: BTreeMap<ContigId, Vec<u32>> = BTreeMap::new();
        for block in list.blocks() {
            for site in block?.into_iter().flatten() {
                by_contig
                    .entry(site.contig)
                    .or_default()
                    .push(site.pos_0based);
            }
        }
        for positions in by_contig.values_mut() {
            positions.sort_unstable();
            positions.dedup();
        }
        Ok(Self {
            list_id: list.list_id(),
            lines: list.lines(),
            callsets: list.callsets().clone(),
            by_contig,
        })
    }

    fn owns(&self, calls: &SiteCalls, callset: CallsetId) -> bool {
        (calls.list_id(), calls.lines()) == (self.list_id, self.lines)
            && self.callsets.contains(&callset)
    }

    /// Replaces hom-ref runs by one block per line. A run ends at every line without a call, so all
    /// lines inside it are called.
    pub(crate) fn expand(&self, blocks: &[ReferenceBlockInterval]) -> Vec<ReferenceBlockInterval> {
        let mut out = Vec::with_capacity(blocks.len());
        for block in blocks {
            if !block.attrs.sites_only {
                out.push(*block);
                continue;
            }
            let listed = self.by_contig.get(&block.contig);
            let listed = listed.map(Vec::as_slice).unwrap_or_default();
            let from = listed.partition_point(|&p| p < block.start_0based);
            let to = listed.partition_point(|&p| p < block.end_0based_excl);
            for &pos in listed.get(from..to).unwrap_or_default() {
                let mut site = *block;
                site.start_0based = pos;
                site.end_0based_excl = pos.saturating_add(1);
                site.attrs.sites_only = false;
                out.push(site);
            }
        }
        out
    }
}

/// What a stored callset says about one allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StoredCall {
    /// The person has the allele.
    Carrier {
        /// Copies; `0` for a somatic or mitochondrial fraction without a called genotype.
        dosage: u8,
        /// Every copy has it.
        hom: bool,
        /// Genotype quality, `None` when missing.
        gq: Option<u8>,
        /// The `FILTER` of the line is `PASS` or missing.
        pass: bool,
    },
    /// The position is called, and without the allele.
    NotCarrier,
    /// The file has the position, with a missing genotype.
    NoCall,
    /// The file says nothing about the position, or has a missing genotype there that was not stored:
    /// a bulk load and `--collapse-hom-ref` leave these out.
    NotCovered,
}

impl StoredCall {
    /// Whether the person has the allele; `None` where that is not known.
    #[must_use]
    pub const fn carries(self) -> Option<bool> {
        match self {
            Self::Carrier { .. } => Some(true),
            Self::NotCarrier => Some(false),
            Self::NoCall | Self::NotCovered => None,
        }
    }
}

/// A callset whose capsule is open.
#[derive(Debug)]
pub struct StoredCallset<'a> {
    reader: WarpCapsuleReader<'a>,
    listed: Option<&'a ListedPositions>,
}

impl<'a> StoredCallset<'a> {
    /// `listed` is the site list that the capsule names, see [`WarpCapsuleReader::site_calls`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the capsule names another list, or one that is not given.
    pub fn new(
        reader: WarpCapsuleReader<'a>,
        listed: Option<&'a ListedPositions>,
    ) -> Result<Self, CoreError> {
        let callset = reader.header().callset_id;
        if let Some(calls) = reader.site_calls()
            && !listed.is_some_and(|l| l.owns(calls, callset))
        {
            return Err(CoreError::Codec(format!(
                "site list {} is not that of callset {}",
                calls.list_id(),
                callset.0
            )));
        }
        Ok(Self { reader, listed })
    }

    /// The open capsule.
    #[must_use]
    pub const fn reader(&self) -> &WarpCapsuleReader<'a> {
        &self.reader
    }

    /// Whether the capsule has rounded qualities and depths.
    #[must_use]
    pub fn is_quantized(&self) -> bool {
        self.reader.mode() == CapsuleMode::QuantizedBiobank
    }

    /// Everything the capsule holds about `contig`, with hom-ref runs expanded to their lines.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for runs whose lines were never stored, and decoding errors.
    pub fn contig(&self, contig: ContigId) -> Result<CapsuleContigData, CoreError> {
        let mut data = self.reader.read_contig(contig)?;
        if data.ref_blocks.iter().any(|b| b.attrs.sites_only) {
            let listed = self
                .listed
                .filter(|_| self.reader.site_calls().is_some())
                .ok_or_else(|| {
                    CoreError::Codec(format!(
                        "callset {} was bulk-loaded by an older release, which did not store the \
                         sites of its hom-ref calls; load its file again",
                        self.reader.header().callset_id.0
                    ))
                })?;
            data.ref_blocks = listed.expand(&data.ref_blocks);
        }
        Ok(data)
    }

    fn empty_submission(&self) -> CallsetSubmission {
        let header = self.reader.header();
        CallsetSubmission::new(
            header.callset_id,
            header.subject,
            header.modality,
            self.reader.partition(),
        )
    }

    /// Identifier of the site list of a bulk load.
    #[must_use]
    pub fn site_list(&self) -> Option<u64> {
        self.reader.site_calls().map(SiteCalls::list_id)
    }

    /// Fails if the capsule lacks something that counts depend on: the allele fractions of somatic and
    /// mitochondrial calls in a quantized one. `kinds` are the ploidies of the contigs.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] naming it.
    pub fn check_usable(
        &self,
        kinds: &BTreeMap<ContigId, ContigPloidyKind>,
    ) -> Result<(), CoreError> {
        if !self.is_quantized() {
            return Ok(());
        }
        let has_mitochondrial = self.reader.directory().iter().any(|entry| {
            entry.record_count > 0
                && kinds.get(&entry.contig) == Some(&ContigPloidyKind::Mitochondrial)
        });
        let lost = if self.reader.partition() == PartitionKind::SomaticDisjoint {
            "somatic"
        } else if has_mitochondrial {
            "mitochondrial"
        } else {
            return Ok(());
        };
        Err(CoreError::Codec(format!(
            "callset {} was stored with rounded values, without the allele fractions of {lost} \
             calls; load its file again to make it current",
            self.reader.header().callset_id.0
        )))
    }

    /// The callset as [`warptile_catalog::WarptileEngine::use_callset`] takes it, without capsule
    /// bytes. `kinds` are the ploidies of the contigs.
    ///
    /// A quantized capsule gives rounded qualities and depths, see [`Self::is_quantized`].
    ///
    /// # Errors
    /// Returns the errors of [`Self::check_usable`] and [`Self::contig`].
    pub fn submission(
        &self,
        kinds: &BTreeMap<ContigId, ContigPloidyKind>,
    ) -> Result<CallsetSubmission, CoreError> {
        self.check_usable(kinds)?;
        let mut out = self.empty_submission();
        for contig in self.reader.list_contigs() {
            let mut data = self.contig(contig)?;
            if self.is_quantized() {
                let kind = kinds.get(&contig).copied();
                let kind = kind.unwrap_or(ContigPloidyKind::Autosome);
                for record in &mut data.records {
                    let called = ploidy_exception(kind, record.gt.called_ploidy())?;
                    record.ploidy_override = called
                        .filter(|&p| !record.is_reference_site() || p == PloidyException::Haploid);
                }
            }
            out.records.append(&mut data.records);
            out.ref_blocks.append(&mut data.ref_blocks);
            out.spanning_deletions.append(&mut data.spanning_deletions);
            out.witnesses.append(&mut data.witnesses);
        }
        Ok(out)
    }

    /// What the callset says about each of `alleles`, in their order. Decodes only the contigs that
    /// these are on.
    ///
    /// Several lines with one allele count as in the store. An allele that is not in the file is
    /// [`StoredCall::NotCarrier`] where a line or a reference block calls its position.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] for an allele without a position on a contig, and
    /// decoding errors.
    pub fn calls(&self, alleles: &[AlleleUid]) -> Result<Vec<StoredCall>, CoreError> {
        let mut wanted: BTreeMap<ContigId, Vec<(usize, AlleleUid, u32)>> = BTreeMap::new();
        for (i, uid) in alleles.iter().enumerate() {
            let (contig, pos, _) = allele_linear_locus(uid).ok_or_else(|| {
                CoreError::InvalidAllele("an allele of a graph has no position".to_owned())
            })?;
            wanted.entry(contig).or_default().push((i, *uid, pos));
        }
        let mut out = vec![StoredCall::NotCovered; alleles.len()];
        for (contig, wanted) in wanted {
            let positions: BTreeSet<u32> = wanted.iter().map(|w| w.2).collect();
            let mut data = self.contig(contig)?;
            data.records
                .retain(|r| linear_pos(r).is_some_and(|p| positions.contains(&p)));
            let calls = self.index(data)?;
            for (i, uid, pos) in wanted {
                if let Some(slot) = out.get_mut(i) {
                    *slot = calls.call(&uid, pos);
                }
            }
        }
        Ok(out)
    }

    /// Prepares the content of one contig, from [`Self::contig`], for looking up alleles.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] for an allele that disagrees with its position.
    pub fn index(&self, data: CapsuleContigData) -> Result<ContigCalls, CoreError> {
        let mut sub = self.empty_submission();
        sub.records = data.records;
        // The threshold only matters for reference evidence, which is not used here.
        let facts = derive_callset_facts(&sub, 0)?;
        let carried = facts.into_iter().filter_map(|(_, fact)| match fact {
            Fact::Call(call) => Some((
                call.allele_uid,
                StoredCall::Carrier {
                    dosage: call.dosage,
                    hom: call.hom,
                    gq: (call.gq > 0 || call.zero_gq).then_some(call.gq),
                    pass: call.pass,
                },
            )),
            _ => None,
        });
        let carried = carried.collect();
        let mut lines: BTreeMap<u32, bool> = BTreeMap::new();
        for record in &sub.records {
            if let Some(pos) = linear_pos(record) {
                *lines.entry(pos).or_default() |= record.gt.called_ploidy() > 0;
            }
        }
        let blocks = data.ref_blocks.iter().map(|b| {
            let called = b.band != CallabilityBand::Band0Uncallable;
            (b.start_0based, b.end_0based_excl, called)
        });
        let spans = data.spanning_deletions.iter();
        Ok(ContigCalls {
            records: sub.records,
            carried,
            lines,
            blocks: Intervals::new(blocks.collect()),
            deleted: Intervals::new(
                spans
                    .map(|s| (s.start_0based, s.end_0based_excl, true))
                    .collect(),
            ),
        })
    }
}

/// Position of the record of an allele with an anchor on a contig.
const fn linear_pos(record: &CapsuleVariantRecord) -> Option<u32> {
    match record.anchor {
        LocusAnchor::Linear { pos_0based, .. } => Some(pos_0based),
        LocusAnchor::RegionRepeat { start_0based, .. } => Some(start_0based),
        LocusAnchor::GraphSnarl { .. } => None,
    }
}

/// Calls of one callset on one contig.
#[derive(Debug)]
pub struct ContigCalls {
    records: Vec<CapsuleVariantRecord>,
    carried: HashMap<AlleleUid, StoredCall>,
    /// Whether some line at the position calls an allele.
    lines: BTreeMap<u32, bool>,
    blocks: Intervals,
    /// Bases that a called deletion removes.
    deleted: Intervals,
}

impl ContigCalls {
    /// Every carried allele once, by position, with a record that has it.
    #[must_use]
    pub fn carried(&self) -> BTreeMap<(u32, AlleleUid), &CapsuleVariantRecord> {
        let mut out = BTreeMap::new();
        for record in &self.records {
            if let Some(pos) = linear_pos(record)
                && self.carried.contains_key(&record.allele_uid)
            {
                out.entry((pos, record.allele_uid)).or_insert(record);
            }
        }
        out
    }

    /// What the callset says about the allele `uid` at `pos`.
    #[must_use]
    pub fn call(&self, uid: &AlleleUid, pos: u32) -> StoredCall {
        if let Some(call) = self.carried.get(uid) {
            return *call;
        }
        let line = self.lines.get(&pos).copied();
        // Explicit statements go before a deletion that is written elsewhere.
        match line.max(self.blocks.at(pos)).or(self.deleted.at(pos)) {
            Some(true) => StoredCall::NotCarrier,
            Some(false) => StoredCall::NoCall,
            None => StoredCall::NotCovered,
        }
    }
}

/// Intervals with a mark, for the largest mark at a position.
#[derive(Debug)]
struct Intervals {
    /// Start, end and mark, by start.
    sorted: Vec<(u32, u32, bool)>,
    /// Largest end up to each interval.
    reach: Vec<u32>,
}

impl Intervals {
    fn new(mut sorted: Vec<(u32, u32, bool)>) -> Self {
        sorted.sort_unstable();
        let mut end = 0;
        let reach = sorted.iter().map(|i| {
            end = end.max(i.1);
            end
        });
        let reach = reach.collect();
        Self { sorted, reach }
    }

    fn at(&self, pos: u32) -> Option<bool> {
        let count = self.sorted.partition_point(|i| i.0 <= pos);
        let candidates = self.sorted.iter().zip(&self.reach).take(count).rev();
        candidates
            .take_while(|(_, reach)| **reach > pos)
            .filter(|((_, end, _), _)| *end > pos)
            .map(|((_, _, mark), _)| *mark)
            .max()
    }
}

#[cfg(test)]
#[path = "stored_callset_tests.rs"]
mod tests;
