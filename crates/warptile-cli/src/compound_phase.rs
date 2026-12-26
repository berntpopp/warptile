//! What only the capsules know of a genotype: its phase set, and the other `ALT` alleles of its line.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use rayon::prelude::*;
use warptile_capsule::{CapsuleMode, WarpCapsuleReader};
use warptile_catalog::{AlleleCarrier, CallsetStatus, WarptileEngine};
use warptile_core::{
    AlleleUid, CallsetId, CapsuleVariantRecord, ContigId, CoreError, ExtTagValue, GlobalSubjectId,
    LocusAnchor, ModalitySlot, PartitionKind,
};
use warptile_io::vcf_tags::{TAG_LINE_ID, source_allele};

use crate::compound_pairs::{PhaseSet, SourceLine};
use crate::store_meta::StoreMeta;

/// Capsules decoded together, per worker thread.
const CAPSULES_PER_THREAD: usize = 8;

/// Whether phased genotypes of a callset belong together.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sets {
    /// The file has no phase sets, so all on a chromosome do.
    None,
    /// The file has them. They are in the capsule.
    InCapsule,
    /// The file has them, or it is not known, and they were not stored.
    Lost,
}

/// Part of a genotype that tiles do not have.
#[derive(Debug, Clone, Default)]
struct Detail {
    /// By the place in the genotype.
    sets: Option<[Option<u32>; 2]>,
    line: Option<SourceLine>,
}

/// Genotypes of a capsule on the current contig.
struct Capsule {
    is_rounded: bool,
    details: HashMap<AlleleUid, Detail>,
}

/// Phase sets of the current callsets.
pub struct PhaseSource<'e> {
    engine: &'e WarptileEngine,
    callsets: HashMap<(GlobalSubjectId, ModalitySlot), (CallsetId, Sets)>,
    contig: Option<ContigId>,
    known: HashMap<CallsetId, Capsule>,
    pub capsules_read: u64,
}

impl<'e> PhaseSource<'e> {
    pub fn new(engine: &'e WarptileEngine, meta: &StoreMeta) -> Self {
        // Without `.warp` capsules, a stored version has no phase sets and lines either.
        let has_capsules = !engine.storage_profile().is_locus_only();
        let mut by_header = HashMap::new();
        let mut callsets = HashMap::new();
        for (id, callset) in engine.callsets() {
            if callset.status != CallsetStatus::Active
                || callset.partition != PartitionKind::GermlineDiploid
            {
                continue;
            }
            let has_sets = *by_header
                .entry(callset.header_template_sha256)
                .or_insert_with(|| {
                    let digest = callset.header_template_sha256.as_ref();
                    let header = digest.and_then(|digest| meta.headers.get(digest));
                    header.is_none_or(|header| {
                        let mut lines = header.meta_lines().iter();
                        let is_set = |line: &String| {
                            let names = ["##FORMAT=<ID=PS,", "##FORMAT=<ID=PSL,"];
                            names.iter().any(|name| line.starts_with(name))
                        };
                        lines.any(is_set)
                    })
                });
            let sets = match (has_sets, callset.location.filter(|_| has_capsules)) {
                (false, _) => Sets::None,
                (true, Some(_)) => Sets::InCapsule,
                (true, None) => Sets::Lost,
            };
            callsets.insert((callset.subject, callset.modality), (*id, sets));
        }
        Self {
            engine,
            callsets,
            contig: None,
            known: HashMap::new(),
            capsules_read: 0,
        }
    }

    fn callset(&self, carrier: &AlleleCarrier) -> Option<(CallsetId, Sets)> {
        let key = (carrier.subject, carrier.modality);
        self.callsets.get(&key).copied()
    }

    /// The capsule that has the phase set of the genotype of `carrier`, if it was not read yet.
    pub fn missing_for_phase(&self, carrier: &AlleleCarrier) -> Option<CallsetId> {
        carrier.first?;
        let (id, sets) = self.callset(carrier)?;
        (sets == Sets::InCapsule && !self.known.contains_key(&id)).then_some(id)
    }

    /// The capsule that has the source line of the genotype of `carrier`, if it was not read yet.
    pub fn missing_for_line(&self, carrier: &AlleleCarrier) -> Option<CallsetId> {
        let (id, _) = self.callset(carrier)?;
        let is_stored = self.engine.callset(id)?.location.is_some()
            && !self.engine.storage_profile().is_locus_only();
        (is_stored && !self.known.contains_key(&id)).then_some(id)
    }

    /// Phase set of the genotype of `carrier`, and whether the allele is written first. The capsules
    /// that [`Self::missing_for_phase`] names must have been read.
    pub fn phase(&self, carrier: &AlleleCarrier, uid: &AlleleUid) -> Option<(PhaseSet, bool)> {
        let first = carrier.first?;
        let (id, sets) = self.callset(carrier)?;
        let modality = carrier.modality.as_u8();
        let set = match sets {
            Sets::None => None,
            Sets::Lost => return None,
            Sets::InCapsule => {
                let capsule = self.known.get(&id).filter(|c| !c.is_rounded)?;
                let [of_first, of_second] = capsule.details.get(uid)?.sets?;
                if first { of_first } else { of_second }
            }
        };
        Some(((modality, set), first))
    }

    /// Whether the phase of `carrier` cannot be used, as nobody knows its set.
    pub fn is_lost(&self, carrier: &AlleleCarrier) -> bool {
        carrier.first.is_some()
            && self.callset(carrier).is_none_or(|(id, sets)| match sets {
                Sets::None => false,
                Sets::Lost => true,
                Sets::InCapsule => self.known.get(&id).is_some_and(|c| c.is_rounded),
            })
    }

    /// The line of the genotype of `carrier`, if its capsule was read and the line has two `ALT`
    /// alleles.
    pub fn line(&self, carrier: &AlleleCarrier, uid: &AlleleUid) -> Option<&SourceLine> {
        let (id, _) = self.callset(carrier)?;
        self.known.get(&id)?.details.get(uid)?.line.as_ref()
    }

    /// Goes on to `contig`.
    pub fn enter(&mut self, contig: ContigId) {
        if self.contig != Some(contig) {
            self.contig = Some(contig);
            self.known.clear();
        }
    }

    /// Reads what `callsets` have about `alleles` on the current contig.
    ///
    /// # Errors
    /// Returns storage, decryption and decoding errors.
    pub async fn read(
        &mut self,
        callsets: &BTreeSet<CallsetId>,
        alleles: &BTreeSet<AlleleUid>,
    ) -> Result<(), CoreError> {
        let Some(contig) = self.contig else {
            return Ok(());
        };
        let callsets: Vec<CallsetId> = callsets.iter().copied().collect();
        let batch = rayon::current_num_threads().saturating_mul(CAPSULES_PER_THREAD);
        for callsets in callsets.chunks(batch.max(1)) {
            let mut stored = Vec::with_capacity(callsets.len());
            for id in callsets {
                stored.push((*id, self.engine.read_callset_capsule(*id).await?));
            }
            let engine = self.engine;
            let read = stored.par_iter().map(|(id, bytes)| {
                let cryptor = engine.cryptor().map(|c| &**c);
                let reader = WarpCapsuleReader::open(bytes, cryptor)?;
                let records = reader.read_contig(contig)?.records;
                let capsule = Capsule {
                    is_rounded: reader.mode() == CapsuleMode::QuantizedBiobank,
                    details: details(&records, alleles),
                };
                Ok((*id, capsule))
            });
            let read: Vec<(CallsetId, Capsule)> = read.collect::<Result<_, CoreError>>()?;
            self.capsules_read = self.capsules_read.saturating_add(count(read.len()));
            self.known.extend(read);
        }
        Ok(())
    }

    /// Number of current callsets by what is known of their phase sets.
    pub fn describe(&self) -> serde_json::Value {
        let mut counts: BTreeMap<&str, u64> = BTreeMap::new();
        for (_, sets) in self.callsets.values() {
            let name = match sets {
                Sets::None => "without_phase_sets",
                Sets::InCapsule => "with_phase_sets",
                Sets::Lost => "with_phase_sets_not_stored",
            };
            let count = counts.entry(name).or_default();
            *count = count.saturating_add(1);
        }
        serde_json::json!(counts)
    }
}

fn count(len: usize) -> u64 {
    u64::try_from(len).unwrap_or(u64::MAX)
}

fn details(
    records: &[CapsuleVariantRecord],
    alleles: &BTreeSet<AlleleUid>,
) -> HashMap<AlleleUid, Detail> {
    let mut out: HashMap<AlleleUid, Detail> = HashMap::new();
    for record in records {
        let alt = record.source_alt_index.max(1);
        if !record.gt.alleles.contains(&Some(alt)) || !alleles.contains(&record.allele_uid) {
            continue;
        }
        let detail = out.entry(record.allele_uid).or_default();
        if detail.sets.is_none() && record.gt.phased {
            detail.sets = phase_sets(record);
        }
        if detail.line.is_none() {
            detail.line = source_line(record, alt);
        }
    }
    out
}

/// Phase set of each copy. All phased genotypes without a set are in one, as the `VCF` specification
/// says.
fn phase_sets(record: &CapsuleVariantRecord) -> Option<[Option<u32>; 2]> {
    match *record.phase.psl.as_slice() {
        [] => Some([record.phase.phase_set; 2]),
        [first, second] => Some([Some(first), Some(second)]),
        _ => None,
    }
}

fn source_line(record: &CapsuleVariantRecord, alt: u16) -> Option<SourceLine> {
    let &[Some(first), Some(second)] = record.gt.alleles.as_slice() else {
        return None;
    };
    if first == second || first == 0 || second == 0 {
        return None;
    }
    // Trimming can have moved the allele; the source position is 1-based.
    let pos = match (source_allele(record), &record.anchor) {
        (Some((pos, _, _)), _) => pos.saturating_sub(1),
        (None, LocusAnchor::Linear { pos_0based, .. }) => *pos_0based,
        _ => return None,
    };
    let line = record
        .ext_tags
        .iter()
        .find_map(|(name, value)| match value {
            ExtTagValue::Int(line) if name == TAG_LINE_ID => Some(*line),
            _ => None,
        });
    Some(SourceLine {
        pos,
        line,
        alt,
        alleles: [first, second],
    })
}
