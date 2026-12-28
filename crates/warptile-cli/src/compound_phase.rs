//! What only the capsules know of a genotype: its phase set, and the other `ALT` alleles of its line.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use rayon::prelude::*;
use tokio::runtime::Handle;
use warptile_capsule::{StoredCall, WarpCapsuleReader};
use warptile_catalog::{
    AlleleCarrier, CallsetStatus, CarriedCopies, WarptileEngine, allele_linear_locus,
};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CallsetId, ContigId, CoreError, ExtTagValue, GlobalSubjectId,
    LocusAnchor, ModalitySlot, PartitionKind,
};
use warptile_io::vcf_tags::{TAG_LINE_ID, parse_source_allele};

use crate::compound_pairs::{PhaseSet, SourceLine};
use crate::store_meta::StoreMeta;

/// Capsules decoded together, per worker thread.
const CAPSULES_PER_THREAD: usize = 8;
/// Genotypes held at a time, which bounds the memory. They take 16 bytes each.
const MAX_HELD: usize = 1 << 24;
/// Selected alleles from which no other contig is looked up together with those before.
const ALLELES_AT_ONCE: usize = 1 << 21;
/// Stands for the set of all phased genotypes without one.
const UNNAMED: u32 = u32::MAX;

/// Whether phased genotypes of a callset belong together.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sets {
    /// The file has no phase sets, so all on a chromosome do.
    None,
    /// The file has them, and there is a capsule.
    InCapsule,
    /// The file has them, or it is not known, and they were not stored.
    Lost,
}

/// A current callset.
#[derive(Debug, Clone, Copy)]
struct Callset {
    id: CallsetId,
    sets: Sets,
    has_capsule: bool,
    /// Genotypes that are not phased can have `PGT` and `PID`.
    has_groups: bool,
}

/// Name of a phase set in a capsule.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
enum SetName {
    /// `PS` or `PSL`
    Number(u32),
    /// `PS` that is no number.
    Text(String),
    /// `PID`
    Group(String),
}

/// Phase of a genotype.
#[derive(Debug, Clone, Copy)]
struct Phased {
    /// Place of the allele in [`Alleles`].
    allele: u32,
    /// The phase set by the place in the genotype.
    sets: [u32; 2],
    /// Which place the allele has if the genotype itself is not phased.
    first: Option<bool>,
}

/// A position on one of the contigs, in their order.
fn spot(contig: ContigId, pos: u32) -> u64 {
    u64::from(contig.0) << 32 | u64::from(pos)
}

/// Genotypes of a capsule in a part of the genome.
struct Capsule {
    /// First and last [`spot`].
    part: (u64, u64),
    keeps_sets: bool,
    /// Ascending by allele, each once.
    phased: Vec<Phased>,
    lines: Vec<(u32, SourceLine)>,
}

/// Selected alleles of some contigs.
#[derive(Default)]
struct Alleles {
    places: AlleleUidHashMap<u32>,
    /// The [`spot`] by place.
    spots: Vec<u64>,
    /// Ascending positions, each once.
    positions: BTreeMap<ContigId, Vec<u32>>,
}

impl Alleles {
    /// Takes the alleles of whole contigs from windows in their order until there are enough.
    fn new<'a, A>(windows: impl Iterator<Item = (ContigId, A)>) -> Self
    where
        A: IntoIterator<Item = &'a AlleleUid>,
    {
        let mut out = Self::default();
        let mut place = 0_u32;
        for (contig, alleles) in windows {
            if out.spots.len() >= ALLELES_AT_ONCE && !out.positions.contains_key(&contig) {
                break;
            }
            let positions = out.positions.entry(contig).or_default();
            for uid in alleles {
                let Some((_, pos, _)) = allele_linear_locus(uid) else {
                    continue;
                };
                out.places.insert(*uid, place);
                out.spots.push(spot(contig, pos));
                positions.push(pos);
                place = place.saturating_add(1);
            }
        }
        for positions in out.positions.values_mut() {
            positions.sort_unstable();
            positions.dedup();
        }
        out
    }

    /// The positions between two spots by contig.
    fn positions_in(&self, (from, until): (u64, u64)) -> impl Iterator<Item = (ContigId, &[u32])> {
        let parts = self.positions.iter().map(move |(contig, all)| {
            let start = all.partition_point(|pos| spot(*contig, *pos) < from);
            let end = all.partition_point(|pos| spot(*contig, *pos) <= until);
            (*contig, all.get(start..end).unwrap_or_default())
        });
        parts.filter(|(_, positions)| !positions.is_empty())
    }

    fn is_until(&self, place: u32, until: u64) -> bool {
        let place = usize::try_from(place).ok();
        let spot = place.and_then(|place| self.spots.get(place));
        spot.is_some_and(|spot| *spot <= until)
    }

    /// The last spot, or `from` if there is none behind it.
    fn last_from(&self, from: u64) -> u64 {
        self.spots.iter().copied().max().unwrap_or(from).max(from)
    }
}

/// Phase sets of the current callsets.
pub struct PhaseSource<'e> {
    engine: &'e WarptileEngine,
    callsets: HashMap<(GlobalSubjectId, ModalitySlot), Callset>,
    contig: Option<ContigId>,
    alleles: Alleles,
    /// How far a capsule is read at once.
    reach: u64,
    known: HashMap<CallsetId, Capsule>,
    pub capsules_read: u64,
}

/// What the header of a file declares.
#[derive(Debug, Clone, Copy)]
struct Declared {
    sets: bool,
    groups: bool,
}

impl Declared {
    fn of(meta: &StoreMeta, digest: Option<&[u8; 32]>) -> Self {
        let Some(header) = digest.and_then(|digest| meta.headers.get(digest)) else {
            return Self {
                sets: true,
                groups: false,
            };
        };
        let has = |key: &str| {
            let start = format!("##FORMAT=<ID={key},");
            header.meta_lines().iter().any(|l| l.starts_with(&start))
        };
        Self {
            sets: ["PS", "PSL", "PID"].into_iter().any(has),
            groups: has("PGT") && has("PID"),
        }
    }
}

impl<'e> PhaseSource<'e> {
    pub fn new(
        engine: &'e WarptileEngine,
        meta: &StoreMeta,
        persons: Option<&BTreeSet<GlobalSubjectId>>,
    ) -> Self {
        // Without `.warp` capsules, a stored version has no phase sets and lines either.
        let has_capsules = !engine.storage_profile().is_locus_only();
        let mut by_header = HashMap::new();
        let mut callsets = HashMap::new();
        let mut insert = |id: CallsetId, callset: warptile_catalog::CallsetDescriptor| {
            if callset.status != CallsetStatus::Active
                || callset.partition != PartitionKind::GermlineDiploid
            {
                return;
            }
            let digest = callset.header_template_sha256;
            let declared = *by_header
                .entry(digest)
                .or_insert_with(|| Declared::of(meta, digest.as_ref()));
            let has_capsule = has_capsules && callset.location.is_some();
            let entry = Callset {
                id,
                sets: match (declared.sets, has_capsule) {
                    (false, _) => Sets::None,
                    (true, true) => Sets::InCapsule,
                    (true, false) => Sets::Lost,
                },
                has_capsule,
                has_groups: declared.groups && has_capsule,
            };
            callsets.insert((callset.subject, callset.modality), entry);
        };
        if let Some(persons) = persons {
            for &subject in persons {
                for id in engine.callsets_for_subject(subject) {
                    if let Some(callset) = engine.callset(id) {
                        insert(id, callset);
                    }
                }
            }
        } else {
            for (id, callset) in engine.callsets() {
                insert(id, callset);
            }
        }
        Self {
            engine,
            callsets,
            contig: None,
            alleles: Alleles::default(),
            reach: u64::MAX,
            known: HashMap::new(),
            capsules_read: 0,
        }
    }

    fn callset(&self, carrier: &AlleleCarrier) -> Option<&Callset> {
        self.callsets.get(&(carrier.subject, carrier.modality))
    }

    fn is_known(&self, id: CallsetId, (first, last): (u32, u32)) -> bool {
        let (Some(contig), Some(capsule)) = (self.contig, self.known.get(&id)) else {
            return false;
        };
        let (from, until) = capsule.part;
        from <= spot(contig, first) && spot(contig, last) <= until
    }

    /// Whether the genotype of `carrier` can be phased with others.
    pub fn is_perhaps_phased(&self, carrier: &AlleleCarrier) -> bool {
        carrier.first.is_some() || self.callset(carrier).is_some_and(|c| c.has_groups)
    }

    /// The capsule that has the phase set of the genotype of `carrier`, if it was not read yet for
    /// the positions `gene`, the first and the last.
    pub fn missing_for_phase(
        &self,
        carrier: &AlleleCarrier,
        gene: (u32, u32),
    ) -> Option<CallsetId> {
        let callset = self.callset(carrier)?;
        let is_there = if carrier.first.is_some() {
            callset.sets == Sets::InCapsule
        } else {
            callset.has_groups
        };
        (is_there && !self.is_known(callset.id, gene)).then_some(callset.id)
    }

    /// The capsule that has the source line of the genotype of `carrier`, if it was not read yet.
    pub fn missing_for_line(&self, carrier: &AlleleCarrier, gene: (u32, u32)) -> Option<CallsetId> {
        let callset = self.callset(carrier)?;
        (callset.has_capsule && !self.is_known(callset.id, gene)).then_some(callset.id)
    }

    fn phased(&self, callset: &Callset, uid: &AlleleUid) -> Option<&Phased> {
        let capsule = self.known.get(&callset.id).filter(|c| c.keeps_sets)?;
        let place = self.alleles.places.get(uid)?;
        let at = capsule.phased.binary_search_by_key(place, |p| p.allele);
        capsule.phased.get(at.ok()?)
    }

    /// Phase set of the genotype of `carrier`, and whether the allele is written first. The capsules
    /// that [`Self::missing_for_phase`] names must have been read.
    pub fn phase(&self, carrier: &AlleleCarrier, uid: &AlleleUid) -> Option<(PhaseSet, bool)> {
        let callset = self.callset(carrier)?;
        let (set, first) = match (carrier.first, callset.sets) {
            (Some(first), Sets::None) => (UNNAMED, first),
            (Some(first), Sets::InCapsule) => {
                let [of_first, of_second] = self.phased(callset, uid)?.sets;
                (if first { of_first } else { of_second }, first)
            }
            (None, _) if carrier.copies == CarriedCopies::One && callset.has_groups => {
                let phased = self.phased(callset, uid)?;
                (phased.sets[0], phased.first?)
            }
            (Some(_), Sets::Lost) | (None, _) => return None,
        };
        let name = Some(set).filter(|set| *set != UNNAMED);
        Some(((carrier.modality.as_u8(), name), first))
    }

    /// Whether the phase of `carrier` cannot be used, as nobody knows its set.
    pub fn is_lost(&self, carrier: &AlleleCarrier) -> bool {
        carrier.first.is_some()
            && self
                .callset(carrier)
                .is_none_or(|callset| match callset.sets {
                    Sets::None => false,
                    Sets::Lost => true,
                    Sets::InCapsule => self.known.get(&callset.id).is_some_and(|c| !c.keeps_sets),
                })
    }

    /// The line of the genotype of `carrier`, if its capsule was read and the line has two `ALT`
    /// alleles.
    pub fn line(&self, carrier: &AlleleCarrier, uid: &AlleleUid) -> Option<&SourceLine> {
        let capsule = self.known.get(&self.callset(carrier)?.id)?;
        let place = self.alleles.places.get(uid)?;
        let at = capsule
            .lines
            .binary_search_by_key(place, |(allele, _)| *allele);
        capsule.lines.get(at.ok()?).map(|(_, line)| line)
    }

    /// Goes on to `contig`. `windows` has the selected alleles of it and of all contigs behind it,
    /// in this order.
    pub fn enter<'a, A>(&mut self, contig: ContigId, windows: impl Iterator<Item = (ContigId, A)>)
    where
        A: IntoIterator<Item = &'a AlleleUid>,
    {
        self.contig = Some(contig);
        self.reach = u64::MAX;
        if !self.alleles.positions.contains_key(&contig) {
            self.known.clear();
            self.alleles = Alleles::new(windows);
        }
    }

    /// Reads what `callsets` have about the selected alleles from the position `from` to `last`, and
    /// about later ones as far as there is room for them, also on the next contigs, as it takes long
    /// to decompress a capsule. Nothing before `from` is needed again.
    ///
    /// # Errors
    /// Returns storage, decryption and decoding errors.
    pub fn read(
        &mut self,
        callsets: &BTreeSet<CallsetId>,
        (from, last): (u32, u32),
    ) -> Result<(), CoreError> {
        let Some(contig) = self.contig.filter(|_| !callsets.is_empty()) else {
            return Ok(());
        };
        let (from, last) = (spot(contig, from), spot(contig, last));
        let runtime = Handle::try_current().map_err(|e| CoreError::Storage(e.to_string()))?;
        let callsets: Vec<CallsetId> = callsets.iter().copied().collect();
        self.known.retain(|_, capsule| capsule.part.1 >= from);
        let mut until = from.saturating_add(self.reach).max(last);
        let held =
            |known: &HashMap<_, Capsule>| -> usize { known.values().map(|c| c.phased.len()).sum() };
        let batch = rayon::current_num_threads().saturating_mul(CAPSULES_PER_THREAD);
        let mut n_read = 0_usize;
        for callsets in callsets.chunks(batch.max(1)) {
            let (engine, alleles) = (self.engine, &self.alleles);
            let read = |id: &CallsetId| {
                let bytes = runtime.block_on(engine.read_callset_capsule(*id))?;
                let cryptor = engine.cryptor().map(|c| &**c);
                let reader = WarpCapsuleReader::open(&bytes, cryptor)?;
                let part = (from, until);
                let mut capsule = Capsule::new(part, reader.keeps_phase_sets());
                for (contig, positions) in alleles.positions_in(part) {
                    capsule.add(reader.read_stored_calls(contig, positions)?, alleles);
                }
                capsule.finish();
                Ok((*id, capsule))
            };
            // This thread belongs to the runtime, so that it must not wait for it.
            let read: Vec<_> = rayon::scope(|_| {
                let read = callsets.par_iter().map(read);
                read.collect::<Result<_, CoreError>>()
            })?;
            n_read = n_read.saturating_add(read.len());
            self.known.extend(read);
            while until > last && held(&self.known) > MAX_HELD {
                self.reach = until.min(alleles.last_from(from)).saturating_sub(from) / 2;
                until = from.saturating_add(self.reach).max(last);
                for capsule in self.known.values_mut() {
                    capsule.shorten(until, alleles);
                }
            }
        }
        let n_read = u64::try_from(n_read).unwrap_or(u64::MAX);
        self.capsules_read = self.capsules_read.saturating_add(n_read);
        Ok(())
    }

    /// Number of current callsets by what is known of their phase sets.
    pub fn describe(&self) -> serde_json::Value {
        let mut counts: BTreeMap<&str, u64> = BTreeMap::new();
        for callset in self.callsets.values() {
            let name = match callset.sets {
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

impl Capsule {
    fn new(part: (u64, u64), keeps_sets: bool) -> Self {
        Self {
            part,
            keeps_sets,
            phased: Vec::new(),
            lines: Vec::new(),
        }
    }

    /// Adds the genotypes of a contig.
    fn add(&mut self, calls: Vec<StoredCall>, alleles: &Alleles) {
        let mut names: HashMap<SetName, u32> = HashMap::new();
        for call in calls {
            let alt = call.source_alt_index.max(1);
            let Some(place) = alleles.places.get(&call.allele_uid) else {
                continue;
            };
            if !call.gt.alleles.contains(&Some(alt)) {
                continue;
            }
            if let Some((sets, first)) = phase_sets(&call).filter(|_| self.keeps_sets) {
                let sets = sets.map(|name| {
                    let Some(name) = name else {
                        return UNNAMED;
                    };
                    let next = u32::try_from(names.len()).unwrap_or(UNNAMED);
                    *names.entry(name).or_insert(next)
                });
                self.phased.push(Phased {
                    allele: *place,
                    sets,
                    first,
                });
            }
            let line = source_line(&call, alt);
            self.lines.extend(line.map(|line| (*place, line)));
        }
    }

    /// Makes the genotypes searchable.
    fn finish(&mut self) {
        // The first record of an allele counts.
        self.phased.sort_by_key(|p| p.allele);
        self.phased.dedup_by_key(|p| p.allele);
        self.phased.shrink_to_fit();
        self.lines.sort_by_key(|(allele, _)| *allele);
        self.lines.dedup_by_key(|(allele, _)| *allele);
    }

    /// Forgets what is behind the spot `until`.
    fn shorten(&mut self, until: u64, alleles: &Alleles) {
        self.part.1 = self.part.1.min(until);
        self.phased.retain(|p| alleles.is_until(p.allele, until));
        self.phased.shrink_to_fit();
        self.lines
            .retain(|(allele, _)| alleles.is_until(*allele, until));
    }
}

fn text_tag<'c>(call: &'c StoredCall, tag: &str) -> Option<&'c str> {
    call.tags.iter().find_map(|(key, value)| match value {
        ExtTagValue::Str(text) if key == tag => Some(text.as_str()),
        _ => None,
    })
}

/// Phase set of each copy, if the genotype has one, and whether the allele is on the first copy if
/// only `PGT` tells. All phased genotypes without a set are in one, as the `VCF` specification says.
fn phase_sets(call: &StoredCall) -> Option<([Option<SetName>; 2], Option<bool>)> {
    let both = |name: Option<SetName>| [name.clone(), name];
    let group = text_tag(call, "FORMAT:PID").map(|id| SetName::Group(id.to_owned()));
    if !call.gt.phased {
        let is_het =
            matches!(call.gt.alleles.as_slice(), [Some(a), Some(b)] if (*a == 0) != (*b == 0));
        let first = match text_tag(call, "FORMAT:PGT")? {
            "0|1" => false,
            "1|0" => true,
            _ => return None,
        };
        return (is_het && group.is_some()).then(|| (both(group), Some(first)));
    }
    let sets = match *call.phase.psl.as_slice() {
        [] => {
            let number = call.phase.phase_set.map(SetName::Number);
            let text = || text_tag(call, "FORMAT:PS").map(|name| SetName::Text(name.to_owned()));
            both(number.or_else(text).or(group))
        }
        [first, second] => [first, second].map(|set| Some(SetName::Number(set))),
        _ => return None,
    };
    Some((sets, None))
}

fn source_line(call: &StoredCall, alt: u16) -> Option<SourceLine> {
    let &[Some(first), Some(second)] = call.gt.alleles.as_slice() else {
        return None;
    };
    if first == second || first == 0 || second == 0 {
        return None;
    }
    // Trimming can have moved the allele; the source position is 1-based.
    let pos = match (parse_source_allele(&call.tags), &call.anchor) {
        (Some((pos, _, _)), _) => pos.saturating_sub(1),
        (None, LocusAnchor::Linear { pos_0based, .. }) => *pos_0based,
        _ => return None,
    };
    let line = call.tags.iter().find_map(|(name, value)| match value {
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
