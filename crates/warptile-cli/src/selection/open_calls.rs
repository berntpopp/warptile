//! Genotypes that the tiles leave open, until the capsules of their callsets decide them.
//!
//! The tiles go through one position after the other, and a capsule has one callset. So the genotypes are
//! kept by callset, as differences of a byte or two, until the capsule of each is read once for all of
//! them. Both lists ascend by position there and are merged.

use std::collections::HashMap;

use rayon::prelude::*;
use tokio::runtime::Handle;
use warptile_capsule::{
    CallReads, CapsuleMode, CapsuleOpenOptions, StoredReads, WarpCapsuleReader,
};
use warptile_catalog::{
    CallsetStatus, CallsetSubmission, CapsuleIndex, WarptileEngine, allele_linear_locus,
    deciding_records,
};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, CallsetId, ContigId, CoreError, GlobalSubjectId, ModalitySlot, PartitionKind,
    SubjectStripeId,
};

use crate::filter::MAX_CASES;

/// Bytes of open genotypes kept before the capsules are read, which bounds the memory.
const MAX_BYTES: usize = 128 << 20;
/// Bits of an entry for a test and case below the largest value, which stands for others.
const CODE_BITS: u32 = 4;
const OTHER_CODE: u32 = (1 << CODE_BITS) - 1;

/// What is open about a genotype.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Question {
    /// Number of the condition.
    pub test: u16,
    /// With [`MAX_CASES`] added for a genotype without the allele.
    pub case: u16,
}

impl Question {
    fn code(self) -> u32 {
        u32::from(self.test) << 16 | u32::from(self.case)
    }

    fn of_code(code: u32) -> Self {
        let half = |bits: u32| u16::try_from(bits & 0xffff).unwrap_or(0);
        Self {
            test: half(code >> 16),
            case: half(code),
        }
    }
}

/// A current callset with its open genotypes.
pub(super) struct Callset {
    pub id: CallsetId,
    pub subject: GlobalSubjectId,
    pub modality: ModalitySlot,
    /// Differences between the ascending rows, with [`Question`]s.
    open: WireWriter,
    last_row: u32,
    /// Whether a genotype does not have the allele of its row.
    has_others: bool,
}

/// Genotypes whose reads matter, by callset.
pub(super) struct OpenCalls<'a> {
    engine: &'a WarptileEngine,
    pub(super) capsules: CapsuleIndex<'a>,
    runtime: Handle,
    pub(super) callsets: Vec<Callset>,
    /// Index of the current callset by stripe-local subject, [`u32::MAX`] without one.
    places: HashMap<(SubjectStripeId, ModalitySlot), Vec<u32>>,
    bytes: usize,
}

/// The allele of a row.
pub(super) type OfRow<'u> = (u32, &'u AlleleUid);

impl<'a> OpenCalls<'a> {
    pub fn new(engine: &'a WarptileEngine) -> Result<Self, CoreError> {
        let runtime = Handle::try_current().map_err(|e| CoreError::Storage(e.to_string()))?;
        // This thread belongs to the runtime, so that it must not wait for it.
        let capsules = rayon::scope(|_| runtime.block_on(engine.capsules()))?;
        let mut callsets = Vec::new();
        let mut places: HashMap<_, Vec<u32>> = HashMap::new();
        for (id, callset) in capsules.callsets().iter() {
            if callset.status != CallsetStatus::Active
                || callset.partition == PartitionKind::SomaticDisjoint
            {
                continue;
            }
            let (subject, modality) = (callset.subject, callset.modality);
            let place = places.entry((subject.stripe_id()?, modality)).or_default();
            let local = usize::from(subject.local_id().0);
            place.resize(place.len().max(local + 1), u32::MAX);
            if let Some(place) = place.get_mut(local) {
                *place = u32::try_from(callsets.len()).map_err(|_| overflow("callsets"))?;
            }
            callsets.push(Callset {
                id,
                subject,
                modality,
                open: WireWriter::new(),
                last_row: 0,
                has_others: false,
            });
        }
        Ok(Self {
            engine,
            capsules,
            runtime,
            callsets,
            places,
            bytes: 0,
        })
    }

    /// Whether [`Self::decide`] is due, which bounds the memory.
    pub const fn is_full(&self) -> bool {
        self.bytes >= MAX_BYTES
    }

    /// Index of the current callset of a subject.
    pub fn place(
        &self,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
    ) -> Result<u32, CoreError> {
        let places = self.places.get(&(subject.stripe_id()?, modality));
        let place = places.and_then(|p| p.get(usize::from(subject.local_id().0)));
        let place = place.copied().filter(|place| *place != u32::MAX);
        place
            .ok_or_else(|| CoreError::NotFound(format!("current callset of subject {}", subject.0)))
    }

    /// Adds a genotype for the allele with the number `row`, by ascending row.
    pub fn add(&mut self, row: u32, place: u32, question: Question) -> Result<(), CoreError> {
        let callset = usize::try_from(place).ok();
        let callset = callset.and_then(|place| self.callsets.get_mut(place));
        let callset = callset.ok_or_else(|| CoreError::NotFound(format!("callset {place}")))?;
        let step = row.checked_sub(callset.last_row);
        let step = u64::from(step.ok_or_else(|| overflow("order of open genotypes"))?);
        let code = question.code();
        let before = callset.open.len();
        let short = code.min(OTHER_CODE);
        callset
            .open
            .write_varint_u64(step << CODE_BITS | u64::from(short));
        if short == OTHER_CODE {
            callset.open.write_varint_u64(code.into());
        }
        callset.last_row = row;
        callset.has_others |= question.case >= MAX_CASES;
        self.bytes = self
            .bytes
            .saturating_add(callset.open.len().saturating_sub(before));
        Ok(())
    }

    /// Passes the reads of all genotypes, which are on `contig`, to `each`, and forgets them.
    /// `allele_of` gives the allele of a row. Returns what `each` made of every callset, in the order
    /// of [`Self::callsets`].
    ///
    /// The reads are `None` for a genotype without the allele if its capsule has no line about it.
    pub fn decide<'u, R: Default + Send>(
        &mut self,
        contig: ContigId,
        allele_of: impl Fn(u32) -> Option<OfRow<'u>> + Sync,
        each: impl Fn(&mut R, u32, Question, Option<&CallReads>) + Sync,
    ) -> Result<Vec<R>, CoreError> {
        let decide = |callset: &Callset| {
            let mut out = R::default();
            if callset.open.is_empty() {
                return Ok(out);
            }
            let rows = callset.rows()?;
            let known = |(row, question)| Some((row, question, allele_of(row)?));
            let rows: Vec<_> = rows.into_iter().filter_map(known).collect();
            let mut wanted: Vec<u32> = Vec::with_capacity(rows.len());
            for same in rows.chunk_by(|a, b| a.0 == b.0) {
                let first = same.first().map(|(_, _, (pos, uid))| (*pos, *uid));
                // Graph alleles are always listed.
                let first = first.filter(|(_, uid)| allele_linear_locus(uid).is_some());
                wanted.extend(first.map(|(pos, _)| pos));
            }
            if !wanted.is_sorted() {
                wanted.sort_unstable();
            }
            let reads = self.reads(callset, contig, &wanted)?;
            let mut place = 0_usize;
            let mut last = 0_u32;
            for (row, question, (pos, uid)) in rows {
                let pos = allele_linear_locus(uid).map_or(0, |_| pos);
                if pos < last {
                    place = reads.partition_point(|r| r.pos_0based < pos);
                }
                last = pos;
                while reads.get(place).is_some_and(|r| r.pos_0based < pos) {
                    place += 1;
                }
                let here = reads.get(place..).unwrap_or_default().iter();
                let mut here = here.take_while(|r| r.pos_0based == pos);
                let found = here.find(|r| r.allele_uid.is_none_or(|found| found == *uid));
                if found.is_none() && question.case < MAX_CASES {
                    return Err(CoreError::Codec(format!(
                        "the capsule of callset {} lacks an allele that the tables have",
                        callset.id.0
                    )));
                }
                each(&mut out, row, question, found.map(|r| &r.reads));
            }
            Ok(out)
        };
        // A single callset would otherwise be read in this thread, which belongs to the runtime.
        let decided = rayon::scope(|_| self.callsets.par_iter().map(decide).collect());
        for callset in &mut self.callsets {
            callset.open = WireWriter::new();
            callset.last_row = 0;
            callset.has_others = false;
        }
        self.bytes = 0;
        decided
    }

    /// The reads of a callset at the ascending positions `wanted`, ascending. Runs outside the threads
    /// of the runtime.
    fn reads(
        &self,
        callset: &Callset,
        contig: ContigId,
        wanted: &[u32],
    ) -> Result<Vec<StoredReads>, CoreError> {
        let read = self.capsules.read(callset.id);
        let bytes = self.runtime.block_on(read)?;
        let options = CapsuleOpenOptions {
            skip_ext_tags: true,
            ..CapsuleOpenOptions::default()
        };
        let cryptor = self.engine.cryptor().map(|c| &**c);
        let reader = WarpCapsuleReader::open_with(&bytes, cryptor, options)?;
        let mut found = reader.read_call_reads(contig, wanted, callset.has_others)?;
        if !found.is_sorted_by_key(|r| r.pos_0based) {
            found.sort_by_key(|r| r.pos_0based);
        }
        let is_repeated = |same: &[StoredReads]| {
            let mut later = same.iter().enumerate();
            same.len() > 1
                && later.any(|(nth, a)| {
                    let mut before = same.iter().take(nth);
                    before.any(|b| a.allele_uid == b.allele_uid)
                })
        };
        let mut positions = found.chunk_by(|a, b| a.pos_0based == b.pos_0based);
        if positions.any(is_repeated) {
            replace_repeated(&reader, contig, &mut found)?;
        }
        Ok(found)
    }
}

impl Callset {
    /// The rows of the open genotypes, ascending.
    fn rows(&self) -> Result<Vec<(u32, Question)>, CoreError> {
        let mut open = WireCursor::new(self.open.as_slice());
        let (mut out, mut row) = (Vec::with_capacity(self.open.len()), 0_u32);
        while !open.is_eof() {
            let entry = open.read_varint_u64()?;
            let step = u32::try_from(entry >> CODE_BITS).ok();
            row = step
                .and_then(|step| row.checked_add(step))
                .ok_or_else(|| overflow("rows of open genotypes"))?;
            let mut code = entry & u64::from(OTHER_CODE);
            if code == u64::from(OTHER_CODE) {
                code = open.read_varint_u64()?;
            }
            let code = u32::try_from(code).map_err(|_| overflow("cases of a filter"))?;
            out.push((row, Question::of_code(code)));
        }
        Ok(out)
    }
}

pub(super) fn overflow(context: &'static str) -> CoreError {
    CoreError::IntegerOverflow { context }
}

/// Takes the reads from the record that also gives the genotype and its quality, where several have
/// the same allele.
fn replace_repeated(
    reader: &WarpCapsuleReader<'_>,
    contig: ContigId,
    found: &mut [StoredReads],
) -> Result<(), CoreError> {
    let header = reader.header();
    let mut sub = CallsetSubmission::new(
        header.callset_id,
        header.subject,
        header.modality,
        reader.partition(),
    );
    sub.records = reader.read_contig(contig)?.records;
    let rounded = if reader.mode() == CapsuleMode::QuantizedBiobank {
        Some(reader.read_quantized_contig(contig)?)
    } else {
        None
    };
    let deciding = deciding_records(&sub);
    for found in found {
        let place = found.allele_uid.and_then(|uid| deciding.get(&uid));
        // Both lists have the same order.
        let reads = place.and_then(|&place| match &rounded {
            Some(calls) => calls.get(place).map(|c| CallReads::of_quality(c.quality)),
            None => sub.records.get(place).map(CallReads::of_record),
        });
        found.reads = reads.unwrap_or(found.reads);
    }
    Ok(())
}
