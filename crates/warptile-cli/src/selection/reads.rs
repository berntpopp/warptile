//! Counts that depend on the reads of carriers.
//!
//! The tiles decide everything they can first. What they leave open is then looked up in the capsules
//! of the callsets that have these genotypes, so that each capsule is read once per chromosome.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::ops::Range;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};

use rayon::prelude::*;
use tokio::runtime::Handle;
use tracing::warn;
use warptile_capsule::{CallReads, CapsuleMode, CapsuleOpenOptions, WarpCapsuleReader};
use warptile_catalog::{
    CallsetStatus, CallsetSubmission, CapsuleIndex, WarptileEngine, deciding_records,
};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CallsetId, ContigId, CoreError, GlobalSubjectId, ModalitySlot,
    PartitionKind, VariantClass, WindowId,
};
use warptile_io::ContigRegistry;

use super::window::CountedAllele;
use super::{Selection, WindowInput};
use crate::annotation_layer::{AnnotationLayer, LayerWindow};
use crate::filter::{Filter, Outcomes, SampleCount};
use crate::store_sites::RegionSites;

/// Windows evaluated together, per worker thread.
const WINDOWS_PER_THREAD: usize = 16;
/// Open genotypes kept before the capsules are read, which bounds the memory. Each takes 16 bytes.
const MAX_OPEN: usize = 16 << 20;

/// Alleles that [`Selection::select`] will be asked for.
#[derive(Debug, Clone)]
pub struct Scope {
    pub windows: Vec<WindowId>,
    /// 0-based positions.
    pub range: Range<u32>,
    pub class: VariantClass,
}

/// Counts of all alleles that the sites alone do not decide, which decide them.
#[derive(Debug, Default)]
pub(super) struct SettledCounts {
    /// Place of the counts of an allele, in units of the number of tests.
    rows: AlleleUidHashMap<u32>,
    counts: Vec<SampleCount>,
    tests: usize,
}

/// A genotype whose reads matter.
#[derive(Debug, Clone, Copy)]
struct Open {
    /// Index in [`Work::callsets`].
    callset: u32,
    row: u32,
    test: u16,
    case: u16,
}

/// Counts that are not final.
struct Work<'a> {
    engine: &'a WarptileEngine,
    capsules: CapsuleIndex<'a>,
    filter: &'a Filter,
    runtime: Handle,
    /// Current callsets with their index.
    current: HashMap<(GlobalSubjectId, ModalitySlot), u32>,
    callsets: Vec<CallsetId>,
    settled: SettledCounts,
    open: Vec<Open>,
    /// First row that is not final.
    first_row: usize,
    /// Alleles of the rows from there on.
    alleles: Vec<AlleleUid>,
    unknown: u64,
}

fn overflow(context: &'static str) -> CoreError {
    CoreError::IntegerOverflow { context }
}

impl SettledCounts {
    pub fn get(&self, uid: &AlleleUid) -> Option<&[SampleCount]> {
        let start = usize::try_from(*self.rows.get(uid)?).ok()?;
        let start = start.checked_mul(self.tests)?;
        self.counts.get(start..start.checked_add(self.tests)?)
    }
}

impl Selection {
    /// Whether [`Self::prepare`] has something to do.
    pub fn needs_reads(&self) -> bool {
        self.filter.uses_reads()
    }

    /// Reads what the expression asks of the reads of carriers, for all alleles of `scopes`.
    /// [`Self::select`] needs this for an expression with `dp`, `ad` or `ab`; for others, and after
    /// the first call, nothing happens. `layer` is the annotation of the expression.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub fn prepare(
        &self,
        engine: &WarptileEngine,
        contigs: &ContigRegistry,
        sites: &mut RegionSites<'_>,
        mut layer: Option<&mut AnnotationLayer>,
        scopes: &[Scope],
    ) -> Result<(), CoreError> {
        if !self.needs_reads() || self.settled.get().is_some() {
            return Ok(());
        }
        let mut work = Work::new(engine, &self.filter)?;
        let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
        for scope in scopes {
            let same_contig = |a: &WindowId, b: &WindowId| a.contig == b.contig;
            for windows in scope.windows.chunk_by(same_contig) {
                let Some(contig) = windows.first().map(|window| window.contig) else {
                    continue;
                };
                for windows in windows.chunks(batch.max(1)) {
                    let wanted: HashSet<WindowId> = windows.iter().copied().collect();
                    let sites = sites.read_where(|window| wanted.contains(&window))?;
                    let annotation = match &mut layer {
                        Some(layer) => layer.load_where(|window| wanted.contains(&window))?,
                        None => Vec::new(),
                    };
                    let annotation: HashMap<WindowId, LayerWindow> =
                        annotation.into_iter().collect();
                    let counted = windows.par_iter().map(|&window| {
                        let input = WindowInput {
                            window,
                            class: scope.class,
                            range: &scope.range,
                            sites: &sites.window(window)?,
                            annotation: annotation.get(&window),
                        };
                        self.count(engine, contigs, &input)
                    });
                    for counted in counted.collect::<Result<Vec<_>, CoreError>>()? {
                        work.add(counted)?;
                    }
                    if work.open.len() >= MAX_OPEN {
                        work.settle(contig)?;
                    }
                }
                work.settle(contig)?;
            }
        }
        if work.unknown > 0 {
            warn!(
                "the filter asks for dp, ad or ab of {} genotypes for which these are missing or not \
                 exact enough; such a comparison is not true",
                work.unknown
            );
        }
        // Another thread can only have stored the same counts.
        let _ = self.settled.set(work.settled);
        Ok(())
    }
}

impl<'a> Work<'a> {
    fn new(engine: &'a WarptileEngine, filter: &'a Filter) -> Result<Self, CoreError> {
        let runtime = Handle::try_current().map_err(|e| CoreError::Storage(e.to_string()))?;
        // This thread belongs to the runtime, so that it must not wait for it.
        let capsules = rayon::scope(|_| runtime.block_on(engine.capsules()))?;
        let mut callsets = Vec::new();
        let mut current = HashMap::new();
        for (id, callset) in capsules.callsets() {
            if callset.status == CallsetStatus::Active
                && callset.partition != PartitionKind::SomaticDisjoint
            {
                let index = u32::try_from(callsets.len()).map_err(|_| overflow("callsets"))?;
                current.insert((callset.subject, callset.modality), index);
                callsets.push(*id);
            }
        }
        Ok(Self {
            engine,
            capsules,
            filter,
            runtime,
            current,
            callsets,
            settled: SettledCounts {
                tests: filter.sample_tests().len(),
                ..SettledCounts::default()
            },
            open: Vec::new(),
            first_row: 0,
            alleles: Vec::new(),
            unknown: 0,
        })
    }

    fn add(&mut self, counted: Vec<CountedAllele>) -> Result<(), CoreError> {
        for allele in counted {
            let row = self.first_row.saturating_add(self.alleles.len());
            let row = u32::try_from(row).map_err(|_| overflow("alleles of a filter"))?;
            // Where an allele is listed twice, one place can need reads that the other does not.
            if allele.open.is_empty() && self.settled.rows.contains_key(&allele.uid) {
                continue;
            }
            self.settled.rows.insert(allele.uid, row);
            self.alleles.push(allele.uid);
            self.settled.counts.extend(allele.counts);
            for open in allele.open {
                let callset = self.current.get(&(open.subject, open.modality));
                let callset = callset.ok_or_else(|| {
                    CoreError::NotFound(format!("current callset of subject {}", open.subject.0))
                })?;
                self.open.push(Open {
                    callset: *callset,
                    row,
                    test: u16::try_from(open.test).map_err(|_| overflow("tests of a filter"))?,
                    case: open.case,
                });
            }
        }
        Ok(())
    }

    /// Makes all counts final. The open genotypes are on `contig`.
    fn settle(&mut self, contig: ContigId) -> Result<(), CoreError> {
        let tests = self.settled.tests;
        let rows = self.alleles.len();
        let more: Vec<AtomicU32> = std::iter::repeat_with(AtomicU32::default)
            .take(rows.saturating_mul(tests))
            .collect();
        let unknown = AtomicU64::new(0);
        self.open
            .par_sort_unstable_by_key(|open| (open.callset, open.row, open.test));
        let callsets: Vec<&[Open]> = self.open.chunk_by(|a, b| a.callset == b.callset).collect();
        let settle = |open: &[Open]| {
            let Some(callset) = open.first().and_then(|first| {
                let index = usize::try_from(first.callset).ok()?;
                self.callsets.get(index)
            }) else {
                return Ok(());
            };
            let wanted: BTreeMap<u32, &AlleleUid> = open
                .chunk_by(|a, b| a.row == b.row)
                .filter_map(|same| {
                    let row = same.first()?.row;
                    Some((row, self.alleles.get(self.place(row)?)?))
                })
                .collect();
            let reads = self.reads(*callset, contig, wanted.values().copied())?;
            for same in open.chunk_by(|a, b| a.row == b.row) {
                let row = same.first().map(|first| first.row);
                let reads = row.and_then(|row| reads.get(*wanted.get(&row)?));
                let reads = reads.ok_or_else(|| {
                    CoreError::Codec(format!(
                        "the capsule of callset {} lacks an allele that the tables have",
                        callset.0
                    ))
                })?;
                let mut is_unknown = false;
                for open in same {
                    let test = usize::from(open.test);
                    let Some(condition) = self.filter.sample_tests().get(test) else {
                        continue;
                    };
                    let outcome = condition.condition.with_reads(open.case, reads);
                    is_unknown |= outcome == Outcomes::UNKNOWN;
                    let place = self.place(open.row).and_then(|row| row.checked_mul(tests));
                    let place = place.and_then(|row| row.checked_add(test));
                    if outcome.is_true()
                        && let Some(count) = place.and_then(|place| more.get(place))
                    {
                        count.fetch_add(1, Ordering::Relaxed);
                    }
                }
                unknown.fetch_add(u64::from(is_unknown), Ordering::Relaxed);
            }
            Ok::<(), CoreError>(())
        };
        // A single callset would otherwise be read in this thread, which belongs to the runtime.
        rayon::scope(|_| callsets.into_par_iter().try_for_each(settle))?;
        let mut is_read = vec![false; rows];
        for open in &self.open {
            let place = self.place(open.row);
            if let Some(is_read) = place.and_then(|row| is_read.get_mut(row)) {
                *is_read = true;
            }
        }
        // The counts of other alleles may stay open, as the result does not depend on that.
        let start = self.first_row.saturating_mul(tests);
        let counts = self.settled.counts.iter_mut().skip(start).zip(more);
        let is_read = is_read
            .into_iter()
            .flat_map(|read| std::iter::repeat_n(read, tests));
        for ((count, more), _) in counts.zip(is_read).filter(|(_, is_read)| *is_read) {
            count.holds = count.holds.saturating_add(more.into_inner());
            count.open = 0;
        }
        self.unknown = self.unknown.saturating_add(unknown.into_inner());
        self.first_row = self.first_row.saturating_add(rows);
        self.alleles.clear();
        self.open.clear();
        Ok(())
    }

    /// Index of a row in [`Self::alleles`].
    fn place(&self, row: u32) -> Option<usize> {
        usize::try_from(row).ok()?.checked_sub(self.first_row)
    }

    /// The reads of some calls of a callset. Runs outside the threads of the runtime.
    fn reads<'u>(
        &self,
        callset: CallsetId,
        contig: ContigId,
        wanted: impl Iterator<Item = &'u AlleleUid>,
    ) -> Result<AlleleUidHashMap<CallReads>, CoreError> {
        let read = self.capsules.read(callset);
        let bytes = self.runtime.block_on(read)?;
        let options = CapsuleOpenOptions {
            skip_ext_tags: true,
            ..CapsuleOpenOptions::default()
        };
        let cryptor = self.engine.cryptor().map(|c| &**c);
        let reader = WarpCapsuleReader::open_with(&bytes, cryptor, options)?;
        let mut found: AlleleUidHashMap<Option<CallReads>> =
            wanted.map(|uid| (*uid, None)).collect();
        let mut is_repeated = false;
        let mut add = |uid: &AlleleUid, reads: CallReads| {
            if let Some(slot) = found.get_mut(uid) {
                is_repeated |= slot.replace(reads).is_some();
            }
        };
        if reader.mode() == CapsuleMode::QuantizedBiobank {
            for call in reader.read_quantized_contig(contig)? {
                add(&call.allele_uid, CallReads::of_quality(call.quality));
            }
        } else {
            for record in reader.read_contig(contig)?.records {
                add(&record.allele_uid, CallReads::of_record(&record));
            }
        }
        if is_repeated {
            replace_repeated(&reader, contig, &mut found)?;
        }
        let found = found.into_iter();
        Ok(found
            .filter_map(|(uid, reads)| Some((uid, reads?)))
            .collect())
    }
}

/// Takes the reads from the record that also gives the genotype and its quality, where several have
/// the same allele.
fn replace_repeated(
    reader: &WarpCapsuleReader<'_>,
    contig: ContigId,
    found: &mut AlleleUidHashMap<Option<CallReads>>,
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
    for (uid, place) in deciding_records(&sub) {
        let Some(slot) = found.get_mut(&uid) else {
            continue;
        };
        // Both lists have the same order.
        *slot = match &rounded {
            Some(calls) => calls.get(place).map(|c| CallReads::of_quality(c.quality)),
            None => sub.records.get(place).map(CallReads::of_record),
        };
    }
    Ok(())
}
