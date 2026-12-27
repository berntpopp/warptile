//! Counts that depend on the reads of calls.
//!
//! The tiles decide everything they can first, also with the witnesses of calls without the allele. What
//! they leave open is then looked up in the capsules of the callsets that have these genotypes, so that
//! each capsule is read once per chromosome.

use std::collections::{HashMap, HashSet};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, Ordering};

use rayon::prelude::*;
use tokio::runtime::Handle;
use tracing::warn;
use warptile_capsule::{CallReads, CapsuleMode, CapsuleOpenOptions, WarpCapsuleReader};
use warptile_catalog::{
    CallsetStatus, CallsetSubmission, CapsuleIndex, WarptileEngine, allele_linear_locus,
    deciding_records,
};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CallsetId, ContigId, CoordSystemDigest, CoreError,
    GlobalSubjectId, ModalitySlot, PartitionKind, VariantClass, WindowId,
};
use warptile_io::ContigRegistry;

use super::other_reads::{OtherReads, members};
use super::window::{CountedAllele, OpenCall};
use super::{Selection, WindowInput};
use crate::annotation_layer::{AnnotationLayer, LayerWindow};
use crate::filter::{Filter, GenotypeCondition, MAX_CASES, Outcomes, SampleCount};
use crate::store_open::coord_system_of;
use crate::store_sites::RegionSites;

/// Windows evaluated together, per worker thread.
pub(super) const WINDOWS_PER_THREAD: usize = 16;
/// Open genotypes kept before the capsules are read, which bounds the memory. Each takes 8 bytes.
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
    row: u32,
    test: u16,
    /// With [`MAX_CASES`] added for a genotype without the allele.
    case: u16,
}

/// A current callset with its genotypes whose reads matter, by ascending row.
struct Callset {
    id: CallsetId,
    open: Vec<Open>,
}

/// Truth of a condition for a genotype of [`OpenCalls`].
pub(super) struct Decided {
    pub row: u32,
    pub test: usize,
    pub subject: GlobalSubjectId,
    pub modality: ModalitySlot,
    pub outcome: Outcomes,
}

/// Genotypes whose reads matter, by callset.
pub(super) struct OpenCalls<'a> {
    engine: &'a WarptileEngine,
    capsules: CapsuleIndex<'a>,
    runtime: Handle,
    /// Current callsets by person and technology.
    callsets: HashMap<(GlobalSubjectId, ModalitySlot), Callset>,
    /// Number of open genotypes of all callsets.
    n_open: usize,
}

/// Counts that are not final.
struct Work<'a> {
    calls: OpenCalls<'a>,
    filter: &'a Filter,
    settled: SettledCounts,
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

    /// Reads what the expression asks of the reads of calls, for all alleles of `scopes`.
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
        let others = if self.filter.uses_reads_of_others() {
            let callsets = work.calls.capsules.callsets();
            let current = work.calls.callsets.values().map(|callset| callset.id);
            let current = current.filter_map(|id| Some((id, callsets.get(&id)?)));
            // Without `.warp` capsules, a stored version has only what the tiles have.
            let have_lines = !engine.storage_profile().is_locus_only();
            let coord_system = CoordSystemDigest::from_descriptor(coord_system_of(engine));
            Some(OtherReads::open(
                &self.lists,
                coord_system,
                current,
                have_lines,
            )?)
        } else {
            None
        };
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
                        self.count(engine, contigs, &input, others.as_ref())
                    });
                    for counted in counted.collect::<Result<Vec<_>, CoreError>>()? {
                        work.add(counted)?;
                        if work.calls.is_full() {
                            work.settle(contig)?;
                        }
                    }
                }
                work.settle(contig)?;
            }
        }
        if work.unknown > 0 {
            warn!(
                "the filter asks for dp, ad or ab of {} genotypes for which these are missing, not \
                 stored or not exact enough; such a comparison is not true",
                work.unknown
            );
        }
        // Another thread can only have stored the same counts.
        let _ = self.settled.set(work.settled);
        Ok(())
    }
}

impl<'a> OpenCalls<'a> {
    pub fn new(engine: &'a WarptileEngine) -> Result<Self, CoreError> {
        let runtime = Handle::try_current().map_err(|e| CoreError::Storage(e.to_string()))?;
        // This thread belongs to the runtime, so that it must not wait for it.
        let capsules = rayon::scope(|_| runtime.block_on(engine.capsules()))?;
        let mut callsets = HashMap::new();
        for (id, callset) in capsules.callsets().iter() {
            if callset.status == CallsetStatus::Active
                && callset.partition != PartitionKind::SomaticDisjoint
            {
                let open = Vec::new();
                callsets.insert((callset.subject, callset.modality), Callset { id, open });
            }
        }
        Ok(Self {
            engine,
            capsules,
            runtime,
            callsets,
            n_open: 0,
        })
    }

    /// Whether [`Self::decide`] is due, which bounds the memory.
    pub const fn is_full(&self) -> bool {
        self.n_open >= MAX_OPEN
    }

    /// Adds a genotype for the allele with the number `row`, by ascending row.
    pub fn add(&mut self, row: u32, open: &OpenCall) -> Result<(), CoreError> {
        let callset = self.callsets.get_mut(&(open.subject, open.modality));
        let callset = callset.ok_or_else(|| {
            CoreError::NotFound(format!("current callset of subject {}", open.subject.0))
        })?;
        self.n_open = self.n_open.saturating_add(1);
        callset.open.push(Open {
            row,
            test: u16::try_from(open.test).map_err(|_| overflow("tests of a filter"))?,
            case: open.case,
        });
        Ok(())
    }

    /// Passes the truth of `conditions` for all genotypes, which are on `contig`, to `visit`, and
    /// forgets them. `allele_of` gives the allele of a row. Returns how many genotypes have an unknown
    /// one.
    pub fn decide<'u>(
        &mut self,
        contig: ContigId,
        conditions: &[&GenotypeCondition],
        allele_of: impl Fn(u32) -> Option<&'u AlleleUid> + Sync,
        visit: impl Fn(&Decided) + Sync,
    ) -> Result<u64, CoreError> {
        let unknown = AtomicU64::new(0);
        let decide = |(&(subject, modality), callset): (&(GlobalSubjectId, _), &Callset)| {
            if callset.open.is_empty() {
                return Ok(());
            }
            let wanted = callset.open.iter();
            let wanted = wanted.filter_map(|open| allele_of(open.row));
            let reads = self.reads(callset.id, contig, wanted)?;
            for same in callset.open.chunk_by(|a, b| a.row == b.row) {
                let uid = same.first().and_then(|first| allele_of(first.row));
                let reads = uid.and_then(|uid| reads.get(uid)?.as_ref());
                if reads.is_none() && same.iter().any(|open| open.case < MAX_CASES) {
                    return Err(CoreError::Codec(format!(
                        "the capsule of callset {} lacks an allele that the tables have",
                        callset.id.0
                    )));
                }
                let mut is_unknown = false;
                for open in same {
                    let test = usize::from(open.test);
                    let Some(condition) = conditions.get(test) else {
                        continue;
                    };
                    let case = open.case % MAX_CASES;
                    // Not every capsule has the lines without a carried allele.
                    let outcome =
                        reads.map_or(Outcomes::UNKNOWN, |reads| condition.with_reads(case, reads));
                    is_unknown |= outcome == Outcomes::UNKNOWN;
                    visit(&Decided {
                        row: open.row,
                        test,
                        subject,
                        modality,
                        outcome,
                    });
                }
                unknown.fetch_add(u64::from(is_unknown), Ordering::Relaxed);
            }
            Ok::<(), CoreError>(())
        };
        // A single callset would otherwise be read in this thread, which belongs to the runtime.
        rayon::scope(|_| self.callsets.par_iter().try_for_each(decide))?;
        for callset in self.callsets.values_mut() {
            callset.open.clear();
        }
        self.n_open = 0;
        Ok(unknown.into_inner())
    }

    /// The reads of some calls of a callset. Runs outside the threads of the runtime.
    fn reads<'u>(
        &self,
        callset: CallsetId,
        contig: ContigId,
        wanted: impl Iterator<Item = &'u AlleleUid>,
    ) -> Result<AlleleUidHashMap<Option<CallReads>>, CoreError> {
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
        // Records without a linear position are always listed.
        let positions = found.keys().filter_map(allele_linear_locus);
        let mut positions: Vec<u32> = positions.map(|(_, pos, _)| pos).collect();
        positions.sort_unstable();
        positions.dedup();
        let mut is_repeated = false;
        for (uid, reads) in reader.read_call_reads(contig, &positions)? {
            if let Some(slot) = found.get_mut(&uid) {
                is_repeated |= slot.replace(reads).is_some();
            }
        }
        if is_repeated {
            replace_repeated(&reader, contig, &mut found)?;
        }
        Ok(found)
    }
}

impl<'a> Work<'a> {
    fn new(engine: &'a WarptileEngine, filter: &'a Filter) -> Result<Self, CoreError> {
        Ok(Self {
            calls: OpenCalls::new(engine)?,
            filter,
            settled: SettledCounts {
                tests: filter.sample_tests().len(),
                ..SettledCounts::default()
            },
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
            let is_final = allele.open.is_empty() && allele.open_others.is_empty();
            if is_final && self.settled.rows.contains_key(&allele.uid) {
                continue;
            }
            self.settled.rows.insert(allele.uid, row);
            self.alleles.push(allele.uid);
            self.settled.counts.extend(allele.counts);
            self.unknown = self.unknown.saturating_add(allele.unknown);
            for open in &allele.open {
                self.calls.add(row, open)?;
            }
            for open in &allele.open_others {
                for local in members(&open.subjects) {
                    let call = OpenCall {
                        test: open.test,
                        case: open.case + MAX_CASES,
                        subject: GlobalSubjectId::from_stripe_and_local(open.stripe, local),
                        modality: open.modality,
                    };
                    self.calls.add(row, &call)?;
                }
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
        let is_read: Vec<AtomicBool> = std::iter::repeat_with(AtomicBool::default)
            .take(rows)
            .collect();
        let tested = self.filter.sample_tests().iter();
        let conditions: Vec<&GenotypeCondition> = tested.map(|test| &test.condition).collect();
        let (alleles, first_row) = (&self.alleles, self.first_row);
        // Index of a row in `alleles`.
        let place = |row: u32| usize::try_from(row).ok()?.checked_sub(first_row);
        let allele_of = |row| alleles.get(place(row)?);
        let unknown = self
            .calls
            .decide(contig, &conditions, allele_of, |decided| {
                let Some(row) = place(decided.row) else {
                    return;
                };
                if let Some(is_read) = is_read.get(row) {
                    is_read.store(true, Ordering::Relaxed);
                }
                let place = row.checked_mul(tests);
                let place = place.and_then(|first| first.checked_add(decided.test));
                if decided.outcome.is_true()
                    && let Some(count) = place.and_then(|place| more.get(place))
                {
                    count.fetch_add(1, Ordering::Relaxed);
                }
            })?;
        // The counts of other alleles may stay open, as the result does not depend on that.
        let start = self.first_row.saturating_mul(tests);
        let counts = self.settled.counts.iter_mut().skip(start).zip(more);
        let is_read = is_read
            .into_iter()
            .flat_map(|read| std::iter::repeat_n(read.into_inner(), tests));
        for ((count, more), _) in counts.zip(is_read).filter(|(_, is_read)| *is_read) {
            count.holds = count.holds.saturating_add(more.into_inner());
            count.open = 0;
        }
        self.unknown = self.unknown.saturating_add(unknown);
        self.first_row = self.first_row.saturating_add(rows);
        self.alleles.clear();
        Ok(())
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
