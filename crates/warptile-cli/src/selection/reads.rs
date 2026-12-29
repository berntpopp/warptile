//! Counts that depend on the reads of calls.
//!
//! The tiles decide everything they can first, also with the witnesses of calls without the allele. What
//! they leave open is accumulated across all contigs of the query and looked up in the capsules of the
//! callsets that have these genotypes, so that each capsule is read at most once across all chromosomes
//! unless the in-memory open-call buffer reaches its limit.

use std::collections::{HashMap, HashSet};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};

use rayon::prelude::*;
use tracing::warn;
use warptile_capsule::CallReads;
use warptile_catalog::{WarptileEngine, allele_linear_locus};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, ContigId, CoreError, GlobalSubjectId, VariantClass, WindowId,
};
use warptile_io::ContigRegistry;

use super::open_calls::{OpenCalls, Question, max_open_rows, overflow};
use super::other_reads::{OtherReads, members};
use super::window::CountedAllele;
use super::{Selection, WindowInput};
use crate::annotation_layer::{AnnotationLayer, LayerWindow};
use crate::filter::{Filter, GenotypeCondition, MAX_CASES, Outcomes, SampleCount};
use crate::store_sites::RegionSites;

/// Windows evaluated together, per worker thread.
const WINDOWS_PER_THREAD: usize = 16;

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

/// One allele with undecided reads in the current batch.
struct OpenAllele {
    contig: ContigId,
    pos: u32,
    uid: AlleleUid,
    /// Row index in [`SettledCounts::counts`].
    settled_row: usize,
}

/// Counts that are not final.
struct Work<'a> {
    calls: OpenCalls<'a>,
    filter: &'a Filter,
    settled: SettledCounts,
    /// Number of rows already stored in [`SettledCounts::counts`].
    settled_rows: usize,
    /// Open alleles awaiting capsule reads in the current batch.
    alleles: Vec<OpenAllele>,
    max_rows: usize,
    unknown: u64,
}

/// The number of genotypes of a callset for which some reads are not known, and the row of the last one.
type UnknownReads = (u64, Option<u32>);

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
        let others = self.filter.uses_reads_of_others();
        let others = others.then(|| OtherReads::of_store(&self.lists, engine, &work.calls));
        let others = others.transpose()?;
        let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
        for scope in scopes {
            for windows in scope.windows.chunks(batch.max(1)) {
                let wanted: HashSet<WindowId> = windows.iter().copied().collect();
                let sites = sites.read_where(|window| wanted.contains(&window))?;
                let annotation = match &mut layer {
                    Some(layer) => layer.load_where(|window| wanted.contains(&window))?,
                    None => Vec::new(),
                };
                let annotation: HashMap<WindowId, LayerWindow> = annotation.into_iter().collect();
                let counted = windows.par_iter().map(|&window| {
                    let input = WindowInput {
                        window,
                        class: scope.class,
                        range: &scope.range,
                        sites: &sites.window(window)?,
                        annotation: annotation.get(&window),
                    };
                    Ok((
                        window.contig,
                        self.count(engine, contigs, &input, others.as_ref())?,
                    ))
                });
                for (contig, counted) in counted.collect::<Result<Vec<_>, CoreError>>()? {
                    work.add(contig, counted)?;
                    if work.should_settle() {
                        work.settle()?;
                    }
                }
            }
        }
        work.settle()?;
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

impl<'a> Work<'a> {
    fn new(engine: &'a WarptileEngine, filter: &'a Filter) -> Result<Self, CoreError> {
        Ok(Self {
            calls: OpenCalls::new(engine)?,
            filter,
            settled: SettledCounts {
                tests: filter.sample_tests().len(),
                ..SettledCounts::default()
            },
            settled_rows: 0,
            alleles: Vec::new(),
            max_rows: max_open_rows(),
            unknown: 0,
        })
    }

    fn should_settle(&self) -> bool {
        self.calls.is_full() || self.alleles.len() >= self.max_rows
    }

    fn add(&mut self, contig: ContigId, counted: Vec<CountedAllele>) -> Result<(), CoreError> {
        for allele in counted {
            // Where an allele is listed twice, one place can need reads that the other does not.
            let is_final = allele.open.is_empty() && allele.open_others.is_empty();
            if is_final && self.settled.rows.contains_key(&allele.uid) {
                continue;
            }
            let settled_idx = self.settled_rows;
            let settled_row =
                u32::try_from(settled_idx).map_err(|_| overflow("alleles of a filter"))?;
            self.settled.rows.insert(allele.uid, settled_row);
            self.settled.counts.extend(allele.counts);
            self.settled_rows = self.settled_rows.saturating_add(1);
            self.unknown = self.unknown.saturating_add(allele.unknown);
            if is_final {
                continue;
            }
            let open_row =
                u32::try_from(self.alleles.len()).map_err(|_| overflow("alleles of a filter"))?;
            let (contig, pos) =
                allele_linear_locus(&allele.uid).map_or((contig, 0), |(c, pos, _)| (c, pos));
            self.alleles.push(OpenAllele {
                contig,
                pos,
                uid: allele.uid,
                settled_row: settled_idx,
            });
            let question = |test: usize, case| {
                let test = u16::try_from(test).map_err(|_| overflow("tests of a filter"))?;
                Ok::<_, CoreError>(Question { test, case })
            };
            for open in &allele.open {
                let place = self.calls.place(open.subject, open.modality)?;
                self.calls
                    .add(open_row, place, question(open.test, open.case)?)?;
            }
            for open in &allele.open_others {
                let question = question(open.test, open.case + MAX_CASES)?;
                for local in members(&open.subjects) {
                    let subject = GlobalSubjectId::from_stripe_and_local(open.stripe, local);
                    let place = self.calls.place(subject, open.modality)?;
                    self.calls.add(open_row, place, question)?;
                }
            }
        }
        Ok(())
    }

    /// Makes all accumulated counts final across all contigs in the current batch.
    fn settle(&mut self) -> Result<(), CoreError> {
        let rows = self.alleles.len();
        if rows == 0 {
            return Ok(());
        }
        if self.calls.is_empty() {
            self.alleles.clear();
            return Ok(());
        }
        let tests = self.settled.tests;
        let more: Vec<AtomicU32> = std::iter::repeat_with(AtomicU32::default)
            .take(rows.saturating_mul(tests))
            .collect();
        let is_read: Vec<AtomicBool> = std::iter::repeat_with(AtomicBool::default)
            .take(rows)
            .collect();
        let tested = self.filter.sample_tests().iter();
        let conditions: Vec<&GenotypeCondition> = tested.map(|test| &test.condition).collect();
        let alleles = &self.alleles;
        let place = |row: u32| usize::try_from(row).ok();
        let allele_of = |row| alleles.get(place(row)?).map(|a| (a.contig, a.pos, &a.uid));
        let each =
            |unknown: &mut UnknownReads, row, question: Question, reads: Option<&CallReads>| {
                let test = usize::from(question.test);
                let (Some(place), Some(condition)) = (place(row), conditions.get(test)) else {
                    return;
                };
                if let Some(is_read) = is_read.get(place) {
                    is_read.store(true, Ordering::Relaxed);
                }
                let case = question.case % MAX_CASES;
                // Not every capsule has the lines without a carried allele.
                let outcome =
                    reads.map_or(Outcomes::UNKNOWN, |reads| condition.with_reads(case, reads));
                if outcome == Outcomes::UNKNOWN && unknown.1 != Some(row) {
                    *unknown = (unknown.0.saturating_add(1), Some(row));
                }
                let place = place.checked_mul(tests);
                let place = place.and_then(|first| first.checked_add(test));
                if outcome.is_true()
                    && let Some(count) = place.and_then(|place| more.get(place))
                {
                    count.fetch_add(1, Ordering::Relaxed);
                }
            };
        let unknown = self.calls.decide_all(allele_of, each)?;
        let unknown: u64 = unknown.iter().map(|(count, _)| count).sum();
        // The counts of other alleles may stay open, as the result does not depend on that.
        if tests > 0 {
            for ((allele, is_read), more_counts) in self
                .alleles
                .iter()
                .zip(is_read)
                .zip(more.chunks_exact(tests))
            {
                if !is_read.into_inner() {
                    continue;
                }
                let start = allele.settled_row.saturating_mul(tests);
                let end = start.saturating_add(tests);
                if let Some(dst) = self.settled.counts.get_mut(start..end) {
                    for (count, more) in dst.iter_mut().zip(more_counts) {
                        count.holds = count.holds.saturating_add(more.load(Ordering::Relaxed));
                        count.open = 0;
                    }
                }
            }
        }
        self.unknown = self.unknown.saturating_add(unknown);
        self.alleles.clear();
        Ok(())
    }
}
