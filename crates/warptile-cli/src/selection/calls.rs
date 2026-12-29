//! `--genotypes`: calls that fail a condition count as missing in an association test.

use std::collections::BTreeMap;
use warptile_analytics::AnalyticsEngine;

use rayon::prelude::*;
use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::GwasRegion;
use warptile_capsule::CallReads;
use warptile_catalog::{
    CallConditions, CallFilter, GroupVerdict, RejectedCall, RejectedCalls, UndecidedCall,
    WarptileEngine,
};
use warptile_core::{AlleleUid, CoreError, WindowId};

use super::groups::condition;
use super::open_calls::{OpenCalls, Question, overflow};
use super::{check_gq, with_names};
use crate::args_filter::FilterArgs;
use crate::cmd_analytics::set;
use crate::filter::{CallCondition, GenotypeCondition, MAX_CASES, Outcomes};
use crate::store_meta::StoreMeta;

const OPTION: &str = "--genotypes";
/// Windows whose undecided calls are collected together, per worker thread.
const WINDOWS_PER_THREAD: usize = 2;

/// Reusable compiled `--genotypes` condition so callers can reset `CallFilter` counts to the
/// tested region after whole-genome `--loco` or `--condition` scans finish.
pub struct CallFilterScope {
    wanted: CallCondition,
    uses_reads: bool,
}

impl CallFilterScope {
    /// Installs a fresh [`CallFilter`] scoped to `region` with zeroed rejection counters.
    ///
    /// # Errors
    /// Propagates read or decoding errors when the condition uses per-call read depths.
    pub fn reset_for_region(
        &self,
        engine: &mut WarptileEngine,
        region: GwasRegion,
    ) -> Result<(), CoreError> {
        let table = CallConditions {
            own: condition(&self.wanted.own, &[], None),
            of_call: condition(&self.wanted.of_call, &[], None),
        };
        let filter = if self.uses_reads {
            CallFilter::known(by_reads(&self.wanted, &table, engine, region, false)?)
        } else {
            CallFilter::by_tiles(table)
        };
        engine.set_call_filter(Some(filter));
        Ok(())
    }
}

/// Lets `engine` treat calls as missing for each allele that they carry and for which `text` does not
/// hold, and for the other alleles if a value of the whole call rules it out. The definitions of `args`
/// can be used. Calls outside of `region` need not be read.
///
/// # Errors
/// Returns [`CoreError::Codec`] with the place of a mistake or for values that the store does not
/// keep, and storage and decoding errors.
pub fn reject_genotypes(
    text: &str,
    args: &FilterArgs,
    region: GwasRegion,
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<CallFilterScope, CoreError> {
    let wanted = with_names(args, None, engine, meta, None, |names| {
        let condition = CallCondition::compile(OPTION, text, &names.schema, &names.sources)?;
        check_gq(
            engine,
            condition.own.uses_gq() || condition.of_call.uses_gq(),
        )?;
        Ok(condition)
    })?;
    let table = CallConditions {
        own: condition(&wanted.own, &[], None),
        of_call: condition(&wanted.of_call, &[], None),
    };
    let uses_reads = wanted.own.uses_reads() || wanted.of_call.uses_reads();
    let filter = if uses_reads {
        CallFilter::known(by_reads(&wanted, &table, engine, region, true)?)
    } else {
        CallFilter::by_tiles(table)
    };
    engine.set_call_filter(Some(filter));
    Ok(CallFilterScope { wanted, uses_reads })
}

/// Both verdicts of an open call as one case, for [`CallCondition`]s whose second part has `cases`
/// open ones.
fn case_of(own: GroupVerdict, of_call: GroupVerdict, cases: u16) -> Option<u16> {
    let number = |verdict| match verdict {
        GroupVerdict::Fails => Some(0),
        GroupVerdict::Holds => Some(1),
        GroupVerdict::Open(case) => case.checked_add(2),
    };
    let own = number(own)?.checked_mul(cases.checked_add(2)?)?;
    own.checked_add(number(of_call)?)
        .filter(|case| *case < MAX_CASES)
}

/// How a part of [`case_of`] turns out with the reads of the call.
fn outcome(condition: &GenotypeCondition, number: u16, reads: &CallReads) -> Outcomes {
    match number {
        0 => Outcomes::FALSE,
        1 => Outcomes::TRUE,
        open => condition.with_reads(open - 2, reads),
    }
}

/// Undecided calls of a window.
#[derive(Default)]
struct OpenWindow {
    /// Alleles with their number of calls.
    alleles: Vec<(u32, AlleleUid, usize)>,
    /// Places in [`OpenCalls::callsets`] and cases.
    calls: Vec<(u32, u16)>,
}

impl OpenWindow {
    fn add(&mut self, call: &UndecidedCall, place: u32, case: u16) {
        let allele = (call.pos_0based, call.allele_uid);
        match self.alleles.last_mut() {
            Some((pos, uid, calls)) if (*pos, *uid) == allele => *calls = calls.saturating_add(1),
            _ => self.alleles.push((allele.0, allele.1, 1)),
        }
        self.calls.push((place, case));
    }
}

/// Failing calls of a callset, as twice the number of the allele and 1 if the call is missing for all
/// alleles, and the number of calls whose reads are not known.
type FailingRows = (Vec<u32>, u64);

/// The calls that fail a condition on `dp`, `ad` or `ab`, by window.
fn by_reads(
    wanted: &CallCondition,
    tables: &CallConditions,
    engine: &WarptileEngine,
    region: GwasRegion,
    warn_unknown: bool,
) -> Result<BTreeMap<WindowId, RejectedCalls>, CoreError> {
    let windows = engine.gwas_windows(region);
    let mut open = OpenCalls::new(engine)?;
    let mut out: BTreeMap<WindowId, RejectedCalls> = BTreeMap::new();
    let mut unknown = 0_u64;
    let cases = wanted.of_call.open_cases();
    let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
    for windows in windows.chunk_by(|a, b| a.contig == b.contig) {
        let Some(contig) = windows.first().map(|window| window.contig) else {
            continue;
        };
        let mut alleles: Vec<(WindowId, u32, AlleleUid)> = Vec::new();
        let mut parts = windows.chunks(batch.max(1)).peekable();
        while let Some(windows) = parts.next() {
            let scan = |window: &WindowId| {
                let (mut found, mut problem) = (OpenWindow::default(), None);
                let failing = engine.failing_calls(*window, tables, |call| {
                    let case = case_of(call.own, call.of_call, cases);
                    let case = case.ok_or_else(|| overflow("cases of --genotypes"));
                    let place = open.place(call.subject, call.modality);
                    match (place, case) {
                        (Ok(place), Ok(case)) => found.add(call, place, case),
                        (Err(why), _) | (_, Err(why)) => problem = Some(why),
                    }
                })?;
                problem.map_or(Ok((*window, failing, found)), Err)
            };
            let found: Result<Vec<_>, CoreError> = windows.par_iter().map(scan).collect();
            for (window, failing, found) in found? {
                if !failing.is_empty() {
                    out.insert(window, failing);
                }
                let mut calls = found.calls.iter();
                for (pos, uid, n) in found.alleles {
                    let row = u32::try_from(alleles.len())
                        .ok()
                        .filter(|row| *row < 1 << 31);
                    let row = row.ok_or_else(|| overflow("alleles of --genotypes"))?;
                    alleles.push((window, pos, uid));
                    for &(place, case) in calls.by_ref().take(n) {
                        open.add(row, place, Question { test: 0, case })?;
                    }
                }
            }
            if parts.peek().is_some() && !open.is_full() {
                continue;
            }
            let of_row = |row: u32| alleles.get(usize::try_from(row).ok()?);
            let each = |failing: &mut FailingRows, row, question: Question, reads: Option<&_>| {
                let Some(reads) = reads else {
                    return;
                };
                let (own, of_call) = (question.case / (cases + 2), question.case % (cases + 2));
                let own = outcome(&wanted.own, own, reads);
                failing.1 += u64::from(own == Outcomes::UNKNOWN);
                if !own.is_true() {
                    let of_call = outcome(&wanted.of_call, of_call, reads);
                    failing.0.push(row << 1 | u32::from(!of_call.is_true()));
                }
            };
            let failing = open.decide(
                contig,
                |row| of_row(row).map(|(_, pos, uid)| (*pos, uid)),
                each,
            )?;
            for (callset, (rows, unknown_here)) in open.callsets.iter().zip(failing) {
                unknown = unknown.saturating_add(unknown_here);
                for row in rows {
                    let Some((window, pos, uid)) = of_row(row >> 1) else {
                        continue;
                    };
                    let call = RejectedCall {
                        pos_0based: *pos,
                        allele_uid: (row & 1 == 0).then_some(*uid),
                        subject: callset.subject,
                        modality: callset.modality,
                    };
                    out.entry(*window).or_default().add(*window, &call)?;
                }
            }
            alleles.clear();
        }
    }
    if warn_unknown && unknown > 0 {
        warn!(
            "{OPTION}: {unknown} calls count as missing because their dp, ad or ab is missing or not \
             exact enough"
        );
    }
    Ok(out)
}

/// Adds to a status how many calls count as missing.
pub fn describe_rejected(status: &mut Value, engine: &WarptileEngine) {
    if let Some(filter) = engine.call_filter() {
        set(status, "calls_set_missing", json!(filter.rejected_calls()));
    }
}
