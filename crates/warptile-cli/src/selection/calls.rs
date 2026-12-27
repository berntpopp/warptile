//! `--genotypes`: calls that fail a condition count as missing in an association test.

use std::collections::BTreeMap;
use std::sync::{Mutex, PoisonError};

use rayon::prelude::*;
use serde_json::{Value, json};
use tracing::warn;
use warptile_catalog::{CallFilter, GwasRegion, RejectedCalls, WarptileEngine};
use warptile_core::{AlleleUid, CoreError, WindowId};

use super::groups::condition;
use super::reads::{OpenCalls, WINDOWS_PER_THREAD};
use super::window::OpenCall;
use super::{check_gq, with_names};
use crate::args_filter::FilterArgs;
use crate::cmd_analytics::set;
use crate::filter::GenotypeCondition;
use crate::store_meta::StoreMeta;

const OPTION: &str = "--genotypes";

/// Lets `engine` treat calls as missing if they carry an allele for which `text` does not hold. The
/// definitions of `args` can be used. Calls outside of `region` need not be read.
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
) -> Result<(), CoreError> {
    let wanted = with_names(args, None, engine, meta, None, |names| {
        let condition = GenotypeCondition::compile(OPTION, text, &names.schema, &names.sources)?;
        check_gq(engine, condition.uses_gq())?;
        Ok(condition)
    })?;
    let table = condition(&wanted, &[], None);
    let filter = if wanted.uses_reads() {
        CallFilter::known(by_reads(&wanted, &table, engine, region)?)
    } else {
        CallFilter::by_tiles(table)
    };
    engine.set_call_filter(Some(filter));
    Ok(())
}

/// The calls that fail a condition on `dp`, `ad` or `ab`, by window.
fn by_reads(
    wanted: &GenotypeCondition,
    table: &warptile_catalog::GenotypeCondition,
    engine: &WarptileEngine,
    region: GwasRegion,
) -> Result<BTreeMap<WindowId, RejectedCalls>, CoreError> {
    let windows = engine.gwas_windows(region);
    let mut open = OpenCalls::new(engine)?;
    let mut out = BTreeMap::new();
    let mut unknown = 0_u64;
    let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
    for windows in windows.chunk_by(|a, b| a.contig == b.contig) {
        let Some(contig) = windows.first().map(|window| window.contig) else {
            continue;
        };
        // Alleles with undecided calls, and all failing calls of the windows read since.
        let mut alleles: Vec<(WindowId, u32, AlleleUid)> = Vec::new();
        let mut failing: BTreeMap<WindowId, Vec<_>> = BTreeMap::new();
        let mut parts = windows.chunks(batch.max(1)).peekable();
        while let Some(windows) = parts.next() {
            let found = windows.par_iter();
            let found = found.map(|window| Ok((*window, engine.failing_calls(*window, table)?)));
            for (window, (failed, undecided)) in found.collect::<Result<Vec<_>, CoreError>>()? {
                failing.insert(window, failed);
                for call in undecided {
                    let allele = (window, call.pos_0based, call.allele_uid);
                    if alleles.last() != Some(&allele) {
                        alleles.push(allele);
                    }
                    let row = u32::try_from(alleles.len().saturating_sub(1));
                    let row = row.map_err(|_| CoreError::IntegerOverflow {
                        context: "alleles of --genotypes",
                    })?;
                    let of_call = OpenCall {
                        test: 0,
                        case: call.case,
                        subject: call.subject,
                        modality: call.modality,
                    };
                    open.add(row, &of_call)?;
                }
            }
            if parts.peek().is_some() && !open.is_full() {
                continue;
            }
            let of_row = |row: u32| alleles.get(usize::try_from(row).ok()?);
            let more = Mutex::new(Vec::new());
            unknown += open.decide(
                contig,
                &[wanted],
                |row| Some(&of_row(row)?.2),
                |decided| {
                    if let Some((window, pos, _)) = of_row(decided.row)
                        && !decided.outcome.is_true()
                    {
                        let mut more = more.lock().unwrap_or_else(PoisonError::into_inner);
                        more.push((*window, (decided.subject, decided.modality, *pos)));
                    }
                },
            )?;
            for (window, call) in more.into_inner().unwrap_or_else(PoisonError::into_inner) {
                failing.entry(window).or_default().push(call);
            }
            for (window, calls) in std::mem::take(&mut failing) {
                let calls = RejectedCalls::new(window, calls)?;
                if !calls.is_empty() {
                    out.insert(window, calls);
                }
            }
            alleles.clear();
        }
    }
    if unknown > 0 {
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
