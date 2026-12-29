//! `warptile upd`: uniparental disomy of the children of trios.

use std::fmt::Write as _;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::{Trio, TrioPlan, TrioSites, UpdKind, UpdParams, UpdSegment};
use warptile_core::CoreError;

use crate::args_trios::UpdArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::write_file;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::selection::{SelectedAlleles, Selection};
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;
use crate::trio_people::Trios;

/// Executes `warptile upd`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on a wrong expression, a malformed pedigree and a store without trios,
/// [`CoreError::NotFound`] on an unknown annotation or missing coverage, or propagates query and write
/// errors.
pub async fn run_upd(args: &UpdArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, true);
    meta.ensure_samples_loaded()?;
    let trios = Trios::read(&args.trios, &args.filter, &engine, &mut meta)?;
    let mut plan = TrioPlan::new(&engine, trios.list.clone())?;
    if let Some(depth) = args.min_depth {
        let people = trios.list.iter().flat_map(Trio::persons);
        plan.require_depth(depth_filter(&meta, depth, people)?);
    }
    let name = args.annotation.as_deref();
    let opened = Selection::open(&args.filter, name, None, &engine, &mut meta)?;
    let selected = opened.map(|(selection, mut layer)| {
        SelectedAlleles::of(&selection, layer.as_mut(), |_, _| true, &engine, &mut meta)
    });
    let selected = selected.transpose()?;
    let params = UpdParams {
        error_rate: args.error_rate,
        min_evidence: args.min_evidence,
        min_length_bp: args.min_length,
    };
    let alleles = selected.as_ref().map(SelectedAlleles::by_window);
    let calls = engine.uniparental_disomy(&plan, alleles, &params)?;
    write_file(
        &args.out,
        &segments_table(&calls.segments, &trios.names, &meta),
    )?;
    if let Some(path) = &args.counts {
        write_file(path, &counts_table(&calls.trios, &trios.names))?;
    }
    let mut status = trios.status;
    set(&mut status, "trios", json!(trios.list.len()));
    set(&mut status, "segments", json!(calls.segments.len()));
    let doubtful = calls.trios.iter().filter(|trio| is_doubtful(trio)).count();
    set(&mut status, "trios_with_doubtful_parents", json!(doubtful));
    if doubtful > 0 {
        warn!(
            "{doubtful} children have segments on more than 2 chromosomes, or genotypes at more than 5 % of the \
             other sites that they cannot have from both parents. The samples or the parents can be mixed \
             up: check them with warptile relatedness (--counts names them)"
        );
    }
    if let Some(selected) = &selected {
        selected.describe(&mut status, selected.alleles());
    }
    set(&mut status, "out", json!(args.out.display().to_string()));
    state_basis(&engine, &mut status);
    Ok(finish(status, started, engine.range_fetch_stats()))
}

/// Whether the samples or the parents may be mixed up.
const fn is_doubtful(trio: &TrioSites) -> bool {
    trio.contigs > 2 || trio.impossible.saturating_mul(20) > trio.sites
}

fn segments_table(segments: &[UpdSegment], names: &[String], meta: &StoreMeta) -> String {
    let mut out = "CHILD\tFATHER\tMOTHER\tCHROM\tSTART\tEND\tLENGTH\tPARENT\tTYPE\tSITES\t\
                   ONLY_THIS_PARENT\tAGAINST\tPARENT_HET_CHILD_HOM\tPARENT_HET_CHILD_HET\t\
                   PART_OF_CHROM\tQUALITY\n"
        .to_owned();
    for segment in segments {
        let trio = usize::try_from(segment.trio).ok();
        let names = trio.and_then(|nth| names.get(nth));
        let kind = match segment.kind {
            UpdKind::Isodisomy => "isodisomy",
            UpdKind::Heterodisomy => "heterodisomy",
            UpdKind::Unclear => "unclear",
        };
        let counts = segment.counts;
        // Formatting into a `String` cannot fail.
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{kind}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.1}",
            names.map_or(".", String::as_str),
            meta.contigs.name_or_fallback(segment.contig),
            segment.start_0based.saturating_add(1),
            segment.end_0based_excl,
            segment.end_0based_excl.saturating_sub(segment.start_0based),
            if segment.is_paternal {
                "father"
            } else {
                "mother"
            },
            counts.sites,
            counts.only_this_parent,
            counts.against,
            counts.child_hom,
            counts.child_het,
            segment.part_of_contig,
            segment.phred_quality,
        );
    }
    out
}

fn counts_table(trios: &[TrioSites], names: &[String]) -> String {
    let mut out =
        "CHILD\tFATHER\tMOTHER\tSITES\tIMPOSSIBLE\tCHROMS_WITH_SEGMENTS\tDOUBTFUL_PARENTS\n"
            .to_owned();
    for (trio, names) in trios.iter().zip(names) {
        let doubtful = if is_doubtful(trio) { "yes" } else { "no" };
        let _ = writeln!(
            out,
            "{names}\t{}\t{}\t{}\t{doubtful}",
            trio.sites, trio.impossible, trio.contigs
        );
    }
    out
}
