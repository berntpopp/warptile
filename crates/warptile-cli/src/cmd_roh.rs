//! `warptile roh`: runs of homozygosity.

use std::fmt::Write as _;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::{GwasRegion, RohParams, RohPreset, RohReport, RohRequest, RohSegment};
use warptile_catalog::WarptileEngine;
use warptile_core::{ContigPloidyKind, CoreError, GlobalSubjectId, SexKaryotype};

use crate::args_roh::RohArgs;
pub use crate::args_roh::RohPresetArg;
use crate::cmd_analytics::{finish, set};
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, write_file};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::selection::{SelectedAlleles, Selection, chosen_samples};
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;

/// Persons below which the frequencies of a store say little.
const FEW_PERSONS: usize = 50;

/// Executes `warptile roh`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on a wrong expression, unknown samples and parameters out of range,
/// [`CoreError::NotFound`] on an unknown annotation or missing coverage, or propagates query and write
/// errors.
pub async fn run_roh(args: &RohArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, true);
    meta.ensure_samples_loaded()?;
    let live = engine.live_subjects(None)?;
    if live.len() < FEW_PERSONS && args.fixed_af.is_none() {
        warn!(
            "the store has {} persons, too few for good allele frequencies: runs can be missed or wrong. \
             Choose common alleles with --where, for example by a frequency of an annotation, and give \
             --fixed-af 0.4",
            live.len()
        );
    }
    let chosen = chosen_samples(&args.samples, &args.filter.group, &engine, &mut meta)?;
    let subjects = chosen.unwrap_or(live);
    let depth = args
        .min_depth
        .map(|depth| depth_filter(&meta, depth, subjects.iter().copied()));
    let depth = depth.transpose()?;
    let name = args.annotation.as_deref();
    let opened = Selection::open(&args.filter, name, None, &engine, &mut meta)?;
    let selected = opened.map(|(selection, mut layer)| {
        SelectedAlleles::of(&selection, layer.as_mut(), |_, _| true, &engine, &mut meta)
    });
    let selected = selected.transpose()?;
    let request = RohRequest {
        subjects,
        region: GwasRegion::default(),
        alleles: selected.as_ref().map(SelectedAlleles::by_window),
        depth,
    };
    let preset = RohPreset::from(args.preset);
    let mut params = RohParams::for_preset(preset);
    params.default_error_rate = args.error_rate;
    params.min_af = args.min_af;
    params.fixed_af = args.fixed_af;
    if let Some(min_sites) = args.min_sites {
        params.min_sites = min_sites;
    }
    if let Some(min_length) = args.min_length {
        params.min_length_bp = min_length;
    }
    if let Some(max_gap) = args.max_gap {
        params.max_gap_bp = max_gap;
    }
    if let Some(ld_bp) = args.ld_window_bp {
        params.ld_window_bp = (ld_bp > 0).then_some(ld_bp);
    }
    if args.autosome_length == Some(0) {
        return Err(CoreError::Codec(
            "--autosome-length must be at least 1 bp".to_owned(),
        ));
    }
    let report = engine.call_roh_with_summary(&request, &params)?;
    let calls = &report.calls;
    write_file(&args.out, &runs_table(calls, &meta))?;
    if let Some(path) = &args.totals {
        write_file(path, &totals_table(&report, &meta, args.autosome_length)?)?;
    }
    let mut status = json!({
        "persons": calls.len(),
        "runs": calls.iter().map(|(_, runs)| runs.len()).sum::<usize>(),
        "autosomal_covered_bp": report.autosomal_covered_bp,
        "sites_used": report.sites_used,
        "mean_ld_weight": (report.mean_ld_weight * 10_000.0).round() / 10_000.0,
        "ld_pairs_skipped_low_n": report.ld_pairs_skipped_low_n,
        "out": args.out.display().to_string(),
    });
    if report.ld_pairs_skipped_low_n > 0 {
        warn!(
            "ROH LD weighting skipped {} site pairs with fewer than {} usable diploid genotypes",
            report.ld_pairs_skipped_low_n, params.ld_min_cohort
        );
    }
    let unknown = unknown_sex(&engine, calls)?;
    if unknown > 0 {
        set(&mut status, "persons_of_unknown_sex", json!(unknown));
        warn!(
            "chrX outside of the pseudoautosomal regions is left out for {unknown} persons of unknown \
             sex, see warptile sex-check"
        );
    }
    if let Some(selected) = &selected {
        selected.describe(&mut status, selected.alleles());
    }
    state_basis(&engine, &mut status);
    Ok(finish(status, started, engine.range_fetch_stats()))
}

type Calls = [(GlobalSubjectId, Vec<RohSegment>)];

fn unknown_sex(engine: &WarptileEngine, calls: &Calls) -> Result<usize, CoreError> {
    let mut unknown = 0_usize;
    for (person, _) in calls {
        if engine.subject_karyotype(*person)? == SexKaryotype::Unknown {
            unknown = unknown.saturating_add(1);
        }
    }
    Ok(unknown)
}

fn runs_table(calls: &Calls, meta: &StoreMeta) -> String {
    let mut out = "SAMPLE\tCHROM\tSTART\tEND\tLENGTH\tSITES\tHOM_ALT\tHET\tQUALITY\n".to_owned();
    for (person, runs) in calls {
        let name = name_of(meta, *person);
        for run in runs {
            // Formatting into a `String` cannot fail.
            let _ = writeln!(
                out,
                "{name}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}",
                meta.contigs.name_or_fallback(run.contig),
                run.start_0based.saturating_add(1),
                run.end_0based_excl,
                run.length_bp,
                run.site_count,
                run.hom_alt_count,
                run.het_count,
                run.phred_quality,
            );
        }
    }
    out
}

fn totals_table(
    report: &RohReport,
    meta: &StoreMeta,
    autosome_len: Option<u64>,
) -> Result<String, CoreError> {
    let mut out = "SAMPLE\tRUNS\tLENGTH\tLONGEST\tAUTOSOMAL_LENGTH\tF_ROH\n".to_owned();
    for (person, runs) in &report.calls {
        let is_sex =
            |run: &RohSegment| meta.contigs.ploidy_kind(run.contig) != ContigPloidyKind::Autosome;
        let sum = |all: bool| -> u64 {
            let runs = runs.iter().filter(|run| all || !is_sex(run));
            runs.map(|run| u64::from(run.length_bp)).sum()
        };
        let longest = runs.iter().map(|run| run.length_bp).max().unwrap_or(0);
        let auto_len = sum(false);
        let f_roh = match report.f_roh(auto_len, autosome_len)? {
            Some(v) => format!("{v:.6}"),
            None => "NA".to_owned(),
        };
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{longest}\t{auto_len}\t{f_roh}",
            name_of(meta, *person),
            runs.len(),
            sum(true),
        );
    }
    Ok(out)
}
