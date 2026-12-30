//! `warptile ld`: nearly independent alleles.

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use rayon::prelude::*;
use serde_json::json;
use warptile_analytics::{
    AllelesByWindow, GwasRegion, LdMatrixFormat, LdMatrixOptions, PruneWindow, Pruned, Pruning,
    SiteLimits, SitePlan, encode_ld_matrix_npz, format_ld_matrix_coo, format_ld_matrix_mtx,
    format_ld_matrix_tsv,
};
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use crate::args_pca::{CommonSiteArgs, LdArgs, LdMatrixFormatArg};
use crate::cmd_analytics::{finish, region, set};
use crate::cmd_clump::run_clump;
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::write_file;
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::pca_loadings::CHOICE;
use crate::relatives_input::read_keep;
use crate::sample_lookup::SampleLookup;
use crate::selection::{SelectedAlleles, Tested, chosen_samples};
use crate::store_meta::StoreMeta;

fn bad(what: &str) -> CoreError {
    CoreError::Codec(what.to_owned())
}

/// Reads the options that choose alleles.
///
/// # Errors
/// Returns [`CoreError::Codec`] for numbers outside of their range.
pub fn pruning(args: &CommonSiteArgs) -> Result<Pruning, CoreError> {
    let is_part = |v: f64| (0.0..=1.0).contains(&v);
    if !is_part(args.min_call_rate) || !(0.0..=0.5).contains(&args.min_maf) {
        return Err(bad(
            "--min-call-rate is a number from 0 to 1, and --min-maf from 0 to 0.5",
        ));
    }
    let usage = "--indep-pairwise needs a window such as 1000kb or 50, a step from 1 to the size of the \
                 window (1 if that is a distance), and a squared correlation from 0 to 1";
    let [window, step, max_r2] = args.indep_pairwise.as_slice() else {
        return Err(bad(usage));
    };
    let step: usize = step.parse().map_err(|_| bad(usage))?;
    let max_r2: f64 = max_r2.parse().map_err(|_| bad(usage))?;
    let window = window.to_ascii_lowercase();
    let window = match window.strip_suffix("kb") {
        Some(length) => {
            let length: f64 = length.parse().map_err(|_| bad(usage))?;
            let bases = (length * 1_000.0).round();
            if step != 1 || !(1.0..=1e9).contains(&bases) {
                return Err(bad(usage));
            }
            #[expect(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                reason = "checked above"
            )]
            let bases = bases as u32;
            PruneWindow::Bases(bases)
        }
        None => PruneWindow::Sites {
            size: window.parse().map_err(|_| bad(usage))?,
            step,
        },
    };
    let is_wrong = matches!(window, PruneWindow::Sites { size, step } if step == 0 || step > size);
    if is_wrong || !is_part(max_r2) {
        return Err(bad(usage));
    }
    Ok(Pruning {
        limits: SiteLimits {
            min_maf: args.min_maf,
            min_call_rate: args.min_call_rate,
        },
        window,
        max_r2,
    })
}

/// The samples of the store or of `--samples`, and those among them that `--keep` names.
///
/// # Errors
/// Returns errors of reading the file and the samples, and of `--samples`.
pub fn people(
    args: &CommonSiteArgs,
    groups: &[String],
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(Vec<GlobalSubjectId>, Vec<bool>), CoreError> {
    let mut subjects = engine.live_subjects(args.modality.map(ModalitySlot::from))?;
    meta.ensure_samples_loaded()?;
    let chosen = chosen_samples(&args.samples, groups, engine, meta)?;
    let mut kept = match &args.keep {
        Some(path) => read_keep(path, &SampleLookup::new(meta, &subjects), &subjects)?,
        None => vec![true; subjects.len()],
    };
    if let Some(chosen) = chosen {
        let is_chosen = |s: &GlobalSubjectId| chosen.binary_search(s).is_ok();
        let mut is_left = subjects.iter().map(is_chosen);
        kept.retain(|_| is_left.next() == Some(true));
        subjects.retain(is_chosen);
    }
    if !kept.contains(&true) {
        return Err(bad("no samples are left"));
    }
    Ok((subjects, kept))
}

/// Those of `subjects` for which `kept` is `wanted`.
pub fn those(subjects: &[GlobalSubjectId], kept: &[bool], wanted: bool) -> Vec<GlobalSubjectId> {
    let subjects = subjects.iter().zip(kept);
    let subjects = subjects.filter(|(_, kept)| **kept == wanted);
    subjects.map(|(subject, _)| *subject).collect()
}

/// The rule in words, for the header of a file.
pub fn rule(args: &CommonSiteArgs) -> String {
    format!(
        "indep-pairwise {} min-maf {} min-call-rate {}",
        args.indep_pairwise.join(" "),
        args.min_maf,
        args.min_call_rate
    )
}

/// Adds to a status how alleles were chosen.
pub fn describe(result: &mut serde_json::Value, args: &CommonSiteArgs, found: &Pruned) {
    set(result, "usable_sites", json!(found.usable));
    set(result, "independent_alleles", json!(found.count));
    set(result, "min_maf", json!(args.min_maf));
    set(result, "min_call_rate", json!(args.min_call_rate));
    set(
        result,
        "indep_pairwise",
        json!(args.indep_pairwise.join(" ")),
    );
}

/// Calls `visit` for each of `alleles` in the order of the store, with its chromosome, position, `REF`
/// and `ALT` as columns of a table.
///
/// # Errors
/// Returns errors of the site index.
pub fn for_each_name(
    alleles: &AllelesByWindow,
    meta: &mut StoreMeta,
    mut visit: impl FnMut(&warptile_core::AlleleUid, &str),
) -> Result<(), CoreError> {
    let contigs = meta.contigs.clone();
    // Loads the index if its format cannot be read window by window.
    meta.region_sites()?;
    let labels = meta.window_alleles()?;
    let windows: Vec<_> = alleles.iter().collect();
    let chunk_size = rayon::current_num_threads().saturating_mul(4).max(16);
    for chunk in windows.chunks(chunk_size) {
        let resolved: Vec<Vec<(warptile_core::AlleleUid, String)>> = chunk
            .par_iter()
            .map(|&(window, wanted)| {
                let chrom = contigs.name_or_fallback(window.contig);
                let mut left = wanted.clone();
                let mut out = Vec::with_capacity(wanted.len());
                for site in labels.labels_of(*window)?.sites()? {
                    if left.remove(&site.allele_uid) {
                        let pos = u64::from(site.pos_0based) + 1;
                        let [reference, alt] =
                            [&site.ref_bases, &site.alt_bases].map(|b| String::from_utf8_lossy(b));
                        out.push((
                            site.allele_uid,
                            format!("{chrom}\t{pos}\t{reference}\t{alt}"),
                        ));
                    }
                }
                if !left.is_empty() {
                    return Err(CoreError::NotFound(format!(
                        "{} alleles near {chrom}:{} are not in the site index",
                        left.len(),
                        window.start_pos_0based()
                    )));
                }
                Ok(out)
            })
            .collect::<Result<Vec<_>, CoreError>>()?;
        for entries in resolved {
            for (uid, name) in entries {
                visit(&uid, &name);
            }
        }
    }
    Ok(())
}

/// Executes `warptile ld`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on wrong options or if no position can be used, or propagates query
/// and write errors.
pub async fn run_ld(args: &LdArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    if args.matrix.export_matrix.is_none() && args.out.as_os_str().is_empty() {
        return Err(bad("--out is required unless --export-matrix is supplied"));
    }
    if args
        .matrix
        .export_matrix
        .as_ref()
        .is_some_and(|p| p.as_os_str().is_empty())
    {
        return Err(bad("--export-matrix path cannot be empty"));
    }
    let pruning = pruning(&args.sites)?;
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.sites.min_gq.as_deref())?;
    warn_about_basis(&engine, args.sites.min_gq.is_some());
    warn_if_unused(&meta, "ld compares")?;
    let (subjects, kept) = people(&args.sites, &args.filter.group, &engine, &mut meta)?;
    let region: GwasRegion = region((&args.contig, None, None), &meta)?;
    let modality = args.sites.modality.map(ModalitySlot::from);
    let mut plan = SitePlan::new(those(&subjects, &kept, true), modality)?;
    if let Some(depth) = args.sites.min_depth {
        let filter = depth_filter(&meta, depth, plan.subjects().iter().copied())?;
        plan.require_depth(filter);
    }
    if let Some(table) = &args.clumping.clump {
        plan.restrict(region, None);
        let result = run_clump(table, args, plan, &engine, &mut meta)?;
        return Ok(finish(result, started, engine.range_fetch_stats()));
    }
    let tested_ctx = args.sites.min_depth.map(|d| Tested {
        everyone: plan.subjects().to_vec(),
        by_status: None,
        min_depth: Some(d),
        technology: modality,
    });
    let selected = SelectedAlleles::find(
        &args.filter,
        None,
        region,
        tested_ctx.as_ref(),
        &engine,
        &mut meta,
    )?;
    plan.restrict(region, selected.as_ref().map(|s| s.by_window().clone()));
    if let Some(matrix_path) = &args.matrix.export_matrix {
        let mut result = export_ld_matrix(matrix_path, args, &plan, &engine, &mut meta)?;
        if let Some(selected) = &selected {
            selected.describe(&mut result, selected.alleles());
        }
        if !args.out.as_os_str().is_empty() {
            let found = engine.prune(&plan, &pruning)?;
            if found.count == 0 {
                return Err(bad(
                    "no position on an autosome passes --min-maf and --min-call-rate",
                ));
            }
            let rule = rule(&args.sites);
            let mut text = format!("{CHOICE}{rule}\nCHROM\tPOS\tREF\tALT\n");
            for_each_name(&found.kept, &mut meta, |_, name| {
                let _ = writeln!(text, "{name}");
            })?;
            write_file(&args.out, &text)?;
            describe(&mut result, &args.sites, &found);
            set(&mut result, "out", json!(args.out.display().to_string()));
        }
        state_basis(&engine, &mut result);
        return Ok(finish(result, started, engine.range_fetch_stats()));
    }
    let found = engine.prune(&plan, &pruning)?;
    if found.count == 0 {
        return Err(bad(
            "no position on an autosome passes --min-maf and --min-call-rate",
        ));
    }
    let rule = rule(&args.sites);
    let mut text = format!("{CHOICE}{rule}\nCHROM\tPOS\tREF\tALT\n");
    for_each_name(&found.kept, &mut meta, |_, name| {
        // Formatting into a `String` cannot fail.
        let _ = writeln!(text, "{name}");
    })?;
    write_file(&args.out, &text)?;
    let mut result = json!({ "samples": plan.subjects().len() });
    describe(&mut result, &args.sites, &found);
    if let Some(selected) = &selected {
        selected.describe(&mut result, selected.alleles());
    }
    set(&mut result, "out", json!(args.out.display().to_string()));
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
}

fn infer_matrix_format(path: &Path, explicit: Option<LdMatrixFormatArg>) -> LdMatrixFormat {
    if let Some(fmt) = explicit {
        return match fmt {
            LdMatrixFormatArg::Tsv => LdMatrixFormat::Tsv,
            LdMatrixFormatArg::Coo => LdMatrixFormat::Coo,
            LdMatrixFormatArg::Mtx => LdMatrixFormat::Mtx,
            LdMatrixFormatArg::Npz => LdMatrixFormat::Npz,
        };
    }
    match path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase)
        .as_deref()
    {
        Some("mtx") => LdMatrixFormat::Mtx,
        Some("coo") => LdMatrixFormat::Coo,
        Some("npz") => LdMatrixFormat::Npz,
        _ => LdMatrixFormat::Tsv,
    }
}

fn export_ld_matrix(
    path: &Path,
    args: &LdArgs,
    plan: &SitePlan,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<serde_json::Value, CoreError> {
    if !(0.0..=1.0).contains(&args.matrix.matrix_min_r2) {
        return Err(bad("--matrix-min-r2 must be within 0.0..=1.0"));
    }
    let bases_f = (args.matrix.matrix_window_kb * 1_000.0).round();
    if !(1.0..=1e9).contains(&bases_f) {
        return Err(bad("--matrix-window-kb must be between 0.001 and 1e6"));
    }
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "bounded to 1..=1e9 above"
    )]
    let window_bp = bases_f as u32;
    let options = LdMatrixOptions {
        limits: SiteLimits {
            min_maf: args.sites.min_maf,
            min_call_rate: args.sites.min_call_rate,
        },
        window_bp,
        min_r2: args.matrix.matrix_min_r2,
        include_diagonal: args.matrix.include_diagonal,
    };
    let matrix = engine.ld_matrix(plan, &options)?;
    let fmt = infer_matrix_format(path, args.matrix.matrix_format);
    let fmt_name = match fmt {
        LdMatrixFormat::Tsv => {
            let mut by_win = AllelesByWindow::new();
            for s in &matrix.sites {
                if let Some(w) = warptile_analytics::allele_window(&s.uid) {
                    by_win.entry(w).or_default().insert(s.uid);
                }
            }
            let mut uid_to_label = std::collections::HashMap::with_capacity(matrix.sites.len());
            for_each_name(&by_win, meta, |uid, name| {
                uid_to_label.insert(*uid, name.to_owned());
            })?;
            let labels: Vec<String> = matrix
                .sites
                .iter()
                .map(|s| {
                    uid_to_label
                        .get(&s.uid)
                        .cloned()
                        .unwrap_or_else(|| format!(".\t{}\t.\t.", u64::from(s.pos_0based) + 1))
                })
                .collect();
            write_file(path, &format_ld_matrix_tsv(&matrix, &labels))?;
            "tsv"
        }
        LdMatrixFormat::Coo => {
            write_file(path, &format_ld_matrix_coo(&matrix))?;
            "coo"
        }
        LdMatrixFormat::Mtx => {
            write_file(
                path,
                &format_ld_matrix_mtx(&matrix, args.matrix.include_diagonal),
            )?;
            "mtx"
        }
        LdMatrixFormat::Npz => {
            let bytes = encode_ld_matrix_npz(&matrix, args.matrix.include_diagonal)?;
            let mut out = crate::output::OutputFile::create(path)?;
            std::io::Write::write_all(&mut out, &bytes)
                .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
            out.commit()?;
            "npz"
        }
    };
    Ok(json!({
        "samples": matrix.n_samples,
        "matrix_sites": matrix.sites.len(),
        "matrix_entries": matrix.entries.len(),
        "matrix_format": fmt_name,
        "matrix_window_bp": window_bp,
        "matrix_min_r2": args.matrix.matrix_min_r2,
        "include_diagonal": args.matrix.include_diagonal,
        "export_matrix": path.display().to_string(),
    }))
}
