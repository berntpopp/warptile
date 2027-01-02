//! `warptile gene-test`: tests of all rare alleles of a gene together.

use std::collections::BTreeSet;
use std::io::Write as _;
use std::sync::Arc;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use serde_json::json;
use warptile_analytics::{
    GeneAllele, GenePlan, GeneTestOptions, GwasRegion, LocoOptions, relatives_memory_budget,
};
use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, ModalitySlot, PartitionKind, WindowId,
};

use crate::args_analytics::GeneTestArgs;
use crate::cmd_analytics::{finish, region, region_includes_chry, set};
use crate::cmd_gene_extra::{SummaryExporter, peak_rss_mib};
use crate::cmd_read::apply_min_gq;
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::gene_alleles::TestedAlleles;
use crate::gene_ergonomics::{
    CollapseDiagnostics, ExcludedTableConfig, prepare_gene_test_args, run_table_excluding_masks,
    warn_excluded_summary_export,
};
use crate::gene_priors::{GenePriors, GeneRowSpool, expand_genes_arg, load_priors};
use crate::gwas_models::Described;
use crate::loco_traits::LocoTraits;
use crate::output::OutputFile;
use crate::selection::{describe_rejected, reject_genotypes};
use crate::store_meta::StoreMeta;
use crate::store_open::{apply_assume_hom_ref_args, open_store_for_read};
use crate::traits::Traits;

/// Genotypes read so far of a gene.
#[derive(Default)]
pub(super) struct Gathered {
    pub(super) alleles: Vec<(Arc<GeneAllele>, u64)>,
}

/// Executes `warptile gene-test`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] on unknown contigs, genes and annotations, [`CoreError::Codec`] on
/// malformed masks and traits, or propagates query and write errors.
#[allow(clippy::too_many_lines)]
pub async fn run_gene_test(args: &mut GeneTestArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    args.genes = expand_genes_arg(&args.genes)?;
    let prepared = prepare_gene_test_args(args)?;
    let mut options = options(args)?;
    // Fail fast on unknown `--exclude-from-gene-p` before opening the store when all mask names
    // are known from CLI args (keep the late check for `--set-list` / `--mask-def`, `#78`).
    if !args.ergonomics.exclude_from_gene_p.is_empty()
        && args.set_list.is_none()
        && args.mask_def.is_none()
    {
        let planned = planned_mask_names(args)?;
        let _ = prepared.resolve_excluded(&planned)?;
    }
    let (mut engine, mut meta, _keyring) = if options.recessive_compound_het {
        // Load callset headers so `--recessive-compound-het` can distinguish contig-wide phased
        // callsets (no `PS`/`PSL`/`PID`) from read-backed phased callsets (`#71` B2).
        let (e, mut m, k) = open_store_for_read(&args.access).await?;
        m.ensure_headers_loaded()?;
        (e, m, k)
    } else {
        open_store_for_query(&args.access).await?
    };
    let priors = load_priors(&args.priors, &meta.annotations_dir(), &args.annotation)?;
    apply_min_gq(&mut engine, args.traits.min_gq.as_deref())?;
    apply_assume_hom_ref_args(&mut engine, &meta, &args.hom_ref)?;
    warn_about_basis(&engine, args.traits.min_gq.is_some());
    warn_if_unused(&meta, "gene-test counts")?;
    let modality = args.modality.map(ModalitySlot::from);
    let groups = &args.filter.group;
    let (mut traits, mut skipped_traits) = Traits::load_with_skip(
        &args.traits,
        groups,
        &engine,
        &mut meta,
        modality,
        args.ergonomics.skip_failed_traits,
    )?;
    // Validate and fit all null models up front BEFORE opening tiles or scanning alleles (`#84.4`).
    validate_traits_upfront(
        &engine,
        &mut traits,
        modality,
        args.ergonomics.skip_failed_traits,
        &mut skipped_traits,
    )?;
    let region = region((&args.contig, None, None), &meta)?;
    let call_filter = setup_call_filter(args, region, &mut engine, &mut meta)?;
    let tested = traits.tested(&args.traits, modality);
    let alleles = TestedAlleles::find(args, region, &tested, &engine, &mut meta)?;
    let excluded = prepared.resolve_excluded(&alleles.masks)?;
    if args.export_summary.is_some() && !args.ergonomics.export_control_masks {
        warn_excluded_summary_export(&excluded);
    }
    // Auto-enable STAAR-O when scored BED enhancer masks are provided (`#35 Part B M5`).
    if alleles.extra.has_bed_scores && !options.recessive_compound_het {
        options.staar_o = true;
    }
    let names: Vec<&str> = alleles.masks.iter().map(String::as_str).collect();
    let depth = traits.depth_filter(&args.traits, &engine, &meta, modality)?;
    let loco = LocoTraits::new(&engine, &args.loco, &traits, modality, depth.as_ref())?;
    if let Some(f) = call_filter.filter(|_| args.loco.loco) {
        f.reset_for_region(&mut engine, region)?;
    }
    let contig_wide_phase = options
        .recessive_compound_het
        .then(|| contig_wide_phased_subjects(&engine, &meta, modality))
        .filter(|subjects| !subjects.is_empty());
    let has_chry = region_includes_chry(&engine, region)
        && alleles.picks.iter().any(|(w, _)| {
            engine.current_snapshot().contig_kind(w.contig) == ContigPloidyKind::ChrY
        });
    let relatives_budget = if traits.related.is_some() && has_chry {
        let threads = rayon::current_num_threads().max(1);
        LocoOptions::relatives_budget(relatives_memory_budget(), threads, true)
    } else {
        relatives_memory_budget()
    };
    let mut first: Option<Described> = None;
    let mut plan = |contig: Option<ContigId>| {
        build_gene_plan(
            &engine,
            &traits,
            &loco,
            modality,
            depth.as_ref(),
            relatives_budget,
            contig,
            contig_wide_phase.as_ref(),
            &mut first,
        )
    };

    let table = Table {
        sets: alleles.sets()?,
        masks: &names,
        max_af: &args.max_af,
        traits: &traits.names,
        case_control: args.traits.case_control,
        options,
        extra: &alleles.extra,
        with_priors: priors.is_some(),
    };
    let mut exporter = args
        .export_summary
        .as_deref()
        .map(|prefix| {
            SummaryExporter::create(
                prefix,
                &alleles.extra.track_names,
                &alleles.extra.track_scales,
                args.export_min_mac,
            )
        })
        .transpose()?;
    let allele_labels = if exporter.is_some() {
        meta.region_sites()?;
        Some(meta.window_alleles()?)
    } else {
        None
    };
    let (tested_sets, diagnostics) = run_gene_table(
        args,
        region,
        &engine,
        &meta,
        &table,
        &alleles,
        &excluded,
        allele_labels.as_ref(),
        exporter.as_mut(),
        priors.as_ref(),
        &mut plan,
    )?;
    let exported_summary = exporter.map(SummaryExporter::commit).transpose()?;
    let loco_desc = loco.describe();
    if let Some((relatives, constant)) = first {
        if let Some(relatives) = relatives {
            traits.report_relatives(&relatives);
        }
        traits.report_constant(&constant);
    }
    let mut out = finalize_gene_test_result(
        args,
        &engine,
        &traits,
        &alleles,
        &names,
        options,
        tested_sets,
        diagnostics,
        &excluded,
        region,
        exported_summary,
        loco_desc,
        &skipped_traits,
        started,
    );
    if let Some(p) = &priors {
        set(&mut out, "gene_priors", p.describe());
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn run_gene_table(
    args: &GeneTestArgs,
    region: GwasRegion,
    engine: &WarptileEngine,
    meta: &crate::store_meta::StoreMeta,
    table: &Table<'_>,
    alleles: &TestedAlleles,
    excluded: &BTreeSet<String>,
    allele_labels: Option<&crate::store_meta::WindowAlleles>,
    mut exporter: Option<&mut SummaryExporter>,
    priors: Option<&GenePriors>,
    plan: &mut impl FnMut(Option<ContigId>) -> Result<GenePlan, CoreError>,
) -> Result<(usize, CollapseDiagnostics), CoreError> {
    let mut file = OutputFile::create(&args.out)?;
    let mut diagnostics = CollapseDiagnostics::default();
    let mut write = |text: &str| {
        diagnostics.observe_tsv_chunk(text);
        file.write_all(text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", args.out.display())))
    };
    write(&table.header())?;
    let name = |id: WindowId| meta.contigs.name_or_fallback(id.contig);
    let one = if args.loco.loco {
        None
    } else {
        Some(plan(None)?)
    };
    if let Some(exp) = exporter.as_deref_mut() {
        let meta_plan = if one.is_none() {
            Some(plan(region.contig)?)
        } else {
            None
        };
        if let Some(p) = one.as_ref().or(meta_plan.as_ref()) {
            exp.write_trait_metadata(engine, p, table.traits, region.contig, &meta.contigs)?;
        }
    }
    let excluded_cfg = (!excluded.is_empty())
        .then(|| {
            Ok::<_, CoreError>(ExcludedTableConfig {
                sets: alleles.sets()?,
                masks: table.masks,
                excluded_masks: excluded,
                export_control_masks: args.ergonomics.export_control_masks,
                max_af: table.max_af,
                traits: table.traits,
                case_control: table.case_control,
                options: table.options,
                extra: table.extra,
            })
        })
        .transpose()?;
    let mut spool: Option<GeneRowSpool> =
        priors.map(|_| GeneRowSpool::new(&args.out)).transpose()?;
    let (mut tested_sets, mut failed_fits) = (0_usize, 0_u64);
    for picks in alleles.picks.chunk_by(|a, b| a.0.contig == b.0.contig) {
        let contig = picks.first().map(|(id, _)| id.contig);
        let of_contig = if one.is_none() {
            Some(plan(contig)?)
        } else {
            None
        };
        if let Some(plan) = one.as_ref().or(of_contig.as_ref()) {
            let sets = if let Some(cfg) = excluded_cfg.as_ref() {
                run_table_excluding_masks(
                    cfg,
                    engine,
                    plan,
                    picks,
                    name,
                    allele_labels,
                    exporter.as_deref_mut(),
                    spool.as_mut(),
                    &mut write,
                )?
            } else {
                table.run(
                    engine,
                    plan,
                    picks,
                    name,
                    allele_labels,
                    exporter.as_deref_mut(),
                    spool.as_mut(),
                    &mut write,
                )?
            };
            tested_sets = tested_sets.saturating_add(sets);
            failed_fits = failed_fits.saturating_add(plan.take_failed_fits());
        }
    }
    if let (Some(priors), Some(spool)) = (priors, spool) {
        spool.write_with_fdr(&mut write, priors)?;
    }
    file.commit()?;
    diagnostics.failed_fits = failed_fits;
    Ok((tested_sets, diagnostics))
}

#[allow(clippy::too_many_arguments)]
fn finalize_gene_test_result(
    args: &GeneTestArgs,
    engine: &WarptileEngine,
    traits: &Traits,
    alleles: &TestedAlleles,
    names: &[&str],
    options: GeneTestOptions,
    tested_sets: usize,
    diagnostics: CollapseDiagnostics,
    excluded: &BTreeSet<String>,
    region: GwasRegion,
    exported_summary: Option<(String, String, usize)>,
    loco_desc: Option<serde_json::Value>,
    skipped_traits: &[(String, String)],
    started: Instant,
) -> serde_json::Value {
    let kind = match (&args.regions, &args.set_list) {
        (Some(_), _) => "regions",
        (None, Some(_)) => "sets",
        (None, None) => "genes",
    };
    let mut result = json!({
        kind: tested_sets,
        "masks": names,
        "alleles_in_masks": alleles.picks.iter().map(|(_, p)| p.len()).sum::<usize>(),
        "options": options,
        "out": args.out.display().to_string(),
    });
    diagnostics.finish(&mut result, options, excluded);
    if !skipped_traits.is_empty() {
        let skipped: Vec<serde_json::Value> = skipped_traits
            .iter()
            .map(|(name, reason)| json!({ "trait": name, "reason": reason }))
            .collect();
        set(&mut result, "skipped_traits", json!(skipped));
    }
    if let Some(rss_mib) = peak_rss_mib() {
        set(&mut result, "peak_rss_mib", json!(rss_mib));
    }
    if let Some((sum_path, cov_path, blocks)) = exported_summary {
        let mut exp = json!({
            "sumstats": sum_path,
            "covariance": cov_path,
            "blocks": blocks,
        });
        if !excluded.is_empty() {
            let list: Vec<&str> = excluded.iter().map(String::as_str).collect();
            let key = if args.ergonomics.export_control_masks {
                "exported_control_masks"
            } else {
                "omitted_excluded_masks"
            };
            set(&mut exp, key, json!(list));
        }
        set(&mut result, "export_summary", exp);
    }
    if let Some(loco) = loco_desc {
        set(&mut result, "loco", loco);
    }
    describe_rejected(&mut result, engine);
    traits.describe(&mut result);
    alleles.describe(&mut result, region);
    state_basis(engine, &mut result);
    finish(result, started, engine.range_fetch_stats())
}

/// Fits every trait's null model up front before opening tiles or scanning alleles (`#84.4`).
/// Names both the trait column and offending covariate(s) on failure, and skips failed traits when
/// `skip_failed` (`--skip-failed-traits`) is enabled.
fn validate_traits_upfront(
    engine: &WarptileEngine,
    traits: &mut Traits,
    modality: Option<ModalitySlot>,
    skip_failed: bool,
    skipped: &mut Vec<(String, String)>,
) -> Result<(), CoreError> {
    let mut keep_names = Vec::with_capacity(traits.names.len());
    let mut keep_cols = Vec::with_capacity(traits.columns.len());
    let mut pruned = false;
    for (idx, (name, col)) in traits
        .names
        .drain(..)
        .zip(traits.columns.drain(..))
        .enumerate()
    {
        let col_num = idx.saturating_add(1);
        match engine.gene_plan(
            traits.kind,
            std::slice::from_ref(&col),
            traits.covariates.as_ref(),
            &[],
            modality,
        ) {
            Ok(_) => {
                keep_names.push(name);
                keep_cols.push(col);
            }
            Err(err) => {
                let raw = err.to_string();
                let detail = raw
                    .strip_prefix("codec error: ")
                    .unwrap_or(&raw)
                    .strip_prefix("trait column 1: ")
                    .unwrap_or(&raw);
                let msg = format!("trait {name:?} (column {col_num}): {detail}");
                if skip_failed {
                    tracing::warn!("skipping failed {msg}");
                    skipped.push((name, msg));
                    pruned = true;
                } else {
                    return Err(CoreError::Codec(msg));
                }
            }
        }
    }
    if keep_names.is_empty() {
        let summary = skipped
            .iter()
            .map(|(_, r)| r.as_str())
            .collect::<Vec<_>>()
            .join("; ");
        return Err(CoreError::Codec(format!(
            "all traits failed upfront null-model validation: {summary}"
        )));
    }
    traits.names = keep_names;
    traits.columns = keep_cols;
    if pruned {
        traits.recompute_tested();
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn build_gene_plan(
    engine: &WarptileEngine,
    traits: &Traits,
    loco: &LocoTraits<'_>,
    modality: Option<ModalitySlot>,
    depth: Option<&warptile_analytics::DepthFilter>,
    relatives_budget: u64,
    contig: Option<ContigId>,
    contig_wide_phase: Option<&BTreeSet<GlobalSubjectId>>,
    first: &mut Option<Described>,
) -> Result<GenePlan, CoreError> {
    let (columns, own) = loco.of(contig);
    let mut plan = engine.gene_plan(
        traits.kind,
        &columns,
        traits.covariates.as_ref(),
        &own,
        modality,
    )?;
    if let Some(subjects) = contig_wide_phase
        && !subjects.is_empty()
    {
        plan.enable_contig_wide_phase(subjects.clone());
    }
    let reports = traits
        .related
        .as_ref()
        .map(|p| plan.correct_for_relatives_with_budget(p, relatives_budget))
        .transpose()?;
    first.get_or_insert_with(|| (reports, plan.constant_covariates.clone()));
    if let Some(depth) = depth {
        plan.require_depth(depth.clone());
    }
    Ok(plan)
}

/// Subjects whose active germline callset headers declare NO phase-set tags (`PS`, `PSL`, `PID`),
/// matching `compound_phase.rs` `Sets::None`: only these subjects may treat tile `PhasePlane`
/// `0|1`/`1|0` order as contig-wide cis/trans (`#71` B2).
fn contig_wide_phased_subjects(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    modality: Option<ModalitySlot>,
) -> BTreeSet<GlobalSubjectId> {
    let mut contig_wide = BTreeSet::new();
    let mut has_phase_sets = BTreeSet::new();
    for (_, callset) in engine.callsets() {
        if callset.status != CallsetStatus::Active
            || callset.partition != PartitionKind::GermlineDiploid
            || modality.is_some_and(|m| callset.modality != m)
        {
            continue;
        }
        let declares_ps = callset
            .header_template_sha256
            .as_ref()
            .and_then(|digest| meta.headers.get(digest))
            .is_none_or(|header| {
                ["PS", "PSL", "PID"].into_iter().any(|key| {
                    let prefix = format!("##FORMAT=<ID={key},");
                    header.meta_lines().iter().any(|l| l.starts_with(&prefix))
                })
            });
        if declares_ps {
            has_phase_sets.insert(callset.subject);
        } else {
            contig_wide.insert(callset.subject);
        }
    }
    // If a subject has multiple modalities and any declares explicit PS, do not merge them as cis.
    for subj in has_phase_sets {
        contig_wide.remove(&subj);
    }
    contig_wide
}

/// Resolves the mask names implied by CLI flags when `--set-list` / `--mask-def` are absent,
/// matching `TestedAlleles::find` so `--exclude-from-gene-p` fails before opening the store.
fn planned_mask_names(args: &GeneTestArgs) -> Result<Vec<String>, CoreError> {
    let has_bed_masks = !args.mask_bed.is_empty();
    let is_by_annotation = args.regions.is_none();
    let mut names = Vec::new();
    if is_by_annotation
        && (!has_bed_masks || !args.masks.is_empty() || !args.masks_where.is_empty())
    {
        if !args.masks.is_empty() {
            for spec in &args.masks {
                let (name, _) = crate::gene_masks::split_mask_spec(spec)?;
                names.push(name.to_owned());
            }
        } else if args.masks_where.is_empty() {
            if args.filter.expression.is_some() {
                names.push("where".to_owned());
            } else {
                names.push("high".to_owned());
                names.push("high_moderate".to_owned());
            }
        }
    }
    let by_effect_empty = names.is_empty();
    if !(has_bed_masks && args.masks_where.is_empty()) {
        if by_effect_empty && args.masks_where.is_empty() {
            let name = if args.filter.expression.is_some() {
                "where"
            } else {
                "all"
            };
            names.push(name.to_owned());
        } else {
            for spec in &args.masks_where {
                let Some((name, cond)) = spec.split_once('=') else {
                    return Err(CoreError::Codec(format!(
                        "--mask-where {spec:?}: a mask is written as NAME=EXPR"
                    )));
                };
                let name = name.trim();
                if cond.trim().is_empty() || cond.starts_with('=') {
                    return Err(CoreError::Codec(format!(
                        "--mask-where {spec:?}: a mask is written as NAME=EXPR"
                    )));
                }
                names.push(name.to_owned());
            }
        }
    }
    for spec in &args.mask_bed {
        let Some((name, path)) = spec.split_once('=') else {
            return Err(CoreError::Codec(format!(
                "--mask-bed {spec:?}: expected NAME=FILE (4-column BED with gene name in column 4)"
            )));
        };
        let name = name.trim();
        if name.is_empty() || path.trim().is_empty() {
            return Err(CoreError::Codec(format!(
                "--mask-bed {spec:?}: expected NAME=FILE (4-column BED with gene name in column 4)"
            )));
        }
        names.push(name.to_owned());
    }
    Ok(names)
}

fn setup_call_filter(
    args: &GeneTestArgs,
    region: warptile_analytics::GwasRegion,
    engine: &mut WarptileEngine,
    meta: &mut crate::store_meta::StoreMeta,
) -> Result<Option<crate::selection::CallFilterScope>, CoreError> {
    let Some(text) = args.traits.genotypes.as_deref() else {
        return Ok(None);
    };
    let read = if args.loco.loco {
        warptile_analytics::GwasRegion::default()
    } else {
        region
    };
    reject_genotypes(text, &args.filter, read, engine, meta).map(Some)
}

fn options(args: &GeneTestArgs) -> Result<GeneTestOptions, CoreError> {
    let positive = |v: &f64| v.is_finite() && *v > 0.0;
    let &[a, b] = args.weights.as_slice() else {
        return Err(CoreError::Codec("--weights takes two numbers".to_owned()));
    };
    if ![a, b].iter().all(positive) {
        return Err(CoreError::Codec("--weights must be positive".to_owned()));
    }
    if args.max_af.is_empty() || !args.max_af.iter().all(|v| positive(v) && *v <= 0.5) {
        return Err(CoreError::Codec(
            "--max-af must be above 0 and at most 0.5".to_owned(),
        ));
    }
    let rates = [args.min_call_rate, args.max_call_rate_difference];
    if !rates.iter().all(|r| (0.0..=1.0).contains(r)) {
        return Err(CoreError::Codec(
            "--min-call-rate and --max-call-rate-difference must be between 0 and 1".to_owned(),
        ));
    }
    let staar_o = !args.staar_weights.is_empty();
    Ok(GeneTestOptions {
        collapse_copies: u64::from(args.ergonomics.collapse_copies),
        weights: [a, b],
        min_call_rate: args.min_call_rate,
        max_call_rate_difference: args.max_call_rate_difference,
        skat_o: args.skat_o || args.gene_p,
        sbat: args.gene_p,
        spa: args.spa,
        recessive_compound_het: args.recessive_compound_het,
        staar_o,
        ..GeneTestOptions::default()
    })
}

#[path = "cmd_gene_table.rs"]
mod table;
use table::Table;
