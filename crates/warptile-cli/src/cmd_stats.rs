//! CLI handler for `warptile stats`: ultra-fast filtered Axis-2/Axis-3 & `.wsum` variant
//! counting and summaries per cohort, contig, group, consequence, and sample.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::time::Instant;

use serde_json::{Value, json};
use warptile_analytics::{
    AnalyticsEngine as _, StatsCountConfig, StatsWindowInput, StatsZygosity, VariantAlleleClass,
    make_stats_site,
};
use warptile_catalog::WarptileEngine;
use warptile_core::{
    AlleleUid, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot, WindowId,
};
use warptile_io::ContigRegistry;

use crate::annotation_layer::AnnotationLayer;
use crate::args_filter::FilterArgs;
use crate::args_stats::{StatsArgs, StatsFormatArg};
use crate::cmd_analytics::{finish, set};
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, write_file};
use crate::cmd_stats_io::{
    RegionFilter, collect_capsule_call_rejections, consequence_label, consequence_matches_filter,
    consequence_severity, format_stats_tsv, load_set_list_alleles, normalize_consequence_term,
    site_span,
};
use crate::cmd_write::{open_store_for_query, open_store_for_read};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::selection::{DEFAULT_ANNOTATION, SelectedAlleles, Tested, chosen_samples, with_groups};
use crate::store_meta::StoreMeta;
use crate::store_sites::RegionSites;
use crate::subject_table::SEX;

/// Windows loaded and folded per streaming batch, per Rayon worker thread.
const STATS_WINDOWS_PER_THREAD: usize = 16;

/// Executes `warptile stats`.
///
/// # Errors
/// Returns [`CoreError`] on invalid filter ranges, unknown regions/groups/samples, missing
/// capsules for `--pass-only`/`--min-dp`, or store read/write failures.
#[expect(
    clippy::too_many_lines,
    reason = "orchestrates composable region, gene, consequence, group, capsule, and stats filters"
)]
pub async fn run_stats(args: &StatsArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    validate_stats_args(args)?;

    let active_min_gq = args.min_gq.filter(|&g| g > 0);
    let wants_capsule_open = args.pass_only || args.min_dp.is_some() || active_min_gq.is_some();

    let (mut engine, mut meta, keyring) = if wants_capsule_open {
        open_store_for_read(&args.access).await?
    } else {
        open_store_for_query(&args.access).await?
    };
    let locus_only = engine.storage_profile().is_locus_only();
    let needs_capsules = if locus_only {
        // On locus-only stores without capsules, allow band-edge --min-gq (20/30) via Axis-3 bands;
        // --pass-only, --min-dp, or non-band --min-gq will return a clear profile error below.
        if !args.pass_only
            && args.min_dp.is_none()
            && let Some(gq) = active_min_gq.filter(|&g| matches!(g, 20 | 30))
        {
            apply_min_gq(&mut engine, Some(&gq.to_string()))?;
            false
        } else {
            wants_capsule_open
        }
    } else {
        // On capsule-backed stores, evaluate --min-gq / --min-dp / --pass-only uniformly across
        // BOTH variant records and reference blocks (consistent across 20 vs 21).
        wants_capsule_open
    };
    warn_about_basis(&engine, active_min_gq.is_some());
    meta.ensure_samples_loaded()?;

    let modality = args.modality.map(ModalitySlot::from);
    let all_live = engine.live_subjects(modality)?;
    let chosen = chosen_samples(&args.samples, &args.group, &engine, &mut meta)?;
    let (subjects, is_full_cohort) = match chosen {
        Some(mut list) => {
            list.retain(|s| all_live.binary_search(s).is_ok());
            let full = list.len() == all_live.len() && list == all_live;
            (list, full)
        }
        None => (all_live, true),
    };
    if subjects.is_empty() {
        return Err(CoreError::Codec(
            "no live samples match the requested filters".to_owned(),
        ));
    }

    // Resolve sample groups (`--group-by`) and `--private-to`.
    let groups = resolve_groups(args, &subjects, &engine, &mut meta)?;
    let private_group = resolve_private_group(args, &subjects, &groups, &engine, &mut meta)?;

    // Resolve region/BED, --exclude-bed, --where, --min-depth, set-list, gene, and consequence filters.
    let region_filter = RegionFilter::parse_with_exclude(
        &args.regions,
        args.bed.as_deref(),
        args.exclude_bed.as_deref(),
        &meta,
    )?;
    let depth = args
        .min_depth
        .map(|d| depth_filter(&meta, d, subjects.iter().copied()))
        .transpose()?;
    let selected = if args.expression.is_some() {
        let filter_args = FilterArgs {
            expression: args.expression.clone(),
            group: args.group.clone(),
            define: Vec::new(),
            definitions: Vec::new(),
        };
        let tested_ctx = args.min_depth.map(|d| Tested {
            everyone: subjects.clone(),
            by_status: None,
            min_depth: Some(d),
            technology: modality,
        });
        SelectedAlleles::find(
            &filter_args,
            args.annotation.as_deref(),
            warptile_analytics::GwasRegion::default(),
            tested_ctx.as_ref(),
            &engine,
            &mut meta,
        )?
    } else {
        None
    };
    let set_list_alleles: Option<BTreeSet<AlleleUid>> = match &args.set_list {
        Some(path) => Some(load_set_list_alleles(path, &args.genes, &mut meta)?),
        None => None,
    };
    let ann_dir = meta.annotations_dir();
    let mut ann_layer = match &args.annotation {
        Some(name) => Some(AnnotationLayer::require(&ann_dir, name)?),
        None => AnnotationLayer::open(&ann_dir, DEFAULT_ANNOTATION)?,
    };
    let wanted_genes: BTreeSet<String> = if args.set_list.is_some() {
        BTreeSet::new()
    } else {
        args.genes.iter().map(|g| g.to_ascii_uppercase()).collect()
    };
    if !wanted_genes.is_empty() && ann_layer.is_none() {
        return Err(CoreError::NotFound(
            "--genes requires an attached annotation layer (`warptile annotate`) or `--set-list`"
                .to_owned(),
        ));
    }
    let wanted_cons: BTreeSet<String> = args
        .consequence
        .iter()
        .map(|c| normalize_consequence_term(c))
        .collect();
    let wanted_classes: BTreeSet<VariantAlleleClass> =
        args.class.iter().copied().map(Into::into).collect();

    // Optional capsule pass ONLY when `--pass-only`, `--min-dp`, or `--min-gq > 0` requires it.
    let (rejected_calls, rejected_ref_intervals, rejected_sites) = if needs_capsules {
        let cryptor: Option<&dyn EnvelopeCryptor> =
            keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
        let rej = collect_capsule_call_rejections(
            &engine,
            cryptor,
            &subjects,
            modality,
            args.pass_only,
            args.min_dp,
            active_min_gq,
        )
        .await?;
        let ref_iv = (!rej.ref_intervals.is_empty()).then_some(rej.ref_intervals);
        (Some(rej.calls), ref_iv, Some(rej.sites))
    } else {
        (None, None, None)
    };

    let config = StatsCountConfig {
        subjects: subjects.clone(),
        is_full_cohort,
        modality,
        min_af: args.min_af,
        max_af: args.max_af,
        min_ac: args.min_ac,
        max_ac: args.max_ac,
        min_an: args.min_an,
        singleton: args.singleton,
        doubleton: args.doubleton,
        zygosity: args.zygosity.map(StatsZygosity::from),
        private_group,
        groups,
        by_sample: args.by_sample,
        by_contig: args.by_contig,
        by_consequence: args.by_consequence,
        rejected_calls,
        rejected_ref_intervals,
        rejected_sites,
        depth_filter: depth,
    };

    let need_consequence = args.by_consequence || !wanted_cons.is_empty();
    let need_wsum_alleles = config.is_full_cohort
        && config.modality.is_none()
        && !config.by_sample
        && config.groups.is_empty()
        && config.private_group.is_none()
        && config.zygosity.is_none()
        && config.rejected_calls.is_none()
        && config.rejected_ref_intervals.is_none()
        && config.depth_filter.is_none();

    // Stream window site metadata in bounded batches (`threads * 16`) so peak RAM stays O(batch).
    let report = {
        let contigs = meta.contigs.clone();
        let mut region_sites = meta.region_sites()?;
        let mut windows_vec = region_filter.admitted_windows(&mut region_sites, &contigs)?;
        if let Some(sel) = selected.as_ref().map(SelectedAlleles::by_window) {
            windows_vec.retain(|w| sel.contains_key(w));
        }
        let batch_windows = rayon::current_num_threads()
            .saturating_mul(STATS_WINDOWS_PER_THREAD)
            .max(1);
        let mut chunks = windows_vec.chunks(batch_windows);
        engine.stats_counts_stream(&config, &mut || {
            for chunk in chunks.by_ref() {
                let batch = build_window_chunk(
                    &engine,
                    &contigs,
                    &mut region_sites,
                    chunk,
                    &region_filter,
                    selected.as_ref().map(SelectedAlleles::by_window),
                    set_list_alleles.as_ref(),
                    &wanted_genes,
                    &wanted_cons,
                    &wanted_classes,
                    ann_layer.as_mut(),
                    need_consequence,
                    need_wsum_alleles,
                )?;
                if !batch.is_empty() {
                    return Ok(Some(batch));
                }
            }
            Ok(None)
        })?
    };

    match args.format {
        StatsFormatArg::Tsv => {
            let tsv = format_stats_tsv(&report, &meta);
            if let Some(path) = &args.out {
                write_file(path, &tsv)?;
                let mut status = json!({
                    "status": "ok",
                    "format": "tsv",
                    "out": path.display().to_string(),
                    "samples": report.n_samples,
                    "records": report.cohort.records,
                    "wsum_windows_used": report.wsum_windows_used,
                    "wtl_windows_scanned": report.wtl_windows_scanned,
                });
                state_basis(&engine, &mut status);
                Ok(finish(status, started, engine.range_fetch_stats()))
            } else {
                Ok(Value::String(tsv))
            }
        }
        StatsFormatArg::Json => {
            let mut payload = build_json_report(&report, &meta);
            set(&mut payload, "capsule_reads_used", json!(needs_capsules));
            state_basis(&engine, &mut payload);
            let payload = finish(payload, started, engine.range_fetch_stats());
            if let Some(path) = &args.out {
                let text = serde_json::to_string_pretty(&payload)
                    .map_err(|e| CoreError::Codec(format!("serialize stats JSON: {e}")))?;
                write_file(path, &format!("{text}\n"))?;
            }
            Ok(payload)
        }
    }
}

fn validate_stats_args(args: &StatsArgs) -> Result<(), CoreError> {
    if let Some(v) = args.min_af
        && !(0.0..=1.0).contains(&v)
    {
        return Err(CoreError::Codec(
            "--min-af must be within 0.0..=1.0".to_owned(),
        ));
    }
    if let Some(v) = args.max_af
        && !(0.0..=1.0).contains(&v)
    {
        return Err(CoreError::Codec(
            "--max-af must be within 0.0..=1.0".to_owned(),
        ));
    }
    if let (Some(lo), Some(hi)) = (args.min_af, args.max_af)
        && lo > hi
    {
        return Err(CoreError::Codec(
            "--min-af cannot exceed --max-af".to_owned(),
        ));
    }
    if let (Some(lo), Some(hi)) = (args.min_ac, args.max_ac)
        && lo > hi
    {
        return Err(CoreError::Codec(
            "--min-ac cannot exceed --max-ac".to_owned(),
        ));
    }
    Ok(())
}

fn resolve_groups(
    args: &StatsArgs,
    subjects: &[GlobalSubjectId],
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<Vec<(String, Vec<usize>)>, CoreError> {
    let Some(col) = args.group_by.as_deref() else {
        return Ok(Vec::new());
    };
    if col.eq_ignore_ascii_case("groups") && !args.group.is_empty() {
        let mut out = Vec::new();
        with_groups(&args.group, engine, meta, |groups| {
            for def in &args.group {
                if let Some((name, _)) = def.split_once('=') {
                    let name = name.trim();
                    let members = groups.chosen(&[name.to_owned()])?;
                    let indices: Vec<usize> = subjects
                        .iter()
                        .enumerate()
                        .filter_map(|(i, s)| (members.binary_search(s).is_ok()).then_some(i))
                        .collect();
                    out.push((name.to_owned(), indices));
                }
            }
            Ok(())
        })?;
        return Ok(out);
    }
    let mut map: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (idx, &subject) in subjects.iter().enumerate() {
        let label = if col.eq_ignore_ascii_case(SEX) || col.eq_ignore_ascii_case("karyotype") {
            let k = meta.samples.get(subject.0).map_or_else(
                || engine.subject_karyotype(subject).ok(),
                |s| Some(s.karyotype()),
            );
            k.map_or_else(|| "unknown".to_owned(), |v| format!("{v:?}"))
        } else {
            meta.samples
                .get(subject.0)
                .and_then(|s| s.attribute(col).map(str::to_owned))
                .unwrap_or_else(|| "NA".to_owned())
        };
        map.entry(label).or_default().push(idx);
    }
    Ok(map.into_iter().collect())
}

fn resolve_private_group(
    args: &StatsArgs,
    subjects: &[GlobalSubjectId],
    groups: &[(String, Vec<usize>)],
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<Option<Vec<usize>>, CoreError> {
    let Some(target) = args.private_to.as_deref() else {
        return Ok(None);
    };
    if let Some((_, members)) = groups.iter().find(|(name, _)| name == target) {
        return Ok(Some(members.clone()));
    }
    // Try resolving via `--group` / sample-table expression / sample name.
    let resolved = with_groups(&args.group, engine, meta, |g| {
        g.chosen(&[target.to_owned()])
    });
    if let Ok(members) = resolved {
        let indices: Vec<usize> = subjects
            .iter()
            .enumerate()
            .filter_map(|(i, s)| (members.binary_search(s).is_ok()).then_some(i))
            .collect();
        return Ok(Some(indices));
    }
    Err(CoreError::NotFound(format!(
        "--private-to group {target:?} not found in --group-by values or --group definitions"
    )))
}

#[expect(
    clippy::too_many_arguments,
    clippy::too_many_lines,
    reason = "pre-filters one bounded batch of window sites from store index and optional annotation layer"
)]
fn build_window_chunk(
    engine: &WarptileEngine,
    contigs: &ContigRegistry,
    region_sites: &mut RegionSites<'_>,
    chunk: &[WindowId],
    region_filter: &RegionFilter,
    where_alleles: Option<&warptile_analytics::AllelesByWindow>,
    set_list_alleles: Option<&BTreeSet<AlleleUid>>,
    wanted_genes: &BTreeSet<String>,
    wanted_cons: &BTreeSet<String>,
    wanted_classes: &BTreeSet<VariantAlleleClass>,
    mut ann_layer: Option<&mut AnnotationLayer>,
    need_consequence: bool,
    need_wsum_alleles: bool,
) -> Result<Vec<StatsWindowInput>, CoreError> {
    if chunk.is_empty() {
        return Ok(Vec::new());
    }
    let window_set: HashSet<WindowId> = chunk.iter().copied().collect();
    let site_blocks = region_sites.read_where(|w| window_set.contains(&w))?;
    let ann_windows = match ann_layer.as_deref_mut() {
        Some(layer) if !wanted_genes.is_empty() || need_consequence => {
            layer.load_where(|w| window_set.contains(&w))?
        }
        _ => Vec::new(),
    };
    let ann_header = ann_layer.as_deref().map(|l| &l.header);
    let ann_by_win: BTreeMap<WindowId, _> = ann_windows.into_iter().collect();

    let mut out = Vec::with_capacity(chunk.len());
    for &window in chunk {
        let block = site_blocks.window(window)?;
        let decoded_sites = block.sites()?;
        let (wsum_digest, wsum_alleles) = if need_wsum_alleles {
            (
                Some(*block.digest()),
                decoded_sites.iter().map(|s| s.allele_uid).collect(),
            )
        } else {
            (None, Vec::new())
        };
        let contig_name = contigs.name_or_fallback(window.contig);

        let ann_win = ann_by_win.get(&window);
        let ann_locs = match ann_win {
            Some(aw) => aw.locate(&block)?,
            None => Vec::new(),
        };
        let ann_table = if need_consequence {
            engine.load_window_annotation_table(window)?
        } else {
            None
        };

        let where_win = where_alleles.and_then(|m| m.get(&window));
        let mut sites = Vec::new();
        for (idx, site) in decoded_sites.iter().enumerate() {
            if let Some(allowed) = where_win
                && !allowed.contains(&site.allele_uid)
            {
                continue;
            }
            if !region_filter.matches(window.contig, site.pos_0based, site_span(site)) {
                continue;
            }
            if let Some(allowed) = set_list_alleles
                && !allowed.contains(&site.allele_uid)
            {
                continue;
            }
            let site_class = warptile_analytics::classify_allele(&site.ref_bases, &site.alt_bases);
            if !wanted_classes.is_empty() && !wanted_classes.contains(&site_class) {
                continue;
            }
            // Resolve genes and consequence on the SAME annotation entry (H7), selecting the most
            // severe matching SO term for `--by-consequence` (H7 + M8).
            let mut matched_entry = wanted_genes.is_empty() && wanted_cons.is_empty();
            let mut best_term: Option<(u8, String)> = None;
            let mut had_ann_entries = false;
            if let (Some(header), Some(aw), Some(Some(ann_idx))) =
                (ann_header, ann_win, ann_locs.get(idx).copied())
                && let Some(Some(entries)) = aw.rows.get(ann_idx)
            {
                for &entry in entries {
                    had_ann_entries = true;
                    let (gene_opt, eff_opt) = header.resolve(entry);
                    let entry_gene_ok = wanted_genes.is_empty()
                        || gene_opt.is_some_and(|g| {
                            wanted_genes.contains(&g.symbol.to_ascii_uppercase())
                                || wanted_genes.contains(&g.id.to_ascii_uppercase())
                        });
                    if !entry_gene_ok {
                        continue;
                    }
                    let terms: Vec<String> = eff_opt
                        .map(|eff| {
                            eff.terms
                                .split('&')
                                .filter(|t| !t.is_empty())
                                .map(normalize_consequence_term)
                                .collect()
                        })
                        .unwrap_or_default();
                    let matching_terms: Vec<String> = if wanted_cons.is_empty() {
                        terms
                    } else {
                        terms
                            .into_iter()
                            .filter(|t| {
                                wanted_cons.iter().any(|f| consequence_matches_filter(t, f))
                            })
                            .collect()
                    };
                    if !wanted_cons.is_empty() && matching_terms.is_empty() {
                        continue;
                    }
                    matched_entry = true;
                    for term in matching_terms {
                        let sev = consequence_severity(&term);
                        if best_term.as_ref().is_none_or(|(b, _)| sev < *b) {
                            best_term = Some((sev, term));
                        }
                    }
                }
            }
            // Fallback to store-level `AlleleAnnotationTable` when no annotation-layer entry matched
            // and `--genes` is not restricting entries.
            let cons = if let Some((_, lbl)) = best_term {
                lbl
            } else if !had_ann_entries
                && wanted_genes.is_empty()
                && let Some(table) = ann_table.as_deref()
            {
                let table_lbl = table
                    .row_id(&site.allele_uid)
                    .and_then(|row| table.consequences(row))
                    .and_then(primary_consequence)
                    .map_or_else(
                        || "unannotated".to_owned(),
                        |cc| consequence_label(cc).to_owned(),
                    );
                if wanted_cons.is_empty()
                    || wanted_cons
                        .iter()
                        .any(|f| consequence_matches_filter(&table_lbl, f))
                {
                    matched_entry = true;
                }
                table_lbl
            } else {
                "unannotated".to_owned()
            };
            if !matched_entry {
                continue;
            }
            sites.push(make_stats_site(
                site.pos_0based,
                site.allele_uid,
                &site.ref_bases,
                &site.alt_bases,
                cons,
                Some(idx),
            ));
        }
        if !sites.is_empty() {
            out.push(StatsWindowInput {
                window,
                contig_name,
                wsum_digest,
                wsum_alleles,
                sites,
            });
        }
    }
    Ok(out)
}

fn primary_consequence(
    set: warptile_core::ConsequenceSet,
) -> Option<warptile_core::ConsequenceClass> {
    use warptile_core::ConsequenceClass;
    [
        ConsequenceClass::LossOfFunction,
        ConsequenceClass::Splice,
        ConsequenceClass::Missense,
        ConsequenceClass::Structural,
        ConsequenceClass::RepeatExpansion,
        ConsequenceClass::Synonymous,
        ConsequenceClass::Regulatory,
        ConsequenceClass::Intronic,
        ConsequenceClass::Intergenic,
    ]
    .into_iter()
    .find(|&class| set.contains(class))
}

fn build_json_report(report: &warptile_analytics::StatsCountReport, meta: &StoreMeta) -> Value {
    let by_sample: Vec<Value> = report
        .by_sample
        .iter()
        .map(|s| {
            json!({
                "sample": name_of(meta, s.subject),
                "subject_id": s.subject.0,
                "n_sites": s.n_sites,
                "n_called": s.n_called,
                "n_missing": s.n_missing,
                "call_rate": s.call_rate,
                "n_hom_ref": s.n_hom_ref,
                "n_het": s.n_het,
                "n_hom_alt": s.n_hom_alt,
                "n_ts": s.n_ts,
                "n_tv": s.n_tv,
                "ts_tv": s.ts_tv,
                "het_hom_ratio": s.het_hom_ratio,
                "n_snv": s.n_snv,
                "n_indel": s.n_indel,
                "n_mnv": s.n_mnv,
                "n_sv": s.n_sv,
                "n_singletons": s.n_singletons,
                "n_doubletons": s.n_doubletons,
            })
        })
        .collect();
    json!({
        "n_samples": report.n_samples,
        "wsum_windows_used": report.wsum_windows_used,
        "wtl_windows_scanned": report.wtl_windows_scanned,
        "cohort": report.cohort,
        "by_contig": report.by_contig,
        "by_group": report.by_group,
        "by_consequence": report.by_consequence,
        "by_sample": by_sample,
    })
}
