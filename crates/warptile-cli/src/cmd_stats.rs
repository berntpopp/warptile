//! CLI handler for `warptile stats`: ultra-fast filtered Axis-2/Axis-3 & `.wsum` variant
//! counting and summaries per cohort, contig, group, consequence, and sample.

use std::collections::{BTreeMap, BTreeSet};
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

use crate::annotation_layer::AnnotationLayer;
use crate::args_stats::{StatsArgs, StatsFormatArg};
use crate::cmd_analytics::{finish, set};
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, write_file};
use crate::cmd_stats_io::{
    RegionFilter, collect_capsule_call_rejections, consequence_label, format_stats_tsv,
    load_set_list_alleles, normalize_consequence_term,
};
use crate::cmd_write::{open_store_for_query, open_store_for_read};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::selection::{DEFAULT_ANNOTATION, chosen_samples, with_groups};
use crate::store_meta::StoreMeta;
use crate::subject_table::SEX;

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

    let band_gq = args.min_gq.filter(|&g| matches!(g, 0 | 20 | 30));
    let exact_gq = args.min_gq.filter(|&g| !matches!(g, 0 | 20 | 30));
    let needs_capsules = args.pass_only || args.min_dp.is_some() || exact_gq.is_some();

    let (mut engine, mut meta, keyring) = if needs_capsules {
        open_store_for_read(&args.access).await?
    } else {
        open_store_for_query(&args.access).await?
    };
    if let Some(gq) = band_gq {
        apply_min_gq(&mut engine, Some(&gq.to_string()))?;
        warn_about_basis(&engine, true);
    }
    meta.ensure_samples_loaded()?;

    let modality = args.modality.map(ModalitySlot::from);
    let all_live = engine.live_subjects(modality)?;
    let chosen = chosen_samples(&args.samples, &args.group, &engine, &mut meta)?;
    let (subjects, is_full_cohort) = match chosen {
        Some(list) => {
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

    // Resolve region/BED, set-list, gene, and consequence filters.
    let region_filter = RegionFilter::parse(&args.regions, args.bed.as_deref(), &meta)?;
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

    // Pre-build per-window site metadata (zero capsule reads!).
    let windows = build_window_inputs(
        &engine,
        &mut meta,
        &region_filter,
        set_list_alleles.as_ref(),
        &wanted_genes,
        &wanted_cons,
        &wanted_classes,
        ann_layer.as_mut(),
        args.by_consequence || !wanted_cons.is_empty(),
    )?;

    // Optional capsule pass ONLY when `--pass-only`, `--min-dp`, or non-band `--min-gq` is set.
    let (rejected_calls, rejected_sites) = if needs_capsules {
        let cryptor: Option<&dyn EnvelopeCryptor> =
            keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
        let (rc, rs) = collect_capsule_call_rejections(
            &engine,
            cryptor,
            &subjects,
            modality,
            args.pass_only,
            args.min_dp,
            exact_gq,
        )
        .await?;
        (Some(rc), Some(rs))
    } else {
        (None, None)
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
        rejected_sites,
    };

    let report = engine.stats_counts(&config, &windows)?;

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
    reason = "pre-filters window sites from store index and optional annotation layer"
)]
fn build_window_inputs(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    region_filter: &RegionFilter,
    set_list_alleles: Option<&BTreeSet<AlleleUid>>,
    wanted_genes: &BTreeSet<String>,
    wanted_cons: &BTreeSet<String>,
    wanted_classes: &BTreeSet<VariantAlleleClass>,
    mut ann_layer: Option<&mut AnnotationLayer>,
    need_consequence: bool,
) -> Result<Vec<StatsWindowInput>, CoreError> {
    let contigs = meta.contigs.clone();
    let mut region_sites = meta.region_sites()?;
    let mut all_windows: BTreeSet<WindowId> = BTreeSet::new();
    for (contig, _) in contigs.iter() {
        if !region_filter.admits_contig(contig) {
            continue;
        }
        all_windows.extend(region_sites.windows(contig, &(0..u32::MAX)));
    }
    let windows_vec: Vec<WindowId> = all_windows.into_iter().collect();
    if windows_vec.is_empty() {
        return Ok(Vec::new());
    }
    let window_set: std::collections::HashSet<WindowId> = windows_vec.iter().copied().collect();
    let site_blocks = region_sites.read_where(|w| window_set.contains(&w))?;
    let ann_windows = match ann_layer.as_deref_mut() {
        Some(layer) if !wanted_genes.is_empty() || need_consequence => {
            layer.load_where(|w| window_set.contains(&w))?
        }
        _ => Vec::new(),
    };
    let ann_header = ann_layer.as_deref().map(|l| &l.header);
    let ann_by_win: BTreeMap<WindowId, _> = ann_windows.into_iter().collect();

    // Load store-level AlleleAnnotationTable consequences for windows when needed.
    let mut out = Vec::with_capacity(windows_vec.len());
    for window in windows_vec {
        let block = site_blocks.window(window)?;
        let decoded_sites = block.sites()?;
        let digest = *block.digest();
        let wsum_alleles: Vec<AlleleUid> = decoded_sites.iter().map(|s| s.allele_uid).collect();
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

        let mut sites = Vec::new();
        for (idx, site) in decoded_sites.iter().enumerate() {
            let ref_len = u32::try_from(site.ref_bases.len()).unwrap_or(1);
            if !region_filter.matches(window.contig, site.pos_0based, ref_len) {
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
            // Resolve genes and consequence from annotation layer and/or AlleleAnnotationTable.
            let mut gene_match = wanted_genes.is_empty();
            let mut cons_label: Option<String> = None;
            if let (Some(header), Some(aw), Some(Some(ann_idx))) =
                (ann_header, ann_win, ann_locs.get(idx).copied())
                && let Some(Some(entries)) = aw.rows.get(ann_idx)
            {
                for &entry in entries {
                    let (gene_opt, eff_opt) = header.resolve(entry);
                    if !gene_match
                        && let Some(g) = gene_opt
                        && (wanted_genes.contains(&g.symbol.to_ascii_uppercase())
                            || wanted_genes.contains(&g.id.to_ascii_uppercase()))
                    {
                        gene_match = true;
                    }
                    if cons_label.is_none()
                        && let Some(eff) = eff_opt
                        && let Some(first_term) = eff.terms.split('&').find(|t| !t.is_empty())
                    {
                        cons_label = Some(normalize_consequence_term(first_term));
                    }
                }
            }
            if !gene_match {
                continue;
            }
            let cons = if let Some(lbl) = cons_label {
                lbl
            } else if let Some(table) = ann_table.as_deref() {
                table
                    .row_id(&site.allele_uid)
                    .and_then(|row| table.consequences(row))
                    .and_then(primary_consequence)
                    .map_or_else(
                        || "unannotated".to_owned(),
                        |cc| consequence_label(cc).to_owned(),
                    )
            } else {
                "unannotated".to_owned()
            };
            if !wanted_cons.is_empty() && !wanted_cons.contains(&cons) {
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
                wsum_digest: Some(digest),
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
