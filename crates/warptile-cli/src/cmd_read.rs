//! Read-path and utility CLI command handlers: `query`, `an`, `inspect`, `bench`.

use std::ops::Range;
use std::time::Instant;

use serde_json::json;
use warptile_capsule::GRAPH_CONTIG;
use warptile_catalog::{LocusQuery, LocusQueryResult, QueryPolicy, WarptileEngine};
use warptile_core::{
    AlleleUid, ConsequenceClass, ContigId, CoreError, GlobalSubjectId, ModalitySlot, STRIPE_WIDTH,
    VariantClass, WindowId,
};
use warptile_io::{ContigRegistry, decode_uid_hex, encode_uid_hex};
use warptile_stripe::StripeCascadeBenchUnit;

use crate::annotation_layer::{AnnotationLayer, layer_names};
use crate::annotation_source::{added_since, refresh_command};
use crate::annotation_text::TextField;
use crate::args::{AnArgs, BenchArgs, InspectArgs, QueryArgs, QueryModeArg};
use crate::bed_qc::apply_qc_overrides;
use crate::carriers_json;
use crate::cmd_write::{open_store_for_query, open_store_for_read};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::coverage_layer::Coverage;
use crate::selection::{ChosenCounts, Selection, Tested, chosen_samples};
use crate::store_meta::StoreMeta;
use crate::store_open::{apply_assume_hom_ref, open_store_for_region};
use crate::summary_tsv::{SummaryRegion, summarize_regions};

/// The mode of a query, after a check that its options belong to it.
pub fn query_mode(args: &QueryArgs) -> Result<QueryModeArg, CoreError> {
    let has_filter = args.filter.expression.is_some();
    let mode = args.mode.unwrap_or(if has_filter {
        QueryModeArg::Summary
    } else {
        QueryModeArg::Carriers
    });
    for (option, given) in [
        ("--annotation", args.annotation.is_some()),
        ("--where", has_filter),
    ] {
        if given && mode != QueryModeArg::Summary {
            return Err(CoreError::Codec(format!("{option} needs --mode summary")));
        }
    }
    if !args.samples.is_empty() && mode == QueryModeArg::Consequence {
        return Err(CoreError::Codec(
            "--samples has no meaning in --mode consequence, which lists alleles without looking at \
             samples"
                .to_owned(),
        ));
    }
    Ok(mode)
}

/// The range with `pos` alone.
const fn at(pos: u32) -> Range<u32> {
    pos..pos.saturating_add(1)
}

/// The alleles of `query --mode carriers`.
fn alleles_at(
    args: &QueryArgs,
    contig: ContigId,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<Vec<AlleleUid>, CoreError> {
    if let Some(hex) = &args.allele {
        Ok(vec![decode_uid_hex(hex)?])
    } else {
        let direct = engine.alleles_at_pos(contig, args.pos)?;
        if direct.is_empty() {
            let sites = meta.region_sites()?.at(contig, args.pos)?;
            Ok(sites.iter().map(|s| s.allele_uid).collect())
        } else {
            Ok(direct)
        }
    }
}

/// Executes `warptile query` (`carriers`, `witnesses`, `consequence`, or `summary`).
///
/// # Errors
/// Returns [`CoreError::NotFound`] or [`CoreError::Codec`] on missing contigs or invalid arguments.
pub async fn run_query(args: &QueryArgs) -> Result<serde_json::Value, CoreError> {
    let mode = query_mode(args)?;
    let wanted = args.contig.as_deref();
    let everywhere = mode == QueryModeArg::Summary && args.start == 0 && args.end == u32::MAX;
    if wanted.is_none() && !everywhere {
        return Err(CoreError::Codec("--contig is missing".to_owned()));
    }
    let name = wanted.unwrap_or_default();
    let (mut engine, mut meta, _keyring) = match mode {
        QueryModeArg::Carriers | QueryModeArg::Witnesses => {
            open_store_for_region(&args.access, name, &at(args.pos)).await?
        }
        QueryModeArg::Consequence | QueryModeArg::Summary => {
            let range = args.start..args.end;
            match wanted {
                Some(name) => open_store_for_region(&args.access, name, &range).await?,
                None => open_store_for_query(&args.access).await?,
            }
        }
    };
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    apply_assume_hom_ref(
        &mut engine,
        &meta,
        args.hom_ref.assume_hom_ref,
        args.hom_ref.assume_hom_ref_bed.as_deref(),
    )?;
    let summary = mode == QueryModeArg::Summary;
    if summary {
        warn_about_basis(&engine, args.min_gq.is_some());
    }
    let class = VariantClass::from(args.class);
    if summary {
        let contigs = match wanted {
            Some(name) => vec![resolve_query_contig(name, &meta.contigs)?],
            None => meta.contigs.iter().map(|(contig, _)| contig).collect(),
        };
        let mut out = run_region_summary(&engine, &mut meta, &contigs, class, args)?;
        state_basis(&engine, &mut out);
        attach_range_fetch_stats(&mut out, &engine);
        return Ok(out);
    }
    let contig = resolve_query_contig(name, &meta.contigs)?;
    let chosen = chosen_samples(&args.samples, &args.filter.group, &engine, &mut meta)?;
    let is_chosen = |subject: &GlobalSubjectId| {
        let chosen = chosen.as_ref();
        chosen.is_none_or(|chosen| chosen.binary_search(subject).is_ok())
    };

    let mut out = match mode {
        QueryModeArg::Carriers => {
            let alleles = alleles_at(args, contig, &engine, &mut meta)?;
            let mut found = Vec::new();
            for uid in alleles {
                let q = LocusQuery::at(contig, args.pos, class).with_allele(uid);
                let mut carriers = engine.query_carriers(&q)?;
                carriers.retain(|carrier| is_chosen(&carrier.subject));
                found.push((uid, carriers));
            }
            let (place, stats) = ((name, args.pos), engine.range_fetch_stats());
            return carriers_json::write(std::io::stdout().lock(), place, &found, stats);
        }
        QueryModeArg::Witnesses => {
            let allele = args.allele.as_deref().map(decode_uid_hex).transpose()?;
            let mut hits = engine.query_subthreshold_witnesses(contig, args.pos, allele)?;
            hits.retain(|hit| is_chosen(&hit.subject));
            json!({
                "mode": "witnesses",
                "contig": name,
                "pos_0based": args.pos,
                "witness_count": hits.len(),
                "witnesses": hits,
            })
        }
        QueryModeArg::Consequence => {
            let cons = args.consequence.ok_or_else(|| {
                CoreError::Codec("--mode consequence requires --consequence".to_owned())
            })?;
            let alleles = engine.query_alleles_by_consequence(
                contig,
                args.start,
                args.end,
                ConsequenceClass::from(cons),
            )?;
            let hexes: Vec<String> = alleles.iter().map(encode_uid_hex).collect();
            json!({
                "mode": "consequence",
                "contig": name,
                "start_0based": args.start,
                "end_0based_excl": args.end,
                "count": hexes.len(),
                "alleles": hexes,
            })
        }
        QueryModeArg::Summary => serde_json::Value::Null,
    };
    attach_range_fetch_stats(&mut out, &engine);
    Ok(out)
}

/// Executes `warptile an` computing Three-Factor `AN`/`AC`/`*` + cross-technology concordance.
///
/// Uses V9 `WMDR` region-scoped lazy shard hydration + `WALP` allele lookup on V9 stores (`#29`)
/// so 1M+ sample stores open in `< 10 ms` without loading full flat partitions.
///
/// # Errors
/// Returns [`CoreError::NotFound`] or propagates [`WarptileEngine::query_locus_an`] errors.
pub async fn run_an(args: &AnArgs) -> Result<serde_json::Value, CoreError> {
    let (mut engine, mut meta, _keyring, used_v9_lazy) =
        open_an_region_lazy(&args.access, &args.contig, args.pos).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    apply_assume_hom_ref(
        &mut engine,
        &meta,
        args.hom_ref.assume_hom_ref,
        args.hom_ref.assume_hom_ref_bed.as_deref(),
    )?;
    warn_about_basis(&engine, args.min_gq.is_some());
    apply_ad_hoc_an_qc(&mut engine, &mut meta.contigs, args)?;
    let contig = resolve_an_contig(&engine, &meta, &args.contig).await?;
    let class = VariantClass::from(args.class);
    let alleles: Vec<Option<AlleleUid>> = if let Some(hex) = &args.allele {
        vec![Some(decode_uid_hex(hex)?)]
    } else {
        let mut found = engine.alleles_at_pos(contig, args.pos)?;
        // Prefer V9 sharded WALP lookup (1 page) over flat alleles.wmeta when available (#29).
        if engine.has_catalog_metadata() {
            let walp = engine
                .query_catalog_alleles_in_region(contig, args.pos, args.pos.saturating_add(1))
                .await?;
            for rec in walp {
                if !found.contains(&rec.allele_uid) {
                    found.push(rec.allele_uid);
                }
            }
        } else {
            for site in meta.region_sites()?.at(contig, args.pos)? {
                if !found.contains(&site.allele_uid) {
                    found.push(site.allele_uid);
                }
            }
        }
        if found.is_empty() {
            vec![None]
        } else {
            found.into_iter().map(Some).collect()
        }
    };
    let mut rows = Vec::with_capacity(alleles.len());
    for allele in alleles {
        let mut query = LocusQuery::at(contig, args.pos, class);
        if let Some(uid) = allele {
            query = query.with_allele(uid);
        }
        rows.push(an_row(allele.as_ref(), &engine.query_locus_an(&query)?));
    }
    // With one allele its counts also appear at the top level. With several there is no single
    // answer, so only the per-allele rows are given.
    let mut out = match rows.as_slice() {
        [only] => only.clone(),
        _ => json!({}),
    };
    if let Some(map) = out.as_object_mut() {
        map.insert("contig".to_owned(), json!(args.contig));
        map.insert("pos_0based".to_owned(), json!(args.pos));
        map.insert("allele_count".to_owned(), json!(rows.len()));
        map.insert("alleles".to_owned(), json!(rows));
        if used_v9_lazy {
            map.insert("v9_lazy_directory".to_owned(), json!(true));
        }
    }
    state_basis(&engine, &mut out);
    attach_range_fetch_stats(&mut out, &engine);
    Ok(out)
}

async fn resolve_an_contig(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    name: &str,
) -> Result<ContigId, CoreError> {
    if let Some(id) = meta.contigs.id_of(name) {
        return Ok(id);
    }
    if let Some(reg) = engine.catalog_contigs_opt().await?
        && let Some(entry) = reg.entries.values().find(|e| e.name == name)
    {
        return Ok(entry.id);
    }
    Err(CoreError::NotFound(format!("contig {name}")))
}

async fn open_an_region_lazy(
    access: &crate::args::StoreAccessArgs,
    contig_name: &str,
    pos: u32,
) -> Result<
    (
        WarptileEngine,
        StoreMeta,
        Option<std::sync::Arc<warptile_capsule::FileEnvelopeKeyring>>,
        bool,
    ),
    CoreError,
> {
    // B2: Open V9 lazy windows through full reader guard, shared-file sync, and erasure checks.
    if let Some((eng, meta, keyring, _stats)) =
        crate::cmd_migrate_export::open_v9_lazy_windows_guarded(access, |meta| {
            if let Some(cid) = meta.contigs.id_of(contig_name) {
                let win = WindowId::from_linear_pos(cid, pos).0;
                Ok(vec![win..=win])
            } else {
                Ok(Vec::new())
            }
        })
        .await?
        && meta.contigs.id_of(contig_name).is_some()
    {
        return Ok((eng, meta, keyring, true));
    }
    let (e, m, k) = open_store_for_region(access, contig_name, &at(pos)).await?;
    Ok((e, m, k, false))
}

fn an_row(allele: Option<&AlleleUid>, result: &LocusQueryResult) -> serde_json::Value {
    json!({
        "allele_uid": allele.map(encode_uid_hex),
        "ac": result.ac,
        "ac_pass": result.ac_pass,
        "an_non_star": result.an.an_non_star,
        "star_ac": result.an.star_ac,
        "an_total_with_star": result.an.an_total_with_star,
        "callable_subjects": result.an.callable_subjects,
        "hom_alt_subjects": result.hom_alt_subjects,
        "carrier_subjects": result.carrier_subjects,
        "zero_ploidy_subjects": result.zero_ploidy_subjects,
        "resolved_by_modality": result.resolved_by_modality,
        "somatic_hits": result.somatic,
        "concordance": result.concordance,
    })
}

/// Applies `--min-gq` to this query only; the policy stored in the catalog is untouched.
///
/// # Errors
/// Returns [`CoreError::Codec`] on a threshold that is no band edge, and if the store does not keep
/// the qualities that a threshold above 0 needs.
pub(crate) fn apply_min_gq(
    engine: &mut WarptileEngine,
    min_gq: Option<&str>,
) -> Result<(), CoreError> {
    if let Some(text) = min_gq {
        let value = text
            .parse()
            .map_err(|_| CoreError::Codec(format!("invalid --min-gq {text:?}")))?;
        if value > 0 && engine.storage_profile().is_gt_only() {
            return Err(CoreError::Codec(format!(
                "--min-gq {value} is not possible: a store with the locus-gt profile keeps no \
                 genotype qualities"
            )));
        }
        engine.set_query_override(Some(QueryPolicy::from_min_gq(value)?));
    }
    Ok(())
}

/// Executes `warptile inspect` summarizing manifest sequence, stripes, capsules, and packs.
///
/// # Errors
/// Propagates store open/recovery errors.
pub async fn run_inspect(args: &InspectArgs) -> Result<serde_json::Value, CoreError> {
    let (engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_headers_loaded()?;
    let known_alleles = meta.region_sites()?.count();
    let summary = engine.inspect_summary();
    let snap = engine.staged_snapshot();
    let mut stripe_details = Vec::new();
    for stripe in engine.known_stripes() {
        if let Some(vec) = engine.stripe_vector(stripe) {
            stripe_details.push(json!({
                "stripe_id": stripe.0,
                "generation": engine.stripe_generation(stripe),
                "registered": vec.total_registered_slots,
                "tombstoned": vec.tombstone_count(),
                "tombstone_ratio": vec.tombstone_ratio(),
                "needs_compaction": vec.needs_compaction(),
            }));
        }
    }
    let dir = meta.annotations_dir();
    let alleles_in_store = u64::try_from(meta.region_sites()?.count()).unwrap_or(u64::MAX);
    let mut annotations = Vec::new();
    for name in layer_names(&dir)? {
        let layer = AnnotationLayer::require(&dir, &name)?;
        annotations.push(json!({
            "name": name,
            "origin": layer.header.origin,
            "genes": layer.header.genes.len(),
            "fields": layer.header.fields,
            "numbers_per_gene": !layer.header.has_united_numbers,
            "alleles_added_since": added_since(&layer.header, alleles_in_store),
            "refresh_with": refresh_command(&dir, &name, &layer.header),
            "text_fields": layer.header.text_fields.iter().map(describe_text).collect::<Vec<_>>(),
            "alleles": layer.windows().map(|(_, sites)| sites).sum::<usize>(),
        }));
    }
    let stored_seqcol =
        crate::cmd_ingest::load_stored_seqcol(&args.access.local_state_root()?)?.map(|s| s.level1);
    let seqcol = match stored_seqcol {
        Some(s) => Some(s),
        None => engine
            .catalog_contigs_opt()
            .await?
            .and_then(|reg| reg.seqcol),
    };
    Ok(json!({
        "committed_seq": summary.committed_seq.map(|s| s.0),
        "epoch": snap.epoch.0,
        "storage_profile": engine.storage_profile().as_str(),
        "encrypted": keyring.is_some(),
        "active_callsets": summary.active_callsets,
        "total_callsets": summary.total_callsets,
        "kept_callsets": summary.set_aside_callsets,
        "sealed_packs": summary.sealed_packs,
        "open_pack_capsules": summary.open_pack_capsules,
        "wal_entries": summary.wal_entries,
        "wal_segments": summary.wal_segments,
        "stripes": summary.stripes,
        "super_tiles": summary.super_tiles,
        "tombstoned_subjects": summary.tombstoned_subjects,
        "shredded_subjects": summary.shredded_subjects,
        "header_templates": meta.headers.len(),
        "known_alleles": known_alleles,
        "contigs": meta.contigs.len(),
        "seqcol": seqcol,
        "annotations": annotations,
        "coverage": crate::cmd_coverage::describe(&Coverage::open(&meta.coverage_dir())?),
        "dosages": crate::dosage_import::describe(&engine, &meta)?,
        "stripe_stats": stripe_details,
    }))
}

/// Executes `warptile bench`: a cascade-kernel micro-benchmark that repeats one synthetic
/// in-memory stripe ([`StripeCascadeBenchUnit`]) across all `rayon` worker threads by default (or single-threaded with `--single-thread`), or a
/// Tier D object-store `GetRange` latency benchmark when `--store` is provided.
///
/// # Errors
/// Propagates cascade or object-store benchmark errors.
pub async fn run_bench(args: &BenchArgs) -> Result<serde_json::Value, CoreError> {
    if let Some(store_uri) = &args.store {
        return crate::cmd_bench::run_object_store_bench(store_uri, args.gcs_iterations).await;
    }
    let unit = StripeCascadeBenchUnit::synthetic(args.seed, args.modalities, args.carrier_permille);
    let started = Instant::now();
    let totals = if args.single_thread {
        unit.run_cohort_counts(args.stripes)?
    } else {
        unit.run_cohort_counts_parallel(args.stripes)?
    };
    let elapsed = started.elapsed();
    let subject_slots = u64::from(args.stripes).saturating_mul(u64::from(STRIPE_WIDTH));
    let elapsed_secs = elapsed.as_secs_f64();
    let elapsed_ms = elapsed_secs * 1_000.0;
    let gelem_per_sec = compute_gelem_per_sec(subject_slots, elapsed_secs);
    let execution_mode = if args.single_thread {
        "single_thread"
    } else {
        "rayon_parallel"
    };
    Ok(json!({
        "benchmark": "cascade_kernel_micro",
        "description": "repeats one synthetic in-memory stripe; not a query over a real cohort",
        "execution_mode": execution_mode,
        "distinct_stripes": 1,
        "stripe_evaluations": totals.stripe_evaluations,
        "subject_slots_processed": subject_slots,
        "modalities": args.modalities.clamp(1, 8),
        "carrier_permille": args.carrier_permille,
        "elapsed_ms": elapsed_ms,
        "gelem_per_sec": gelem_per_sec,
        "ac": totals.ac.0,
        "an_non_star": totals.an_non_star.0,
        "callable_subjects": totals.callable_subjects.0,
    }))
}

fn u64_to_f64_exact(value: u64) -> f64 {
    let hi = u32::try_from(value >> 32).unwrap_or(0);
    let lo = u32::try_from(value & u64::from(u32::MAX)).unwrap_or(0);
    f64::from(hi) * 4_294_967_296.0 + f64::from(lo)
}

fn compute_gelem_per_sec(subjects_evaluated: u64, elapsed_secs: f64) -> f64 {
    if elapsed_secs > 0.0 {
        u64_to_f64_exact(subjects_evaluated) / (elapsed_secs * 1_000_000_000.0)
    } else {
        0.0
    }
}

fn run_region_summary(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    contigs: &[ContigId],
    class: VariantClass,
    args: &QueryArgs,
) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let regions = contigs.iter().map(|&contig| SummaryRegion {
        contig,
        range: args.start..args.end,
        class,
    });
    let regions: Vec<SummaryRegion> = regions.collect();
    let name = args.annotation.as_deref();
    let chosen = chosen_samples(&args.samples, &args.filter.group, engine, meta)?;
    let tested_ctx = match args.min_depth {
        Some(d) => {
            let everyone = match &chosen {
                Some(list) => list.clone(),
                None => engine.live_subjects(None)?,
            };
            Some(Tested {
                everyone,
                by_status: None,
                min_depth: Some(d),
                technology: None,
            })
        }
        None => None,
    };
    let filter = Selection::open(&args.filter, name, tested_ctx.as_ref(), engine, meta)?;
    let (selection, layer) = if let Some((selection, layer)) = filter {
        (Some(selection), layer)
    } else {
        let layer = name.map(|name| AnnotationLayer::require(&meta.annotations_dir(), name));
        (None, layer.transpose()?)
    };
    let counts = match (args.min_depth, chosen.as_ref()) {
        (Some(d), Some(list)) => Some(ChosenCounts::with_depth(engine, meta, list, d)?),
        (Some(d), None) => {
            let live = engine.live_subjects(None)?;
            Some(ChosenCounts::with_depth(engine, meta, &live, d)?)
        }
        (None, Some(list)) => Some(ChosenCounts::new(engine, list)?),
        (None, None) => None,
    };
    let totals = summarize_regions(
        engine,
        meta,
        &regions,
        args.out.as_deref(),
        layer,
        selection.as_ref(),
        counts.as_ref(),
    )?;
    let elapsed_ms = started.elapsed().as_secs_f64() * 1_000.0;
    let mut out = json!({
        "mode": "summary",
        "contig": args.contig,
        "start_0based": args.start,
        "end_0based_excl": args.end,
        "site_count": totals.sites,
        "total_ac": totals.ac,
        "total_an": totals.an,
        "total_an_non_star": totals.an_non_star,
        "total_carriers": totals.carriers,
        "total_hom_alt": totals.hom_alt,
        "elapsed_ms": elapsed_ms,
        "out": args.out.as_ref().map(|p| p.display().to_string()),
        "alleles_without_ref_alt": totals.unresolved,
        "carried_alleles_without_ref_alt": totals.unresolved_carried,
    });
    if let (Some(chosen), Some(out)) = (&chosen, out.as_object_mut()) {
        out.insert("samples".to_owned(), json!(chosen.len()));
    }
    if let Some(selection) = &selection {
        selection.describe(&mut out, totals.sites, totals.unknown);
    }
    Ok(out)
}

fn resolve_query_contig(name: &str, contigs: &ContigRegistry) -> Result<ContigId, CoreError> {
    if name.eq_ignore_ascii_case("$GRAPH") || name.eq_ignore_ascii_case("graph") {
        return Ok(GRAPH_CONTIG);
    }
    contigs
        .id_of(name)
        .ok_or_else(|| CoreError::NotFound(format!("contig {name}")))
}

fn apply_ad_hoc_an_qc(
    engine: &mut WarptileEngine,
    contigs: &mut ContigRegistry,
    args: &AnArgs,
) -> Result<(), CoreError> {
    if args.site_qc_fail.is_empty() && args.resolution_pass.is_empty() {
        return Ok(());
    }
    if let Some(mod_arg) = args.modality {
        return apply_qc_overrides(
            engine,
            contigs,
            ModalitySlot::from(mod_arg),
            &args.site_qc_fail,
            &args.resolution_pass,
        );
    }
    if !args.site_qc_fail.is_empty() {
        for slot in ModalitySlot::ALL {
            apply_qc_overrides(engine, contigs, slot, &args.site_qc_fail, &[])?;
        }
    }
    if !args.resolution_pass.is_empty() {
        for slot in [ModalitySlot::TargetedAmplicon, ModalitySlot::SnpArray] {
            apply_qc_overrides(engine, contigs, slot, &[], &args.resolution_pass)?;
        }
    }
    Ok(())
}

fn attach_range_fetch_stats(out: &mut serde_json::Value, engine: &WarptileEngine) {
    let (range_requests, range_bytes_fetched) = engine.range_fetch_stats();
    if let Some(obj) = out.as_object_mut() {
        obj.insert("range_requests".to_owned(), json!(range_requests));
        obj.insert("range_bytes_fetched".to_owned(), json!(range_bytes_fetched));
    }
}

/// Values that `inspect` lists of a text field.
const MAX_LISTED_VALUES: usize = 100;

/// Name of a text field with the number of its values and the values, unless there are too many.
fn describe_text(field: &TextField) -> serde_json::Value {
    let values = field.known_values();
    let listed = values.filter(|v| v.len() <= MAX_LISTED_VALUES);
    json!({
        "name": field.name,
        "distinct": values.map(<[_]>::len),
        "values": listed.map(|v| v.iter().map(|v| &**v).collect::<Vec<_>>()),
    })
}
