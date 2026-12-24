//! Read-path and utility CLI command handlers: `query`, `an`, `export`, `inspect`, `bench`.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write as _};
use std::path::Path;
use std::time::Instant;

use serde_json::json;
use warptile_capsule::{GRAPH_CONTIG, WarpCapsuleReader};
use warptile_catalog::{LocusQuery, RegionSiteSummary, WarptileEngine};
use warptile_core::{
    CallsetId, ConsequenceClass, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId,
    ModalitySlot, STRIPE_WIDTH, SexKaryotype, VariantClass,
};
use warptile_io::{
    ArrowColumn, ArrowProjectionConfig, ContigRegistry, PgenSample, PgenSiteMeta,
    PgenVariantRecord, VcfExportOptions, decode_uid_hex, encode_uid_hex, export_capsule_bcf,
    export_capsule_vcf, export_cohort_summary_bcf, export_cohort_summary_vcf,
    project_capsule_to_record_batch, project_locus_results_to_record_batch,
    record_batch_to_json_string, write_plink2_fileset,
};
use warptile_stripe::StripeCascadeBenchUnit;

use crate::args::{
    AnArgs, BenchArgs, ExportArgs, ExportFormatArg, InspectArgs, QueryArgs, QueryModeArg,
};
use crate::bed_qc::apply_qc_overrides;
use crate::cmd_export_vcz::{resolve_export_samples, run_export_vcz};
use crate::cmd_write::{open_store_for_query, open_store_for_read};
use crate::store_meta::StoreMeta;

/// Executes `warptile query` (`carriers`, `witnesses`, `consequence`, or `summary`).
///
/// # Errors
/// Returns [`CoreError::NotFound`] or [`CoreError::Codec`] on missing contigs or invalid arguments.
pub async fn run_query(args: &QueryArgs) -> Result<serde_json::Value, CoreError> {
    let (engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    let contig = resolve_query_contig(&args.contig, &meta.contigs)?;
    let class = VariantClass::from(args.class);

    let mut out = match args.mode {
        QueryModeArg::Carriers => {
            let alleles = if let Some(hex) = &args.allele {
                vec![decode_uid_hex(hex)?]
            } else {
                let direct = engine.alleles_at_pos(contig, args.pos)?;
                if direct.is_empty() {
                    meta.ensure_alleles_loaded()?;
                    meta.sites_at(contig, args.pos)
                        .iter()
                        .map(|s| s.allele_uid)
                        .collect()
                } else {
                    direct
                }
            };
            let mut results = Vec::new();
            for uid in alleles {
                let q = LocusQuery::at(contig, args.pos, class).with_allele(uid);
                let carriers = engine.query_carriers(&q)?;
                results.push(json!({
                    "allele_uid": encode_uid_hex(&uid),
                    "carrier_count": carriers.len(),
                    "carriers": carriers,
                }));
            }
            json!({
                "mode": "carriers",
                "contig": args.contig,
                "pos_0based": args.pos,
                "results": results,
            })
        }
        QueryModeArg::Witnesses => {
            let allele = args.allele.as_deref().map(decode_uid_hex).transpose()?;
            let hits = engine.query_subthreshold_witnesses(contig, args.pos, allele);
            json!({
                "mode": "witnesses",
                "contig": args.contig,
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
            );
            let hexes: Vec<String> = alleles.iter().map(encode_uid_hex).collect();
            json!({
                "mode": "consequence",
                "contig": args.contig,
                "start_0based": args.start,
                "end_0based_excl": args.end,
                "count": hexes.len(),
                "alleles": hexes,
            })
        }
        QueryModeArg::Summary => run_region_summary(&engine, &mut meta, contig, class, args)?,
    };
    attach_range_fetch_stats(&mut out, &engine);
    Ok(out)
}

/// Executes `warptile an` computing Three-Factor `AN`/`AC`/`*` + cross-technology concordance.
///
/// # Errors
/// Returns [`CoreError::NotFound`] or propagates [`WarptileEngine::query_locus_an`] errors.
pub async fn run_an(args: &AnArgs) -> Result<serde_json::Value, CoreError> {
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_ad_hoc_an_qc(&mut engine, &mut meta.contigs, args)?;
    let contig = meta
        .contigs
        .id_of(&args.contig)
        .ok_or_else(|| CoreError::NotFound(format!("contig {}", args.contig)))?;
    let class = VariantClass::from(args.class);
    let allele = if let Some(hex) = &args.allele {
        Some(decode_uid_hex(hex)?)
    } else {
        let direct = engine.alleles_at_pos(contig, args.pos)?;
        if let Some(uid) = direct.into_iter().next() {
            Some(uid)
        } else {
            meta.ensure_alleles_loaded()?;
            meta.sites_at(contig, args.pos)
                .first()
                .map(|s| s.allele_uid)
        }
    };
    let mut query = LocusQuery::at(contig, args.pos, class);
    if let Some(uid) = allele {
        query = query.with_allele(uid);
    }
    let result = engine.query_locus_an(&query)?;
    let (range_requests, range_bytes_fetched) = engine.range_fetch_stats();
    Ok(json!({
        "contig": args.contig,
        "pos_0based": args.pos,
        "allele_uid": allele.as_ref().map(encode_uid_hex),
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
        "range_requests": range_requests,
        "range_bytes_fetched": range_bytes_fetched,
    }))
}

/// Executes `warptile export` (`vcf`, `bcf`, `arrow-json`, `pgen`, or `vcz`).
///
/// # Errors
/// Propagates capsule read, header template lookup, export encoding, or file write errors.
pub async fn run_export(args: &ExportArgs) -> Result<serde_json::Value, CoreError> {
    let (engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    match args.format {
        ExportFormatArg::Vcf => {
            if args.callset_id.is_some() {
                meta.ensure_headers_loaded()?;
            } else {
                meta.ensure_alleles_loaded()?;
            }
            export_vcf_or_bcf(&engine, &meta, cryptor_ref, args, false).await
        }
        ExportFormatArg::Bcf => {
            if args.callset_id.is_some() {
                meta.ensure_headers_loaded()?;
            } else {
                meta.ensure_alleles_loaded()?;
            }
            export_vcf_or_bcf(&engine, &meta, cryptor_ref, args, true).await
        }
        ExportFormatArg::ArrowJson => {
            if args.callset_id.is_none() {
                meta.ensure_alleles_loaded()?;
            }
            export_arrow_json(&engine, &meta, cryptor_ref, args).await
        }
        ExportFormatArg::Pgen => {
            meta.ensure_alleles_loaded()?;
            meta.ensure_samples_loaded()?;
            export_pgen(&engine, &meta, args)
        }
        ExportFormatArg::Vcz => run_export_vcz(&engine, &mut meta, args),
    }
}

/// Executes `warptile inspect` summarizing manifest sequence, stripes, capsules, and packs.
///
/// # Errors
/// Propagates store open/recovery errors.
pub async fn run_inspect(args: &InspectArgs) -> Result<serde_json::Value, CoreError> {
    let (engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_headers_loaded()?;
    meta.ensure_alleles_loaded()?;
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
    Ok(json!({
        "committed_seq": summary.committed_seq.map(|s| s.0),
        "epoch": snap.epoch.0,
        "storage_profile": engine.storage_profile().as_str(),
        "encrypted": keyring.is_some(),
        "active_callsets": summary.active_callsets,
        "total_callsets": summary.total_callsets,
        "sealed_packs": summary.sealed_packs,
        "open_pack_capsules": summary.open_pack_capsules,
        "wal_entries": summary.wal_entries,
        "wal_segments": summary.wal_segments,
        "stripes": summary.stripes,
        "super_tiles": summary.super_tiles,
        "tombstoned_subjects": summary.tombstoned_subjects,
        "shredded_subjects": summary.shredded_subjects,
        "header_templates": meta.headers.len(),
        "known_alleles": meta.allele_count(),
        "contigs": meta.contigs.len(),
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
    contig: ContigId,
    class: VariantClass,
    args: &QueryArgs,
) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let rows = engine.query_region_summary(contig, args.start, args.end, class)?;
    let mut total_ac: u64 = 0;
    let mut total_an_non_star: u64 = 0;
    let mut total_carriers: u64 = 0;
    let mut total_hom_alt: u64 = 0;
    for row in &rows {
        total_ac = total_ac.saturating_add(row.ac);
        total_an_non_star = total_an_non_star.saturating_add(row.an_non_star);
        total_carriers = total_carriers.saturating_add(row.carrier_subjects);
        total_hom_alt = total_hom_alt.saturating_add(row.hom_alt_subjects);
    }
    if let Some(out_path) = &args.out {
        meta.ensure_alleles_loaded()?;
        write_region_summary_tsv(out_path, contig, meta, &rows)?;
    }
    let elapsed_ms = started.elapsed().as_secs_f64() * 1_000.0;
    Ok(json!({
        "mode": "summary",
        "contig": args.contig,
        "start_0based": args.start,
        "end_0based_excl": args.end,
        "site_count": rows.len(),
        "total_ac": total_ac,
        "total_an_non_star": total_an_non_star,
        "total_carriers": total_carriers,
        "total_hom_alt": total_hom_alt,
        "elapsed_ms": elapsed_ms,
        "out": args.out.as_ref().map(|p| p.display().to_string()),
    }))
}

fn write_region_summary_tsv(
    out_path: &Path,
    contig: ContigId,
    meta: &StoreMeta,
    rows: &[RegionSiteSummary],
) -> Result<(), CoreError> {
    let file = File::create(out_path)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", out_path.display())))?;
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tCARRIERS\tHOM_ALT\tHWE_MID_P\tINBREEDING_F"
    )
    .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    let chrom = meta.contigs.name_or_fallback(contig);
    for row in rows {
        let pos_1based = row.pos_0based.saturating_add(1);
        let matched = meta
            .sites_at(contig, row.pos_0based)
            .iter()
            .find(|s| s.allele_uid == row.allele_uid);
        let ref_str = matched.map_or_else(
            || ".".to_owned(),
            |s| String::from_utf8_lossy(&s.ref_bases).into_owned(),
        );
        let alt_str = matched.map_or_else(
            || ".".to_owned(),
            |s| String::from_utf8_lossy(&s.alt_bases).into_owned(),
        );
        let af = if row.an_non_star > 0 {
            u64_to_f64_exact(row.ac) / u64_to_f64_exact(row.an_non_star)
        } else {
            0.0
        };
        let f_str = row
            .inbreeding_f
            .map_or_else(|| "NA".to_owned(), |v| format!("{v:.6}"));
        writeln!(
            writer,
            "{chrom}\t{pos_1based}\t{ref_str}\t{alt_str}\t{}\t{}\t{af:.6}\t{}\t{}\t{:.6e}\t{f_str}",
            row.ac, row.an_non_star, row.carrier_subjects, row.hom_alt_subjects, row.hwe_mid_p
        )
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    }
    writer
        .flush()
        .map_err(|e| CoreError::Storage(format!("flush {}: {e}", out_path.display())))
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

async fn export_vcf_or_bcf(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &ExportArgs,
    as_bcf: bool,
) -> Result<serde_json::Value, CoreError> {
    let file = File::create(&args.output)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", args.output.display())))?;
    let mut writer = BufWriter::new(file);
    let format_label = if as_bcf { "bcf" } else { "vcf" };

    if let Some(cid) = args.callset_id {
        let bytes = engine.read_callset_capsule(CallsetId(cid)).await?;
        let reader = WarpCapsuleReader::open(&bytes, cryptor)?;
        let data = reader.read_all()?;
        let template = meta
            .headers
            .get(&data.header_template_sha256)
            .ok_or_else(|| CoreError::NotFound("header template for callset".to_owned()))?;
        let opts = VcfExportOptions::default();
        if as_bcf {
            export_capsule_bcf(&mut writer, &data, template, &meta.contigs, &opts)?;
        } else {
            export_capsule_vcf(&mut writer, &data, template, &meta.contigs, &opts)?;
        }
        return Ok(json!({
            "status": "exported",
            "format": format_label,
            "scope": "callset",
            "callset_id": cid,
            "records": data.records.len(),
            "ref_blocks": data.ref_blocks.len(),
            "output": args.output.display().to_string(),
        }));
    }

    let sites = meta.sorted_sites();
    if as_bcf {
        export_cohort_summary_bcf(&mut writer, engine, sites, &meta.contigs)?;
    } else {
        export_cohort_summary_vcf(&mut writer, engine, sites, &meta.contigs)?;
    }
    Ok(json!({
        "status": "exported",
        "format": format_label,
        "scope": "cohort",
        "sites": sites.len(),
        "output": args.output.display().to_string(),
    }))
}

async fn export_arrow_json(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &ExportArgs,
) -> Result<serde_json::Value, CoreError> {
    let ann_table = meta.load_merged_annotations()?;
    let ann_opt = (!ann_table.is_empty()).then_some(&ann_table);
    let mut config = if args.fields.is_empty() {
        if args.callset_id.is_some() {
            ArrowProjectionConfig::default_callset()
        } else {
            ArrowProjectionConfig::cohort_summary()
        }
    } else {
        ArrowProjectionConfig {
            columns: parse_arrow_columns(&args.fields)?,
            consequence_filter: None,
            require_all_consequences: false,
        }
    };
    if !args.consequence.is_empty() {
        let classes = args
            .consequence
            .iter()
            .copied()
            .map(ConsequenceClass::from)
            .collect();
        config = config.with_consequences(classes);
    }

    let batch = if let Some(cid) = args.callset_id {
        let bytes = engine.read_callset_capsule(CallsetId(cid)).await?;
        let data = WarpCapsuleReader::open(&bytes, cryptor)?.read_all()?;
        project_capsule_to_record_batch(&data, &meta.contigs, ann_opt, &config)?
    } else {
        let sites = meta.sorted_sites();
        let mut rows = Vec::with_capacity(sites.len());
        for site in sites {
            let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
                .with_allele(site.allele_uid);
            let res = engine.query_locus_an(&q)?;
            rows.push((site.clone(), res));
        }
        project_locus_results_to_record_batch(&rows, &meta.contigs, ann_opt, &config)?
    };

    let json_text = record_batch_to_json_string(&batch)?;
    std::fs::write(&args.output, json_text)
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", args.output.display())))?;
    Ok(json!({
        "status": "exported",
        "format": "arrow-json",
        "rows": batch.num_rows(),
        "columns": batch.num_columns(),
        "output": args.output.display().to_string(),
    }))
}

fn attach_range_fetch_stats(out: &mut serde_json::Value, engine: &WarptileEngine) {
    let (range_requests, range_bytes_fetched) = engine.range_fetch_stats();
    if let Some(obj) = out.as_object_mut() {
        obj.insert("range_requests".to_owned(), json!(range_requests));
        obj.insert("range_bytes_fetched".to_owned(), json!(range_bytes_fetched));
    }
}

fn export_pgen(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &ExportArgs,
) -> Result<serde_json::Value, CoreError> {
    let sample_entries = resolve_export_samples(engine, meta);
    let mut subject_to_idx: BTreeMap<GlobalSubjectId, u32> = BTreeMap::new();
    let mut samples: Vec<PgenSample> = Vec::with_capacity(sample_entries.len());
    for (idx, (sid, entry)) in sample_entries.into_iter().enumerate() {
        let idx_u32 = u32::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN sample index (u32)",
        })?;
        subject_to_idx.insert(sid, idx_u32);
        samples.push(PgenSample::new(entry.sample_name, entry.karyotype));
    }
    if samples.is_empty() {
        samples.push(PgenSample::new("EMPTY", SexKaryotype::Unknown));
    }

    let sites = meta.sorted_sites();
    let mut variants = Vec::with_capacity(sites.len());
    for site in sites {
        let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        let carriers = engine.query_carriers(&q)?;
        let pgen_site = PgenSiteMeta::new(
            meta.contigs.name_or_fallback(site.contig),
            site.pos_0based.saturating_add(1),
            site.record_id.clone().unwrap_or_else(|| ".".to_owned()),
            String::from_utf8_lossy(&site.ref_bases).into_owned(),
            String::from_utf8_lossy(&site.alt_bases).into_owned(),
        );
        variants.push(PgenVariantRecord::from_warptile_carriers(
            pgen_site,
            &carriers,
            Vec::new(),
            &subject_to_idx,
        ));
    }
    write_plink2_fileset(&args.output, &samples, &variants)?;
    Ok(json!({
        "status": "exported",
        "format": "pgen",
        "samples": samples.len(),
        "variants": variants.len(),
        "output_prefix": args.output.display().to_string(),
    }))
}

fn parse_arrow_columns(fields: &[String]) -> Result<Vec<ArrowColumn>, CoreError> {
    let mut cols = Vec::with_capacity(fields.len());
    for raw in fields {
        let col = match raw.trim().to_ascii_lowercase().as_str() {
            "contig" => ArrowColumn::Contig,
            "pos" | "pos_0based" => ArrowColumn::Pos0Based,
            "allele_uid" | "uid" => ArrowColumn::AlleleUidHex,
            "subject" | "subject_id" => ArrowColumn::SubjectId,
            "dosage" => ArrowColumn::Dosage,
            "gt" => ArrowColumn::Gt,
            "filter" => ArrowColumn::Filter,
            "pass" => ArrowColumn::Pass,
            "gq" => ArrowColumn::Gq,
            "dp" => ArrowColumn::Dp,
            "vaf" => ArrowColumn::Vaf,
            "ps" => ArrowColumn::PhaseSet,
            "m5mc" => ArrowColumn::M5mc,
            "m5hmc" => ArrowColumn::M5hmc,
            "ac" => ArrowColumn::Ac,
            "an_non_star" => ArrowColumn::AnNonStar,
            "star_ac" => ArrowColumn::StarAc,
            "hom_alt" => ArrowColumn::HomAlt,
            "consequence" => ArrowColumn::Consequence,
            other => {
                return Err(CoreError::Codec(format!(
                    "unknown Arrow export field {other:?}"
                )));
            }
        };
        if !cols.contains(&col) {
            cols.push(col);
        }
    }
    Ok(cols)
}
