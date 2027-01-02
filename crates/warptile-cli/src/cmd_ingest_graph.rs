//! `rGFA` and `GAF` graph ingest handlers for `warptile ingest`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::BufReader;

use serde_json::json;
use warptile_capsule::{WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{CallsetSubmission, WarptileEngine};
use warptile_core::{CapsuleVariantRecord, CoreError, EnvelopeCryptor, GlobalSubjectId};
use warptile_io::{GbzGraph, RgfaGraph, ingest_gaf_reader};

use super::{ResolvedIngestParams, check_and_register, commit_scope_first};
use crate::args::{IngestArgs, IngestFormatArg};
use crate::bed_qc::apply_modality_scope_and_qc;
use crate::cmd_write::{
    finish_sites_after_commit, prepare_sites_for_commit, sync_contig_ploidy_kinds,
};
use crate::import_log::ImportedFile;
use crate::ingest_plan::PlannedCallset;
use crate::sample_values::ImportValues;
use crate::selection::persist_sv_metrics;
use crate::store_meta::StoreMeta;
use crate::store_open::coord_system_of;

async fn ingest_graph_records(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    prefix: &str,
    records: Vec<CapsuleVariantRecord>,
) -> Result<(usize, u64, u64), CoreError> {
    let input = ImportedFile::new(args.input_path()?, args.label.as_deref());
    let values = ImportValues::read(&args.values, meta)?;
    let subject = GlobalSubjectId(
        args.subject_id
            .unwrap_or_else(|| super::next_subject_id(engine)),
    );
    let mut data = WarpCapsuleData::new(params.callset_id, subject, params.modality, params.mode);
    data.partition = params.partition;
    data.records = records;
    let capsule_bytes = if params.storage_profile.is_locus_only() {
        Vec::new()
    } else {
        WarpCapsuleWriter::write(&data, cryptor)?
    };
    apply_modality_scope_and_qc(
        engine,
        &mut meta.contigs,
        params.modality,
        args.assay_scope.as_deref(),
        &args.site_qc_fail,
        &args.resolution_pass,
    )?;
    sync_contig_ploidy_kinds(engine, meta);
    let mut sub = CallsetSubmission::new(
        params.callset_id,
        subject,
        params.modality,
        params.partition,
    );
    sub.capsule_bytes = capsule_bytes;
    sub.records.clone_from(&data.records);
    meta.index_capsule(&data);
    let planned = PlannedCallset {
        sample: format!("{prefix}_{}", subject.0),
        callset: params.callset_id,
        subject,
    };
    check_and_register(
        engine,
        meta,
        None,
        params,
        &[planned],
        (input, None, values.as_ref()),
    )?;
    commit_scope_first(engine, args).await?;
    persist_sv_metrics(engine, meta, Vec::new(), &[])?;
    prepare_sites_for_commit(&args.access, engine, meta)?;
    let receipt = engine.ingest_callset(sub).await?;
    let snapshot = engine.flush().await?;
    finish_sites_after_commit(&args.access, meta)?;
    Ok((data.records.len(), receipt.added_events, snapshot.seq.0))
}

pub(crate) async fn ingest_rgfa_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
) -> Result<serde_json::Value, CoreError> {
    let input_path = args.input_path()?;
    let lower = input_path.to_string_lossy().to_ascii_lowercase();
    let is_gbz = input_path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gbz") || e.eq_ignore_ascii_case("wgbz"))
        || lower.ends_with(".gbz.gz")
        || lower.ends_with(".wgbz.gz");
    let graph = if is_gbz {
        let mut gbz = GbzGraph::from_path(input_path)?;
        gbz.coord_system =
            warptile_core::CoordSystemDigest::from_descriptor(coord_system_of(engine));
        gbz.to_rgfa()
    } else {
        RgfaGraph::from_path(input_path, coord_system_of(engine))?
    };
    if is_gbz {
        let mut non_ref_samples: BTreeSet<&str> = BTreeSet::new();
        let explicit_ref = args.reference_sample.as_deref();
        for walk in &graph.walks {
            let is_ref = explicit_ref.is_some_and(|r| r == walk.sample)
                || graph.reference_samples.iter().any(|r| r == &walk.sample);
            if !is_ref && !walk.sample.is_empty() {
                non_ref_samples.insert(walk.sample.as_str());
            }
        }
        if non_ref_samples.len() > 1 {
            let preview: Vec<&str> = non_ref_samples.iter().take(5).copied().collect();
            return Err(CoreError::Codec(format!(
                "multi-sample GBZ ingest is not supported ({} non-reference samples found: {}); \
                 refusing to collapse multiple samples into a single subject with AN=0. \
                 Use `warptile gbz inspect` / `warptile gbz svqtl`, or export per-sample VCFs \
                 and ingest them with `warptile ingest`",
                non_ref_samples.len(),
                preview.join(", ")
            )));
        }
    }
    let (snarls, walk_records) =
        graph.walks_to_records_checked(args.reference_sample.as_deref())?;
    let (records, added_events, committed_seq) =
        ingest_graph_records(engine, meta, cryptor, args, params, "rgfa", walk_records).await?;
    Ok(json!({
        "status": "ingested",
        "format": if is_gbz { "gbz" } else { "rgfa" },
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": !params.storage_profile.is_locus_only() && cryptor.is_some(),
        "callset_id": params.callset_id.0,
        "nodes": graph.node_count(),
        "snarls": snarls.len(),
        "records": records,
        "added_events": added_events,
        "committed_seq": committed_seq,
    }))
}

pub(crate) async fn ingest_gaf_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
) -> Result<serde_json::Value, CoreError> {
    let graph = if let Some(rgfa_path) = &args.rgfa {
        RgfaGraph::from_path(rgfa_path, coord_system_of(engine))?
    } else {
        RgfaGraph::parse_str("", coord_system_of(engine))?
    };
    let input_path = args.input_path()?;
    let gaf_file = File::open(input_path)
        .map_err(|e| CoreError::Storage(format!("open GAF {}: {e}", input_path.display())))?;
    let records = ingest_gaf_reader(&graph, BufReader::new(gaf_file), &BTreeMap::new())?;
    let (records, added_events, committed_seq) =
        ingest_graph_records(engine, meta, cryptor, args, params, "gaf", records).await?;
    Ok(json!({
        "status": "ingested",
        "format": "gaf",
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": !params.storage_profile.is_locus_only() && cryptor.is_some(),
        "callset_id": params.callset_id.0,
        "nodes_unchanged": graph.node_count(),
        "records": records,
        "added_events": added_events,
        "committed_seq": committed_seq,
    }))
}

pub(crate) fn resolve_ingest_format(
    explicit: IngestFormatArg,
    path: &std::path::Path,
) -> IngestFormatArg {
    if explicit != IngestFormatArg::Auto {
        return explicit;
    }
    match path.extension().and_then(|e| e.to_str()) {
        Some(ext)
            if ext.eq_ignore_ascii_case("rgfa")
                || ext.eq_ignore_ascii_case("gfa")
                || ext.eq_ignore_ascii_case("gbz")
                || ext.eq_ignore_ascii_case("wgbz") =>
        {
            IngestFormatArg::Rgfa
        }
        Some(ext) if ext.eq_ignore_ascii_case("gaf") => IngestFormatArg::Gaf,
        Some(ext) if ext.eq_ignore_ascii_case("paf") => IngestFormatArg::Paf,
        Some(ext) if ext.eq_ignore_ascii_case("gz") => {
            let name = path
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("")
                .to_ascii_lowercase();
            if name.ends_with(".paf.gz") {
                IngestFormatArg::Paf
            } else if name.ends_with(".gbz.gz") || name.ends_with(".wgbz.gz") {
                IngestFormatArg::Rgfa
            } else {
                IngestFormatArg::Auto
            }
        }
        Some(ext) if ext.eq_ignore_ascii_case("bcf") => IngestFormatArg::Bcf,
        Some(ext) if ext.eq_ignore_ascii_case("bgen") => IngestFormatArg::Bgen,
        Some(ext) if ext.eq_ignore_ascii_case("pgen") => IngestFormatArg::Pgen,
        _ => IngestFormatArg::Auto,
    }
}

/// Emits standard ingest quality/conflict/alignment warnings to stderr.
pub(crate) fn emit_note_warnings(
    profile: warptile_core::StorageProfile,
    (capped, conflicting, unaligned, from_cn): (u64, u64, u64, u64),
) {
    if capped > 0 {
        let kept = if profile == warptile_core::StorageProfile::ClinicalDual {
            "filters and cohort exports use 255, and only an export of one callset has the value"
        } else {
            "it is stored as 255"
        };
        eprintln!("warning: {capped} calls have GQ above 255: {kept}");
    }
    if conflicting > 0 {
        eprintln!(
            "warning: {conflicting} calls differ from the call of the same sample and allele on an earlier line; their copies were added up"
        );
    }
    if from_cn > 0 {
        eprintln!(
            "warning: {from_cn} genotypes of <DEL> and <DUP> without a call were called from FORMAT/CN"
        );
    }
    if unaligned > 0 {
        eprintln!(
            "warning: {unaligned} records have an indel that could be moved to the left and are stored as written, because they also have an allele such as `*` or `<NON_REF>`, or the repeat has more than 1000 bases"
        );
    }
}

/// Warns if `file` is unusual or had values that were not stored as written, and adds counts.
pub(crate) fn report_notes(
    file: &std::path::Path,
    options: &warptile_io::VcfIngestOptions,
    report: &mut serde_json::Value,
) -> Result<(), CoreError> {
    for remark in warptile_io::unusual_source(file)? {
        eprintln!("warning: {}: {remark}", file.display());
    }
    let n = &options.notes;
    crate::ingest_plan::warn_about_reversed_ends(file, n);
    let capped = if options.storage_profile.is_gt_only() {
        0
    } else {
        n.capped_gq()
    };
    let (conflicting, unaligned) = (n.conflicting_calls(), n.unaligned_lines());
    let from_cn = n.called_from_cn();
    let counts = (capped, conflicting, unaligned, from_cn);
    emit_note_warnings(options.storage_profile, counts);
    if let Some(obj) = report.as_object_mut() {
        obj.insert("capped_gq_calls".to_owned(), capped.into());
        obj.insert("conflicting_duplicate_calls".to_owned(), conflicting.into());
        obj.insert("genotypes_called_from_cn".to_owned(), from_cn.into());
        if options.reference.is_some() {
            obj.insert("left_aligned_records".to_owned(), n.aligned_lines().into());
            obj.insert("records_not_left_aligned".to_owned(), unaligned.into());
        }
    }
    Ok(())
}
