//! Streaming columnar `BGEN v1.2` (`zlib`/`zstd`/uncompressed) and PLINK 2 `.pgen`
//! (`0x02`/`0x03`/`0x10`) ingestion directly into 64-kb `.wtl` window tiles, disk-spilled `.warp`
//! capsules (when dual-axis), and sparse-residual `WDOS` dosages with `MaCH` `INFO` (`R^2`)
//! propagation into `gwas` and `prs` (O(1)-window streaming genotype/dosage RAM plus ~150–200 B
//! per unique site for commit-stage site indexing; no `64M` call cap).

use std::collections::BTreeSet;

use serde_json::{Value, json};
use warptile_catalog::{BulkWindowIngestSession, WarptileEngine};
use warptile_core::{CoreError, EnvelopeCryptor, PartitionKind, SexKaryotype};
use warptile_io::{
    CohortVariantSite, DosageField, HeldCapsules, StreamedCallsetMeta, StreamedImputedChunk,
    StreamedImputedOutput, stream_bgen_file, stream_pgen_fileset,
};

use crate::args::{BgenAllelesArg, IngestArgs, IngestFormatArg};
use crate::cmd_ingest::{
    ResolvedIngestParams, build_vcf_options, commit_bulk_session, planned_from_stream,
    upload_bulk_capsules,
};
use crate::cmd_ingest_multi::held_capsules_spool_dir;
use crate::cmd_write::{
    apply_scope_and_sync, finish_sites_after_commit, has_callset_of, prepare_sites_for_commit,
    refresh_summaries_after_adding, stripes_of, sync_contig_ploidy_kinds,
};
use crate::dosage_layer::{Dosages, Person, Writer as DosageWriter};
use crate::import_log::ImportedFile;
use crate::ingest_plan::{PlannedCallset, SampleMap, check_new_callsets, register_samples};
use crate::sample_values::ImportValues;
use crate::selection::persist_sv_metrics;
use crate::store_meta::StoreMeta;

/// Executes `warptile ingest` for UK Biobank `BGEN v1.2` (`zlib`/`zstd`/uncompressed) or PLINK 2
/// `.pgen` (`0x02`/`0x03`/`0x10`) datasets using streaming columnar window ingestion (O(1)-window
/// streaming genotype/dosage RAM plus ~150–200 B per unique site for commit-stage `meta.index_sites`;
/// no `64M` call cap).
///
/// # Errors
/// Returns parse, validation, catalog, or storage errors.
#[allow(clippy::too_many_lines)]
pub(crate) async fn ingest_imputed_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    format: IngestFormatArg,
) -> Result<Value, CoreError> {
    let input_path = args.input_path()?;
    for (flag, given) in [
        ("--region", !args.regions.is_empty()),
        ("--reference", args.reference.is_some()),
        ("--keep-current", args.keep_current),
        ("--make-current", args.make_current),
    ] {
        if given {
            return Err(CoreError::Codec(format!(
                "{flag} is not supported with --format bgen or --format pgen"
            )));
        }
    }
    if params.partition != PartitionKind::GermlineDiploid {
        return Err(CoreError::Codec(
            "--partition somatic is not supported with --format bgen or --format pgen".to_owned(),
        ));
    }
    let input = ImportedFile::new(input_path, args.label.as_deref());
    let values = ImportValues::read(&args.values, meta)?;
    let sample_map = args.samples.as_deref().map(SampleMap::read).transpose()?;
    let sex_overrides = sample_map.as_ref().map(SampleMap::karyotypes);
    let options = build_vcf_options(engine, args, params, sample_map.as_ref(), None)?;
    // Stage & validate `--assay-scope` / QC flags in memory BEFORE streaming or uploading any
    // chunks so malformed BEDs fail fast with zero store mutation; `commit_bulk_session` commits
    // scope and callsets atomically (M-2).
    apply_scope_and_sync(engine, meta, args, params.modality)?;
    let cap_cryptor = cryptor.filter(|_| !params.storage_profile.is_locus_only());
    let spool_dir = Some(held_capsules_spool_dir(&args.access));

    let mut dosages_store = Dosages::open(&meta.dosages_dir())?;
    let mut state = StreamState {
        session: None,
        dosage_writer: None,
        all_sites: Vec::new(),
        planned: Vec::new(),
    };
    let handle = tokio::runtime::Handle::current();

    let (format_label, dosage_field) = match format {
        IngestFormatArg::Bgen => {
            if args.bgen_alleles.is_none() {
                tracing::warn!(
                    "BGEN files do not say which allele is REF: the first one is taken, as in UK \
                     Biobank files. plink2 writes REF last by default; import such a file with \
                     `--bgen-alleles ref-last`, or else REF and ALT are exchanged. \
                     `--bgen-alleles ref-first` confirms the order"
                );
            }
            ("bgen", DosageField::Gp)
        }
        IngestFormatArg::Pgen => ("pgen", DosageField::Ds),
        other => {
            return Err(CoreError::Codec(format!(
                "unexpected format {other:?} in imputed dosage ingest"
            )));
        }
    };

    let (output, mut held): (StreamedImputedOutput, HeldCapsules) = match format {
        IngestFormatArg::Bgen => stream_bgen_file(
            input_path,
            args.sample_file.as_deref(),
            args.bgen_alleles == Some(BgenAllelesArg::RefLast),
            &options,
            &mut meta.headers,
            &mut meta.contigs,
            cap_cryptor,
            spool_dir,
            |chunk| {
                tokio::task::block_in_place(|| {
                    handle.block_on(push_imputed_chunk(
                        &mut state,
                        engine,
                        &meta.samples,
                        &dosages_store,
                        sample_map.as_ref(),
                        values.as_ref(),
                        params,
                        chunk,
                    ))
                })
            },
        )?,
        IngestFormatArg::Pgen => stream_pgen_fileset(
            input_path,
            &options,
            sex_overrides.as_ref(),
            params.karyotype,
            &mut meta.headers,
            &mut meta.contigs,
            cap_cryptor,
            spool_dir,
            |chunk| {
                tokio::task::block_in_place(|| {
                    handle.block_on(push_imputed_chunk(
                        &mut state,
                        engine,
                        &meta.samples,
                        &dosages_store,
                        sample_map.as_ref(),
                        values.as_ref(),
                        params,
                        chunk,
                    ))
                })
            },
        )?,
        other => {
            return Err(CoreError::Codec(format!(
                "unexpected format {other:?} in imputed dosage ingest"
            )));
        }
    };

    let planned = if state.planned.is_empty() {
        let p = planned_from_stream(&output.callsets_meta);
        check_new_callsets(
            engine,
            sample_map.as_ref(),
            &p,
            params.modality,
            params.partition,
        )?;
        p
    } else {
        state.planned
    };
    if let Some(vals) = values.as_ref() {
        vals.plan(&meta.samples, &planned)?.save(meta)?;
    }

    let is_known = has_callset_of(engine, planned.iter().map(|p| p.subject));
    let touched = stripes_of(planned.iter().map(|p| p.subject));

    let people: Vec<Person> = planned.iter().map(PlannedCallset::person).collect();
    let written: BTreeSet<_> = planned.iter().map(|p| p.callset).collect();
    let writer = state
        .dosage_writer
        .unwrap_or_else(|| dosages_store.writer(&people));
    let differences = writer.differences;
    dosages_store.forget(&written)?;
    let dosage_bytes = writer.finish(dosage_field)?;

    let mut active_session = if let Some(s) = state.session {
        s
    } else {
        let metas = output
            .callsets_meta
            .iter()
            .map(StreamedCallsetMeta::as_meta_tuple);
        engine.begin_bulk_window_ingest(metas, SexKaryotype::Unknown)?
    };
    if !params.storage_profile.is_locus_only() {
        upload_bulk_capsules(&mut active_session, engine, &mut held, cap_cryptor).await?;
    }

    // `meta.index_sites` stages the cohort site index (~150–200 B/site including `CohortVariantSite`
    // heap strings/alleles) once at commit; during streaming, genotype tiles and dosages flush per
    // 64-kb window in O(1)-window RAM (M-5).
    meta.index_sites(state.all_sites);
    register_samples(
        engine,
        meta,
        sample_map.as_ref(),
        params.karyotype,
        &planned,
    )?;
    if sample_map.is_none() && params.karyotype == SexKaryotype::Unknown {
        for (p, &sex) in planned.iter().zip(&output.sample_karyotypes) {
            if sex != SexKaryotype::Unknown {
                engine.register_subject_karyotype(p.subject, sex)?;
                meta.register_sample(p.subject.0, &p.sample, sex)?;
            }
        }
    }
    meta.import_log()
        .add(engine, input.finish()?, planned.iter().map(|p| p.callset))?;
    meta.save_without_sites()?;
    persist_sv_metrics(engine, meta, Vec::new(), &[])?;
    prepare_sites_for_commit(&args.access, engine, meta)?;
    let report = commit_bulk_session(active_session, engine, params.storage_profile).await?;
    finish_sites_after_commit(&args.access, meta)?;
    refresh_summaries_after_adding(engine, meta, is_known, Some(&touched)).await;
    sync_contig_ploidy_kinds(engine, meta);

    let per_callset: Vec<Value> = planned
        .iter()
        .map(|p| {
            json!({
                "callset_id": p.callset.0,
                "subject_id": p.subject.0,
                "sample_name": p.sample,
            })
        })
        .collect();

    Ok(json!({
        "status": "ingested",
        "format": format_label,
        "storage_profile": params.storage_profile.as_str(),
        "streaming_chunks": output.stats.chunks_emitted,
        "total_added_events": report.total_added_events,
        "variants": output.stats.variant_count,
        "samples": planned.len(),
        "committed_seq": report.committed_seq,
        "callsets": per_callset,
        "dosages": {
            "field": dosage_field.name(),
            "dosages_other_than_genotype": differences,
            "residuals_ge_0p01": output.stats.residual_count,
            "mean_mach_r2": output.stats.mean_mach_r2,
            "min_mach_r2": output.stats.min_mach_r2,
            "bytes": dosage_bytes,
        },
    }))
}

struct StreamState {
    session: Option<BulkWindowIngestSession>,
    dosage_writer: Option<DosageWriter>,
    all_sites: Vec<CohortVariantSite>,
    planned: Vec<PlannedCallset>,
}

#[allow(clippy::too_many_arguments)]
async fn push_imputed_chunk(
    state: &mut StreamState,
    engine: &mut WarptileEngine,
    samples: &crate::sample_table::SampleTable,
    dosages_store: &Dosages,
    sample_map: Option<&SampleMap>,
    values: Option<&ImportValues>,
    params: ResolvedIngestParams,
    chunk: StreamedImputedChunk,
) -> Result<(), CoreError> {
    if state.session.is_none() {
        let planned = planned_from_stream(chunk.callsets_meta.iter().flatten());
        check_new_callsets(
            engine,
            sample_map,
            &planned,
            params.modality,
            params.partition,
        )?;
        if let Some(vals) = values {
            vals.plan(samples, &planned)?;
        }
        let people: Vec<Person> = planned.iter().map(PlannedCallset::person).collect();
        state.dosage_writer = Some(dosages_store.writer(&people));
        state.planned = planned;
        let metas = chunk
            .callsets_meta
            .iter()
            .flatten()
            .map(StreamedCallsetMeta::as_meta_tuple);
        state.session = Some(engine.begin_bulk_window_ingest(metas, SexKaryotype::Unknown)?);
    }
    if let Some(writer) = state.dosage_writer.as_mut()
        && !chunk.allele_dosages.is_empty()
    {
        writer.add(&chunk.allele_dosages)?;
    }
    state.all_sites.extend(chunk.sites);
    if let Some(sess) = state.session.as_mut() {
        sess.record_counts(chunk.record_count, chunk.ref_block_count);
        let (cols, facts) = (chunk.columns_by_stripe_window, chunk.facts_by_stripe_window);
        sess.compact_and_upload_columns(engine, cols, facts).await?;
    }
    Ok(())
}
