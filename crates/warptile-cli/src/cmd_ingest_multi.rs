//! Native streaming multi-file `VCF`/`GVCF`/`BCF` cohort ingest via `--input-list`.

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Instant, SystemTime};

use serde_json::{Value, json};
use tracing::info;
use warptile_catalog::{BulkCallsetMeta, BulkWindowIngestSession, WarptileEngine};
use warptile_core::{
    CallsetId, CoreError, EnvelopeCryptor, ModalitySlot, PartitionKind, SexKaryotype,
    StorageProfile,
};
use warptile_io::{
    CohortVariantSite, PlannedFile, ReferenceGenome, StreamedCallsetMeta, StreamingBulkConfig,
    SvCallMetric, VcfIngestOptions, inspect_vcf_headers, stream_vcf_wave_bulk, wave_file_limit,
};

use crate::args::{CapsuleModeArg, IngestArgs, IngestFormatArg};
use crate::cleanup;
use crate::cmd_analytics::set;
use crate::cmd_ingest::{
    ResolvedIngestParams, build_vcf_options, commit_bulk_session, emit_note_warnings,
    maybe_prune_superseded, open_genome, planned_from_stream, record_seqcol, report_notes,
    upload_bulk_capsules, verify_seqcol,
};
use crate::cmd_ingest_chrom::{ingest_per_chrom_files, is_same_subject_chrom_split};
use crate::cmd_write::{
    apply_scope_and_sync, finish_sites_after_commit, next_callset_id, prepare_sites_for_commit,
    refresh_summaries_for_stripes, settle_ingest_profile, stripes_of, sync_contig_ploidy_kinds,
};
use crate::count_basis::warn_before_ingest;
use crate::import_log::ImportRecord;
use crate::ingest_plan::{
    PlannedCallset, SampleMap, check_duplicate_active_sample_names, check_empty_genotypes,
    check_new_callsets_in_domain, register_samples,
};
use crate::run_record::{name_of, timestamp};
use crate::sample_values::{self, ImportValues};
use crate::selection::persist_sv_metrics;
use crate::store_meta::StoreMeta;
use crate::store_open::{WriteMode, open_store_for_write_mode, settle_coord_system};

/// Initial buffered site count before incremental sort+dedup runs between waves.
const INITIAL_SITE_DEDUP_THRESHOLD: usize = 65_536;

type WaveImports = Vec<(ImportRecord, Vec<CallsetId>)>;

struct MultiWaveTotals {
    waves: usize,
    streaming_chunks: usize,
    all_missing: bool,
    capped_gq: u64,
    conflicting: u64,
    aligned: u64,
    unaligned: u64,
    from_cn: u64,
    stream_compact_ms: f64,
    sites: Vec<CohortVariantSite>,
    site_dedup_at: usize,
    imports: WaveImports,
    sv_metrics: Vec<SvCallMetric>,
}

impl Default for MultiWaveTotals {
    fn default() -> Self {
        Self {
            waves: 0,
            streaming_chunks: 0,
            all_missing: false,
            capped_gq: 0,
            conflicting: 0,
            aligned: 0,
            unaligned: 0,
            from_cn: 0,
            stream_compact_ms: 0.0,
            sites: Vec::new(),
            site_dedup_at: INITIAL_SITE_DEDUP_THRESHOLD,
            imports: Vec::new(),
            sv_metrics: Vec::new(),
        }
    }
}

impl MultiWaveTotals {
    fn extend_sites(&mut self, incoming: Vec<CohortVariantSite>) {
        self.sites.extend(incoming);
        if self.sites.len() >= self.site_dedup_at {
            self.dedup_sites();
            self.site_dedup_at = self
                .sites
                .len()
                .saturating_mul(2)
                .max(INITIAL_SITE_DEDUP_THRESHOLD);
        }
    }

    fn dedup_sites(&mut self) {
        self.sites
            .sort_by_key(|s| (s.contig, s.pos_0based, s.allele_uid));
        self.sites.dedup_by_key(|s| s.allele_uid);
    }

    fn extend_wave_notes(
        &mut self,
        file_notes: &[(PathBuf, usize, std::sync::Arc<warptile_io::IngestNotes>)],
        partition: PartitionKind,
        allow_empty: bool,
    ) -> Result<(), CoreError> {
        for (path, n, notes) in file_notes {
            self.all_missing |= check_empty_genotypes(path, *n, partition, notes, allow_empty)?;
            self.capped_gq = self.capped_gq.saturating_add(notes.capped_gq());
            self.conflicting = self.conflicting.saturating_add(notes.conflicting_calls());
            self.aligned = self.aligned.saturating_add(notes.aligned_lines());
            self.unaligned = self.unaligned.saturating_add(notes.unaligned_lines());
            self.from_cn = self.from_cn.saturating_add(notes.called_from_cn());
            self.sv_metrics.extend(notes.take_sv_metrics());
        }
        Ok(())
    }

    fn record_wave_imports(
        &mut self,
        wave: &[PlannedFile],
        file_sha256: Vec<Option<String>>,
        reference: Option<&str>,
        label: Option<&str>,
    ) {
        let imported_at = timestamp(SystemTime::now());
        for (pf, sha256) in wave.iter().zip(file_sha256) {
            let rec = ImportRecord {
                file: name_of(&pf.path),
                sha256,
                reference: reference.map(str::to_owned),
                imported: imported_at.clone(),
                label: label.map(str::to_owned),
            };
            self.imports.push((rec, pf.callset_ids.clone()));
        }
    }
}

/// Executes `warptile ingest --input-list <FILE>` or multi-`--input` in FD-bounded streaming
/// waves (or fused per-chromosome same-subject ingest) and commits one atomic MVCC snapshot.
///
/// # Errors
/// Returns parse, validation, empty-genotype (#58), catalog, or storage errors without committing.
pub(crate) async fn ingest_vcf_list(args: &IngestArgs) -> Result<Value, CoreError> {
    let paths = if args.input_list.is_some() {
        parse_list_input(args)?
    } else {
        validate_multi_input_flags(args)?;
        args.input.clone()
    };
    Box::pin(ingest_vcf_paths(args, paths)).await
}

#[allow(clippy::too_many_lines)]
async fn ingest_vcf_paths(args: &IngestArgs, paths: Vec<PathBuf>) -> Result<Value, CoreError> {
    let profile_override = args.profile.map(StorageProfile::from);
    let mode = WriteMode {
        bulk_load: true,
        few_people: true,
    };
    let (mut engine, mut meta, keyring) =
        open_store_for_write_mode(&args.access, mode, profile_override).await?;
    let storage_profile = settle_ingest_profile(&mut engine, &args.access.store, profile_override)?;
    meta.site_lists().remove_interrupted(&engine)?;
    if engine.coord_system().is_some() {
        meta.set_only_adds();
    }
    settle_coord_system(&mut engine, &meta, args.coord_system.as_deref())?;
    warn_before_ingest(&engine);

    let params = ResolvedIngestParams {
        callset_id: CallsetId(args.callset_id.unwrap_or_else(|| next_callset_id(&engine))),
        modality: ModalitySlot::from(args.modality),
        domain: args.modality.domain(),
        partition: PartitionKind::from(args.partition),
        mode: CapsuleModeArg::resolve(args.mode, storage_profile),
        karyotype: SexKaryotype::from(args.karyotype),
        storage_profile,
    };
    let cap_cryptor = keyring
        .as_deref()
        .map(|k| k as &dyn EnvelopeCryptor)
        .filter(|_| !storage_profile.is_locus_only());
    let values = ImportValues::read(&args.values, &mut meta)?;
    let genome = open_genome(args.reference.as_deref())?;
    let seqcol = verify_seqcol(&meta, args.reference.as_deref())?;
    let sample_map = args.samples.as_deref().map(SampleMap::read).transpose()?;
    let mut options =
        build_vcf_options(&engine, args, params, sample_map.as_ref(), genome.clone())?;
    if let Some(ro) = args.sv_cluster_ro {
        let path_refs: Vec<&Path> = paths.iter().map(PathBuf::as_path).collect();
        let map =
            warptile_io::build_sv_cluster_map(&path_refs, &options.regions, &mut meta.contigs, ro)?;
        options.sv_cluster_map = Some(Arc::new(map));
    }

    if is_same_subject_chrom_split(&paths)? {
        let mut out = ingest_per_chrom_files(
            &paths,
            &mut engine,
            &mut meta,
            cap_cryptor,
            args,
            params,
            &options,
            sample_map.as_ref(),
            values.as_ref(),
        )
        .await?;
        record_seqcol(&meta, seqcol)?;
        if let Some(first) = paths.first() {
            report_notes(first, &options, &mut out)?;
        }
        if let Some(sv) = sample_values::settle(&engine, &mut meta)? {
            set(&mut out, "sample_values", sv);
        }
        maybe_prune_superseded(&mut engine, args.prune_superseded, &mut out).await?;
        cleanup::after_change(&mut engine, &args.access).await;
        return Ok(out);
    }

    apply_scope_and_sync(&mut engine, &mut meta, args, params.modality)?;
    let planned_files =
        inspect_vcf_headers(&paths, &options, &mut meta.headers, &mut meta.contigs)?;
    sync_contig_ploidy_kinds(&mut engine, &meta);

    let metas: Vec<StreamedCallsetMeta> = planned_files
        .iter()
        .flat_map(|pf| pf.callsets_meta.iter().cloned())
        .collect();
    let planned = planned_from_stream(&metas);
    check_duplicate_active_sample_names(
        &engine,
        &mut meta,
        &planned,
        args.subject_id.is_some(),
        sample_map.as_ref(),
    )?;
    check_new_callsets_in_domain(
        &engine,
        sample_map.as_ref(),
        &planned,
        params.modality,
        params.partition,
        params.domain,
    )?;
    if let Some(vals) = &values {
        vals.plan(&meta.samples, &planned)?;
    }

    let dom = params.domain;
    let mut session = engine.begin_bulk_window_ingest(
        metas
            .iter()
            .map(|m| BulkCallsetMeta::from(m.as_meta_tuple()).with_domain(dom)),
        SexKaryotype::Unknown,
    )?;
    let t_stream = Instant::now();
    let totals = run_waves(
        &planned_files,
        &options,
        args,
        params,
        (&mut session, &mut engine, &mut meta),
        cap_cryptor,
        genome.as_deref(),
    )
    .await?;
    let parse_ms = (t_stream.elapsed().as_secs_f64() * 1_000.0 - totals.stream_compact_ms).max(0.0);
    let report = commit_multi_waves(
        args,
        params,
        (&mut engine, &mut meta, session),
        (&planned, sample_map.as_ref(), values.as_ref()),
        (planned_files.len(), totals, parse_ms),
        (cap_cryptor.is_some(), genome.is_some()),
    )
    .await?;
    record_seqcol(&meta, seqcol)?;
    Ok(report)
}

async fn commit_multi_waves(
    args: &IngestArgs,
    params: ResolvedIngestParams,
    (engine, meta, session): (&mut WarptileEngine, &mut StoreMeta, BulkWindowIngestSession),
    (planned, sample_map, values): (&[PlannedCallset], Option<&SampleMap>, Option<&ImportValues>),
    (files_ingested, mut totals, parse_ms): (usize, MultiWaveTotals, f64),
    (encrypted, has_reference): (bool, bool),
) -> Result<Value, CoreError> {
    totals.dedup_sites();

    let touched = stripes_of(planned.iter().map(|p| p.subject));
    let t_idx = Instant::now();
    meta.index_sites(totals.sites);
    let meta_index_ms = t_idx.elapsed().as_secs_f64() * 1_000.0;

    let t_save = Instant::now();
    if let Some(vals) = values {
        vals.plan(&meta.samples, planned)?.save(meta)?;
    }
    register_samples(engine, meta, sample_map, params.karyotype, planned)?;
    meta.import_log().add_many(engine, totals.imports)?;
    meta.save_without_sites()?;
    persist_sv_metrics(engine, meta, totals.sv_metrics, &[])?;
    prepare_sites_for_commit(&args.access, engine, meta)?;
    let report = commit_bulk_session(session, engine, params.storage_profile).await?;
    finish_sites_after_commit(&args.access, meta)?;
    let meta_save_ms = t_save.elapsed().as_secs_f64() * 1_000.0;
    refresh_summaries_for_stripes(engine, meta, Some(&touched)).await;

    let capped = if params.storage_profile.is_gt_only() {
        0
    } else {
        totals.capped_gq
    };
    emit_note_warnings(
        params.storage_profile,
        (capped, totals.conflicting, totals.unaligned, totals.from_cn),
    );
    let mut out = json!({
        "status": "ingested",
        "bulk_load": args.bulk_load,
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": encrypted,
        "files_ingested": files_ingested,
        "waves": totals.waves,
        "streaming_chunks": totals.streaming_chunks,
        "committed_seq": report.committed_seq,
        "callset_count": report.callset_count,
        "total_records": report.total_records,
        "total_ref_blocks": report.total_ref_blocks,
        "total_added_events": report.total_added_events,
        "compacted_stripes": report.compacted_stripes,
        "parse_and_compress_ms": parse_ms,
        "stream_compact_ms": totals.stream_compact_ms,
        "meta_index_ms": meta_index_ms,
        "seal_and_pack_ms": report.seal_and_pack_ms,
        "fact_and_compact_ms": report.fact_and_compact_ms,
        "upload_and_commit_ms": report.upload_and_commit_ms,
        "meta_save_ms": meta_save_ms,
        "capped_gq_calls": capped,
        "conflicting_duplicate_calls": totals.conflicting,
        "genotypes_called_from_cn": totals.from_cn,
    });
    if let Some(obj) = out.as_object_mut() {
        if totals.all_missing {
            obj.insert("all_genotypes_missing".to_owned(), Value::Bool(true));
        }
        if has_reference {
            obj.insert("left_aligned_records".to_owned(), totals.aligned.into());
            obj.insert(
                "records_not_left_aligned".to_owned(),
                totals.unaligned.into(),
            );
        }
    }
    if let Some(sv) = sample_values::settle(engine, meta)? {
        set(&mut out, "sample_values", sv);
    }
    maybe_prune_superseded(engine, args.prune_superseded, &mut out).await?;
    cleanup::after_change(engine, &args.access).await;
    Ok(out)
}

async fn run_waves(
    planned_files: &[PlannedFile],
    options: &VcfIngestOptions,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    (session, engine, meta): (
        &mut BulkWindowIngestSession,
        &mut WarptileEngine,
        &mut StoreMeta,
    ),
    cap_cryptor: Option<&dyn EnvelopeCryptor>,
    genome: Option<&ReferenceGenome>,
) -> Result<MultiWaveTotals, CoreError> {
    let spool_dir = held_capsules_spool_dir(&args.access);
    let handle = tokio::runtime::Handle::current();
    let cfg = StreamingBulkConfig {
        storage_profile: params.storage_profile,
        columnar: false,
        ..StreamingBulkConfig::default()
    };
    let collapse_hom_ref = args.collapse_hom_ref
        || args.bulk_load
        || params.storage_profile.is_locus_only()
        || matches!(params.mode, warptile_capsule::CapsuleMode::QuantizedBiobank);
    let mut totals = MultiWaveTotals::default();
    let wave_limit = wave_file_limit().max(1);
    let total_waves = planned_files.len().div_ceil(wave_limit);
    if total_waves > 1 {
        session.enable_wave_spool(Some(spool_dir.clone()));
    }

    for wave in planned_files.chunks(wave_limit) {
        let t_wave = Instant::now();
        totals.waves = totals.waves.saturating_add(1);
        let mut wave_compact_ms = 0.0_f64;
        let (wave_out, mut held) = stream_vcf_wave_bulk(
            wave,
            options,
            collapse_hom_ref,
            &mut meta.contigs,
            cap_cryptor,
            cfg,
            &spool_dir,
            |chunk| {
                let t = Instant::now();
                let res = tokio::task::block_in_place(|| {
                    handle.block_on(async {
                        session.record_counts(chunk.record_count, chunk.ref_block_count);
                        session
                            .start_window_chunk(engine, chunk.facts_by_stripe_window)
                            .await
                            .map(|_| ())
                    })
                });
                wave_compact_ms += t.elapsed().as_secs_f64() * 1_000.0;
                res
            },
        )?;
        totals.stream_compact_ms += wave_compact_ms;
        totals.streaming_chunks = totals
            .streaming_chunks
            .saturating_add(wave_out.chunks_emitted);
        sync_contig_ploidy_kinds(engine, meta);

        totals.extend_wave_notes(
            &wave_out.file_notes,
            params.partition,
            args.allow_empty_genotypes,
        )?;
        // #65.1: Use on-the-fly raw-file SHA-256 computed during single-pass wave streaming
        // (zero second cohort read!).
        if !params.storage_profile.is_locus_only() {
            upload_bulk_capsules(session, engine, &mut held, cap_cryptor).await?;
        }
        drop(held);
        let reference = genome.map(|g| g.index_digest().to_owned());
        totals.record_wave_imports(
            wave,
            wave_out.file_sha256,
            reference.as_deref(),
            args.label.as_deref(),
        );
        totals.extend_sites(wave_out.unique_sites);
        let elapsed_s = t_wave.elapsed().as_secs_f64();
        info!(
            wave = totals.waves,
            total_waves,
            files = wave.len(),
            records = wave_out.total_records,
            chunks = wave_out.chunks_emitted,
            elapsed_s,
            "completed multi-file ingest wave"
        );
        if total_waves > 1 {
            eprintln!(
                "warptile ingest: wave {}/{total_waves} complete ({} files, {} records, {} chunks, {elapsed_s:.1}s)",
                totals.waves,
                wave.len(),
                wave_out.total_records,
                wave_out.chunks_emitted
            );
        }
    }
    Ok(totals)
}

/// Directory used for temporary `HeldCapsules` spill files: honors explicit `--local-state-dir`
/// when provided, otherwise uses `$TMPDIR` / OS temp dir so network filesystems hosting `<store>`
/// are never hit by spill I/O (#63).
pub(crate) fn held_capsules_spool_dir(access: &crate::args::StoreAccessArgs) -> PathBuf {
    access
        .local_state_dir
        .clone()
        .unwrap_or_else(std::env::temp_dir)
}

fn validate_multi_input_flags(args: &IngestArgs) -> Result<(), CoreError> {
    if args.input.iter().any(|p| warptile_io::is_stdin_path(p)) {
        return Err(CoreError::Codec(
            "stdin (`-`) cannot be used with multi-file ingest; pass a single `--input -`"
                .to_owned(),
        ));
    }
    if args.keep_current || args.make_current {
        return Err(CoreError::Codec(
            "multi-file ingest cannot be combined with --keep-current or --make-current".to_owned(),
        ));
    }
    if args.dosages {
        return Err(CoreError::Codec(
            "multi-file ingest does not support --dosages".to_owned(),
        ));
    }
    if matches!(
        args.format,
        IngestFormatArg::Rgfa
            | IngestFormatArg::Gaf
            | IngestFormatArg::Bgen
            | IngestFormatArg::Pgen
    ) {
        return Err(CoreError::Codec(
            "multi-file ingest supports VCF, GVCF, and BCF input only".to_owned(),
        ));
    }
    Ok(())
}

fn parse_list_input(args: &IngestArgs) -> Result<Vec<PathBuf>, CoreError> {
    validate_multi_input_flags(args)?;
    let list_path = args.input_list.as_deref().ok_or_else(|| {
        CoreError::Codec("--input-list is required for multi-file ingest".to_owned())
    })?;
    let text = std::fs::read_to_string(list_path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", list_path.display())))?;
    let paths: Vec<PathBuf> = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(PathBuf::from)
        .collect();
    if paths.is_empty() {
        return Err(CoreError::Codec(format!(
            "input list {} contains no file paths",
            list_path.display()
        )));
    }
    if paths.iter().any(|p| warptile_io::is_stdin_path(p)) {
        return Err(CoreError::Codec(format!(
            "input list {} cannot contain stdin (`-`)",
            list_path.display()
        )));
    }
    Ok(paths)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn held_capsules_spool_dir_uses_local_state_dir_or_os_temp_dir() {
        let mut access = crate::args::StoreAccessArgs {
            store: "/mnt/cephfs/store".to_owned(),
            local_state_dir: None,
            keyring: None,
            plaintext: true,
            wait_for_writer: 600,
            shared: std::sync::Arc::default(),
        };
        assert_eq!(held_capsules_spool_dir(&access), std::env::temp_dir());
        access.local_state_dir = Some(PathBuf::from("/nvme/local_state"));
        assert_eq!(
            held_capsules_spool_dir(&access),
            PathBuf::from("/nvme/local_state")
        );
    }
}
