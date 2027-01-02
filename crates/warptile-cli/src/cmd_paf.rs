//! CLI handler and argument definitions for `PAF + FASTA` *de novo* assembly ingestion
//! (`warptile ingest --format paf --fasta <asm.fa> --ref-fasta <ref.fa>`).

use std::path::PathBuf;

use clap::Args;
use serde_json::json;
use warptile_capsule::{AlignmentFormat, WarpCapsuleWriter};
use warptile_catalog::{CallsetSubmission, WarptileEngine};
use warptile_core::{CoordSystemDigest, CoreError, EnvelopeCryptor, GlobalSubjectId};
use warptile_io::{DEFAULT_PAF_MIN_MAPQ, PafAssemblyOptions, ingest_paf_assembly};

use crate::args::IngestArgs;
use crate::bed_qc::apply_modality_scope_and_qc;
use crate::cmd_ingest::ResolvedIngestParams;
use crate::cmd_write::{
    finish_sites_after_commit, has_callset_of, prepare_sites_for_commit,
    refresh_summaries_after_adding, stripes_of, sync_contig_ploidy_kinds,
};
use crate::import_log::ImportedFile;
use crate::ingest_plan::{PlannedCallset, check_new_callsets, register_samples};
use crate::sample_values::ImportValues;
use crate::selection::persist_sv_metrics;
use crate::store_meta::StoreMeta;
use crate::store_open::coord_system_of;

/// Extra flags for `PAF + FASTA` *de novo* assembly ingest.
#[derive(Debug, Args)]
pub struct PafIngestArgs {
    /// Assembly query contig `FASTA` (plain or `.gz`) when `--format paf`.
    #[arg(long, visible_alias = "query-fasta", value_name = "FASTA")]
    pub fasta: Option<PathBuf>,
    /// Reference genome `FASTA` (plain or `.gz`) for `--format paf` (falls back to `--reference`).
    #[arg(long, value_name = "FASTA")]
    pub ref_fasta: Option<PathBuf>,
    /// Haplotype label recorded in `ASM_HAP` extension tags (defaults to query FASTA stem).
    #[arg(long)]
    pub haplotype: Option<String>,
    /// Optional `Flagger`/`Merqury` haploid QV BED (`contig\tstart\tend\tstate[\tqv]`) in
    /// reference or assembly contig coordinates for assembly callability bands.
    #[arg(long, value_name = "BED")]
    pub flagger_bed: Option<PathBuf>,
    /// Minimum PAF mapping quality (`MAPQ`) required for primary alignments.
    #[arg(long, default_value_t = DEFAULT_PAF_MIN_MAPQ)]
    pub paf_min_mapq: u8,
}

/// Ingests a `PAF + FASTA` assembly through [`warptile_capsule::PafGafAssemblyCapsule`].
///
/// # Errors
/// Returns [`CoreError::Codec`] if `--fasta` or `--ref-fasta`/`--reference` is omitted, or
/// propagates FASTA/PAF/BED parsing, capsule sealing, and catalog commit errors.
#[expect(
    clippy::too_many_lines,
    reason = "sequential PAF assembly ingest, capsule sealing, registration, and catalog commit"
)]
pub(crate) async fn ingest_paf_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
) -> Result<serde_json::Value, CoreError> {
    let paf_path = args.input_path()?;
    let query_fasta = args.paf.fasta.as_deref().ok_or_else(|| {
        CoreError::Codec(
            "PAF assembly ingest requires --fasta <assembly.fa> (alias --query-fasta)".to_owned(),
        )
    })?;
    let ref_fasta = args
        .paf
        .ref_fasta
        .as_deref()
        .or(args.reference.as_deref())
        .ok_or_else(|| {
            CoreError::Codec(
                "PAF assembly ingest requires --ref-fasta <ref.fa> (or --reference <ref.fa>)"
                    .to_owned(),
            )
        })?;
    let subject = GlobalSubjectId(
        args.subject_id
            .unwrap_or_else(|| crate::cmd_ingest::next_subject_id(engine)),
    );
    let haplotype = args.paf.haplotype.clone().unwrap_or_else(|| {
        query_fasta
            .file_stem()
            .and_then(|s| s.to_str())
            .filter(|s| !s.is_empty())
            .unwrap_or("hap1")
            .to_owned()
    });
    let sample_name = format!("{haplotype}_{}", subject.0);
    let opts = PafAssemblyOptions {
        haplotype: haplotype.clone(),
        sample_name: sample_name.clone(),
        coord_system: CoordSystemDigest::from_descriptor(coord_system_of(engine)),
        callset_id: params.callset_id,
        subject,
        modality: params.modality,
        mode: params.mode,
        partition: params.partition,
        format: AlignmentFormat::Paf,
        min_mapq: args.paf.paf_min_mapq,
    };

    let result = ingest_paf_assembly(
        paf_path,
        query_fasta,
        ref_fasta,
        args.paf.flagger_bed.as_deref(),
        &opts,
        &mut meta.contigs,
    )?;

    let data = result.data;
    let cap_cryptor = cryptor.filter(|_| !params.storage_profile.is_locus_only());
    let capsule_bytes = if params.storage_profile.is_locus_only() {
        Vec::new()
    } else {
        WarpCapsuleWriter::write(&data, cap_cryptor)?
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

    let planned = PlannedCallset {
        sample: sample_name.clone(),
        callset: params.callset_id,
        subject,
    };
    let is_known = has_callset_of(engine, std::iter::once(subject));
    let touched = stripes_of(std::iter::once(subject));

    let values = ImportValues::read(&args.values, meta)?;
    check_new_callsets(
        engine,
        None,
        std::slice::from_ref(&planned),
        params.modality,
        params.partition,
    )?;
    if let Some(ref vals) = values {
        vals.plan(&meta.samples, std::slice::from_ref(&planned))?
            .save(meta)?;
    }
    register_samples(
        engine,
        meta,
        None,
        params.karyotype,
        std::slice::from_ref(&planned),
    )?;
    let input = ImportedFile::new(paf_path, args.label.as_deref());
    meta.import_log()
        .add(engine, input.finish()?, std::iter::once(params.callset_id))?;
    meta.index_capsule(&data);
    meta.save_without_sites()?;

    if args.assay_scope.is_some()
        || !args.site_qc_fail.is_empty()
        || !args.resolution_pass.is_empty()
    {
        engine.flush().await?;
    }
    persist_sv_metrics(engine, meta, Vec::new(), &[])?;
    prepare_sites_for_commit(&args.access, engine, meta)?;

    let mut sub = CallsetSubmission::new(
        params.callset_id,
        subject,
        params.modality,
        params.partition,
    );
    sub.capsule_bytes = capsule_bytes;
    sub.records = data.records;
    sub.ref_blocks = data.ref_blocks;
    sub.spanning_deletions = data.spanning_deletions;

    let record_count = sub.records.len();
    let ref_block_count = sub.ref_blocks.len();
    let span_del_count = sub.spanning_deletions.len();

    let receipt = engine.ingest_callset(sub).await?;
    let snapshot = engine.flush().await?;
    finish_sites_after_commit(&args.access, meta)?;
    refresh_summaries_after_adding(engine, meta, is_known, Some(&touched)).await;

    Ok(json!({
        "status": "ingested",
        "format": "paf",
        "haplotype": haplotype,
        "sample_name": sample_name,
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": cap_cryptor.is_some(),
        "callset_id": params.callset_id.0,
        "subject_id": subject.0,
        "query_contigs": result.query_contigs,
        "ref_contigs": result.ref_contigs,
        "alignments": result.alignments,
        "skipped_secondary": result.skipped_secondary,
        "skipped_low_mapq": result.skipped_low_mapq,
        "qv_intervals": result.qv_intervals,
        "records": record_count,
        "ref_blocks": ref_block_count,
        "spanning_deletions": span_del_count,
        "added_events": receipt.added_events,
        "committed_seq": snapshot.seq.0,
    }))
}
