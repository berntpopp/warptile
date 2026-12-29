//! Native k-way streaming multi-file `VCF`/`GVCF`/`BCF` cohort ingestion (`--input-list`).
//!
//! Opens at most [`wave_file_limit`] (default [`DEFAULT_WAVE_FILES`], aligned to `.blob` pack
//! capacity of `64`) files per wave, advancing active files in a header-ordered k-way min-window
//! sweep via `rayon`. Per-sample callability runs keep `bridge = false` because independent gVCFs
//! lack a shared site set.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;
use warptile_capsule::{CallsetProvenanceDiff, HeaderTemplateStore};
use warptile_core::{
    CallsetId, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId, StorageProfile,
};

use super::VcfIngestOptions;
use super::bulk_stream_types::{StreamedCallsetMeta, StreamingBulkConfig, WindowFactChunk};
use super::held_capsules::HeldCapsules;
use super::io_helpers::init_sample_capsules;
use super::multi_bulk_sweep::{
    FileCursor, MAX_MULTI_CHUNK_WINDOWS, MIN_MULTI_CHUNK_WINDOWS, MIN_MULTI_OPEN_RECORDS,
    SweepConfig, build_contig_rank, sweep_wave,
};
use super::notes::IngestNotes;
use super::source::VariantSource;
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;

/// Default maximum variant files held open simultaneously per wave (`64`, matches `.blob` pack).
pub const DEFAULT_WAVE_FILES: usize = 64;

/// Returns the recommended per-wave open file limit aligned to `.blob` pack capacity (`64`).
///
/// Inspects Linux `/proc/self/limits` (`Max open files` soft limit) in pure safe Rust, returning
/// `256` if the soft limit is at least `1024`, `128` if at least `512`, and
/// [`DEFAULT_WAVE_FILES`] (`64`) otherwise.
#[must_use]
pub fn wave_file_limit() -> usize {
    let soft = std::fs::read_to_string("/proc/self/limits")
        .ok()
        .and_then(|text| parse_open_files_soft_limit(&text));
    wave_limit_for_soft_fd(soft)
}

fn parse_open_files_soft_limit(limits: &str) -> Option<u64> {
    let line = limits
        .lines()
        .find(|line| line.starts_with("Max open files"))?;
    let rest = line.strip_prefix("Max open files")?.trim_start();
    let soft = rest.split_whitespace().next()?;
    if soft.eq_ignore_ascii_case("unlimited") {
        Some(u64::MAX)
    } else {
        soft.parse::<u64>().ok()
    }
}

const fn wave_limit_for_soft_fd(soft_limit: Option<u64>) -> usize {
    match soft_limit {
        Some(limit) if limit >= 1024 => 256,
        Some(limit) if limit >= 512 => 128,
        _ => DEFAULT_WAVE_FILES,
    }
}

/// Header-inspected plan for one `VCF`/`GVCF`/`BCF` file in a multi-file cohort ingest.
#[derive(Debug, Clone)]
pub struct PlannedFile {
    /// Source file path.
    pub path: PathBuf,
    /// SHA-256 digest of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
    /// Sample column names in file order (always non-empty).
    pub sample_names: Vec<String>,
    /// Assigned sequential [`CallsetId`]s matching `sample_names`.
    pub callset_ids: Vec<CallsetId>,
    /// Assigned [`GlobalSubjectId`]s matching `sample_names`.
    pub subject_ids: Vec<GlobalSubjectId>,
    /// Pre-built per-sample catalog registration metadata.
    pub callsets_meta: Vec<StreamedCallsetMeta>,
    pub(super) base_provenance: CallsetProvenanceDiff,
    pub(super) keeps_phase_sets: bool,
    pub(super) contig_order: Vec<ContigId>,
}

/// Summary produced by [`stream_vcf_wave_bulk`] for one wave of up to [`wave_file_limit`] files.
#[derive(Debug, Clone, Default)]
pub struct WaveOutput {
    /// Per-file `(path, sample_count, notes)` in wave order for post-wave checks and warnings.
    pub file_notes: Vec<(PathBuf, usize, Arc<IngestNotes>)>,
    /// Per-file lowercase hex SHA-256 computed on the fly during the single ingest pass (#65.1).
    pub file_sha256: Vec<Option<String>>,
    /// Deduplicated cohort variant sites across all files in this wave.
    pub unique_sites: Vec<CohortVariantSite>,
    /// Number of [`WindowFactChunk`] callbacks emitted during this wave.
    pub chunks_emitted: usize,
    /// Total variant records across all files and windows in this wave.
    pub total_records: usize,
    /// Total coalesced reference blocks across all files and windows in this wave.
    pub total_ref_blocks: usize,
    /// Number of unique cohort variant sites in `unique_sites`.
    pub total_site_count: usize,
}

/// Inspects every input file's header (one FD at a time), registers contigs and deduplicated
/// header templates, rejects sites-only files and duplicate or unmapped samples, and assigns
/// sequential [`CallsetId`]s and [`GlobalSubjectId`]s.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors or [`CoreError::Codec`] for sites-only files,
/// malformed headers, duplicate samples/subjects, or `--samples` mismatches.
pub fn inspect_vcf_headers(
    paths: &[PathBuf],
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
) -> Result<Vec<PlannedFile>, CoreError> {
    let mut ids = (options.base_callset_id.0, options.base_subject_id.0);
    let (mut samples, mut subjects) = (BTreeSet::new(), BTreeSet::new());
    let mut planned = Vec::with_capacity(paths.len());
    for chunk in paths.chunks(DEFAULT_WAVE_FILES) {
        let opened: Vec<(String, noodles::vcf::Header)> = chunk
            .par_iter()
            .map(|path| {
                let source = VariantSource::open_header_only(path)?;
                Ok((source.raw_header, source.header))
            })
            .collect::<Result<_, CoreError>>()?;
        for (path, (raw, hdr)) in chunk.iter().zip(opened) {
            let cur = (&mut ids, &mut samples, &mut subjects);
            planned.push(inspect_one(
                path, &raw, &hdr, options, headers, contigs, cur,
            )?);
        }
    }
    let missing: Vec<&str> = options
        .subject_overrides
        .keys()
        .map(String::as_str)
        .filter(|n| !samples.contains(*n))
        .collect();
    if !missing.is_empty() {
        let names = missing.join(", ");
        return Err(CoreError::Codec(format!(
            "--samples lists samples that are not in the input: {names}"
        )));
    }
    Ok(planned)
}

type InspectCur<'a> = (
    &'a mut (u64, u64),
    &'a mut BTreeSet<String>,
    &'a mut BTreeSet<GlobalSubjectId>,
);

fn inspect_one(
    path: &Path,
    raw_header: &str,
    vcf_header: &noodles::vcf::Header,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    (ids, seen_samples, seen_subjects): InspectCur<'_>,
) -> Result<PlannedFile, CoreError> {
    if vcf_header.sample_names().is_empty() {
        return Err(with_ctx(
            path,
            CoreError::Codec(
                "multi-file ingest requires at least one sample column (sites-only VCF/BCF is not supported)".to_owned(),
            ),
        ));
    }
    contigs.register_vcf_header(vcf_header)?;
    let contig_order: Vec<ContigId> = vcf_header
        .contigs()
        .keys()
        .filter_map(|name| contigs.id_of(name))
        .collect();
    let opts = VcfIngestOptions {
        base_callset_id: CallsetId(ids.0),
        base_subject_id: GlobalSubjectId(ids.1),
        ..options.clone()
    };
    let caps = init_sample_capsules(raw_header, vcf_header, &opts, headers)
        .map_err(|e| with_ctx(path, e))?;
    let (count, has_ov) = (caps.len(), !options.subject_overrides.is_empty());
    let mut metas = Vec::with_capacity(count);
    let (mut sha, mut prov, mut keeps_ps) = ([0_u8; 32], CallsetProvenanceDiff::default(), false);
    for (idx, (sample, d)) in caps.into_iter().enumerate() {
        if idx == 0 {
            (sha, prov, keeps_ps) = (d.header_template_sha256, d.provenance, d.keeps_phase_sets);
        }
        if !seen_samples.insert(sample.clone()) {
            return Err(with_ctx(
                path,
                CoreError::Codec(format!("duplicate sample {sample:?}")),
            ));
        }
        if has_ov && !options.subject_overrides.contains_key(&sample) {
            return Err(with_ctx(
                path,
                CoreError::Codec(format!("input sample {sample:?} has no --samples row")),
            ));
        }
        if !seen_subjects.insert(d.subject) {
            return Err(with_ctx(
                path,
                CoreError::Codec(format!(
                    "duplicate subject {} for sample {sample:?}",
                    d.subject.0
                )),
            ));
        }
        metas.push(StreamedCallsetMeta {
            sample_name: sample,
            callset_id: d.callset_id,
            subject: d.subject,
            modality: d.modality,
            partition: d.partition,
            header_template_sha256: d.header_template_sha256,
        });
    }
    let delta = u64::try_from(count).map_err(|_| CoreError::IntegerOverflow {
        context: "multi-file sample count",
    })?;
    ids.0 = ids.0.saturating_add(delta);
    if !has_ov {
        ids.1 = ids.1.saturating_add(delta);
    }
    Ok(PlannedFile {
        path: path.to_path_buf(),
        header_template_sha256: sha,
        sample_names: metas.iter().map(|m| m.sample_name.clone()).collect(),
        callset_ids: metas.iter().map(|m| m.callset_id).collect(),
        subject_ids: metas.iter().map(|m| m.subject).collect(),
        callsets_meta: metas,
        base_provenance: prov,
        keeps_phase_sets: keeps_ps,
        contig_order,
    })
}

/// Streams a wave of planned `VCF`/`GVCF`/`BCF` files in a k-way min-window sweep, invoking
/// `on_window_chunk` for each completed window slice and returning wave-level notes, deduplicated
/// sites, and [`HeldCapsules`] ready for `.blob` pack upload.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors, [`CoreError::Codec`] for malformed or unsorted
/// inputs, or any error returned by `on_window_chunk`.
#[allow(clippy::too_many_arguments)]
pub fn stream_vcf_wave_bulk<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    wave: &[PlannedFile],
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    spool_dir: &Path,
    mut on_window_chunk: F,
) -> Result<(WaveOutput, HeldCapsules), CoreError> {
    let profile = if matches!(config.storage_profile, StorageProfile::ClinicalDual) {
        options.storage_profile
    } else {
        config.storage_profile
    };
    let raw_sections = config.raw_sections_for_pack && cryptor.is_none();
    let skip_sealing = profile.is_locus_only();
    let total_samples: usize = wave.iter().map(|f| f.sample_names.len()).sum();
    if let Some(c) = cryptor
        && !skip_sealing
    {
        let subs: Vec<_> = wave
            .iter()
            .flat_map(|f| f.subject_ids.iter().copied())
            .collect();
        let _ = c.provision_subjects_batch(&subs)?;
    }
    let mut held = HeldCapsules::new(
        total_samples,
        Some(spool_dir.to_owned()),
        config.max_held_bytes,
        raw_sections,
    );
    if wave.is_empty() {
        return Ok((WaveOutput::default(), held));
    }
    let notes: Vec<Arc<IngestNotes>> = wave.iter().map(|_| Arc::default()).collect();
    let genome = options.reference.as_deref();
    let snap: &ContigRegistry = contigs;
    let mut cursors: Vec<FileCursor<'_>> = wave
        .par_iter()
        .zip(&notes)
        .map(|(pf, n)| FileCursor::open(pf, options, profile, n, genome, snap))
        .collect::<Result<_, _>>()?;
    let max_open_records = config.max_open_records.max(MIN_MULTI_OPEN_RECORDS);
    let initial_chunk_windows = u32::try_from(MIN_MULTI_OPEN_RECORDS / total_samples.max(1))
        .unwrap_or(MAX_MULTI_CHUNK_WINDOWS)
        .clamp(MIN_MULTI_CHUNK_WINDOWS, MAX_MULTI_CHUNK_WINDOWS);
    let contig_rank = build_contig_rank(wave);
    let cfg = SweepConfig {
        collapse_hom_ref,
        cryptor,
        raw_sections,
        skip_sealing,
        initial_chunk_windows,
        max_open_records,
    };
    let totals = sweep_wave(
        &mut cursors,
        &mut held,
        contigs,
        &contig_rank,
        cfg,
        &mut on_window_chunk,
    )?;
    let file_sha256: Vec<Option<String>> = cursors
        .iter_mut()
        .map(FileCursor::finish_sha256)
        .collect::<Result<_, _>>()?;
    if !skip_sealing {
        let mut all_capsules = Vec::with_capacity(total_samples);
        for c in cursors {
            all_capsules.extend(c.capsules);
        }
        held.finish(all_capsules);
    }
    let total_site_count = totals.unique_sites.len();
    let file_notes = wave
        .iter()
        .zip(notes)
        .map(|(pf, n)| (pf.path.clone(), pf.sample_names.len(), n))
        .collect();
    Ok((
        WaveOutput {
            file_notes,
            file_sha256,
            unique_sites: totals.unique_sites,
            chunks_emitted: totals.chunks_emitted,
            total_records: totals.total_records,
            total_ref_blocks: totals.total_ref_blocks,
            total_site_count,
        },
        held,
    ))
}

pub(super) fn with_ctx(path: &Path, err: CoreError) -> CoreError {
    let p = path.display();
    match err {
        CoreError::Codec(m) => CoreError::Codec(format!("{p}: {m}")),
        CoreError::Storage(m) => CoreError::Storage(format!("{p}: {m}")),
        CoreError::InvalidAllele(m) => CoreError::InvalidAllele(format!("{p}: {m}")),
        other => other,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wave_file_limit_parses_limits_and_aligns_to_pack_multiples() {
        let sample = "Limit                     Soft Limit           Hard Limit           Units     \n\
                      Max open files            1024                 524288               files     \n";
        assert_eq!(parse_open_files_soft_limit(sample), Some(1024));
        assert_eq!(wave_limit_for_soft_fd(Some(1024)), 256);
        assert_eq!(wave_limit_for_soft_fd(Some(512)), 128);
        assert_eq!(wave_limit_for_soft_fd(Some(256)), DEFAULT_WAVE_FILES);
        assert_eq!(wave_limit_for_soft_fd(None), DEFAULT_WAVE_FILES);
        let unlimited =
            "Max open files            unlimited            unlimited            files\n";
        assert_eq!(parse_open_files_soft_limit(unlimited), Some(u64::MAX));
        assert_eq!(wave_file_limit() % DEFAULT_WAVE_FILES, 0);
    }
}
