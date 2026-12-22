//! `noodles` `VCFv4.2`–`v4.5` / `GVCF` / `BCFv2.2` ingestion into immutable `.warp` capsules
//! and [`WarptileEngine`] submissions.

mod record;
mod sv;

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Cursor, Read};
use std::path::Path;

use noodles::{bcf, bgzf, vcf};
use warptile_capsule::{
    CallsetProvenanceDiff, CapsuleDiffer, CapsuleMode, HeaderTemplateStore, WarpCapsuleData,
    WarpCapsuleWriter,
};
use warptile_catalog::{CallsetSubmission, IngestReceipt, WarptileEngine};
use warptile_core::{
    CallabilityBand, CallsetId, CapsuleDeltaEvent, CatalogEpochId, CoordSystemDigest, CoreError,
    EnvelopeCryptor, GlobalSubjectId, LocusAnchor, ModalitySlot, PartitionKind,
    ReferenceBlockInterval,
};

use self::record::{IngestStreamState, ingest_record_buf};
use self::sv::{compute_vaf_bps, push_or_coalesce_ref_block};
use crate::contig::ContigRegistry;

/// Maximum permitted raw `VCF`/`BCF`/`BGZF` header byte length (`64 MiB`) preventing header OOM
/// bombs on untrusted streams.
pub const MAX_VCF_HEADER_BYTES: u64 = 64 * 1024 * 1024;

/// Configuration controlling `VCF`/`GVCF`/`BCF` ingestion into `.warp` capsules.
#[derive(Debug, Clone)]
pub struct VcfIngestOptions {
    /// Coordinate system digest (`seqcol` or `pggname`).
    pub coord_system: CoordSystemDigest,
    /// Starting [`CallsetId`] (multi-sample inputs increment sequentially per sample).
    pub base_callset_id: CallsetId,
    /// Starting [`GlobalSubjectId`] when `subject_overrides` lacks the sample name.
    pub base_subject_id: GlobalSubjectId,
    /// Optional explicit mapping from `VCF` sample name to [`GlobalSubjectId`].
    pub subject_overrides: BTreeMap<String, GlobalSubjectId>,
    /// Catalog epoch stamped into emitted capsules.
    pub catalog_epoch: CatalogEpochId,
    /// Sequencing/assay modality slot.
    pub modality: ModalitySlot,
    /// Capsule fidelity mode (`LosslessClinical` vs `QuantizedBiobank`).
    pub mode: CapsuleMode,
    /// Default partition (`GermlineDiploid` or `SomaticDisjoint`).
    pub partition: PartitionKind,
    /// Minimum depth threshold used to assign `CallabilityBand` on reference blocks.
    pub min_dp: u32,
}

impl Default for VcfIngestOptions {
    fn default() -> Self {
        Self {
            coord_system: CoordSystemDigest::from_descriptor("GRCh38"),
            base_callset_id: CallsetId(1),
            base_subject_id: GlobalSubjectId(1),
            subject_overrides: BTreeMap::new(),
            catalog_epoch: CatalogEpochId(0),
            modality: ModalitySlot::HiFiWgs,
            mode: CapsuleMode::LosslessClinical,
            partition: PartitionKind::GermlineDiploid,
            min_dp: 1,
        }
    }
}

/// Output produced for each sample column ingested from a `VCF`/`GVCF`/`BCF` stream.
#[derive(Debug, Clone, PartialEq)]
pub struct IngestedCallset {
    /// Original `VCF` sample column name (empty for sites-only inputs).
    pub sample_name: String,
    /// Complete in-memory `.warp` capsule data.
    pub data: WarpCapsuleData,
    /// Serialized immutable `.warp` v1 capsule bytes.
    pub capsule_bytes: Vec<u8>,
    /// SHA-256 digest of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
    /// Per-callset header provenance diff.
    pub provenance: CallsetProvenanceDiff,
}

/// Ingests a `VCFv4.2`–`v4.5` or `GVCF` text stream into one [`IngestedCallset`] per sample.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on parse, bounded header, or
/// serialization failures.
pub fn ingest_vcf_reader<R: BufRead>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_vcf_reader_inner(reader, options, false, header_store, contigs, cryptor)
}

/// Ingests a `VCFv4.2`–`v4.5` or `GVCF` stream while collapsing pure `0/0` (`ad_alt < 2 &&
/// vaf_bps < 300`, no somatic/heteroplasmy/methylation) calls directly into coalesced
/// [`ReferenceBlockInterval`]s during streaming `LosslessClinical` ingestion.
///
/// # Errors
/// Propagates [`ingest_vcf_reader`] errors.
pub fn ingest_vcf_reader_collapsing<R: BufRead>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_vcf_reader_inner(reader, options, true, header_store, contigs, cryptor)
}

fn ingest_vcf_reader_inner<R: BufRead>(
    reader: R,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    let mut vcf_reader = vcf::io::Reader::new(reader);
    let raw_header = read_bounded_header_string(
        vcf_reader.header_reader(),
        MAX_VCF_HEADER_BYTES,
        "VCF header",
    )?;
    let header: vcf::Header = raw_header
        .parse()
        .map_err(|e| CoreError::Codec(format!("VCF header parse: {e}")))?;
    contigs.register_vcf_header(&header)?;

    let mut capsules = init_sample_capsules(&raw_header, &header, options, header_store)?;
    let mut state = IngestStreamState::default();
    for result in vcf_reader.record_bufs(&header) {
        let record = result.map_err(|e| CoreError::Codec(format!("VCF record parse: {e}")))?;
        ingest_record_buf(
            &record,
            options,
            collapse_hom_ref,
            &mut state,
            contigs,
            &mut capsules,
        )?;
    }
    finalize_capsules(capsules, cryptor)
}

/// Convenience wrapper ingesting a `VCF`/`GVCF` string slice.
///
/// # Errors
/// Propagates [`ingest_vcf_reader`] errors.
pub fn ingest_vcf_str(
    text: &str,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_vcf_reader(
        Cursor::new(text.as_bytes()),
        options,
        header_store,
        contigs,
        cryptor,
    )
}

/// Convenience wrapper ingesting a `VCF`/`GVCF` string slice while collapsing pure `0/0` calls
/// into coalesced [`ReferenceBlockInterval`]s.
///
/// # Errors
/// Propagates [`ingest_vcf_reader_collapsing`] errors.
pub fn ingest_vcf_str_collapsing(
    text: &str,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_vcf_reader_collapsing(
        Cursor::new(text.as_bytes()),
        options,
        header_store,
        contigs,
        cryptor,
    )
}

/// Ingests a `BCFv2.2` (`BGZF`-compressed) stream into one [`IngestedCallset`] per sample.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on `BCF` header/record parse or
/// serialization failures.
pub fn ingest_bcf_reader<R: Read>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_bcf_reader_inner(reader, options, false, header_store, contigs, cryptor)
}

/// Ingests a `BCFv2.2` stream while collapsing pure `0/0` calls into coalesced
/// [`ReferenceBlockInterval`]s.
///
/// # Errors
/// Propagates [`ingest_bcf_reader`] errors.
pub fn ingest_bcf_reader_collapsing<R: Read>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_bcf_reader_inner(reader, options, true, header_store, contigs, cryptor)
}

fn ingest_bcf_reader_inner<R: Read>(
    reader: R,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    let mut bcf_reader = bcf::io::Reader::new(reader);
    let (raw_header, header) = read_bcf_header_with_raw(&mut bcf_reader)?;
    contigs.register_vcf_header(&header)?;

    let mut capsules = init_sample_capsules(&raw_header, &header, options, header_store)?;
    let mut state = IngestStreamState::default();
    for result in bcf_reader.record_bufs(&header) {
        let record = result.map_err(|e| CoreError::Codec(format!("BCF record parse: {e}")))?;
        ingest_record_buf(
            &record,
            options,
            collapse_hom_ref,
            &mut state,
            contigs,
            &mut capsules,
        )?;
    }
    finalize_capsules(capsules, cryptor)
}

/// Auto-detects plain `VCF`, `BGZF`-compressed `VCF` (`.vcf.gz`), or `BCFv2.2` (`.bcf`) by
/// magic bytes and path extension and ingests the file.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors or propagates reader errors.
pub fn ingest_vcf_or_bcf_path(
    path: &Path,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_path_inner(path, options, false, header_store, contigs, cryptor)
}

/// Auto-detects `VCF`, `.vcf.gz`, or `.bcf` and ingests while collapsing pure `0/0` calls into
/// coalesced [`ReferenceBlockInterval`]s.
///
/// # Errors
/// Propagates [`ingest_vcf_or_bcf_path`] errors.
pub fn ingest_vcf_or_bcf_path_collapsing(
    path: &Path,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_path_inner(path, options, true, header_store, contigs, cryptor)
}

fn ingest_path_inner(
    path: &Path,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    let mut probe = [0_u8; 4];
    let mut f = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let n = f
        .read(&mut probe)
        .map_err(|e| CoreError::Storage(format!("probe {}: {e}", path.display())))?;
    let is_gzip = n >= 2 && probe.first() == Some(&0x1f) && probe.get(1) == Some(&0x8b);
    let ext_is_bcf = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("bcf"));

    let file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("reopen {}: {e}", path.display())))?;
    if ext_is_bcf || (is_gzip && is_bgzf_bcf(path)?) {
        ingest_bcf_reader_inner(
            file,
            options,
            collapse_hom_ref,
            header_store,
            contigs,
            cryptor,
        )
    } else if is_gzip {
        let gz = BufReader::new(bgzf::io::Reader::new(file));
        ingest_vcf_reader_inner(
            gz,
            options,
            collapse_hom_ref,
            header_store,
            contigs,
            cryptor,
        )
    } else {
        ingest_vcf_reader_inner(
            BufReader::new(file),
            options,
            collapse_hom_ref,
            header_store,
            contigs,
            cryptor,
        )
    }
}

/// Collapses pure `0/0` (`ad_alt < 2 && vaf_bps < 300`, germline diploid, no somatic VAF,
/// heteroplasmy, or methylation) [`warptile_core::CapsuleVariantRecord`]s in `data` into coalesced
/// [`ReferenceBlockInterval`]s, returning the number of variant records collapsed.
pub fn collapse_hom_ref_blocks(data: &mut WarpCapsuleData, min_dp: u32) -> usize {
    let mut kept = Vec::with_capacity(data.records.len());
    let mut collapsed = 0_usize;
    let mut new_blocks = Vec::new();
    for rec in data.records.drain(..) {
        let LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        } = rec.anchor
        else {
            kept.push(rec);
            continue;
        };
        let ad_alt = rec.alt_depth.unwrap_or(0);
        let vaf_bps = compute_vaf_bps(ad_alt, rec.dp);
        let eligible = rec.gt.is_hom_ref()
            && rec.partition == PartitionKind::GermlineDiploid
            && rec.somatic_vaf.is_none()
            && rec.heteroplasmy.is_none()
            && rec.m5mc.is_none()
            && rec.m5hmc.is_none()
            && ad_alt < 2
            && vaf_bps < 300;
        if eligible {
            collapsed = collapsed.saturating_add(1);
            let band = CallabilityBand::from_gq_dp(rec.gq, rec.dp, min_dp);
            push_or_coalesce_ref_block(
                &mut new_blocks,
                ReferenceBlockInterval {
                    contig,
                    start_0based: pos_0based,
                    end_0based_excl: pos_0based.saturating_add(ref_len.max(1)),
                    band,
                    min_dp: rec.dp,
                    min_gq: rec.gq,
                },
                true,
            );
        } else {
            kept.push(rec);
        }
    }
    data.records = kept;
    if !new_blocks.is_empty() {
        let mut all_blocks = std::mem::take(&mut data.ref_blocks);
        all_blocks.extend(new_blocks);
        all_blocks.sort_by_key(|b| (b.contig, b.start_0based, b.end_0based_excl));
        let mut merged = Vec::with_capacity(all_blocks.len());
        for b in all_blocks {
            push_or_coalesce_ref_block(&mut merged, b, true);
        }
        data.ref_blocks = merged;
    }
    collapsed
}

/// Converts a [`WarpCapsuleData`] into sorted `+1` insertion [`CapsuleDeltaEvent`]s.
///
/// # Errors
/// Propagates [`CapsuleDiffer::diff_insert`] errors.
pub fn capsule_to_insert_deltas(
    data: &WarpCapsuleData,
) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
    CapsuleDiffer::diff_insert(data)
}

/// Converts two capsule versions (`v1 -> v2`) into minimal symmetric-diff [`CapsuleDeltaEvent`]s.
///
/// # Errors
/// Propagates [`CapsuleDiffer::diff_replace`] errors.
pub fn capsule_to_replace_deltas(
    v1: &WarpCapsuleData,
    v2: &WarpCapsuleData,
) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
    CapsuleDiffer::diff_replace(v1, v2)
}

/// Converts a retired [`WarpCapsuleData`] into sorted `-1` retraction [`CapsuleDeltaEvent`]s.
///
/// # Errors
/// Propagates [`CapsuleDiffer::diff_delete`] errors.
pub fn capsule_to_delete_deltas(v1: &WarpCapsuleData) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
    CapsuleDiffer::diff_delete(v1)
}

/// Converts an [`IngestedCallset`] into a [`CallsetSubmission`] for [`WarptileEngine`].
#[must_use]
pub fn to_callset_submission(ingested: &IngestedCallset) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(
        ingested.data.callset_id,
        ingested.data.subject,
        ingested.data.modality,
        ingested.data.partition,
    );
    sub.header_template_sha256 = Some(ingested.header_template_sha256);
    sub.capsule_bytes.clone_from(&ingested.capsule_bytes);
    sub.records.clone_from(&ingested.data.records);
    sub.ref_blocks.clone_from(&ingested.data.ref_blocks);
    sub.spanning_deletions
        .clone_from(&ingested.data.spanning_deletions);
    sub.witnesses.clone_from(&ingested.data.witnesses);
    sub
}

/// Ingests every [`IngestedCallset`] into `engine`, returning one [`IngestReceipt`] per callset.
///
/// # Errors
/// Propagates [`WarptileEngine::ingest_callset`] errors.
pub async fn ingest_into_engine(
    engine: &mut WarptileEngine,
    ingested: &[IngestedCallset],
) -> Result<Vec<IngestReceipt>, CoreError> {
    let mut receipts = Vec::with_capacity(ingested.len());
    for callset in ingested {
        let receipt = engine
            .ingest_callset(to_callset_submission(callset))
            .await?;
        receipts.push(receipt);
    }
    Ok(receipts)
}

pub(crate) fn read_bounded_header_string<R: Read>(
    reader: R,
    max_bytes: u64,
    context: &str,
) -> Result<String, CoreError> {
    let limit = max_bytes.saturating_add(1);
    let mut buf = Vec::new();
    reader
        .take(limit)
        .read_to_end(&mut buf)
        .map_err(|e| CoreError::Storage(format!("{context} read: {e}")))?;
    if u64::try_from(buf.len()).unwrap_or(u64::MAX) > max_bytes {
        return Err(CoreError::Codec(format!(
            "{context} exceeds maximum permitted length ({max_bytes} bytes)"
        )));
    }
    String::from_utf8(buf).map_err(|e| CoreError::Codec(format!("{context} invalid UTF-8: {e}")))
}

fn is_bgzf_bcf(path: &Path) -> Result<bool, CoreError> {
    let file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("probe bgzf {}: {e}", path.display())))?;
    let mut gz = bgzf::io::Reader::new(file);
    let mut magic = [0_u8; 3];
    let n = gz
        .read(&mut magic)
        .map_err(|e| CoreError::Storage(format!("read bgzf magic {}: {e}", path.display())))?;
    Ok(n == 3 && &magic == b"BCF")
}

fn read_bcf_header_with_raw<R: Read>(
    reader: &mut bcf::io::Reader<R>,
) -> Result<(String, vcf::Header), CoreError> {
    let mut hdr_reader = reader.header_reader();
    let magic = hdr_reader
        .read_magic_number()
        .map_err(|e| CoreError::Codec(format!("BCF magic: {e}")))?;
    if &magic != b"BCF" {
        return Err(CoreError::Codec(format!("invalid BCF magic: {magic:?}")));
    }
    let _version = hdr_reader
        .read_format_version()
        .map_err(|e| CoreError::Codec(format!("BCF version: {e}")))?;
    let mut text_reader = hdr_reader
        .raw_vcf_header_reader()
        .map_err(|e| CoreError::Codec(format!("BCF header reader: {e}")))?;
    let raw_header =
        read_bounded_header_string(&mut text_reader, MAX_VCF_HEADER_BYTES, "BCF raw header")?;
    let remaining_budget = MAX_VCF_HEADER_BYTES
        .saturating_sub(u64::try_from(raw_header.len()).unwrap_or(MAX_VCF_HEADER_BYTES));
    let mut trailer = Vec::new();
    (&mut text_reader)
        .take(remaining_budget.saturating_add(1))
        .read_to_end(&mut trailer)
        .map_err(|e| CoreError::Codec(format!("BCF header trailer: {e}")))?;
    if u64::try_from(trailer.len()).unwrap_or(u64::MAX) > remaining_budget {
        return Err(CoreError::Codec(format!(
            "BCF header + trailer exceeds maximum permitted length ({MAX_VCF_HEADER_BYTES} bytes)"
        )));
    }
    let clean = raw_header.trim_end_matches('\0').to_owned();
    let mut header: vcf::Header = clean
        .parse()
        .map_err(|e| CoreError::Codec(format!("BCF VCF header parse: {e}")))?;
    let string_maps: vcf::header::StringMaps = clean
        .parse()
        .map_err(|e| CoreError::Codec(format!("BCF string maps: {e}")))?;
    *header.string_maps_mut() = string_maps;
    Ok((clean, header))
}

fn init_sample_capsules(
    raw_header: &str,
    header: &vcf::Header,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
) -> Result<Vec<(String, WarpCapsuleData)>, CoreError> {
    let sample_names: Vec<String> = if header.sample_names().is_empty() {
        vec![String::new()]
    } else {
        header.sample_names().iter().cloned().collect()
    };
    let is_multi = sample_names.len() > 1;
    let split_once = is_multi.then(|| split_header_at_chrom(raw_header));
    let mut out = Vec::with_capacity(sample_names.len());
    for (idx, sample_name) in sample_names.into_iter().enumerate() {
        let offset = u64::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
            context: "sample index",
        })?;
        let callset_id = CallsetId(options.base_callset_id.0.saturating_add(offset));
        let subject = options
            .subject_overrides
            .get(&sample_name)
            .copied()
            .unwrap_or_else(|| GlobalSubjectId(options.base_subject_id.0.saturating_add(offset)));
        let single_header = if let Some((meta_prefix, chrom_9_cols)) = &split_once {
            let mut buf = String::with_capacity(
                meta_prefix
                    .len()
                    .saturating_add(chrom_9_cols.len())
                    .saturating_add(sample_name.len())
                    .saturating_add(2),
            );
            buf.push_str(meta_prefix);
            buf.push_str(chrom_9_cols);
            if !sample_name.is_empty() {
                buf.push('\t');
                buf.push_str(&sample_name);
            }
            buf.push('\n');
            buf
        } else {
            raw_header.to_owned()
        };
        let (template_sha256, provenance) = header_store.ingest_vcf_header(&single_header)?;
        let mut data = WarpCapsuleData::new(callset_id, subject, options.modality, options.mode);
        data.catalog_epoch = options.catalog_epoch;
        data.partition = options.partition;
        data.header_template_sha256 = template_sha256;
        data.provenance = provenance;
        out.push((sample_name, data));
    }
    Ok(out)
}

fn split_header_at_chrom(raw_header: &str) -> (String, String) {
    let mut meta_prefix = String::with_capacity(raw_header.len());
    let mut chrom_9_cols = String::new();
    for line in raw_header.lines() {
        let clean = line.trim_end_matches('\r');
        if clean.starts_with("#CHROM") {
            let fixed: Vec<&str> = clean.split('\t').take(9).collect();
            chrom_9_cols = fixed.join("\t");
            break;
        }
        meta_prefix.push_str(clean);
        meta_prefix.push('\n');
    }
    (meta_prefix, chrom_9_cols)
}

fn finalize_capsules(
    capsules: Vec<(String, WarpCapsuleData)>,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    use rayon::prelude::*;

    if capsules.len() <= 1 {
        let mut out = Vec::with_capacity(capsules.len());
        for (sample_name, data) in capsules {
            let capsule_bytes = WarpCapsuleWriter::write(&data, cryptor)?;
            let header_template_sha256 = data.header_template_sha256;
            let provenance = data.provenance.clone();
            out.push(IngestedCallset {
                sample_name,
                data,
                capsule_bytes,
                header_template_sha256,
                provenance,
            });
        }
        return Ok(out);
    }
    capsules
        .into_par_iter()
        .map(|(sample_name, data)| {
            let capsule_bytes = WarpCapsuleWriter::write(&data, cryptor)?;
            let header_template_sha256 = data.header_template_sha256;
            let provenance = data.provenance.clone();
            Ok(IngestedCallset {
                sample_name,
                data,
                capsule_bytes,
                header_template_sha256,
                provenance,
            })
        })
        .collect()
}
