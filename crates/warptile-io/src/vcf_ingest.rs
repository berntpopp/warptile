//! `noodles` `VCFv4.2`–`v4.5` / `GVCF` / `BCFv2.2` ingestion into immutable `.warp` capsules
//! and [`WarptileEngine`] submissions.

mod record;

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
    CallsetId, CapsuleDeltaEvent, CatalogEpochId, CoordSystemDigest, CoreError, EnvelopeCryptor,
    GlobalSubjectId, ModalitySlot, PartitionKind,
};

use self::record::ingest_record_buf;
use crate::contig::ContigRegistry;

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
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on parse, header, or serialization
/// failures.
pub fn ingest_vcf_reader<R: BufRead>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    let mut vcf_reader = vcf::io::Reader::new(reader);
    let mut raw_header = String::new();
    vcf_reader
        .header_reader()
        .read_to_string(&mut raw_header)
        .map_err(|e| CoreError::Storage(format!("VCF header read: {e}")))?;
    let header: vcf::Header = raw_header
        .parse()
        .map_err(|e| CoreError::Codec(format!("VCF header parse: {e}")))?;
    contigs.register_vcf_header(&header)?;

    let mut capsules = init_sample_capsules(&raw_header, &header, options, header_store)?;
    for result in vcf_reader.record_bufs(&header) {
        let record = result.map_err(|e| CoreError::Codec(format!("VCF record parse: {e}")))?;
        ingest_record_buf(&record, options, contigs, &mut capsules)?;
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
    let mut bcf_reader = bcf::io::Reader::new(reader);
    let (raw_header, header) = read_bcf_header_with_raw(&mut bcf_reader)?;
    contigs.register_vcf_header(&header)?;

    let mut capsules = init_sample_capsules(&raw_header, &header, options, header_store)?;
    for result in bcf_reader.record_bufs(&header) {
        let record = result.map_err(|e| CoreError::Codec(format!("BCF record parse: {e}")))?;
        ingest_record_buf(&record, options, contigs, &mut capsules)?;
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
        ingest_bcf_reader(file, options, header_store, contigs, cryptor)
    } else if is_gzip {
        let gz = BufReader::new(bgzf::io::Reader::new(file));
        ingest_vcf_reader(gz, options, header_store, contigs, cryptor)
    } else {
        ingest_vcf_reader(
            BufReader::new(file),
            options,
            header_store,
            contigs,
            cryptor,
        )
    }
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
    let mut raw_header = String::new();
    text_reader
        .read_to_string(&mut raw_header)
        .map_err(|e| CoreError::Codec(format!("BCF raw header text: {e}")))?;
    text_reader
        .discard_to_end()
        .map_err(|e| CoreError::Codec(format!("BCF header trailer: {e}")))?;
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
        let single_header = if is_multi {
            rewrite_single_sample_header(raw_header, &sample_name)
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

fn rewrite_single_sample_header(raw_header: &str, sample_name: &str) -> String {
    let mut out = String::with_capacity(raw_header.len());
    for line in raw_header.lines() {
        if line.starts_with("#CHROM") {
            let fixed: Vec<&str> = line.split('\t').take(9).collect();
            out.push_str(&fixed.join("\t"));
            if !sample_name.is_empty() {
                out.push('\t');
                out.push_str(sample_name);
            }
            out.push('\n');
            break;
        }
        out.push_str(line);
        out.push('\n');
    }
    out
}

fn finalize_capsules(
    capsules: Vec<(String, WarpCapsuleData)>,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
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
    Ok(out)
}
