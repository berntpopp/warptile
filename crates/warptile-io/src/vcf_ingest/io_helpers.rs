//! Bounded header reading, `BGZF`/`BCF` detection, deduplicated sample capsule initialization,
//! and parallel `.warp` capsule finalization helpers for `vcf_ingest`.

use std::fs::File;
use std::io::Read;
use std::path::Path;

use noodles::{bcf, bgzf, vcf};
use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData, WarpCapsuleWriter};
use warptile_core::{CallsetId, CoreError, EnvelopeCryptor, GlobalSubjectId};

use super::{IngestedCallset, MAX_VCF_HEADER_BYTES, VcfIngestOptions};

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

pub(super) fn is_bgzf_bcf(path: &Path) -> Result<bool, CoreError> {
    let file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("probe bgzf {}: {e}", path.display())))?;
    let mut gz = bgzf::io::Reader::new(file);
    let mut magic = [0_u8; 3];
    let n = gz
        .read(&mut magic)
        .map_err(|e| CoreError::Storage(format!("read bgzf magic {}: {e}", path.display())))?;
    Ok(n == 3 && &magic == b"BCF")
}

pub(super) fn read_bcf_header_with_raw<R: Read>(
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

pub(super) fn init_sample_capsules(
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
    let single_base_header = if sample_names.len() > 1 {
        let (meta_prefix, chrom_9_cols) = split_header_at_chrom(raw_header);
        let first_name = sample_names.first().map_or("", String::as_str);
        if first_name.is_empty() {
            format!("{meta_prefix}{chrom_9_cols}\n")
        } else {
            format!("{meta_prefix}{chrom_9_cols}\t{first_name}\n")
        }
    } else {
        raw_header.to_owned()
    };
    let (template_sha256, base_provenance) = header_store.ingest_vcf_header(&single_base_header)?;
    if sample_names.len() > 1 {
        let extra = u64::try_from(sample_names.len().saturating_sub(1)).unwrap_or(u64::MAX);
        header_store.record_duplicate_registrations(extra);
    }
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
        let mut provenance = base_provenance.clone();
        provenance.sample_name.clone_from(&sample_name);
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

pub(super) fn finalize_capsules(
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
    if let Some(cryptor) = cryptor
        && capsules.len() > 1
    {
        let subjects: Vec<GlobalSubjectId> = capsules.iter().map(|(_, d)| d.subject).collect();
        let _ = cryptor.provision_subjects_batch(&subjects)?;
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
