//! Spec-compliant VCF Zarr v2 (`vcz`, Czech et al. *`GigaScience`* 2025) directory store exporter
//! and OOM-hardened verification reader.
//!
//! Writes zero-lock-in Zarr v2 arrays compressed with Zstd and optional lossless lane-transposition
//! byte-shuffling ([`warptile_codec::filters::byte_shuffle`]) plus optional IEEE-754 `BitRound`
//! precision reduction ([`warptile_codec::filters::bitround_f32_slice`]) on `call_DS` dosages:
//!
//! * Root `.zgroup` (`{"zarr_format": 2}`) and `.zattrs` (`vcf_zarr_version: "0.2"`, `contig_id`).
//! * `sample_id` and `contig_id` (`|S<max_len>`, 1D UTF-8 null-padded, Zstd).
//! * `variant_contig` (`<i4`, 1D chunked, byte-shuffled + Zstd).
//! * `variant_position` (`<i4`, 1D chunked 1-based VCF `POS`, byte-shuffled + Zstd).
//! * `variant_allele` (`|S<max_len>`, 2D `[n_variants, max_alleles]` chunked, Zstd).
//! * `call_genotype` (`|i1`, 3D `[n_variants, n_samples, ploidy]` chunked; `-1` missing, `-2`
//!   ploidy sentinel, Zstd).
//! * `call_genotype_phased` (`|b1`, 2D `[n_variants, n_samples]` chunked, Zstd).
//! * Optional `call_DS` (`<f4`, 2D `[n_variants, n_samples]` chunked, optional `BitRound` +
//!   byte-shuffled + Zstd).

mod codec;
mod reader;
mod stream_chunks;
mod stream_writer;
mod writer;

use std::fs;
use std::path::Path;

use warptile_core::CoreError;

pub use self::codec::{
    VCZ_COMPRESSOR_ZSTD, VCZ_FILTER_BYTE_SHUFFLE, VCZ_MAX_CHUNK_BYTES, VCZ_MAX_META_BYTES,
    VCZ_SCHEMA_VERSION,
};
pub use self::reader::read_vcz_store;
pub use self::stream_writer::{VczRow, VczSite, VczStreamingWriter};

use self::codec::{RootZAttrs, ZGroupMeta, write_json_file};
use self::writer::{
    write_call_dosage_array, write_call_genotype_array, write_call_phased_array, write_name_arrays,
    write_variant_allele_array, write_variant_i32_array,
};

/// Maximum permitted variant count in [`read_vcz_store`] (`10_000_000`).
pub const VCZ_MAX_VARIANTS: usize = 10_000_000;
/// Maximum permitted sample count in [`read_vcz_store`] (`1_000_000`).
pub const VCZ_MAX_SAMPLES: usize = 1_000_000;
/// Maximum permitted ploidy dimension in [`read_vcz_store`] (`16`).
pub const VCZ_MAX_PLOIDY: usize = 16;
/// Maximum permitted allele count per variant in [`read_vcz_store`] (`1_024`).
pub const VCZ_MAX_ALLELES: usize = 1_024;
/// Maximum permitted fixed-string byte width in [`read_vcz_store`] (`65_536`).
pub const VCZ_MAX_STRING_WIDTH: usize = 65_536;
/// Maximum permitted total genotype/dosage cells (`variants * samples * ploidy`) in
/// [`read_vcz_store`] (`256 Mi` elements).
pub const VCZ_MAX_TOTAL_CALLS: usize = 256 * 1024 * 1024;

/// Configuration controlling VCF Zarr v2 (`vcz`) directory store export.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VczExportOptions {
    /// Number of variants per Zarr chunk (`>= 1`). Defaults to `1_000`.
    pub chunk_variants: usize,
    /// Number of samples per Zarr chunk (`>= 1`). Defaults to `1_000`.
    pub chunk_samples: usize,
    /// Zstd compression level (`1..=22`). Defaults to `3`.
    pub zstd_level: i32,
    /// Apply lossless lane-transposition byte-shuffle (`shuffle` of `numcodecs`) to multi-byte
    /// numeric arrays (`variant_contig`, `variant_position`, `call_DS`). Defaults to `true`.
    pub byte_shuffle: bool,
    /// Optional IEEE-754 mantissa `BitRound` kept bits (`1..=23`) applied to `call_DS` before
    /// encoding. Defaults to `None` (lossless `f32`).
    pub dosage_bitround_bits: Option<u8>,
}

impl Default for VczExportOptions {
    fn default() -> Self {
        Self {
            chunk_variants: 1_000,
            chunk_samples: 1_000,
            zstd_level: 3,
            byte_shuffle: true,
            dosage_bitround_bits: None,
        }
    }
}

/// One variant site row for VCF Zarr v2 export/import.
#[derive(Debug, Clone, PartialEq)]
pub struct VczVariantRecord {
    /// Zero-based index into `contig_ids`.
    pub contig_index: i32,
    /// One-based VCF `POS`.
    pub position_1based: i32,
    /// Allele strings (`[REF, ALT1, ALT2, ...]`).
    pub alleles: Vec<String>,
    /// Per-sample allele indices (`[n_samples][ploidy]`); `-1` = missing, `-2` = ploidy sentinel.
    pub genotypes: Vec<Vec<i8>>,
    /// Per-sample phasing flags (`[n_samples]`).
    pub phased: Vec<bool>,
    /// Optional per-sample dosage (`[n_samples]`, `f32::NAN` for missing).
    pub dosages: Option<Vec<f32>>,
}

/// Summary metrics returned by [`write_vcz_store`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VczExportReport {
    /// Number of contig names recorded in root `.zattrs`.
    pub contig_count: usize,
    /// Number of samples exported.
    pub sample_count: usize,
    /// Number of variants exported.
    pub variant_count: usize,
    /// Maximum allele width (`variant_allele` axis 1).
    pub max_alleles: usize,
    /// Ploidy width (`call_genotype` axis 2).
    pub ploidy: usize,
    /// Whether optional `call_DS` array was emitted.
    pub has_dosages: bool,
    /// Total compressed chunk bytes written across all Zarr arrays.
    pub total_chunk_bytes: u64,
}

/// Complete VCF Zarr v2 dataset returned by [`read_vcz_store`].
#[derive(Debug, Clone, PartialEq)]
pub struct VczDataset {
    /// Contig names from root `.zattrs` (`contig_id`).
    pub contig_ids: Vec<String>,
    /// Sample names from `sample_id`.
    pub sample_ids: Vec<String>,
    /// Decoded variant records in store order.
    pub variants: Vec<VczVariantRecord>,
    /// Ploidy dimension of `call_genotype`.
    pub ploidy: usize,
    /// Whether optional `call_DS` was present in the store.
    pub has_dosages: bool,
}

/// Writes a spec-compliant VCF Zarr v2 (`vcz`) directory store under `dir`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on invalid options or mismatched variant/sample dimensions, or
/// [`CoreError::Storage`] on directory creation or file write errors.
pub fn write_vcz_store(
    dir: &Path,
    contig_ids: &[String],
    sample_ids: &[String],
    variants: &[VczVariantRecord],
    options: &VczExportOptions,
) -> Result<VczExportReport, CoreError> {
    validate_export_inputs(sample_ids, variants, options)?;

    fs::create_dir_all(dir)
        .map_err(|e| CoreError::Storage(format!("create VCZ dir {}: {e}", dir.display())))?;
    write_json_file(&dir.join(".zgroup"), &ZGroupMeta { zarr_format: 2 })?;
    write_json_file(
        &dir.join(".zattrs"),
        &RootZAttrs {
            vcf_zarr_version: VCZ_SCHEMA_VERSION.to_owned(),
            source: "warptile".to_owned(),
            contig_id: contig_ids.to_vec(),
        },
    )?;

    let max_alleles = variants.iter().map(|v| v.alleles.len()).max().unwrap_or(0);
    let ploidy = variants
        .iter()
        .flat_map(|v| v.genotypes.iter().map(Vec::len))
        .max()
        .unwrap_or(2)
        .max(1);
    let has_dosages = variants.iter().any(|v| v.dosages.is_some());

    let mut total_bytes = 0_u64;
    total_bytes =
        total_bytes.saturating_add(write_name_arrays(dir, contig_ids, sample_ids, options)?);
    total_bytes = total_bytes.saturating_add(write_variant_i32_array(
        dir,
        "variant_contig",
        variants,
        |v| v.contig_index,
        -1,
        options,
    )?);
    total_bytes = total_bytes.saturating_add(write_variant_i32_array(
        dir,
        "variant_position",
        variants,
        |v| v.position_1based,
        0,
        options,
    )?);
    total_bytes = total_bytes.saturating_add(write_variant_allele_array(
        dir,
        variants,
        max_alleles,
        options,
    )?);
    total_bytes = total_bytes.saturating_add(write_call_genotype_array(
        dir,
        variants,
        sample_ids.len(),
        ploidy,
        options,
    )?);
    total_bytes = total_bytes.saturating_add(write_call_phased_array(
        dir,
        variants,
        sample_ids.len(),
        options,
    )?);
    if has_dosages {
        total_bytes = total_bytes.saturating_add(write_call_dosage_array(
            dir,
            variants,
            sample_ids.len(),
            options,
        )?);
    }

    Ok(VczExportReport {
        contig_count: contig_ids.len(),
        sample_count: sample_ids.len(),
        variant_count: variants.len(),
        max_alleles,
        ploidy,
        has_dosages,
        total_chunk_bytes: total_bytes,
    })
}

fn validate_export_inputs(
    sample_ids: &[String],
    variants: &[VczVariantRecord],
    options: &VczExportOptions,
) -> Result<(), CoreError> {
    if options.chunk_variants == 0 || options.chunk_samples == 0 {
        return Err(CoreError::Codec(
            "VCZ chunk_variants and chunk_samples must be >= 1".to_owned(),
        ));
    }
    if let Some(bits) = options.dosage_bitround_bits
        && !(1..=23).contains(&bits)
    {
        return Err(CoreError::Codec(format!(
            "VCZ dosage_bitround_bits {bits} must be in 1..=23"
        )));
    }
    for s in sample_ids {
        if s.as_bytes().contains(&0) {
            return Err(CoreError::Codec(
                "VCZ sample_id must not contain NUL bytes".to_owned(),
            ));
        }
    }
    let n_samples = sample_ids.len();
    for (idx, var) in variants.iter().enumerate() {
        if var.genotypes.len() != n_samples {
            return Err(CoreError::Codec(format!(
                "VCZ variant {idx} genotypes len {} != sample count {n_samples}",
                var.genotypes.len()
            )));
        }
        if var.phased.len() != n_samples {
            return Err(CoreError::Codec(format!(
                "VCZ variant {idx} phased len {} != sample count {n_samples}",
                var.phased.len()
            )));
        }
        if let Some(ds) = &var.dosages
            && ds.len() != n_samples
        {
            return Err(CoreError::Codec(format!(
                "VCZ variant {idx} dosages len {} != sample count {n_samples}",
                ds.len()
            )));
        }
        for allele in &var.alleles {
            if allele.as_bytes().contains(&0) {
                return Err(CoreError::Codec(format!(
                    "VCZ variant {idx} allele contains NUL byte"
                )));
            }
        }
    }
    Ok(())
}
