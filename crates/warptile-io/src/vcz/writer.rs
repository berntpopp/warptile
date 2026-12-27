//! Per-array Zarr v2 chunk writers for [`crate::vcz`].

use std::fs;
use std::path::{Path, PathBuf};

use serde_json::json;
use warptile_codec::filters::bitround_f32_slice;
use warptile_core::CoreError;

use super::codec::{
    ArrayZAttrs, build_zarray_meta, checked_chunk_bytes, write_chunk_file, write_json_file,
};
use super::{VczExportOptions, VczVariantRecord};

pub(super) fn create_array_dir(root: &Path, name: &str) -> Result<PathBuf, CoreError> {
    let p = root.join(name);
    fs::create_dir_all(&p)
        .map_err(|e| CoreError::Storage(format!("create VCZ array {}: {e}", p.display())))?;
    Ok(p)
}

pub(super) fn write_array_attrs(
    array_dir: &Path,
    dims: &[&str],
    bitround_bits: Option<u8>,
) -> Result<(), CoreError> {
    write_json_file(
        &array_dir.join(".zattrs"),
        &ArrayZAttrs {
            array_dimensions: dims.iter().map(|s| (*s).to_owned()).collect(),
            warptile_bitround_keep_bits: bitround_bits,
        },
    )
}

pub(super) fn copy_fixed_str(dst: &mut [u8], text: &str) {
    let bytes = text.as_bytes();
    let len = bytes.len().min(dst.len());
    if let (Some(out), Some(src)) = (dst.get_mut(..len), bytes.get(..len)) {
        out.copy_from_slice(src);
    }
}

/// Writes `sample_id`, and `contig_id`, which other readers want as an array.
pub(super) fn write_name_arrays(
    root: &Path,
    contig_ids: &[String],
    sample_ids: &[String],
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let contigs = (contig_ids, contig_ids.len().max(1));
    let samples = (sample_ids, options.chunk_samples);
    let contigs = write_name_array(root, ("contig_id", "contigs"), contigs, options)?;
    Ok(contigs.saturating_add(write_name_array(
        root,
        ("sample_id", "samples"),
        samples,
        options,
    )?))
}

fn write_name_array(
    root: &Path,
    (array, dimension): (&str, &str),
    (names, c0): (&[String], usize),
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let dir = create_array_dir(root, array)?;
    let width = names.iter().map(String::len).max().unwrap_or(1).max(1);
    let meta = build_zarray_meta(
        vec![names.len()],
        vec![c0],
        format!("|S{width}"),
        json!(""),
        None,
        options.zstd_level,
    );
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, width)?;
    write_json_file(&dir.join(".zarray"), &meta)?;
    write_array_attrs(&dir, &[dimension], None)?;

    let mut total = 0_u64;
    let mut raw = vec![0_u8; chunk_bytes];
    for cs in 0..names.len().div_ceil(c0) {
        raw.fill(0);
        let base = cs.saturating_mul(c0);
        let take = names.len().saturating_sub(base).min(c0);
        for local in 0..take {
            if let Some(name) = names.get(base.saturating_add(local)) {
                let start = local.saturating_mul(width);
                if let Some(slot) = raw.get_mut(start..start.saturating_add(width)) {
                    copy_fixed_str(slot, name);
                }
            }
        }
        let n = write_chunk_file(&dir.join(cs.to_string()), &raw, None, options.zstd_level)?;
        total = total.saturating_add(n);
    }
    Ok(total)
}

pub(super) fn write_variant_i32_array<F: Fn(&VczVariantRecord) -> i32>(
    root: &Path,
    name: &str,
    variants: &[VczVariantRecord],
    extract: F,
    fill: i32,
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let dir = create_array_dir(root, name)?;
    let c0 = options.chunk_variants;
    let shuffle = options.byte_shuffle.then_some(4);
    let meta = build_zarray_meta(
        vec![variants.len()],
        vec![c0],
        "<i4".to_owned(),
        json!(fill),
        shuffle,
        options.zstd_level,
    );
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, 4)?;
    write_json_file(&dir.join(".zarray"), &meta)?;
    write_array_attrs(&dir, &["variants"], None)?;

    let fill_bytes = fill.to_le_bytes();
    let mut raw = vec![0_u8; chunk_bytes];
    let mut total = 0_u64;
    for cv in 0..variants.len().div_ceil(c0) {
        for slot in raw.as_chunks_mut::<4>().0 {
            *slot = fill_bytes;
        }
        let base = cv.saturating_mul(c0);
        let take = variants.len().saturating_sub(base).min(c0);
        for local in 0..take {
            if let Some(var) = variants.get(base.saturating_add(local)) {
                let off = local.saturating_mul(4);
                if let Some(slot) = raw.get_mut(off..off.saturating_add(4)) {
                    slot.copy_from_slice(&extract(var).to_le_bytes());
                }
            }
        }
        let n = write_chunk_file(&dir.join(cv.to_string()), &raw, shuffle, options.zstd_level)?;
        total = total.saturating_add(n);
    }
    Ok(total)
}

pub(super) fn write_variant_allele_array(
    root: &Path,
    variants: &[VczVariantRecord],
    max_alleles: usize,
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let dir = create_array_dir(root, "variant_allele")?;
    let width = variants
        .iter()
        .flat_map(|v| v.alleles.iter().map(String::len))
        .max()
        .unwrap_or(1)
        .max(1);
    let c0 = options.chunk_variants;
    let c1 = max_alleles.max(1);
    let meta = build_zarray_meta(
        vec![variants.len(), max_alleles],
        vec![c0, c1],
        format!("|S{width}"),
        json!(""),
        None,
        options.zstd_level,
    );
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, width)?;
    write_json_file(&dir.join(".zarray"), &meta)?;
    write_array_attrs(&dir, &["variants", "alleles"], None)?;

    if variants.is_empty() || max_alleles == 0 {
        return Ok(0);
    }
    let mut raw = vec![0_u8; chunk_bytes];
    let mut total = 0_u64;
    for cv in 0..variants.len().div_ceil(c0) {
        raw.fill(0);
        let base = cv.saturating_mul(c0);
        let take = variants.len().saturating_sub(base).min(c0);
        for lv in 0..take {
            if let Some(var) = variants.get(base.saturating_add(lv)) {
                for (la, allele) in var.alleles.iter().enumerate() {
                    let elem = lv.saturating_mul(c1).saturating_add(la);
                    let start = elem.saturating_mul(width);
                    if let Some(slot) = raw.get_mut(start..start.saturating_add(width)) {
                        copy_fixed_str(slot, allele);
                    }
                }
            }
        }
        let n = write_chunk_file(&dir.join(format!("{cv}.0")), &raw, None, options.zstd_level)?;
        total = total.saturating_add(n);
    }
    Ok(total)
}

pub(super) fn write_call_genotype_array(
    root: &Path,
    variants: &[VczVariantRecord],
    n_samples: usize,
    ploidy: usize,
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let dir = create_array_dir(root, "call_genotype")?;
    let c0 = options.chunk_variants;
    let c1 = options.chunk_samples;
    let c2 = ploidy.max(1);
    let meta = build_zarray_meta(
        vec![variants.len(), n_samples, ploidy],
        vec![c0, c1, c2],
        "|i1".to_owned(),
        json!(-2),
        None,
        options.zstd_level,
    );
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, 1)?;
    write_json_file(&dir.join(".zarray"), &meta)?;
    write_array_attrs(&dir, &["variants", "samples", "ploidy"], None)?;

    if variants.is_empty() || n_samples == 0 {
        return Ok(0);
    }
    let fill_byte = (-2_i8).to_le_bytes()[0];
    let mut raw = vec![fill_byte; chunk_bytes];
    let mut total = 0_u64;
    for cv in 0..variants.len().div_ceil(c0) {
        let v_base = cv.saturating_mul(c0);
        let v_take = variants.len().saturating_sub(v_base).min(c0);
        for cs in 0..n_samples.div_ceil(c1) {
            let s_base = cs.saturating_mul(c1);
            let s_take = n_samples.saturating_sub(s_base).min(c1);
            raw.fill(fill_byte);
            for lv in 0..v_take {
                let Some(var) = variants.get(v_base.saturating_add(lv)) else {
                    continue;
                };
                for ls in 0..s_take {
                    let Some(gt) = var.genotypes.get(s_base.saturating_add(ls)) else {
                        continue;
                    };
                    for (lp, &allele) in gt.iter().take(c2).enumerate() {
                        let idx = lv
                            .saturating_mul(c1)
                            .saturating_add(ls)
                            .saturating_mul(c2)
                            .saturating_add(lp);
                        if let Some(slot) = raw.get_mut(idx) {
                            *slot = allele.to_le_bytes()[0];
                        }
                    }
                }
            }
            let n = write_chunk_file(
                &dir.join(format!("{cv}.{cs}.0")),
                &raw,
                None,
                options.zstd_level,
            )?;
            total = total.saturating_add(n);
        }
    }
    Ok(total)
}

pub(super) fn write_call_phased_array(
    root: &Path,
    variants: &[VczVariantRecord],
    n_samples: usize,
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let dir = create_array_dir(root, "call_genotype_phased")?;
    let c0 = options.chunk_variants;
    let c1 = options.chunk_samples;
    let meta = build_zarray_meta(
        vec![variants.len(), n_samples],
        vec![c0, c1],
        "|b1".to_owned(),
        json!(false),
        None,
        options.zstd_level,
    );
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, 1)?;
    write_json_file(&dir.join(".zarray"), &meta)?;
    write_array_attrs(&dir, &["variants", "samples"], None)?;

    if variants.is_empty() || n_samples == 0 {
        return Ok(0);
    }
    let mut raw = vec![0_u8; chunk_bytes];
    let mut total = 0_u64;
    for cv in 0..variants.len().div_ceil(c0) {
        let v_base = cv.saturating_mul(c0);
        let v_take = variants.len().saturating_sub(v_base).min(c0);
        for cs in 0..n_samples.div_ceil(c1) {
            let s_base = cs.saturating_mul(c1);
            let s_take = n_samples.saturating_sub(s_base).min(c1);
            raw.fill(0);
            for lv in 0..v_take {
                let Some(var) = variants.get(v_base.saturating_add(lv)) else {
                    continue;
                };
                for ls in 0..s_take {
                    if let Some(&ph) = var.phased.get(s_base.saturating_add(ls)) {
                        let idx = lv.saturating_mul(c1).saturating_add(ls);
                        if let Some(slot) = raw.get_mut(idx) {
                            *slot = u8::from(ph);
                        }
                    }
                }
            }
            let n = write_chunk_file(
                &dir.join(format!("{cv}.{cs}")),
                &raw,
                None,
                options.zstd_level,
            )?;
            total = total.saturating_add(n);
        }
    }
    Ok(total)
}

pub(super) fn write_call_dosage_array(
    root: &Path,
    variants: &[VczVariantRecord],
    n_samples: usize,
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let dir = create_array_dir(root, "call_DS")?;
    let c0 = options.chunk_variants;
    let c1 = options.chunk_samples;
    let shuffle = options.byte_shuffle.then_some(4);
    let meta = build_zarray_meta(
        vec![variants.len(), n_samples],
        vec![c0, c1],
        "<f4".to_owned(),
        json!("NaN"),
        shuffle,
        options.zstd_level,
    );
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, 4)?;
    write_json_file(&dir.join(".zarray"), &meta)?;
    write_array_attrs(&dir, &["variants", "samples"], options.dosage_bitround_bits)?;

    if variants.is_empty() || n_samples == 0 {
        return Ok(0);
    }
    let chunk_elems = c0.saturating_mul(c1);
    let mut floats = vec![f32::NAN; chunk_elems];
    let mut raw = vec![0_u8; chunk_bytes];
    let mut total = 0_u64;
    for cv in 0..variants.len().div_ceil(c0) {
        let v_base = cv.saturating_mul(c0);
        let v_take = variants.len().saturating_sub(v_base).min(c0);
        for cs in 0..n_samples.div_ceil(c1) {
            let s_base = cs.saturating_mul(c1);
            let s_take = n_samples.saturating_sub(s_base).min(c1);
            floats.fill(f32::NAN);
            for lv in 0..v_take {
                let Some(var) = variants.get(v_base.saturating_add(lv)) else {
                    continue;
                };
                let Some(ds_row) = &var.dosages else {
                    continue;
                };
                for ls in 0..s_take {
                    if let Some(&val) = ds_row.get(s_base.saturating_add(ls)) {
                        let idx = lv.saturating_mul(c1).saturating_add(ls);
                        if let Some(slot) = floats.get_mut(idx) {
                            *slot = val;
                        }
                    }
                }
            }
            let rounded;
            let src_floats = if let Some(bits) = options.dosage_bitround_bits {
                rounded = bitround_f32_slice(&floats, bits);
                rounded.as_slice()
            } else {
                floats.as_slice()
            };
            for (val, bytes_slot) in src_floats.iter().zip(raw.as_chunks_mut::<4>().0) {
                *bytes_slot = val.to_le_bytes();
            }
            let n = write_chunk_file(
                &dir.join(format!("{cv}.{cs}")),
                &raw,
                shuffle,
                options.zstd_level,
            )?;
            total = total.saturating_add(n);
        }
    }
    Ok(total)
}
