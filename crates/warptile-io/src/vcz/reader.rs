//! OOM-hardened Zarr v2 `vcz` directory store reader.

use std::path::Path;

use warptile_core::CoreError;

use super::codec::{
    RootZAttrs, ZArrayMeta, ZGroupMeta, checked_chunk_bytes, decode_fixed_utf8,
    parse_fixed_string_dtype, read_chunk_file, read_json_file,
};
use super::{
    VCZ_MAX_ALLELES, VCZ_MAX_PLOIDY, VCZ_MAX_SAMPLES, VCZ_MAX_STRING_WIDTH, VCZ_MAX_TOTAL_CALLS,
    VCZ_MAX_VARIANTS, VczDataset, VczVariantRecord,
};

/// Reads and validates a VCF Zarr v2 (`vcz`) directory store written by [`super::write_vcz_store`]
/// with strict metadata, shape, and decompressed chunk byte caps.
///
/// # Errors
/// Returns [`CoreError::Storage`] on missing/unreadable files or [`CoreError::Codec`] on
/// unsupported Zarr metadata, corrupt chunks, shape mismatches, or OOM-cap violations.
pub fn read_vcz_store(dir: &Path) -> Result<VczDataset, CoreError> {
    let group: ZGroupMeta = read_json_file(&dir.join(".zgroup"))?;
    if group.zarr_format != 2 {
        return Err(CoreError::Codec(format!(
            "unsupported Zarr group format {}, expected 2",
            group.zarr_format
        )));
    }
    let root_attrs: RootZAttrs = read_json_file(&dir.join(".zattrs"))?;
    if root_attrs.contig_id.len() > VCZ_MAX_VARIANTS {
        return Err(CoreError::Codec(format!(
            "VCZ contig_id count {} exceeds cap {VCZ_MAX_VARIANTS}",
            root_attrs.contig_id.len()
        )));
    }

    let sample_ids = read_1d_strings(&dir.join("sample_id"), VCZ_MAX_SAMPLES)?;
    let n_samples = sample_ids.len();

    let contigs = read_1d_i32(&dir.join("variant_contig"), VCZ_MAX_VARIANTS, -1)?;
    let n_variants = contigs.len();

    let positions = read_1d_i32(&dir.join("variant_position"), VCZ_MAX_VARIANTS, 0)?;
    if positions.len() != n_variants {
        return Err(CoreError::Codec(format!(
            "VCZ variant_position length {} != variant_contig length {n_variants}",
            positions.len()
        )));
    }

    let alleles_per_variant = read_2d_alleles(&dir.join("variant_allele"), n_variants)?;
    let (genotypes_per_variant, ploidy) =
        read_3d_genotypes(&dir.join("call_genotype"), n_variants, n_samples)?;
    let phased_per_variant =
        read_2d_bools(&dir.join("call_genotype_phased"), n_variants, n_samples)?;

    let ds_dir = dir.join("call_DS");
    let dosages_per_variant = if ds_dir.join(".zarray").is_file() {
        Some(read_2d_f32(&ds_dir, n_variants, n_samples)?)
    } else {
        None
    };
    let has_dosages = dosages_per_variant.is_some();

    let mut variants = Vec::with_capacity(n_variants);
    let mut ds_iter = dosages_per_variant.map(IntoIterator::into_iter);
    for ((((contig_index, position_1based), alleles), genotypes), phased) in contigs
        .into_iter()
        .zip(positions)
        .zip(alleles_per_variant)
        .zip(genotypes_per_variant)
        .zip(phased_per_variant)
    {
        let dosages = ds_iter.as_mut().and_then(Iterator::next);
        variants.push(VczVariantRecord {
            contig_index,
            position_1based,
            alleles,
            genotypes,
            phased,
            dosages,
        });
    }

    Ok(VczDataset {
        contig_ids: root_attrs.contig_id,
        sample_ids,
        variants,
        ploidy,
        has_dosages,
    })
}

fn read_array_meta(array_dir: &Path, expected_rank: usize) -> Result<ZArrayMeta, CoreError> {
    let meta: ZArrayMeta = read_json_file(&array_dir.join(".zarray"))?;
    if meta.zarr_format != 2 {
        return Err(CoreError::Codec(format!(
            "unsupported zarr_format {} in {}",
            meta.zarr_format,
            array_dir.display()
        )));
    }
    if meta.order != "C" {
        return Err(CoreError::Codec(format!(
            "unsupported Zarr order '{}' in {} (expected 'C')",
            meta.order,
            array_dir.display()
        )));
    }
    if meta.shape.len() != expected_rank || meta.chunks.len() != expected_rank {
        return Err(CoreError::Codec(format!(
            "VCZ array {} rank mismatch: shape={:?}, chunks={:?}, expected rank {expected_rank}",
            array_dir.display(),
            meta.shape,
            meta.chunks
        )));
    }
    Ok(meta)
}

fn dim_at(dims: &[usize], idx: usize, ctx: &str) -> Result<usize, CoreError> {
    dims.get(idx)
        .copied()
        .ok_or_else(|| CoreError::Codec(format!("missing dimension {idx} in {ctx}")))
}

fn read_1d_strings(array_dir: &Path, max_len: usize) -> Result<Vec<String>, CoreError> {
    let meta = read_array_meta(array_dir, 1)?;
    let width = parse_fixed_string_dtype(&meta.dtype, VCZ_MAX_STRING_WIDTH)?;
    let n = dim_at(&meta.shape, 0, "1D string shape")?;
    let c0 = dim_at(&meta.chunks, 0, "1D string chunks")?;
    if n > max_len {
        return Err(CoreError::Codec(format!(
            "VCZ array {} length {n} exceeds cap {max_len}",
            array_dir.display()
        )));
    }
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, width)?;
    let mut out = vec![String::new(); n];
    for chunk_idx in 0..n.div_ceil(c0) {
        let Some(raw) =
            read_chunk_file(&array_dir.join(chunk_idx.to_string()), &meta, chunk_bytes)?
        else {
            continue;
        };
        let base = chunk_idx.saturating_mul(c0);
        let take = n.saturating_sub(base).min(c0);
        for local in 0..take {
            let start = local.saturating_mul(width);
            let end = start.saturating_add(width);
            let slot = raw
                .get(start..end)
                .ok_or_else(|| CoreError::Codec("VCZ string chunk truncated".to_owned()))?;
            if let Some(dst) = out.get_mut(base.saturating_add(local)) {
                *dst = decode_fixed_utf8(slot)?;
            }
        }
    }
    Ok(out)
}

fn read_1d_i32(array_dir: &Path, max_len: usize, fill: i32) -> Result<Vec<i32>, CoreError> {
    let meta = read_array_meta(array_dir, 1)?;
    if meta.dtype != "<i4" {
        return Err(CoreError::Codec(format!(
            "expected dtype '<i4' in {}, got '{}'",
            array_dir.display(),
            meta.dtype
        )));
    }
    let n = dim_at(&meta.shape, 0, "1D i32 shape")?;
    let c0 = dim_at(&meta.chunks, 0, "1D i32 chunks")?;
    if n > max_len {
        return Err(CoreError::Codec(format!(
            "VCZ array {} length {n} exceeds cap {max_len}",
            array_dir.display()
        )));
    }
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, 4)?;
    let mut out = vec![fill; n];
    for chunk_idx in 0..n.div_ceil(c0) {
        let Some(raw) =
            read_chunk_file(&array_dir.join(chunk_idx.to_string()), &meta, chunk_bytes)?
        else {
            continue;
        };
        let base = chunk_idx.saturating_mul(c0);
        let take = n.saturating_sub(base).min(c0);
        for local in 0..take {
            let off = local.saturating_mul(4);
            let arr: [u8; 4] = raw
                .get(off..off.saturating_add(4))
                .and_then(|s| s.try_into().ok())
                .ok_or_else(|| CoreError::Codec("VCZ i32 chunk truncated".to_owned()))?;
            if let Some(dst) = out.get_mut(base.saturating_add(local)) {
                *dst = i32::from_le_bytes(arr);
            }
        }
    }
    Ok(out)
}

fn read_2d_alleles(
    array_dir: &Path,
    expected_variants: usize,
) -> Result<Vec<Vec<String>>, CoreError> {
    let meta = read_array_meta(array_dir, 2)?;
    let width = parse_fixed_string_dtype(&meta.dtype, VCZ_MAX_STRING_WIDTH)?;
    let n_var = dim_at(&meta.shape, 0, "variant_allele shape[0]")?;
    let max_alleles = dim_at(&meta.shape, 1, "variant_allele shape[1]")?;
    let c0 = dim_at(&meta.chunks, 0, "variant_allele chunks[0]")?;
    let c1 = dim_at(&meta.chunks, 1, "variant_allele chunks[1]")?;
    if n_var != expected_variants {
        return Err(CoreError::Codec(format!(
            "VCZ variant_allele rows {n_var} != expected {expected_variants}"
        )));
    }
    if max_alleles > VCZ_MAX_ALLELES {
        return Err(CoreError::Codec(format!(
            "VCZ variant_allele width {max_alleles} exceeds cap {VCZ_MAX_ALLELES}"
        )));
    }
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, width)?;
    let mut rows = vec![vec![String::new(); max_alleles]; n_var];
    for cv in 0..n_var.div_ceil(c0) {
        let v_base = cv.saturating_mul(c0);
        let v_take = n_var.saturating_sub(v_base).min(c0);
        for ca in 0..max_alleles.div_ceil(c1) {
            let a_base = ca.saturating_mul(c1);
            let a_take = max_alleles.saturating_sub(a_base).min(c1);
            let Some(raw) =
                read_chunk_file(&array_dir.join(format!("{cv}.{ca}")), &meta, chunk_bytes)?
            else {
                continue;
            };
            for lv in 0..v_take {
                for la in 0..a_take {
                    let elem = lv.saturating_mul(c1).saturating_add(la);
                    let start = elem.saturating_mul(width);
                    let slot = raw
                        .get(start..start.saturating_add(width))
                        .ok_or_else(|| CoreError::Codec("VCZ allele chunk truncated".to_owned()))?;
                    if let Some(cell) = rows
                        .get_mut(v_base.saturating_add(lv))
                        .and_then(|r| r.get_mut(a_base.saturating_add(la)))
                    {
                        *cell = decode_fixed_utf8(slot)?;
                    }
                }
            }
        }
    }
    for row in &mut rows {
        while row.last().is_some_and(String::is_empty) {
            row.pop();
        }
    }
    Ok(rows)
}

type GenotypeGrid = Vec<Vec<Vec<i8>>>;

fn read_3d_genotypes(
    array_dir: &Path,
    expected_variants: usize,
    expected_samples: usize,
) -> Result<(GenotypeGrid, usize), CoreError> {
    let meta = read_array_meta(array_dir, 3)?;
    if meta.dtype != "|i1" && meta.dtype != "i1" {
        return Err(CoreError::Codec(format!(
            "expected dtype '|i1' in {}, got '{}'",
            array_dir.display(),
            meta.dtype
        )));
    }
    let n_var = dim_at(&meta.shape, 0, "call_genotype shape[0]")?;
    let n_samp = dim_at(&meta.shape, 1, "call_genotype shape[1]")?;
    let ploidy = dim_at(&meta.shape, 2, "call_genotype shape[2]")?;
    let c0 = dim_at(&meta.chunks, 0, "call_genotype chunks[0]")?;
    let c1 = dim_at(&meta.chunks, 1, "call_genotype chunks[1]")?;
    let c2 = dim_at(&meta.chunks, 2, "call_genotype chunks[2]")?;
    if n_var != expected_variants || n_samp != expected_samples {
        return Err(CoreError::Codec(format!(
            "VCZ call_genotype shape [{n_var}, {n_samp}, {ploidy}] mismatches [{expected_variants}, {expected_samples}]"
        )));
    }
    if ploidy > VCZ_MAX_PLOIDY {
        return Err(CoreError::Codec(format!(
            "VCZ ploidy {ploidy} exceeds cap {VCZ_MAX_PLOIDY}"
        )));
    }
    let total_calls = n_var
        .checked_mul(n_samp)
        .and_then(|x| x.checked_mul(ploidy))
        .ok_or(CoreError::IntegerOverflow {
            context: "VCZ call_genotype total elements",
        })?;
    if total_calls > VCZ_MAX_TOTAL_CALLS {
        return Err(CoreError::Codec(format!(
            "VCZ call_genotype element count {total_calls} exceeds cap {VCZ_MAX_TOTAL_CALLS}"
        )));
    }
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, 1)?;
    let mut out = vec![vec![vec![-2_i8; ploidy]; n_samp]; n_var];
    for cv in 0..n_var.div_ceil(c0) {
        let v_base = cv.saturating_mul(c0);
        let v_take = n_var.saturating_sub(v_base).min(c0);
        for cs in 0..n_samp.div_ceil(c1) {
            let s_base = cs.saturating_mul(c1);
            let s_take = n_samp.saturating_sub(s_base).min(c1);
            for cp in 0..ploidy.div_ceil(c2) {
                let p_base = cp.saturating_mul(c2);
                let p_take = ploidy.saturating_sub(p_base).min(c2);
                let Some(raw) = read_chunk_file(
                    &array_dir.join(format!("{cv}.{cs}.{cp}")),
                    &meta,
                    chunk_bytes,
                )?
                else {
                    continue;
                };
                for lv in 0..v_take {
                    for ls in 0..s_take {
                        for lp in 0..p_take {
                            let idx = lv
                                .saturating_mul(c1)
                                .saturating_add(ls)
                                .saturating_mul(c2)
                                .saturating_add(lp);
                            let byte = raw.get(idx).copied().ok_or_else(|| {
                                CoreError::Codec("VCZ genotype chunk truncated".to_owned())
                            })?;
                            if let Some(cell) = out
                                .get_mut(v_base.saturating_add(lv))
                                .and_then(|v| v.get_mut(s_base.saturating_add(ls)))
                                .and_then(|s| s.get_mut(p_base.saturating_add(lp)))
                            {
                                *cell = i8::from_le_bytes([byte]);
                            }
                        }
                    }
                }
            }
        }
    }
    Ok((out, ploidy))
}

fn read_2d_bools(
    array_dir: &Path,
    expected_variants: usize,
    expected_samples: usize,
) -> Result<Vec<Vec<bool>>, CoreError> {
    let meta = read_array_meta(array_dir, 2)?;
    if meta.dtype != "|b1" && meta.dtype != "b1" {
        return Err(CoreError::Codec(format!(
            "expected dtype '|b1' in {}, got '{}'",
            array_dir.display(),
            meta.dtype
        )));
    }
    let n_var = dim_at(&meta.shape, 0, "call_genotype_phased shape[0]")?;
    let n_samp = dim_at(&meta.shape, 1, "call_genotype_phased shape[1]")?;
    let c0 = dim_at(&meta.chunks, 0, "call_genotype_phased chunks[0]")?;
    let c1 = dim_at(&meta.chunks, 1, "call_genotype_phased chunks[1]")?;
    if n_var != expected_variants || n_samp != expected_samples {
        return Err(CoreError::Codec(format!(
            "VCZ call_genotype_phased shape [{n_var}, {n_samp}] mismatches [{expected_variants}, {expected_samples}]"
        )));
    }
    let total = n_var
        .checked_mul(n_samp)
        .ok_or(CoreError::IntegerOverflow {
            context: "VCZ phased total elements",
        })?;
    if total > VCZ_MAX_TOTAL_CALLS {
        return Err(CoreError::Codec(format!(
            "VCZ call_genotype_phased count {total} exceeds cap {VCZ_MAX_TOTAL_CALLS}"
        )));
    }
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, 1)?;
    let mut out = vec![vec![false; n_samp]; n_var];
    for cv in 0..n_var.div_ceil(c0) {
        let v_base = cv.saturating_mul(c0);
        let v_take = n_var.saturating_sub(v_base).min(c0);
        for cs in 0..n_samp.div_ceil(c1) {
            let s_base = cs.saturating_mul(c1);
            let s_take = n_samp.saturating_sub(s_base).min(c1);
            let Some(raw) =
                read_chunk_file(&array_dir.join(format!("{cv}.{cs}")), &meta, chunk_bytes)?
            else {
                continue;
            };
            for lv in 0..v_take {
                for ls in 0..s_take {
                    let idx = lv.saturating_mul(c1).saturating_add(ls);
                    let byte = raw
                        .get(idx)
                        .copied()
                        .ok_or_else(|| CoreError::Codec("VCZ phased chunk truncated".to_owned()))?;
                    if let Some(cell) = out
                        .get_mut(v_base.saturating_add(lv))
                        .and_then(|v| v.get_mut(s_base.saturating_add(ls)))
                    {
                        *cell = byte != 0;
                    }
                }
            }
        }
    }
    Ok(out)
}

fn read_2d_f32(
    array_dir: &Path,
    expected_variants: usize,
    expected_samples: usize,
) -> Result<Vec<Vec<f32>>, CoreError> {
    let meta = read_array_meta(array_dir, 2)?;
    if meta.dtype != "<f4" {
        return Err(CoreError::Codec(format!(
            "expected dtype '<f4' in {}, got '{}'",
            array_dir.display(),
            meta.dtype
        )));
    }
    let n_var = dim_at(&meta.shape, 0, "call_DS shape[0]")?;
    let n_samp = dim_at(&meta.shape, 1, "call_DS shape[1]")?;
    let c0 = dim_at(&meta.chunks, 0, "call_DS chunks[0]")?;
    let c1 = dim_at(&meta.chunks, 1, "call_DS chunks[1]")?;
    if n_var != expected_variants || n_samp != expected_samples {
        return Err(CoreError::Codec(format!(
            "VCZ call_DS shape [{n_var}, {n_samp}] mismatches [{expected_variants}, {expected_samples}]"
        )));
    }
    let total = n_var
        .checked_mul(n_samp)
        .ok_or(CoreError::IntegerOverflow {
            context: "VCZ call_DS total elements",
        })?;
    if total > VCZ_MAX_TOTAL_CALLS {
        return Err(CoreError::Codec(format!(
            "VCZ call_DS count {total} exceeds cap {VCZ_MAX_TOTAL_CALLS}"
        )));
    }
    let chunk_bytes = checked_chunk_bytes(&meta.chunks, 4)?;
    let mut out = vec![vec![f32::NAN; n_samp]; n_var];
    for cv in 0..n_var.div_ceil(c0) {
        let v_base = cv.saturating_mul(c0);
        let v_take = n_var.saturating_sub(v_base).min(c0);
        for cs in 0..n_samp.div_ceil(c1) {
            let s_base = cs.saturating_mul(c1);
            let s_take = n_samp.saturating_sub(s_base).min(c1);
            let Some(raw) =
                read_chunk_file(&array_dir.join(format!("{cv}.{cs}")), &meta, chunk_bytes)?
            else {
                continue;
            };
            for lv in 0..v_take {
                for ls in 0..s_take {
                    let off = lv.saturating_mul(c1).saturating_add(ls).saturating_mul(4);
                    let arr: [u8; 4] = raw
                        .get(off..off.saturating_add(4))
                        .and_then(|s| s.try_into().ok())
                        .ok_or_else(|| {
                            CoreError::Codec("VCZ call_DS chunk truncated".to_owned())
                        })?;
                    if let Some(cell) = out
                        .get_mut(v_base.saturating_add(lv))
                        .and_then(|v| v.get_mut(s_base.saturating_add(ls)))
                    {
                        *cell = f32::from_le_bytes(arr);
                    }
                }
            }
        }
    }
    Ok(out)
}
