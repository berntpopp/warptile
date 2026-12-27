//! Flat allele CSR arena and parallel chunk-writing helpers for [`super::VczStreamingWriter`].

use std::path::Path;

use rayon::prelude::*;
use serde_json::json;
use warptile_codec::filters::bitround_f32_slice;
use warptile_core::CoreError;

use super::VczExportOptions;
use super::codec::{build_zarray_meta, checked_chunk_bytes, write_chunk_file, write_json_file};
use super::writer::write_array_attrs;

/// Flat CSR arena storing variable-width allele strings across all streamed variants without
/// per-variant heap allocations.
pub(super) struct AlleleArena {
    bytes: Vec<u8>,
    allele_byte_ends: Vec<usize>,
    variant_allele_ends: Vec<usize>,
    pub(super) max_alleles: usize,
    pub(super) max_width: usize,
}

impl AlleleArena {
    pub(super) fn new() -> Self {
        Self {
            bytes: Vec::new(),
            allele_byte_ends: vec![0],
            variant_allele_ends: vec![0],
            max_alleles: 0,
            max_width: 0,
        }
    }

    pub(super) fn push_strs<'a, I: IntoIterator<Item = &'a str>>(
        &mut self,
        alleles: I,
    ) -> Result<(), CoreError> {
        let start_bytes = self.bytes.len();
        let start_alleles = self.allele_byte_ends.len();
        let mut count = 0_usize;
        let mut local_max_w = self.max_width;
        for allele in alleles {
            let raw = allele.as_bytes();
            if raw.contains(&0) {
                self.bytes.truncate(start_bytes);
                self.allele_byte_ends.truncate(start_alleles);
                return Err(CoreError::Codec(
                    "VCZ variant allele contains NUL byte".to_owned(),
                ));
            }
            local_max_w = local_max_w.max(raw.len());
            self.bytes.extend_from_slice(raw);
            self.allele_byte_ends.push(self.bytes.len());
            count = count.saturating_add(1);
        }
        self.max_width = local_max_w;
        self.max_alleles = self.max_alleles.max(count);
        self.variant_allele_ends
            .push(self.allele_byte_ends.len().saturating_sub(1));
        Ok(())
    }

    fn variant_allele_range(&self, variant_idx: usize) -> Option<(usize, usize)> {
        let start = self.variant_allele_ends.get(variant_idx).copied()?;
        let end = self
            .variant_allele_ends
            .get(variant_idx.saturating_add(1))
            .copied()?;
        Some((start, end))
    }

    fn allele_bytes(&self, allele_idx: usize) -> Option<&[u8]> {
        let start = self.allele_byte_ends.get(allele_idx).copied()?;
        let end = self
            .allele_byte_ends
            .get(allele_idx.saturating_add(1))
            .copied()?;
        self.bytes.get(start..end)
    }

    pub(super) fn write_variant_allele_array(
        &self,
        dir_allele: &Path,
        total_variants: usize,
        options: &VczExportOptions,
    ) -> Result<u64, CoreError> {
        let width = self.max_width.max(1);
        let max_alleles = self.max_alleles;
        let c0 = options.chunk_variants;
        let c1 = max_alleles.max(1);
        let meta = build_zarray_meta(
            vec![total_variants, max_alleles],
            vec![c0, c1],
            format!("|S{width}"),
            json!(""),
            None,
            options.zstd_level,
        );
        let chunk_bytes = checked_chunk_bytes(&meta.chunks, width)?;
        write_json_file(&dir_allele.join(".zarray"), &meta)?;
        write_array_attrs(dir_allele, &["variants", "alleles"], None)?;

        if total_variants == 0 || max_alleles == 0 {
            return Ok(0);
        }
        (0..total_variants.div_ceil(c0))
            .into_par_iter()
            .map(|cv| {
                let mut raw = vec![0_u8; chunk_bytes];
                let base = cv.saturating_mul(c0);
                let take = total_variants.saturating_sub(base).min(c0);
                for lv in 0..take {
                    let Some((a_start, a_end)) = self.variant_allele_range(base.saturating_add(lv))
                    else {
                        continue;
                    };
                    for (la, allele_idx) in (a_start..a_end).enumerate() {
                        let Some(bytes) = self.allele_bytes(allele_idx) else {
                            continue;
                        };
                        let start = lv
                            .saturating_mul(c1)
                            .saturating_add(la)
                            .saturating_mul(width);
                        let copy_len = bytes.len().min(width);
                        if let (Some(dst), Some(src)) = (
                            raw.get_mut(start..start.saturating_add(copy_len)),
                            bytes.get(..copy_len),
                        ) {
                            dst.copy_from_slice(src);
                        }
                    }
                }
                write_chunk_file(
                    &dir_allele.join(format!("{cv}.0")),
                    &raw,
                    None,
                    options.zstd_level,
                )
            })
            .try_reduce(|| 0_u64, |a, b| Ok(a.saturating_add(b)))
    }
}

pub(super) fn write_i32_chunk(
    dir: &Path,
    cv: usize,
    vals: &[i32],
    fill: i32,
    chunk_bytes: usize,
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let shuffle = options.byte_shuffle.then_some(4);
    let fill_bytes = fill.to_le_bytes();
    let mut raw = vec![0_u8; chunk_bytes];
    for slot in raw.as_chunks_mut::<4>().0 {
        *slot = fill_bytes;
    }
    for (&val, slot) in vals.iter().zip(raw.as_chunks_mut::<4>().0) {
        *slot = val.to_le_bytes();
    }
    write_chunk_file(&dir.join(cv.to_string()), &raw, shuffle, options.zstd_level)
}

#[expect(
    clippy::too_many_arguments,
    reason = "stateless parallel chunk writer borrows flat slab slice"
)]
pub(super) fn write_genotype_chunk(
    dir: &Path,
    cv: usize,
    v_take: usize,
    cs: usize,
    n_samples: usize,
    ploidy: usize,
    chunk_bytes: usize,
    buf_gt: &[i8],
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let c1 = options.chunk_samples;
    let s_base = cs.saturating_mul(c1);
    let s_take = n_samples.saturating_sub(s_base).min(c1);
    let fill_byte = u8::from_le_bytes((-2_i8).to_le_bytes());
    let mut raw = vec![fill_byte; chunk_bytes];
    let src_row_stride = n_samples.saturating_mul(ploidy);
    let dst_row_stride = c1.saturating_mul(ploidy);
    let copy_len = s_take.saturating_mul(ploidy);
    let src_s_off = s_base.saturating_mul(ploidy);

    for lv in 0..v_take {
        let src_start = lv.saturating_mul(src_row_stride).saturating_add(src_s_off);
        let dst_start = lv.saturating_mul(dst_row_stride);
        if let (Some(src), Some(dst)) = (
            buf_gt.get(src_start..src_start.saturating_add(copy_len)),
            raw.get_mut(dst_start..dst_start.saturating_add(copy_len)),
        ) {
            { dst.iter_mut().zip(src) }.for_each(|(d, s)| *d = s.cast_unsigned());
        }
    }
    write_chunk_file(
        &dir.join(format!("{cv}.{cs}.0")),
        &raw,
        None,
        options.zstd_level,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "stateless parallel chunk writer borrows flat slab slice"
)]
pub(super) fn write_phased_chunk(
    dir: &Path,
    cv: usize,
    v_take: usize,
    cs: usize,
    n_samples: usize,
    chunk_bytes: usize,
    buf_phased: &[bool],
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let c1 = options.chunk_samples;
    let s_base = cs.saturating_mul(c1);
    let s_take = n_samples.saturating_sub(s_base).min(c1);
    let mut raw = vec![0_u8; chunk_bytes];

    for lv in 0..v_take {
        let src_start = lv.saturating_mul(n_samples).saturating_add(s_base);
        let dst_start = lv.saturating_mul(c1);
        if let (Some(src), Some(dst)) = (
            buf_phased.get(src_start..src_start.saturating_add(s_take)),
            raw.get_mut(dst_start..dst_start.saturating_add(s_take)),
        ) {
            { dst.iter_mut().zip(src) }.for_each(|(d, s)| *d = u8::from(*s));
        }
    }
    write_chunk_file(
        &dir.join(format!("{cv}.{cs}")),
        &raw,
        None,
        options.zstd_level,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "stateless parallel chunk writer borrows flat slab slice"
)]
pub(super) fn write_dosage_chunk(
    dir: &Path,
    cv: usize,
    v_take: usize,
    cs: usize,
    n_samples: usize,
    chunk_bytes: usize,
    buf_dosages: &[f32],
    options: &VczExportOptions,
) -> Result<u64, CoreError> {
    let (c0, c1) = (options.chunk_variants, options.chunk_samples);
    let s_base = cs.saturating_mul(c1);
    let s_take = n_samples.saturating_sub(s_base).min(c1);
    let shuffle = options.byte_shuffle.then_some(4);

    let mut floats = vec![f32::NAN; c0.saturating_mul(c1)];
    for lv in 0..v_take {
        let src_start = lv.saturating_mul(n_samples).saturating_add(s_base);
        let dst_start = lv.saturating_mul(c1);
        if let (Some(src), Some(dst)) = (
            buf_dosages.get(src_start..src_start.saturating_add(s_take)),
            floats.get_mut(dst_start..dst_start.saturating_add(s_take)),
        ) {
            dst.copy_from_slice(src);
        }
    }
    let rounded;
    let src_floats = if let Some(bits) = options.dosage_bitround_bits {
        rounded = bitround_f32_slice(&floats, bits);
        rounded.as_slice()
    } else {
        floats.as_slice()
    };
    let mut raw = vec![0_u8; chunk_bytes];
    for (val, bytes_slot) in src_floats.iter().zip(raw.as_chunks_mut::<4>().0) {
        *bytes_slot = val.to_le_bytes();
    }
    write_chunk_file(
        &dir.join(format!("{cv}.{cs}")),
        &raw,
        shuffle,
        options.zstd_level,
    )
}
