//! Streaming chunked VCF Zarr v2 (`vcz`) writer with bounded slab memory and `rayon`-parallel
//! chunk compression.
//!
//! Rows are filled by all threads into a flat row-major slab of a few variant chunks, just enough to
//! give every thread some chunks to compress. A completed slab is written in parallel.

use std::fs;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use serde_json::json;
use warptile_core::CoreError;

use super::codec::{
    RootZAttrs, VCZ_SCHEMA_VERSION, ZGroupMeta, build_zarray_meta, checked_chunk_bytes,
    write_json_file,
};
use super::stream_chunks::{
    AlleleArena, write_dosage_chunk, write_genotype_chunk, write_i32_chunk, write_phased_chunk,
};
use super::writer::{create_array_dir, write_array_attrs, write_name_arrays};
use super::{VczExportOptions, VczExportReport, VczVariantRecord};

/// Variant chunks per slab at most, which bounds its memory for few samples.
const MAX_SLAB_CHUNKS: usize = 16;

/// Site of one biallelic row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VczSite<'a> {
    /// Zero-based index into the contig names.
    pub contig_index: i32,
    /// One-based `VCF` `POS`.
    pub position_1based: i32,
    /// `REF`.
    pub ref_allele: &'a str,
    /// `ALT`.
    pub alt_allele: &'a str,
}

/// Values of one variant, which have those of an earlier variant until they are set.
#[derive(Debug)]
pub struct VczRow<'a> {
    /// Allele indices, `ploidy` per sample.
    pub genotypes: &'a mut [i8],
    /// One per sample.
    pub phased: &'a mut [bool],
    /// One per sample if the store has dosages.
    pub dosages: Option<&'a mut [f32]>,
}

#[derive(Clone, Copy)]
enum SlabTask {
    Contig,
    Position,
    Genotype(usize),
    Phased(usize),
    Dosage(usize),
}

/// Rows of a slab that make a variant chunk.
#[derive(Clone, Copy)]
struct SlabChunk {
    number: usize,
    start: usize,
    rows: usize,
}

impl SlabChunk {
    /// The part of a buffer with `width` values per row.
    fn of<T>(self, buffer: &[T], width: usize) -> &[T] {
        let start = self.start.saturating_mul(width);
        let end = start.saturating_add(self.rows.saturating_mul(width));
        buffer.get(start..end).unwrap_or_default()
    }
}

/// Dosages that are not known are missing.
fn set_dosages(row: Option<&mut [f32]>, dosages: Option<&[f32]>) {
    match (row, dosages) {
        (Some(row), Some(dosages)) => row.copy_from_slice(dosages),
        (Some(row), None) => row.fill(f32::NAN),
        (None, _) => {}
    }
}

/// Streaming chunked VCF Zarr v2 (`vcz`) directory store writer.
///
/// Holds at most one slab of rows in flat contiguous buffers and compresses/writes each completed slab in parallel via `rayon`. Final `.zarray` metadata and
/// `variant_allele` chunks (whose fixed string width depends on the longest allele across the
/// store) are finalized in [`VczStreamingWriter::finish`].
pub struct VczStreamingWriter {
    dir_contig: PathBuf,
    dir_position: PathBuf,
    dir_allele: PathBuf,
    dir_genotype: PathBuf,
    dir_phased: PathBuf,
    dir_dosage: Option<PathBuf>,
    contig_count: usize,
    n_samples: usize,
    ploidy: usize,
    has_dosages: bool,
    options: VczExportOptions,
    contig_chunk_bytes: usize,
    gt_chunk_bytes: usize,
    phased_chunk_bytes: usize,
    dosage_chunk_bytes: usize,
    buf_contigs: Vec<i32>,
    buf_positions: Vec<i32>,
    /// Buffers of `slab_rows` rows, of which `filled` are in use.
    buf_gt: Vec<i8>,
    buf_phased: Vec<bool>,
    buf_dosages: Vec<f32>,
    slab_rows: usize,
    filled: usize,
    alleles: AlleleArena,
    next_variant_chunk: usize,
    total_variants: usize,
    total_chunk_bytes: u64,
}

impl VczStreamingWriter {
    /// Creates a diploid (`ploidy = 2`) streaming VCF Zarr v2 writer under `dir`, writing root
    /// `.zgroup`, `.zattrs`, and the `sample_id` array immediately.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid options or sample names containing NUL bytes, or
    /// [`CoreError::Storage`] on directory creation or file write errors.
    pub fn create(
        dir: &Path,
        contig_ids: &[String],
        sample_ids: &[String],
        has_dosages: bool,
        options: VczExportOptions,
    ) -> Result<Self, CoreError> {
        Self::create_with_ploidy(dir, contig_ids, sample_ids, 2, has_dosages, options)
    }

    /// Creates a streaming VCF Zarr v2 writer with an explicit fixed `ploidy` (`>= 1`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid options, `ploidy == 0`, or sample names containing
    /// NUL bytes, or [`CoreError::Storage`] on directory creation or file write errors.
    pub fn create_with_ploidy(
        dir: &Path,
        contig_ids: &[String],
        sample_ids: &[String],
        ploidy: usize,
        has_dosages: bool,
        options: VczExportOptions,
    ) -> Result<Self, CoreError> {
        validate_writer_options(sample_ids, ploidy, &options)?;
        let (c0, c1) = (options.chunk_variants, options.chunk_samples);
        let contig_chunk_bytes = checked_chunk_bytes(&[c0], 4)?;
        let gt_chunk_bytes = checked_chunk_bytes(&[c0, c1, ploidy], 1)?;
        let phased_chunk_bytes = checked_chunk_bytes(&[c0, c1], 1)?;
        let dosage_chunk_bytes = if has_dosages {
            checked_chunk_bytes(&[c0, c1], 4)?
        } else {
            0
        };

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

        let sample_bytes = write_name_arrays(dir, contig_ids, sample_ids, &options)?;
        let dir_contig = create_array_dir(dir, "variant_contig")?;
        let dir_position = create_array_dir(dir, "variant_position")?;
        let dir_allele = create_array_dir(dir, "variant_allele")?;
        let dir_genotype = create_array_dir(dir, "call_genotype")?;
        let dir_phased = create_array_dir(dir, "call_genotype_phased")?;
        let dir_dosage = has_dosages
            .then(|| create_array_dir(dir, "call_DS"))
            .transpose()?;

        let n_samples = sample_ids.len();
        let tasks = n_samples.div_ceil(c1).saturating_mul(3).saturating_add(2);
        let slab_chunks = rayon::current_num_threads()
            .saturating_mul(4)
            .div_ceil(tasks)
            .clamp(1, MAX_SLAB_CHUNKS);
        let slab_rows = c0.saturating_mul(slab_chunks);
        let slab_sample_cap =
            slab_rows
                .checked_mul(n_samples)
                .ok_or(CoreError::IntegerOverflow {
                    context: "VCZ streaming sample slab capacity",
                })?;
        let slab_gt_cap =
            slab_sample_cap
                .checked_mul(ploidy)
                .ok_or(CoreError::IntegerOverflow {
                    context: "VCZ streaming genotype slab capacity",
                })?;

        Ok(Self {
            dir_contig,
            dir_position,
            dir_allele,
            dir_genotype,
            dir_phased,
            dir_dosage,
            contig_count: contig_ids.len(),
            n_samples,
            ploidy,
            has_dosages,
            options,
            contig_chunk_bytes,
            gt_chunk_bytes,
            phased_chunk_bytes,
            dosage_chunk_bytes,
            buf_contigs: Vec::with_capacity(c0),
            buf_positions: Vec::with_capacity(c0),
            buf_gt: vec![0; slab_gt_cap],
            buf_phased: vec![false; slab_sample_cap],
            buf_dosages: vec![0.0; if has_dosages { slab_sample_cap } else { 0 }],
            slab_rows,
            filled: 0,
            alleles: AlleleArena::new(),
            next_variant_chunk: 0,
            total_variants: 0,
            total_chunk_bytes: sample_bytes,
        })
    }

    fn validate_row_tail(
        &self,
        phased_len: usize,
        dosages: Option<&[f32]>,
    ) -> Result<(), CoreError> {
        if phased_len != self.n_samples {
            return Err(CoreError::Codec(format!(
                "VCZ variant {} phased len {phased_len} != sample count {}",
                self.total_variants, self.n_samples
            )));
        }
        if !self.has_dosages && dosages.is_some() {
            return Err(CoreError::Codec(
                "VCZ streaming writer was created with has_dosages=false".to_owned(),
            ));
        }
        if let Some(ds) = dosages
            && ds.len() != self.n_samples
        {
            return Err(CoreError::Codec(format!(
                "VCZ variant {} dosages len {} != sample count {}",
                self.total_variants,
                ds.len(),
                self.n_samples
            )));
        }
        Ok(())
    }

    fn add_site<'a>(
        &mut self,
        contig_index: i32,
        position_1based: i32,
        alleles: impl IntoIterator<Item = &'a str>,
    ) -> Result<(), CoreError> {
        self.alleles.push_strs(alleles)?;
        self.buf_contigs.push(contig_index);
        self.buf_positions.push(position_1based);
        Ok(())
    }

    /// Fills the rows of the sites added last, which must fit into the slab.
    fn fill_rows(
        &mut self,
        fill: impl Fn(usize, VczRow<'_>) -> Result<(), CoreError> + Sync,
    ) -> Result<(), CoreError> {
        let (first, end) = (self.filled, self.buf_contigs.len());
        // Without samples there are no rows.
        let samples = self.n_samples.max(1);
        let alleles = samples.saturating_mul(self.ploidy);
        let genotypes = { self.buf_gt.chunks_mut(alleles) }.skip(first);
        let phased = { self.buf_phased.chunks_mut(samples) }.skip(first);
        let mut dosages = { self.buf_dosages.chunks_mut(samples) }.skip(first);
        let rows: Vec<VczRow<'_>> = genotypes
            .zip(phased)
            .take(end.saturating_sub(first))
            .map(|(genotypes, phased)| VczRow {
                genotypes,
                phased,
                dosages: dosages.next(),
            })
            .collect();
        rows.into_par_iter()
            .enumerate()
            .try_for_each(|(index, row)| fill(index, row))?;
        self.filled = end;
        self.total_variants = self
            .total_variants
            .saturating_add(end.saturating_sub(first));
        if self.filled >= self.slab_rows {
            self.flush_slab()?;
        }
        Ok(())
    }

    /// Appends a biallelic row per site. `fill` sets all values of the row of a site, on any thread.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on NUL bytes in alleles, [`CoreError::Storage`] when a slab
    /// cannot be written, and errors of `fill`. The writer cannot be used after an error.
    pub fn push_rows(
        &mut self,
        sites: &[VczSite<'_>],
        fill: impl Fn(usize, VczRow<'_>) -> Result<(), CoreError> + Sync,
    ) -> Result<(), CoreError> {
        let mut done = 0_usize;
        while let Some(left) = sites.get(done..).filter(|left| !left.is_empty()) {
            let room = self.slab_rows.saturating_sub(self.filled).max(1);
            let part = left.get(..room).unwrap_or(left);
            for site in part {
                let alleles = [site.ref_allele, site.alt_allele];
                self.add_site(site.contig_index, site.position_1based, alleles)?;
            }
            self.fill_rows(|index, row| fill(done.saturating_add(index), row))?;
            done = done.saturating_add(part.len());
        }
        Ok(())
    }

    /// Appends one biallelic variant row from flat row-major slices (`gt_flat` length must equal
    /// `n_samples * ploidy`, `phased` length must equal `n_samples`).
    ///
    /// Writes the buffered slab in parallel when it is full.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on slice length mismatches, NUL bytes in alleles, or dosage
    /// mismatches, or [`CoreError::Storage`] when a slab flush fails.
    #[expect(
        clippy::too_many_arguments,
        reason = "flat zero-allocation streaming variant row signature"
    )]
    pub fn push_flat_variant(
        &mut self,
        contig_index: i32,
        position_1based: i32,
        ref_allele: &str,
        alt_allele: &str,
        gt_flat: &[i8],
        phased: &[bool],
        dosages: Option<&[f32]>,
    ) -> Result<(), CoreError> {
        let expected_gt = self.n_samples.saturating_mul(self.ploidy);
        if gt_flat.len() != expected_gt {
            return Err(CoreError::Codec(format!(
                "VCZ variant {} gt_flat len {} != expected {expected_gt}",
                self.total_variants,
                gt_flat.len()
            )));
        }
        self.validate_row_tail(phased.len(), dosages)?;
        self.add_site(contig_index, position_1based, [ref_allele, alt_allele])?;
        self.fill_rows(|_, row| {
            row.genotypes.copy_from_slice(gt_flat);
            row.phased.copy_from_slice(phased);
            set_dosages(row.dosages, dosages);
            Ok(())
        })
    }

    /// Appends one [`VczVariantRecord`] (supporting multi-allelic rows and shorter haploid calls
    /// padded with the `-2` ploidy sentinel up to the writer's configured ploidy).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatches, ploidy overflow, or NUL bytes in
    /// alleles, or [`CoreError::Storage`] when a slab flush fails.
    pub fn push_record(&mut self, rec: &VczVariantRecord) -> Result<(), CoreError> {
        if rec.genotypes.len() != self.n_samples {
            return Err(CoreError::Codec(format!(
                "VCZ variant {} genotypes len {} != sample count {}",
                self.total_variants,
                rec.genotypes.len(),
                self.n_samples
            )));
        }
        self.validate_row_tail(rec.phased.len(), rec.dosages.as_deref())?;
        for gt in &rec.genotypes {
            if gt.len() > self.ploidy {
                return Err(CoreError::Codec(format!(
                    "VCZ variant {} sample genotype ploidy {} exceeds writer ploidy {}",
                    self.total_variants,
                    gt.len(),
                    self.ploidy
                )));
            }
        }
        let alleles = rec.alleles.iter().map(String::as_str);
        self.add_site(rec.contig_index, rec.position_1based, alleles)?;
        let ploidy = self.ploidy;
        self.fill_rows(|_, row| {
            for (slots, gt) in row.genotypes.chunks_mut(ploidy).zip(&rec.genotypes) {
                let padded = gt.iter().copied().chain(std::iter::repeat(-2));
                slots.iter_mut().zip(padded).for_each(|(s, g)| *s = g);
            }
            row.phased.copy_from_slice(&rec.phased);
            set_dosages(row.dosages, rec.dosages.as_deref());
            Ok(())
        })
    }

    fn flush_slab(&mut self) -> Result<(), CoreError> {
        let rows = std::mem::take(&mut self.filled);
        let c0 = self.options.chunk_variants;
        let n_s_chunks = self.n_samples.div_ceil(self.options.chunk_samples);
        let mut tasks = Vec::new();
        for start in (0..rows).step_by(c0) {
            let chunk = SlabChunk {
                number: self.next_variant_chunk,
                start,
                rows: rows.saturating_sub(start).min(c0),
            };
            self.next_variant_chunk = self.next_variant_chunk.saturating_add(1);
            tasks.push((chunk, SlabTask::Contig));
            tasks.push((chunk, SlabTask::Position));
            for cs in 0..n_s_chunks {
                tasks.push((chunk, SlabTask::Genotype(cs)));
                tasks.push((chunk, SlabTask::Phased(cs)));
                if self.has_dosages {
                    tasks.push((chunk, SlabTask::Dosage(cs)));
                }
            }
        }
        let slab_bytes = tasks
            .into_par_iter()
            .with_max_len(1)
            .map(|(chunk, task)| self.write_slab_task(chunk, task))
            .try_reduce(|| 0_u64, |a, b| Ok(a.saturating_add(b)))?;
        self.total_chunk_bytes = self.total_chunk_bytes.saturating_add(slab_bytes);
        self.buf_contigs.clear();
        self.buf_positions.clear();
        Ok(())
    }

    fn write_slab_task(&self, chunk: SlabChunk, task: SlabTask) -> Result<u64, CoreError> {
        let (cv, v_take) = (chunk.number, chunk.rows);
        match task {
            SlabTask::Contig => write_i32_chunk(
                &self.dir_contig,
                cv,
                chunk.of(&self.buf_contigs, 1),
                -1,
                self.contig_chunk_bytes,
                &self.options,
            ),
            SlabTask::Position => write_i32_chunk(
                &self.dir_position,
                cv,
                chunk.of(&self.buf_positions, 1),
                0,
                self.contig_chunk_bytes,
                &self.options,
            ),
            SlabTask::Genotype(cs) => write_genotype_chunk(
                &self.dir_genotype,
                cv,
                v_take,
                cs,
                self.n_samples,
                self.ploidy,
                self.gt_chunk_bytes,
                chunk.of(&self.buf_gt, self.n_samples.saturating_mul(self.ploidy)),
                &self.options,
            ),
            SlabTask::Phased(cs) => write_phased_chunk(
                &self.dir_phased,
                cv,
                v_take,
                cs,
                self.n_samples,
                self.phased_chunk_bytes,
                chunk.of(&self.buf_phased, self.n_samples),
                &self.options,
            ),
            SlabTask::Dosage(cs) => {
                let Some(dir_ds) = &self.dir_dosage else {
                    return Ok(0);
                };
                write_dosage_chunk(
                    dir_ds,
                    cv,
                    v_take,
                    cs,
                    self.n_samples,
                    self.dosage_chunk_bytes,
                    chunk.of(&self.buf_dosages, self.n_samples),
                    &self.options,
                )
            }
        }
    }

    fn write_final_metadata(&self) -> Result<(), CoreError> {
        let (c0, c1) = (self.options.chunk_variants, self.options.chunk_samples);
        let shuffle = self.options.byte_shuffle.then_some(4);
        let zstd = self.options.zstd_level;
        let write_meta = |dir: &Path,
                          shape: Vec<usize>,
                          chunks: Vec<usize>,
                          dtype: &str,
                          fill: serde_json::Value,
                          shuf: Option<usize>,
                          dims: &[&str],
                          br: Option<u8>|
         -> Result<(), CoreError> {
            let meta = build_zarray_meta(shape, chunks, dtype.to_owned(), fill, shuf, zstd);
            write_json_file(&dir.join(".zarray"), &meta)?;
            write_array_attrs(dir, dims, br)
        };

        write_meta(
            &self.dir_contig,
            vec![self.total_variants],
            vec![c0],
            "<i4",
            json!(-1),
            shuffle,
            &["variants"],
            None,
        )?;
        write_meta(
            &self.dir_position,
            vec![self.total_variants],
            vec![c0],
            "<i4",
            json!(0),
            shuffle,
            &["variants"],
            None,
        )?;
        write_meta(
            &self.dir_genotype,
            vec![self.total_variants, self.n_samples, self.ploidy],
            vec![c0, c1, self.ploidy],
            "|i1",
            json!(-2),
            None,
            &["variants", "samples", "ploidy"],
            None,
        )?;
        write_meta(
            &self.dir_phased,
            vec![self.total_variants, self.n_samples],
            vec![c0, c1],
            "|b1",
            json!(false),
            None,
            &["variants", "samples"],
            None,
        )?;
        if let Some(dir_ds) = &self.dir_dosage {
            write_meta(
                dir_ds,
                vec![self.total_variants, self.n_samples],
                vec![c0, c1],
                "<f4",
                json!("NaN"),
                shuffle,
                &["variants", "samples"],
                self.options.dosage_bitround_bits,
            )?;
        }
        Ok(())
    }

    /// Flushes any trailing partial variant slab, writes `variant_allele` chunks and all final
    /// `.zarray` / `.zattrs` metadata files, and returns the exact [`VczExportReport`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on compression or file write errors.
    pub fn finish(mut self) -> Result<VczExportReport, CoreError> {
        self.flush_slab()?;
        let allele_bytes = self.alleles.write_variant_allele_array(
            &self.dir_allele,
            self.total_variants,
            &self.options,
        )?;
        self.total_chunk_bytes = self.total_chunk_bytes.saturating_add(allele_bytes);
        self.write_final_metadata()?;

        Ok(VczExportReport {
            contig_count: self.contig_count,
            sample_count: self.n_samples,
            variant_count: self.total_variants,
            max_alleles: self.alleles.max_alleles,
            ploidy: self.ploidy,
            has_dosages: self.has_dosages,
            total_chunk_bytes: self.total_chunk_bytes,
        })
    }
}

fn validate_writer_options(
    sample_ids: &[String],
    ploidy: usize,
    options: &VczExportOptions,
) -> Result<(), CoreError> {
    if options.chunk_variants == 0 || options.chunk_samples == 0 {
        return Err(CoreError::Codec(
            "VCZ chunk_variants and chunk_samples must be >= 1".to_owned(),
        ));
    }
    if ploidy == 0 {
        return Err(CoreError::Codec("VCZ ploidy must be >= 1".to_owned()));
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
    Ok(())
}
