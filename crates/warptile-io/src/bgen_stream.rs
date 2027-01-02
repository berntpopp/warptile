//! Streaming file-backed `BGEN v1.2` (`Layout = 2`, uncompressed / `zlib` / `Zstd`, 8-bit or
//! 16-bit) ingestion directly into 64-kb columnar window chunks + sparse-residual `WDOS` dosages
//! (O(1)-window streaming genotype/dosage RAM, no `64M` call cap).

#[path = "bgen_stream_helpers.rs"]
mod helpers;
#[cfg(test)]
#[path = "bgen_stream_tests.rs"]
mod tests;

use std::fs::File;
use std::io::{BufReader, Read as _, Seek as _, SeekFrom};
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use warptile_capsule::HeaderTemplateStore;
use warptile_core::{ContigPloidyKind, CoreError, EnvelopeCryptor, SexKaryotype, VariantClass};

pub use self::helpers::{ImputedStreamStats, StreamedImputedChunk, StreamedImputedOutput};
pub(crate) use self::helpers::{
    ResolvedSampleCall, add_deletion_stars, build_coverage_positions, compute_inline_mach_r2,
    coverage_facts, coverage_runs, run_over_slice, synthetic_imputed_header, update_ploidy_run,
};

use crate::bgen::{
    BGEN_FLAG_ZLIB, BGEN_FLAG_ZSTD, BGEN_MAX_BLOCK_BYTES, BgenGenotypeProb, BgenHeader,
    decode_prob_payload, decompress_bounded, parse_header, parse_sample_block,
};
use crate::bgen_ingest::{
    best_guess_hardcall, default_sample_path, normalize_imputed_site, parse_bgen_sample_file,
    record_dosage_diff,
};
pub(crate) use crate::bgen_stream_window::ImputedWindowStream;
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_ingest::held_capsules::HeldCapsules;
use crate::vcf_ingest::{VcfIngestOptions, ploidy_exception};

/// Target decoded batch bytes per parallel BGEN read batch (`32 MiB`).
const TARGET_BATCH_BYTES: usize = 32 * 1024 * 1024;
/// Maximum variants decoded in one parallel batch.
const MAX_BATCH_VARIANTS: usize = 64;

/// Streams a `BGEN v1.2` (`Layout = 2`, uncompressed / `zlib` / `Zstd`, 8-bit or 16-bit) file
/// directly into 64-kb [`warptile_catalog::ColumnarWindow`] chunks + sparse-residual
/// [`crate::AlleleDosages`] without loading the file into RAM or enforcing a `64M` call cap.
///
/// The format does not say which allele is `REF`: it is the first one, or the last with `ref_last`.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on I/O, header, or format errors.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub fn stream_bgen_file<F: FnMut(StreamedImputedChunk) -> Result<(), CoreError>>(
    bgen_path: &Path,
    sample_path: Option<&Path>,
    ref_last: bool,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    spool_dir: Option<PathBuf>,
    mut on_chunk: F,
) -> Result<(StreamedImputedOutput, HeldCapsules), CoreError> {
    let file = File::open(bgen_path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", bgen_path.display())))?;
    let file_len = usize::try_from(
        file.metadata()
            .map_err(|e| CoreError::Storage(format!("stat {}: {e}", bgen_path.display())))?
            .len(),
    )
    .unwrap_or(usize::MAX);
    let mut reader = BufReader::with_capacity(256 * 1024, file);

    let (header, embedded_samples) = read_bgen_stream_header(&mut reader, file_len)?;
    let (sample_names, sample_karyotypes) =
        resolve_stream_bgen_samples(header, &embedded_samples, bgen_path, sample_path)?;

    let mut stream = ImputedWindowStream::new(
        &sample_names,
        sample_karyotypes,
        options,
        header_store,
        spool_dir,
        cryptor,
    )?;

    let n_samples = usize::try_from(header.n_samples).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN n_samples",
    })?;
    let per_var_bytes = n_samples.saturating_mul(24).max(1);
    let batch_size = (TARGET_BATCH_BYTES / per_var_bytes).clamp(1, MAX_BATCH_VARIANTS);
    let comp = header.compression_mode();
    let total_variants =
        usize::try_from(header.n_variants).map_err(|_| CoreError::IntegerOverflow {
            context: "BGEN n_variants",
        })?;

    let mut remaining = total_variants;
    let mut raw_batch = Vec::with_capacity(batch_size);
    while remaining > 0 {
        let take = remaining.min(batch_size);
        raw_batch.clear();
        for _ in 0..take {
            raw_batch.push(read_raw_bgen_variant(&mut reader, comp, file_len)?);
        }
        remaining = remaining.saturating_sub(take);

        let decoded: Vec<(RawBgenMeta, Vec<BgenGenotypeProb>)> = raw_batch
            .par_iter()
            .map(|raw| {
                let payload = if comp == BGEN_FLAG_ZLIB || comp == BGEN_FLAG_ZSTD {
                    decompress_bounded(&raw.payload_bytes, raw.uncompressed_len, comp)?
                } else {
                    raw.payload_bytes.clone()
                };
                let mut meta = raw.meta.clone();
                let mut calls = decode_prob_payload(&payload, header.n_samples, raw.k_alleles)?;
                if ref_last {
                    meta.alleles.reverse();
                    for call in &mut calls {
                        *call = call.with_alleles_exchanged();
                    }
                }
                Ok((meta, calls))
            })
            .collect::<Result<_, CoreError>>()?;

        for (meta, probs) in decoded {
            if meta.alleles.len() != 2 {
                return Err(CoreError::Codec(format!(
                    "BGEN variant {}:{} must be biallelic (got {} alleles)",
                    meta.chrom,
                    meta.pos_1based,
                    meta.alleles.len()
                )));
            }
            let (contig, contig_kind, norm_pos, norm_ref, norm_alt, allele) =
                normalize_imputed_site(
                    contigs,
                    options.coord_system,
                    &meta.chrom,
                    meta.pos_1based,
                    meta.alleles.first().map_or("", String::as_str),
                    meta.alleles.get(1).map_or("", String::as_str),
                    &meta.rsid,
                )?;
            let mut resolved = Vec::with_capacity(probs.len());
            let mut diffs = Vec::new();
            let mut residual_count = 0_u64;
            let (mut n_r2, mut an_r2, mut sum_d, mut sum_d2) = (0_u64, 0_u64, 0.0_f64, 0.0_f64);
            for (s_idx, &prob) in probs.iter().enumerate() {
                let (hard_dosage, ploidy) = best_guess_hardcall(prob);
                let ds_opt = prob.expected_dosage();
                let called = ds_opt.is_some();
                let ploidy_override = if called {
                    ploidy_exception(contig_kind, ploidy)?
                } else {
                    None
                };
                if let Some(ds) = ds_opt {
                    if ds.is_finite() && ploidy > 0 {
                        n_r2 = n_r2.saturating_add(1);
                        an_r2 = an_r2.saturating_add(u64::from(ploidy));
                        sum_d += ds;
                        sum_d2 = ds.mul_add(ds, sum_d2);
                    }
                    record_dosage_diff(
                        s_idx,
                        ds,
                        hard_dosage,
                        ploidy,
                        &mut residual_count,
                        &mut diffs,
                    );
                }
                resolved.push(ResolvedSampleCall {
                    called,
                    ploidy,
                    hard_dosage,
                    ploidy_override,
                });
            }
            let r2 = compute_inline_mach_r2(n_r2, an_r2, sum_d, sum_d2);
            let site = CohortVariantSite {
                contig,
                pos_0based: norm_pos,
                record_id: allele.record_id.clone(),
                ref_bases: norm_ref,
                alt_bases: norm_alt,
                allele_uid: allele.uid,
                variant_class: VariantClass::Snv,
                svlen: None,
            };
            let coalesce_ploidy_gaps =
                matches!(contig_kind, ContigPloidyKind::ChrX | ContigPloidyKind::ChrY);
            stream.push_variant(
                (site, coalesce_ploidy_gaps),
                &allele,
                &resolved,
                diffs,
                residual_count,
                r2,
                cryptor,
                &mut on_chunk,
            )?;
        }
    }

    let mut trail = [0_u8; 1];
    if reader
        .read(&mut trail)
        .map_err(|e| CoreError::Storage(format!("read BGEN EOF: {e}")))?
        != 0
    {
        return Err(CoreError::Codec(
            "BGEN file contains trailing unread bytes".to_owned(),
        ));
    }

    stream.finish(cryptor, &mut on_chunk)
}

#[derive(Clone)]
struct RawBgenMeta {
    rsid: String,
    chrom: String,
    pos_1based: u32,
    alleles: Vec<String>,
}

struct RawBgenVariant {
    meta: RawBgenMeta,
    k_alleles: u16,
    uncompressed_len: u32,
    payload_bytes: Vec<u8>,
}

fn read_bgen_stream_header(
    reader: &mut BufReader<File>,
    file_len: usize,
) -> Result<(BgenHeader, Vec<String>), CoreError> {
    let mut prefix = [0_u8; 8];
    read_exact_bgen(reader, &mut prefix)?;
    let offset = u32::from_le_bytes([prefix[0], prefix[1], prefix[2], prefix[3]]);
    let header_len = u32::from_le_bytes([prefix[4], prefix[5], prefix[6], prefix[7]]);
    if header_len < 20 || offset < header_len {
        return Err(CoreError::Codec(
            "invalid BGEN header_len or offset".to_owned(),
        ));
    }
    let total_hdr = 4_usize
        .checked_add(
            usize::try_from(header_len).map_err(|_| CoreError::IntegerOverflow {
                context: "BGEN header_len",
            })?,
        )
        .ok_or(CoreError::IntegerOverflow {
            context: "BGEN header size",
        })?;
    if total_hdr > file_len {
        return Err(CoreError::WireEof {
            needed: total_hdr,
            remaining: file_len,
        });
    }
    let mut hdr_buf = vec![0_u8; total_hdr];
    if let Some(dst) = hdr_buf.get_mut(..8) {
        dst.copy_from_slice(&prefix);
    }
    if let Some(rest) = hdr_buf.get_mut(8..) {
        read_exact_bgen(reader, rest)?;
    }
    let mut cur = warptile_core::wire::WireCursor::new(&hdr_buf);
    let header = parse_header(&mut cur, file_len)?;

    let samples = if header.has_sample_ids() {
        let mut l_si_bytes = [0_u8; 4];
        read_exact_bgen(reader, &mut l_si_bytes)?;
        let l_si = u32::from_le_bytes(l_si_bytes);
        if l_si < 8 {
            return Err(CoreError::Codec("BGEN sample block L_SI < 8".to_owned()));
        }
        let l_si_usize = usize::try_from(l_si).map_err(|_| CoreError::IntegerOverflow {
            context: "BGEN sample block length",
        })?;
        let rem_file = remaining_file_bytes(reader, file_len)?;
        if l_si_usize.saturating_sub(4) > rem_file {
            return Err(CoreError::WireEof {
                needed: l_si_usize.saturating_sub(4),
                remaining: rem_file,
            });
        }
        let mut sb = vec![0_u8; l_si_usize];
        if let Some(dst) = sb.get_mut(..4) {
            dst.copy_from_slice(&l_si_bytes);
        }
        if let Some(rest) = sb.get_mut(4..) {
            read_exact_bgen(reader, rest)?;
        }
        let mut sb_cur = warptile_core::wire::WireCursor::new(&sb);
        parse_sample_block(&mut sb_cur, header)?
    } else {
        Vec::new()
    };

    let data_start = 4_u64.saturating_add(u64::from(header.offset));
    reader
        .seek(SeekFrom::Start(data_start))
        .map_err(|e| CoreError::Storage(format!("seek BGEN data: {e}")))?;
    Ok((header, samples))
}

fn read_raw_bgen_variant(
    reader: &mut BufReader<File>,
    comp: u32,
    file_len: usize,
) -> Result<RawBgenVariant, CoreError> {
    let _variant_id = read_stream_str_u16(reader)?;
    let rsid = read_stream_str_u16(reader)?;
    let chrom = read_stream_str_u16(reader)?;
    let pos_1based = read_stream_u32(reader)?;
    let k_alleles = read_stream_u16(reader)?;
    if k_alleles < 2 {
        return Err(CoreError::Codec(
            "BGEN variant has fewer than 2 alleles".to_owned(),
        ));
    }
    let mut alleles = Vec::with_capacity(usize::from(k_alleles));
    for _ in 0..k_alleles {
        alleles.push(read_stream_str_u32(reader, file_len)?);
    }
    let c_len = read_stream_u32(reader)?;
    let (uncompressed_len, payload_len) = if comp == BGEN_FLAG_ZLIB || comp == BGEN_FLAG_ZSTD {
        if c_len < 4 {
            return Err(CoreError::Codec("BGEN compressed block C < 4".to_owned()));
        }
        let d_len = read_stream_u32(reader)?;
        if d_len > BGEN_MAX_BLOCK_BYTES {
            return Err(CoreError::Codec(
                "BGEN declared uncompressed length exceeds cap".to_owned(),
            ));
        }
        (d_len, c_len - 4)
    } else {
        if c_len > BGEN_MAX_BLOCK_BYTES {
            return Err(CoreError::Codec(
                "BGEN uncompressed block exceeds cap".to_owned(),
            ));
        }
        (c_len, c_len)
    };
    let payload_usize = usize::try_from(payload_len).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN payload length",
    })?;
    let rem_file = remaining_file_bytes(reader, file_len)?;
    if payload_usize > rem_file {
        return Err(CoreError::WireEof {
            needed: payload_usize,
            remaining: rem_file,
        });
    }
    let mut payload_bytes = vec![0_u8; payload_usize];
    read_exact_bgen(reader, &mut payload_bytes)?;
    Ok(RawBgenVariant {
        meta: RawBgenMeta {
            rsid,
            chrom,
            pos_1based,
            alleles,
        },
        k_alleles,
        uncompressed_len,
        payload_bytes,
    })
}

fn resolve_stream_bgen_samples(
    header: BgenHeader,
    embedded_samples: &[String],
    bgen_path: &Path,
    explicit_sample: Option<&Path>,
) -> Result<(Vec<String>, Vec<SexKaryotype>), CoreError> {
    let n = usize::try_from(header.n_samples).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN n_samples",
    })?;
    let companion = explicit_sample
        .map(Path::to_path_buf)
        .or_else(|| default_sample_path(bgen_path));
    if let Some(sample_file) = companion.filter(|p| p.exists()) {
        let text = std::fs::read_to_string(&sample_file)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", sample_file.display())))?;
        let parsed = parse_bgen_sample_file(&text)?;
        if parsed.len() != n {
            return Err(CoreError::Codec(format!(
                "Oxford .sample {} has {} samples, but BGEN header declares {n}",
                sample_file.display(),
                parsed.len()
            )));
        }
        let names: Vec<String> = parsed.iter().map(|s| s.id.clone()).collect();
        if !embedded_samples.is_empty() && embedded_samples != names {
            return Err(CoreError::Codec(format!(
                "Oxford .sample {} sample IDs do not match embedded BGEN sample identifiers",
                sample_file.display()
            )));
        }
        let sexes = parsed.iter().map(|s| s.karyotype).collect();
        return Ok((names, sexes));
    }
    if !embedded_samples.is_empty() {
        return Ok((embedded_samples.to_vec(), vec![SexKaryotype::Unknown; n]));
    }
    let names = (0..n).map(|i| format!("SAMPLE_{i}")).collect();
    Ok((names, vec![SexKaryotype::Unknown; n]))
}

fn read_exact_bgen(reader: &mut BufReader<File>, dst: &mut [u8]) -> Result<(), CoreError> {
    reader.read_exact(dst).map_err(|e| {
        if e.kind() == std::io::ErrorKind::UnexpectedEof {
            CoreError::WireEof {
                needed: dst.len(),
                remaining: 0,
            }
        } else {
            CoreError::Storage(format!("read BGEN: {e}"))
        }
    })
}

fn read_stream_u16(reader: &mut BufReader<File>) -> Result<u16, CoreError> {
    let mut b = [0_u8; 2];
    read_exact_bgen(reader, &mut b)?;
    Ok(u16::from_le_bytes(b))
}

fn read_stream_u32(reader: &mut BufReader<File>) -> Result<u32, CoreError> {
    let mut b = [0_u8; 4];
    read_exact_bgen(reader, &mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_stream_str_u16(reader: &mut BufReader<File>) -> Result<String, CoreError> {
    let len = usize::from(read_stream_u16(reader)?);
    let mut buf = vec![0_u8; len];
    read_exact_bgen(reader, &mut buf)?;
    String::from_utf8(buf).map_err(|e| CoreError::Codec(format!("invalid BGEN UTF-8 string: {e}")))
}

fn remaining_file_bytes(reader: &mut BufReader<File>, file_len: usize) -> Result<usize, CoreError> {
    let pos = reader
        .stream_position()
        .map_err(|e| CoreError::Storage(format!("tell BGEN: {e}")))?;
    let pos_usize = usize::try_from(pos).unwrap_or(file_len);
    Ok(file_len.saturating_sub(pos_usize))
}

fn read_stream_str_u32(reader: &mut BufReader<File>, file_len: usize) -> Result<String, CoreError> {
    let len =
        usize::try_from(read_stream_u32(reader)?).map_err(|_| CoreError::IntegerOverflow {
            context: "BGEN allele string length",
        })?;
    if len > 16 * 1024 * 1024 {
        return Err(CoreError::Codec(
            "BGEN allele string exceeds 16 MiB cap".to_owned(),
        ));
    }
    let rem = remaining_file_bytes(reader, file_len)?;
    if len > rem {
        return Err(CoreError::WireEof {
            needed: len,
            remaining: rem,
        });
    }
    let mut buf = vec![0_u8; len];
    read_exact_bgen(reader, &mut buf)?;
    String::from_utf8(buf).map_err(|e| CoreError::Codec(format!("invalid BGEN UTF-8 string: {e}")))
}
