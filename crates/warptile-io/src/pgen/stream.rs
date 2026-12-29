//! Streaming columnar `PLINK 2` `.pgen` (`0x02`/`0x03`/`0x10`) fileset ingestion directly into
//! 64-kb [`warptile_catalog::ColumnarWindow`] chunks and sparse-residual [`crate::AlleleDosages`]
//! with O(1)-window streaming genotype/dosage RAM, streaming `.pvar`/`.bim` parsing,
//! per-65,536-variant vblock table streaming, and no `64M` cap.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead as _, BufReader};
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use warptile_capsule::HeaderTemplateStore;
use warptile_core::{
    ContigPloidyKind, CoreError, EnvelopeCryptor, ParIntervals, SexKaryotype, expected_ploidy,
};

use super::fileset::{
    build_pgen_site, find_companion, parse_psam_or_fam, record_pgen_residual,
    resolve_pgen_sample_call, validate_biallelic_alleles,
};
use super::fixed::decode_pgen_record_slice;
use super::stream_reader::PgenFileStreamer;
use super::{PgenGenotype, PgenSiteMeta};
use crate::bgen_stream::{
    ImputedWindowStream, ResolvedSampleCall, StreamedImputedChunk, StreamedImputedOutput,
    compute_inline_mach_r2,
};
use crate::contig::ContigRegistry;
use crate::vcf_ingest::held_capsules::HeldCapsules;
use crate::vcf_ingest::{VcfIngestOptions, ploidy_exception};

/// Target decoded batch bytes per parallel PGEN read batch (`32 MiB`).
const TARGET_PGEN_BATCH_BYTES: usize = 32 * 1024 * 1024;
/// Maximum variants decoded in one parallel batch.
const MAX_PGEN_BATCH_VARIANTS: usize = 64;

/// Streams a PLINK 2 `.pgen` (`0x02`/`0x03`/`0x10`) fileset (`.pgen` + `.pvar`/`.bim` +
/// `.psam`/`.fam`) directly into 64-kb columnar window chunks + sparse-residual `WDOS` dosages
/// with O(1)-window streaming genotype/dosage RAM and no `64M` call cap.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on missing companion files, header/row
/// mismatches, or malformed records.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub fn stream_pgen_fileset<F: FnMut(StreamedImputedChunk) -> Result<(), CoreError>>(
    pgen_path: &Path,
    options: &VcfIngestOptions,
    sex_overrides: Option<&BTreeMap<String, SexKaryotype>>,
    default_karyotype: SexKaryotype,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    spool_dir: Option<PathBuf>,
    mut on_chunk: F,
) -> Result<(StreamedImputedOutput, HeldCapsules), CoreError> {
    let pvar_path = find_companion(pgen_path, &[".pvar", ".bim"])?;
    let psam_path = find_companion(pgen_path, &[".psam", ".fam"])?;
    let psam_text = std::fs::read_to_string(&psam_path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", psam_path.display())))?;
    let samples = parse_psam_or_fam(&psam_text)?;

    let mut pgen_reader = PgenFileStreamer::open(pgen_path)?;
    let s_ct = usize::try_from(pgen_reader.sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    if samples.len() != s_ct {
        return Err(CoreError::Codec(format!(
            "{} has {} samples, but .pgen header declares {s_ct}",
            psam_path.display(),
            samples.len()
        )));
    }

    let sample_names: Vec<String> = samples.iter().map(|s| s.iid.clone()).collect();
    let sample_karyotypes: Vec<SexKaryotype> = samples
        .iter()
        .map(|s| {
            sex_overrides
                .and_then(|m| m.get(&s.iid).copied())
                .filter(|&k| k != SexKaryotype::Unknown)
                .unwrap_or(if s.karyotype == SexKaryotype::Unknown {
                    default_karyotype
                } else {
                    s.karyotype
                })
        })
        .collect();

    let mut pvar_reader = PvarLineReader::open(&pvar_path)?;
    let mut stream = ImputedWindowStream::new(
        &sample_names,
        sample_karyotypes.clone(),
        options,
        header_store,
        spool_dir,
        cryptor,
    )?;

    let per_var_bytes = s_ct.saturating_mul(24).max(1);
    let batch_size = (TARGET_PGEN_BATCH_BYTES / per_var_bytes).clamp(1, MAX_PGEN_BATCH_VARIANTS);
    let par = ParIntervals::grch38();
    let mut prev_non_ld: Option<Vec<PgenGenotype>> = None;
    let total_variants =
        usize::try_from(pgen_reader.variant_ct).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN variant_ct",
        })?;
    let mut processed = 0_usize;

    while processed < total_variants {
        let take = (total_variants - processed).min(batch_size);
        let mut raw_batch: Vec<(PgenSiteMeta, u8, Vec<u8>)> = Vec::with_capacity(take);
        let mut batch_has_ld = false;
        for _ in 0..take {
            let meta = pvar_reader.next_site()?.ok_or_else(|| {
                CoreError::Codec(format!(
                    "{} has {processed} variants, but .pgen header declares {total_variants}",
                    pvar_path.display()
                ))
            })?;
            let (vrtype, bytes) = pgen_reader.next_record()?;
            let base = vrtype & 0x07;
            if base == 2 || base == 3 {
                batch_has_ld = true;
            }
            raw_batch.push((meta, vrtype, bytes));
        }
        processed = processed.saturating_add(take);

        let decoded: Vec<(PgenSiteMeta, Vec<PgenGenotype>, Vec<Option<f64>>)> = if batch_has_ld {
            let sample_ct = pgen_reader.sample_ct;
            let mut out = Vec::with_capacity(raw_batch.len());
            for (meta, vrtype, rec) in raw_batch {
                let base = vrtype & 0x07;
                let (hc, ds) =
                    decode_pgen_record_slice(&rec, sample_ct, vrtype, prev_non_ld.as_deref())?;
                if base != 2 && base != 3 {
                    prev_non_ld = Some(hc.clone());
                }
                out.push((meta, hc, ds));
            }
            out
        } else {
            let sample_ct = pgen_reader.sample_ct;
            let res: Vec<_> = raw_batch
                .into_par_iter()
                .map(|(meta, vrtype, rec)| {
                    let (hc, ds) = decode_pgen_record_slice(&rec, sample_ct, vrtype, None)?;
                    Ok((meta, hc, ds))
                })
                .collect::<Result<_, CoreError>>()?;
            if let Some((_, last_hc, _)) = res.last() {
                prev_non_ld = Some(last_hc.clone());
            }
            res
        };

        for (meta, hardcalls, dosages) in decoded {
            let (site, allele, contig_kind) = build_pgen_site(&meta, options, contigs)?;
            let norm_pos = site.pos_0based;
            let mut resolved = Vec::with_capacity(dosages.len());
            let mut diffs = Vec::new();
            let mut residual_count = 0_u64;
            let (mut n_r2, mut an_r2, mut sum_d, mut sum_d2) = (0_u64, 0_u64, 0.0_f64, 0.0_f64);

            for (s_idx, &ds_opt) in dosages.iter().enumerate() {
                let karyo = sample_karyotypes
                    .get(s_idx)
                    .copied()
                    .unwrap_or(SexKaryotype::Unknown);
                let exp_ploidy = expected_ploidy(karyo, contig_kind, norm_pos, &par);
                if exp_ploidy == 0 {
                    resolved.push(ResolvedSampleCall {
                        called: false,
                        ploidy: 0,
                        hard_dosage: 0,
                        ploidy_override: None,
                    });
                    continue;
                }
                let raw_hc = hardcalls
                    .get(s_idx)
                    .copied()
                    .unwrap_or(PgenGenotype::Missing);
                let (eff_ds, gt, hard_i) = resolve_pgen_sample_call(exp_ploidy, raw_hc, ds_opt);
                let called = gt.called_ploidy() > 0;
                if let Some(d) = eff_ds.filter(|v| v.is_finite()) {
                    n_r2 = n_r2.saturating_add(1);
                    an_r2 = an_r2.saturating_add(u64::from(exp_ploidy));
                    sum_d += d;
                    sum_d2 = d.mul_add(d, sum_d2);
                }
                let ploidy_override = if called {
                    ploidy_exception(contig_kind, exp_ploidy)?
                } else {
                    None
                };
                if called && let Some(ds) = eff_ds {
                    record_pgen_residual(
                        ds,
                        hard_i,
                        exp_ploidy,
                        s_idx,
                        &mut residual_count,
                        &mut diffs,
                    );
                }
                let hard_dosage = u8::try_from(hard_i.max(0)).unwrap_or(0);
                resolved.push(ResolvedSampleCall {
                    called,
                    ploidy: exp_ploidy,
                    hard_dosage,
                    ploidy_override,
                });
            }

            let r2 = compute_inline_mach_r2(n_r2, an_r2, sum_d, sum_d2);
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

    if pvar_reader.next_site()?.is_some() {
        return Err(CoreError::Codec(format!(
            "{} has more variants than .pgen header declares ({total_variants})",
            pvar_path.display()
        )));
    }

    stream.finish(cryptor, &mut on_chunk)
}

/// Streaming line-by-line reader for `.pvar` (headered) or `.bim` (headerless 6-column) files.
struct PvarLineReader {
    reader: BufReader<File>,
    line_buf: String,
    row_num: usize,
    mode: PvarMode,
    pending_first: Option<String>,
}

enum PvarMode {
    Pvar {
        c_chr: usize,
        c_pos: usize,
        c_id: usize,
        c_ref: usize,
        c_alt: usize,
    },
    Bim,
}

impl PvarLineReader {
    fn open(path: &Path) -> Result<Self, CoreError> {
        let file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
        let mut reader = BufReader::with_capacity(256 * 1024, file);
        let mut line_buf = String::new();
        let mut row_num = 0_usize;
        let first = loop {
            line_buf.clear();
            let n = reader
                .read_line(&mut line_buf)
                .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
            if n == 0 {
                return Ok(Self {
                    reader,
                    line_buf,
                    row_num,
                    mode: PvarMode::Bim,
                    pending_first: None,
                });
            }
            let trimmed = line_buf.trim();
            if trimmed.is_empty() || trimmed.starts_with("##") {
                continue;
            }
            break trimmed.to_owned();
        };

        if let Some(hdr) = first.strip_prefix('#') {
            row_num = 1;
            let cols: Vec<&str> = hdr.split_whitespace().collect();
            let find = |name: &str| {
                cols.iter()
                    .position(|c| c.eq_ignore_ascii_case(name))
                    .ok_or_else(|| CoreError::Codec(format!(".pvar header missing column {name}")))
            };
            let mode = PvarMode::Pvar {
                c_chr: find("CHROM")?,
                c_pos: find("POS")?,
                c_id: find("ID")?,
                c_ref: find("REF")?,
                c_alt: find("ALT")?,
            };
            Ok(Self {
                reader,
                line_buf,
                row_num,
                mode,
                pending_first: None,
            })
        } else {
            Ok(Self {
                reader,
                line_buf,
                row_num,
                mode: PvarMode::Bim,
                pending_first: Some(first),
            })
        }
    }

    fn next_site(&mut self) -> Result<Option<PgenSiteMeta>, CoreError> {
        let owned;
        let trimmed: &str = if let Some(first) = self.pending_first.take() {
            owned = first;
            owned.as_str()
        } else {
            loop {
                self.line_buf.clear();
                let n = self
                    .reader
                    .read_line(&mut self.line_buf)
                    .map_err(|e| CoreError::Storage(format!("read .pvar/.bim: {e}")))?;
                if n == 0 {
                    return Ok(None);
                }
                let t = self.line_buf.trim();
                if !t.is_empty() && !t.starts_with("##") {
                    break t;
                }
            }
        };
        self.row_num = self.row_num.saturating_add(1);
        let f: Vec<&str> = trimmed.split_whitespace().collect();
        match self.mode {
            PvarMode::Pvar {
                c_chr,
                c_pos,
                c_id,
                c_ref,
                c_alt,
            } => {
                let get = |col: usize| {
                    f.get(col).copied().ok_or_else(|| {
                        CoreError::Codec(format!(".pvar row {} missing column {col}", self.row_num))
                    })
                };
                let pos: u32 = get(c_pos)?.parse().map_err(|_| {
                    CoreError::Codec(format!(".pvar row {} invalid POS", self.row_num))
                })?;
                let ref_a = get(c_ref)?;
                let alt_a = get(c_alt)?;
                validate_biallelic_alleles(".pvar", self.row_num, ref_a, alt_a)?;
                Ok(Some(PgenSiteMeta::new(
                    get(c_chr)?,
                    pos,
                    get(c_id)?,
                    ref_a,
                    alt_a,
                )))
            }
            PvarMode::Bim => {
                if f.len() < 6 {
                    return Err(CoreError::Codec(format!(
                        ".bim row {} has fewer than 6 columns",
                        self.row_num
                    )));
                }
                let pos: u32 = f.get(3).copied().unwrap_or("").parse().map_err(|_| {
                    CoreError::Codec(format!(".bim row {} invalid POS", self.row_num))
                })?;
                let ref_a = f.get(5).copied().unwrap_or("");
                let alt_a = f.get(4).copied().unwrap_or("");
                validate_biallelic_alleles(".bim", self.row_num, ref_a, alt_a)?;
                Ok(Some(PgenSiteMeta::new(
                    f.first().copied().unwrap_or(""),
                    pos,
                    f.get(1).copied().unwrap_or("."),
                    ref_a,
                    alt_a,
                )))
            }
        }
    }
}
