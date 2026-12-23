//! Parallel zero-allocation bulk `VCF` line parser for cohort-scale `--collapse-hom-ref` /
//! `--bulk-load` ingestion (`10^3`–`10^5+` samples).
//!
//! Reads raw `VCF` lines into reusable preallocated buffers in 64-line batches, updates sequential
//! site/contig state once per site, splits sample columns and precomputes `AlleleUid`s in parallel
//! via `rayon`, and processes sample chunks in parallel with allocation-free fast paths for `./.`
//! missing calls, pure `0/0` hom-ref calls, and standard diploid biallelic ALT calls.

use std::io::BufRead;

use rayon::prelude::*;
use warptile_capsule::WarpCapsuleData;
use warptile_core::{
    CallabilityBand, ContigId, CoreError, PartitionKind, ReferenceBlockInterval, WINDOW_SIZE_BP,
};

use super::VcfIngestOptions;
use super::bulk_fast_alt::{
    FastAltTokens, emit_fast_biallelic_alt, is_fast_alt_eligible, parse_fast_biallelic_alt_gt,
};
use super::bulk_parse::{
    FormatLayout, parse_raw_info, parse_sample_token, parse_u8_clamped, parse_u32_opt,
};
use super::record::apply_site_to_sample;
use super::site::{IngestStreamState, SiteContext, partition_gvcf_alts, precompute_site_alts};
use super::sv::{compute_vaf_bps, is_gvcf_symbolic_alt};
use crate::contig::ContigRegistry;
use crate::vcf_tags::ParsedSampleFields;

/// Number of VCF lines batched per `rayon` parallel dispatch.
pub(super) const LINE_BATCH_SIZE: usize = 64;
/// Number of samples processed per `rayon` chunk.
const SAMPLE_CHUNK_SIZE: usize = 256;

/// Reusable pool of preallocated VCF line buffers eliminating per-line heap churn across batches.
pub(super) struct VcfLineBatch {
    buffers: Vec<String>,
    len: usize,
}

impl VcfLineBatch {
    pub(super) fn with_capacity(cap: usize) -> Self {
        Self {
            buffers: (0..cap).map(|_| String::new()).collect(),
            len: 0,
        }
    }

    pub(super) fn as_slice(&self) -> &[String] {
        self.buffers.get(..self.len).unwrap_or(&[])
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) struct SampleCallabilityRun {
    contig: ContigId,
    window_idx: u32,
    last_site_ordinal: u32,
    pub(super) band: Option<CallabilityBand>,
}

impl Default for SampleCallabilityRun {
    fn default() -> Self {
        Self {
            contig: ContigId(0),
            window_idx: 0,
            last_site_ordinal: 0,
            band: None,
        }
    }
}

pub(super) struct ParsedBulkLine<'a> {
    pub(super) site: SiteContext,
    format: FormatLayout,
    pub(super) samples: Vec<&'a str>,
    pub(super) fast_eligible: bool,
    pub(super) fast_alt_eligible: bool,
}

struct StagedBulkLine<'a> {
    site: SiteContext,
    info_str: &'a str,
    format_str: Option<&'a str>,
    sample_tail: Option<&'a str>,
}

/// Reads up to [`LINE_BATCH_SIZE`] non-empty, non-header VCF data lines into `batch`, reusing
/// existing `String` capacities and stripping trailing `\r`/`\n` in place.
pub(super) fn read_vcf_line_batch<R: BufRead>(
    reader: &mut R,
    batch: &mut VcfLineBatch,
) -> Result<bool, CoreError> {
    batch.len = 0;
    while batch.len < LINE_BATCH_SIZE {
        if batch.buffers.len() <= batch.len {
            batch.buffers.push(String::new());
        }
        let Some(buf) = batch.buffers.get_mut(batch.len) else {
            break;
        };
        buf.clear();
        let n = reader
            .read_line(buf)
            .map_err(|e| CoreError::Storage(format!("VCF line read: {e}")))?;
        if n == 0 {
            break;
        }
        let trimmed_len = buf.trim_end_matches(['\r', '\n']).len();
        buf.truncate(trimmed_len);
        if !buf.is_empty() && !buf.starts_with('#') {
            batch.len = batch.len.saturating_add(1);
        }
    }
    Ok(batch.len > 0)
}

/// Parses a batch of raw VCF lines: updates sequential contig/site state across the 8 fixed
/// columns first, then runs `INFO` parsing, `AlleleUid` precomputation, `FORMAT` layout parsing,
/// and sample-column tab splitting in parallel via `rayon`.
pub(super) fn parse_bulk_batch<'a>(
    raw_lines: &'a [String],
    options: &VcfIngestOptions,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
    expected_samples: usize,
) -> Result<Vec<ParsedBulkLine<'a>>, CoreError> {
    let mut staged = Vec::with_capacity(raw_lines.len());
    for raw in raw_lines {
        staged.push(stage_bulk_line(raw, state, contigs)?);
    }
    if staged.len() <= 1 {
        staged
            .into_iter()
            .map(|item| finish_staged_line(item, options, expected_samples))
            .collect()
    } else {
        staged
            .into_par_iter()
            .map(|item| finish_staged_line(item, options, expected_samples))
            .collect()
    }
}

/// Streams all data lines after the VCF header from `reader` in parallel batches into `capsules`.
pub(super) fn ingest_vcf_lines_bulk<R: BufRead>(
    mut reader: R,
    options: &VcfIngestOptions,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
    capsules: &mut [(String, WarpCapsuleData)],
) -> Result<(), CoreError> {
    let mut run_states = vec![SampleCallabilityRun::default(); capsules.len()];
    let mut raw_batch = VcfLineBatch::with_capacity(LINE_BATCH_SIZE);
    while read_vcf_line_batch(&mut reader, &mut raw_batch)? {
        let parsed_lines = parse_bulk_batch(
            raw_batch.as_slice(),
            options,
            state,
            contigs,
            capsules.len(),
        )?;
        process_batch(&parsed_lines, options, capsules, &mut run_states)?;
    }
    Ok(())
}

pub(super) fn process_batch(
    lines: &[ParsedBulkLine<'_>],
    options: &VcfIngestOptions,
    capsules: &mut [(String, WarpCapsuleData)],
    run_states: &mut [SampleCallabilityRun],
) -> Result<(), CoreError> {
    if capsules.len() <= SAMPLE_CHUNK_SIZE {
        return process_sample_chunk(lines, options, 0, capsules, run_states);
    }
    capsules
        .par_chunks_mut(SAMPLE_CHUNK_SIZE)
        .zip(run_states.par_chunks_mut(SAMPLE_CHUNK_SIZE))
        .enumerate()
        .try_for_each(|(chunk_idx, (cap_chunk, run_chunk))| {
            let base = chunk_idx.saturating_mul(SAMPLE_CHUNK_SIZE);
            process_sample_chunk(lines, options, base, cap_chunk, run_chunk)
        })
}

fn process_sample_chunk(
    lines: &[ParsedBulkLine<'_>],
    options: &VcfIngestOptions,
    sample_base: usize,
    capsules: &mut [(String, WarpCapsuleData)],
    run_states: &mut [SampleCallabilityRun],
) -> Result<(), CoreError> {
    for line in lines {
        if line.samples.is_empty() {
            if sample_base == 0
                && let Some((_, capsule)) = capsules.first_mut()
            {
                let empty = ParsedSampleFields::default();
                apply_site_to_sample(&line.site, &empty, options, true, capsule)?;
            }
            continue;
        }
        for (offset, ((_, capsule), run)) in
            capsules.iter_mut().zip(run_states.iter_mut()).enumerate()
        {
            let sample_idx = sample_base.saturating_add(offset);
            let Some(&tok) = line.samples.get(sample_idx) else {
                break;
            };
            if line.fast_eligible && try_fast_sample(line, tok, options, capsule, run) {
                continue;
            }
            process_full_sample(line, tok, options, capsule, run)?;
        }
    }
    Ok(())
}

pub(super) fn process_full_sample(
    line: &ParsedBulkLine<'_>,
    tok: &str,
    options: &VcfIngestOptions,
    capsule: &mut WarpCapsuleData,
    run: &mut SampleCallabilityRun,
) -> Result<(), CoreError> {
    let parsed = parse_sample_token(tok, &line.format)?;
    let fields = if let Some(remap) = &line.site.old_to_new_allele {
        parsed.remap_allele_order(remap, line.site.effective_total_alts)
    } else {
        parsed
    };
    let is_called_snv_alt = line.site.ref_bases.len() == 1
        && line.site.info_end.is_none()
        && options.partition == PartitionKind::GermlineDiploid
        && !line.site.info_somatic
        && !fields.somatic_flag
        && fields.gt.called_ploidy() > 0
        && !fields.gt.is_hom_ref();
    apply_site_to_sample(&line.site, &fields, options, true, capsule)?;
    if is_called_snv_alt {
        let effective_dp = if fields.dp > 0 {
            fields.dp
        } else {
            line.site.info_dp.unwrap_or(0)
        };
        let band = CallabilityBand::from_gq_dp(
            fields.gq,
            fields.min_dp.unwrap_or(effective_dp),
            options.min_dp,
        );
        try_bridge_active_run(&line.site, band, effective_dp, fields.gq, capsule, run);
    } else if !fields.gt.is_hom_ref() {
        run.band = None;
    }
    Ok(())
}

/// Fast zero-allocation handler for `./.` missing calls, pure `0/0` hom-ref calls, and standard
/// diploid biallelic ALT calls (`0/1`, `1/0`, `1/1`, `0|1`, `1|0`, `1|1`).
pub(super) fn try_fast_sample(
    line: &ParsedBulkLine<'_>,
    tok: &str,
    options: &VcfIngestOptions,
    capsule: &mut WarpCapsuleData,
    run: &mut SampleCallabilityRun,
) -> bool {
    let Some(gt_idx) = line.format.gt else {
        return false;
    };
    let mut geno_tok = "";
    let mut qual_tok = "";
    let mut depth_tok = "";
    let mut min_depth_tok = "";
    let mut allelic_depth_tok = "";
    let mut pl_tok = "";
    let mut local_alts_tok = "";
    let mut local_depths_tok = "";
    let mut fast_alt_gt = None;

    for (idx, field) in tok.split(':').enumerate() {
        if idx == gt_idx {
            geno_tok = field;
            if is_missing_gt_tok(geno_tok) {
                run.band = None;
                return true;
            }
            if !is_hom_ref_gt_tok(geno_tok) {
                if !line.fast_alt_eligible {
                    return false;
                }
                let Some(gt) = parse_fast_biallelic_alt_gt(geno_tok) else {
                    return false;
                };
                fast_alt_gt = Some(gt);
            }
        } else if Some(idx) == line.format.gq {
            qual_tok = field;
        } else if Some(idx) == line.format.dp {
            depth_tok = field;
        } else if Some(idx) == line.format.min_dp {
            min_depth_tok = field;
        } else if Some(idx) == line.format.ad {
            allelic_depth_tok = field;
        } else if Some(idx) == line.format.pl {
            pl_tok = field;
        } else if Some(idx) == line.format.laa {
            local_alts_tok = field;
        } else if Some(idx) == line.format.lad {
            local_depths_tok = field;
        }
        if !geno_tok.is_empty() {
            let stop_idx = if fast_alt_gt.is_some() {
                line.format.max_fast_alt_idx
            } else {
                line.format.max_fast_idx
            };
            if idx >= stop_idx {
                break;
            }
        }
    }

    if let Some(gt) = fast_alt_gt {
        return emit_fast_biallelic_alt(
            &line.site,
            FastAltTokens {
                gt,
                gq: qual_tok,
                dp: depth_tok,
                min_dp: min_depth_tok,
                ad: allelic_depth_tok,
                pl: pl_tok,
            },
            options,
            capsule,
            run,
        );
    }
    if geno_tok.is_empty() || !is_hom_ref_gt_tok(geno_tok) {
        return false;
    }

    let dp = parse_u32_opt(depth_tok).unwrap_or(0);
    let effective_dp = if dp > 0 {
        dp
    } else {
        line.site.info_dp.unwrap_or(0)
    };
    let min_dp = parse_u32_opt(min_depth_tok).unwrap_or(effective_dp);
    let gq = parse_u8_clamped(qual_tok);

    if !allelic_depth_tok.is_empty()
        && allelic_depth_tok != "."
        && ad_has_alt_witness(allelic_depth_tok, effective_dp)
    {
        return false;
    }
    if (!local_alts_tok.is_empty() && local_alts_tok != ".")
        && (!local_depths_tok.is_empty() && local_depths_tok != ".")
        && ad_has_alt_witness(local_depths_tok, effective_dp)
    {
        return false;
    }

    let band = CallabilityBand::from_gq_dp(gq, min_dp, options.min_dp);
    if band == CallabilityBand::Band0Uncallable {
        run.band = None;
        return true;
    }
    push_or_extend_run(&line.site, band, min_dp, gq, capsule, run);
    true
}

fn push_or_extend_run(
    site: &SiteContext,
    band: CallabilityBand,
    min_dp: u32,
    gq: u8,
    capsule: &mut WarpCapsuleData,
    run: &mut SampleCallabilityRun,
) {
    let ref_len = u32::try_from(site.ref_bases.len().max(1)).unwrap_or(1);
    let win_idx = site.pos_0based / WINDOW_SIZE_BP;
    let win_end = win_idx.saturating_add(1).saturating_mul(WINDOW_SIZE_BP);
    let raw_end = site
        .info_end
        .filter(|&end| end > site.pos_0based)
        .unwrap_or_else(|| site.pos_0based.saturating_add(ref_len));
    let can_extend = run.band == Some(band)
        && run.contig == site.contig
        && run.window_idx == win_idx
        && raw_end <= win_end
        && (run.last_site_ordinal == site.site_ordinal
            || run.last_site_ordinal.saturating_add(1) == site.site_ordinal);
    if can_extend && let Some(prev) = capsule.ref_blocks.last_mut() {
        prev.end_0based_excl = prev.end_0based_excl.max(raw_end);
        prev.min_dp = prev.min_dp.min(min_dp);
        prev.min_gq = prev.min_gq.min(gq);
        run.last_site_ordinal = site.site_ordinal;
        return;
    }
    capsule.ref_blocks.push(ReferenceBlockInterval {
        contig: site.contig,
        start_0based: site.pos_0based,
        end_0based_excl: raw_end,
        band,
        min_dp,
        min_gq: gq,
    });
    *run = SampleCallabilityRun {
        contig: site.contig,
        window_idx: win_idx,
        last_site_ordinal: site.site_ordinal,
        band: Some(band),
    };
}

pub(super) fn try_bridge_active_run(
    site: &SiteContext,
    band: CallabilityBand,
    min_dp: u32,
    gq: u8,
    capsule: &mut WarpCapsuleData,
    run: &mut SampleCallabilityRun,
) {
    let win_idx = site.pos_0based / WINDOW_SIZE_BP;
    let win_end = win_idx.saturating_add(1).saturating_mul(WINDOW_SIZE_BP);
    let next_end = site.pos_0based.saturating_add(1);
    if run.band == Some(band)
        && run.contig == site.contig
        && run.window_idx == win_idx
        && next_end <= win_end
        && (run.last_site_ordinal == site.site_ordinal
            || run.last_site_ordinal.saturating_add(1) == site.site_ordinal)
        && let Some(prev) = capsule.ref_blocks.last_mut()
    {
        prev.end_0based_excl = prev.end_0based_excl.max(next_end);
        prev.min_dp = prev.min_dp.min(min_dp);
        prev.min_gq = prev.min_gq.min(gq);
        run.last_site_ordinal = site.site_ordinal;
    } else {
        run.band = None;
    }
}

pub(super) fn is_missing_gt_tok(gt: &str) -> bool {
    matches!(gt, "." | "./." | ".|.")
}

pub(super) fn is_hom_ref_gt_tok(gt: &str) -> bool {
    matches!(gt, "0/0" | "0|0" | "0")
}

fn ad_has_alt_witness(ad_csv: &str, dp: u32) -> bool {
    for tok in ad_csv.split(',').skip(1) {
        if let Some(ad_alt) = parse_u32_opt(tok)
            && (ad_alt >= 2 || compute_vaf_bps(ad_alt, dp) >= 300)
        {
            return true;
        }
    }
    false
}

fn stage_bulk_line<'a>(
    line: &'a str,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
) -> Result<StagedBulkLine<'a>, CoreError> {
    let mut cols = line.splitn(10, '\t');
    let chrom = next_col(&mut cols, "CHROM")?;
    let pos_str = next_col(&mut cols, "POS")?;
    let id_str = next_col(&mut cols, "ID")?;
    let ref_str = next_col(&mut cols, "REF")?;
    let alt_str = next_col(&mut cols, "ALT")?;
    let qual_str = next_col(&mut cols, "QUAL")?;
    let filter_str = next_col(&mut cols, "FILTER")?;
    let info_str = next_col(&mut cols, "INFO")?;
    let format_str = cols.next();
    let sample_tail = cols.next();

    let contig = contigs.register(chrom)?;
    let is_mito = contigs.is_mitochondrial(contig);
    let pos_1based: u32 = pos_str
        .parse()
        .map_err(|e| CoreError::Codec(format!("VCF POS '{pos_str}': {e}")))?;
    let pos_0based = pos_1based.saturating_sub(1);
    let ref_bases = ref_str.as_bytes().to_ascii_uppercase();
    let alts: Vec<String> = if alt_str.is_empty() || alt_str == "." {
        Vec::new()
    } else {
        alt_str.split(',').map(str::to_owned).collect()
    };
    let (real_alts, gvcf_non_ref, old_to_new_allele, effective_total_alts) =
        partition_gvcf_alts(&alts)?;
    let (line_tag, site_ordinal) = state.tag_for_locus(contig, pos_0based, real_alts.len());

    let filter: Vec<String> = if filter_str.is_empty() || filter_str == "." {
        Vec::new()
    } else if filter_str == "PASS" {
        vec!["PASS".to_owned()]
    } else {
        filter_str.split(';').map(str::to_owned).collect()
    };
    let record_id = (!id_str.is_empty() && id_str != ".").then(|| id_str.to_owned());
    let qual = (!qual_str.is_empty() && qual_str != ".")
        .then(|| qual_str.parse::<f32>().ok())
        .flatten();

    let site = SiteContext {
        contig,
        pos_0based,
        site_ordinal,
        ref_bases,
        alts,
        real_alts,
        precomputed_alts: Vec::new(),
        gvcf_non_ref,
        old_to_new_allele,
        effective_total_alts,
        line_tag,
        filter,
        record_id,
        qual,
        info_end: None,
        info_dp: None,
        info_svlen: None,
        info_af: None,
        info_svtype: None,
        info_svclaim: None,
        info_somatic: false,
        info_m5mc: None,
        info_m5hmc: None,
        info_ext_tags: Vec::new(),
        is_mito,
    };

    Ok(StagedBulkLine {
        site,
        info_str,
        format_str,
        sample_tail,
    })
}

fn finish_staged_line<'a>(
    staged: StagedBulkLine<'a>,
    options: &VcfIngestOptions,
    expected_samples: usize,
) -> Result<ParsedBulkLine<'a>, CoreError> {
    let mut site = staged.site;
    parse_raw_info(staged.info_str, options.strip_cohort_info, &mut site);
    site.precomputed_alts = precompute_site_alts(&site, options)?;

    let format = staged.format_str.map_or_else(FormatLayout::default, |f| {
        FormatLayout::parse(f, options.strip_cohort_info)
    });
    let mut samples = Vec::with_capacity(expected_samples);
    if let Some(tail) = staged.sample_tail {
        samples.extend(tail.split('\t'));
    }

    let only_ref_alt = site.alts.is_empty()
        || site
            .alts
            .iter()
            .all(|a| is_gvcf_symbolic_alt(a) || a == ".");
    let fast_eligible = !only_ref_alt
        && options.partition == PartitionKind::GermlineDiploid
        && !site.info_somatic
        && !site.is_mito
        && site.info_m5mc.is_none()
        && site.info_m5hmc.is_none()
        && !format.has_special_flags
        && site.old_to_new_allele.is_none();
    let fast_alt_eligible = is_fast_alt_eligible(fast_eligible, &site, &format, options);

    Ok(ParsedBulkLine {
        site,
        format,
        samples,
        fast_eligible,
        fast_alt_eligible,
    })
}

fn next_col<'a>(cols: &mut std::str::SplitN<'a, char>, name: &str) -> Result<&'a str, CoreError> {
    cols.next()
        .ok_or_else(|| CoreError::Codec(format!("VCF line missing {name}")))
}
