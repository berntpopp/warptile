//! Parallel zero-allocation bulk `VCF` line parser for cohort-scale `--collapse-hom-ref` /
//! `--bulk-load` ingestion (`10^3`–`10^5+` samples).
//!
//! Reads raw `VCF` lines in 64-line batches, precomputes site `AlleleUid`s and `FORMAT` layouts
//! once per site, and processes sample chunks in parallel via `rayon` with allocation-free fast
//! paths for `./.` missing calls and pure `0/0` hom-ref calls (coalescing consecutive same-band
//! sites within each `64 kb` window into run-length [`ReferenceBlockInterval`]s).

use std::io::BufRead;

use rayon::prelude::*;
use warptile_capsule::{CapsuleMode, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{CallsetSubmission, Fact, derive_callset_facts};
use warptile_core::{
    AlleleFlags, AllelePayload, CallabilityBand, CapsuleVariantRecord, ContigId, CoreError,
    ExtTagValue, LocusAnchor, PartitionKind, ReferenceBlockInterval, SubjectStripeId, SvClaim,
    VariantClass, WINDOW_SIZE_BP, WindowId,
};

use super::VcfIngestOptions;
use super::bulk_parse::{
    FormatLayout, parse_raw_info, parse_sample_token, parse_u8_clamped, parse_u32_opt,
};
use super::record::apply_site_to_sample;
use super::site::{IngestStreamState, SiteContext, partition_gvcf_alts, precompute_site_alts};
use super::sv::{compute_vaf_bps, is_gvcf_symbolic_alt};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_tags::{ParsedSampleFields, TAG_ORIG_REF, TAG_SYM_ALT};

/// Number of VCF lines batched per `rayon` parallel dispatch.
pub(super) const LINE_BATCH_SIZE: usize = 64;
/// Number of samples processed per `rayon` chunk.
const SAMPLE_CHUNK_SIZE: usize = 256;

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
    samples: Vec<&'a str>,
    fast_eligible: bool,
}

/// Reads up to [`LINE_BATCH_SIZE`] non-empty, non-header VCF data lines into `raw_batch`.
pub(super) fn read_vcf_line_batch<R: BufRead>(
    reader: &mut R,
    raw_batch: &mut Vec<String>,
) -> Result<bool, CoreError> {
    raw_batch.clear();
    for _ in 0..LINE_BATCH_SIZE {
        let mut line = String::new();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("VCF line read: {e}")))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if !trimmed.is_empty() && !trimmed.starts_with('#') {
            raw_batch.push(trimmed.to_owned());
        }
    }
    Ok(!raw_batch.is_empty())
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
    let mut raw_batch: Vec<String> = Vec::with_capacity(LINE_BATCH_SIZE);
    while read_vcf_line_batch(&mut reader, &mut raw_batch)? {
        let mut parsed_lines = Vec::with_capacity(raw_batch.len());
        for raw in &raw_batch {
            parsed_lines.push(parse_bulk_line(
                raw,
                options,
                state,
                contigs,
                capsules.len(),
            )?);
        }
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

fn process_full_sample(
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

/// Fast zero-allocation handler for `./.` missing calls and pure `0/0` hom-ref calls.
fn try_fast_sample(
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
    let mut local_alts_tok = "";
    let mut local_depths_tok = "";

    for (idx, field) in tok.split(':').enumerate() {
        if idx == gt_idx {
            geno_tok = field;
            if is_missing_gt_tok(geno_tok) {
                run.band = None;
                return true;
            }
            if !is_hom_ref_gt_tok(geno_tok) {
                return false;
            }
        } else if Some(idx) == line.format.gq {
            qual_tok = field;
        } else if Some(idx) == line.format.dp {
            depth_tok = field;
        } else if Some(idx) == line.format.min_dp {
            min_depth_tok = field;
        } else if Some(idx) == line.format.ad {
            allelic_depth_tok = field;
        } else if Some(idx) == line.format.laa {
            local_alts_tok = field;
        } else if Some(idx) == line.format.lad {
            local_depths_tok = field;
        }
        if idx >= line.format.max_fast_idx && !geno_tok.is_empty() {
            break;
        }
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

fn try_bridge_active_run(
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

fn is_missing_gt_tok(gt: &str) -> bool {
    matches!(gt, "." | "./." | ".|.")
}

fn is_hom_ref_gt_tok(gt: &str) -> bool {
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

pub(super) fn parse_bulk_line<'a>(
    line: &'a str,
    options: &VcfIngestOptions,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
    expected_samples: usize,
) -> Result<ParsedBulkLine<'a>, CoreError> {
    let mut cols = line.split('\t');
    let fixed: [&str; 8] = [
        next_col(&mut cols, "CHROM")?,
        next_col(&mut cols, "POS")?,
        next_col(&mut cols, "ID")?,
        next_col(&mut cols, "REF")?,
        next_col(&mut cols, "ALT")?,
        next_col(&mut cols, "QUAL")?,
        next_col(&mut cols, "FILTER")?,
        next_col(&mut cols, "INFO")?,
    ];
    let format_str = cols.next();

    let site = build_bulk_site(&fixed, options, state, contigs)?;
    let format = format_str.map_or_else(FormatLayout::default, |f| {
        FormatLayout::parse(f, options.strip_cohort_info)
    });
    let mut samples = Vec::with_capacity(expected_samples);
    if format_str.is_some() {
        samples.extend(cols);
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

    Ok(ParsedBulkLine {
        site,
        format,
        samples,
        fast_eligible,
    })
}

fn next_col<'a>(cols: &mut std::str::Split<'a, char>, name: &str) -> Result<&'a str, CoreError> {
    cols.next()
        .ok_or_else(|| CoreError::Codec(format!("VCF line missing {name}")))
}

fn build_bulk_site(
    fixed: &[&str; 8],
    options: &VcfIngestOptions,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
) -> Result<SiteContext, CoreError> {
    let [
        chrom,
        pos_str,
        id_str,
        ref_str,
        alt_str,
        qual_str,
        filter_str,
        info_str,
    ] = *fixed;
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

    let mut site = SiteContext {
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
    parse_raw_info(info_str, options.strip_cohort_info, &mut site);
    site.precomputed_alts = precompute_site_alts(&site, options)?;
    Ok(site)
}

/// Extracts an indexable [`CohortVariantSite`] from a capsule variant record, returning `None`
/// for spanning-deletion `*`, pure `0/0` non-fractional records, or graph-snarl anchors.
pub(super) fn extract_cohort_site(rec: &CapsuleVariantRecord) -> Option<CohortVariantSite> {
    if rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
        || (rec.gt.is_hom_ref() && rec.somatic_vaf.is_none() && rec.heteroplasmy.is_none())
    {
        return None;
    }
    let (contig, pos_0based) = match rec.anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => (contig, pos_0based),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => (contig, start_0based),
        LocusAnchor::GraphSnarl { .. } => return None,
    };
    let tag = |key: &str| {
        rec.ext_tags.iter().find_map(|(k, v)| match v {
            ExtTagValue::Str(s) if k == key => Some(s.as_str()),
            _ => None,
        })
    };
    let orig_ref = || tag(TAG_ORIG_REF).map_or_else(|| b"N".to_vec(), |s| s.as_bytes().to_vec());
    let (ref_bases, alt_bases, variant_class) = match &rec.payload {
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } => {
            let vc = if rec.flags.contains(AlleleFlags::IS_SV) {
                VariantClass::StructuralVariant
            } else if rec.flags.contains(AlleleFlags::IS_SNV) {
                VariantClass::Snv
            } else {
                VariantClass::SmallIndel
            };
            (ref_bases.clone(), alt_bases.clone(), vc)
        }
        AllelePayload::StructuralClaim {
            claim, length_bp, ..
        } => {
            let sym = tag(TAG_SYM_ALT).unwrap_or(if *length_bp < 0 {
                "<DEL>"
            } else if *claim == SvClaim::Abundance {
                "<CNV>"
            } else {
                "<DUP>"
            });
            (
                orig_ref(),
                sym.as_bytes().to_vec(),
                VariantClass::StructuralVariant,
            )
        }
        AllelePayload::NovelAssemblySeq { .. } => (
            orig_ref(),
            b"<INS>".to_vec(),
            VariantClass::StructuralVariant,
        ),
        AllelePayload::RepeatDiplotype {
            star_allele_tag, ..
        } => (
            orig_ref(),
            star_allele_tag
                .as_deref()
                .unwrap_or("<CNV>")
                .as_bytes()
                .to_vec(),
            VariantClass::TandemRepeatVntr,
        ),
        AllelePayload::GraphWalk { .. } => return None,
    };
    Some(CohortVariantSite {
        contig,
        pos_0based,
        ref_bases,
        alt_bases,
        allele_uid: rec.allele_uid,
        variant_class,
        record_id: rec.record_id.clone(),
    })
}

pub(super) type SampleChunkOut = (SubjectStripeId, usize, usize, Vec<(WindowId, Fact)>);

pub(super) fn drain_sample_chunk(
    cap: &mut WarpCapsuleData,
    frags: &mut Vec<Vec<u8>>,
    min_dp: u32,
) -> Result<SampleChunkOut, CoreError> {
    let stripe = cap.subject.stripe_id()?;
    let recs = std::mem::take(&mut cap.records);
    let rbs = std::mem::take(&mut cap.ref_blocks);
    let spans = std::mem::take(&mut cap.spanning_deletions);
    let wits = std::mem::take(&mut cap.witnesses);
    let (record_count, block_count) = (recs.len(), rbs.len());
    if recs.is_empty() && rbs.is_empty() && spans.is_empty() && wits.is_empty() {
        return Ok((stripe, 0, 0, Vec::new()));
    }
    let mut sub = CallsetSubmission::new(cap.callset_id, cap.subject, cap.modality, cap.partition);
    sub.header_template_sha256 = Some(cap.header_template_sha256);
    sub.records = recs;
    sub.ref_blocks = rbs;
    sub.spanning_deletions = spans;
    sub.witnesses = wits;
    let derived = derive_callset_facts(&sub, min_dp)?;

    let mut temp = WarpCapsuleData::new(
        cap.callset_id,
        cap.subject,
        cap.modality,
        CapsuleMode::LosslessClinical,
    );
    temp.catalog_epoch = cap.catalog_epoch;
    temp.partition = cap.partition;
    temp.header_template_sha256 = cap.header_template_sha256;
    temp.provenance.clone_from(&cap.provenance);
    temp.records = sub.records;
    temp.ref_blocks = sub.ref_blocks;
    temp.spanning_deletions = sub.spanning_deletions;
    temp.witnesses = sub.witnesses;
    frags.push(WarpCapsuleWriter::write(&temp, None)?);
    Ok((
        stripe,
        record_count,
        block_count,
        derived.into_iter().collect(),
    ))
}
