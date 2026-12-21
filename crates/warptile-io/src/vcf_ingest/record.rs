//! Per-record `VCF`/`GVCF`/`BCF` conversion into `.warp` records, reference blocks, spanning
//! deletions, and sub-threshold witnesses.

use noodles::vcf;
use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId,
    CoreError, ExtTagValue, LocusAnchor, LogHeteroplasmy, LogMicroVaf, PartitionKind,
    ReferenceBlockInterval, SvClaim,
};

use super::VcfIngestOptions;
use super::sv::{
    SymbolicSvInput, build_symbolic_sv_allele, build_witness, compute_linear_allele_flags,
    compute_spanning_deletion, compute_vaf_bps, is_gvcf_symbolic_alt, is_symbolic_sv_alt,
    normalize_alt_bytes, push_or_coalesce_ref_block,
};
use crate::contig::ContigRegistry;
use crate::vcf_tags::{
    INFO_EXT_PREFIX, ParsedSampleFields, STANDARD_INFO_KEYS, TAG_GVCF_ALT, TAG_LINE_ID,
    TAG_ORIG_REF, TAG_SYM_ALT, info_val_f64, info_val_i32, info_val_mod_u8, info_val_str,
    info_val_to_ext, info_val_u32, parse_svclaim_str,
};

/// Tracks the previous locus seen during streaming ingest so co-located VCF lines receive distinct
/// `WARP:LINE_ID` tags without inflating single-line biallelic records.
#[derive(Debug, Default)]
pub(super) struct IngestStreamState {
    last_locus: Option<(ContigId, u32)>,
    next_line_id: i64,
}

impl IngestStreamState {
    fn tag_for_locus(
        &mut self,
        contig: ContigId,
        pos_0based: u32,
        real_alt_count: usize,
    ) -> Option<i64> {
        self.next_line_id = self.next_line_id.saturating_add(1);
        let same_as_prev = self.last_locus == Some((contig, pos_0based));
        self.last_locus = Some((contig, pos_0based));
        if same_as_prev || real_alt_count > 1 {
            Some(self.next_line_id)
        } else {
            None
        }
    }
}

struct SiteContext {
    contig: ContigId,
    pos_0based: u32,
    ref_bases: Vec<u8>,
    alts: Vec<String>,
    real_alts: Vec<String>,
    gvcf_non_ref: Option<String>,
    old_to_new_allele: Option<Vec<Option<u16>>>,
    effective_total_alts: u16,
    line_tag: Option<i64>,
    filter: Vec<String>,
    record_id: Option<String>,
    qual: Option<f32>,
    info_end: Option<u32>,
    info_dp: Option<u32>,
    info_svlen: Option<i32>,
    info_af: Option<f64>,
    info_svtype: Option<String>,
    info_svclaim: Option<SvClaim>,
    info_somatic: bool,
    info_m5mc: Option<u8>,
    info_m5hmc: Option<u8>,
    info_ext_tags: Vec<(String, ExtTagValue)>,
    is_mito: bool,
}

pub(super) fn ingest_record_buf(
    record: &vcf::variant::RecordBuf,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
    capsules: &mut [(String, WarpCapsuleData)],
) -> Result<(), CoreError> {
    let site = extract_site_context(record, state, contigs)?;
    let sample_count = record.samples().values().count();
    if sample_count == 0 {
        if let Some((_, capsule)) = capsules.first_mut() {
            let empty = ParsedSampleFields::default();
            apply_site_to_sample(&site, &empty, options, collapse_hom_ref, capsule)?;
        }
        return Ok(());
    }
    for (sample_idx, sample) in record.samples().values().enumerate() {
        let Some((_, capsule)) = capsules.get_mut(sample_idx) else {
            break;
        };
        let parsed = ParsedSampleFields::parse(&sample)?;
        let fields = if let Some(remap) = &site.old_to_new_allele {
            parsed.remap_allele_order(remap, site.effective_total_alts)
        } else {
            parsed
        };
        apply_site_to_sample(&site, &fields, options, collapse_hom_ref, capsule)?;
    }
    Ok(())
}

fn extract_site_context(
    record: &vcf::variant::RecordBuf,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
) -> Result<SiteContext, CoreError> {
    let contig = contigs.register(record.reference_sequence_name())?;
    let is_mito = contigs.is_mitochondrial(contig);
    let pos_1based = record
        .variant_start()
        .map(usize::from)
        .ok_or_else(|| CoreError::Codec("VCF record missing POS".to_owned()))?;
    let pos_0based =
        u32::try_from(pos_1based.saturating_sub(1)).map_err(|_| CoreError::IntegerOverflow {
            context: "VCF POS (u32)",
        })?;
    let ref_bases = record.reference_bases().as_bytes().to_ascii_uppercase();
    let alts: Vec<String> = record
        .alternate_bases()
        .as_ref()
        .iter()
        .filter_map(Clone::clone)
        .collect();
    let (real_alts, gvcf_non_ref, old_to_new_allele, effective_total_alts) =
        partition_gvcf_alts(&alts)?;
    let line_tag = state.tag_for_locus(contig, pos_0based, real_alts.len());

    let filter: Vec<String> = if record.filters().is_pass() {
        vec!["PASS".to_owned()]
    } else {
        record.filters().as_ref().iter().cloned().collect()
    };
    let record_id = if record.ids().as_ref().is_empty() {
        None
    } else {
        Some(
            record
                .ids()
                .as_ref()
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>()
                .join(";"),
        )
    };
    let mut ctx = SiteContext {
        contig,
        pos_0based,
        ref_bases,
        alts,
        real_alts,
        gvcf_non_ref,
        old_to_new_allele,
        effective_total_alts,
        line_tag,
        filter,
        record_id,
        qual: record.quality_score(),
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
    parse_site_info(record.info(), &mut ctx);
    Ok(ctx)
}

type PartitionedAlts = (Vec<String>, Option<String>, Option<Vec<Option<u16>>>, u16);

fn partition_gvcf_alts(alts: &[String]) -> Result<PartitionedAlts, CoreError> {
    let mut real_alts = Vec::with_capacity(alts.len());
    let mut gvcf_non_ref: Option<String> = None;
    let mut gvcf_positions = Vec::new();
    for (idx, alt) in alts.iter().enumerate() {
        if is_gvcf_symbolic_alt(alt) {
            if gvcf_non_ref.is_none() {
                gvcf_non_ref = Some(alt.clone());
            }
            gvcf_positions.push(idx);
        } else {
            real_alts.push(alt.clone());
        }
    }
    let real_ct = u16::try_from(real_alts.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "VCF ALT count (u16)",
    })?;
    let gvcf_slot = u16::from(!real_alts.is_empty() && gvcf_non_ref.is_some());
    let effective_total_alts =
        real_ct
            .checked_add(gvcf_slot)
            .ok_or(CoreError::IntegerOverflow {
                context: "VCF effective ALT count (u16)",
            })?;

    let needs_remap = !real_alts.is_empty()
        && !gvcf_positions.is_empty()
        && (gvcf_positions.len() > 1 || gvcf_positions.first().copied() != Some(alts.len() - 1));
    let remap = if needs_remap {
        let mut map = Vec::with_capacity(alts.len().saturating_add(1));
        map.push(Some(0));
        let mut next_real: u16 = 1;
        let trailing_gvcf_idx = real_ct.saturating_add(1);
        for alt in alts {
            if is_gvcf_symbolic_alt(alt) {
                map.push(Some(trailing_gvcf_idx));
            } else {
                map.push(Some(next_real));
                next_real = next_real.saturating_add(1);
            }
        }
        Some(map)
    } else {
        None
    };
    Ok((real_alts, gvcf_non_ref, remap, effective_total_alts))
}

fn parse_site_info(info: &vcf::variant::record_buf::Info, ctx: &mut SiteContext) {
    for (key, opt_val) in info.keys().zip(info.values()) {
        let k = key.as_str();
        let Some(val) = opt_val else {
            continue;
        };
        match k {
            "END" => {
                ctx.info_end = info_val_u32(val);
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}END"), info_val_to_ext(val)));
            }
            "DP" => {
                ctx.info_dp = info_val_u32(val);
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}DP"), info_val_to_ext(val)));
            }
            "SVLEN" => {
                ctx.info_svlen = info_val_i32(val);
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}SVLEN"), info_val_to_ext(val)));
            }
            "AF" => {
                ctx.info_af = info_val_f64(val);
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}AF"), info_val_to_ext(val)));
            }
            "SVTYPE" => {
                ctx.info_svtype = info_val_str(val);
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}SVTYPE"), info_val_to_ext(val)));
            }
            "SVCLAIM" => {
                ctx.info_svclaim = info_val_str(val).as_deref().and_then(parse_svclaim_str);
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}SVCLAIM"), info_val_to_ext(val)));
            }
            "SOMATIC" => ctx.info_somatic = true,
            "M5mC" | "M5MC" => ctx.info_m5mc = info_val_mod_u8(val),
            "M5hmC" | "M5HMC" => ctx.info_m5hmc = info_val_mod_u8(val),
            _ if !STANDARD_INFO_KEYS.contains(&k) => {
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}{k}"), info_val_to_ext(val)));
            }
            _ => {}
        }
    }
}

fn is_pure_ref_block(site: &SiteContext, fields: &ParsedSampleFields) -> bool {
    let only_ref_alt = site.alts.is_empty()
        || site
            .alts
            .iter()
            .all(|a| is_gvcf_symbolic_alt(a) || a == ".");
    only_ref_alt
        && (fields.ref_block_len.is_some() || site.info_end.is_some() || !site.alts.is_empty())
}

fn apply_site_to_sample(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    capsule: &mut WarpCapsuleData,
) -> Result<(), CoreError> {
    let effective_dp = if fields.dp > 0 {
        fields.dp
    } else {
        site.info_dp.unwrap_or(0)
    };
    if is_pure_ref_block(site, fields) {
        let ref_len = u32::try_from(site.ref_bases.len().max(1)).unwrap_or(1);
        let end_0based_excl = fields
            .ref_block_len
            .filter(|&len| len > 0)
            .map(|len| site.pos_0based.saturating_add(len))
            .or_else(|| site.info_end.filter(|&end| end > site.pos_0based))
            .unwrap_or_else(|| site.pos_0based.saturating_add(ref_len));
        let min_dp = fields.min_dp.unwrap_or(effective_dp);
        let min_gq = fields.gq;
        let band = if fields.gt.is_hom_ref() {
            CallabilityBand::from_gq_dp(min_gq, min_dp, options.min_dp)
        } else {
            CallabilityBand::Band0Uncallable
        };
        push_or_coalesce_ref_block(
            &mut capsule.ref_blocks,
            ReferenceBlockInterval {
                contig: site.contig,
                start_0based: site.pos_0based,
                end_0based_excl,
                band,
                min_dp,
                min_gq,
            },
            false,
        );
        return Ok(());
    }

    let is_somatic = options.partition == PartitionKind::SomaticDisjoint
        || site.info_somatic
        || fields.somatic_flag;
    let partition = if is_somatic {
        PartitionKind::SomaticDisjoint
    } else {
        PartitionKind::GermlineDiploid
    };

    if collapse_hom_ref && can_collapse_pure_hom_ref(site, fields, effective_dp, partition) {
        let ref_len = u32::try_from(site.ref_bases.len().max(1)).unwrap_or(1);
        let end_0based_excl = site
            .info_end
            .filter(|&end| end > site.pos_0based)
            .unwrap_or_else(|| site.pos_0based.saturating_add(ref_len));
        let min_dp = fields.min_dp.unwrap_or(effective_dp);
        let band = CallabilityBand::from_gq_dp(fields.gq, min_dp, options.min_dp);
        push_or_coalesce_ref_block(
            &mut capsule.ref_blocks,
            ReferenceBlockInterval {
                contig: site.contig,
                start_0based: site.pos_0based,
                end_0based_excl,
                band,
                min_dp,
                min_gq: fields.gq,
            },
            true,
        );
        return Ok(());
    }

    for (idx_0, alt_str) in site.real_alts.iter().enumerate() {
        let alt_idx_1based =
            u16::try_from(idx_0.saturating_add(1)).map_err(|_| CoreError::IntegerOverflow {
                context: "VCF ALT index (u16)",
            })?;
        emit_alt_record(
            site,
            fields,
            options,
            alt_str,
            alt_idx_1based,
            effective_dp,
            partition,
            capsule,
        )?;
    }
    Ok(())
}

fn can_collapse_pure_hom_ref(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    effective_dp: u32,
    partition: PartitionKind,
) -> bool {
    if !fields.gt.is_hom_ref() || partition != PartitionKind::GermlineDiploid {
        return false;
    }
    if fields.m5mc.is_some()
        || site.info_m5mc.is_some()
        || fields.m5hmc.is_some()
        || site.info_m5hmc.is_some()
    {
        return false;
    }
    if site.is_mito && (fields.heteroplasmy.is_some() || fields.vaf.is_some()) {
        return false;
    }
    for idx_0 in 0..site.real_alts.len() {
        let Ok(alt_1based) = u16::try_from(idx_0.saturating_add(1)) else {
            return false;
        };
        let ad_alt = if fields.has_local_fields {
            fields
                .laa
                .iter()
                .position(|&a| a == alt_1based)
                .and_then(|p| fields.lad.get(p.saturating_add(1)).copied())
                .unwrap_or(0)
        } else {
            fields.ad.get(usize::from(alt_1based)).copied().unwrap_or(0)
        };
        let vaf_bps = compute_vaf_bps(ad_alt, effective_dp);
        if ad_alt >= 2 || vaf_bps >= 300 {
            return false;
        }
        if site.is_mito && ad_alt > 0 {
            return false;
        }
    }
    true
}

fn resolve_alt_allele(
    site: &SiteContext,
    alt_str: &str,
) -> Result<(bool, Vec<u8>, LocusAnchor, AllelePayload, AlleleFlags), CoreError> {
    let is_sym_sv = is_symbolic_sv_alt(alt_str);
    let alt_bases = normalize_alt_bytes(alt_str);
    if is_sym_sv {
        let (anchor, payload, flags) = build_symbolic_sv_allele(&SymbolicSvInput {
            contig: site.contig,
            pos_0based: site.pos_0based,
            ref_bases: &site.ref_bases,
            alt_str,
            info_end: site.info_end,
            info_svlen: site.info_svlen,
            info_svtype: site.info_svtype.as_deref(),
            info_svclaim: site.info_svclaim,
        });
        return Ok((true, alt_bases, anchor, payload, flags));
    }
    let ref_len = u32::try_from(site.ref_bases.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "VCF REF length (u32)",
    })?;
    let anchor = LocusAnchor::Linear {
        contig: site.contig,
        pos_0based: site.pos_0based,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: site.ref_bases.clone(),
        alt_bases: alt_bases.clone(),
    };
    let flags = compute_linear_allele_flags(site.pos_0based, &site.ref_bases, &alt_bases, alt_str);
    Ok((false, alt_bases, anchor, payload, flags))
}

fn build_record_ext_tags(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    alt_str: &str,
    is_sym_sv: bool,
) -> Vec<(String, ExtTagValue)> {
    let mut ext_tags = site.info_ext_tags.clone();
    ext_tags.extend(fields.ext_tags.iter().cloned());
    if let Some(line_id) = site.line_tag {
        ext_tags.push((TAG_LINE_ID.to_owned(), ExtTagValue::Int(line_id)));
    }
    if let Some(gvcf_tok) = &site.gvcf_non_ref {
        ext_tags.push((TAG_GVCF_ALT.to_owned(), ExtTagValue::Str(gvcf_tok.clone())));
    }
    if is_sym_sv {
        ext_tags.push((TAG_SYM_ALT.to_owned(), ExtTagValue::Str(alt_str.to_owned())));
        if let Ok(orig_ref) = std::str::from_utf8(&site.ref_bases) {
            ext_tags.push((
                TAG_ORIG_REF.to_owned(),
                ExtTagValue::Str(orig_ref.to_owned()),
            ));
        }
    }
    ext_tags
}

#[allow(clippy::too_many_arguments)]
fn emit_alt_record(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    options: &VcfIngestOptions,
    alt_str: &str,
    alt_idx_1based: u16,
    effective_dp: u32,
    partition: PartitionKind,
    capsule: &mut WarpCapsuleData,
) -> Result<(), CoreError> {
    let (is_sym_sv, alt_bases, anchor, payload, flags) = resolve_alt_allele(site, alt_str)?;
    let allele_uid = AlleleUid::compute(options.coord_system, &anchor, &payload);
    let (local_alleles, alt_depth) =
        fields.resolve_local_projection_with_alts(alt_idx_1based, site.effective_total_alts)?;
    let dosage = fields.gt.alt_dosage_for(alt_idx_1based);

    if fields.gt.is_hom_ref()
        && let Some(ad_alt) = alt_depth
        && let Some(witness) = build_witness(
            allele_uid,
            site.contig,
            site.pos_0based,
            ad_alt,
            effective_dp,
        )
    {
        capsule.witnesses.push(witness);
    }

    if dosage > 0
        && partition == PartitionKind::GermlineDiploid
        && let Some(span) = compute_spanning_deletion(
            site.contig,
            site.pos_0based,
            &site.ref_bases,
            &alt_bases,
            alt_str,
            site.info_end,
            site.info_svlen,
            allele_uid,
            fields.gt.is_hom_alt(alt_idx_1based),
        )
    {
        capsule.spanning_deletions.push(span);
    }

    let derived_vaf = derive_vaf(fields.vaf.or(site.info_af), alt_depth, effective_dp);
    let somatic_vaf = (partition == PartitionKind::SomaticDisjoint)
        .then(|| derived_vaf.map(LogMicroVaf::from_fraction))
        .flatten();
    let heteroplasmy = site
        .is_mito
        .then(|| {
            fields
                .heteroplasmy
                .or(derived_vaf)
                .filter(|&f| f > 0.0)
                .map(LogHeteroplasmy::from_fraction)
        })
        .flatten();

    let should_emit = matches!(options.mode, CapsuleMode::LosslessClinical)
        || dosage > 0
        || somatic_vaf.is_some()
        || heteroplasmy.is_some()
        || (fields.gt.is_hom_ref() && alt_depth.is_some_and(|ad| ad >= 2));
    if !should_emit {
        if fields.gt.is_hom_ref() && alt_idx_1based == 1 {
            push_or_coalesce_ref_block(
                &mut capsule.ref_blocks,
                ReferenceBlockInterval {
                    contig: site.contig,
                    start_0based: site.pos_0based,
                    end_0based_excl: site.pos_0based.saturating_add(1),
                    band: CallabilityBand::from_gq_dp(fields.gq, effective_dp, options.min_dp),
                    min_dp: effective_dp,
                    min_gq: fields.gq,
                },
                true,
            );
        }
        return Ok(());
    }

    let ext_tags = build_record_ext_tags(site, fields, alt_str, is_sym_sv);
    capsule.records.push(CapsuleVariantRecord {
        allele_uid,
        anchor,
        payload,
        flags,
        partition,
        gt: fields.gt.clone(),
        phase: fields.phase.clone(),
        filter: site.filter.clone(),
        gq: fields.gq,
        dp: effective_dp,
        alt_depth,
        somatic_vaf,
        heteroplasmy,
        local_alleles,
        source_alt_index: alt_idx_1based,
        record_id: site.record_id.clone(),
        qual: site.qual,
        m5mc: fields.m5mc.or(site.info_m5mc),
        m5hmc: fields.m5hmc.or(site.info_m5hmc),
        ploidy_override: None,
        ext_tags,
    });
    Ok(())
}

fn derive_vaf(explicit: Option<f64>, alt_depth: Option<u32>, dp: u32) -> Option<f64> {
    if let Some(v) = explicit {
        return Some(v);
    }
    let ad = alt_depth?;
    if dp == 0 {
        return None;
    }
    Some(f64::from(ad) / f64::from(dp))
}
