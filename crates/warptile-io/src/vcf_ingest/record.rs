//! Per-record `VCF`/`GVCF`/`BCF` conversion into `.warp` records, reference blocks, spanning
//! deletions, and sub-threshold witnesses.

use noodles::vcf;
use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId,
    CoreError, ExtTagValue, LocusAnchor, LogHeteroplasmy, LogMicroVaf, PartitionKind,
    ReferenceBlockInterval, SpanningDeletionInterval, SubthresholdWitness, WINDOW_SIZE_BP,
};

use super::VcfIngestOptions;
use crate::contig::ContigRegistry;
use crate::vcf_tags::{
    INFO_EXT_PREFIX, ParsedSampleFields, STANDARD_INFO_KEYS, info_val_f64, info_val_i32,
    info_val_mod_u8, info_val_to_ext, info_val_u32,
};

/// Minimum deleted base count (`ref_len - alt_len`) triggering a [`SpanningDeletionInterval`].
const SPANNING_DEL_MIN_BP: usize = 2;
/// Minimum length delta classifying an indel/symbolic allele as an SV (`>= 50 bp`).
const SV_MIN_BP: usize = 50;

struct SiteContext {
    contig: ContigId,
    pos_0based: u32,
    ref_bases: Vec<u8>,
    alts: Vec<String>,
    filter: Vec<String>,
    record_id: Option<String>,
    qual: Option<f32>,
    info_end: Option<u32>,
    info_dp: Option<u32>,
    info_svlen: Option<i32>,
    info_af: Option<f64>,
    info_somatic: bool,
    info_m5mc: Option<u8>,
    info_m5hmc: Option<u8>,
    info_ext_tags: Vec<(String, ExtTagValue)>,
    is_mito: bool,
}

pub(super) fn ingest_record_buf(
    record: &vcf::variant::RecordBuf,
    options: &VcfIngestOptions,
    contigs: &mut ContigRegistry,
    capsules: &mut [(String, WarpCapsuleData)],
) -> Result<(), CoreError> {
    let site = extract_site_context(record, contigs)?;
    let sample_count = record.samples().values().count();
    if sample_count == 0 {
        if let Some((_, capsule)) = capsules.first_mut() {
            let empty = ParsedSampleFields::default();
            apply_site_to_sample(&site, &empty, options, capsule)?;
        }
        return Ok(());
    }
    for (sample_idx, sample) in record.samples().values().enumerate() {
        let Some((_, capsule)) = capsules.get_mut(sample_idx) else {
            break;
        };
        let fields = ParsedSampleFields::parse(&sample)?;
        apply_site_to_sample(&site, &fields, options, capsule)?;
    }
    Ok(())
}

fn extract_site_context(
    record: &vcf::variant::RecordBuf,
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
        filter,
        record_id,
        qual: record.quality_score(),
        info_end: None,
        info_dp: None,
        info_svlen: None,
        info_af: None,
        info_somatic: false,
        info_m5mc: None,
        info_m5hmc: None,
        info_ext_tags: Vec::new(),
        is_mito,
    };
    parse_site_info(record.info(), &mut ctx);
    Ok(ctx)
}

fn parse_site_info(info: &vcf::variant::record_buf::Info, ctx: &mut SiteContext) {
    for (key, opt_val) in info.keys().zip(info.values()) {
        let k = key.as_str();
        let Some(val) = opt_val else {
            continue;
        };
        match k {
            "END" => ctx.info_end = info_val_u32(val),
            "DP" => ctx.info_dp = info_val_u32(val),
            "SVLEN" => ctx.info_svlen = info_val_i32(val),
            "AF" => ctx.info_af = info_val_f64(val),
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
            .all(|a| a == "<*>" || a == "<NON_REF>" || a == ".");
    only_ref_alt
        && (fields.ref_block_len.is_some() || site.info_end.is_some() || !site.alts.is_empty())
}

fn apply_site_to_sample(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    options: &VcfIngestOptions,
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
        capsule.ref_blocks.push(ReferenceBlockInterval {
            contig: site.contig,
            start_0based: site.pos_0based,
            end_0based_excl,
            band,
            min_dp,
            min_gq,
        });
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

    for (idx_0, alt_str) in site.alts.iter().enumerate() {
        if alt_str == "<NON_REF>" || alt_str == "<*>" {
            continue;
        }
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
    let ref_len = u32::try_from(site.ref_bases.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "VCF REF length (u32)",
    })?;
    let alt_bases = if alt_str.starts_with('<') || alt_str == "*" {
        alt_str.as_bytes().to_vec()
    } else {
        alt_str.as_bytes().to_ascii_uppercase()
    };
    let anchor = LocusAnchor::Linear {
        contig: site.contig,
        pos_0based: site.pos_0based,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: site.ref_bases.clone(),
        alt_bases: alt_bases.clone(),
    };
    let allele_uid = AlleleUid::compute(options.coord_system, &anchor, &payload);
    let flags = compute_allele_flags(site.pos_0based, &site.ref_bases, &alt_bases, alt_str);
    let (local_alleles, alt_depth) = fields.resolve_local_projection(alt_idx_1based)?;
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

    if dosage > 0 && partition == PartitionKind::GermlineDiploid {
        maybe_push_spanning_deletion(
            site,
            &alt_bases,
            alt_str,
            allele_uid,
            fields.gt.is_hom_alt(alt_idx_1based),
            capsule,
        );
    }

    let should_emit = matches!(options.mode, CapsuleMode::LosslessClinical)
        || dosage > 0
        || (fields.gt.is_hom_ref() && alt_depth.is_some_and(|ad| ad >= 2));
    if !should_emit {
        if fields.gt.is_hom_ref() && alt_idx_1based == 1 {
            capsule.ref_blocks.push(ReferenceBlockInterval {
                contig: site.contig,
                start_0based: site.pos_0based,
                end_0based_excl: site.pos_0based.saturating_add(1),
                band: CallabilityBand::from_gq_dp(fields.gq, effective_dp, options.min_dp),
                min_dp: effective_dp,
                min_gq: fields.gq,
            });
        }
        return Ok(());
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
    let mut ext_tags = site.info_ext_tags.clone();
    ext_tags.extend(fields.ext_tags.iter().cloned());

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

fn compute_allele_flags(
    pos_0based: u32,
    ref_bases: &[u8],
    alt_bases: &[u8],
    alt_str: &str,
) -> AlleleFlags {
    let mut flags = AlleleFlags::empty();
    if alt_str == "*" {
        flags |= AlleleFlags::IS_SPANNING_DEL_STAR;
    } else if alt_str.starts_with('<') {
        flags |= AlleleFlags::IS_SV;
    } else if ref_bases.len() == 1 && alt_bases.len() == 1 {
        flags |= AlleleFlags::IS_SNV;
    } else if ref_bases.len().abs_diff(alt_bases.len()) >= SV_MIN_BP {
        flags |= AlleleFlags::IS_SV;
    }
    let ref_len = u32::try_from(ref_bases.len()).unwrap_or(u32::MAX);
    let end_incl = pos_0based.saturating_add(ref_len.saturating_sub(1));
    if (pos_0based / WINDOW_SIZE_BP) != (end_incl / WINDOW_SIZE_BP) {
        flags |= AlleleFlags::IS_BOUNDARY_CROSSING;
    }
    flags
}

fn build_witness(
    allele_uid: AlleleUid,
    contig: ContigId,
    pos_0based: u32,
    ad_alt: u32,
    dp: u32,
) -> Option<SubthresholdWitness> {
    let vaf_bps_u64 = if dp > 0 {
        (u64::from(ad_alt).saturating_mul(10_000) / u64::from(dp)).min(u64::from(u16::MAX))
    } else {
        0
    };
    let ad_u16 = u16::try_from(ad_alt).unwrap_or(u16::MAX);
    let dp_u16 = u16::try_from(dp).unwrap_or(u16::MAX);
    let vaf_bps = u16::try_from(vaf_bps_u64).unwrap_or(u16::MAX);
    SubthresholdWitness::qualifies(ad_u16, vaf_bps).then_some(SubthresholdWitness {
        allele_uid,
        contig,
        pos_0based,
        ad_alt: ad_u16,
        dp: dp_u16,
        vaf_bps,
    })
}

fn maybe_push_spanning_deletion(
    site: &SiteContext,
    alt_bases: &[u8],
    alt_str: &str,
    origin_allele: AlleleUid,
    is_hom: bool,
    capsule: &mut WarpCapsuleData,
) {
    if alt_str == "<DEL>" {
        let del_bp = site
            .info_svlen
            .filter(|&len| len < 0)
            .map(i32::unsigned_abs)
            .or_else(|| {
                site.info_end
                    .and_then(|end| end.checked_sub(site.pos_0based.saturating_add(1)))
            });
        if let Some(n) = del_bp
            && usize::try_from(n).unwrap_or(usize::MAX) >= SPANNING_DEL_MIN_BP
        {
            let start = site.pos_0based.saturating_add(1);
            capsule.spanning_deletions.push(SpanningDeletionInterval {
                contig: site.contig,
                start_0based: start,
                end_0based_excl: start.saturating_add(n),
                is_hom,
                origin_allele,
            });
        }
        return;
    }
    if alt_str.starts_with('<') || alt_str == "*" {
        return;
    }
    let del_bp = site.ref_bases.len().saturating_sub(alt_bases.len());
    if del_bp >= SPANNING_DEL_MIN_BP {
        let ref_len = u32::try_from(site.ref_bases.len()).unwrap_or(u32::MAX);
        capsule.spanning_deletions.push(SpanningDeletionInterval {
            contig: site.contig,
            start_0based: site.pos_0based.saturating_add(1),
            end_0based_excl: site.pos_0based.saturating_add(ref_len),
            is_hom,
            origin_allele,
        });
    }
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
