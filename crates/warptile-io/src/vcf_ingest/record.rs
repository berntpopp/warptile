//! Per-record `VCF`/`GVCF`/`BCF` conversion into `.warp` records, reference blocks, spanning
//! deletions, and sub-threshold witnesses.

use noodles::vcf;
use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_core::{
    CallabilityBand, CapsuleVariantRecord, CoreError, ExtTagValue, LogHeteroplasmy, LogMicroVaf,
    PartitionKind, ReferenceBlockInterval,
};

use super::VcfIngestOptions;
use super::bulk::normalize_band_for_profile;
use super::site::{IngestStreamState, PrecomputedAlt, SiteContext, extract_site_context};
use super::sv::{
    build_witness, compute_spanning_deletion, compute_vaf_bps, is_gvcf_symbolic_alt,
    push_or_coalesce_ref_block,
};
use crate::contig::ContigRegistry;
use crate::vcf_tags::{ParsedSampleFields, TAG_GVCF_ALT, TAG_LINE_ID, TAG_ORIG_REF, TAG_SYM_ALT};

pub(super) fn ingest_record_buf(
    record: &vcf::variant::RecordBuf,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
    capsules: &mut [(String, WarpCapsuleData)],
) -> Result<(), CoreError> {
    let site = extract_site_context(record, options, state, contigs)?;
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

pub(super) fn is_pure_ref_block(site: &SiteContext, fields: &ParsedSampleFields) -> bool {
    let only_ref_alt = site.alts.is_empty()
        || site
            .alts
            .iter()
            .all(|a| is_gvcf_symbolic_alt(a) || a == ".");
    only_ref_alt
        && (fields.ref_block_len.is_some() || site.info_end.is_some() || !site.alts.is_empty())
}

pub(super) fn apply_site_to_sample(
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
        emit_pure_ref_block(site, fields, options, effective_dp, capsule);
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

    if collapse_hom_ref && can_skip_missing_germline(site, fields, partition) {
        return Ok(());
    }
    if collapse_hom_ref && can_collapse_pure_hom_ref(site, fields, options, effective_dp, partition)
    {
        emit_collapsed_hom_ref(site, fields, options, effective_dp, capsule);
        return Ok(());
    }

    for alt in &site.precomputed_alts {
        emit_alt_record(
            site,
            fields,
            options,
            collapse_hom_ref,
            alt,
            effective_dp,
            partition,
            capsule,
        )?;
    }
    Ok(())
}

fn emit_pure_ref_block(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    options: &VcfIngestOptions,
    effective_dp: u32,
    capsule: &mut WarpCapsuleData,
) {
    let ref_len = u32::try_from(site.ref_bases.len().max(1)).unwrap_or(1);
    let end_0based_excl = fields
        .ref_block_len
        .filter(|&len| len > 0)
        .map(|len| site.pos_0based.saturating_add(len))
        .or_else(|| site.info_end.filter(|&end| end > site.pos_0based))
        .unwrap_or_else(|| site.pos_0based.saturating_add(ref_len));
    let min_dp = fields.min_dp.unwrap_or(effective_dp);
    let min_gq = fields.gq;
    let raw_band = if fields.gt.is_hom_ref() {
        CallabilityBand::from_gq_dp(min_gq, min_dp, options.min_dp)
    } else {
        CallabilityBand::Band0Uncallable
    };
    let band = normalize_band_for_profile(raw_band, options.storage_profile);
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
}

fn emit_collapsed_hom_ref(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    options: &VcfIngestOptions,
    effective_dp: u32,
    capsule: &mut WarpCapsuleData,
) {
    let ref_len = u32::try_from(site.ref_bases.len().max(1)).unwrap_or(1);
    let end_0based_excl = site
        .info_end
        .filter(|&end| end > site.pos_0based)
        .unwrap_or_else(|| site.pos_0based.saturating_add(ref_len));
    let min_dp = fields.min_dp.unwrap_or(effective_dp);
    let band = normalize_band_for_profile(
        CallabilityBand::from_gq_dp(fields.gq, min_dp, options.min_dp),
        options.storage_profile,
    );
    if band != CallabilityBand::Band0Uncallable {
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
    }
}

fn can_skip_missing_germline(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    partition: PartitionKind,
) -> bool {
    fields.gt.called_ploidy() == 0
        && partition == PartitionKind::GermlineDiploid
        && fields.m5mc.is_none()
        && site.info_m5mc.is_none()
        && fields.m5hmc.is_none()
        && site.info_m5hmc.is_none()
        && !(site.is_mito && (fields.heteroplasmy.is_some() || fields.vaf.is_some()))
}

fn can_collapse_pure_hom_ref(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    options: &VcfIngestOptions,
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
    if options.storage_profile.is_gt_only() {
        return true;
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
    collapse_hom_ref: bool,
    alt: &PrecomputedAlt,
    effective_dp: u32,
    partition: PartitionKind,
    capsule: &mut WarpCapsuleData,
) -> Result<(), CoreError> {
    let alt_idx_1based = alt.alt_idx_1based;
    let allele_uid = alt.allele_uid;
    let (local_alleles, alt_depth) =
        fields.resolve_local_projection_with_alts(alt_idx_1based, site.effective_total_alts)?;
    let dosage = fields.gt.alt_dosage_for(alt_idx_1based);

    record_side_observations(
        site,
        fields,
        alt,
        dosage,
        alt_depth,
        effective_dp,
        partition,
        capsule,
    );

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

    let is_hom_ref_witness = fields.gt.is_hom_ref()
        && alt_depth.is_some_and(|ad| ad >= 2 || compute_vaf_bps(ad, effective_dp) >= 300);
    let should_emit = (!collapse_hom_ref && matches!(options.mode, CapsuleMode::LosslessClinical))
        || dosage > 0
        || somatic_vaf.is_some()
        || heteroplasmy.is_some()
        || is_hom_ref_witness
        || fields.m5mc.is_some()
        || fields.m5hmc.is_some()
        || site.info_m5mc.is_some()
        || site.info_m5hmc.is_some();
    if !should_emit {
        if fields.gt.is_hom_ref() && alt_idx_1based == 1 {
            let band = normalize_band_for_profile(
                CallabilityBand::from_gq_dp(fields.gq, effective_dp, options.min_dp),
                options.storage_profile,
            );
            if !collapse_hom_ref || band != CallabilityBand::Band0Uncallable {
                push_or_coalesce_ref_block(
                    &mut capsule.ref_blocks,
                    ReferenceBlockInterval {
                        contig: site.contig,
                        start_0based: site.pos_0based,
                        end_0based_excl: site.pos_0based.saturating_add(1),
                        band,
                        min_dp: effective_dp,
                        min_gq: fields.gq,
                    },
                    true,
                );
            }
        }
        return Ok(());
    }

    let ext_tags = build_record_ext_tags(site, fields, &alt.alt_str, alt.is_sym_sv);
    capsule.records.push(CapsuleVariantRecord {
        allele_uid,
        anchor: alt.anchor.clone(),
        payload: alt.payload.clone(),
        flags: alt.flags,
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

#[allow(clippy::too_many_arguments)]
fn record_side_observations(
    site: &SiteContext,
    fields: &ParsedSampleFields,
    alt: &PrecomputedAlt,
    dosage: u8,
    alt_depth: Option<u32>,
    effective_dp: u32,
    partition: PartitionKind,
    capsule: &mut WarpCapsuleData,
) {
    if fields.gt.is_hom_ref()
        && let Some(ad_alt) = alt_depth
        && let Some(witness) = build_witness(
            alt.allele_uid,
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
            &alt.alt_bases,
            &alt.alt_str,
            site.info_end,
            site.info_svlen,
            alt.allele_uid,
            fields.gt.is_hom_alt(alt.alt_idx_1based),
        )
    {
        capsule.spanning_deletions.push(span);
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
