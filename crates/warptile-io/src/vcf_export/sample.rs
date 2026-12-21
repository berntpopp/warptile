//! Per-sample `VCF`/`BCF` `FORMAT` reconstruction: haploid & diploid `AD`/`PL` vs `VCFv4.5`
//! `LAA`/`LAD`/`LPL` (`LAA=.` on `0/0`), safe `<NON_REF>` clipping, and multi-allelic `GT`/`AD`
//! merging.

use noodles::vcf;
use noodles::vcf::header::record::value::Map;
use noodles::vcf::header::record::value::map::Format;
use noodles::vcf::header::record::value::map::format::{
    Number as FormatNumber, Type as FormatType,
};
use noodles::vcf::variant::record_buf::Samples;
use noodles::vcf::variant::record_buf::samples::Keys as SampleKeys;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use warptile_core::{CapsuleVariantRecord, CoreError, GenotypeCall, LocalAlleleProjection};

use super::{AdPlMode, VcfExportOptions};
use crate::vcf_tags::{FORMAT_EXT_PREFIX, call_to_noodles_gt, ext_to_sample_val, f64_to_f32};

pub(super) fn build_variant_sample(
    recs: &[&CapsuleVariantRecord],
    primary: &CapsuleVariantRecord,
    total_alts: u16,
    header: &vcf::Header,
    options: VcfExportOptions,
) -> Result<Samples, CoreError> {
    let mut keys: Vec<String> = Vec::new();
    let mut vals: Vec<Option<SampleValue>> = Vec::new();

    let merged_gt = merge_group_genotype(recs, primary, total_alts);
    let max_gq = recs.iter().map(|r| r.gq).max().unwrap_or(primary.gq);
    let max_dp = recs.iter().map(|r| r.dp).max().unwrap_or(primary.dp);

    keys.push("GT".to_owned());
    vals.push(Some(SampleValue::Genotype(call_to_noodles_gt(&merged_gt))));
    keys.push("GQ".to_owned());
    vals.push(Some(SampleValue::Integer(i32::from(max_gq))));
    keys.push("DP".to_owned());
    vals.push(Some(SampleValue::Integer(
        i32::try_from(max_dp).unwrap_or(i32::MAX),
    )));

    if let Some(proj) = &primary.local_alleles {
        append_ad_pl_fields(
            proj, &merged_gt, total_alts, header, options, &mut keys, &mut vals,
        )?;
    } else {
        append_fallback_ad_or_local_laa(
            recs, &merged_gt, total_alts, max_dp, header, options, &mut keys, &mut vals,
        );
    }

    append_phase_and_extra_sample_fields(primary, &mut keys, &mut vals);
    let sample_keys: SampleKeys = keys.into_iter().collect();
    Ok(Samples::new(sample_keys, vec![vals]))
}

fn merge_group_genotype(
    recs: &[&CapsuleVariantRecord],
    primary: &CapsuleVariantRecord,
    total_alts: u16,
) -> GenotypeCall {
    if recs.len() <= 1 || primary.local_alleles.is_some() {
        let mut gt = primary.gt.clone();
        for slot in &mut gt.alleles {
            if let Some(a) = *slot
                && a > total_alts
            {
                *slot = Some(0);
            }
        }
        return gt;
    }

    let is_haploid = recs.iter().all(|r| r.gt.alleles.len() == 1);
    if is_haploid {
        for (idx, rec) in recs.iter().enumerate() {
            let own_alt = rec.source_alt_index.max(1);
            if rec.gt.alt_dosage_for(own_alt) >= 1 {
                let merged_alt = u16::try_from(idx.saturating_add(1)).unwrap_or(1);
                return GenotypeCall::haploid(Some(merged_alt.min(total_alts)));
            }
        }
        let any_called = recs.iter().any(|r| r.gt.called_ploidy() > 0);
        return GenotypeCall::haploid(any_called.then_some(0));
    }

    let phased = recs.iter().any(|r| r.gt.phased || r.phase.phased);
    if phased {
        let mut slots: [Option<u16>; 2] = [None, None];
        let mut assigned = [false; 2];
        for (idx, rec) in recs.iter().enumerate() {
            let own_alt = rec.source_alt_index.max(1);
            let merged_alt = u16::try_from(idx.saturating_add(1))
                .unwrap_or(1)
                .min(total_alts);
            for h in 0..2 {
                if !assigned.get(h).copied().unwrap_or(true)
                    && rec.gt.alleles.get(h).copied() == Some(Some(own_alt))
                {
                    if let Some(dst) = slots.get_mut(h) {
                        *dst = Some(merged_alt);
                    }
                    if let Some(flag) = assigned.get_mut(h) {
                        *flag = true;
                    }
                }
            }
        }
        let all_missing = recs.iter().all(|r| r.gt.called_ploidy() == 0);
        for h in 0..2 {
            if !assigned.get(h).copied().unwrap_or(true) && !all_missing {
                let has_call_at_h = recs
                    .iter()
                    .any(|r| r.gt.alleles.get(h).copied().flatten().is_some());
                if has_call_at_h && let Some(dst) = slots.get_mut(h) {
                    *dst = Some(0);
                }
            }
        }
        return GenotypeCall::diploid(slots[0], slots[1], true);
    }

    let mut called_alts: Vec<u16> = Vec::new();
    for (idx, rec) in recs.iter().enumerate() {
        let own_alt = rec.source_alt_index.max(1);
        let merged_alt = u16::try_from(idx.saturating_add(1))
            .unwrap_or(1)
            .min(total_alts);
        let dosage = rec.gt.alt_dosage_for(own_alt);
        for _ in 0..dosage {
            called_alts.push(merged_alt);
        }
    }
    match called_alts.as_slice() {
        [a1, a2, ..] => GenotypeCall::diploid(Some(*a1), Some(*a2), false),
        [a1] => {
            let has_missing = recs
                .iter()
                .any(|r| r.gt.alleles.iter().any(Option::is_none));
            let first = if has_missing { None } else { Some(0) };
            GenotypeCall::diploid(first, Some(*a1), false)
        }
        [] => {
            let all_missing = recs.iter().all(|r| r.gt.called_ploidy() == 0);
            if all_missing {
                GenotypeCall::diploid(None, None, false)
            } else {
                GenotypeCall::hom_ref(false)
            }
        }
    }
}

fn append_ad_pl_fields(
    raw_proj: &LocalAlleleProjection,
    gt: &GenotypeCall,
    total_alts: u16,
    header: &vcf::Header,
    options: VcfExportOptions,
    keys: &mut Vec<String>,
    vals: &mut Vec<Option<SampleValue>>,
) -> Result<(), CoreError> {
    let header_has_local = header.formats().contains_key("LAA")
        || header.formats().contains_key("LAD")
        || header.formats().contains_key("LPL");
    let header_has_global =
        header.formats().contains_key("AD") || header.formats().contains_key("PL");
    let emit_local = match options.ad_pl_mode {
        AdPlMode::LocalVcf45 => true,
        AdPlMode::GlobalAdPl => false,
        AdPlMode::Auto => header_has_local,
    };
    let emit_global = match options.ad_pl_mode {
        AdPlMode::GlobalAdPl => true,
        AdPlMode::LocalVcf45 => false,
        AdPlMode::Auto => header_has_global || !header_has_local,
    };

    let ploidy = infer_projection_ploidy(raw_proj, gt, total_alts);
    let proj = clip_projection_to_total_alts(raw_proj, total_alts, ploidy);

    if emit_global {
        let (ad, pl) = proj.reconstruct_global_with_ploidy(total_alts, ploidy)?;
        if !ad.is_empty() {
            keys.push("AD".to_owned());
            vals.push(Some(int_vec_sample_val(&ad)));
        }
        if !pl.is_empty() {
            keys.push("PL".to_owned());
            vals.push(Some(u16_vec_sample_val(&pl)));
        }
    }
    if emit_local {
        if !proj.laa.is_empty() {
            keys.push("LAA".to_owned());
            vals.push(Some(u16_vec_sample_val(&proj.laa)));
        } else if options.ad_pl_mode == AdPlMode::LocalVcf45
            || header.formats().contains_key("LAA")
            || !proj.lad.is_empty()
            || !proj.lpl.is_empty()
        {
            // VCFv4.5 §1.6.2: `0/0` (empty local alt set) MUST emit `LAA=.` when local tags are present.
            keys.push("LAA".to_owned());
            vals.push(None);
        }
        if !proj.lad.is_empty() {
            keys.push("LAD".to_owned());
            vals.push(Some(int_vec_sample_val(&proj.lad)));
        }
        if !proj.lpl.is_empty() {
            keys.push("LPL".to_owned());
            vals.push(Some(u16_vec_sample_val(&proj.lpl)));
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn append_fallback_ad_or_local_laa(
    recs: &[&CapsuleVariantRecord],
    gt: &GenotypeCall,
    total_alts: u16,
    max_dp: u32,
    header: &vcf::Header,
    options: VcfExportOptions,
    keys: &mut Vec<String>,
    vals: &mut Vec<Option<SampleValue>>,
) {
    let header_has_local = header.formats().contains_key("LAA")
        || header.formats().contains_key("LAD")
        || header.formats().contains_key("LPL");
    let emit_local = match options.ad_pl_mode {
        AdPlMode::LocalVcf45 => true,
        AdPlMode::GlobalAdPl => false,
        AdPlMode::Auto => header_has_local,
    };
    let emit_global = match options.ad_pl_mode {
        AdPlMode::GlobalAdPl => true,
        AdPlMode::LocalVcf45 => false,
        AdPlMode::Auto => header.formats().contains_key("AD") || !header_has_local,
    };

    let any_alt_depth = recs.iter().any(|r| r.alt_depth.is_some());
    if emit_global
        && any_alt_depth
        && (header.formats().contains_key("AD")
            || options.ad_pl_mode == AdPlMode::GlobalAdPl
            || recs.len() > 1)
    {
        let total_alleles = usize::from(total_alts).saturating_add(1);
        let mut ad = vec![0_u32; total_alleles];
        let mut alt_sum = 0_u32;
        for (idx, rec) in recs.iter().enumerate() {
            let d = rec.alt_depth.unwrap_or(0);
            alt_sum = alt_sum.saturating_add(d);
            if let Some(slot) = ad.get_mut(idx.saturating_add(1)) {
                *slot = d;
            }
        }
        if let Some(ref_slot) = ad.first_mut() {
            *ref_slot = max_dp.saturating_sub(alt_sum);
        }
        keys.push("AD".to_owned());
        vals.push(Some(int_vec_sample_val(&ad)));
    }

    if emit_local && gt.is_hom_ref() && options.ad_pl_mode == AdPlMode::LocalVcf45 {
        keys.push("LAA".to_owned());
        vals.push(None);
    }
}

fn infer_projection_ploidy(proj: &LocalAlleleProjection, gt: &GenotypeCall, total_alts: u16) -> u8 {
    if gt.alleles.len() != 1 {
        return 2;
    }
    let local_n = proj.laa.len().saturating_add(1);
    let max_global = usize::from(
        proj.laa
            .iter()
            .copied()
            .max()
            .unwrap_or(total_alts)
            .max(total_alts),
    );
    let lpl_fits_haploid = proj.lpl.len() <= local_n;
    let residual_fits_haploid = proj
        .residual_pl
        .iter()
        .all(|&(g_idx, _)| usize::from(g_idx) <= max_global);
    if lpl_fits_haploid && residual_fits_haploid {
        1
    } else {
        2
    }
}

/// Safely filters out-of-range local allele or residual `PL` entries (e.g., if a co-listed
/// `<NON_REF>`/`<*>` allele was stripped in quantized/custom records) so `reconstruct_global`
/// never errors on export.
fn clip_projection_to_total_alts(
    proj: &LocalAlleleProjection,
    total_alts: u16,
    ploidy: u8,
) -> LocalAlleleProjection {
    let total_alleles = usize::from(total_alts).saturating_add(1);
    let max_pl_len = if ploidy == 1 {
        total_alleles
    } else {
        total_alleles.saturating_mul(total_alleles.saturating_add(1)) / 2
    };
    let all_laa_in_range = proj.laa.iter().all(|&a| a >= 1 && a <= total_alts);
    let all_res_in_range = proj
        .residual_pl
        .iter()
        .all(|&(idx, _)| usize::from(idx) < max_pl_len);
    if all_laa_in_range && all_res_in_range {
        return proj.clone();
    }

    let mut kept_positions: Vec<usize> = Vec::new();
    let mut clipped_alleles: Vec<u16> = Vec::new();
    for (pos, &a) in proj.laa.iter().enumerate() {
        if a >= 1 && a <= total_alts {
            kept_positions.push(pos);
            clipped_alleles.push(a);
        }
    }

    let mut clipped_depths = Vec::new();
    if !proj.lad.is_empty() {
        clipped_depths.push(proj.lad.first().copied().unwrap_or(0));
        for &pos in &kept_positions {
            clipped_depths.push(proj.lad.get(pos.saturating_add(1)).copied().unwrap_or(0));
        }
    }

    let mut kept_local_indices = Vec::with_capacity(kept_positions.len().saturating_add(1));
    kept_local_indices.push(0_usize);
    for &pos in &kept_positions {
        kept_local_indices.push(pos.saturating_add(1));
    }

    let mut clipped_likelihoods = Vec::new();
    if !proj.lpl.is_empty() {
        if ploidy == 1 {
            for &old_l in &kept_local_indices {
                clipped_likelihoods.push(proj.lpl.get(old_l).copied().unwrap_or(0));
            }
        } else {
            let n = kept_local_indices.len();
            clipped_likelihoods.resize(n.saturating_mul(n.saturating_add(1)) / 2, 0);
            for (new_b, &old_b) in kept_local_indices.iter().enumerate() {
                for (new_a, &old_a) in kept_local_indices.iter().enumerate().take(new_b + 1) {
                    let old_idx = LocalAlleleProjection::diploid_pl_index(old_a, old_b);
                    let new_idx = LocalAlleleProjection::diploid_pl_index(new_a, new_b);
                    if let (Some(dst), Some(&val)) =
                        (clipped_likelihoods.get_mut(new_idx), proj.lpl.get(old_idx))
                    {
                        *dst = val;
                    }
                }
            }
        }
    }

    let new_residual: Vec<(u16, u16)> = proj
        .residual_pl
        .iter()
        .copied()
        .filter(|&(idx, _)| usize::from(idx) < max_pl_len)
        .collect();

    LocalAlleleProjection {
        laa: clipped_alleles,
        lad: clipped_depths,
        lpl: clipped_likelihoods,
        residual_pl: new_residual,
    }
}

fn int_vec_sample_val(xs: &[u32]) -> SampleValue {
    SampleValue::Array(SampleArray::Integer(
        xs.iter()
            .map(|&v| Some(i32::try_from(v).unwrap_or(i32::MAX)))
            .collect(),
    ))
}

fn u16_vec_sample_val(xs: &[u16]) -> SampleValue {
    SampleValue::Array(SampleArray::Integer(
        xs.iter().map(|&v| Some(i32::from(v))).collect(),
    ))
}

fn append_phase_and_extra_sample_fields(
    rec: &CapsuleVariantRecord,
    keys: &mut Vec<String>,
    vals: &mut Vec<Option<SampleValue>>,
) {
    if let Some(ps) = rec.phase.phase_set {
        keys.push("PS".to_owned());
        vals.push(Some(SampleValue::Integer(
            i32::try_from(ps).unwrap_or(i32::MAX),
        )));
    }
    if !rec.phase.psl.is_empty() {
        keys.push("PSL".to_owned());
        vals.push(Some(SampleValue::Array(SampleArray::String(
            rec.phase.psl.iter().map(|v| Some(v.to_string())).collect(),
        ))));
    }
    if !rec.phase.pso.is_empty() {
        keys.push("PSO".to_owned());
        vals.push(Some(int_vec_sample_val(&rec.phase.pso)));
    }
    if let Some(m) = rec.m5mc {
        keys.push("M5mC".to_owned());
        vals.push(Some(SampleValue::Integer(i32::from(m))));
    }
    if let Some(m) = rec.m5hmc {
        keys.push("M5hmC".to_owned());
        vals.push(Some(SampleValue::Integer(i32::from(m))));
    }
    if let Some(vaf) = rec.somatic_vaf {
        keys.push("VAF".to_owned());
        vals.push(Some(SampleValue::Float(f64_to_f32(vaf.to_fraction()))));
    }
    if let Some(hf) = rec.heteroplasmy {
        keys.push("HF".to_owned());
        vals.push(Some(SampleValue::Float(f64_to_f32(hf.to_fraction()))));
    }
    for (raw_key, val) in &rec.ext_tags {
        if let Some(fmt_key) = raw_key.strip_prefix(FORMAT_EXT_PREFIX) {
            keys.push(fmt_key.to_owned());
            vals.push(Some(ext_to_sample_val(val)));
        }
    }
}

pub(super) fn default_format_header_map(key: &str, opt_val: Option<&SampleValue>) -> Map<Format> {
    match key {
        "GT" => Map::<Format>::new(FormatNumber::Count(1), FormatType::String, "Genotype"),
        "GQ" | "DP" | "MIN_DP" | "LEN" | "PS" => Map::<Format>::new(
            FormatNumber::Count(1),
            FormatType::Integer,
            "Sample integer",
        ),
        "LAA" => Map::<Format>::new(
            FormatNumber::Unknown,
            FormatType::Integer,
            "1-based indices into ALT for local alleles",
        ),
        "LAD" => Map::<Format>::new(
            FormatNumber::LocalReferenceAlternateBases,
            FormatType::Integer,
            "Local-allele representation of AD",
        ),
        "LPL" => Map::<Format>::new(
            FormatNumber::LocalSamples,
            FormatType::Integer,
            "Local-allele representation of PL",
        ),
        "AD" => Map::<Format>::new(
            FormatNumber::ReferenceAlternateBases,
            FormatType::Integer,
            "Read depth for each allele",
        ),
        "PL" => Map::<Format>::new(
            FormatNumber::Samples,
            FormatType::Integer,
            "Phred-scaled genotype likelihoods",
        ),
        "PSL" => Map::<Format>::new(FormatNumber::Ploidy, FormatType::String, "Phase set list"),
        "PSO" => Map::<Format>::new(
            FormatNumber::Ploidy,
            FormatType::Integer,
            "Phase set list ordinal",
        ),
        _ => opt_val.map_or_else(
            || Map::<Format>::new(FormatNumber::Count(1), FormatType::String, "Format"),
            infer_format_header_map,
        ),
    }
}

fn infer_format_header_map(val: &SampleValue) -> Map<Format> {
    match val {
        SampleValue::Integer(_) => Map::<Format>::new(
            FormatNumber::Count(1),
            FormatType::Integer,
            "Format integer",
        ),
        SampleValue::Float(_) => {
            Map::<Format>::new(FormatNumber::Count(1), FormatType::Float, "Format float")
        }
        SampleValue::Character(_) => {
            Map::<Format>::new(FormatNumber::Count(1), FormatType::Character, "Format char")
        }
        SampleValue::String(_) | SampleValue::Genotype(_) => {
            Map::<Format>::new(FormatNumber::Count(1), FormatType::String, "Format string")
        }
        SampleValue::Array(arr) => {
            let ty = match arr {
                SampleArray::Integer(_) => FormatType::Integer,
                SampleArray::Float(_) => FormatType::Float,
                SampleArray::Character(_) => FormatType::Character,
                SampleArray::String(_) => FormatType::String,
            };
            Map::<Format>::new(FormatNumber::Unknown, ty, "Format array")
        }
    }
}
