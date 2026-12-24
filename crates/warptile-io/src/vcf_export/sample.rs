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

use super::alleles::{AlleleArity, AltMap};
use super::{AdPlMode, VcfExportOptions};
use crate::vcf_tags::{
    FORMAT_EXT_PREFIX, call_to_noodles_gt, ext_to_sample_val, f64_to_f32, typed_sample_list,
};

/// Read-only inputs shared by every `FORMAT` field of one exported line.
pub(super) struct SampleContext<'a> {
    pub(super) header: &'a vcf::Header,
    pub(super) options: VcfExportOptions,
    pub(super) alts: &'a AltMap,
    pub(super) total_alts: u16,
    /// The line keeps every source `ALT`, also those without a record.
    pub(super) lists_all_alts: bool,
}

pub(super) fn build_variant_sample(
    recs: &[&CapsuleVariantRecord],
    primary: &CapsuleVariantRecord,
    ctx: &SampleContext<'_>,
) -> Result<Samples, CoreError> {
    let mut keys: Vec<String> = Vec::new();
    let mut vals: Vec<Option<SampleValue>> = Vec::new();

    let merged_gt = ctx.alts.genotype(&primary.gt)?;
    keys.push("GT".to_owned());
    vals.push(Some(SampleValue::Genotype(call_to_noodles_gt(&merged_gt))));
    push_quality_and_depth(
        ctx.header,
        primary.gq_opt(),
        ("DP", primary.dp_opt()),
        &mut keys,
        &mut vals,
    );

    if let Some(proj) = &primary.local_alleles {
        append_ad_pl_fields(proj, &merged_gt, ctx, &mut keys, &mut vals)?;
    } else {
        append_fallback_ad_or_local_laa(recs, &merged_gt, primary.dp, ctx, &mut keys, &mut vals);
    }

    append_phase_and_extra_sample_fields(primary, ctx, &mut keys, &mut vals);
    let sample_keys: SampleKeys = keys.into_iter().collect();
    Ok(Samples::new(sample_keys, vec![vals]))
}

/// Appends `GQ` and a depth field, leaving out a missing field the source header never declared.
pub(super) fn push_quality_and_depth(
    header: &vcf::Header,
    gq: Option<u8>,
    depth: (&str, Option<u32>),
    keys: &mut Vec<String>,
    vals: &mut Vec<Option<SampleValue>>,
) {
    for (key, value) in [("GQ", gq.map(u32::from)), depth] {
        if value.is_some() || header.formats().contains_key(key) {
            keys.push(key.to_owned());
            vals.push(value.map(|v| SampleValue::Integer(i32::try_from(v).unwrap_or(i32::MAX))));
        }
    }
}

fn append_ad_pl_fields(
    raw_proj: &LocalAlleleProjection,
    gt: &GenotypeCall,
    ctx: &SampleContext<'_>,
    keys: &mut Vec<String>,
    vals: &mut Vec<Option<SampleValue>>,
) -> Result<(), CoreError> {
    let (header, options, total_alts) = (ctx.header, ctx.options, ctx.total_alts);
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
    let proj = ctx.alts.projection(raw_proj, ploidy);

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

fn append_fallback_ad_or_local_laa(
    recs: &[&CapsuleVariantRecord],
    gt: &GenotypeCall,
    dp: u32,
    ctx: &SampleContext<'_>,
    keys: &mut Vec<String>,
    vals: &mut Vec<Option<SampleValue>>,
) {
    let (header, options, total_alts) = (ctx.header, ctx.options, ctx.total_alts);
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
    // The depth of an allele without a record is not known.
    let depths_known = !ctx.lists_all_alts || recs.len() == usize::from(total_alts);
    if emit_global
        && any_alt_depth
        && depths_known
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
            let exported = if ctx.lists_all_alts {
                ctx.alts.exported(rec.source_alt_index).map(usize::from)
            } else {
                Some(idx.saturating_add(1))
            };
            if let Some(slot) = exported.and_then(|at| ad.get_mut(at)) {
                *slot = d;
            }
        }
        if let Some(ref_slot) = ad.first_mut() {
            *ref_slot = dp.saturating_sub(alt_sum);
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
    ctx: &SampleContext<'_>,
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
            let declared = ctx.header.formats().get(fmt_key);
            let arity = match declared.map(Map::number) {
                Some(FormatNumber::AlternateBases) => Some(AlleleArity::Alt),
                Some(FormatNumber::ReferenceAlternateBases) => Some(AlleleArity::RefAlt),
                Some(FormatNumber::Samples) => Some(AlleleArity::Genotype),
                _ => None,
            };
            let value = ext_to_sample_val(val);
            let value = match declared {
                Some(map) => typed_sample_list(value, map.ty()),
                None => value,
            };
            let value = match arity {
                Some(arity) => select_sample_array(value, arity, rec, ctx),
                None => Some(value),
            };
            if let Some(value) = value {
                keys.push(fmt_key.to_owned());
                vals.push(Some(value));
            }
        }
    }
}

/// Reduces an allele-indexed value to the exported alleles (`None` = not representable).
fn select_sample_array(
    value: SampleValue,
    arity: AlleleArity,
    rec: &CapsuleVariantRecord,
    ctx: &SampleContext<'_>,
) -> Option<SampleValue> {
    let ploidy = if rec.gt.alleles.len() == 1 { 1 } else { 2 };
    let SampleValue::Array(array) = value else {
        return ctx.alts.select(&[value], arity, ploidy)?.into_iter().next();
    };
    Some(SampleValue::Array(match array {
        SampleArray::Integer(v) => SampleArray::Integer(ctx.alts.select(&v, arity, ploidy)?),
        SampleArray::Float(v) => SampleArray::Float(ctx.alts.select(&v, arity, ploidy)?),
        SampleArray::Character(v) => SampleArray::Character(ctx.alts.select(&v, arity, ploidy)?),
        SampleArray::String(v) => SampleArray::String(ctx.alts.select(&v, arity, ploidy)?),
    }))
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
