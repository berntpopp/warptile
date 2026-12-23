//! Raw `VCF` `FORMAT`, `INFO`, and per-sample token parsers for parallel bulk ingestion.

use warptile_core::{CoreError, ExtTagValue, GenotypeCall};

use super::site::SiteContext;
use crate::vcf_tags::{
    FORMAT_EXT_PREFIX, INFO_EXT_PREFIX, ParsedSampleFields, STANDARD_INFO_KEYS, parse_svclaim_str,
};

#[derive(Debug, Default)]
pub(super) struct FormatLayout {
    pub(super) gt: Option<usize>,
    pub(super) gq: Option<usize>,
    pub(super) dp: Option<usize>,
    pub(super) min_dp: Option<usize>,
    pub(super) len: Option<usize>,
    pub(super) ad: Option<usize>,
    pub(super) pl: Option<usize>,
    pub(super) laa: Option<usize>,
    pub(super) lad: Option<usize>,
    pub(super) lpl: Option<usize>,
    pub(super) ps: Option<usize>,
    pub(super) psl: Option<usize>,
    pub(super) pso: Option<usize>,
    pub(super) vaf: Option<usize>,
    pub(super) af: Option<usize>,
    pub(super) hf: Option<usize>,
    pub(super) m5mc: Option<usize>,
    pub(super) m5hmc: Option<usize>,
    pub(super) somatic: Option<usize>,
    pub(super) extra: Vec<(usize, String)>,
    pub(super) has_special_flags: bool,
    pub(super) has_no_extra_tags: bool,
    pub(super) has_no_phase_tags: bool,
    pub(super) max_fast_idx: usize,
    pub(super) max_fast_gt_only_idx: usize,
    pub(super) max_fast_alt_idx: usize,
}

impl FormatLayout {
    pub(super) fn parse(fmt: &str, strip_vendor_format: bool) -> Self {
        let mut out = Self::default();
        for (idx, key) in fmt.split(':').enumerate() {
            match key {
                "GT" => out.gt = Some(idx),
                "GQ" => out.gq = Some(idx),
                "DP" => out.dp = Some(idx),
                "MIN_DP" => out.min_dp = Some(idx),
                "LEN" => {
                    out.len = Some(idx);
                    out.has_special_flags = true;
                }
                "AD" => out.ad = Some(idx),
                "PL" => out.pl = Some(idx),
                "LAA" => out.laa = Some(idx),
                "LAD" => out.lad = Some(idx),
                "LPL" => out.lpl = Some(idx),
                "PS" => out.ps = Some(idx),
                "PSL" => out.psl = Some(idx),
                "PSO" => out.pso = Some(idx),
                "VAF" => {
                    out.vaf = Some(idx);
                    out.has_special_flags = true;
                }
                "AF" => {
                    out.af = Some(idx);
                    out.has_special_flags = true;
                }
                "HF" => {
                    out.hf = Some(idx);
                    out.has_special_flags = true;
                }
                "M5mC" | "M5MC" => {
                    out.m5mc = Some(idx);
                    out.has_special_flags = true;
                }
                "M5hmC" | "M5HMC" => {
                    out.m5hmc = Some(idx);
                    out.has_special_flags = true;
                }
                "SOMATIC" => {
                    out.somatic = Some(idx);
                    out.has_special_flags = true;
                }
                _ if !strip_vendor_format && !key.is_empty() && key != "." => {
                    out.extra.push((idx, format!("{FORMAT_EXT_PREFIX}{key}")));
                }
                _ => {}
            }
        }
        out.has_no_phase_tags = out.ps.is_none() && out.psl.is_none() && out.pso.is_none();
        out.has_no_extra_tags = out.extra.is_empty()
            && out.has_no_phase_tags
            && out.laa.is_none()
            && out.lad.is_none()
            && out.lpl.is_none();
        let fast_indices = [out.gt, out.gq, out.dp, out.min_dp, out.ad, out.laa, out.lad];
        out.max_fast_idx = fast_indices.into_iter().flatten().max().unwrap_or(0);
        let fast_gt_only_indices = [out.gt, out.gq, out.dp, out.min_dp];
        out.max_fast_gt_only_idx = fast_gt_only_indices
            .into_iter()
            .flatten()
            .max()
            .unwrap_or(0);
        let fast_alt_indices = [out.gt, out.gq, out.dp, out.min_dp, out.ad, out.pl];
        out.max_fast_alt_idx = fast_alt_indices.into_iter().flatten().max().unwrap_or(0);
        out
    }
}

pub(super) fn parse_u32_opt(s: &str) -> Option<u32> {
    if s.is_empty() || s == "." {
        None
    } else {
        s.parse::<u32>().ok()
    }
}

pub(super) fn parse_u8_clamped(s: &str) -> u8 {
    parse_u32_opt(s).map_or(0, |v| u8::try_from(v.min(255)).unwrap_or(255))
}

pub(super) fn parse_raw_info(info_str: &str, strip_cohort_info: bool, ctx: &mut SiteContext) {
    if info_str.is_empty() || info_str == "." {
        return;
    }
    let keep_ext = !strip_cohort_info;
    for entry in info_str.split(';') {
        if entry.is_empty() {
            continue;
        }
        let (k, opt_v) = match entry.split_once('=') {
            Some((k, v)) => (k, Some(v)),
            None => (entry, None),
        };
        match k {
            "END" => {
                ctx.info_end = opt_v.and_then(|v| v.parse::<u32>().ok());
                if keep_ext && let Some(v) = opt_v {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}END"), raw_to_ext(v)));
                }
            }
            "DP" => {
                ctx.info_dp = opt_v.and_then(|v| v.parse::<u32>().ok());
                if keep_ext && let Some(v) = opt_v {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}DP"), raw_to_ext(v)));
                }
            }
            "SVLEN" => {
                ctx.info_svlen = opt_v
                    .and_then(|v| v.split(',').next())
                    .and_then(|v| v.parse::<i32>().ok());
                if keep_ext && let Some(v) = opt_v {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}SVLEN"), raw_to_ext(v)));
                }
            }
            "AF" => {
                ctx.info_af = opt_v
                    .and_then(|v| v.split(',').next())
                    .and_then(|v| v.parse::<f64>().ok());
                if keep_ext && let Some(v) = opt_v {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}AF"), raw_to_ext(v)));
                }
            }
            "SVTYPE" => {
                ctx.info_svtype = opt_v.map(str::to_owned);
                if keep_ext && let Some(v) = opt_v {
                    ctx.info_ext_tags.push((
                        format!("{INFO_EXT_PREFIX}SVTYPE"),
                        ExtTagValue::Str(v.to_owned()),
                    ));
                }
            }
            "SVCLAIM" => {
                ctx.info_svclaim = opt_v.and_then(parse_svclaim_str);
                if keep_ext && let Some(v) = opt_v {
                    ctx.info_ext_tags.push((
                        format!("{INFO_EXT_PREFIX}SVCLAIM"),
                        ExtTagValue::Str(v.to_owned()),
                    ));
                }
            }
            "SOMATIC" => ctx.info_somatic = true,
            "M5mC" | "M5MC" => ctx.info_m5mc = opt_v.and_then(parse_mod_u8),
            "M5hmC" | "M5HMC" => ctx.info_m5hmc = opt_v.and_then(parse_mod_u8),
            _ if keep_ext && !STANDARD_INFO_KEYS.contains(&k) => {
                let ext = opt_v.map_or(ExtTagValue::Flag, raw_to_ext);
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}{k}"), ext));
            }
            _ => {}
        }
    }
}

pub(super) fn parse_sample_token(
    tok: &str,
    fmt: &FormatLayout,
) -> Result<ParsedSampleFields, CoreError> {
    let mut out = ParsedSampleFields::default();
    for (idx, val) in tok.split(':').enumerate() {
        if val.is_empty() || val == "." {
            if Some(idx) == fmt.laa || Some(idx) == fmt.lad || Some(idx) == fmt.lpl {
                out.has_local_fields = true;
            }
            continue;
        }
        apply_sample_subfield(&mut out, idx, val, fmt)?;
    }
    if out.gt.alleles.is_empty() {
        out.gt = GenotypeCall::diploid(None, None, false);
    }
    out.phase.phased = out.gt.phased || out.phase.phase_set.is_some() || !out.phase.psl.is_empty();
    Ok(out)
}

fn apply_sample_subfield(
    out: &mut ParsedSampleFields,
    idx: usize,
    val: &str,
    fmt: &FormatLayout,
) -> Result<(), CoreError> {
    if Some(idx) == fmt.gt {
        out.gt = parse_gt_str(val)?;
    } else if Some(idx) == fmt.gq {
        out.gq = parse_u8_clamped(val);
    } else if Some(idx) == fmt.dp {
        out.dp = val.parse::<u32>().unwrap_or(0);
    } else if Some(idx) == fmt.min_dp {
        out.min_dp = val.parse::<u32>().ok();
    } else if Some(idx) == fmt.len {
        out.ref_block_len = val.parse::<u32>().ok();
    } else if Some(idx) == fmt.ad {
        out.ad = parse_u32_csv(val);
    } else if Some(idx) == fmt.pl {
        out.pl = parse_u16_csv(val);
    } else if Some(idx) == fmt.laa {
        out.has_local_fields = true;
        out.laa = parse_u16_csv(val);
    } else if Some(idx) == fmt.lad {
        out.has_local_fields = true;
        out.lad = parse_u32_csv(val);
    } else if Some(idx) == fmt.lpl {
        out.has_local_fields = true;
        out.lpl = parse_u16_csv(val);
    } else if Some(idx) == fmt.ps {
        out.phase.phase_set = val.parse::<u32>().ok();
    } else if Some(idx) == fmt.psl {
        out.phase.psl = parse_u32_csv(val);
    } else if Some(idx) == fmt.pso {
        out.phase.pso = parse_u32_csv(val);
    } else if Some(idx) == fmt.vaf || Some(idx) == fmt.af {
        let f = val.split(',').next().and_then(|s| s.parse::<f64>().ok());
        out.vaf = f;
        if out.heteroplasmy.is_none() {
            out.heteroplasmy = f;
        }
    } else if Some(idx) == fmt.hf {
        out.heteroplasmy = val.split(',').next().and_then(|s| s.parse::<f64>().ok());
    } else if Some(idx) == fmt.m5mc {
        out.m5mc = parse_mod_u8(val);
    } else if Some(idx) == fmt.m5hmc {
        out.m5hmc = parse_mod_u8(val);
    } else if Some(idx) == fmt.somatic {
        out.somatic_flag = val != "0" && !val.eq_ignore_ascii_case("false");
    } else if let Some((_, key)) = fmt.extra.iter().find(|(i, _)| *i == idx) {
        out.ext_tags.push((key.clone(), raw_to_ext(val)));
    }
    Ok(())
}

fn raw_to_ext(v: &str) -> ExtTagValue {
    if let Ok(i) = v.parse::<i64>() {
        ExtTagValue::Int(i)
    } else if let Ok(f) = v.parse::<f64>() {
        ExtTagValue::Float(f)
    } else {
        ExtTagValue::Str(v.to_owned())
    }
}

fn parse_mod_u8(s: &str) -> Option<u8> {
    let tok = s.split(',').next()?;
    if let Ok(v) = tok.parse::<u32>() {
        return Some(u8::try_from(v.min(255)).unwrap_or(255));
    }
    let f = tok.parse::<f64>().ok()?;
    Some(crate::vcf_tags::fraction_to_u8(f))
}

fn parse_gt_str(s: &str) -> Result<GenotypeCall, CoreError> {
    let mut alleles = Vec::with_capacity(2);
    for part in s.split(['/', '|']) {
        if part == "." || part.is_empty() {
            alleles.push(None);
        } else {
            let idx: u16 = part.parse().map_err(|e| {
                CoreError::Codec(format!("invalid GT allele '{part}' in '{s}': {e}"))
            })?;
            alleles.push(Some(idx));
        }
    }
    Ok(GenotypeCall {
        alleles,
        phased: s.contains('|'),
    })
}

fn parse_u32_csv(s: &str) -> Vec<u32> {
    s.split(',')
        .map(|p| p.parse::<u32>().unwrap_or(0))
        .collect()
}

pub(super) fn parse_u16_clamped(s: &str) -> u16 {
    s.parse::<u32>().map_or(0, |v| {
        u16::try_from(v.min(u32::from(u16::MAX))).unwrap_or(u16::MAX)
    })
}

fn parse_u16_csv(s: &str) -> Vec<u16> {
    s.split(',').map(parse_u16_clamped).collect()
}
