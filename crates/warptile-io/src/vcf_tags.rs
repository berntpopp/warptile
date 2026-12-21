//! `noodles` `VCF`/`BCF` field parsing and formatting helpers for `GT`, `PS`/`PSL`/`PSO`,
//! `LAA`/`LAD`/`LPL`, `M5mC`/`M5hmC`, heteroplasmy, `SVCLAIM`, and `ext_tags`.

mod values;

use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::samples::Sample;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Genotype as NoodlesGenotype;
use noodles::vcf::variant::record_buf::samples::sample::value::genotype::Allele as NoodlesAllele;
use warptile_core::{CoreError, ExtTagValue, GenotypeCall, LocalAlleleProjection, PhaseInfo};

pub use self::values::{
    ext_to_info_val, ext_to_sample_val, f64_to_f32, fraction_to_u8, info_val_f64, info_val_i32,
    info_val_mod_u8, info_val_str, info_val_to_ext, info_val_u32, parse_svclaim_str,
    sample_val_f64, sample_val_mod_u8, sample_val_to_ext, sample_val_u16_vec, sample_val_u32,
    sample_val_u32_vec,
};

/// Prefix used in `ext_tags` to preserve `INFO` tags distinctly from `FORMAT` tags.
pub const INFO_EXT_PREFIX: &str = "INFO:";
/// Prefix used in `ext_tags` to preserve `FORMAT` tags distinctly from `INFO` tags.
pub const FORMAT_EXT_PREFIX: &str = "FORMAT:";
/// Prefix reserved in `ext_tags` for internal lossless round-trip metadata (never emitted as VCF
/// `INFO` or `FORMAT` keys).
pub const INTERNAL_EXT_PREFIX: &str = "WARP:";
/// Internal tag grouping records that originated from the same multi-allelic or co-located VCF line.
pub const TAG_LINE_ID: &str = "WARP:LINE_ID";
/// Internal tag recording a trailing GVCF `<NON_REF>` or `<*>` symbolic allele co-listed with real ALTs.
pub const TAG_GVCF_ALT: &str = "WARP:GVCF_ALT";
/// Internal tag recording the original symbolic SV `ALT` token (e.g., `"<DEL>"`, `"<DUP>"`).
pub const TAG_SYM_ALT: &str = "WARP:SYM_ALT";
/// Internal tag recording the original `REF` sequence on non-`LinearAlt` records.
pub const TAG_ORIG_REF: &str = "WARP:REF";

/// Standard `INFO` keys handled directly by Warptile core record fields (note: `END`, `DP`,
/// `SVLEN`, `AF`, `SVTYPE`, and `SVCLAIM` are ALSO retained in `INFO:` `ext_tags` for lossless
/// export).
pub const STANDARD_INFO_KEYS: &[&str] = &["SOMATIC", "M5mC", "M5MC", "M5hmC", "M5HMC"];

/// Standard `FORMAT` keys handled directly by Warptile core record fields.
pub const STANDARD_FORMAT_KEYS: &[&str] = &[
    "GT", "GQ", "DP", "MIN_DP", "AD", "PL", "LAA", "LAD", "LPL", "PS", "PSL", "PSO", "LEN", "M5mC",
    "M5MC", "M5hmC", "M5HMC", "VAF", "AF", "HF", "SOMATIC",
];

/// Parsed per-sample `FORMAT` fields from a single `VCF`/`BCF` record.
#[derive(Debug, Clone)]
pub struct ParsedSampleFields {
    /// Genotype call.
    pub gt: GenotypeCall,
    /// Extended `VCFv4.5` phasing metadata.
    pub phase: PhaseInfo,
    /// Genotype quality (`0..=255`).
    pub gq: u8,
    /// Read depth (`DP`).
    pub dp: u32,
    /// Minimum read depth (`MIN_DP`) for `GVCF` reference blocks.
    pub min_dp: Option<u32>,
    /// `VCFv4.5` reference block length (`FORMAT/LEN`).
    pub ref_block_len: Option<u32>,
    /// Global allelic depths (`AD`).
    pub ad: Vec<u32>,
    /// Global genotype likelihoods (`PL`).
    pub pl: Vec<u16>,
    /// Pre-projected `VCFv4.5` `LAA`.
    pub laa: Vec<u16>,
    /// Pre-projected `VCFv4.5` `LAD`.
    pub lad: Vec<u32>,
    /// Pre-projected `VCFv4.5` `LPL`.
    pub lpl: Vec<u16>,
    /// Whether the record explicitly carried `LAA`/`LAD`/`LPL` (including `LAA=.` on `0/0`).
    pub has_local_fields: bool,
    /// Optional `M5mC` methylation byte.
    pub m5mc: Option<u8>,
    /// Optional `M5hmC` hydroxymethylation byte.
    pub m5hmc: Option<u8>,
    /// Explicit fractional `VAF`/`AF` when provided in `FORMAT`.
    pub vaf: Option<f64>,
    /// Explicit mitochondrial heteroplasmy fraction (`HF`/`AF`/`VAF`).
    pub heteroplasmy: Option<f64>,
    /// Whether `FORMAT/SOMATIC` flagged this sample call as somatic.
    pub somatic_flag: bool,
    /// Unknown vendor `FORMAT` tags captured as `FORMAT:<KEY>`.
    pub ext_tags: Vec<(String, ExtTagValue)>,
}

impl Default for ParsedSampleFields {
    fn default() -> Self {
        Self {
            gt: GenotypeCall {
                alleles: Vec::new(),
                phased: false,
            },
            phase: PhaseInfo::default(),
            gq: 0,
            dp: 0,
            min_dp: None,
            ref_block_len: None,
            ad: Vec::new(),
            pl: Vec::new(),
            laa: Vec::new(),
            lad: Vec::new(),
            lpl: Vec::new(),
            has_local_fields: false,
            m5mc: None,
            m5hmc: None,
            vaf: None,
            heteroplasmy: None,
            somatic_flag: false,
            ext_tags: Vec::new(),
        }
    }
}

impl ParsedSampleFields {
    /// Parses all recognized and vendor `FORMAT` fields from a `noodles` sample view.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a genotype string or allele index is malformed.
    pub fn parse(sample: &Sample<'_>) -> Result<Self, CoreError> {
        let mut out = Self::default();
        for (key, opt_val) in sample.keys().as_ref().iter().zip(sample.values().iter()) {
            let k = key.as_str();
            let Some(val) = opt_val.as_ref() else {
                if matches!(k, "LAA" | "LAD" | "LPL") {
                    out.has_local_fields = true;
                }
                continue;
            };
            out.apply_field(k, val)?;
        }
        if out.gt.alleles.is_empty() {
            out.gt = GenotypeCall::diploid(None, None, false);
        }
        out.phase.phased =
            out.gt.phased || out.phase.phase_set.is_some() || !out.phase.psl.is_empty();
        Ok(out)
    }

    /// Resolves the `VCFv4.5` [`LocalAlleleProjection`] and per-allele `AD` for `alt_index_1based`
    /// assuming diploid `PL` unless `total_alts` is supplied via
    /// [`Self::resolve_local_projection_with_alts`].
    ///
    /// # Errors
    /// Propagates [`LocalAlleleProjection::derive_from_global`] validation errors.
    pub fn resolve_local_projection(
        &self,
        alt_index_1based: u16,
    ) -> Result<(Option<LocalAlleleProjection>, Option<u32>), CoreError> {
        let inferred_alts = u16::try_from(self.ad.len().saturating_sub(1))
            .unwrap_or(alt_index_1based)
            .max(alt_index_1based);
        self.resolve_local_projection_with_alts(alt_index_1based, inferred_alts)
    }

    /// Resolves the `VCFv4.5` [`LocalAlleleProjection`] and per-allele `AD` for `alt_index_1based`
    /// across `total_alts` total alternate alleles, automatically selecting haploid (`P = 1`)
    /// `PL` projection when `gt.alleles.len() == 1` and `pl.len() == total_alts + 1`.
    ///
    /// # Errors
    /// Propagates [`LocalAlleleProjection::derive_from_global_with_ploidy`] validation errors.
    pub fn resolve_local_projection_with_alts(
        &self,
        alt_index_1based: u16,
        total_alts: u16,
    ) -> Result<(Option<LocalAlleleProjection>, Option<u32>), CoreError> {
        if self.has_local_fields {
            let proj = LocalAlleleProjection {
                laa: self.laa.clone(),
                lad: self.lad.clone(),
                lpl: self.lpl.clone(),
                residual_pl: Vec::new(),
            };
            let alt_depth = proj
                .laa
                .iter()
                .position(|&idx| idx == alt_index_1based)
                .and_then(|pos| proj.lad.get(pos.saturating_add(1)).copied());
            return Ok((Some(proj), alt_depth));
        }
        if !self.ad.is_empty() || !self.pl.is_empty() {
            let total_alleles = usize::from(total_alts).saturating_add(1);
            let ploidy: u8 = if self.gt.alleles.len() == 1
                && (self.pl.is_empty() || self.pl.len() == total_alleles)
            {
                1
            } else {
                2
            };
            let proj = LocalAlleleProjection::derive_from_global_with_ploidy(
                &self.gt, &self.ad, &self.pl, ploidy,
            )?;
            let alt_depth = self.ad.get(usize::from(alt_index_1based)).copied();
            return Ok((Some(proj), alt_depth));
        }
        Ok((None, None))
    }

    /// Remaps `GT`, `AD`, `PL`, and `LAA` when non-trailing `<NON_REF>`/`<*>` symbolic alleles are
    /// reordered behind real ALTs.
    #[must_use]
    pub fn remap_allele_order(&self, old_to_new_allele: &[Option<u16>], new_alts: u16) -> Self {
        let mut out = self.clone();
        let new_total = usize::from(new_alts).saturating_add(1);
        for slot in &mut out.gt.alleles {
            if let Some(old_a) = *slot {
                *slot = old_to_new_allele.get(usize::from(old_a)).copied().flatten();
            }
        }
        if !self.ad.is_empty() {
            let mut new_ad = vec![0_u32; new_total];
            for (old_idx, &depth) in self.ad.iter().enumerate() {
                if let Some(Some(new_a)) = old_to_new_allele.get(old_idx).copied()
                    && let Some(dst) = new_ad.get_mut(usize::from(new_a))
                {
                    *dst = dst.saturating_add(depth);
                }
            }
            out.ad = new_ad;
        }
        if !self.pl.is_empty() {
            let old_total = old_to_new_allele.len();
            if self.gt.alleles.len() == 1 && self.pl.len() == old_total {
                let mut new_pl = vec![0_u16; new_total];
                for (old_a, &val) in self.pl.iter().enumerate() {
                    if let Some(Some(new_a)) = old_to_new_allele.get(old_a).copied()
                        && let Some(dst) = new_pl.get_mut(usize::from(new_a))
                    {
                        *dst = val;
                    }
                }
                out.pl = new_pl;
            } else if self.pl.len() == old_total.saturating_mul(old_total.saturating_add(1)) / 2 {
                let new_pl_len = new_total.saturating_mul(new_total.saturating_add(1)) / 2;
                let mut new_pl = vec![0_u16; new_pl_len];
                for old_b in 0..old_total {
                    for old_a in 0..=old_b {
                        let old_g = LocalAlleleProjection::diploid_pl_index(old_a, old_b);
                        if let (Some(&val), Some(Some(na)), Some(Some(nb))) = (
                            self.pl.get(old_g),
                            old_to_new_allele.get(old_a).copied(),
                            old_to_new_allele.get(old_b).copied(),
                        ) {
                            let new_g = LocalAlleleProjection::diploid_pl_index(
                                usize::from(na),
                                usize::from(nb),
                            );
                            if let Some(dst) = new_pl.get_mut(new_g) {
                                *dst = val;
                            }
                        }
                    }
                }
                out.pl = new_pl;
            }
        }
        if self.has_local_fields && !self.laa.is_empty() {
            let mut pairs: Vec<(u16, Option<u32>)> = Vec::new();
            for (pos, &old_alt) in self.laa.iter().enumerate() {
                if let Some(Some(new_alt)) = old_to_new_allele.get(usize::from(old_alt)).copied()
                    && new_alt >= 1
                {
                    pairs.push((new_alt, self.lad.get(pos.saturating_add(1)).copied()));
                }
            }
            out.laa = pairs.iter().map(|&(a, _)| a).collect();
            if !self.lad.is_empty() {
                let mut new_lad = Vec::with_capacity(pairs.len().saturating_add(1));
                new_lad.push(self.lad.first().copied().unwrap_or(0));
                for (_, d) in pairs {
                    new_lad.push(d.unwrap_or(0));
                }
                out.lad = new_lad;
            }
        }
        out
    }

    fn apply_field(&mut self, key: &str, val: &SampleValue) -> Result<(), CoreError> {
        match key {
            "GT" => self.gt = parse_gt_value(val)?,
            "GQ" => {
                if let Some(v) = sample_val_u32(val) {
                    self.gq = u8::try_from(v.min(u32::from(u8::MAX))).unwrap_or(u8::MAX);
                }
            }
            "DP" => {
                if let Some(v) = sample_val_u32(val) {
                    self.dp = v;
                }
            }
            "MIN_DP" => self.min_dp = sample_val_u32(val),
            "LEN" => self.ref_block_len = sample_val_u32(val),
            "AD" => self.ad = sample_val_u32_vec(val),
            "PL" => self.pl = sample_val_u16_vec(val),
            "LAA" => {
                self.laa = sample_val_u16_vec(val);
                self.has_local_fields = true;
            }
            "LAD" => {
                self.lad = sample_val_u32_vec(val);
                self.has_local_fields = true;
            }
            "LPL" => {
                self.lpl = sample_val_u16_vec(val);
                self.has_local_fields = true;
            }
            "PS" => self.phase.phase_set = sample_val_u32(val),
            "PSL" => self.phase.psl = sample_val_u32_vec(val),
            "PSO" => self.phase.pso = sample_val_u32_vec(val),
            "M5mC" | "M5MC" => self.m5mc = sample_val_mod_u8(val),
            "M5hmC" | "M5HMC" => self.m5hmc = sample_val_mod_u8(val),
            "VAF" | "AF" => self.vaf = sample_val_f64(val),
            "HF" => self.heteroplasmy = sample_val_f64(val),
            "SOMATIC" => {
                self.somatic_flag = sample_val_u32(val).is_none_or(|v| v != 0);
            }
            _ => {
                if let Some(ext) = sample_val_to_ext(val) {
                    self.ext_tags
                        .push((format!("{FORMAT_EXT_PREFIX}{key}"), ext));
                }
            }
        }
        Ok(())
    }
}

/// Parses a `noodles` `GT` sample value into a [`GenotypeCall`].
///
/// # Errors
/// Returns [`CoreError::Codec`] if the genotype cannot be parsed or an allele index exceeds `u16`.
pub fn parse_gt_value(val: &SampleValue) -> Result<GenotypeCall, CoreError> {
    match val {
        SampleValue::Genotype(gt) => noodles_gt_to_call(gt),
        SampleValue::String(text) => {
            let parsed: NoodlesGenotype = text
                .parse()
                .map_err(|e| CoreError::Codec(format!("invalid GT {text:?}: {e}")))?;
            noodles_gt_to_call(&parsed)
        }
        other => Err(CoreError::Codec(format!(
            "unexpected GT sample value: {other:?}"
        ))),
    }
}

fn noodles_gt_to_call(gt: &NoodlesGenotype) -> Result<GenotypeCall, CoreError> {
    let slice = gt.as_ref();
    let mut alleles = Vec::with_capacity(slice.len());
    for allele in slice {
        let mapped = match allele.position() {
            Some(pos) => Some(u16::try_from(pos).map_err(|_| CoreError::IntegerOverflow {
                context: "VCF GT allele index (u16)",
            })?),
            None => None,
        };
        alleles.push(mapped);
    }
    let phased = slice.len() >= 2 && slice.iter().skip(1).any(|a| a.phasing() == Phasing::Phased);
    Ok(GenotypeCall { alleles, phased })
}

/// Formats a [`GenotypeCall`] into a `noodles` [`NoodlesGenotype`].
#[must_use]
pub fn call_to_noodles_gt(gt: &GenotypeCall) -> NoodlesGenotype {
    let phasing = if gt.phased {
        Phasing::Phased
    } else {
        Phasing::Unphased
    };
    gt.alleles
        .iter()
        .enumerate()
        .map(|(idx, &opt)| {
            let p = if idx == 0 && gt.alleles.len() == 1 {
                Phasing::Phased
            } else {
                phasing
            };
            NoodlesAllele::new(opt.map(usize::from), p)
        })
        .collect()
}

/// Formats a [`GenotypeCall`] as a standard `VCF` genotype string (e.g., `"0/1"`, `"0|1"`, `"1"`).
#[must_use]
pub fn format_gt_string(gt: &GenotypeCall) -> String {
    format_gt_string_with_star(gt, None)
}

/// Formats a [`GenotypeCall`] substituting `"*"` for any allele matching `star_allele_1based`
/// and preserving haploid `"0"` / `"1"` / `"*"` / `"."` formatting.
#[must_use]
pub fn format_gt_string_with_star(gt: &GenotypeCall, star_allele_1based: Option<u16>) -> String {
    if gt.alleles.is_empty() {
        return ".".to_owned();
    }
    let sep = if gt.phased { "|" } else { "/" };
    gt.alleles
        .iter()
        .map(|opt| match opt {
            None => ".".to_owned(),
            Some(a) if Some(*a) == star_allele_1based => "*".to_owned(),
            Some(a) => a.to_string(),
        })
        .collect::<Vec<_>>()
        .join(sep)
}
