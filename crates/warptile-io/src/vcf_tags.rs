//! `ext_tags` naming and `noodles` `VCF`/`BCF` value formatting helpers.

mod values;

use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::samples::sample::value::Genotype as NoodlesGenotype;
use noodles::vcf::variant::record_buf::samples::sample::value::genotype::Allele as NoodlesAllele;
use warptile_core::{CapsuleVariantRecord, ExtTagValue, GenotypeCall};

pub use self::values::{
    ext_to_info_val, ext_to_sample_val, f64_to_f32, fraction_to_u8, parse_svclaim_str,
};
pub(crate) use self::values::{typed_info_list, typed_sample_list};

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
/// Internal tag recording `POS:REF:ALT` of the source line when allele trimming changed them.
pub const TAG_SOURCE_ALLELE: &str = "WARP:SRC";
/// Internal tag recording the original `REF` sequence on non-`LinearAlt` records.
pub const TAG_ORIG_REF: &str = "WARP:REF";

/// `INFO` keys stored in record fields instead of `INFO:` `ext_tags`.
pub const STANDARD_INFO_KEYS: &[&str] = &["SOMATIC", "M5mC", "M5MC", "M5hmC", "M5HMC"];

/// `(1-based POS, REF, ALT)` as written in the source `VCF` when trimming moved or shortened the
/// record's allele; `None` when the record's own anchor and payload already are the source form.
#[must_use]
pub fn source_allele(rec: &CapsuleVariantRecord) -> Option<(u32, &str, &str)> {
    parse_source_allele(&rec.ext_tags)
}

/// Same as [`source_allele`], from the tags of the record.
#[must_use]
pub fn parse_source_allele(tags: &[(String, ExtTagValue)]) -> Option<(u32, &str, &str)> {
    let text = tags.iter().find_map(|(k, v)| match v {
        ExtTagValue::Str(s) if k == TAG_SOURCE_ALLELE => Some(s.as_str()),
        _ => None,
    })?;
    let (pos, rest) = text.split_once(':')?;
    let (ref_bases, alt) = rest.split_once(':')?;
    Some((pos.parse().ok()?, ref_bases, alt))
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
