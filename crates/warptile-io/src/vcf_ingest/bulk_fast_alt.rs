//! Fast path for standard diploid biallelic ALT calls (`0/1`, `1/0`, `1/1` and phased forms).
//!
//! Produces exactly what the full parser produces without its intermediate vectors. Anything
//! unusual (`AD`/`PL` arity, missing entries, large `PL`) falls back to the full parser.

use warptile_core::{
    CapsuleVariantRecord, CoreError, GenotypeCall, LocalAlleleProjection, MissingQuality,
    PartitionKind, PhaseInfo,
};

use super::VcfIngestOptions;
use super::bulk_parse::{FormatLayout, parse_gq, parse_u32_opt};
use super::bulk_runs::RefEvidence;
use super::record::{SampleSink, ploidy_override};
use super::site::SiteContext;
use crate::vcf_tags::TAG_LINE_ID;

/// Raw colon-delimited subfield slices captured for a fast-path biallelic ALT sample.
pub(super) struct FastAltTokens<'a> {
    pub(super) gt: GenotypeCall,
    pub(super) gq: &'a str,
    pub(super) dp: &'a str,
    pub(super) min_dp: &'a str,
    pub(super) ad: &'a str,
    pub(super) pl: &'a str,
    /// The whole sample column.
    pub(super) all: &'a str,
}

/// `true` when `site` and `format` qualify for the fast path: one non-symbolic ALT on a one-base
/// `REF`, no `END`, and no `FORMAT` keys the fast path does not read. [`warptile_core::StorageProfile::LocusGt`]
/// keeps no per-call annotations, so only phase tags matter there.
pub(super) fn is_fast_alt_eligible(
    site: &SiteContext,
    format: &FormatLayout,
    options: &VcfIngestOptions,
) -> bool {
    let tags_ok = if options.storage_profile.is_gt_only() {
        format.has_no_phase_tags
    } else {
        format.has_no_extra_tags
    };
    let plain_alt = site
        .precomputed_alts
        .first()
        .is_some_and(|a| !a.is_sym_sv && a.alt_str != "*");
    tags_ok
        && plain_alt
        && site.effective_total_alts == 1
        && site.ref_bases.len() == 1
        && site.info_end.is_none()
}

/// Parses standard diploid biallelic ALT `GT` strings.
pub(super) fn parse_fast_biallelic_alt_gt(gt: &str) -> Option<GenotypeCall> {
    let (a, b, phased) = match gt {
        "0/1" => (0, 1, false),
        "1/0" => (1, 0, false),
        "1/1" => (1, 1, false),
        "0|1" => (0, 1, true),
        "1|0" => (1, 0, true),
        "1|1" => (1, 1, true),
        _ => return None,
    };
    Some(GenotypeCall::diploid(Some(a), Some(b), phased))
}

/// Emits the record of a biallelic ALT call and continues the sample's run through it.
///
/// Returns `Ok(false)`, leaving `sink` untouched, when `AD` or `PL` needs the full parser.
pub(super) fn emit_fast_biallelic_alt(
    site: &SiteContext,
    format: &FormatLayout,
    tokens: &FastAltTokens<'_>,
    options: &VcfIngestOptions,
    sink: &mut SampleSink<'_>,
) -> Result<bool, CoreError> {
    let Some(alt) = site.precomputed_alts.first() else {
        return Ok(false);
    };
    let gt_only = options.storage_profile.is_gt_only();
    let dp = if format.dp.is_none() {
        site.info_dp
    } else {
        parse_u32_opt("FORMAT/DP", tokens.dp)?
    };
    let min_dp = parse_u32_opt("FORMAT/MIN_DP", tokens.min_dp)?.or(dp);
    let (local_alleles, alt_depth) = if gt_only {
        (None, None)
    } else {
        let (Some(ad), Some(pl)) = (parse_exact(tokens.ad, 2), parse_exact(tokens.pl, 3)) else {
            return Ok(false);
        };
        let Ok(lpl) = pl
            .into_iter()
            .map(u16::try_from)
            .collect::<Result<Vec<_>, _>>()
        else {
            return Ok(false);
        };
        let alt_depth = ad.get(1).copied();
        let local = (!ad.is_empty() || !lpl.is_empty()).then(|| LocalAlleleProjection {
            laa: vec![1],
            lad: ad,
            lpl,
            residual_pl: Vec::new(),
        });
        (local, alt_depth)
    };
    let mut ext_tags = Vec::new();
    if !gt_only {
        ext_tags.clone_from(&site.info_ext_tags);
        format.add_shared_reads(tokens.all, &mut ext_tags);
        if let Some(line_id) = site.line_tag {
            ext_tags.push((
                TAG_LINE_ID.to_owned(),
                warptile_core::ExtTagValue::Int(line_id),
            ));
        }
    }
    let gq = parse_gq(tokens.gq, &options.notes)?;
    let ploidy = ploidy_override(site, 2)?;
    sink.capsule.records.push(CapsuleVariantRecord {
        allele_uid: alt.allele_uid,
        anchor: alt.anchor.clone(),
        payload: alt.payload.clone(),
        flags: alt.flags,
        partition: PartitionKind::GermlineDiploid,
        phase: PhaseInfo {
            phased: tokens.gt.phased,
            ..PhaseInfo::default()
        },
        gt: tokens.gt.clone(),
        filter: site.filter.clone(),
        gq: gq.unwrap_or(0),
        dp: dp.unwrap_or(0),
        alt_depth,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles,
        source_alt_index: alt.alt_idx_1based,
        record_id: site.record_id.clone(),
        qual: site.qual,
        m5mc: None,
        m5hmc: None,
        ploidy_override: ploidy,
        missing: MissingQuality::of(gq, dp),
        ext_tags,
    });
    let evidence = RefEvidence::new(gq, min_dp, ploidy, options).with_genotype(&tokens.gt);
    sink.run.push_call(site, evidence, sink.capsule, |_| true);
    Ok(true)
}

/// Parses exactly `n` integers, or an absent field as an empty list; `None` for anything else.
fn parse_exact(tok: &str, n: usize) -> Option<Vec<u32>> {
    if tok.is_empty() || tok == "." {
        return Some(Vec::new());
    }
    let values: Vec<u32> = tok
        .split(',')
        .map(|p| p.parse().ok())
        .collect::<Option<_>>()?;
    (values.len() == n).then_some(values)
}
