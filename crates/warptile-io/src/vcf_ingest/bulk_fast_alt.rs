//! Zero-allocation fast path for standard diploid biallelic ALT calls (`0/1`, `1/0`, `1/1`,
//! `0|1`, `1|0`, `1|1`) during parallel bulk `VCF` ingestion.
//!
//! Produces [`CapsuleVariantRecord`]s and callability run bridges bit-for-bit identical to the
//! full `parse_sample_token` + `apply_site_to_sample` pipeline while skipping intermediate
//! [`crate::vcf_tags::ParsedSampleFields`] heap vectors and general `LocalAlleleProjection`
//! derivation. Any non-standard `AD`/`PL` arity or extra `FORMAT` tag falls back cleanly.

use warptile_capsule::WarpCapsuleData;
use warptile_core::{
    CallabilityBand, CapsuleVariantRecord, ExtTagValue, GenotypeCall, LocalAlleleProjection,
    PartitionKind, PhaseInfo,
};

use super::VcfIngestOptions;
use super::bulk::{SampleCallabilityRun, normalize_band_for_profile, try_bridge_active_run};
use super::bulk_parse::{FormatLayout, parse_u8_clamped, parse_u16_clamped, parse_u32_opt};
use super::site::{PrecomputedAlt, SiteContext};
use crate::vcf_tags::TAG_LINE_ID;

/// Raw colon-delimited subfield slices captured for a fast-path biallelic ALT sample.
pub(super) struct FastAltTokens<'a> {
    pub(super) gt: GenotypeCall,
    pub(super) gq: &'a str,
    pub(super) dp: &'a str,
    pub(super) min_dp: &'a str,
    pub(super) ad: &'a str,
    pub(super) pl: &'a str,
}

enum FastField<T> {
    Absent,
    Value(T),
    Fallback,
}

/// Returns `true` when `site` and `format` satisfy all preconditions for the biallelic ALT fast
/// path (`REF` length 1, single non-symbolic ALT, germline diploid, no `END`/extra/phase/local
/// tags; in `StorageProfile::LocusGt`, non-phase extra and local-allele tags are skipped).
pub(super) fn is_fast_alt_eligible(
    fast_eligible: bool,
    site: &SiteContext,
    format: &FormatLayout,
    options: &VcfIngestOptions,
) -> bool {
    let tags_ok = if options.storage_profile.is_gt_only() {
        format.has_no_phase_tags
    } else {
        format.has_no_extra_tags
    };
    fast_eligible
        && site.old_to_new_allele.is_none()
        && site.effective_total_alts == 1
        && site.precomputed_alts.len() == 1
        && site.precomputed_alts.first().is_some_and(|a| !a.is_sym_sv)
        && site.ref_bases.len() == 1
        && site.info_end.is_none()
        && options.partition == PartitionKind::GermlineDiploid
        && !site.info_somatic
        && format.gt.is_some()
        && tags_ok
}

/// Parses standard diploid biallelic ALT `GT` strings without heap-scanning delimiters.
pub(super) fn parse_fast_biallelic_alt_gt(gt: &str) -> Option<GenotypeCall> {
    match gt {
        "0/1" => Some(GenotypeCall::diploid(Some(0), Some(1), false)),
        "1/0" => Some(GenotypeCall::diploid(Some(1), Some(0), false)),
        "1/1" => Some(GenotypeCall::diploid(Some(1), Some(1), false)),
        "0|1" => Some(GenotypeCall::diploid(Some(0), Some(1), true)),
        "1|0" => Some(GenotypeCall::diploid(Some(1), Some(0), true)),
        "1|1" => Some(GenotypeCall::diploid(Some(1), Some(1), true)),
        _ => None,
    }
}

/// Emits a biallelic ALT [`CapsuleVariantRecord`] directly into `capsule` and bridges `run`.
///
/// In `StorageProfile::LocusGt`, skips parsing and allocating `AD`/`PL`/`LAA`/`LAD`/`LPL`/`FILTER`
/// (`gq = 99`, `dp = 0`, empty `filter` => `filter_pass = true`) and bridges using
/// `CallabilityBand::Band3HighPass`.
///
/// Returns `false` (without mutating `capsule` or `run`) if `AD` or `PL` has non-standard arity
/// so the caller falls back cleanly to `process_full_sample`.
pub(super) fn emit_fast_biallelic_alt(
    site: &SiteContext,
    tokens: FastAltTokens<'_>,
    options: &VcfIngestOptions,
    capsule: &mut WarpCapsuleData,
    run: &mut SampleCallabilityRun,
) -> bool {
    let Some(alt) = site.precomputed_alts.first() else {
        return false;
    };
    if options.storage_profile.is_gt_only() {
        emit_gt_only_biallelic_alt(site, alt, tokens.gt, options.min_dp, capsule, run);
        return true;
    }
    let phased = tokens.gt.phased;

    let ad_pair = match parse_fast_ad(tokens.ad) {
        FastField::Absent => None,
        FastField::Value(v) => Some(v),
        FastField::Fallback => return false,
    };
    let pl_triple = match parse_fast_pl(tokens.pl) {
        FastField::Absent => None,
        FastField::Value(v) => Some(v),
        FastField::Fallback => return false,
    };

    let (local_alleles, alt_depth) = build_fast_local_projection(ad_pair, pl_triple);

    let dp = parse_u32_opt(tokens.dp).unwrap_or(0);
    let effective_dp = if dp > 0 {
        dp
    } else {
        site.info_dp.unwrap_or(0)
    };
    let min_dp = parse_u32_opt(tokens.min_dp);
    let gq = parse_u8_clamped(tokens.gq);

    let ext_tags = if site.info_ext_tags.is_empty() && site.line_tag.is_none() {
        Vec::new()
    } else {
        let cap = site
            .info_ext_tags
            .len()
            .saturating_add(usize::from(site.line_tag.is_some()));
        let mut tags = Vec::with_capacity(cap);
        tags.extend(site.info_ext_tags.iter().cloned());
        if let Some(line_id) = site.line_tag {
            tags.push((TAG_LINE_ID.to_owned(), ExtTagValue::Int(line_id)));
        }
        tags
    };

    capsule.records.push(CapsuleVariantRecord {
        allele_uid: alt.allele_uid,
        anchor: alt.anchor.clone(),
        payload: alt.payload.clone(),
        flags: alt.flags,
        partition: PartitionKind::GermlineDiploid,
        gt: tokens.gt,
        phase: PhaseInfo {
            phased,
            phase_set: None,
            psl: Vec::new(),
            pso: Vec::new(),
        },
        filter: site.filter.clone(),
        gq,
        dp: effective_dp,
        alt_depth,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles,
        source_alt_index: alt.alt_idx_1based,
        record_id: site.record_id.clone(),
        qual: site.qual,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        ext_tags,
    });

    let raw_band = CallabilityBand::from_gq_dp(gq, min_dp.unwrap_or(effective_dp), options.min_dp);
    let band = normalize_band_for_profile(raw_band, options.storage_profile);
    try_bridge_active_run(site, band, effective_dp, gq, capsule, run);
    true
}

fn emit_gt_only_biallelic_alt(
    site: &SiteContext,
    alt: &PrecomputedAlt,
    gt: GenotypeCall,
    min_dp: u32,
    capsule: &mut WarpCapsuleData,
    run: &mut SampleCallabilityRun,
) {
    let phased = gt.phased;
    capsule.records.push(CapsuleVariantRecord {
        allele_uid: alt.allele_uid,
        anchor: alt.anchor.clone(),
        payload: alt.payload.clone(),
        flags: alt.flags,
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo {
            phased,
            phase_set: None,
            psl: Vec::new(),
            pso: Vec::new(),
        },
        filter: Vec::new(),
        gq: 99,
        dp: 0,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: alt.alt_idx_1based,
        record_id: site.record_id.clone(),
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        ext_tags: Vec::new(),
    });
    try_bridge_active_run(
        site,
        CallabilityBand::Band3HighPass,
        min_dp,
        99,
        capsule,
        run,
    );
}

fn build_fast_local_projection(
    ad_pair: Option<(u32, u32)>,
    pl_triple: Option<[u16; 3]>,
) -> (Option<LocalAlleleProjection>, Option<u32>) {
    match (ad_pair, pl_triple) {
        (None, None) => (None, None),
        (Some((ad0, ad1)), None) => (
            Some(LocalAlleleProjection {
                laa: vec![1],
                lad: vec![ad0, ad1],
                lpl: Vec::new(),
                residual_pl: Vec::new(),
            }),
            Some(ad1),
        ),
        (None, Some([p0, p1, p2])) => (
            Some(LocalAlleleProjection {
                laa: vec![1],
                lad: Vec::new(),
                lpl: vec![p0, p1, p2],
                residual_pl: Vec::new(),
            }),
            None,
        ),
        (Some((ad0, ad1)), Some([p0, p1, p2])) => (
            Some(LocalAlleleProjection {
                laa: vec![1],
                lad: vec![ad0, ad1],
                lpl: vec![p0, p1, p2],
                residual_pl: Vec::new(),
            }),
            Some(ad1),
        ),
    }
}

/// Parses an optional biallelic `AD` subfield (`ref,alt`), falling back on non-biallelic arity.
fn parse_fast_ad(ad_tok: &str) -> FastField<(u32, u32)> {
    if ad_tok.is_empty() || ad_tok == "." {
        return FastField::Absent;
    }
    let Some((first, rest)) = ad_tok.split_once(',') else {
        return FastField::Fallback;
    };
    if rest.contains(',') {
        return FastField::Fallback;
    }
    let ad0 = first.parse::<u32>().unwrap_or(0);
    let ad1 = rest.parse::<u32>().unwrap_or(0);
    FastField::Value((ad0, ad1))
}

/// Parses an optional diploid biallelic `PL` subfield (`p0,p1,p2`), falling back on other arity.
fn parse_fast_pl(pl_tok: &str) -> FastField<[u16; 3]> {
    if pl_tok.is_empty() || pl_tok == "." {
        return FastField::Absent;
    }
    let Some((p0_str, rest1)) = pl_tok.split_once(',') else {
        return FastField::Fallback;
    };
    let Some((p1_str, p2_str)) = rest1.split_once(',') else {
        return FastField::Fallback;
    };
    if p2_str.contains(',') {
        return FastField::Fallback;
    }
    FastField::Value([
        parse_u16_clamped(p0_str),
        parse_u16_clamped(p1_str),
        parse_u16_clamped(p2_str),
    ])
}

#[cfg(test)]
mod tests {
    use warptile_capsule::CapsuleMode;
    use warptile_core::{CallsetId, CoreError, GlobalSubjectId, ModalitySlot};

    use super::super::bulk::{
        SampleCallabilityRun, is_hom_ref_gt_tok, is_missing_gt_tok, parse_bulk_batch,
        process_full_sample, try_fast_sample,
    };
    use super::super::site::IngestStreamState;
    use super::*;
    use crate::contig::ContigRegistry;

    fn empty_cap() -> WarpCapsuleData {
        WarpCapsuleData::new(
            CallsetId(1),
            GlobalSubjectId(1),
            ModalitySlot::HiFiWgs,
            CapsuleMode::LosslessClinical,
        )
    }

    #[test]
    fn fast_biallelic_alt_matches_process_full_sample_bit_for_bit() -> Result<(), CoreError> {
        let lines = vec![
            "chr1\t100\trs1\tA\tG\t99\tPASS\tDP=40;AC=3\tGT:AD:DP:GQ:PL\t0/0:30,0:30:40:0,90,900\t0/1:15,15:30:45:120,0,150\t1/0:14,16:30:48:130,0,140\t1/1:0,32:32:50:900,96,0\t0|1:12,18:30:44:140,0,110\t1|0:10,20:30:42:160,0,90\t1|1:0,28:28:55:800,84,0\t./.:0,0:0:0:0,0,0".to_owned(),
            "chr1\t101\trs2\tC\tT\t80\tPASS\tDP=25\tGT:AD:DP:GQ:PL\t0/1:10,12:22:40:100,0,120\t0/0:25,0:25:40:0,75,750\t1|1:0,25:25:40:700,75,0\t0/1:.:.:40:.\t1/0:10,10:20:35:100,0,100,50\t1/1:10:20:35:100,0,100\t0/1\t0/0:20,0:20:40:0,60,600".to_owned(),
            "chr1\t101\trs2b\tC\tA\t70\tPASS\t.\tGT:DP:GQ\t1/1:25:40\t0|1:30:50\t0/0:25:40\t./.:0:0\t1|0:18:30\t0/1:20:35\t1/0:22:38\t0/0:20:40".to_owned(),
            "chr1\t102\trs3\tG\tT\t85\tPASS\t.\tGT:AD:DP:GQ:PS\t0|1:15,15:30:45:100\t1|1:0,30:30:50:100\t0/0:30,0:30:40:.\t0/1:10,10:20:30:.\t0/0:30,0:30:40:.\t0/1:15,15:30:45:100\t0/0:30,0:30:40:.\t0/0:30,0:30:40:.".to_owned(),
        ];
        for strip in [false, true] {
            let opts = VcfIngestOptions {
                strip_cohort_info: strip,
                ..VcfIngestOptions::default()
            };
            let mut state = IngestStreamState::default();
            let mut contigs = ContigRegistry::new();
            let parsed = parse_bulk_batch(&lines, &opts, &mut state, &mut contigs, 8)?;
            assert!(parsed.first().is_some_and(|l| l.fast_alt_eligible));
            assert!(parsed.get(1).is_some_and(|l| l.fast_alt_eligible));
            assert!(parsed.get(2).is_some_and(|l| l.fast_alt_eligible));
            assert!(parsed.get(3).is_some_and(|l| !l.fast_alt_eligible));

            for s_idx in 0..8 {
                let mut fast_cap = empty_cap();
                let mut fast_run = SampleCallabilityRun::default();
                let mut slow_cap = empty_cap();
                let mut slow_run = SampleCallabilityRun::default();

                for line in &parsed {
                    let tok = line
                        .samples
                        .get(s_idx)
                        .copied()
                        .ok_or_else(|| CoreError::Codec("missing sample".to_owned()))?;
                    if !(line.fast_eligible
                        && try_fast_sample(line, tok, &opts, &mut fast_cap, &mut fast_run))
                    {
                        process_full_sample(line, tok, &opts, &mut fast_cap, &mut fast_run)?;
                    }
                    let gt_first = tok.split(':').next().unwrap_or("");
                    if line.fast_eligible
                        && (is_missing_gt_tok(gt_first) || is_hom_ref_gt_tok(gt_first))
                    {
                        assert!(try_fast_sample(
                            line,
                            tok,
                            &opts,
                            &mut slow_cap,
                            &mut slow_run
                        ));
                    } else {
                        process_full_sample(line, tok, &opts, &mut slow_cap, &mut slow_run)?;
                    }
                }
                assert_eq!(fast_cap.records, slow_cap.records);
                assert_eq!(fast_cap.ref_blocks, slow_cap.ref_blocks);
                assert_eq!(fast_cap.spanning_deletions, slow_cap.spanning_deletions);
                assert_eq!(fast_cap.witnesses, slow_cap.witnesses);
            }
        }
        Ok(())
    }
}
