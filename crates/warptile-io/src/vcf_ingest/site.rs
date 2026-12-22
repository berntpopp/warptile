//! Site-level `VCF`/`BCF` context extraction, `GVCF` `<NON_REF>`/`<*>` ALT partitioning, and
//! once-per-site `AlleleUid` precomputation shared between `RecordBuf` and parallel bulk ingest.

use noodles::vcf;
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, ContigId, CoreError, ExtTagValue, LocusAnchor, SvClaim,
};

use super::VcfIngestOptions;
use super::sv::{
    SymbolicSvInput, build_symbolic_sv_allele, compute_linear_allele_flags, is_gvcf_symbolic_alt,
    is_symbolic_sv_alt, normalize_alt_bytes,
};
use crate::contig::ContigRegistry;
use crate::vcf_tags::{
    INFO_EXT_PREFIX, STANDARD_INFO_KEYS, info_val_f64, info_val_i32, info_val_mod_u8, info_val_str,
    info_val_to_ext, info_val_u32, parse_svclaim_str,
};

/// Tracks the previous locus seen during streaming ingest so co-located VCF lines receive distinct
/// `WARP:LINE_ID` tags and monotonic site ordinals without inflating single-line biallelic records.
#[derive(Debug, Default)]
pub(super) struct IngestStreamState {
    last_locus: Option<(ContigId, u32)>,
    next_line_id: i64,
    site_ordinal: u32,
}

impl IngestStreamState {
    pub(super) fn tag_for_locus(
        &mut self,
        contig: ContigId,
        pos_0based: u32,
        real_alt_count: usize,
    ) -> (Option<i64>, u32) {
        self.next_line_id = self.next_line_id.saturating_add(1);
        let same_as_prev = self.last_locus == Some((contig, pos_0based));
        if !same_as_prev {
            self.site_ordinal = self.site_ordinal.saturating_add(1);
            self.last_locus = Some((contig, pos_0based));
        }
        let tag = if same_as_prev || real_alt_count > 1 {
            Some(self.next_line_id)
        } else {
            None
        };
        (tag, self.site_ordinal)
    }
}

pub(super) struct PrecomputedAlt {
    pub(super) alt_str: String,
    pub(super) alt_idx_1based: u16,
    pub(super) is_sym_sv: bool,
    pub(super) alt_bases: Vec<u8>,
    pub(super) anchor: LocusAnchor,
    pub(super) payload: AllelePayload,
    pub(super) flags: AlleleFlags,
    pub(super) allele_uid: AlleleUid,
}

pub(super) struct SiteContext {
    pub(super) contig: ContigId,
    pub(super) pos_0based: u32,
    pub(super) site_ordinal: u32,
    pub(super) ref_bases: Vec<u8>,
    pub(super) alts: Vec<String>,
    pub(super) real_alts: Vec<String>,
    pub(super) precomputed_alts: Vec<PrecomputedAlt>,
    pub(super) gvcf_non_ref: Option<String>,
    pub(super) old_to_new_allele: Option<Vec<Option<u16>>>,
    pub(super) effective_total_alts: u16,
    pub(super) line_tag: Option<i64>,
    pub(super) filter: Vec<String>,
    pub(super) record_id: Option<String>,
    pub(super) qual: Option<f32>,
    pub(super) info_end: Option<u32>,
    pub(super) info_dp: Option<u32>,
    pub(super) info_svlen: Option<i32>,
    pub(super) info_af: Option<f64>,
    pub(super) info_svtype: Option<String>,
    pub(super) info_svclaim: Option<SvClaim>,
    pub(super) info_somatic: bool,
    pub(super) info_m5mc: Option<u8>,
    pub(super) info_m5hmc: Option<u8>,
    pub(super) info_ext_tags: Vec<(String, ExtTagValue)>,
    pub(super) is_mito: bool,
}

pub(super) fn extract_site_context(
    record: &vcf::variant::RecordBuf,
    options: &VcfIngestOptions,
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
    let (line_tag, site_ordinal) = state.tag_for_locus(contig, pos_0based, real_alts.len());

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
        site_ordinal,
        ref_bases,
        alts,
        real_alts,
        precomputed_alts: Vec::new(),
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
    parse_site_info(record.info(), options.strip_cohort_info, &mut ctx);
    ctx.precomputed_alts = precompute_site_alts(&ctx, options)?;
    Ok(ctx)
}

pub(super) fn precompute_site_alts(
    site: &SiteContext,
    options: &VcfIngestOptions,
) -> Result<Vec<PrecomputedAlt>, CoreError> {
    let mut out = Vec::with_capacity(site.real_alts.len());
    for (idx_0, alt_str) in site.real_alts.iter().enumerate() {
        let alt_idx_1based =
            u16::try_from(idx_0.saturating_add(1)).map_err(|_| CoreError::IntegerOverflow {
                context: "VCF ALT index (u16)",
            })?;
        let (is_sym_sv, alt_bases, anchor, payload, flags) = resolve_alt_allele(site, alt_str)?;
        let allele_uid = AlleleUid::compute(options.coord_system, &anchor, &payload);
        out.push(PrecomputedAlt {
            alt_str: alt_str.clone(),
            alt_idx_1based,
            is_sym_sv,
            alt_bases,
            anchor,
            payload,
            flags,
            allele_uid,
        });
    }
    Ok(out)
}

pub(super) type PartitionedAlts = (Vec<String>, Option<String>, Option<Vec<Option<u16>>>, u16);

pub(super) fn partition_gvcf_alts(alts: &[String]) -> Result<PartitionedAlts, CoreError> {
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

fn parse_site_info(
    info: &vcf::variant::record_buf::Info,
    strip_cohort_info: bool,
    ctx: &mut SiteContext,
) {
    let keep_ext = !strip_cohort_info;
    for (key, opt_val) in info.keys().zip(info.values()) {
        let k = key.as_str();
        let Some(val) = opt_val else {
            continue;
        };
        match k {
            "END" => {
                ctx.info_end = info_val_u32(val);
                if keep_ext {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}END"), info_val_to_ext(val)));
                }
            }
            "DP" => {
                ctx.info_dp = info_val_u32(val);
                if keep_ext {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}DP"), info_val_to_ext(val)));
                }
            }
            "SVLEN" => {
                ctx.info_svlen = info_val_i32(val);
                if keep_ext {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}SVLEN"), info_val_to_ext(val)));
                }
            }
            "AF" => {
                ctx.info_af = info_val_f64(val);
                if keep_ext {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}AF"), info_val_to_ext(val)));
                }
            }
            "SVTYPE" => {
                ctx.info_svtype = info_val_str(val);
                if keep_ext {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}SVTYPE"), info_val_to_ext(val)));
                }
            }
            "SVCLAIM" => {
                ctx.info_svclaim = info_val_str(val).as_deref().and_then(parse_svclaim_str);
                if keep_ext {
                    ctx.info_ext_tags
                        .push((format!("{INFO_EXT_PREFIX}SVCLAIM"), info_val_to_ext(val)));
                }
            }
            "SOMATIC" => ctx.info_somatic = true,
            "M5mC" | "M5MC" => ctx.info_m5mc = info_val_mod_u8(val),
            "M5hmC" | "M5HMC" => ctx.info_m5hmc = info_val_mod_u8(val),
            _ if keep_ext && !STANDARD_INFO_KEYS.contains(&k) => {
                ctx.info_ext_tags
                    .push((format!("{INFO_EXT_PREFIX}{k}"), info_val_to_ext(val)));
            }
            _ => {}
        }
    }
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
