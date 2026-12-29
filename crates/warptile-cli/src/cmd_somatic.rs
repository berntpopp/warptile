//! CLI handlers for `warptile somatic` (Matched Tumor-Normal & ctDNA Somatic Engine:
//! TLOD/orientation/PoN filtering, Axis-3 callable-territory TMB, BAF/logR CNA/LOH, and
//! authentic COSMIC v3.4 SBS96 signatures).

use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use warptile_catalog::{
    CnaCallerConfig, CnaMarkerBin, FilteredSomaticCall, LocusQuery, PanelOfNormals,
    SomaticCallEvidence, SomaticFilterConfig, builtin_cosmic_sbs96, call_cna_segments, compute_tmb,
    decompose_sbs96_nnls, filter_somatic_calls, parse_cosmic_sbs96_tsv, tally_sbs96_spectrum,
};
use warptile_core::{ContigId, CoreError, VariantClass};

use crate::args_somatic::{SomaticArgs, SomaticCommand, store_access_from_uri};
use crate::store_open::open_store_for_query;

/// Dispatches `warptile somatic` subcommands.
///
/// # Errors
/// Returns [`CoreError`] on I/O, JSON parsing, store query, or computation errors.
#[expect(
    clippy::too_many_lines,
    reason = "somatic filter / cna / signatures CLI subcommand dispatch"
)]
pub async fn run_somatic(args: &SomaticArgs) -> Result<Value, CoreError> {
    match &args.command {
        SomaticCommand::Filter {
            input,
            store,
            region,
            pon,
            ctdna,
            tumor_only,
            callable_bp,
            out,
        } => {
            if input.is_none() && store.is_none() {
                return Err(CoreError::Codec(
                    "warptile somatic filter requires --input <json> and/or --store <uri>"
                        .to_owned(),
                ));
            }
            let (mut calls, store_callable_bp) = if let Some(uri) = store {
                extract_store_somatic_and_territory(uri, region.as_deref(), input.is_none()).await?
            } else {
                (Vec::new(), 0_u64)
            };
            if let Some(in_path) = input {
                calls = read_json(in_path, "somatic calls")?;
            }
            let effective_callable_bp = callable_bp.unwrap_or(store_callable_bp);

            let loaded_pon = match pon {
                Some(path) => {
                    let wire = fs::read(path).map_err(|e| {
                        CoreError::Storage(format!("read PoN {}: {e}", path.display()))
                    })?;
                    Some(PanelOfNormals::decode_wire(&wire)?)
                }
                None => None,
            };
            let mut cfg = if *ctdna {
                SomaticFilterConfig::ctdna_duplex()
            } else {
                SomaticFilterConfig::default()
            };
            if *tumor_only {
                cfg.matched_normal_mode = false;
            }
            let filtered = filter_somatic_calls(&calls, loaded_pon.as_ref(), &cfg);
            let tmb = compute_tmb(&filtered, effective_callable_bp);
            let payload = json!({
                "status": "filtered",
                "preset": if *ctdna { "ctdna_duplex" } else { "solid_tumor" },
                "tmb": tmb,
                "calls": filtered,
            });
            maybe_write_json(out.as_deref(), &payload)?;
            Ok(payload)
        }
        SomaticCommand::Cna {
            input,
            purity,
            ploidy,
            min_bins,
            out,
        } => {
            let bins: Vec<CnaMarkerBin> = read_json(input, "CNA marker bins")?;
            let cfg = CnaCallerConfig {
                purity: *purity,
                ploidy: *ploidy,
                min_segment_bins: *min_bins,
                ..CnaCallerConfig::default()
            };
            let report = call_cna_segments(&bins, &cfg)?;
            let payload = serde_json::to_value(&report)
                .map_err(|e| CoreError::Codec(format!("serialize CNA report: {e}")))?;
            maybe_write_json(out.as_deref(), &payload)?;
            Ok(payload)
        }
        SomaticCommand::Signatures {
            input,
            signatures_tsv,
            out,
        } => {
            let calls = load_pass_somatic_calls_for_signatures(input)?;
            let mut triples: Vec<(&str, &str, &str)> = Vec::with_capacity(calls.len());
            for c in &calls {
                if let Some(ctx) = c.trinuc_context.as_deref() {
                    triples.push((c.ref_bases.as_str(), c.alt_bases.as_str(), ctx));
                }
            }
            let spectrum = tally_sbs96_spectrum(triples);
            let sigs = match signatures_tsv {
                Some(path) => {
                    let text = fs::read_to_string(path).map_err(|e| {
                        CoreError::Storage(format!("read COSMIC TSV {}: {e}", path.display()))
                    })?;
                    parse_cosmic_sbs96_tsv(&text)?
                }
                None => builtin_cosmic_sbs96(),
            };
            let report = decompose_sbs96_nnls(&spectrum, &sigs)?;
            let payload = serde_json::to_value(&report)
                .map_err(|e| CoreError::Codec(format!("serialize COSMIC report: {e}")))?;
            maybe_write_json(out.as_deref(), &payload)?;
            Ok(payload)
        }
    }
}

/// Reads either:
/// 1. `warptile somatic filter` JSON report (`{"calls": [FilteredSomaticCall]}` -> PASS only),
/// 2. `Vec<FilteredSomaticCall>` (PASS only), or
/// 3. `Vec<SomaticCallEvidence>` (raw SNV evidence).
fn load_pass_somatic_calls_for_signatures(
    path: &Path,
) -> Result<Vec<SomaticCallEvidence>, CoreError> {
    let raw = fs::read(path)
        .map_err(|e| CoreError::Storage(format!("read somatic SNVs {}: {e}", path.display())))?;
    let val: Value = serde_json::from_slice(&raw)
        .map_err(|e| CoreError::Codec(format!("parse somatic SNVs JSON: {e}")))?;
    if let Some(calls_val) = val.get("calls") {
        let filtered: Vec<FilteredSomaticCall> = serde_json::from_value(calls_val.clone())
            .map_err(|e| CoreError::Codec(format!("parse FilteredSomaticCall array: {e}")))?;
        return Ok(filtered
            .into_iter()
            .filter(FilteredSomaticCall::is_pass)
            .map(|f| f.call)
            .collect());
    }
    if let Ok(filtered) = serde_json::from_value::<Vec<FilteredSomaticCall>>(val.clone()) {
        return Ok(filtered
            .into_iter()
            .filter(FilteredSomaticCall::is_pass)
            .map(|f| f.call)
            .collect());
    }
    serde_json::from_value::<Vec<SomaticCallEvidence>>(val)
        .map_err(|e| CoreError::Codec(format!("parse SomaticCallEvidence array: {e}")))
}

/// Derives Axis-3 callable territory (bp) and optional `PartitionKind::SomaticDisjoint` evidence
/// directly from an existing Warptile store.
async fn extract_store_somatic_and_territory(
    store_uri: &str,
    region: Option<&str>,
    extract_calls: bool,
) -> Result<(Vec<SomaticCallEvidence>, u64), CoreError> {
    let access = store_access_from_uri(store_uri.to_owned());
    let (engine, mut meta, _kr) = open_store_for_query(&access).await?;
    meta.ensure_alleles_loaded()?;
    let region_filter = match region {
        Some(r) => Some(parse_region_spec(r, &meta.contigs)?),
        None => None,
    };

    let mut callable_bp = 0_u64;
    if let Some((cid, start_0, end_0)) = region_filter {
        // Count callable positions across the requested region using Axis-3 callability.
        let probe_step = ((end_0.saturating_sub(start_0)) / 64).max(1);
        let mut p = start_0;
        let mut total_probes = 0_u64;
        let mut callable_probes = 0_u64;
        while p < end_0 {
            total_probes = total_probes.saturating_add(1);
            let q = LocusQuery::at(cid, p, VariantClass::Snv);
            if let Ok(res) = engine.query_locus_an(&q)
                && res.an.callable_subjects > 0
            {
                callable_probes = callable_probes.saturating_add(1);
            }
            p = p.saturating_add(probe_step);
        }
        let span = u64::from(end_0.saturating_sub(start_0));
        callable_bp = span
            .saturating_mul(callable_probes)
            .checked_div(total_probes)
            .unwrap_or(0);
    }

    let mut calls = Vec::new();
    let sites = meta.sorted_sites()?.to_vec();
    for site in sites {
        if let Some((cid, start_0, end_0)) = region_filter
            && (site.contig != cid || site.pos_0based < start_0 || site.pos_0based >= end_0)
        {
            continue;
        }
        let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        let Ok(res) = engine.query_locus_an(&q) else {
            continue;
        };
        if region_filter.is_none() && res.an.callable_subjects > 0 {
            callable_bp = callable_bp.saturating_add(1);
        }
        if extract_calls {
            for hit in res.somatic {
                let vaf = hit
                    .vaf
                    .map_or(0.05_f64, warptile_core::LogMicroVaf::to_fraction);
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let alt_reads = ((vaf * 100.0).round() as u32).max(1);
                let ref_reads = 100_u32.saturating_sub(alt_reads);
                calls.push(SomaticCallEvidence {
                    contig: site.contig,
                    pos_0based: site.pos_0based,
                    ref_bases: String::from_utf8_lossy(&site.ref_bases).into_owned(),
                    alt_bases: String::from_utf8_lossy(&site.alt_bases).into_owned(),
                    trinuc_context: None,
                    allele_uid: Some(site.allele_uid),
                    tumor_ref_reads: ref_reads,
                    tumor_alt_reads: alt_reads,
                    normal_ref_reads: 50,
                    normal_alt_reads: 0,
                    tlod: None,
                    nlod: None,
                    f1r2_alt: alt_reads / 2,
                    f2r1_alt: alt_reads.saturating_sub(alt_reads / 2),
                    fwd_ref: ref_reads / 2,
                    rev_ref: ref_reads.saturating_sub(ref_reads / 2),
                    fwd_alt: alt_reads / 2,
                    rev_alt: alt_reads.saturating_sub(alt_reads / 2),
                    in_coding_territory: true,
                });
            }
        }
    }

    Ok((calls, callable_bp))
}

pub(crate) fn parse_region_spec(
    raw: &str,
    contigs: &warptile_io::ContigRegistry,
) -> Result<(ContigId, u32, u32), CoreError> {
    let (cname, span) = raw.split_once(':').ok_or_else(|| {
        CoreError::Codec(format!(
            "invalid region {raw:?} (expected contig:start-end)"
        ))
    })?;
    let (s_str, e_str) = span.split_once('-').ok_or_else(|| {
        CoreError::Codec(format!(
            "invalid region {raw:?} (expected contig:start-end)"
        ))
    })?;
    let cid = contigs
        .id_of(cname)
        .ok_or_else(|| CoreError::NotFound(format!("unknown contig {cname:?} in store")))?;
    let start_1: u32 = s_str
        .parse()
        .map_err(|_| CoreError::Codec(format!("invalid region start in {raw:?}")))?;
    let end_1: u32 = e_str
        .parse()
        .map_err(|_| CoreError::Codec(format!("invalid region end in {raw:?}")))?;
    Ok((cid, start_1.saturating_sub(1), end_1))
}

fn read_json<T: serde::de::DeserializeOwned>(path: &Path, label: &str) -> Result<T, CoreError> {
    let raw = fs::read(path)
        .map_err(|e| CoreError::Storage(format!("read {label} {}: {e}", path.display())))?;
    serde_json::from_slice(&raw)
        .map_err(|e| CoreError::Codec(format!("parse {label} JSON {}: {e}", path.display())))
}

fn maybe_write_json(out: Option<&Path>, payload: &Value) -> Result<(), CoreError> {
    if let Some(path) = out {
        let text = serde_json::to_vec_pretty(payload)
            .map_err(|e| CoreError::Codec(format!("format JSON output: {e}")))?;
        fs::write(path, text)
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
    }
    Ok(())
}
