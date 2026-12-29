//! CLI handlers for `warptile somatic` (Matched Tumor-Normal & ctDNA Somatic Engine:
//! TLOD/orientation/PoN filtering, callable-territory TMB, BAF/logR CNA/LOH, and authentic
//! COSMIC v3.4 SBS96 signatures).

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use warptile_analytics::{
    CnaCallerConfig, CnaMarkerBin, FilteredSomaticCall, PanelOfNormals, SomaticCallEvidence,
    SomaticFilterConfig, builtin_cosmic_sbs96, call_cna_segments, compute_tmb,
    decompose_sbs96_nnls, decompose_sbs96_nnls_with_metadata, filter_somatic_calls,
    parse_cosmic_sbs96_tsv, sbs96_channel_index, tally_sbs96_spectrum,
};
use warptile_core::{ContigId, CoreError};

use crate::args_somatic::{SomaticArgs, SomaticCommand};

/// Dispatches `warptile somatic` subcommands.
///
/// # Errors
/// Returns [`CoreError`] on I/O, JSON parsing, validation, or computation errors.
#[expect(
    clippy::too_many_lines,
    reason = "somatic filter / cna / signatures CLI subcommand dispatch"
)]
pub fn run_somatic(args: &SomaticArgs) -> Result<Value, CoreError> {
    match &args.command {
        SomaticCommand::Filter {
            input,
            pon,
            ctdna,
            tumor_only,
            callable_bp,
            out,
        } => {
            let calls: Vec<SomaticCallEvidence> = read_json(input, "somatic calls")?;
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
            let tmb = compute_tmb(&filtered, callable_bp.unwrap_or(0));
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
            sex,
            out,
        } => {
            let bins: Vec<CnaMarkerBin> = read_json(input, "CNA marker bins")?;
            let mut normal_ploidy_by_contig = BTreeMap::new();
            if let Some(raw_sex) = sex.as_deref() {
                match raw_sex.trim().to_ascii_lowercase().as_str() {
                    "m" | "male" | "xy" => {
                        normal_ploidy_by_contig.insert(ContigId(23), 1.0);
                        normal_ploidy_by_contig.insert(ContigId(24), 1.0);
                    }
                    "f" | "female" | "xx" => {}
                    other => {
                        return Err(CoreError::Codec(format!(
                            "invalid --sex {other:?} (expected M/male or F/female)"
                        )));
                    }
                }
            }
            let cfg = CnaCallerConfig {
                purity: *purity,
                ploidy: *ploidy,
                min_segment_bins: *min_bins,
                normal_ploidy_by_contig,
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
            let mut skipped_missing_context = 0_u64;
            let mut skipped_invalid_or_non_snv = 0_u64;
            for c in &calls {
                if let Some(ctx) = c.trinuc_context.as_deref() {
                    let rb = c.ref_bases.as_bytes();
                    let ab = c.alt_bases.as_bytes();
                    let cb = ctx.as_bytes();
                    let valid = matches!(
                        (rb, ab, cb),
                        ([r0], [a0], [c0, c1, c2])
                            if sbs96_channel_index(*r0, *a0, &[*c0, *c1, *c2]).is_some()
                    );
                    if valid {
                        triples.push((c.ref_bases.as_str(), c.alt_bases.as_str(), ctx));
                    } else {
                        skipped_invalid_or_non_snv = skipped_invalid_or_non_snv.saturating_add(1);
                    }
                } else {
                    skipped_missing_context = skipped_missing_context.saturating_add(1);
                }
            }
            let spectrum = tally_sbs96_spectrum(triples);
            if spectrum.iter().sum::<f64>() <= 0.0 {
                return Err(CoreError::Codec(format!(
                    "no valid SNVs with matching trinucleotide context available for COSMIC SBS96 decomposition (skipped_missing_context={skipped_missing_context}, skipped_invalid_or_non_snv={skipped_invalid_or_non_snv})"
                )));
            }
            let report = match signatures_tsv {
                Some(path) => {
                    let text = fs::read_to_string(path).map_err(|e| {
                        CoreError::Storage(format!("read COSMIC TSV {}: {e}", path.display()))
                    })?;
                    let sigs = parse_cosmic_sbs96_tsv(&text)?;
                    let label = path
                        .file_name()
                        .and_then(|n| n.to_str())
                        .unwrap_or("custom");
                    decompose_sbs96_nnls_with_metadata(&spectrum, &sigs, "custom", label)?
                }
                None => decompose_sbs96_nnls(&spectrum, &builtin_cosmic_sbs96())?,
            };
            let mut payload = serde_json::to_value(&report)
                .map_err(|e| CoreError::Codec(format!("serialize COSMIC report: {e}")))?;
            if let Some(obj) = payload.as_object_mut() {
                obj.insert(
                    "skipped_missing_context".to_owned(),
                    json!(skipped_missing_context),
                );
                obj.insert(
                    "skipped_invalid_or_non_snv".to_owned(),
                    json!(skipped_invalid_or_non_snv),
                );
            }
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
