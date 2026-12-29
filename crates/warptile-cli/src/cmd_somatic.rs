//! CLI handlers for `warptile somatic` (Matched Tumor-Normal & ctDNA Somatic Engine:
//! TLOD/orientation/PoN filtering, TMB, BAF/logR CNA/LOH, and COSMIC SBS96 signatures).

use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use warptile_catalog::{
    CnaCallerConfig, CnaMarkerBin, PanelOfNormals, SomaticCallEvidence, SomaticFilterConfig,
    builtin_cosmic_sbs96, call_cna_segments, compute_tmb, decompose_sbs96_nnls,
    filter_somatic_calls, tally_sbs96_spectrum,
};
use warptile_core::CoreError;

use crate::args_somatic::{SomaticArgs, SomaticCommand};

/// Dispatches `warptile somatic` subcommands.
///
/// # Errors
/// Returns [`CoreError`] on I/O, JSON parsing, or computation errors.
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
            let tmb = compute_tmb(&filtered, *callable_bp);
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
            let report = call_cna_segments(&bins, cfg);
            let payload = serde_json::to_value(&report)
                .map_err(|e| CoreError::Codec(format!("serialize CNA report: {e}")))?;
            maybe_write_json(out.as_deref(), &payload)?;
            Ok(payload)
        }
        SomaticCommand::Signatures { input, out } => {
            let calls: Vec<SomaticCallEvidence> = read_json(input, "somatic SNVs")?;
            let mut triples: Vec<(&str, &str, &str)> = Vec::with_capacity(calls.len());
            for c in &calls {
                if let Some(ctx) = c.trinuc_context.as_deref() {
                    triples.push((c.ref_bases.as_str(), c.alt_bases.as_str(), ctx));
                }
            }
            let spectrum = tally_sbs96_spectrum(triples);
            let sigs = builtin_cosmic_sbs96();
            let report = decompose_sbs96_nnls(&spectrum, &sigs)?;
            let payload = serde_json::to_value(&report)
                .map_err(|e| CoreError::Codec(format!("serialize COSMIC report: {e}")))?;
            maybe_write_json(out.as_deref(), &payload)?;
            Ok(payload)
        }
    }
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
