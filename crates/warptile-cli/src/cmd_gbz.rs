//! CLI handlers for `warptile gbz` (binary `.gbz` / HPRC GFA v1.1 `W`-line snarl inspection,
//! `.gbz` encoding, and dark-gene SV-QTL association tests).

use std::fs;

use serde::Deserialize;
use serde_json::{Value, json};
use warptile_analytics::{SvQtlAlleleInput, SvQtlTrait, run_dark_gene_svqtl};
use warptile_core::CoreError;
use warptile_io::{GbzGraph, RgfaGraph};

use crate::args_serve::{GbzArgs, GbzCommand};

#[derive(Deserialize)]
struct SvQtlInputFile {
    alleles: Vec<SvQtlAlleleInput>,
    trait_data: SvQtlTrait,
}

/// Dispatches `warptile gbz` subcommands.
///
/// # Errors
/// Returns [`CoreError`] on I/O, parsing, or association-test errors.
pub fn run_gbz(args: &GbzArgs) -> Result<Value, CoreError> {
    match &args.command {
        GbzCommand::Inspect {
            input,
            coord_system,
            reference_sample,
        } => {
            let name = input.to_string_lossy();
            let (node_count, walk_count, snarl_count, record_count) = if name.ends_with(".gbz")
                || name.ends_with(".gbz.gz")
                || name.ends_with(".wgbz")
                || name.ends_with(".wgbz.gz")
            {
                let gbz = GbzGraph::from_path(input)?;
                let (snarls, recs) = gbz.to_capsule_records_checked(reference_sample.as_deref())?;
                (gbz.nodes.len(), gbz.walks.len(), snarls.len(), recs.len())
            } else {
                let rgfa = RgfaGraph::from_path(input, coord_system)?;
                let (snarls, recs) = rgfa.walks_to_records_checked(reference_sample.as_deref())?;
                (
                    rgfa.segments.len(),
                    rgfa.walks.len(),
                    snarls.len(),
                    recs.len(),
                )
            };
            Ok(json!({
                "input": input.display().to_string(),
                "nodes": node_count,
                "walks": walk_count,
                "snarls": snarl_count,
                "variant_records": record_count,
            }))
        }
        GbzCommand::Encode {
            input,
            output,
            coord_system,
            reference_sample,
        } => {
            let rgfa = RgfaGraph::from_path(input, coord_system)?;
            if let Some(ref_sample) = reference_sample.as_deref() {
                let _ = rgfa.detect_snarls_for_reference(Some(ref_sample))?;
            }
            let gbz = GbzGraph::from_rgfa(&rgfa, reference_sample.as_deref());
            let wire = gbz.encode()?;
            fs::write(output, &wire)
                .map_err(|e| CoreError::Storage(format!("write GBZ {}: {e}", output.display())))?;
            Ok(json!({
                "status": "encoded",
                "nodes": gbz.nodes.len(),
                "walks": gbz.walks.len(),
                "bytes": wire.len(),
                "output": output.display().to_string(),
            }))
        }
        GbzCommand::Svqtl {
            input,
            min_maf,
            out,
        } => {
            let raw = fs::read(input).map_err(|e| {
                CoreError::Storage(format!("read SV-QTL input {}: {e}", input.display()))
            })?;
            let parsed: SvQtlInputFile = serde_json::from_slice(&raw)
                .map_err(|e| CoreError::Codec(format!("parse SV-QTL input JSON: {e}")))?;
            let report = run_dark_gene_svqtl(&parsed.alleles, &parsed.trait_data, *min_maf)?;
            let payload = serde_json::to_value(&report)
                .map_err(|e| CoreError::Codec(format!("serialize SV-QTL report: {e}")))?;
            if let Some(path) = out {
                let text = serde_json::to_vec_pretty(&payload)
                    .map_err(|e| CoreError::Codec(format!("format SV-QTL JSON: {e}")))?;
                fs::write(path, text)
                    .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
            }
            Ok(payload)
        }
    }
}
