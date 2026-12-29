//! CLI handlers for `warptile pon` (Panel of Normals build & check from normal read-evidence
//! JSON observations).

use std::fs;

use serde_json::{Value, json};
use warptile_catalog::{NormalSiteObservation, PanelOfNormals, PonBuildConfig};
use warptile_core::{ContigId, CoreError};

use crate::args_somatic::{PonArgs, PonCommand};

/// Dispatches `warptile pon` subcommands.
///
/// # Errors
/// Returns [`CoreError`] on file I/O or codec errors.
pub fn run_pon(args: &PonArgs) -> Result<Value, CoreError> {
    match &args.command {
        PonCommand::Build {
            name,
            input,
            output,
            min_normals,
            min_vaf,
            min_alt_reads,
        } => {
            let raw = fs::read(input).map_err(|e| {
                CoreError::Storage(format!("read PoN input {}: {e}", input.display()))
            })?;
            let obs: Vec<NormalSiteObservation> = serde_json::from_slice(&raw)
                .map_err(|e| CoreError::Codec(format!("parse PoN observations JSON: {e}")))?;
            let cfg = PonBuildConfig {
                min_normal_count: *min_normals,
                min_normal_vaf: *min_vaf,
                min_alt_reads: *min_alt_reads,
            };
            let pon = PanelOfNormals::build(name, &obs, cfg);
            let wire = pon.encode_wire()?;
            fs::write(output, &wire)
                .map_err(|e| CoreError::Storage(format!("write PoN {}: {e}", output.display())))?;
            Ok(json!({
                "status": "built",
                "name": pon.name,
                "normal_samples": pon.normal_sample_count,
                "flagged_loci": pon.flagged_locus_count(),
                "flagged_alleles": pon.flagged_allele_count(),
                "bytes": wire.len(),
                "output": output.display().to_string(),
            }))
        }
        PonCommand::Check { pon, contig, pos } => {
            let wire = fs::read(pon)
                .map_err(|e| CoreError::Storage(format!("read PoN {}: {e}", pon.display())))?;
            let loaded = PanelOfNormals::decode_wire(&wire)?;
            let in_pon = match (contig, pos) {
                (Some(c), Some(p)) => Some(loaded.contains_locus(ContigId(*c), *p)),
                _ => None,
            };
            Ok(json!({
                "name": loaded.name,
                "normal_samples": loaded.normal_sample_count,
                "flagged_loci": loaded.flagged_locus_count(),
                "flagged_alleles": loaded.flagged_allele_count(),
                "in_pon": in_pon,
            }))
        }
    }
}
