//! CLI handlers for `warptile pon` (Panel of Normals build & check from JSON observations or
//! directly from normal callsets in an existing Warptile store).

use std::fs;

use serde_json::{Value, json};
use warptile_catalog::{LocusQuery, NormalSiteObservation, PanelOfNormals, PonBuildConfig};
use warptile_core::{ContigId, CoreError};

use crate::args_somatic::{PonArgs, PonCommand, store_access_from_uri};
use crate::cmd_somatic::parse_region_spec;
use crate::store_open::open_store_for_query;

/// Dispatches `warptile pon` subcommands.
///
/// # Errors
/// Returns [`CoreError`] on file I/O, store query, or codec errors.
pub async fn run_pon(args: &PonArgs) -> Result<Value, CoreError> {
    match &args.command {
        PonCommand::Build {
            name,
            input,
            store,
            region,
            output,
            min_normals,
            min_vaf,
            min_alt_reads,
        } => {
            if input.is_none() && store.is_none() {
                return Err(CoreError::Codec(
                    "warptile pon build requires --input <json> or --store <uri>".to_owned(),
                ));
            }
            let mut obs: Vec<NormalSiteObservation> = Vec::new();
            if let Some(in_path) = input {
                let raw = fs::read(in_path).map_err(|e| {
                    CoreError::Storage(format!("read PoN input {}: {e}", in_path.display()))
                })?;
                let parsed: Vec<NormalSiteObservation> = serde_json::from_slice(&raw)
                    .map_err(|e| CoreError::Codec(format!("parse PoN observations JSON: {e}")))?;
                obs.extend(parsed);
            }
            if let Some(uri) = store {
                let store_obs =
                    extract_normal_observations_from_store(uri, region.as_deref()).await?;
                obs.extend(store_obs);
            }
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

async fn extract_normal_observations_from_store(
    store_uri: &str,
    region: Option<&str>,
) -> Result<Vec<NormalSiteObservation>, CoreError> {
    let access = store_access_from_uri(store_uri.to_owned());
    let (engine, mut meta, _kr) = open_store_for_query(&access).await?;
    meta.ensure_alleles_loaded()?;
    let region_filter = match region {
        Some(r) => Some(parse_region_spec(r, &meta.contigs)?),
        None => None,
    };
    let mut obs = Vec::new();
    for site in meta.sorted_sites()? {
        if let Some((cid, start_0, end_0)) = region_filter
            && (site.contig != cid || site.pos_0based < start_0 || site.pos_0based >= end_0)
        {
            continue;
        }
        let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        let Ok(carriers) = engine.query_carriers(&q) else {
            continue;
        };
        for c in carriers {
            if c.dosage > 0 {
                let normal_vaf = (f64::from(c.dosage) / 2.0).clamp(0.0, 1.0);
                obs.push(NormalSiteObservation {
                    contig: site.contig,
                    pos_0based: site.pos_0based,
                    allele_uid: Some(site.allele_uid),
                    subject: c.subject,
                    normal_vaf,
                    alt_reads: u32::from(c.dosage).saturating_mul(10),
                });
            }
        }
    }
    Ok(obs)
}
