//! The traits of an association analysis, which with `--loco` depend on the chromosome.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::path::Path;
use warptile_analytics::AnalyticsEngine;

use serde_json::json;
use sha2::{Digest as _, Sha256};
use tracing::warn;
use warptile_analytics::{DepthFilter, LocoOptions, LocoPrediction, TraitKind};
use warptile_catalog::WarptileEngine;
use warptile_core::{ContigId, CoreError, ModalitySlot};

use crate::args_analytics::LocoArgs;
use crate::coverage_layer::Coverage;
use crate::traits::Traits;

/// One value per subject, for each trait.
type Columns = Vec<Vec<Option<f64>>>;

/// Traits, and what other chromosomes predict of them.
pub struct LocoTraits<'a> {
    traits: &'a Traits,
    loco: Option<LocoPrediction>,
}

impl<'a> LocoTraits<'a> {
    /// Fits or loads the Step-1 LOCO prediction if `args` ask for one (`#25`, `H2`, `M6`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are too few people or sites for it, if a loaded
    /// `.wloc` file does not match the current context digest, and query errors.
    pub fn new(
        engine: &WarptileEngine,
        args: &LocoArgs,
        traits: &'a Traits,
        modality: Option<ModalitySlot>,
        depth: Option<&DepthFilter>,
    ) -> Result<Self, CoreError> {
        let loco = if args.loco {
            let options = LocoOptions {
                max_sites: args.loco_sites,
                memory: args.loco_memory.map(bytes),
                ..LocoOptions::default()
            };
            let extra_tag = build_loco_extra_tag(traits.kind, args, engine.assume_hom_ref())?;
            let context_digest = LocoPrediction::context_digest(
                engine,
                &traits.names,
                &traits.columns,
                traits.covariates.as_ref(),
                &options,
                modality,
                depth.is_some(),
                &extra_tag,
            );
            let pred = if let Some(load_path) = &args.load_loco {
                let live = engine.live_subjects(modality)?;
                LocoPrediction::load_from_path(load_path, &traits.names, &live, context_digest)?
            } else {
                let (columns, covariates) = (&traits.columns, traits.covariates.as_ref());
                let pred = engine.loco_prediction(
                    columns,
                    covariates,
                    &options,
                    modality,
                    depth.cloned(),
                )?;
                if let Some(save_path) = &args.save_loco {
                    let live = engine.live_subjects(modality)?;
                    pred.save_to_path(save_path, &traits.names, &live, context_digest)?;
                }
                pred
            };
            if pred.block_size < LocoPrediction::DEFAULT_BLOCK_SIZE {
                warn!(
                    block_size = pred.block_size,
                    default_block_size = LocoPrediction::DEFAULT_BLOCK_SIZE,
                    "LOCO Level-0 block size was reduced automatically to fit memory budget"
                );
            }
            Some(pred)
        } else {
            None
        };
        Ok(Self { traits, loco })
    }

    /// The traits to test alleles of `contig` for, and a further covariate for each: quantitative
    /// traits are tested less the prediction, and for case-control traits it is that covariate.
    pub fn of(&self, contig: Option<ContigId>) -> (Cow<'a, [Vec<Option<f64>>]>, Columns) {
        let columns = &self.traits.columns;
        match (self.loco.as_ref().zip(contig), self.traits.kind) {
            (None, _) => (Cow::Borrowed(columns), Vec::new()),
            (Some((loco, contig)), TraitKind::Quantitative) => {
                (Cow::Owned(loco.remove_from(columns, contig)), Vec::new())
            }
            (Some((loco, contig)), TraitKind::CaseControl) => {
                let predicted = (0..columns.len()).map(|nth| loco.without(contig, nth));
                (Cow::Borrowed(columns), predicted.collect())
            }
        }
    }

    /// The description of the prediction.
    pub fn describe(&self) -> Option<serde_json::Value> {
        let loco = self.loco.as_ref()?;
        let explained = self.traits.names.iter().zip(&loco.explained);
        let explained: BTreeMap<_, _> = explained.collect();
        Some(json!({
            "sites": loco.sites,
            "usable_sites": loco.usable_sites,
            "total_usable_sites": loco.total_usable_sites,
            "block_size": loco.block_size,
            "chromosomes": loco.chromosomes(),
            "explained_variance": explained,
        }))
    }
}

/// Bytes of some gigabytes.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "clap has checked that the number is not negative, and `as` stops at the largest one"
)]
fn bytes(gigabytes: f64) -> u64 {
    (gigabytes * 1e9) as u64
}

/// Encodes trait kind, exact `--min-depth` + coverage sidecar digest, `--genotypes` expression,
/// `--define` entries, and `--definitions` file contents verbatim per `docs/spec/wloc-v1.md`
/// (`H2`, `M-1`).
fn build_loco_extra_tag(
    kind: TraitKind,
    args: &LocoArgs,
    assume_hom_ref: Option<&warptile_catalog::AssumeHomRef>,
) -> Result<Vec<u8>, CoreError> {
    let mut out = Vec::new();
    out.push(match kind {
        TraitKind::Quantitative => 0_u8,
        TraitKind::CaseControl => 1_u8,
    });
    if let Some(min_depth) = args.context_min_depth {
        out.push(1_u8);
        out.extend_from_slice(&min_depth.to_le_bytes());
        let cov_dir = args.context_coverage_dir.as_deref().ok_or_else(|| {
            CoreError::Codec(
                "missing coverage directory for --min-depth LOCO context digest".to_owned(),
            )
        })?;
        out.extend_from_slice(&coverage_sidecar_digest(cov_dir)?);
    } else {
        out.push(0_u8);
        out.extend_from_slice(&0_u32.to_le_bytes());
    }
    if let Some(ref expr) = args.context_genotypes {
        out.push(1_u8);
        out.extend_from_slice(&(expr.len() as u64).to_le_bytes());
        out.extend_from_slice(expr.as_bytes());
    } else {
        out.push(0_u8);
    }
    out.extend_from_slice(&(args.context_define.len() as u64).to_le_bytes());
    for def in &args.context_define {
        out.extend_from_slice(&(def.len() as u64).to_le_bytes());
        out.extend_from_slice(def.as_bytes());
    }
    out.extend_from_slice(&(args.context_definition_files.len() as u64).to_le_bytes());
    for path in &args.context_definition_files {
        let bytes = std::fs::read(path).map_err(|e| {
            CoreError::Storage(format!(
                "read --definitions file {} for LOCO context digest: {e}",
                path.display()
            ))
        })?;
        out.extend_from_slice(&(bytes.len() as u64).to_le_bytes());
        out.extend_from_slice(&bytes);
    }
    if let Some(mode) = assume_hom_ref {
        out.extend_from_slice(b"assume-hom-ref-v1");
        if let Some(targets) = mode.targets() {
            out.push(2_u8);
            out.extend_from_slice(&(targets.len() as u64).to_le_bytes());
            for (contig, spans) in targets {
                out.extend_from_slice(&contig.0.to_le_bytes());
                out.extend_from_slice(&(spans.len() as u64).to_le_bytes());
                for &(start, end) in spans {
                    out.extend_from_slice(&start.to_le_bytes());
                    out.extend_from_slice(&end.to_le_bytes());
                }
            }
        } else {
            out.push(1_u8);
        }
        if mode.has_subject_coverage() {
            out.push(3_u8);
            if let Some(digest) = mode.coverage_digest() {
                out.extend_from_slice(digest);
            } else if let Some(cov_dir) = args.context_coverage_dir.as_deref() {
                out.extend_from_slice(&coverage_sidecar_digest(cov_dir)?);
            }
        }
    }
    Ok(out)
}

/// SHA-256 fingerprint of the active coverage sidecar mapping (subject -> track SHA-256, target
/// flag, depth levels, and per-level covered base counts) so replacing a sample's coverage track
/// without a manifest commit invalidates persisted `.wloc` files (`M-1`).
fn coverage_sidecar_digest(cov_dir: &Path) -> Result<[u8; 32], CoreError> {
    let coverage = Coverage::open(cov_dir)?;
    let subjects = coverage.subjects();
    let mut h = Sha256::new();
    h.update(b"warptile-wloc-v1-coverage");
    h.update((subjects.len() as u64).to_le_bytes());
    for (subject, cov) in subjects {
        h.update(subject.0.to_le_bytes());
        h.update((cov.track.sha256.len() as u64).to_le_bytes());
        h.update(cov.track.sha256.as_bytes());
        h.update([u8::from(cov.track.targets)]);
        h.update((cov.levels.len() as u64).to_le_bytes());
        for &level in cov.levels {
            h.update(level.to_le_bytes());
        }
        h.update((cov.track.bases.len() as u64).to_le_bytes());
        for &bases in &cov.track.bases {
            h.update(bases.to_le_bytes());
        }
    }
    Ok(h.finalize().into())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn loco_extra_tag_distinguishes_assume_hom_ref_coverage_and_wcov_digest() {
        let args = LocoArgs {
            loco: true,
            loco_sites: 100_000,
            loco_memory: None,
            save_loco: None,
            load_loco: None,
            context_min_depth: None,
            context_coverage_dir: None,
            context_genotypes: None,
            context_define: Vec::new(),
            context_definition_files: Vec::new(),
        };
        let plain = warptile_catalog::AssumeHomRef::genome_wide();
        let cov_a = warptile_catalog::AssumeHomRef::genome_wide()
            .with_coverage_digest([1_u8; 32])
            .with_subject_coverage(|_, _, _, _| Ok(()));
        let cov_b = warptile_catalog::AssumeHomRef::genome_wide()
            .with_coverage_digest([2_u8; 32])
            .with_subject_coverage(|_, _, _, _| Ok(()));
        let t_none = build_loco_extra_tag(TraitKind::Quantitative, &args, None).unwrap();
        let t_plain = build_loco_extra_tag(TraitKind::Quantitative, &args, Some(&plain)).unwrap();
        let t_cov_a = build_loco_extra_tag(TraitKind::Quantitative, &args, Some(&cov_a)).unwrap();
        let t_cov_b = build_loco_extra_tag(TraitKind::Quantitative, &args, Some(&cov_b)).unwrap();
        assert_ne!(t_none, t_plain);
        assert_ne!(t_plain, t_cov_a);
        assert_ne!(t_cov_a, t_cov_b);
    }
}
