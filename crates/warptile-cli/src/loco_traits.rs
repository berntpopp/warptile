//! The traits of an association analysis, which with `--loco` depend on the chromosome.

use std::borrow::Cow;
use std::collections::BTreeMap;
use warptile_analytics::AnalyticsEngine;

use serde_json::json;
use tracing::warn;
use warptile_analytics::{DepthFilter, LocoOptions, LocoPrediction, TraitKind};
use warptile_catalog::WarptileEngine;
use warptile_core::{ContigId, CoreError, ModalitySlot};

use crate::args_analytics::LocoArgs;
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
            let kind_tag = [match traits.kind {
                TraitKind::Quantitative => 0_u8,
                TraitKind::CaseControl => 1_u8,
            }];
            let context_digest = LocoPrediction::context_digest(
                engine,
                &traits.names,
                &traits.columns,
                traits.covariates.as_ref(),
                &options,
                modality,
                depth.is_some(),
                &kind_tag,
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
