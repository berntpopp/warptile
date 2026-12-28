//! The models of `warptile gwas`: one for all alleles or, with `--loco`, one for each chromosome.

use std::collections::BTreeMap;

use serde_json::json;
use tracing::warn;
use warptile_catalog::{
    DepthFilter, DosageSource, FirthAccuracy, GeneticModel, GwasPlan, LocoOptions, LocoPrediction,
    RelativesReport, WarptileEngine,
};
use warptile_core::{ContigId, CoreError, ModalitySlot};

use crate::args_analytics::{GeneticModelArg, GwasArgs};
use crate::traits::Traits;

/// How a model accounts for relatives, by trait, and constant covariates.
type Described = (Option<Vec<RelativesReport>>, Vec<Vec<String>>);

/// What the models are made of.
pub struct Models<'a> {
    engine: &'a WarptileEngine,
    traits: &'a Traits,
    modality: Option<ModalitySlot>,
    case_control: bool,
    firth: FirthAccuracy,
    genetic: GeneticModel,
    depth: Option<DepthFilter>,
    dosages: Option<DosageSource>,
    loco: Option<LocoPrediction>,
    first: Option<Described>,
}

impl<'a> Models<'a> {
    /// Fits the prediction of `--loco`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are too few people or sites for it, and query errors.
    pub fn new(
        engine: &'a WarptileEngine,
        args: &GwasArgs,
        traits: &'a Traits,
        modality: Option<ModalitySlot>,
        (depth, dosages): (Option<DepthFilter>, Option<DosageSource>),
        firth: FirthAccuracy,
    ) -> Result<Self, CoreError> {
        let options = LocoOptions {
            max_sites: args.loco_sites,
            memory: args.loco_memory.map(bytes),
            ..LocoOptions::default()
        };
        let predict = || {
            let (columns, covariates) = (&traits.columns, traits.covariates.as_ref());
            engine.loco_prediction(columns, covariates, &options, modality, depth.clone())
        };
        if args.loco && dosages.is_some() {
            warn!("--loco predicts from whole copies; only the tests use the dosages");
        }
        let loco = args.loco.then(predict).transpose()?;
        Ok(Self {
            engine,
            traits,
            modality,
            case_control: args.traits.case_control,
            firth,
            genetic: genetic_model(args.model),
            depth,
            dosages,
            loco,
            first: None,
        })
    }

    /// The model for the alleles of `contig`, or of all contigs.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a trait cannot be tested, and query errors.
    pub fn plan(&mut self, contig: Option<ContigId>) -> Result<GwasPlan, CoreError> {
        let traits = self.traits;
        let covariates = traits.covariates.as_ref();
        let loco = self.loco.as_ref().zip(contig);
        let mut plan = if self.case_control {
            let predicted = |(loco, contig): (&LocoPrediction, ContigId)| {
                let traits = 0..traits.columns.len();
                traits.map(|nth| loco.without(contig, nth)).collect()
            };
            let own: Vec<_> = loco.map(predicted).unwrap_or_default();
            let columns = &traits.columns;
            let engine = self.engine;
            engine.case_control_plan_with(columns, covariates, &own, self.modality)?
        } else {
            let left = loco.map(|(loco, contig)| loco.remove_from(&traits.columns, contig));
            let columns = left.as_ref().unwrap_or(&traits.columns);
            if traits.related.is_some() {
                self.engine
                    .related_plan(columns, covariates, self.modality)?
            } else {
                self.engine.gwas_plan(columns, covariates, self.modality)?
            }
        };
        let related = traits.related.as_ref();
        let reports = related.map(|pairs| plan.correct_for_relatives(pairs));
        let reports = reports.transpose()?;
        let constant = || plan.constant_covariates().to_vec();
        self.first.get_or_insert_with(|| (reports, constant()));
        if let Some(dosages) = &self.dosages {
            plan.use_dosages(dosages.clone())?;
        }
        if let Some(depth) = &self.depth {
            plan.require_depth(depth.clone());
        }
        plan.set_firth(self.firth);
        plan.set_genetic_model(self.genetic);
        Ok(plan)
    }

    /// The description of the first model, and of the prediction.
    pub fn describe(self) -> (Option<Described>, Option<serde_json::Value>) {
        let loco = self.loco.map(|loco| {
            let explained = self.traits.names.iter().zip(&loco.explained);
            let explained: BTreeMap<_, _> = explained.collect();
            json!({
                "sites": loco.sites,
                "usable_sites": loco.usable_sites,
                "chromosomes": loco.chromosomes(),
                "explained_variance": explained,
            })
        });
        (self.first, loco)
    }
}

const fn genetic_model(model: GeneticModelArg) -> GeneticModel {
    match model {
        GeneticModelArg::Additive => GeneticModel::Additive,
        GeneticModelArg::Dominant => GeneticModel::Dominant,
        GeneticModelArg::Recessive => GeneticModel::Recessive,
        GeneticModelArg::Hetonly => GeneticModel::HetOnly,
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
