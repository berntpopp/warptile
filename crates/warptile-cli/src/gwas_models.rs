//! The models of `warptile gwas`: one for all alleles or, with `--loco`, one for each chromosome.

use tracing::warn;
use warptile_analytics::AnalyticsEngine;
use warptile_analytics::{
    DepthFilter, DosageSource, FirthAccuracy, GeneticModel, GwasPlan, RelativesReport, TraitKind,
    relatives_memory_budget,
};
use warptile_catalog::WarptileEngine;
use warptile_core::{ContigId, CoreError, ModalitySlot};

use crate::args_analytics::{GeneticModelArg, GwasArgs};
use crate::loco_traits::LocoTraits;
use crate::traits::Traits;

/// How a model accounts for relatives, by trait, and constant covariates.
pub type Described = (Option<Vec<RelativesReport>>, Vec<Vec<String>>);

/// What the models are made of.
pub struct Models<'a> {
    traits: &'a Traits,
    modality: Option<ModalitySlot>,
    firth: FirthAccuracy,
    firth_p_threshold: f64,
    genetic: GeneticModel,
    relatives_budget: u64,
    depth: Option<DepthFilter>,
    dosages: Option<DosageSource>,
    loco: LocoTraits<'a>,
    first: Option<Described>,
}

impl<'a> Models<'a> {
    /// Fits the prediction of `--loco`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are too few people or sites for it, and query errors.
    pub fn new(
        engine: &WarptileEngine,
        args: &GwasArgs,
        traits: &'a Traits,
        modality: Option<ModalitySlot>,
        (depth, dosages): (Option<DepthFilter>, Option<DosageSource>),
        firth: FirthAccuracy,
    ) -> Result<Self, CoreError> {
        if args.loco.loco && dosages.is_some() {
            warn!("--loco predicts from whole copies; only the tests use the dosages");
        }
        let loco = LocoTraits::new(engine, &args.loco, traits, modality, depth.as_ref())?;
        Ok(Self {
            traits,
            modality,
            firth,
            firth_p_threshold: args.firth_p_threshold,
            genetic: genetic_model(args.model),
            relatives_budget: relatives_memory_budget(),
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
    pub fn plan(
        &mut self,
        engine: &WarptileEngine,
        contig: Option<ContigId>,
    ) -> Result<GwasPlan, CoreError> {
        let traits = self.traits;
        let covariates = traits.covariates.as_ref();
        let (columns, own) = self.loco.of(contig);
        let mut plan = if traits.kind == TraitKind::CaseControl {
            engine.case_control_plan_with(&columns, covariates, &own, self.modality)?
        } else if traits.related.is_some() {
            engine.related_plan(&columns, covariates, self.modality)?
        } else {
            engine.gwas_plan(&columns, covariates, self.modality)?
        };
        let related = traits.related.as_ref();
        let reports = related
            .map(|pairs| plan.correct_for_relatives_with_budget(pairs, self.relatives_budget));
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
        plan.set_firth_p_threshold(self.firth_p_threshold);
        plan.set_genetic_model(self.genetic);
        Ok(plan)
    }

    /// The description of the first model, and of the prediction.
    pub fn describe(self) -> (Option<Described>, Option<serde_json::Value>) {
        let loco = self.loco.describe();
        (self.first, loco)
    }
}

const fn genetic_model(model: GeneticModelArg) -> GeneticModel {
    match model {
        GeneticModelArg::Additive => GeneticModel::Additive,
        GeneticModelArg::Dominant => GeneticModel::Dominant,
        GeneticModelArg::Recessive => GeneticModel::Recessive,
        GeneticModelArg::Hetonly => GeneticModel::HetOnly,
        GeneticModelArg::Genotypic => GeneticModel::Genotypic,
    }
}
