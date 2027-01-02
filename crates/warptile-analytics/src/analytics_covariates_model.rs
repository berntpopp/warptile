//! Covariate table validation and per-missingness-group model assembly.

use std::collections::BTreeMap;

use warptile_core::CoreError;

use super::Design;
use crate::analytics_gwas::{GwasSite, GwasTraitResult};
use crate::analytics_linalg::Collinear;
use crate::analytics_planes::Planes;
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_table::{Table, dense_columns, is_constant, value};

/// Numeric covariates of a GWAS, one value per live subject.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GwasCovariates {
    /// Covariate names, used in messages.
    pub names: Vec<String>,
    /// `columns[covariate][subject]` in the order of
    /// [`WarptileEngine::live_subjects`](warptile_catalog::WarptileEngine::live_subjects); `None` marks a
    /// missing value, which excludes the subject from every trait.
    pub columns: Vec<Vec<Option<f64>>>,
}

/// Result of [`crate::AnalyticsEngine::gwas_linear_covariates`].
#[derive(Debug, Clone, PartialEq)]
pub struct AdjustedGwas {
    /// Association of every allele with every trait.
    pub sites: Vec<GwasSite>,
    /// Per trait, the covariates left out because all its subjects share one value.
    pub constant_covariates: Vec<Vec<String>>,
}

/// Columns of the traits that are constant or explained by the covariates, so that no test has a result.
///
/// # Errors
/// Returns [`CoreError::Codec`] on dimension mismatches, non-finite values, or collinear covariates.
pub fn untestable_traits(
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
) -> Result<Vec<usize>, CoreError> {
    let none = GwasCovariates::default();
    let subjects = phenotypes.first().map_or(0, Vec::len);
    let model = AdjustedModel::new(phenotypes, covariates.unwrap_or(&none), subjects)?;
    let all = model.designs.iter();
    let all = all.flat_map(|d| d.traits.iter().zip(&d.residual_squares));
    Ok(all
        .filter(|(_, left)| **left <= 0.0)
        .map(|(t, _)| *t)
        .collect())
}

/// Regressions of a GWAS with covariates, ready to be applied to sites.
pub(crate) struct AdjustedModel {
    table: Table,
    pub(crate) designs: Vec<Design>,
    pub(crate) constant_covariates: Vec<Vec<String>>,
}

impl AdjustedModel {
    /// Checks and fits the covariates for every distinct set of analysed subjects.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatches, non-finite values, or collinear
    /// covariates.
    pub(crate) fn new(
        phenotypes: &[Vec<Option<f64>>],
        covariates: &GwasCovariates,
        n_subjects: usize,
    ) -> Result<Self, CoreError> {
        if covariates.names.len() != covariates.columns.len() {
            return Err(CoreError::Codec(format!(
                "{} covariate names for {} covariate columns",
                covariates.names.len(),
                covariates.columns.len()
            )));
        }
        let table = Table {
            n_subjects,
            phenotypes: dense_columns("phenotype trait", phenotypes, n_subjects)?,
            covariates: dense_columns("covariate", &covariates.columns, n_subjects)?,
        };
        let complete: Vec<bool> = (0..n_subjects)
            .map(|s| table.covariates.iter().all(|c| !value(c, s).is_nan()))
            .collect();
        let mut groups: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
        for (trait_idx, y) in table.phenotypes.iter().enumerate() {
            let members = y.iter().zip(&complete).enumerate();
            let members = members.filter(|(_, (y, complete))| **complete && !y.is_nan());
            let members = members.map(|(s, _)| s).collect();
            groups.entry(members).or_default().push(trait_idx);
        }
        let name = |c: usize| covariates.names.get(c).map_or("?", String::as_str);
        let mut constant_covariates = vec![Vec::new(); table.phenotypes.len()];
        let mut designs = Vec::with_capacity(groups.len());
        for (members, traits) in groups {
            // As in plink2, a constant covariate repeats the intercept and is left out.
            let (constant, varying): (Vec<usize>, Vec<usize>) = (0..table.covariates.len())
                .partition(|&c| {
                    table
                        .covariates
                        .get(c)
                        .is_none_or(|c| is_constant(c, &members))
                });
            if !members.is_empty() {
                for &t in &traits {
                    if let Some(names) = constant_covariates.get_mut(t) {
                        *names = constant.iter().map(|&c| name(c).to_owned()).collect();
                    }
                }
            }
            let design =
                Design::new(&table, &members, varying, traits.clone()).map_err(|problem| {
                    let problem = match problem {
                        Collinear::Correlated(a, b, r) => format!(
                            "covariates {:?} and {:?} have a correlation of {r:.6}",
                            name(a),
                            name(b)
                        ),
                        Collinear::Inflated(c, vif) => format!(
                            "covariate {:?} is nearly a linear combination of the others (variance \
                         inflation factor {vif:.1})",
                            name(c)
                        ),
                    };
                    CoreError::Codec(format!(
                        "{problem} among the {} subjects with trait column {}: remove a redundant \
                     covariate",
                        members.len(),
                        traits.first().map_or(0, |t| t.saturating_add(1)),
                    ))
                })?;
            designs.push(design);
        }
        Ok(Self {
            table,
            designs,
            constant_covariates,
        })
    }

    pub(crate) const fn n_traits(&self) -> usize {
        self.table.phenotypes.len()
    }

    /// Per site, one result per trait, in input order.
    pub(crate) fn regress(&self, sites: &[SiteGenotypes]) -> Vec<Vec<GwasTraitResult>> {
        let mut out =
            vec![vec![GwasTraitResult::default(); self.table.phenotypes.len()]; sites.len()];
        let planes = |site| Planes::of(site, self.table.n_subjects);
        let planes: Vec<Option<Planes<'_>>> = sites.iter().map(planes).collect();
        for design in &self.designs {
            design.regress_sites(&self.table, sites, &planes, &mut out);
        }
        out
    }
}
