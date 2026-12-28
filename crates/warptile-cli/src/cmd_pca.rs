//! `warptile pca`: principal components of ancestry.

use std::fmt::Write as _;
use std::time::Instant;

use serde_json::json;
use tracing::warn;
use warptile_catalog::{PcaOptions, SitePlan, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use crate::args_pca::PcaArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_ld::{describe, people, pruning, rule, those};
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, write_file};
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::pca_loadings::{Fitted, by_window, choice_of, read_alleles, read_loadings, write};
use crate::store_meta::StoreMeta;

/// People with fewer genotypes than this part are named in a warning.
const FEW_GENOTYPES: f64 = 0.5;

/// Largest expected error of the first component, and of others without a warning, in standard deviations.
const MOST_ERROR: f64 = 0.5;
const LARGE_ERROR: f64 = 0.25;

/// The values of each sample, by number.
type Lines = Vec<(GlobalSubjectId, Vec<f64>)>;

/// Executes `warptile pca`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on wrong options, if there are too few people or alleles, if components
/// are not found, or if there is too little memory, or propagates query and write errors.
pub async fn run_pca(args: &PcaArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    if args.tolerance.is_nan() || args.tolerance < 1e-6 || args.tolerance > 0.1 {
        return Err(CoreError::Codec(
            "--tolerance is a number from 1e-6 to 0.1".to_owned(),
        ));
    }
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.sites.min_gq.as_deref())?;
    warn_about_basis(&engine, args.sites.min_gq.is_some());
    warn_if_unused(&meta, "pca compares")?;
    let (subjects, kept) = people(&args.sites, &args.group, &engine, &mut meta)?;
    let kept_people = those(&subjects, &kept, true);
    let mut result = json!({});
    let mut lines: Lines;
    let width;
    if let Some(path) = &args.project {
        let loadings = read_loadings(path, &engine, &mut meta)?;
        width = loadings.loadings.eigenvalues.len();
        lines = project(args, kept_people, &loadings, &engine, &meta, &mut result)?;
    } else {
        let modality = args.sites.modality.map(ModalitySlot::from);
        let mut plan = SitePlan::new(kept_people, modality)?;
        let (alleles, choice) = if let Some(path) = &args.alleles {
            (read_alleles(path, &mut meta)?, choice_of(path)?)
        } else {
            let found = engine.prune(&plan, &pruning(&args.sites)?)?;
            describe(&mut result, &args.sites, &found);
            (found.kept, rule(&args.sites))
        };
        plan.restrict(warptile_catalog::GwasRegion::default(), Some(alleles));
        width = args.components;
        let options = PcaOptions {
            components: args.components,
            tolerance: args.tolerance,
            keep: u64::from(args.keep_genotypes) << 20,
        };
        let pca = engine.pca(&plan, options)?;
        for (key, value) in [
            ("samples", json!(plan.subjects().len())),
            ("alleles", json!(pca.alleles)),
            ("eigenvalues", json!(pca.eigenvalues)),
            ("sum_of_all_eigenvalues", json!(pca.total)),
            ("passes", json!(pca.passes)),
            ("largest_error", json!(pca.error)),
        ] {
            set(&mut result, key, value);
        }
        let rows = pca.scores.chunks_exact(width).map(<[f64]>::to_vec);
        lines = plan.subjects().iter().copied().zip(rows).collect();
        let others = those(&subjects, &kept, false);
        if args.loadings.is_some() || !others.is_empty() {
            let loadings = engine.pca_loadings(&plan, &pca)?;
            if let Some(path) = &args.loadings {
                write(path, &loadings, &choice, &engine, &mut meta)?;
                set(&mut result, "loadings", json!(path.display().to_string()));
            }
            if !others.is_empty() {
                let listed = loadings.alleles.len();
                let loadings = Fitted {
                    loadings,
                    listed,
                    swapped: 0,
                };
                let more = project(args, others, &loadings, &engine, &meta, &mut result)?;
                lines.extend(more);
                lines.sort_unstable_by_key(|(subject, _)| *subject);
            }
        }
    }
    let mut text = String::from("SAMPLE");
    for nth in 1..=width {
        // Formatting into a `String` cannot fail.
        let _ = write!(text, "\tPC{nth}");
    }
    text.push('\n');
    for (subject, row) in &lines {
        text.push_str(&name_of(&meta, *subject));
        for value in row {
            let _ = if value.is_finite() {
                write!(text, "\t{value:.7e}")
            } else {
                write!(text, "\tNA")
            };
        }
        text.push('\n');
    }
    write_file(&args.out, &text)?;
    set(&mut result, "out", json!(args.out.display().to_string()));
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
}

/// Places `people` among the components of `loadings`.
fn project(
    args: &PcaArgs,
    people: Vec<GlobalSubjectId>,
    fitted: &Fitted,
    engine: &WarptileEngine,
    meta: &StoreMeta,
    result: &mut serde_json::Value,
) -> Result<Lines, CoreError> {
    let loadings = &fitted.loadings;
    let mut plan = SitePlan::new(people, args.sites.modality.map(ModalitySlot::from))?;
    let alleles = by_window(&loadings.alleles);
    plan.restrict(warptile_catalog::GwasRegion::default(), Some(alleles));
    let found = engine.project_pca(&plan, loadings, !args.uncorrected)?;
    if found.alleles == 0
        || found
            .errors
            .first()
            .is_some_and(|error| *error > MOST_ERROR)
    {
        return Err(CoreError::Codec(format!(
            "only {} of the {} alleles of the loadings have genotypes here, too few to place anybody",
            found.alleles, loadings.count
        )));
    }
    let is_large = |(nth, error): (usize, &f64)| (*error > LARGE_ERROR).then(|| format!("PC{nth}"));
    let large: Vec<String> = (1..).zip(&found.errors).filter_map(is_large).collect();
    if !large.is_empty() {
        warn!(
            "genotypes at {} of the {} alleles of the loadings are too few for {}: the expected error \
             is above a quarter of the standard deviation of the reference",
            found.alleles,
            loadings.count,
            large.join(", ")
        );
    }
    let few = plan.subjects().iter().zip(&found.called);
    let few: Vec<String> = few
        .filter(|(_, called)| **called < FEW_GENOTYPES)
        .map(|(subject, _)| name_of(meta, *subject))
        .collect();
    if !few.is_empty() {
        warn!(
            "{} samples have a genotype at fewer than half of the alleles, so that their place is \
             uncertain: {}",
            few.len(),
            few.iter().take(5).cloned().collect::<Vec<_>>().join(", ")
        );
    }
    set(
        result,
        "projected",
        json!({
            "samples": plan.subjects().len(),
            "alleles": loadings.count,
            "alleles_listed": fitted.listed,
            "alleles_swapped": fitted.swapped,
            "alleles_with_genotypes": found.alleles,
            "samples_with_few_genotypes": few.len(),
            "corrected": !args.uncorrected,
            "mean_correction": found.factors,
            "expected_error": found.errors,
            "corrections_limited": found.limited,
        }),
    );
    let rows = found.scores.chunks_exact(loadings.eigenvalues.len());
    let rows = rows.map(<[f64]>::to_vec);
    Ok(plan.subjects().iter().copied().zip(rows).collect())
}
