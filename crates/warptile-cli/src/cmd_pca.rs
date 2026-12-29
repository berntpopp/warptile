//! `warptile pca`: principal components of ancestry.

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use serde_json::json;
use tracing::warn;
use warptile_analytics::{PcaOptions, Projection, SitePlan};
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use crate::args_pca::PcaArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_ld::{describe, people, pruning, rule, those};
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, write_file};
use crate::cmd_stats_io::{
    RegionFilter, build_filtered_alleles_by_window, primary_autosome_contigs,
};
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::pca_loadings::{
    Fitted, Reference, ReferencePerson, by_window, choice_of, read_alleles, read_loadings, write,
};
use crate::sample_lookup::SampleLookup;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;
use crate::store_open::apply_assume_hom_ref;
use crate::subject_table::{SubjectTable, TableKind, read_text};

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
#[expect(
    clippy::too_many_lines,
    reason = "PCA fit, filter/region restriction, projection, and loadings export driver"
)]
pub async fn run_pca(args: &PcaArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    if args.tolerance.is_nan() || args.tolerance < 1e-6 || args.tolerance > 0.1 {
        return Err(CoreError::Codec(
            "--tolerance is a number from 1e-6 to 0.1".to_owned(),
        ));
    }
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.sites.min_gq.as_deref())?;
    apply_assume_hom_ref(
        &mut engine,
        &meta,
        args.hom_ref.assume_hom_ref,
        args.hom_ref.assume_hom_ref_bed.as_deref(),
    )?;
    warn_about_basis(&engine, args.sites.min_gq.is_some());
    warn_if_unused(&meta, "pca compares")?;
    let (subjects, kept) = people(&args.sites, &args.filter.group, &engine, &mut meta)?;
    let kept_people = those(&subjects, &kept, true);
    let mut result = json!({});
    let mut lines: Lines;
    let width;
    if let Some(path) = &args.project {
        if args.filter.expression.is_some() {
            return Err(CoreError::Codec(
                "--where cannot be combined with --project (projection uses the loadings file sites)"
                    .to_owned(),
            ));
        }
        let loadings = read_loadings(path, &engine, &mut meta)?;
        width = loadings.loadings.eigenvalues.len();
        lines = project(args, kept_people, &loadings, &engine, &meta, &mut result)?;
    } else {
        let modality = args.sites.modality.map(ModalitySlot::from);
        let mut plan = SitePlan::new(kept_people, modality)?;
        let region_filter = RegionFilter::parse(&args.regions, args.bed.as_deref(), &meta)?;
        let selected = SelectedAlleles::find(
            &args.filter,
            None,
            warptile_analytics::GwasRegion::default(),
            None,
            &engine,
            &mut meta,
        )?;
        let primary_auto = (!args.all_contigs && !region_filter.active)
            .then(|| primary_autosome_contigs(&meta.contigs));
        // Only materialize per-window allele lists when `--where` or `--regions`/`--bed` is active,
        // or when `--alleles` is supplied; when only excluding decoy autosomes on an unfiltered
        // store, prune per primary autosome contig at the window/contig level (zero full site-index RAM).
        let has_decoy_autosomes = primary_auto.as_ref().is_some_and(|prim| {
            meta.contigs.iter().any(|(cid, name)| {
                warptile_io::classify_contig_ploidy(name)
                    == warptile_core::ContigPloidyKind::Autosome
                    && !prim.contains(&cid)
            })
        });
        let (alleles, choice) = if let Some(path) = &args.alleles {
            let prefilter = build_filtered_alleles_by_window(
                selected.as_ref().map(SelectedAlleles::by_window),
                &region_filter,
                primary_auto.as_ref(),
                &mut meta,
            )?;
            let mut from_file = read_alleles(path, &mut meta)?;
            if let Some(allowed) = &prefilter {
                from_file.retain(|w, uids| {
                    let Some(keep) = allowed.get(w) else {
                        return false;
                    };
                    uids.retain(|u| keep.contains(u));
                    !uids.is_empty()
                });
            }
            (from_file, choice_of(path)?)
        } else if selected.is_some() || region_filter.active {
            let prefilter = build_filtered_alleles_by_window(
                selected.as_ref().map(SelectedAlleles::by_window),
                &region_filter,
                primary_auto.as_ref(),
                &mut meta,
            )?;
            if let Some(allowed) = prefilter {
                plan.restrict(warptile_analytics::GwasRegion::default(), Some(allowed));
            }
            let found = engine.prune(&plan, &pruning(&args.sites)?)?;
            describe(&mut result, &args.sites, &found);
            (found.kept, rule(&args.sites))
        } else if has_decoy_autosomes && let Some(prim) = &primary_auto {
            // Prune each primary autosome contig directly without reading the whole site index.
            let prune_cfg = pruning(&args.sites)?;
            let mut merged = warptile_analytics::Pruned {
                kept: warptile_analytics::AllelesByWindow::new(),
                count: 0,
                usable: 0,
            };
            for &cid in prim {
                plan.restrict(
                    warptile_analytics::GwasRegion {
                        contig: Some(cid),
                        start_0based: None,
                        end_0based_excl: None,
                    },
                    None,
                );
                let part = engine.prune(&plan, &prune_cfg)?;
                merged.count = merged.count.saturating_add(part.count);
                merged.usable = merged.usable.saturating_add(part.usable);
                for (w, uids) in part.kept {
                    merged.kept.entry(w).or_default().extend(uids);
                }
            }
            plan.restrict(warptile_analytics::GwasRegion::default(), None);
            describe(&mut result, &args.sites, &merged);
            (merged.kept, rule(&args.sites))
        } else {
            let found = engine.prune(&plan, &pruning(&args.sites)?)?;
            describe(&mut result, &args.sites, &found);
            (found.kept, rule(&args.sites))
        };
        if let Some(selected) = &selected {
            selected.describe(&mut result, selected.alleles());
        }
        plan.restrict(warptile_analytics::GwasRegion::default(), Some(alleles));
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
                let reference = match &args.labels {
                    Some(labels) => labelled(labels, &lines, &meta)?,
                    None => Reference::default(),
                };
                if args.labels.is_some() {
                    set(
                        &mut result,
                        "reference_samples",
                        json!(reference.people.len()),
                    );
                }
                write(path, &loadings, &choice, &reference, &engine, &mut meta)?;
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
    write_file(&args.out, &table(&lines, width, &meta))?;
    set(&mut result, "out", json!(args.out.display().to_string()));
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
}

fn table(lines: &Lines, width: usize, meta: &StoreMeta) -> String {
    let mut text = String::from("SAMPLE");
    for nth in 1..=width {
        // Formatting into a `String` cannot fail.
        let _ = write!(text, "\tPC{nth}");
    }
    text.push('\n');
    for (subject, row) in lines {
        text.push_str(&name_of(meta, *subject));
        for value in row {
            let _ = if value.is_finite() {
                write!(text, "\t{value:.7e}")
            } else {
                write!(text, "\tNA")
            };
        }
        text.push('\n');
    }
    text
}

/// Adds the labels of a table to the samples in `lines` that have them.
fn labelled(path: &Path, lines: &Lines, meta: &StoreMeta) -> Result<Reference, CoreError> {
    let text = read_text(path, TableKind::Samples)?;
    let subjects: Vec<GlobalSubjectId> = lines.iter().map(|(subject, _)| *subject).collect();
    let live: Vec<GlobalSubjectId> = meta.samples.keys().map(GlobalSubjectId).collect();
    let lookup = SampleLookup::new(meta, &live);
    let table = SubjectTable::read(&text, &subjects, &lookup, TableKind::Samples)?;
    let mut people = Vec::new();
    for (nth, (subject, scores)) in lines.iter().enumerate() {
        let groups = table
            .cells
            .iter()
            .map(|column| column.get(nth).copied().flatten());
        let groups: Option<Vec<&str>> = groups.collect();
        if let Some(groups) = groups.filter(|groups| !groups.is_empty()) {
            people.push(ReferencePerson {
                name: name_of(meta, *subject),
                groups: groups.into_iter().map(ToOwned::to_owned).collect(),
                scores: scores.clone(),
            });
        }
    }
    if people.is_empty() {
        return Err(CoreError::Codec(format!(
            "{}: no sample of the components has all labels",
            path.display()
        )));
    }
    Ok(Reference {
        labels: table.names,
        people,
    })
}

fn project(
    args: &PcaArgs,
    people: Vec<GlobalSubjectId>,
    fitted: &Fitted,
    engine: &WarptileEngine,
    meta: &StoreMeta,
    result: &mut serde_json::Value,
) -> Result<Lines, CoreError> {
    let plan = SitePlan::new(people, args.sites.modality.map(ModalitySlot::from))?;
    let (subjects, found) = place_with_oadp(
        plan,
        fitted,
        !args.uncorrected,
        args.oadp,
        engine,
        meta,
        result,
    )?;
    let rows = found.scores.chunks_exact(found.factors.len());
    Ok(subjects
        .into_iter()
        .zip(rows.map(<[f64]>::to_vec))
        .collect())
}

/// Places the people of `plan` among the components of `fitted`, optionally using Online
/// Augmentation, Decomposition, and Procrustes (`oadp`) to eliminate high-dimensional PCA
/// reference projection shrinkage bias.
///
/// # Errors
/// Returns [`CoreError::Codec`] if there are too few genotypes, or propagates query errors.
pub fn place_with_oadp(
    mut plan: SitePlan,
    fitted: &Fitted,
    correct: bool,
    oadp: bool,
    engine: &WarptileEngine,
    meta: &StoreMeta,
    result: &mut serde_json::Value,
) -> Result<(Vec<GlobalSubjectId>, Projection), CoreError> {
    let loadings = &fitted.loadings;
    let alleles = by_window(&loadings.alleles);
    plan.restrict(warptile_analytics::GwasRegion::default(), Some(alleles));
    let found = if oadp {
        engine.project_pca_oadp(&plan, loadings)?
    } else {
        engine.project_pca(&plan, loadings, correct)?
    };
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
            "corrected": correct || oadp,
            "method": if oadp { "oadp" } else if correct { "analytic" } else { "uncorrected" },
            "mean_correction": found.factors,
            "expected_error": found.errors,
            "corrections_limited": found.limited,
        }),
    );
    Ok((plan.subjects().to_vec(), found))
}
