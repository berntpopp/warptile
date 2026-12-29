//! `warptile ancestry`: genetic similarity to reference groups.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::time::Instant;

use serde_json::json;
use tracing::warn;
use warptile_analytics::{
    AncestryModel, AncestryPlace, AncestryReference, HierarchicalPlace, Projection, SitePlan,
};
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use crate::args_ancestry::{AncestryArgs, AncestryAssayArg};
use crate::cmd_analytics::{finish, set};
use crate::cmd_ld::those;
use crate::cmd_pca::place_with_oadp;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, write_file};
use crate::cmd_samples::{check_column, save_column};
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::pca_loadings::{Reference, ReferencePerson, read_loadings, read_reference};
use crate::relatives_input::read_keep;
use crate::sample_lookup::SampleLookup;
use crate::store_meta::StoreMeta;

/// The value of samples without a group.
const UNASSIGNED: &str = "unassigned";
/// A component is used if differences between populations are at least this part of its variance.
const SEPARATES: f64 = 0.5;
/// Largest distance of the mean scaled genotype of a person from 0. Beyond it, whether a genotype is
/// missing depends on the genotype.
const MOST_MEAN: f64 = 0.3;
/// Fewest genotypes of a person, as a part of the reference alleles.
const FEWEST_GENOTYPES: f64 = 0.01;

/// What is known about a sample.
struct Row {
    subject: GlobalSubjectId,
    place: Option<AncestryPlace>,
    hierarchical: Option<HierarchicalPlace>,
    /// Name of the assigned group.
    group: String,
    /// `projected`, `reference`, or why there is no place.
    basis: &'static str,
    called: f64,
}

fn bad(what: &str) -> CoreError {
    CoreError::Codec(what.to_owned())
}

/// Number of leading components that separate the populations of the reference.
fn separating(reference: &Reference) -> usize {
    let width = reference.people.first().map_or(0, |p| p.scores.len());
    let is_useful = |c: &usize| {
        let mut populations: BTreeMap<&[String], [f64; 2]> = BTreeMap::new();
        let mut all = [0.0; 2];
        let mut squares = 0.0;
        for person in &reference.people {
            let score = person.scores.get(*c).copied().unwrap_or(0.0);
            let own = populations.entry(person.groups.as_slice()).or_default();
            for [count, sum] in [own, &mut all] {
                *count += 1.0;
                *sum += score;
            }
            squares += score * score;
        }
        let middle = all[1] * all[1] / all[0];
        let between: f64 = populations
            .values()
            .map(|[count, sum]| sum * sum / count)
            .sum();
        between - middle >= SEPARATES * (squares - middle)
    };
    (0..width).take_while(is_useful).count()
}

/// The widest and the narrowest label.
fn labels(person: &ReferencePerson) -> Result<(&str, &str), CoreError> {
    let ends = person.groups.first().zip(person.groups.last());
    let (group, population) = ends.ok_or_else(|| bad("a reference person has no labels"))?;
    Ok((group, population))
}

/// Position and value of the largest number.
fn largest(values: &[f64]) -> (usize, f64) {
    let values = values.iter().copied().enumerate();
    values.fold((0, f64::NEG_INFINITY), |best, new| {
        if new.1 > best.1 { new } else { best }
    })
}

/// Executes `warptile ancestry`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on wrong options, on a file without reference people, or if there are too
/// few genotypes, or propagates query and write errors.
pub async fn run_ancestry(args: &AncestryArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    if !(0.5..=1.0).contains(&args.min_probability) || !(0.0..1.0).contains(&args.min_typical) {
        return Err(bad(
            "--min-probability is a number from 0.5 to 1, and --min-typical one from 0 to below 1",
        ));
    }
    let reference = read_reference(&args.reference)?;
    let components = args.components.unwrap_or_else(|| separating(&reference));
    let mut known = Vec::with_capacity(reference.people.len());
    for person in &reference.people {
        let (group, population) = labels(person)?;
        known.push(AncestryReference {
            group,
            population,
            scores: &person.scores,
        });
    }
    let model = AncestryModel::new(&known, components)?;

    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, args.min_gq.is_some());
    warn_if_unused(&meta, "ancestry compares")?;
    let modality = args.modality.map(ModalitySlot::from);
    let mut subjects = engine.live_subjects(modality)?;
    meta.ensure_samples_loaded()?;
    if let Some(column) = &args.save {
        check_column(&meta, column)?;
    }
    if let Some(path) = &args.keep {
        let kept = read_keep(path, &SampleLookup::new(&meta, &subjects), &subjects)?;
        subjects = those(&subjects, &kept, true);
    }
    let fitted = read_loadings(&args.reference, &engine, &mut meta)?;
    let total_ref_alleles = fitted.loadings.count;
    if args.min_sites > total_ref_alleles {
        return Err(bad(&format!(
            "--min-sites ({}) exceeds the {} alleles in the reference file",
            args.min_sites, total_ref_alleles
        )));
    }
    let mut result = json!({});
    let plan = SitePlan::new(subjects, modality)?;
    let (subjects, found) =
        place_with_oadp(plan, &fitted, true, args.oadp, &engine, &meta, &mut result)?;

    let rows = compare(
        &model,
        &reference,
        (&subjects, &found),
        total_ref_alleles,
        args,
        &meta,
    )?;
    write_file(&args.out, &table(&rows, &model, args, &meta))?;
    if let Some(column) = &args.save {
        let values = rows.iter().map(|row| (row.subject, row.group.clone()));
        save_column(&args.access, column, &values.collect::<Vec<_>>()).await?;
        set(&mut result, "saved_column", json!(column));
    }
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    for row in &rows {
        let count = counts.entry(&row.group).or_default();
        *count = count.saturating_add(1);
    }
    for (key, value) in [
        ("samples", json!(rows.len())),
        ("assigned", json!(counts)),
        ("components", json!(components)),
        ("reference_samples", json!(reference.people.len())),
        ("min_probability", json!(args.min_probability)),
        ("min_typical", json!(args.min_typical)),
        ("out", json!(args.out.display().to_string())),
        (
            "meaning",
            json!("genetic similarity to reference groups, not ethnicity or nationality"),
        ),
    ] {
        set(&mut result, key, value);
    }
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
}

/// Compares each of `subjects` with the reference groups.
fn compare(
    model: &AncestryModel,
    reference: &Reference,
    (subjects, found): (&[GlobalSubjectId], &Projection),
    total_ref_alleles: usize,
    args: &AncestryArgs,
    meta: &StoreMeta,
) -> Result<Vec<Row>, CoreError> {
    let by_name = reference
        .people
        .iter()
        .map(|person| (person.name.as_str(), person));
    let by_name: HashMap<&str, &ReferencePerson> = by_name.collect();
    let width = found.factors.len();
    let scores = found.scores.chunks_exact(width);
    let scores = scores.zip(found.variances.chunks_exact(width));
    let people = subjects.iter().zip(scores);
    let people = people.zip(found.called.iter().zip(&found.means));
    let min_fraction = if args.min_sites > 0 && total_ref_alleles > 0 {
        let min_s = f64::from(u32::try_from(args.min_sites).unwrap_or(u32::MAX));
        let tot_s = f64::from(u32::try_from(total_ref_alleles).unwrap_or(u32::MAX));
        (min_s / tot_s).min(1.0)
    } else {
        FEWEST_GENOTYPES
    };
    let mut rows: Vec<Row> = Vec::with_capacity(subjects.len());
    for ((subject, (scores, variances)), (called, mean)) in people {
        let basis = if *called < min_fraction {
            "too_few_genotypes"
        } else if mean.abs() > MOST_MEAN {
            "reference_genotypes_missing"
        } else {
            "projected"
        };
        let hierarchical = if basis == "projected" {
            model.place_hierarchical(scores, variances)
        } else {
            None
        };
        let place = hierarchical.as_ref().map(|h| h.flat.clone());
        let mut row = Row {
            subject: *subject,
            group: assigned(model, place.as_ref(), hierarchical.as_ref(), *called, args),
            place,
            hierarchical,
            basis,
            called: *called,
        };
        // Reference people are part of what the components were calculated from, so their own label holds.
        if let Some(person) = by_name.get(name_of(meta, *subject).as_str()) {
            let (own, _) = labels(person)?;
            let nearest = row.place.as_ref().map(|place| largest(&place.groups).0);
            if nearest
                .and_then(|i| model.groups.get(i))
                .is_some_and(|g| g == own)
            {
                own.clone_into(&mut row.group);
                row.basis = "reference";
            } else {
                warn!(
                    "sample {} has the name of a reference person of {own}, but another genome or too \
                     few genotypes, and is treated like any other",
                    person.name
                );
            }
        }
        rows.push(row);
    }
    let unusable = rows
        .iter()
        .filter(|r| r.basis == "reference_genotypes_missing");
    let unusable = unusable.count();
    if unusable > 0 {
        warn!(
            "{unusable} samples have genotypes mostly where they differ from REF, so nothing can be said \
             about them. Import gVCF files, or genotypes of all samples at all sites"
        );
    }
    Ok(rows)
}

/// The group that a place is in, or [`UNASSIGNED`].
fn assigned(
    model: &AncestryModel,
    place: Option<&AncestryPlace>,
    hierarchical: Option<&HierarchicalPlace>,
    called: f64,
    args: &AncestryArgs,
) -> String {
    let group = place.and_then(|place| {
        let (best, probability) = largest(&place.groups);
        let typical = place.typical.get(best).copied().unwrap_or(0.0);
        let mut is_inside = probability >= args.min_probability && typical >= args.min_typical;
        // B-H4: Sparse exome/array admixed guard accounting for projection variance.
        // Uses variance-adjusted `typical` (already checked above), stricter group probability,
        // and variance-adjusted Mahalanobis `separation_ratio` so true sparse members stay
        // assigned while admixed samples equidistant between groups become `unassigned`.
        if is_inside
            && args.assay != AncestryAssayArg::Wgs
            && called < 0.25
            && let Some(h) = hierarchical
        {
            let (min_prob, min_ratio) = match args.assay {
                AncestryAssayArg::Wgs => (args.min_probability, 1.0),
                AncestryAssayArg::Exome => (args.min_probability.max(0.92), 1.25),
                AncestryAssayArg::Array => (args.min_probability.max(0.95), 1.35),
            };
            is_inside = probability >= min_prob && h.separation_ratio >= min_ratio;
        }
        model.groups.get(best).filter(|_| is_inside)
    });
    group.map_or(UNASSIGNED, String::as_str).to_owned()
}

fn table(rows: &[Row], model: &AncestryModel, args: &AncestryArgs, meta: &StoreMeta) -> String {
    let mut text = String::from(
        "sample\tancestry\tprobability\ttypical\tnearest_population\tpopulation_probability\tbasis\tgenotypes",
    );
    for group in &model.groups {
        text.push_str("\tP_");
        text.push_str(group);
    }
    text.push('\n');
    for row in rows {
        // Formatting into a `String` cannot fail.
        let _ = write!(text, "{}\t{}", name_of(meta, row.subject), row.group);
        if let Some(place) = &row.place {
            let (best, probability) = largest(&place.groups);
            let typical = place.typical.get(best).copied().unwrap_or(0.0);
            let pop_probs = if args.hierarchical {
                row.hierarchical
                    .as_ref()
                    .map_or(place.populations.as_slice(), |h| h.populations.as_slice())
            } else {
                place.populations.as_slice()
            };
            let (nearest, share) = largest(pop_probs);
            let nearest = model.populations.get(nearest).map_or("NA", String::as_str);
            let _ = write!(
                text,
                "\t{probability:.4}\t{typical:.3e}\t{nearest}\t{share:.4}"
            );
        } else {
            text.push_str("\tNA\tNA\tNA\tNA");
        }
        let _ = write!(text, "\t{}\t{:.4}", row.basis, row.called);
        for nth in 0..model.groups.len() {
            let _ = match row.place.as_ref().and_then(|place| place.groups.get(nth)) {
                Some(probability) => write!(text, "\t{probability:.4}"),
                None => write!(text, "\tNA"),
            };
        }
        text.push('\n');
    }
    text
}

/// Per-sample ancestry summary produced by [`project_qc_ancestry_oadp`] sharing all
/// `warptile ancestry` safeguards (`separating`, `min_probability`, `min_typical`, `UNASSIGNED`,
/// projection status/basis, and OADP projection).
pub(crate) struct QcAncestryCall {
    pub(crate) group: String,
    pub(crate) probability: Option<f64>,
    pub(crate) basis: &'static str,
}

/// Projects `subjects` onto `ref_path` using OADP and classifies them with the same safeguards as
/// `warptile ancestry` (`min_probability = 0.8`, `min_typical = 0.01`, `FEWEST_GENOTYPES`,
/// `MOST_MEAN`, `separating()`, and `UNASSIGNED`).
///
/// # Errors
/// Propagates reference reading, model fitting, or projection errors.
pub(crate) fn project_qc_ancestry_oadp(
    ref_path: &std::path::Path,
    subjects: &[GlobalSubjectId],
    modality: Option<ModalitySlot>,
    engine: &warptile_catalog::WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<BTreeMap<GlobalSubjectId, QcAncestryCall>, CoreError> {
    const QC_MIN_PROB: f64 = 0.8;
    const QC_MIN_TYPICAL: f64 = 0.01;

    let reference = read_reference(ref_path)?;
    let components = separating(&reference).max(1);
    let mut known = Vec::with_capacity(reference.people.len());
    for person in &reference.people {
        let (group, population) = labels(person)?;
        known.push(AncestryReference {
            group,
            population,
            scores: &person.scores,
        });
    }
    let model = AncestryModel::new(&known, components)?;
    let fitted = read_loadings(ref_path, engine, meta)?;
    let plan = SitePlan::new(subjects.to_vec(), modality)?;
    let mut dummy = json!({});
    let (placed_subjects, found) =
        place_with_oadp(plan, &fitted, true, true, engine, meta, &mut dummy)?;

    let by_name: HashMap<&str, &ReferencePerson> = reference
        .people
        .iter()
        .map(|person| (person.name.as_str(), person))
        .collect();
    let width = found.factors.len();
    let mut out = BTreeMap::new();
    let scores = found.scores.chunks_exact(width);
    let vars = found.variances.chunks_exact(width);
    for ((subject, (sc, va)), (called, mean)) in placed_subjects
        .iter()
        .zip(scores.zip(vars))
        .zip(found.called.iter().zip(&found.means))
    {
        let mut basis = if *called < FEWEST_GENOTYPES {
            "too_few_genotypes"
        } else if mean.abs() > MOST_MEAN {
            "reference_genotypes_missing"
        } else {
            "projected"
        };
        let hierarchical = if basis == "projected" {
            model.place_hierarchical(sc, va)
        } else {
            None
        };
        let place = hierarchical.as_ref().map(|h| &h.flat);
        let (mut group, probability) = match place {
            Some(p) => {
                let (best, prob) = largest(&p.groups);
                let typical = p.typical.get(best).copied().unwrap_or(0.0);
                let inside = prob >= QC_MIN_PROB && typical >= QC_MIN_TYPICAL;
                let grp = model
                    .groups
                    .get(best)
                    .filter(|_| inside)
                    .map_or(UNASSIGNED, String::as_str)
                    .to_owned();
                (grp, Some(prob))
            }
            None => (UNASSIGNED.to_owned(), None),
        };
        if let Some(person) = by_name.get(name_of(meta, *subject).as_str()) {
            let (own, _) = labels(person)?;
            let nearest = place.map(|p| largest(&p.groups).0);
            if nearest
                .and_then(|i| model.groups.get(i))
                .is_some_and(|g| g == own)
            {
                own.clone_into(&mut group);
                basis = "reference";
            }
        }
        out.insert(
            *subject,
            QcAncestryCall {
                group,
                probability,
                basis,
            },
        );
    }
    Ok(out)
}
