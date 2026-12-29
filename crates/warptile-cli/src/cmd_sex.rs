//! `warptile sex-check`: sex of the samples from genotypes and depth.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use serde_json::json;
use tracing::warn;
use warptile_analytics::SexGenotypes;
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot, SexKaryotype};

use crate::args_sex::SexCheckArgs;
use crate::chromosome_depth::Chromosomes;
use crate::cmd_analytics::{finish, set};
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, read, write_file};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::coverage_layer::Coverage;
use crate::selection::chosen_samples;
use crate::sex_estimate::{Cohort, Estimate, RelativeDepth, Sex, het_ratio, part};
use crate::store_open::{open_store_for_query, open_store_for_read};

/// Samples named in the status.
const LISTED: usize = 10;

/// Executes `warptile sex-check`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on a malformed pedigree or a store without data on the sex
/// chromosomes, or propagates query and write errors.
pub async fn run_sex_check(args: &SexCheckArgs) -> Result<serde_json::Value, CoreError> {
    let clock = Instant::now();
    let (mut engine, mut meta, keyring) = if args.no_genotype_depth {
        open_store_for_query(&args.access).await?
    } else {
        // Only this lists the capsules.
        open_store_for_read(&args.access).await?
    };
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, args.min_gq.is_some());
    meta.ensure_samples_loaded()?;
    let modality = args.modality.map(ModalitySlot::from);
    let filter = args.min_depth.map(|depth| {
        let subjects = meta.samples.keys().map(GlobalSubjectId);
        depth_filter(&meta, depth, subjects)
    });
    let chosen = chosen_samples(&args.samples, &args.group, &engine, &mut meta)?;
    let evidence = engine.sex_evidence(modality, filter.transpose()?, chosen.as_deref())?;
    let stated = match &args.pedigree {
        Some(path) => Some(sexes(&read(path)?)?),
        None => None,
    };
    let coverage = Coverage::open(&meta.coverage_dir())?;
    let coverage = coverage.subjects();
    let cryptor: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    let called = if args.no_genotype_depth {
        BTreeMap::new()
    } else {
        let chromosomes = Chromosomes::new(&engine, &meta.contigs);
        chromosomes.of_genotypes(&engine, cryptor, modality).await?
    };
    let parts = evidence.genotypes.iter();
    let parts = parts.filter_map(|g| part(g.y_called, evidence.y_sites));
    let cohort = Cohort {
        samples: evidence.subjects.len(),
        y_sites: evidence.y_sites,
        y_called: parts.fold((1.0, 0.0), |(low, high), v| (v.min(low), v.max(high))),
    };
    let samples = evidence.subjects.iter().zip(&evidence.genotypes);
    let samples: Vec<Sample> = samples
        .map(|(subject, genotypes)| {
            let name = name_of(&meta, *subject);
            let track = coverage.get(subject);
            let depth = RelativeDepth::best(
                track.and_then(|c| c.track.depths.as_ref()),
                called.get(subject),
            );
            let stated = match &stated {
                Some(stated) => stated.get(name.as_str()).copied().unwrap_or("NA"),
                None => karyotype_name(engine.subject_karyotype(*subject)?),
            };
            Ok(Sample {
                estimate: cohort.estimate(genotypes, depth.as_ref()),
                genotypes: *genotypes,
                name,
                stated,
                depth,
            })
        })
        .collect::<Result<_, CoreError>>()?;
    if evidence.x_sites == 0 && evidence.y_sites == 0 && samples.iter().all(|s| s.depth.is_none()) {
        return Err(CoreError::Codec(
            "the store has neither genotypes nor depths of chrX and chrY".to_owned(),
        ));
    }
    let in_one_region = samples.iter().filter(|sample| {
        sample.estimate.sex == Sex::Unclear && cohort.is_one_region_of_x(&sample.genotypes)
    });
    let in_one_region = in_one_region.count();
    if in_one_region > 0 {
        warn!(
            "{in_one_region} samples have hardly any heterozygous genotype on chrX, but their genotypes are \
             all in a small part of it. There both copies of a woman can be the same, so that SEX is unclear"
        );
    }
    write_file(&args.out, &table(&samples, evidence.y_sites))?;
    let mut result = summary(&samples);
    set(&mut result, "x_sites", json!(evidence.x_sites));
    set(&mut result, "y_sites", json!(evidence.y_sites));
    set(&mut result, "out", json!(args.out.display().to_string()));
    state_basis(&engine, &mut result);
    Ok(finish(result, clock, engine.range_fetch_stats()))
}

struct Sample {
    name: String,
    genotypes: SexGenotypes,
    depth: Option<RelativeDepth>,
    estimate: Estimate,
    /// A karyotype, `male`, `female` or `NA`.
    stated: &'static str,
}

const fn karyotype_name(karyotype: SexKaryotype) -> &'static str {
    match karyotype {
        SexKaryotype::XX => "XX",
        SexKaryotype::XY => "XY",
        SexKaryotype::XO => "X0",
        SexKaryotype::XXY => "XXY",
        SexKaryotype::XYY => "XYY",
        SexKaryotype::Unknown => "NA",
    }
}

/// Sex by sample from a `PED` or `FAM` file.
fn sexes(text: &str) -> Result<HashMap<String, &'static str>, CoreError> {
    let mut out = HashMap::new();
    for (line, number) in text.lines().zip(1_u32..) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let mut fields = line.split_ascii_whitespace().skip(1);
        let (Some(name), Some(sex)) = (fields.next(), fields.nth(2)) else {
            return Err(CoreError::Codec(format!(
                "pedigree: line {number} needs family, sample, father, mother and sex"
            )));
        };
        let sex = match sex.to_ascii_lowercase().as_str() {
            "1" | "m" | "male" => "male",
            "2" | "f" | "female" => "female",
            _ => "NA",
        };
        if out.insert(name.to_owned(), sex).is_some() {
            return Err(CoreError::Codec(format!(
                "pedigree: line {number}: {name} occurs twice"
            )));
        }
    }
    Ok(out)
}

impl Sample {
    /// Whether the estimate contradicts the stated sex or karyotype. `None` if either is unknown.
    fn differs(&self) -> Option<bool> {
        let stated = match self.stated {
            "male" | "XY" | "XXY" | "XYY" => Sex::Male,
            "female" | "XX" | "X0" => Sex::Female,
            _ => return None,
        };
        if self.estimate.sex == Sex::Unclear {
            return None;
        }
        let expected = match self.stated {
            "male" => "XY",
            "female" => "XX",
            karyotype => karyotype,
        };
        let other = self.estimate.karyotype.is_some_and(|k| k != expected);
        Some(self.estimate.sex != stated || other)
    }
}

fn table(samples: &[Sample], y_sites: u32) -> String {
    let number = |value: Option<f64>| value.map_or_else(|| "NA".to_owned(), |v| format!("{v:.4}"));
    let mut out = String::from(
        "#IID\tSEX\tKARYOTYPE\tSTATED\tDIFFERS\tX_CALLED\tX_F\tX_HET_PER_HOMALT\tX_HAPLOID\t\
         Y_CALLED\tDEPTH_SOURCE\tX_DEPTH\tY_DEPTH\tY_READS\n",
    );
    for sample in samples {
        let genotypes = &sample.genotypes;
        // Formatting into a `String` cannot fail.
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            sample.name,
            sample.estimate.sex.label(),
            sample.estimate.karyotype.unwrap_or("NA"),
            sample.stated,
            match sample.differs() {
                Some(true) => "yes",
                Some(false) => "no",
                None => "NA",
            },
            genotypes.x_called,
            number(genotypes.x_inbreeding()),
            number(het_ratio(genotypes)),
            number(part(genotypes.x_haploid, genotypes.x_called)),
            number(part(genotypes.y_called, y_sites)),
            sample.depth.map_or("NA", |d| d.source),
            number(sample.depth.and_then(|d| d.x)),
            number(sample.depth.and_then(|d| d.y)),
            number(sample.depth.and_then(|d| d.y_reads)),
        );
    }
    out
}

fn summary(samples: &[Sample]) -> serde_json::Value {
    let mut sexes: BTreeMap<&str, usize> = BTreeMap::new();
    let mut karyotypes: BTreeMap<&str, usize> = BTreeMap::new();
    let mut sources: BTreeMap<&str, usize> = BTreeMap::new();
    let count = |map: &mut BTreeMap<&'static str, usize>, key| {
        let count = map.entry(key).or_default();
        *count = count.saturating_add(1);
    };
    for sample in samples {
        count(&mut sexes, sample.estimate.sex.label());
        count(&mut karyotypes, sample.estimate.karyotype.unwrap_or("NA"));
        count(&mut sources, sample.depth.map_or("none", |d| d.source));
    }
    let differ = samples.iter().filter(|s| s.differs() == Some(true));
    let examples = differ.clone().take(LISTED).map(|s| {
        let found = s.estimate.karyotype.unwrap_or(s.estimate.sex.label());
        json!([s.name, s.stated, found])
    });
    json!({
        "samples": samples.len(),
        "sexes": sexes,
        "karyotypes": karyotypes,
        "depth_sources": sources,
        "samples_unlike_stated": differ.count(),
        "examples": examples.collect::<Vec<_>>(),
    })
}
