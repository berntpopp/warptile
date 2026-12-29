//! `warptile relatedness`: kinship of all pairs of samples.

use std::collections::BTreeMap;
use std::io::Write as _;
use std::path::Path;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use serde_json::json;
use warptile_analytics::{GwasRegion, Kinship, KinshipOptions, KinshipPair};
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use crate::args_relatedness::RelatednessArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::output::OutputFile;
use crate::pedigree::{groups, stated_kinship, unlinked};
use crate::selection::chosen_samples;
use crate::store_meta::StoreMeta;

/// Smallest kinship of each degree of relatives, from identical genomes on.
const LIMITS: [(f64, &str); 4] = [
    (0.353_553, "duplicate"),
    (0.176_777, "first"),
    (0.088_388, "second_degree"),
    (0.044_194, "third_degree"),
];
/// Siblings share no allele at a quarter of the sites, parents and children at none. This is the part
/// of the sites, relative to that in unrelated people, where they are told apart.
const SIBLINGS_FROM: f64 = 0.1;
/// With fewer sites, kinship is too uncertain to tell third-degree relatives from unrelated people.
const FEW_SITES: usize = 5_000;
/// Relatives share long pieces of chromosomes, so that many sites on few chromosomes do not help.
const FEW_CHROMOSOMES: usize = 10;
/// Pairs named in the status.
const LISTED: usize = 10;

/// Executes `warptile relatedness`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] on an unknown contig, [`CoreError::Codec`] on wrong limits, a
/// malformed pedigree, or a store without suitable sites, or propagates query and write errors.
pub async fn run_relatedness(args: &RelatednessArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let part = |v: f64| (0.0..=1.0).contains(&v);
    if !part(args.min_call_rate) || !(0.0..=0.5).contains(&args.min_maf) {
        return Err(CoreError::Codec(
            "--min-call-rate is a number from 0 to 1, and --min-maf from 0 to 0.5".to_owned(),
        ));
    }
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, args.min_gq.is_some());
    warn_if_unused(&meta, "relatedness compares")?;
    meta.ensure_samples_loaded()?;
    let contig = args.contig.as_ref().map(|name| {
        let id = meta.contigs.id_of(name);
        id.ok_or_else(|| CoreError::NotFound(format!("contig {name}")))
    });
    let region = GwasRegion {
        contig: contig.transpose()?,
        ..GwasRegion::default()
    };
    let options = KinshipOptions {
        min_maf: args.min_maf,
        min_call_rate: args.min_call_rate,
        max_sites: args.max_sites,
        min_kinship: args.min_kinship,
    };
    let mut plan = engine.kinship_plan(options, args.modality.map(ModalitySlot::from))?;
    if let Some(chosen) = chosen_samples(&args.samples, &args.group, &engine, &mut meta)? {
        plan.keep_only(&chosen)?;
    }
    plan.restrict(region);
    if let Some(depth) = args.min_depth {
        let subjects = plan.subjects().iter().copied();
        let filter = depth_filter(&meta, depth, subjects)?;
        plan.require_depth(filter);
    }
    let names: Vec<String> = plan.subjects().iter().map(|s| name_of(&meta, *s)).collect();
    let pedigree = match &args.pedigree {
        Some(path) => {
            let index = names.iter().map(String::as_str).zip(0..).collect();
            let text = read(path)?;
            Some(stated_kinship(&text, &index)?)
        }
        None => None,
    };
    if let Some(pedigree) = &pedigree {
        plan.always_return(pedigree.keys().copied().collect());
    }
    let kinship = engine.kinship(&plan)?;
    if kinship.sites == 0 {
        return Err(CoreError::Codec(
            "no position on an autosome passes --min-maf and --min-call-rate".to_owned(),
        ));
    }
    if kinship.sites < FEW_SITES {
        tracing::warn!(
            "only {} positions can be used: distant relatives cannot be told from unrelated people",
            kinship.sites
        );
    } else if kinship.chromosomes < FEW_CHROMOSOMES {
        tracing::warn!(
            "the positions are on only {} autosomes: relatives beyond parents, children and siblings \
             cannot be told from unrelated people",
            kinship.chromosomes
        );
    }
    let report = Report {
        kinship: &kinship,
        names: &names,
        stated: pedigree.as_ref(),
        least: args.min_kinship,
    };
    write_file(&args.out, &report.table())?;
    let mut result = report.summary();
    if let Some(path) = &args.unrelated {
        let unrelated = unlinked(names.len(), report.related().map(ends));
        let lines = unrelated.iter().filter_map(|i| names.get(*i));
        let text: String = lines.flat_map(|n| [n.as_str(), "\n"]).collect();
        write_file(path, &text)?;
        set(&mut result, "unrelated_samples", json!(unrelated.len()));
    }
    set(&mut result, "options", json!(options));
    set(&mut result, "out", json!(args.out.display().to_string()));
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
}

pub fn name_of(meta: &StoreMeta, subject: GlobalSubjectId) -> String {
    let entry = meta.samples.get(subject.0);
    entry.map_or_else(|| format!("id:{}", subject.0), |e| e.name().to_owned())
}

pub fn read(path: &Path) -> Result<String, CoreError> {
    std::fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))
}

pub fn write_file(path: &Path, text: &str) -> Result<(), CoreError> {
    let mut file = OutputFile::create(path)?;
    file.write_all(text.as_bytes())
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
    file.commit()
}

fn ends(pair: &KinshipPair) -> (usize, usize) {
    let index = |v: u32| usize::try_from(v).unwrap_or(usize::MAX);
    (index(pair.pair.0), index(pair.pair.1))
}

struct Report<'a> {
    kinship: &'a Kinship,
    names: &'a [String],
    stated: Option<&'a BTreeMap<(u32, u32), f64>>,
    least: f64,
}

/// Degree of relatives with this kinship, 4 for unrelated people.
fn degree(kinship: f64) -> usize {
    LIMITS
        .iter()
        .take_while(|(least, _)| kinship < *least)
        .count()
}

impl Report<'_> {
    fn related(&self) -> impl Iterator<Item = &KinshipPair> {
        self.kinship
            .pairs
            .iter()
            .filter(|p| p.kinship >= self.least)
    }

    fn relation(&self, pair: &KinshipPair) -> &'static str {
        let relation = LIMITS
            .get(degree(pair.kinship))
            .map_or("unrelated", |l| l.1);
        if relation != "first" {
            return relation;
        }
        let without_shared = f64::from(pair.ibs0) / f64::from(pair.sites);
        if without_shared < SIBLINGS_FROM * self.kinship.expected_ibs0 {
            "parent_child"
        } else {
            "siblings"
        }
    }

    /// Whether the pedigree states another relationship. Neighbouring degrees overlap from the second
    /// on, so that these pairs count only if they differ by more than one.
    fn differs(&self, pair: &KinshipPair) -> Option<bool> {
        let stated = self.stated?.get(&pair.pair).copied().unwrap_or(0.0);
        let (found, stated) = (degree(pair.kinship), degree(stated));
        let allowed = usize::from(found.min(stated) > 1);
        Some(found.abs_diff(stated) > allowed)
    }

    fn table(&self) -> String {
        use std::fmt::Write as _;
        let mut out = String::from("#IID1\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\tRELATION");
        if self.stated.is_some() {
            out.push_str("\tPEDIGREE_KINSHIP\tDIFFERS");
        }
        out.push('\n');
        for pair in &self.kinship.pairs {
            let (a, b) = ends(pair);
            let name = |i: usize| self.names.get(i).map_or(".", String::as_str);
            let part = |count: u32| f64::from(count) / f64::from(pair.sites);
            // Formatting into a `String` cannot fail.
            let _ = write!(
                out,
                "{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}",
                name(a),
                name(b),
                pair.sites,
                part(pair.het_het),
                part(pair.ibs0),
                pair.kinship,
                self.relation(pair),
            );
            if let (Some(stated), Some(differs)) = (self.stated, self.differs(pair)) {
                let stated = stated.get(&pair.pair).copied().unwrap_or(0.0);
                let _ = write!(out, "\t{stated}\t{}", if differs { "yes" } else { "no" });
            }
            out.push('\n');
        }
        out
    }

    fn summary(&self) -> serde_json::Value {
        let mut relations: BTreeMap<&str, usize> = BTreeMap::new();
        for pair in self.related() {
            let count = relations.entry(self.relation(pair)).or_default();
            *count = count.saturating_add(1);
        }
        let families = groups(self.names.len(), self.related().map(ends));
        let families = families.iter().map(std::collections::BTreeSet::len);
        let families: Vec<usize> = families.filter(|n| *n > 1).collect();
        let mut out = json!({
            "samples": self.names.len(),
            "sites": self.kinship.sites,
            "usable_sites": self.kinship.usable_sites,
            "chromosomes": self.kinship.chromosomes,
            "related_pairs": self.related().count(),
            "relations": relations,
            "samples_with_relatives": families.iter().sum::<usize>(),
            "groups_of_relatives": families.len(),
            "largest_group": families.iter().max().copied().unwrap_or(1),
        });
        if self.stated.is_some() {
            let pairs = self.kinship.pairs.iter();
            let differ: Vec<_> = pairs.filter(|p| self.differs(p) == Some(true)).collect();
            let named = differ.iter().take(LISTED).map(|p| {
                let (a, b) = ends(p);
                json!([self.names.get(a), self.names.get(b), self.relation(p)])
            });
            set(&mut out, "pairs_unlike_pedigree", json!(differ.len()));
            set(&mut out, "examples", json!(named.collect::<Vec<_>>()));
        }
        out
    }
}
