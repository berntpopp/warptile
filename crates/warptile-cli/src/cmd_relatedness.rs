//! `warptile relatedness`: kinship of all pairs of samples.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write as _;
use std::path::Path;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use serde_json::json;
use warptile_analytics::{AllelesByWindow, GwasRegion, Kinship, KinshipOptions, KinshipPair};
use warptile_core::{ContigId, CoreError, GlobalSubjectId, ModalitySlot};
use warptile_io::ContigRegistry;

use crate::args_relatedness::RelatednessArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::cmd_stats_io::{RegionFilter, build_filtered_alleles_by_window};
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::filter::plain_chrom;
use crate::output::OutputFile;
use crate::pca_loadings::read_alleles;
use crate::pedigree::{groups, stated_kinship, unlinked};
use crate::selection::{SelectedAlleles, Tested, chosen_samples};
use crate::store_meta::StoreMeta;
use crate::store_open::apply_assume_hom_ref;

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
#[allow(clippy::too_many_lines)]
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
    apply_assume_hom_ref(
        &mut engine,
        &meta,
        args.hom_ref.assume_hom_ref,
        args.hom_ref.assume_hom_ref_bed.as_deref(),
    )?;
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
    if let Some(chosen) = chosen_samples(&args.samples, &args.filter.group, &engine, &mut meta)? {
        plan.keep_only(&chosen)?;
    }
    plan.restrict(region);
    if !args.all_contigs && args.contig.is_none() && args.bed.is_none() && args.alleles.is_none() {
        plan.restrict_contigs(canonical_autosome_contigs(&meta.contigs));
    }
    let region_filter = RegionFilter::parse_with_exclude(
        &[],
        args.bed.as_deref(),
        args.exclude_bed.as_deref(),
        &meta,
    )?;
    if region_filter.active {
        plan.restrict_intervals(region_filter.to_assume_hom_ref());
    }
    let tested_ctx = args.min_depth.map(|d| Tested {
        everyone: plan.subjects().to_vec(),
        by_status: None,
        min_depth: Some(d),
        technology: args.modality.map(ModalitySlot::from),
    });
    let selected = SelectedAlleles::find(
        &args.filter,
        args.annotation.as_deref(),
        region,
        tested_ctx.as_ref(),
        &engine,
        &mut meta,
    )?;
    let selected_by_window = if region_filter.has_exclude {
        build_filtered_alleles_by_window(
            selected.as_ref().map(SelectedAlleles::by_window),
            &region_filter,
            None,
            &mut meta,
        )?
    } else {
        selected.as_ref().map(|s| s.by_window().clone())
    };
    let listed = args
        .alleles
        .as_deref()
        .map(|p| read_alleles(p, &mut meta))
        .transpose()?;
    if let Some(alleles) = intersect_alleles(selected_by_window.as_ref(), listed) {
        plan.keep_alleles(alleles);
    }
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

/// Canonical autosome contigs (`1..=22` / `chr1..=chr22` on human assemblies), excluding
/// unplaced/decoy contigs (`GL*`, `KI*`, `chrUn_*`, `*_random`, `*_alt`, `HLA*`, `hs37d5`,
/// `#72.1`) and PLINK numeric human sex/MT contigs (`23..=26` = X/Y/XY/MT when no numbered
/// autosomes `> 26` exist, `M2`). Non-human assemblies containing numbered autosomes `> 26`
/// (e.g. dog `1..=38`, cattle `1..=29`) or lacking `1..=22` keep all non-decoy contigs; excluded
/// contigs are logged with a hint to pass `--all-contigs`.
fn canonical_autosome_contigs(contigs: &ContigRegistry) -> BTreeSet<ContigId> {
    let has_over_26 = contigs
        .iter()
        .any(|(_, name)| plain_chrom(name).parse::<u16>().is_ok_and(|n| n > 26));
    let numbered: BTreeSet<ContigId> = contigs
        .iter()
        .filter(|(_, name)| {
            plain_chrom(name)
                .parse::<u8>()
                .is_ok_and(|n| (1..=22).contains(&n))
        })
        .map(|(id, _)| id)
        .collect();
    let human_mode = !numbered.is_empty() && !has_over_26;
    let kept: BTreeSet<ContigId> = if human_mode {
        numbered
    } else {
        contigs
            .iter()
            .filter(|(_, name)| !is_decoy_or_unplaced(name))
            .map(|(id, _)| id)
            .collect()
    };
    let excluded: Vec<&str> = contigs
        .iter()
        .filter(|(id, name)| {
            let p = plain_chrom(name);
            let is_sex_or_mt = matches!(p, "X" | "Y" | "MT" | "M")
                || (human_mode && matches!(p, "23" | "24" | "25" | "26"));
            !kept.contains(id) && !is_sex_or_mt
        })
        .map(|(_, name)| name)
        .collect();
    if !excluded.is_empty() {
        let preview: Vec<&str> = excluded.iter().copied().take(5).collect();
        tracing::info!(
            "relatedness excluded {} non-canonical/decoy contig(s) ({}{}); pass --all-contigs to include them",
            excluded.len(),
            preview.join(", "),
            if excluded.len() > 5 { ", ..." } else { "" }
        );
    }
    kept
}

fn is_decoy_or_unplaced(name: &str) -> bool {
    let upper = name.to_ascii_uppercase();
    upper.starts_with("GL")
        || upper.starts_with("KI")
        || upper.starts_with("CHRUN")
        || upper.starts_with("UN_")
        || upper.starts_with("HLA")
        || upper.contains("_RANDOM")
        || upper.contains("_ALT")
        || upper.contains("_DECOY")
        || upper == "HS37D5"
        || upper == "EBV"
}

fn intersect_alleles(
    selected: Option<&AllelesByWindow>,
    listed: Option<AllelesByWindow>,
) -> Option<AllelesByWindow> {
    match (selected, listed) {
        (None, None) => None,
        (Some(sel), None) => Some(sel.clone()),
        (None, Some(list)) => Some(list),
        (Some(sel), Some(mut list)) => {
            list.retain(|win, uids| {
                let Some(kept) = sel.get(win) else {
                    return false;
                };
                uids.retain(|u| kept.contains(u));
                !uids.is_empty()
            });
            Some(list)
        }
    }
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
            .filter(|p| p.kinship.is_finite() && p.kinship >= self.least)
    }

    fn relation(&self, pair: &KinshipPair) -> &'static str {
        if !pair.kinship.is_finite() {
            return "NA";
        }
        let relation = LIMITS
            .get(degree(pair.kinship))
            .map_or("unrelated", |l| l.1);
        if relation != "first" {
            return relation;
        }
        let without_shared = if pair.sites == 0 {
            0.0
        } else {
            f64::from(pair.ibs0) / f64::from(pair.sites)
        };
        if without_shared < SIBLINGS_FROM * self.kinship.expected_ibs0 {
            "parent_child"
        } else {
            "siblings"
        }
    }

    /// Whether the pedigree states another relationship. Neighbouring degrees overlap from the second
    /// on, so that these pairs count only if they differ by more than one.
    fn differs(&self, pair: &KinshipPair) -> Option<bool> {
        if !pair.kinship.is_finite() {
            return None;
        }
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
            let part = |count: u32| {
                if pair.sites == 0 {
                    "NA".to_owned()
                } else {
                    format!("{:.6}", f64::from(count) / f64::from(pair.sites))
                }
            };
            let kinship_str = if pair.kinship.is_finite() {
                format!("{:.6}", pair.kinship)
            } else {
                "NA".to_owned()
            };
            // Formatting into a `String` cannot fail.
            let _ = write!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                name(a),
                name(b),
                pair.sites,
                part(pair.het_het),
                part(pair.ibs0),
                kinship_str,
                self.relation(pair),
            );
            if let Some(stated) = self.stated {
                let stated = stated.get(&pair.pair).copied().unwrap_or(0.0);
                let differs = match self.differs(pair) {
                    Some(true) => "yes",
                    Some(false) => "no",
                    None => "NA",
                };
                let _ = write!(out, "\t{stated}\t{differs}");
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn canonical_autosomes_exclude_plink_23_to_26_and_keep_dog_1_to_38() {
        // Human PLINK numeric contigs 1..=26 + decoy: must keep ONLY 1..=22.
        let mut human = ContigRegistry::new();
        for n in 1..=26_u32 {
            human.register(&n.to_string()).unwrap();
        }
        human.register("GL000220.1").unwrap();
        let kept_human = canonical_autosome_contigs(&human);
        let names_human: Vec<&str> = kept_human
            .iter()
            .filter_map(|&id| human.name_of(id))
            .collect();
        assert_eq!(names_human.len(), 22);
        assert!(!names_human.contains(&"23"));
        assert!(!names_human.contains(&"26"));
        assert!(!names_human.contains(&"GL000220.1"));

        // Non-human (dog) 1..=38 + Un_JH373247: must preserve autosomes 1..=38 while dropping Un_*.
        let mut dog = ContigRegistry::new();
        for n in 1..=38_u32 {
            dog.register(&format!("chr{n}")).unwrap();
        }
        dog.register("chrUn_JH373247").unwrap();
        let kept_dog = canonical_autosome_contigs(&dog);
        let names_dog: Vec<&str> = kept_dog.iter().filter_map(|&id| dog.name_of(id)).collect();
        assert_eq!(names_dog.len(), 38);
        assert!(names_dog.contains(&"chr23"));
        assert!(names_dog.contains(&"chr38"));
        assert!(!names_dog.contains(&"chrUn_JH373247"));
    }
}
