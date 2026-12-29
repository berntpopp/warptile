//! Sets of alleles, their annotation and masks from the files that REGENIE reads (`--set-list`,
//! `--anno-file` and `--mask-def`).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::Path;

use serde_json::json;
use tracing::warn;
use warptile_core::{CoreError, WindowId};

use crate::analytics_input::listed_alleles;
use crate::gene_masks::check_mask_name;
use crate::gene_sets::{Pick, Picks};
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;

/// Category of the alleles of a set that `--anno-file` does not have for it.
const NOT_ANNOTATED: &str = "NULL";
/// Alleles and categories quoted in the status.
const LISTED: usize = 20;
/// Alleles looked up at once.
const AT_ONCE: usize = 1 << 20;

/// The three files as text.
pub struct GeneFiles {
    set_list: (String, String),
    annotation: (String, String),
    masks: (String, String),
}

/// What the files say about the alleles of the store.
pub struct FileSets {
    /// Names of the sets.
    pub names: Vec<String>,
    /// Names of the masks, one per bit of a [`Pick`].
    pub masks: Vec<String>,
    pub picks: Picks,
    report: serde_json::Value,
}

/// A set, and its alleles as text.
struct ListedSet<'t> {
    name: &'t str,
    alleles: &'t str,
}

fn read(path: &Path) -> Result<(String, String), CoreError> {
    let name = path.display().to_string();
    let text =
        std::fs::read_to_string(path).map_err(|e| CoreError::Storage(format!("{name}: {e}")))?;
    Ok((name, text))
}

/// A set, an allele and the masks that have it.
type Listed<'t> = (u32, &'t str, u64);

/// The lines of a file that are not empty, in cells, with a function that makes errors about them.
fn lines(
    (name, text): &(String, String),
) -> impl Iterator<Item = (Vec<&str>, impl Fn(&str) -> CoreError)> {
    let lines = text.trim_start_matches('\u{feff}').lines().zip(1_usize..);
    let cells = lines.map(|(line, number)| (line.split_whitespace().collect::<Vec<_>>(), number));
    let cells = cells.filter(|(cells, _)| !cells.is_empty());
    cells.map(move |(cells, number)| {
        let problem = move |what: &str| CoreError::Codec(format!("{name}, line {number}: {what}"));
        (cells, problem)
    })
}

impl GeneFiles {
    /// # Errors
    /// Returns [`CoreError::Storage`] if a file cannot be read.
    pub fn read(set_list: &Path, annotation: &Path, masks: &Path) -> Result<Self, CoreError> {
        Ok(Self {
            set_list: read(set_list)?,
            annotation: read(annotation)?,
            masks: read(masks)?,
        })
    }

    /// The masks, and for each category of alleles the masks that have it.
    fn masks(&self) -> Result<(Vec<String>, BTreeMap<&str, u64>), CoreError> {
        let (mut names, mut of_category) = (Vec::new(), BTreeMap::new());
        for (cells, problem) in lines(&self.masks) {
            let &[name, categories] = cells.as_slice() else {
                return Err(problem("not a mask and its categories, joined by commas"));
            };
            check_mask_name(name)?;
            let bit = u32::try_from(names.len()).unwrap_or(u32::MAX);
            let bit = 1_u64
                .checked_shl(bit)
                .ok_or_else(|| problem("too many masks"))?;
            names.push(name.to_owned());
            for category in categories.split(',').filter(|c| !c.is_empty()) {
                *of_category.entry(category).or_default() |= bit;
            }
        }
        Ok((names, of_category))
    }

    fn sets(&self) -> Result<Vec<ListedSet<'_>>, CoreError> {
        let (mut out, mut seen) = (Vec::new(), BTreeSet::new());
        for (cells, problem) in lines(&self.set_list) {
            let &[name, _, position, alleles] = cells.as_slice() else {
                return Err(problem(
                    "not a set, a chromosome, a position and alleles, joined by commas",
                ));
            };
            if position.parse::<u64>().is_err() {
                return Err(problem("the third column is not a position"));
            }
            if !seen.insert(name) {
                return Err(problem(&format!("the set {name:?} is there twice")));
            }
            out.push(ListedSet { name, alleles });
        }
        Ok(out)
    }

    /// The masks of the alleles of each set, ascending by set and allele, and the categories.
    /// Supports both 3-column (`ALLELE SET CATEGORY [WEIGHT]`) and 4-column domain
    /// (`ALLELE SET DOMAIN CATEGORY`) REGENIE annotation files (`#48`).
    fn annotation<'t>(
        &'t self,
        sets: &mut Vec<String>,
        set_index: &mut HashMap<String, u32>,
        base_alleles: &HashMap<u32, &'t str>,
        of_category: &BTreeMap<&str, u64>,
    ) -> Result<AnnotationParse<'t>, CoreError> {
        let (mut out, mut categories) = (Vec::new(), BTreeSet::new());
        let mut domain_alleles: Vec<(u32, &'t str)> = Vec::new();
        for (cells, problem) in lines(&self.annotation) {
            let (&[allele, set, third], rest) = cells
                .split_first_chunk::<3>()
                .ok_or_else(|| problem("not an allele, a set and a category"))?;
            let (target_set, category) = match rest {
                [] => (None, third),
                [fourth] if fourth.parse::<f64>().is_ok() => (None, third),
                [fourth] => {
                    // 4-column REGENIE domain format: `ALLELE SET DOMAIN CATEGORY`.
                    if !set_index.contains_key(set) {
                        categories.insert(*fourth);
                        continue;
                    }
                    let domain_set = format!("{set}.{third}");
                    (Some(domain_set), *fourth)
                }
                _ => {
                    if rest.iter().all(|w| w.parse::<f64>().is_ok()) {
                        (None, third)
                    } else {
                        return Err(problem("unexpected extra columns in --anno-file"));
                    }
                }
            };
            categories.insert(category);
            let masks = of_category.get(category).copied().unwrap_or(0);
            if let Some(domain_name) = target_set {
                // Intersect 4-column domain alleles with parent `--set-list` (`#35 Part B M3`).
                let Some(&parent_id) = set_index.get(set) else {
                    continue;
                };
                let Some(parent_list) = base_alleles.get(&parent_id) else {
                    continue;
                };
                if !parent_list.split(',').any(|listed| listed == allele) {
                    continue;
                }
                let dom_id = if let Some(&id) = set_index.get(&domain_name) {
                    id
                } else {
                    let id = u32::try_from(sets.len())
                        .map_err(|_| problem("too many sets with domains"))?;
                    sets.push(domain_name.clone());
                    set_index.insert(domain_name, id);
                    id
                };
                out.push((dom_id, allele, masks));
                domain_alleles.push((dom_id, allele));
                out.push((parent_id, allele, masks));
            } else if let Some(&set_id) = set_index.get(set) {
                out.push((set_id, allele, masks));
            }
        }
        out.sort_unstable();
        out.dedup();
        let mut pairs = out.iter().zip(out.iter().skip(1));
        if let Some((one, _)) = pairs.find(|(a, b)| (a.0, a.1) == (b.0, b.1)) {
            let (name, _) = &self.annotation;
            let message = format!("{name}: {} has several categories for a set", one.1);
            return Err(CoreError::Codec(message));
        }
        Ok((out, categories, domain_alleles))
    }

    /// Finds the alleles of the sets that pass a mask. `wanted` are the names of the sets to use, all
    /// if empty.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on malformed files, [`CoreError::NotFound`] for sets that are not
    /// there and if the store has none of the alleles, and storage errors.
    pub fn find(
        &self,
        wanted: &[String],
        selected: Option<&SelectedAlleles>,
        meta: &mut StoreMeta,
    ) -> Result<FileSets, CoreError> {
        let (masks, of_category) = self.masks()?;
        let mut sets = self.sets()?;
        if !wanted.is_empty() {
            let mut missing: Vec<&str> = Vec::new();
            for name in wanted {
                if sets.iter().all(|set| set.name != *name) && !missing.contains(&name.as_str()) {
                    missing.push(name.as_str());
                }
            }
            sets.retain(|set| wanted.iter().any(|name| name == set.name));
            if sets.is_empty() {
                return Err(CoreError::NotFound(format!(
                    "none of the requested --genes ({}) were found in --set-list",
                    missing.join(", ")
                )));
            }
            if !missing.is_empty() {
                warn!(
                    "ignoring {} set(s) not found in --set-list: {}",
                    missing.len(),
                    missing.join(", ")
                );
            }
        }
        let mut set_names: Vec<String> = sets.iter().map(|set| set.name.to_owned()).collect();
        let mut index: HashMap<String, u32> = set_names.iter().cloned().zip(0_u32..).collect();
        let base_alleles: HashMap<u32, &str> = sets
            .iter()
            .enumerate()
            .filter_map(|(i, s)| Some((u32::try_from(i).ok()?, s.alleles)))
            .collect();
        let (annotation, categories, domain_alleles) =
            self.annotation(&mut set_names, &mut index, &base_alleles, &of_category)?;
        let unknown = of_category.keys().filter(|c| !categories.contains(*c));
        let unknown: Vec<&str> = unknown.copied().filter(|c| *c != NOT_ANNOTATED).collect();
        if unknown.len() == of_category.len() {
            return Err(CoreError::NotFound(format!(
                "a category of --mask-def in --anno-file, which has {}",
                categories
                    .iter()
                    .take(LISTED)
                    .copied()
                    .collect::<Vec<_>>()
                    .join(", ")
            )));
        }
        if !unknown.is_empty() {
            warn!("no allele in --anno-file is {}", unknown.join(", "));
        }

        let not_annotated = of_category.get(NOT_ANNOTATED).copied().unwrap_or(0);
        let (alleles, n_listed, n_annotated) =
            collect_set_alleles(&sets, &annotation, domain_alleles, not_annotated);
        let (picks, n_unknown, examples) = resolve_listed_picks(&alleles, selected, meta)?;
        let report = json!({
            "sets": sets.len(),
            "alleles_of_sets": n_listed,
            "alleles_without_annotation": n_listed.saturating_sub(n_annotated),
            "alleles_in_masks": alleles.len(),
            "alleles_not_in_store": n_unknown,
            "alleles_not_in_store_examples": examples,
            "categories_without_alleles": unknown,
        });
        Ok(FileSets {
            names: set_names,
            masks,
            picks,
            report,
        })
    }
}

type AnnotationParse<'t> = (Vec<Listed<'t>>, BTreeSet<&'t str>, Vec<(u32, &'t str)>);
type ResolvedPicks<'t> = (Vec<(WindowId, Vec<Pick>)>, usize, Vec<&'t str>);

fn collect_set_alleles<'t>(
    sets: &[ListedSet<'t>],
    annotation: &[Listed<'t>],
    domain_alleles: Vec<(u32, &'t str)>,
    not_annotated: u64,
) -> (Vec<Listed<'t>>, usize, usize) {
    let mut alleles: Vec<Listed<'t>> = Vec::new();
    let (mut n_listed, mut n_annotated) = (0_usize, 0_usize);
    for (set, nth) in sets.iter().zip(0_u32..) {
        let mut ids: Vec<&str> = set.alleles.split(',').filter(|a| !a.is_empty()).collect();
        ids.sort_unstable();
        ids.dedup();
        n_listed = n_listed.saturating_add(ids.len());
        let start = annotation.partition_point(|(of, _, _)| *of < nth);
        let mut own = annotation
            .iter()
            .skip(start)
            .take_while(|a| a.0 == nth)
            .peekable();
        for id in ids {
            while own.next_if(|(_, other, _)| *other < id).is_some() {}
            let found = own.next_if(|(_, other, _)| *other == id);
            n_annotated = n_annotated.saturating_add(usize::from(found.is_some()));
            let bits = found.map_or(not_annotated, |(_, _, bits)| *bits);
            if bits != 0 {
                alleles.push((nth, id, bits));
            }
        }
    }
    let mut by_domain: BTreeMap<u32, Vec<&str>> = BTreeMap::new();
    for (dom_id, id) in domain_alleles {
        by_domain.entry(dom_id).or_default().push(id);
    }
    for (dom_id, mut ids) in by_domain {
        ids.sort_unstable();
        ids.dedup();
        let start = annotation.partition_point(|(of, _, _)| *of < dom_id);
        let mut own = annotation
            .iter()
            .skip(start)
            .take_while(|a| a.0 == dom_id)
            .peekable();
        for id in ids {
            while own.next_if(|(_, other, _)| *other < id).is_some() {}
            let found = own.next_if(|(_, other, _)| *other == id);
            let bits = found.map_or(not_annotated, |(_, _, bits)| *bits);
            if bits != 0 {
                alleles.push((dom_id, id, bits));
            }
        }
    }
    (alleles, n_listed, n_annotated)
}

fn resolve_listed_picks<'t>(
    alleles: &[Listed<'t>],
    selected: Option<&SelectedAlleles>,
    meta: &mut StoreMeta,
) -> Result<ResolvedPicks<'t>, CoreError> {
    let mut picks: BTreeMap<WindowId, Vec<Pick>> = BTreeMap::new();
    let (mut n_unknown, mut examples) = (0_usize, Vec::new());
    for some in alleles.chunks(AT_ONCE) {
        let ids: Vec<&str> = some.iter().map(|(_, id, _)| *id).collect();
        for ((set, id, masks), found) in some.iter().zip(listed_alleles(&ids, meta)?) {
            let Some((window, uid)) = found else {
                n_unknown = n_unknown.saturating_add(1);
                if examples.len() < LISTED {
                    examples.push(*id);
                }
                continue;
            };
            if selected.is_none_or(|selected| selected.contains(&uid)) {
                picks.entry(window).or_default().push(Pick {
                    set: *set,
                    uid,
                    masks: *masks,
                });
            }
        }
    }
    if n_unknown == alleles.len() && n_unknown > 0 {
        return Err(CoreError::NotFound(format!(
            "any of the {n_unknown} alleles of --set-list that pass a mask, such as {}",
            examples.first().copied().unwrap_or_default()
        )));
    }
    if n_unknown > 0 {
        warn!(
            "the store does not have {n_unknown} of {} alleles in masks",
            alleles.len()
        );
    }
    Ok((picks.into_iter().collect(), n_unknown, examples))
}

impl FileSets {
    /// What was read, for the status.
    pub fn describe(&self) -> serde_json::Value {
        self.report.clone()
    }
}
