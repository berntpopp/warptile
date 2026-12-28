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
    fn annotation<'t>(
        &'t self,
        sets: &HashMap<&str, u32>,
        of_category: &BTreeMap<&str, u64>,
    ) -> Result<(Vec<Listed<'t>>, BTreeSet<&'t str>), CoreError> {
        let (mut out, mut categories) = (Vec::new(), BTreeSet::new());
        for (cells, problem) in lines(&self.annotation) {
            let (&[allele, set, category], weights) = cells
                .split_first_chunk::<3>()
                .ok_or_else(|| problem("not an allele, a set and a category"))?;
            // Weights of alleles, which REGENIE uses only if asked to.
            if weights.iter().any(|w| w.parse::<f64>().is_err()) {
                return Err(problem(
                    "a fourth column with domains is not supported; use a set for each domain",
                ));
            }
            categories.insert(category);
            if let Some(set) = sets.get(set) {
                let masks = of_category.get(category).copied().unwrap_or(0);
                out.push((*set, allele, masks));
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
        Ok((out, categories))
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
            let missing = |name: &&String| sets.iter().all(|set| set.name != *name);
            if let Some(name) = wanted.iter().find(missing) {
                return Err(CoreError::NotFound(format!("set {name:?} in --set-list")));
            }
            sets.retain(|set| wanted.iter().any(|name| name == set.name));
        }
        let index: HashMap<&str, u32> = sets.iter().map(|set| set.name).zip(0..).collect();
        let (annotation, categories) = self.annotation(&index, &of_category)?;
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
        let mut alleles: Vec<Listed<'_>> = Vec::new();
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
                    let (set, masks) = (*set, *masks);
                    picks
                        .entry(window)
                        .or_default()
                        .push(Pick { set, uid, masks });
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
            names: sets.iter().map(|set| set.name.to_owned()).collect(),
            masks,
            picks: picks.into_iter().collect(),
            report,
        })
    }
}

impl FileSets {
    /// What was read, for the status.
    pub fn describe(&self) -> serde_json::Value {
        self.report.clone()
    }
}
