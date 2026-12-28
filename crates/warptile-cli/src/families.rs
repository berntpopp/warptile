//! Parents of the persons in a store, from a pedigree file or the sample table.

use std::collections::{BTreeSet, HashMap};
use std::path::Path;

use serde_json::{Value, json};
use tracing::warn;
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, GlobalSubjectId, SexKaryotype};

use crate::cmd_relatedness::{name_of, read};
use crate::pedigree::Pedigree;
use crate::sample_lookup::SampleLookup;
use crate::store_meta::StoreMeta;
use crate::subject_table::is_missing;

/// Columns of the sample table with the parents.
const PARENTS: [&str; 2] = ["father", "mother"];

/// Who is whose parent.
pub struct Families {
    /// Father and mother of each child with a parent in the store.
    pub parents: HashMap<GlobalSubjectId, [Option<GlobalSubjectId>; 2]>,
    /// Names that the store does not have.
    unknown: BTreeSet<String>,
}

impl Families {
    /// Reads the parents from the text of a `PED` or `FAM` file, or else from the sample table.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a malformed file, for names of several persons, and if the
    /// father, the mother and the child are not three persons.
    pub fn read(
        pedigree: Option<&Path>,
        engine: &WarptileEngine,
        meta: &StoreMeta,
    ) -> Result<Self, CoreError> {
        let live = engine.live_subjects(None)?;
        let is_live = |s: &GlobalSubjectId| live.binary_search(s).is_ok();
        let lookup = SampleLookup::new(meta, &live);
        let mut out = Self {
            parents: HashMap::new(),
            unknown: BTreeSet::new(),
        };
        let mut add = |child: GlobalSubjectId, names: [Option<&str>; 2]| {
            let mut parents = [None; 2];
            for (slot, name) in parents.iter_mut().zip(names) {
                let Some(name) = name else {
                    continue;
                };
                *slot = lookup.resolve(name).map_err(CoreError::Codec)?;
                *slot = slot.filter(is_live);
                if slot.is_none() {
                    out.unknown.insert(name.to_owned());
                }
            }
            let [father, mother] = parents;
            if parents.contains(&Some(child)) || (father.is_some() && father == mother) {
                return Err(CoreError::Codec(format!(
                    "the father, the mother and {} must be three persons",
                    name_of(meta, child)
                )));
            }
            if parents.iter().any(Option::is_some) {
                out.parents.insert(child, parents);
            }
            Ok(())
        };
        if let Some(path) = pedigree {
            let text = read(path)?;
            for (child, names) in Pedigree::read(&text)?.children() {
                let child = lookup.resolve(child).map_err(CoreError::Codec)?;
                if let Some(child) = child.filter(is_live) {
                    add(child, names)?;
                }
            }
        } else {
            for child in &live {
                let entry = meta.samples.get(child.0);
                let names = PARENTS.map(|column| {
                    let name = entry.and_then(|entry| entry.attribute(column));
                    name.filter(|name| !is_missing(name) && *name != "0")
                });
                add(*child, names)?;
            }
        }
        out.check_sexes(engine);
        if !out.unknown.is_empty() {
            let some: Vec<&str> = out.unknown.iter().take(5).map(String::as_str).collect();
            warn!(
                "{} parents are not in the store, among them {}",
                out.unknown.len(),
                some.join(", ")
            );
        }
        Ok(out)
    }

    fn check_sexes(&self, engine: &WarptileEngine) {
        let wrong = |parent: &Option<GlobalSubjectId>, sex| {
            parent.is_some_and(|p| engine.subject_karyotype(p).is_ok_and(|known| known == sex))
        };
        let swapped = self.parents.values().filter(|[father, mother]| {
            wrong(father, SexKaryotype::XX) || wrong(mother, SexKaryotype::XY)
        });
        let swapped = swapped.count();
        if swapped > 0 {
            warn!(
                "{swapped} persons have a female father or a male mother by the sex in the store"
            );
        }
    }

    /// How many of `live` have parents in the store.
    pub fn describe(&self, live: &[GlobalSubjectId]) -> Value {
        let known = |n: usize| {
            let parents = live.iter().map(|s| self.parents.get(s).copied());
            let parents = parents.map(|p| p.unwrap_or_default().iter().flatten().count());
            parents.filter(|count| *count == n).count()
        };
        json!({
            "with_both_parents": known(2),
            "with_one_parent": known(1),
            "parents_not_in_store": self.unknown.len(),
        })
    }
}
