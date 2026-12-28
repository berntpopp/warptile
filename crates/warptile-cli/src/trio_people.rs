//! The trios that a command looks at.

use std::collections::BTreeSet;

use serde_json::Value;
use warptile_catalog::{Trio, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId};

use crate::args_filter::FilterArgs;
use crate::args_trios::TrioArgs;
use crate::cmd_relatedness::name_of;
use crate::families::Families;
use crate::selection::named_samples;
use crate::store_meta::StoreMeta;

/// Trios with the names of their persons.
pub struct Trios {
    /// Ascending by child.
    pub list: Vec<Trio>,
    /// Child, father and mother with tabs between them, by trio.
    pub names: Vec<String>,
    /// How many persons have parents.
    pub status: Value,
}

impl Trios {
    /// All children of `args` with both parents in the store.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are none, for unknown samples, and for a malformed
    /// pedigree.
    pub fn read(
        args: &TrioArgs,
        filter: &FilterArgs,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
    ) -> Result<Self, CoreError> {
        let families = Families::read(args.pedigree.as_deref(), engine, meta)?;
        let wanted = named_samples(&args.samples, filter, engine, meta)?;
        let wanted: BTreeSet<GlobalSubjectId> = wanted.into_iter().flatten().collect();
        let status = families.describe(&engine.live_subjects(None)?);
        let trios = families.parents.into_iter().filter_map(|(child, parents)| {
            let [father, mother] = parents;
            Some(Trio {
                child,
                father: father?,
                mother: mother?,
            })
        });
        let is_wanted = |t: &Trio| args.samples.is_empty() || wanted.contains(&t.child);
        let mut trios: Vec<Trio> = trios.filter(is_wanted).collect();
        trios.sort_unstable_by_key(|trio| trio.child);
        if trios.is_empty() {
            return Err(CoreError::Codec(
                "no child has both parents in the store: name them with --pedigree, or in the columns \
                 father and mother of the sample table"
                    .to_owned(),
            ));
        }
        let names = trios.iter().map(|trio| {
            let names = trio.persons().map(|person| name_of(meta, person));
            names.join("\t")
        });
        Ok(Self {
            names: names.collect(),
            list: trios,
            status,
        })
    }
}
