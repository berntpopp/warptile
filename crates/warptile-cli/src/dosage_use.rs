//! Which dosages an analysis uses, and what it says about them.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::{DosageSource, DosageWindow};
use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{AlleleUid, CoreError, ModalitySlot, PartitionKind};

use crate::args::StoreAccessArgs;
use crate::cmd_analytics::set;
use crate::dosage_layer::{AlleleDifferences, Dosages, Person};
use crate::store_meta::StoreMeta;
use crate::store_open::{OpenedStore, open_store_for_people, open_store_for_query};

/// Dosages of the current callsets.
#[derive(Default)]
pub struct UsedDosages {
    /// `None` to use whole copies.
    pub source: Option<DosageSource>,
    people: usize,
    fields: BTreeSet<String>,
}

impl DosageWindow for AlleleDifferences {
    fn differences(&self, allele: &AlleleUid, out: &mut Vec<(u32, f64)>) -> Result<(), CoreError> {
        self.append(allele, out)
    }
}

/// Opens a store for an analysis. Only a store whose dosages are used needs to know its callsets,
/// which `open_store_for_query` does not load.
///
/// # Errors
/// Same as [`open_store_for_query`], and read errors of the dosages.
pub async fn open_store(
    access: &StoreAccessArgs,
    hard_calls: bool,
) -> Result<OpenedStore, CoreError> {
    let opened = open_store_for_query(access).await?;
    if hard_calls || !Dosages::open(&opened.1.dosages_dir())?.has_differences() {
        return Ok(opened);
    }
    drop(opened);
    open_store_for_people(access).await
}

impl UsedDosages {
    /// For a store of [`open_store`]: the dosages of the current callsets of `modality`, or of all, unless none of them differs
    /// from the genotypes. With `hard_calls`, none are used.
    ///
    /// # Errors
    /// Returns read errors.
    pub fn find(
        engine: &WarptileEngine,
        meta: &StoreMeta,
        modality: Option<ModalitySlot>,
        hard_calls: bool,
    ) -> Result<Self, CoreError> {
        if hard_calls {
            return Ok(Self::default());
        }
        let dosages = Dosages::open(&meta.dosages_dir())?;
        let is_used = |person: &Person| {
            engine.callset(person.callset).is_some_and(|c| {
                c.status == CallsetStatus::Active
                    && c.subject == person.subject
                    && modality.is_none_or(|only| only == c.modality)
            })
        };
        let columns: BTreeMap<u32, Person> = dosages
            .columns()
            .filter(|(_, person)| is_used(person))
            .collect();
        if columns.is_empty() || !dosages.has_differences() {
            engine.partitions().callsets.ensure_read()?;
            return Ok(Self::default());
        }
        let people: BTreeSet<Person> = columns.values().copied().collect();
        let has_others = |person: &&Person| {
            let callsets = engine.callsets_for_subject(person.subject).into_iter();
            let mut others = callsets.filter(|id| *id != person.callset);
            others.any(|id| {
                engine.callset(id).is_some_and(|c| {
                    c.status == CallsetStatus::Active
                        && c.partition == PartitionKind::GermlineDiploid
                })
            })
        };
        let ambiguous = if modality.is_none() {
            people
                .iter()
                .filter(has_others)
                .map(|p| p.subject)
                .collect()
        } else {
            BTreeSet::new()
        };
        engine.partitions().callsets.ensure_read()?;
        let subject_of = columns.iter().map(|(column, p)| (*column, p.subject));
        let subject_of = subject_of.collect();
        let fields = dosages.fields();
        let dosages = Arc::new(dosages);
        let read = move |window| {
            let read = dosages.window(window)?;
            Ok::<Box<dyn DosageWindow>, CoreError>(Box::new(read))
        };
        Ok(Self {
            source: Some(DosageSource::new(subject_of, ambiguous, read)),
            people: people.len(),
            fields,
        })
    }

    /// Adds to the status of a command which dosages were used.
    pub fn describe(&self, status: &mut Value) {
        if self.source.is_some() {
            let used = json!({ "samples_with_dosages": self.people, "fields": self.fields });
            set(status, "dosages", used);
        }
    }
}

/// Says that `what` uses whole copies although the store has dosages.
///
/// # Errors
/// Returns read errors.
pub fn warn_if_unused(meta: &StoreMeta, what: &str) -> Result<(), CoreError> {
    if Dosages::open(&meta.dosages_dir())?.has_differences() {
        warn!(
            "{what} the whole copies of the genotypes (GT); the imputed dosages of this store are \
             used only by gwas and prs"
        );
    }
    Ok(())
}
