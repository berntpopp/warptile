//! Checks the files of this machine before a store of an older version is shared for the first time.

use std::collections::BTreeSet;

use warptile_catalog::{CallsetStatus, EngineConfig, StoreUri, WarptileEngine};
use warptile_core::CoreError;

use crate::args::StoreAccessArgs;
use crate::store_meta::StoreMeta;

/// Checks that the site index of this machine has every allele that somebody carries, and that its
/// sample table has every subject. Reads all tiles of the store once.
///
/// # Errors
/// Returns [`CoreError::Storage`] if something is missing, and storage and decoding errors.
pub async fn check_local_files(access: &StoreAccessArgs) -> Result<(), CoreError> {
    let mut meta = StoreMeta::load_minimal(&access.local_state_root()?)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let (store, kv) = StoreUri::parse(&access.store)?.build_existing()?;
    let engine = WarptileEngine::open_existing_with(store, kv, config).await?;
    // Loads the index if its format cannot be read window by window.
    meta.region_sites()?;
    let listed = meta.window_alleles()?;
    let alleles = tokio::task::block_in_place(|| engine.unlisted_alleles(|w| listed.of(w)))?.len();
    drop(listed);
    meta.ensure_samples_loaded()?;
    let shredded = &engine.staged_snapshot().shredded_subjects;
    let subjects: BTreeSet<u64> = engine
        .callsets()
        .filter(|(_, c)| c.status.is_set_aside() || c.status == CallsetStatus::Active)
        .map(|(_, c)| c.subject)
        .filter(|subject| !shredded.contains(subject))
        .map(|subject| subject.0)
        .filter(|subject| !meta.samples.contains_key(subject))
        .collect();
    if alleles == 0 && subjects.is_empty() {
        return Ok(());
    }
    Err(CoreError::Storage(format!(
        "the files of this machine are not complete: they lack {alleles} alleles and the names of \
         {} people that are in the store, because another machine wrote them. Nothing was changed. \
         Repeat the command on the machine that has all of them, with its --local-state-dir. If each \
         machine has only a part, the store must be made again from the input files",
        subjects.len()
    )))
}
