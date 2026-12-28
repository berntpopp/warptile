//! Which alleles the files of the current callsets name, whether someone carries them or not.
//!
//! The site index lists them, as in the files. All callsets of one file name the same alleles, so one
//! of them is read for each file.

use std::collections::{BTreeMap, BTreeSet};

use tracing::warn;
use warptile_catalog::{CallsetStatus, WarptileEngine, allele_linear_locus};
use warptile_core::{AlleleUid, CallsetId, ContigId, CoordSystemDigest, CoreError};

use crate::import_log::ImportRecord;
use crate::store_meta::StoreMeta;
use crate::store_open::coord_system_of;
use crate::versions::{CapsuleSource, CarriedSites};

/// Files that are read to find out whether alleles without a carrier are still listed. Without a
/// limit, a change of one person would read the genotypes of a whole cohort of single files.
const MAX_FILES: usize = 64;

/// One of `callsets` for each file they were read from.
fn one_per_file(
    meta: &StoreMeta,
    callsets: impl IntoIterator<Item = CallsetId>,
) -> Result<Vec<CallsetId>, CoreError> {
    let mut callsets: Vec<CallsetId> = callsets.into_iter().collect();
    callsets.sort_unstable();
    let imports = meta.import_log().of(&callsets)?;
    let mut by_file: BTreeMap<String, CallsetId> = BTreeMap::new();
    let mut out = Vec::new();
    for id in callsets {
        match imports.get(&id).and_then(ImportRecord::source) {
            Some(file) => {
                by_file.entry(file).or_insert(id);
            }
            None => out.push(id),
        }
    }
    out.extend(by_file.into_values());
    Ok(out)
}

/// Adds the alleles that the site lists of the bulk-loaded ones among `callsets` name.
///
/// # Errors
/// Returns read and decoding errors.
pub fn add_site_lists(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    lists: &BTreeSet<u64>,
    sites: &mut CarriedSites,
) -> Result<(), CoreError> {
    let coord_system = CoordSystemDigest::from_descriptor(coord_system_of(engine));
    for &list in lists {
        sites.extend(meta.site_lists().linear_sites(list, coord_system)?);
    }
    Ok(())
}

/// The alleles that the files of `callsets` name.
///
/// # Errors
/// Returns read and decoding errors.
pub async fn alleles_named_by(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    callsets: impl IntoIterator<Item = CallsetId>,
) -> Result<BTreeSet<AlleleUid>, CoreError> {
    let mut sites = CarriedSites::default();
    let mut lists = BTreeSet::new();
    let mut capsules = CapsuleSource::new(engine, meta);
    for id in one_per_file(meta, callsets)? {
        lists.extend(capsules.with(id, |s| sites.collect_listed(s)).await?);
    }
    add_site_lists(engine, meta, &lists, &mut sites)?;
    Ok(sites.alleles())
}

/// Those of `alleles` that the files of current callsets other than `except` name, and whether all
/// files could be read.
///
/// # Errors
/// Returns errors of the import records.
pub async fn still_named(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    alleles: &BTreeSet<AlleleUid>,
    except: &BTreeSet<CallsetId>,
) -> Result<(BTreeSet<AlleleUid>, bool), CoreError> {
    let mut left = alleles.clone();
    let mut found = BTreeSet::new();
    let current = engine
        .callsets()
        .filter(|(id, c)| c.status == CallsetStatus::Active && !except.contains(id))
        .map(|(id, _)| id);
    let files = one_per_file(meta, current)?;
    let complete = files.len() <= MAX_FILES;
    let mut lists = BTreeSet::new();
    let mut capsules = CapsuleSource::new(engine, meta).genotypes_only();
    for id in files.into_iter().take(MAX_FILES) {
        if left.is_empty() {
            return Ok((found, true));
        }
        let read = capsules.with(id, |stored| {
            let contigs: BTreeSet<ContigId> = left
                .iter()
                .filter_map(|uid| allele_linear_locus(uid).map(|(contig, ..)| contig))
                .collect();
            for contig in stored.reader().list_contigs() {
                if !contigs.contains(&contig) {
                    continue;
                }
                for record in stored.reader().read_contig(contig)?.records {
                    if left.remove(&record.allele_uid) {
                        found.insert(record.allele_uid);
                    }
                }
            }
            Ok(stored.site_list())
        });
        match read.await {
            Ok(list) => {
                if let Some(list) = list.filter(|list| lists.insert(*list)) {
                    let mut sites = CarriedSites::default();
                    add_site_lists(engine, meta, &[list].into(), &mut sites)?;
                    for uid in sites.alleles() {
                        if left.remove(&uid) {
                            found.insert(uid);
                        }
                    }
                }
            }
            Err(e) => {
                warn!("callset {} could not be read: {e}", id.0);
                return Ok((found, false));
            }
        }
    }
    Ok((found, complete || left.is_empty()))
}
