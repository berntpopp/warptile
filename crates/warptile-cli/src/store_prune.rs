//! Removal of alleles and samples from the metadata files, see [`crate::erasure`].

use std::collections::{BTreeSet, HashSet};
use std::fs;

use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{AlleleUid, ConsequenceClass, CoreError, GlobalSubjectId};
use warptile_io::CohortVariantSite;
use warptile_stripe::AlleleAnnotationTable;

use crate::annotation_layer;
use crate::store_lock::sync_dir;
use crate::store_meta::StoreMeta;

/// Those of `alleles` that no live callset carries.
fn without_carrier<'a>(
    engine: &WarptileEngine,
    alleles: impl Iterator<Item = &'a AlleleUid>,
) -> Result<BTreeSet<AlleleUid>, CoreError> {
    let alleles: Vec<AlleleUid> = alleles.copied().collect();
    let live = engine.alleles_with_live_calls(&alleles, None)?;
    Ok(alleles.into_iter().filter(|a| !live.contains(a)).collect())
}

impl StoreMeta {
    /// Erases those of `alleles` and `sites` that no live callset carries, from the site index, the
    /// site lists and the annotations. Erases all listed alleles when no subject is left. Returns
    /// them. Site lists keep what a callset needs that was set aside.
    ///
    /// # Errors
    /// Propagates tile, site list, or `.wtl.ann` errors.
    pub async fn prune_alleles(
        &mut self,
        engine: &WarptileEngine,
        alleles: &HashSet<AlleleUid>,
        sites: Vec<CohortVariantSite>,
    ) -> Result<BTreeSet<AlleleUid>, CoreError> {
        let listed = self.sites.iter().map(|site| &site.allele_uid);
        let mut gone: BTreeSet<AlleleUid> = if engine.partitions().counts().active_callsets == 0 {
            listed.copied().collect()
        } else {
            without_carrier(engine, listed.filter(|uid| alleles.contains(uid)))?
        };
        gone.extend(without_carrier(
            engine,
            sites.iter().map(|s| &s.allele_uid),
        )?);
        if gone.is_empty() {
            return Ok(gone);
        }
        let mut dropped = self.unlist(&gone);
        dropped.extend(sites.into_iter().filter(|s| gone.contains(&s.allele_uid)));
        for lists in [self.site_lists(), self.name_lists()] {
            lists.erase_alleles(engine, &dropped).await?;
        }
        self.scrub_annotations(&gone)?;
        annotation_layer::erase_alleles(&self.annotations_dir(), &gone)?;
        Ok(gone)
    }

    /// Removes the alleles `gone` from the site index and returns their sites.
    fn unlist(&mut self, gone: &BTreeSet<AlleleUid>) -> Vec<CohortVariantSite> {
        let (dropped, kept) = std::mem::take(&mut self.sites)
            .into_iter()
            .partition(|site| gone.contains(&site.allele_uid));
        self.sites = kept;
        dropped
    }

    /// Removes the listed alleles that `candidate` accepts and no live callset carries from the site
    /// index only, because a callset that was set aside may have them. Returns their number.
    ///
    /// # Errors
    /// Returns tile storage or decoding errors.
    pub fn unlist_uncarried(
        &mut self,
        engine: &WarptileEngine,
        candidate: impl Fn(&AlleleUid) -> bool,
    ) -> Result<usize, CoreError> {
        let listed = self.sites.iter().map(|site| &site.allele_uid);
        let gone = without_carrier(engine, listed.filter(|uid| candidate(uid)))?;
        Ok(self.unlist(&gone).len())
    }

    /// Forgets the subjects among `candidates` of whom no callset is stored any more.
    pub fn retain_stored_samples(
        &mut self,
        engine: &WarptileEngine,
        candidates: &BTreeSet<GlobalSubjectId>,
    ) {
        let shredded = &engine.staged_snapshot().shredded_subjects;
        for subject in candidates {
            let stored = engine.callsets_for_subject(*subject).into_iter();
            let mut stored = stored.filter_map(|id| engine.callset(id));
            let is_stored = stored.any(|c| {
                (c.status == CallsetStatus::Active && !shredded.contains(subject))
                    || is_set_aside(c.status, c.location.is_some())
            });
            if !is_stored {
                self.samples.remove(&subject.0);
            }
        }
    }

    fn scrub_annotations(&self, pruned_uids: &BTreeSet<AlleleUid>) -> Result<(), CoreError> {
        let dir = self.annotations_dir();
        if !dir.exists() {
            return Ok(());
        }
        let entries = fs::read_dir(&dir)
            .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", dir.display())))?;
        for entry_res in entries {
            let entry =
                entry_res.map_err(|e| CoreError::Storage(format!("annotation dir entry: {e}")))?;
            let path = entry.path();
            if path.extension().and_then(|e| e.to_str()) != Some("ann") {
                continue;
            }
            let bytes = fs::read(&path)
                .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
            let table = AlleleAnnotationTable::decode(&bytes)?;
            let mut rebuilt = AlleleAnnotationTable::new(table.window());
            let mut changed = false;
            for row_idx in 0..table.len() {
                let row_u32 = u32::try_from(row_idx).unwrap_or(u32::MAX);
                if let (Some(uid), Some(set)) =
                    (table.allele_uid(row_u32), table.consequences(row_u32))
                {
                    if pruned_uids.contains(&uid) {
                        changed = true;
                    } else {
                        let classes: Vec<ConsequenceClass> = set.iter().collect();
                        rebuilt.insert_allele(uid, &classes)?;
                    }
                }
            }
            if changed {
                if rebuilt.is_empty() {
                    fs::remove_file(&path).map_err(|e| {
                        CoreError::Storage(format!("remove {}: {e}", path.display()))
                    })?;
                    sync_dir(&dir)?;
                } else {
                    self.save_annotation_table(&rebuilt)?;
                }
            }
        }
        Ok(())
    }
}

/// Whether a callset can be made the current one.
pub const fn is_set_aside(status: CallsetStatus, has_capsule: bool) -> bool {
    status.is_set_aside() && has_capsule
}
