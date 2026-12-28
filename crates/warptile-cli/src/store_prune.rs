//! Removal of alleles and samples from the metadata files, see [`crate::erasure`].

use std::collections::{BTreeMap, BTreeSet};
use std::fs;

use rayon::prelude::*;
use warptile_catalog::{CallsetStatus, Fact, WarptileEngine, allele_linear_locus};
use warptile_core::{
    AlleleUid, CallsetId, ConsequenceClass, CoreError, GlobalSubjectId, VariantClass, WindowId,
};
use warptile_io::CohortVariantSite;
use warptile_stripe::AlleleAnnotationTable;

use crate::annotation_layer;
use crate::listed_alleles::still_named;
use crate::store_lock::sync_dir;
use crate::store_meta::StoreMeta;

/// Subjects up to which each one's alleles are looked up directly.
const FEW_SUBJECTS: usize = 4;
/// Active callsets scanned per `facts_of_several` batch to bound peak memory.
const FACTS_BATCH: usize = 128;

/// Those of `alleles` that no live callset carries.
fn without_carrier(
    engine: &WarptileEngine,
    alleles: Vec<AlleleUid>,
) -> Result<BTreeSet<AlleleUid>, CoreError> {
    let live = engine.alleles_with_live_calls(&alleles, None)?;
    Ok(alleles.into_iter().filter(|a| !live.contains(a)).collect())
}

/// Alleles carried by any of `subjects`, scanning only the stripes of those subjects (never the
/// whole store).
///
/// # Errors
/// Returns tile storage or decoding errors.
pub(crate) fn carried_by_subjects(
    engine: &WarptileEngine,
    subjects: &BTreeSet<GlobalSubjectId>,
) -> Result<BTreeSet<AlleleUid>, CoreError> {
    if subjects.len() == 1
        && let Some(&subject) = subjects.first()
    {
        return engine.alleles_carried_only_by(subject);
    }
    let mut carried = BTreeSet::new();
    if subjects.len() <= FEW_SUBJECTS {
        for &subject in subjects {
            carried.extend(engine.alleles_carried_by(subject)?);
        }
        return Ok(carried);
    }
    let shredded = &engine.staged_snapshot().shredded_subjects;
    let active_cids: Vec<CallsetId> = subjects
        .iter()
        .filter(|subject| !shredded.contains(*subject))
        .flat_map(|subject| engine.callsets_for_subject(*subject))
        .filter(|id| {
            engine
                .callset(*id)
                .is_some_and(|c| c.status == CallsetStatus::Active)
        })
        .collect();
    for chunk in active_cids.chunks(FACTS_BATCH) {
        for facts in engine.facts_of_several(chunk)? {
            for (_, fact) in facts {
                if let Fact::Call(call) = fact
                    && (call.dosage > 0 || call.somatic || call.heteroplasmy.is_some())
                {
                    carried.insert(call.allele_uid);
                }
            }
        }
    }
    Ok(carried)
}

/// Splits uncarried candidate alleles (`AC == 0`) into `(an_zero, an_positive)` by querying
/// callable `AN` per window. Alleles with `AN == 0` have no callable samples at the locus and can
/// be unconditionally dropped even when `still_named` cannot inspect every file.
///
/// # Errors
/// Returns `.wtl` storage or decoding errors.
pub(crate) fn split_by_an(
    engine: &WarptileEngine,
    uncarried: &BTreeSet<AlleleUid>,
) -> Result<(BTreeSet<AlleleUid>, BTreeSet<AlleleUid>), CoreError> {
    let mut by_window: BTreeMap<WindowId, Vec<AlleleUid>> = BTreeMap::new();
    let mut an_positive = BTreeSet::new();
    for &uid in uncarried {
        if let Some((contig, pos, _)) = allele_linear_locus(&uid) {
            by_window
                .entry(WindowId::from_linear_pos(contig, pos).0)
                .or_default()
                .push(uid);
        } else {
            an_positive.insert(uid);
        }
    }
    let work: Vec<(WindowId, Vec<AlleleUid>)> = by_window.into_iter().collect();
    let checked: Vec<(Vec<AlleleUid>, Vec<AlleleUid>)> = work
        .par_iter()
        .map(|(window, uids)| {
            let rows =
                engine.query_window_summary(*window, &(0..u32::MAX), VariantClass::Snv, uids)?;
            let callable: BTreeSet<AlleleUid> = rows
                .into_iter()
                .filter(|r| r.an_total_with_star > 0)
                .map(|r| r.allele_uid)
                .collect();
            let (mut zero, mut pos) = (Vec::new(), Vec::new());
            for &uid in uids {
                if callable.contains(&uid) {
                    pos.push(uid);
                } else {
                    zero.push(uid);
                }
            }
            Ok((zero, pos))
        })
        .collect::<Result<_, CoreError>>()?;
    let mut an_zero = BTreeSet::new();
    for (zero, pos) in checked {
        an_zero.extend(zero);
        an_positive.extend(pos);
    }
    Ok((an_zero, an_positive))
}

/// Among `0/0` sites named by deleted active callsets, returns those that should be removed:
/// unconditionally every candidate with `AC == 0 && AN == 0`, and any `AC == 0 && AN > 0`
/// candidate no longer named by any remaining active callset.
///
/// # Errors
/// Returns query, import-log, or capsule decoding errors.
pub(crate) async fn prune_named_uncarried(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    named: &BTreeSet<AlleleUid>,
) -> Result<BTreeSet<AlleleUid>, CoreError> {
    let listed = meta.listed_among(named)?;
    if listed.is_empty() {
        return Ok(BTreeSet::new());
    }
    let uncarried = without_carrier(engine, listed)?;
    let (still, complete) = still_named(engine, meta, &uncarried, &BTreeSet::new()).await?;
    let unconfirmed: BTreeSet<AlleleUid> = uncarried
        .into_iter()
        .filter(|uid| !still.contains(uid))
        .collect();
    if complete {
        Ok(unconfirmed)
    } else {
        Ok(split_by_an(engine, &unconfirmed)?.0)
    }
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
        alleles: &BTreeSet<AlleleUid>,
        sites: Vec<CohortVariantSite>,
    ) -> Result<BTreeSet<AlleleUid>, CoreError> {
        let mut gone: BTreeSet<AlleleUid> = if engine.partitions().counts().active_callsets == 0 {
            self.every_listed()?
        } else {
            without_carrier(engine, self.listed_among(alleles)?)?
        };
        gone.extend(without_carrier(
            engine,
            sites.iter().map(|s| s.allele_uid).collect(),
        )?);
        if gone.is_empty() {
            return Ok(gone);
        }
        let mut dropped = self.unlist(&gone)?;
        dropped.extend(sites.into_iter().filter(|s| gone.contains(&s.allele_uid)));
        for lists in [self.site_lists(), self.name_lists()] {
            lists.erase_alleles(engine, &dropped).await?;
        }
        self.scrub_annotations(&gone)?;
        annotation_layer::erase_alleles(&self.annotations_dir(), &gone)?;
        Ok(gone)
    }

    /// Removes those of `candidates` that are listed and that no live callset carries from the site
    /// index only, because a callset that was set aside may have them. Returns their number.
    ///
    /// # Errors
    /// Returns read, storage or decoding errors.
    pub fn unlist_uncarried(
        &mut self,
        engine: &WarptileEngine,
        candidates: &BTreeSet<AlleleUid>,
    ) -> Result<usize, CoreError> {
        let gone = without_carrier(engine, self.listed_among(candidates)?)?;
        Ok(self.unlist(&gone)?.len())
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
                self.samples.remove(subject.0);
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
