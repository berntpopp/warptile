//! GDPR crypto-shredding on [`WarptileEngine`]: after [`WarptileEngine::shred_and_scrub_subject`]
//! returns, no object of the store holds the subject's genotypes, capsules, karyotype, or
//! registration metadata. What remains is the marker that the subject was shredded.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    AlleleUid, BlobPackId, CallsetId, CoreError, GlobalSubjectId, ModalitySlot, SubjectStripeId,
    WindowId,
};
use warptile_stripe::DetachedColumn;

use crate::blob_pack::BlobPackDescriptor;
use crate::compactor::CompactionOptions;
use crate::engine::{DATA_PREFIX, WarptileEngine, fetch};
use crate::engine_scrub::{
    ShredScrubReport, can_scrub_stripe_inplace, shred_and_scrub_stripe_inplace,
};
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes};
use crate::manifest::{ColumnVersionRef, ManifestSnapshot};
use crate::memwal::{CATALOG_WINDOW, WalRecord, WalSegmentRef, WalShardKey};
use crate::memwal_segment::{fetch_segments, write_segment};
use crate::model::CallsetStatus;
use crate::partitions::{CatalogPartitions, DirtyPartitions};
use crate::window_summary_carry::Listed;

/// Rewritten objects that the shredding commit swaps in, computed before the commit so that one
/// snapshot switches from "subject present" to "subject erased everywhere".
#[derive(Debug, Clone, Default)]
pub(crate) struct Redactions {
    pub(crate) callsets: Vec<CallsetId>,
    pub(crate) packs: Vec<BlobPackDescriptor>,
    /// Old segment key -> rewritten segment (`None` if no other entry was left).
    pub(crate) segments: BTreeMap<String, Option<WalSegmentRef>>,
    pub(crate) columns: Vec<(
        warptile_core::FieldId,
        warptile_core::SuperTileId,
        ColumnVersionRef,
    )>,
}

impl Redactions {
    /// Applies the rewrites to a snapshot that is about to be committed.
    pub(crate) fn apply(
        &self,
        snapshot: &mut ManifestSnapshot,
        parts: &mut CatalogPartitions,
        dirty: &mut DirtyPartitions,
    ) {
        for desc in &self.packs {
            parts.insert_pack(desc.clone(), dirty);
        }
        for id in &self.callsets {
            if let Some(mut desc) = parts.callsets.get(id) {
                desc.location = None;
                if let Some(sha) = desc.header_template_sha256.take()
                    && let Some(entry) = snapshot.header_templates.get_mut(&sha)
                {
                    entry.ref_count = entry.ref_count.saturating_sub(1);
                    if entry.ref_count == 0 {
                        snapshot.header_templates.remove(&sha);
                    }
                }
                parts.upsert_callset(desc, dirty);
            }
        }
        snapshot.wal_segments = std::mem::take(&mut snapshot.wal_segments)
            .into_iter()
            .filter_map(|seg| match self.segments.get(&seg.object_key) {
                Some(replacement) => replacement.clone(),
                None => Some(seg),
            })
            .collect();
        for (field, tile, version) in &self.columns {
            if let Some(desc) = snapshot.columns.get_mut(field) {
                desc.versions.insert(*tile, version.clone());
            }
        }
    }
}

impl WarptileEngine {
    /// Irreversibly GDPR crypto-shreds `subject` logically:
    /// - destroys `subject`'s KEK in the attached [`warptile_core::EnvelopeCryptor`] (if any),
    /// - scrubs `subject`'s sex karyotype from `subj/` metadata,
    /// - retracts and marks all callsets of `subject` as [`CallsetStatus::Shredded`],
    /// - purges `subject`'s buffered plaintext entries from `ShardedMemWal`, and
    /// - flips `subject`'s tombstone bit in its `StripeMvccVector`.
    ///
    /// The change is durable after the next `flush()`. Stored objects still hold the subject's
    /// bytes until [`Self::shred_and_scrub_subject`] rewrites them.
    ///
    /// Returns `true` if `subject` was newly shredded, `false` if already shredded.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on invalid stripe IDs, cryptor errors, or
    /// [`CoreError::Storage`] while a bulk ingest session is open.
    pub fn shred_subject(&mut self, subject: GlobalSubjectId) -> Result<bool, CoreError> {
        self.ensure_writable()?;
        self.ensure_no_bulk_session()?;
        let stripe = subject.stripe_id()?;
        let local = subject.local_id();
        if let Some(cryptor) = &self.cryptor {
            cryptor.shred_subject(subject)?;
        }
        let newly_shredded = self.staged.shredded_subjects.insert(subject);
        if self.has_catalog_metadata() {
            self.remove_catalog_sample(subject)?;
        }
        self.partitions
            .scrub_karyotype(subject, &mut self.dirty_partitions);

        let cids: Vec<CallsetId> = self.partitions.callsets_of(subject).to_vec();
        for cid in cids {
            if let Some(mut desc) = self.partitions.callsets.get(&cid) {
                desc.status = CallsetStatus::Shredded;
                self.partitions
                    .upsert_callset(desc, &mut self.dirty_partitions);
            }
        }
        self.wal.scrub_subject(subject);

        if let Some(vector) = self.vectors.get_mut(&stripe)
            && vector.is_registered(local)
        {
            self.deactivated.note(vector);
            for m in ModalitySlot::ALL {
                vector.deactivate(local, m);
            }
            vector.tombstone(local);
            self.dirty_vectors.insert(stripe);
            self.dirty_partitions.touched_stripes.insert(stripe);
        }
        if newly_shredded {
            self.wal.append(
                WalShardKey {
                    window: CATALOG_WINDOW,
                    stripe,
                },
                WalRecord::TombstoneSubject {
                    subject,
                    shredded: true,
                },
            );
        }
        Ok(newly_shredded)
    }

    /// Executes [`Self::shred_subject`] and erases the subject from every stored object: `.wtl`
    /// Super-Tiles, `.blob` packs, `.wal` segments, detached columns, and the current catalog
    /// pages are rewritten in one commit, then all superseded objects and catalog pages are
    /// deleted. Snapshots older than the shred can no longer be loaded afterwards.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] without shredding anything if an opaque detached column
    /// covers the subject's stripe group, and otherwise propagates shred, rewrite, commit, or
    /// deletion errors. After an error the subject may still be stored; call this again.
    pub async fn shred_and_scrub_subject(
        &mut self,
        subject: GlobalSubjectId,
    ) -> Result<bool, CoreError> {
        let report = self.shred_and_scrub_subject_detailed(subject).await?;
        Ok(report.newly_shredded)
    }

    /// Like [`Self::shred_and_scrub_subject`], returning `(newly_shredded, pruned_alleles)`.
    ///
    /// # Errors
    /// Same as [`Self::shred_and_scrub_subject`].
    pub async fn shred_and_scrub_subject_with_report(
        &mut self,
        subject: GlobalSubjectId,
    ) -> Result<(bool, Vec<AlleleUid>), CoreError> {
        let report = self.shred_and_scrub_subject_detailed(subject).await?;
        Ok((report.newly_shredded, report.pruned_alleles))
    }

    /// Like [`Self::shred_and_scrub_subject`], returning a full [`ShredScrubReport`].
    ///
    /// # Errors
    /// Same as [`Self::shred_and_scrub_subject`].
    pub async fn shred_and_scrub_subject_detailed(
        &mut self,
        subject: GlobalSubjectId,
    ) -> Result<ShredScrubReport, CoreError> {
        self.shred_and_scrub(subject, None).await
    }

    /// [`Self::shred_and_scrub_subject_detailed`] that also keeps the summaries of the windows, without
    /// evaluating the genotypes of everybody else. `listed` is as in
    /// [`Self::refresh_window_summaries`], before the erasure. This takes one more commit.
    ///
    /// # Errors
    /// Same as [`Self::shred_and_scrub_subject_detailed`].
    pub async fn shred_and_scrub_with_summaries(
        &mut self,
        subject: GlobalSubjectId,
        listed: &(dyn Fn(WindowId) -> Vec<AlleleUid> + Sync),
    ) -> Result<ShredScrubReport, CoreError> {
        self.shred_and_scrub(subject, Some(listed)).await
    }

    async fn shred_and_scrub(
        &mut self,
        subject: GlobalSubjectId,
        listed: Option<Listed<'_>>,
    ) -> Result<ShredScrubReport, CoreError> {
        self.ensure_no_bulk_session()?;
        let stripe = subject.stripe_id()?;
        // Erasure deletes objects without a grace period, so no other writer may be active.
        self.ensure_writer().await?;
        let columns = self.redact_columns(subject, stripe).await?;

        // Capture compacted AND uncompacted WAL windows AND `subject`'s sole-carrier/sole-witness
        // alleles BEFORE `shred_subject()` scrubs WAL entries and tombstones `subject` (A-H1, M1).
        // Restricting to alleles carried or witnessed by `subject` preserves unrelated `0/0`
        // alleles belonging to other subjects in the same window.
        let mut touched_windows: BTreeSet<WindowId> = self
            .stored_windows_of(stripe)
            .into_iter()
            .map(|(w, _)| w)
            .collect();
        touched_windows.extend(self.wal.view().windows_of_stripe(stripe));

        let mut store_wide_gone: Vec<(WindowId, AlleleUid)> = Vec::new();
        if self.has_catalog_metadata() {
            let mut candidates: BTreeSet<AlleleUid> = self.alleles_carried_only_by(subject)?;
            let mut window_records: Vec<(WindowId, crate::allele_pages::CatalogAlleleRecord)> =
                Vec::new();
            for &window in &touched_windows {
                for rec in self.query_catalog_alleles_in_window(window).await? {
                    if crate::facts::allele_linear_locus(&rec.allele_uid).is_some() {
                        window_records.push((window, rec));
                    }
                }
            }
            // Also identify any linear WALP allele where `subject` is the sole witness (no other
            // subject carries or witnesses it), without disturbing unrelated `0/0` alleles.
            let non_carried: Vec<AlleleUid> = window_records
                .iter()
                .filter(|(_, rec)| !candidates.contains(&rec.allele_uid))
                .map(|(_, rec)| rec.allele_uid)
                .collect();
            let live_other = if non_carried.is_empty() {
                std::collections::HashSet::new()
            } else {
                self.alleles_with_live_calls(&non_carried, Some(subject))?
            };
            for (window, rec) in window_records {
                let is_sole_carrier = candidates.remove(&rec.allele_uid);
                if !is_sole_carrier && live_other.contains(&rec.allele_uid) {
                    continue;
                }
                let witnesses = self.query_subthreshold_witnesses(
                    rec.contig,
                    rec.pos_0based,
                    Some(rec.allele_uid),
                )?;
                let has_other_witness = witnesses.iter().any(|w| w.subject != subject);
                if has_other_witness {
                    continue;
                }
                let is_sole_witness = witnesses.iter().any(|w| w.subject == subject);
                if is_sole_carrier || is_sole_witness {
                    store_wide_gone.push((window, rec.allele_uid));
                }
            }
        }

        let newly_shredded = self.shred_subject(subject)?;
        // Stage store-wide WALP removals immediately after `shred_subject()` (which already
        // tombstoned `subject` and scrubbed its WAL entries) so any retry after transient I/O
        // errors during pack/segment redaction still carries the staged WALP removals (M1).
        if !store_wide_gone.is_empty() {
            self.remove_catalog_alleles(store_wide_gone)?;
        }
        if let Some(listed) = listed.filter(|_| can_scrub_stripe_inplace(self, stripe)) {
            // First the summaries lose the person, then the tiles.
            let windows: BTreeSet<WindowId> =
                self.stored_windows_of(stripe).iter().map(|w| w.0).collect();
            let wanted = |window| windows.contains(&window);
            self.refresh_window_summaries_of(&wanted, listed).await?;
        }
        let mut redactions = Redactions {
            callsets: self.partitions.callsets_of(subject).to_vec(),
            columns,
            ..Redactions::default()
        };
        redactions.packs = self.redact_packs(&redactions.callsets).await?;
        redactions.segments = self
            .redact_segments(stripe, |record| record.is_erased_by_shred(subject))
            .await?;

        self.redactions = Some(Box::new(redactions));
        let committed = self.commit_scrubbed_stripe(subject, stripe, listed).await;
        self.redactions = None;
        let pruned_alleles = committed?;

        let gc_deleted_objects = self.purge_unreferenced().await?;
        Ok(ShredScrubReport {
            newly_shredded,
            pruned_alleles,
            gc_deleted_objects,
        })
    }

    async fn commit_scrubbed_stripe(
        &mut self,
        subject: GlobalSubjectId,
        stripe: SubjectStripeId,
        listed: Option<Listed<'_>>,
    ) -> Result<Vec<AlleleUid>, CoreError> {
        if can_scrub_stripe_inplace(self, stripe) {
            return shred_and_scrub_stripe_inplace(self, stripe, subject.local_id(), listed).await;
        }
        if self.vectors.contains_key(&stripe) {
            let _ = self
                .compact_stripe(stripe, CompactionOptions { force: true })
                .await?;
        } else {
            self.flush().await?;
        }
        Ok(Vec::new())
    }

    /// Rewrites the packs still holding capsules of `callsets` with those slots emptied. Encrypted
    /// capsules are erased too: this engine cannot know whether another copy of the key exists.
    pub(crate) async fn redact_packs(
        &mut self,
        callsets: &[CallsetId],
    ) -> Result<Vec<BlobPackDescriptor>, CoreError> {
        let mut by_pack: BTreeMap<BlobPackId, BTreeSet<CallsetId>> = BTreeMap::new();
        for id in callsets {
            if let Some(location) = self.partitions.callsets.get(id).and_then(|c| c.location) {
                by_pack.entry(location.pack).or_default().insert(*id);
            }
        }
        let mut rewritten = Vec::with_capacity(by_pack.len());
        for (pack, erased) in by_pack {
            if let Some(desc) = self.packs.descriptors().get(pack).cloned() {
                rewritten.push(self.packs.rewrite_without(&desc, &erased).await?);
            } else {
                self.partitions.ensure_read()?;
                self.packs.erase_from_open(&erased)?;
            }
        }
        Ok(rewritten)
    }

    /// Rewrites the segments of `stripe` that hold records for which `erased` is true.
    pub(crate) async fn redact_segments(
        &self,
        stripe: SubjectStripeId,
        erased: impl Fn(&WalRecord) -> bool,
    ) -> Result<BTreeMap<String, Option<WalSegmentRef>>, CoreError> {
        let candidates: Vec<WalSegmentRef> = self
            .staged
            .wal_segments
            .iter()
            .filter(|seg| seg.stripes.contains(&stripe))
            .cloned()
            .collect();
        let mut out = BTreeMap::new();
        let loaded = fetch_segments(&self.store, &candidates).await?;
        for (seg, entries) in candidates.into_iter().zip(loaded) {
            let kept: Vec<_> = entries.iter().filter(|e| !erased(&e.record)).collect();
            if kept.len() == entries.len() {
                continue;
            }
            let replacement =
                write_segment(&self.store, DATA_PREFIX, seg.segment_id, None, &kept).await?;
            out.insert(seg.object_key, replacement);
        }
        Ok(out)
    }

    /// Rewrites detached columns of the subject's stripe group without the subject's cells.
    async fn redact_columns(
        &self,
        subject: GlobalSubjectId,
        stripe: SubjectStripeId,
    ) -> Result<
        Vec<(
            warptile_core::FieldId,
            warptile_core::SuperTileId,
            ColumnVersionRef,
        )>,
        CoreError,
    > {
        let local = u32::from(subject.local_id().0);
        let mut out = Vec::new();
        for (&field, desc) in &self.staged.columns {
            for (&tile, version) in &desc.versions {
                if tile.stripe_group != stripe.stripe_group() {
                    continue;
                }
                if !version.raw_passthrough {
                    return Err(CoreError::Storage(format!(
                        "detached column {} ({}) of stripe group {} is an opaque payload that may \
                         hold data of subject {}; replace it before shredding",
                        field.0, desc.name, tile.stripe_group, subject.0
                    )));
                }
                let column =
                    DetachedColumn::decode(&fetch(&self.store, &version.object_key).await?)?;
                let holds_subject = |offset: u32| offset & 0xFFFF == local;
                if column.stripe != stripe || !column.coverage().iter().any(holds_subject) {
                    continue;
                }
                let cells: Vec<_> = column
                    .coverage()
                    .iter()
                    .filter(|&offset| !holds_subject(offset))
                    .filter_map(|offset| column.get(offset).map(|value| (offset, value)))
                    .collect();
                let bytes = DetachedColumn::from_cells(
                    column.field_id,
                    column.kind,
                    column.generation,
                    column.window,
                    column.stripe,
                    &cells,
                )?
                .encode()?;
                let next = version.version.saturating_add(1);
                let object_key = format!(
                    "{DATA_PREFIX}/columns/f{:010}/c{:05}_w{:010}_g{:010}/v{next:010}_{}.wtl.col",
                    field.0,
                    tile.window.contig.0,
                    tile.window.window_idx,
                    tile.stripe_group,
                    fresh_object_uid()?
                );
                let byte_len = len_u64(bytes.len(), "detached column length")?;
                put_create_bytes(&self.store, &object_key, bytes).await?;
                out.push((
                    field,
                    tile,
                    ColumnVersionRef {
                        object_key,
                        version: next,
                        byte_len,
                        raw_passthrough: true,
                    },
                ));
            }
        }
        Ok(out)
    }
}
