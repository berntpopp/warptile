//! Reading stored callsets from their capsules, whether they are current or not.

use std::collections::{BTreeSet, HashSet};
use std::sync::{Arc, Once};

use bytes::Bytes;
use rayon::prelude::*;
use tracing::warn;
use warptile_capsule::{CapsuleOpenOptions, SiteCalls, WarpCapsuleReader};
use warptile_catalog::{ChangeReceipt, PlannedChange, WarptileEngine};
use warptile_core::{
    AlleleFlags, AlleleUid, CallsetId, CapsuleVariantRecord, CoreError, EnvelopeCryptor,
};
use warptile_io::{CohortVariantSite, ListedPositions, SiteList, StoredCallset};

use crate::site_lists::SiteLists;
use crate::store_meta::StoreMeta;
use crate::store_meta_bin::{extract_cohort_site, record_is_indexable, sort_and_dedup_sites};

/// Capsules that are open and decoded at a time.
pub const CAPSULES_AT_ONCE: usize = 16;

/// Size of the facts that wait for one commit. A commit rewrites all tiles of the persons' stripe,
/// so fewer commits are faster.
const MAX_WAITING_BYTES: usize = 400 << 20;

/// Opens the capsules of a store. The site list of a bulk load is read once for all its callsets.
pub struct CapsuleSource<'e> {
    engine: &'e WarptileEngine,
    lists: SiteLists,
    listed: Option<(u64, Arc<ListedPositions>)>,
    options: CapsuleOpenOptions,
}

impl<'e> CapsuleSource<'e> {
    pub fn new(engine: &'e WarptileEngine, meta: &StoreMeta) -> Self {
        Self {
            engine,
            lists: meta.site_lists(),
            listed: None,
            options: CapsuleOpenOptions::default(),
        }
    }

    /// Leaves out the `INFO` and `FORMAT` fields that no count depends on.
    #[must_use]
    pub const fn genotypes_only(mut self) -> Self {
        self.options.skip_ext_tags = true;
        self
    }

    /// Reads the capsule of `callset`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for a callset that the store does not know or whose genotypes
    /// it does not have, and read and decoding errors.
    pub async fn open(&mut self, callset: CallsetId) -> Result<OpenCapsule<'e>, CoreError> {
        let desc = self.engine.callset(callset);
        let desc = desc.ok_or_else(|| CoreError::NotFound(format!("callset {}", callset.0)))?;
        if desc.location.is_none() {
            return Err(CoreError::NotFound(format!(
                "genotypes of callset {}: {}",
                callset.0,
                if self.engine.storage_profile().is_locus_only() {
                    "a store with this profile has them only in its tables, for current callsets"
                } else {
                    "they were erased"
                }
            )));
        }
        let bytes = self.engine.read_callset_capsule(callset).await?;
        let cryptor = self.engine.cryptor().map(|c| &**c);
        let reader = WarpCapsuleReader::open_with(&bytes, cryptor, self.options)?;
        let mut listed = None;
        if let Some(id) = reader.site_calls().map(SiteCalls::list_id) {
            let known = self.listed.take().filter(|(known, _)| *known == id);
            let positions = if let Some((_, positions)) = known {
                positions
            } else {
                let list = self.lists.read(id)?;
                Arc::new(ListedPositions::of(&SiteList::open(&list)?)?)
            };
            self.listed = Some((id, Arc::clone(&positions)));
            listed = Some(positions);
        }
        drop(reader);
        Ok(OpenCapsule {
            bytes,
            cryptor,
            listed,
            options: self.options,
        })
    }

    /// Hands the open capsule of `callset` to `read`.
    ///
    /// # Errors
    /// Returns the errors of [`Self::open`] and of `read`.
    pub async fn with<T>(
        &mut self,
        callset: CallsetId,
        read: impl FnOnce(&StoredCallset<'_>) -> Result<T, CoreError>,
    ) -> Result<T, CoreError> {
        read(&self.open(callset).await?.read()?)
    }

    /// Hands each of the open capsules of `callsets` to `read`, several at a time. All of them are in
    /// memory together, so pass few, see [`CAPSULES_AT_ONCE`].
    ///
    /// # Errors
    /// Returns the errors of [`Self::open`] and of `read`.
    pub async fn with_each<T: Send>(
        &mut self,
        callsets: &[CallsetId],
        read: impl Fn(&StoredCallset<'_>) -> Result<T, CoreError> + Sync,
    ) -> Result<Vec<T>, CoreError> {
        let mut open = Vec::with_capacity(callsets.len());
        for &callset in callsets {
            open.push(self.open(callset).await?);
        }
        open.par_iter()
            .map(|capsule| read(&capsule.read()?))
            .collect()
    }
}

/// Reads the stored callsets `targets`, which are to become current, and adds the alleles that they
/// name to `sites`. `each` gets every one of them. Returns the changes of the first callsets, as many
/// as memory allows, which [`use_callsets`] then need not read again.
///
/// # Errors
/// Returns read and decoding errors and those of [`WarptileEngine::plan_use`].
pub async fn read_targets(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    targets: &[CallsetId],
    sites: &mut CarriedSites,
    mut each: impl FnMut(&StoredCallsetKind),
) -> Result<Vec<PlannedChange>, CoreError> {
    let kinds = meta.contigs.ploidy_kind_map();
    let mut capsules = CapsuleSource::new(engine, meta).genotypes_only();
    let (mut planned, mut bytes, mut fits) = (Vec::new(), 0_usize, true);
    for ids in targets.chunks(CAPSULES_AT_ONCE) {
        let read = |stored: &StoredCallset<'_>| {
            let submission = stored.submission(&kinds)?;
            let mut named = CarriedSites::default();
            named.add(&submission.records, true);
            let kind = StoredCallsetKind {
                callset: submission.callset_id,
                is_rounded: stored.is_quantized(),
                site_list: stored.site_list(),
            };
            Ok((kind, named, engine.plan_use(submission)?))
        };
        for (kind, named, change) in capsules.with_each(ids, read).await? {
            each(&kind);
            sites.merge(named);
            let change = with_beside(engine, meta, change).await?;
            bytes = bytes.saturating_add(change.bytes());
            fits &= bytes <= MAX_WAITING_BYTES;
            if fits {
                planned.push(change);
            }
        }
    }
    Ok(planned)
}

/// `change` with the content of the current callsets that share the slot, such as the SNV callset
/// beside one of `--modality sv-rd`.
///
/// # Errors
/// Returns the errors of [`WarptileEngine::callsets_beside`], and read and decoding errors.
pub async fn with_beside(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    change: PlannedChange,
) -> Result<PlannedChange, CoreError> {
    static ROUNDED: Once = Once::new();
    let ids = engine.callsets_beside(change.stored_callset())?;
    if ids.is_empty() {
        return Ok(change);
    }
    let ids: Vec<CallsetId> = ids.into_iter().collect();
    let kinds = meta.contigs.ploidy_kind_map();
    let mut capsules = CapsuleSource::new(engine, meta).genotypes_only();
    let read = |stored: &StoredCallset<'_>| {
        if stored.is_quantized() {
            ROUNDED.call_once(|| {
                warn!(
                    "callsets of other --modality values of the same person were stored with \
                     rounded values, which now apply to them: GQ is that of its step and DP at \
                     most 255; genotypes and counts do not change"
                );
            });
        }
        stored.submission(&kinds)
    };
    let contents = capsules.with_each(&ids, read).await?;
    engine.with_beside(change, &contents)
}

/// The change that deletes the current callset `id`, or sets it aside if `keep`, while others in its
/// slot stay current; `None` if there are no others.
///
/// # Errors
/// Returns the errors of [`with_beside`] and [`WarptileEngine::plan_retire`].
pub async fn plan_retire(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    id: CallsetId,
    keep: bool,
) -> Result<Option<PlannedChange>, CoreError> {
    if engine.callsets_beside(id)?.is_empty() {
        return Ok(None);
    }
    let change = engine.plan_retire(id, keep)?;
    with_beside(engine, meta, change).await.map(Some)
}

/// What [`read_targets`] tells about a callset besides its genotypes.
#[derive(Debug, Clone, Copy)]
pub struct StoredCallsetKind {
    pub callset: CallsetId,
    /// Whether its qualities and depths are rounded.
    pub is_rounded: bool,
    /// List with the alleles of its bulk load that it does not name itself.
    pub site_list: Option<u64>,
}

/// Makes the stored callsets `targets` the current ones, in as few commits as memory allows. Each
/// person changes atomically. `planned` are the changes of the first ones, from [`read_targets`].
///
/// # Errors
/// Returns read and decoding errors and those of [`WarptileEngine::change_callsets`]; persons before
/// that may have been changed.
pub async fn use_callsets(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    targets: &[CallsetId],
    planned: Vec<PlannedChange>,
) -> Result<Vec<ChangeReceipt>, CoreError> {
    let kinds = meta.contigs.ploidy_kind_map();
    let mut batch = ChangeBatch::default();
    let rest = targets.get(planned.len()..).unwrap_or_default();
    for change in planned {
        batch.push(engine, change).await?;
    }
    for ids in rest.chunks(CAPSULES_AT_ONCE) {
        let mut capsules = CapsuleSource::new(engine, meta).genotypes_only();
        let planned = capsules
            .with_each(ids, |stored| engine.plan_use(stored.submission(&kinds)?))
            .await?;
        for change in planned {
            let change = with_beside(engine, meta, change).await?;
            batch.push(engine, change).await?;
        }
    }
    batch.finish(engine).await
}

/// Collects changes of current callsets up to the memory that a commit may take.
#[derive(Debug, Default)]
pub struct ChangeBatch {
    waiting: Vec<PlannedChange>,
    bytes: usize,
    done: Vec<ChangeReceipt>,
}

impl ChangeBatch {
    /// Adds `change`, and applies those before it if there would be too many.
    ///
    /// # Errors
    /// Returns the errors of [`WarptileEngine::change_callsets`].
    pub async fn push(
        &mut self,
        engine: &mut WarptileEngine,
        change: PlannedChange,
    ) -> Result<(), CoreError> {
        let bytes = change.bytes();
        if self.bytes.saturating_add(bytes) > MAX_WAITING_BYTES {
            self.apply(engine).await?;
        }
        self.bytes = self.bytes.saturating_add(bytes);
        self.waiting.push(change);
        Ok(())
    }

    async fn apply(&mut self, engine: &mut WarptileEngine) -> Result<(), CoreError> {
        self.bytes = 0;
        let changes = std::mem::take(&mut self.waiting);
        if !changes.is_empty() {
            self.done.extend(engine.change_callsets(changes).await?);
        }
        Ok(())
    }

    /// Applies the rest. Returns what became of all changes, in their order.
    ///
    /// # Errors
    /// Returns the errors of [`WarptileEngine::change_callsets`].
    pub async fn finish(
        mut self,
        engine: &mut WarptileEngine,
    ) -> Result<Vec<ChangeReceipt>, CoreError> {
        self.apply(engine).await?;
        Ok(self.done)
    }
}

/// Bytes of a capsule and what is needed to decode them.
pub struct OpenCapsule<'e> {
    bytes: Bytes,
    cryptor: Option<&'e dyn EnvelopeCryptor>,
    listed: Option<Arc<ListedPositions>>,
    options: CapsuleOpenOptions,
}

impl OpenCapsule<'_> {
    /// Access to the genotypes.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn read(&self) -> Result<StoredCallset<'_>, CoreError> {
        let reader = WarpCapsuleReader::open_with(&self.bytes, self.cryptor, self.options)?;
        StoredCallset::new(reader, self.listed.as_deref())
    }
}

/// Distinct alleles of several callsets.
#[derive(Debug, Default)]
pub struct CarriedSites {
    seen: HashSet<AlleleUid>,
    sites: Vec<CohortVariantSite>,
}

impl CarriedSites {
    /// Adds the alleles that `stored` carries.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn collect(&mut self, stored: &StoredCallset<'_>) -> Result<(), CoreError> {
        for contig in stored.reader().list_contigs() {
            self.add(&stored.reader().read_contig(contig)?.records, false);
        }
        Ok(())
    }

    /// Adds every allele that the capsule names, carried or not. Returns the site list that has the
    /// others of a bulk load.
    ///
    /// # Errors
    /// Returns decoding errors, or that of [`StoredCallset::contig`].
    pub fn collect_listed(&mut self, stored: &StoredCallset<'_>) -> Result<Option<u64>, CoreError> {
        for contig in stored.reader().list_contigs() {
            self.add(&stored.contig(contig)?.records, true);
        }
        Ok(stored.site_list())
    }

    /// Adds the alleles of `other`.
    pub fn merge(&mut self, other: Self) {
        self.extend(other.sites);
    }

    /// Adds `sites`.
    pub fn extend(&mut self, sites: Vec<CohortVariantSite>) {
        for site in sites {
            if self.seen.insert(site.allele_uid) {
                self.sites.push(site);
            }
        }
    }

    fn add(&mut self, records: &[CapsuleVariantRecord], uncarried: bool) {
        for record in records {
            let named = record_is_indexable(record)
                || (uncarried
                    && !record.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
                    && !record.is_reference_site());
            if named
                && self.seen.insert(record.allele_uid)
                && let Some(site) = extract_cohort_site(record)
            {
                self.sites.push(site);
            }
        }
    }

    /// The identifiers of all alleles.
    #[must_use]
    pub fn alleles(&self) -> BTreeSet<AlleleUid> {
        self.sites.iter().map(|s| s.allele_uid).collect()
    }

    /// The sites in the order of the site index.
    #[must_use]
    pub fn into_sorted(self) -> Vec<CohortVariantSite> {
        let mut sites = self.sites;
        sort_and_dedup_sites(&mut sites);
        sites
    }
}
