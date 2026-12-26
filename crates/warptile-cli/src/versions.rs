//! Reading stored callsets from their capsules, whether they are current or not.

use std::collections::{BTreeSet, HashSet};
use std::sync::Arc;

use bytes::Bytes;
use warptile_capsule::{CapsuleContigData, CapsuleOpenOptions, SiteCalls, WarpCapsuleReader};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleFlags, AlleleUid, CallsetId, CoreError, EnvelopeCryptor};
use warptile_io::{CohortVariantSite, ListedPositions, SiteList, StoredCallset};

use crate::site_lists::SiteLists;
use crate::store_meta::StoreMeta;
use crate::store_meta_bin::{extract_cohort_site, record_is_indexable, sort_and_dedup_sites};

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
            self.add(&stored.reader().read_contig(contig)?, false);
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
            self.add(&stored.contig(contig)?, true);
        }
        Ok(stored.site_list())
    }

    /// Adds `sites`.
    pub fn extend(&mut self, sites: Vec<CohortVariantSite>) {
        for site in sites {
            if self.seen.insert(site.allele_uid) {
                self.sites.push(site);
            }
        }
    }

    fn add(&mut self, data: &CapsuleContigData, uncarried: bool) {
        for record in &data.records {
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
