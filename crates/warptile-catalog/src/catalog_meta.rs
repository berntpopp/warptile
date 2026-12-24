//! Catalog-global settings (ploidy kinds, `PAR`, query policy, assay scopes, site QC, storage
//! profile) logged through `MemWAL`, so a crash before `flush()` keeps them together with the
//! callsets that were ingested under them.

use serde::{Deserialize, Serialize};
use warptile_core::{
    AssayScope, ContigId, ContigPloidyKind, CoreError, ModalitySlot, ParIntervals, StorageProfile,
    WindowId,
};

use crate::engine::WarptileEngine;
use crate::manifest::{ManifestSnapshot, ModalityQcState, QueryPolicy};
use crate::memwal::{CATALOG_WINDOW, WINDOW_GLOBAL_STRIPE, WalRecord, WalShardKey};

/// One change of a catalog-global setting.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum CatalogMetaChange {
    /// Ploidy classification of a contig.
    ContigKind {
        /// Contig.
        contig: ContigId,
        /// Ploidy kind.
        kind: ContigPloidyKind,
    },
    /// Pseudoautosomal regions.
    Par(ParIntervals),
    /// Coordinate system and its pseudoautosomal regions.
    CoordSystem {
        /// Descriptor.
        name: String,
        /// Pseudoautosomal regions.
        par: ParIntervals,
    },
    /// Locus query policy.
    Policy(QueryPolicy),
    /// Static assay scope of a modality.
    AssayScope {
        /// Modality.
        modality: ModalitySlot,
        /// Scope.
        scope: AssayScope,
    },
    /// Mappability and site QC of `(window, modality)`.
    SiteQc {
        /// Window.
        window: WindowId,
        /// Modality.
        modality: ModalitySlot,
        /// QC state.
        qc: ModalityQcState,
    },
    /// Storage fidelity profile.
    Profile(StorageProfile),
}

impl CatalogMetaChange {
    /// Applies the change, returning `true` if `snapshot` was modified.
    pub(crate) fn apply(&self, snapshot: &mut ManifestSnapshot) -> bool {
        fn set<T: PartialEq + Clone>(slot: &mut T, value: &T) -> bool {
            let changed = slot != value;
            if changed {
                slot.clone_from(value);
            }
            changed
        }
        match self {
            Self::ContigKind { contig, kind } => {
                snapshot.contig_kinds.insert(*contig, *kind) != Some(*kind)
            }
            Self::Par(par) => set(&mut snapshot.par, par),
            Self::CoordSystem { name, par } => {
                let renamed = set(&mut snapshot.coord_system, name);
                set(&mut snapshot.par, par) || renamed
            }
            Self::Policy(policy) => set(&mut snapshot.policy, policy),
            Self::AssayScope { modality, scope } => {
                snapshot
                    .assay_scopes
                    .insert(*modality, scope.clone())
                    .as_ref()
                    != Some(scope)
            }
            Self::SiteQc {
                window,
                modality,
                qc,
            } => {
                snapshot
                    .qc_states
                    .insert((*window, *modality), qc.clone())
                    .as_ref()
                    != Some(qc)
            }
            Self::Profile(profile) => set(&mut snapshot.storage_profile, profile),
        }
    }
}

fn is_same_assembly(a: &str, b: &str) -> bool {
    let names = warptile_core::assembly_names(a);
    !names.is_empty() && names == warptile_core::assembly_names(b)
}

impl WarptileEngine {
    fn change_catalog_meta(&mut self, change: CatalogMetaChange) {
        if change.apply(&mut self.staged) {
            self.wal.append(
                WalShardKey {
                    window: CATALOG_WINDOW,
                    stripe: WINDOW_GLOBAL_STRIPE,
                },
                WalRecord::CatalogMeta(change),
            );
        }
    }

    /// Registers the ploidy classification (`Autosome`, `ChrX`, `ChrY`, `Mitochondrial`) of a contig.
    ///
    /// Like every setter below, the change becomes durable with the next durable ingest or
    /// `flush()`.
    pub fn set_contig_ploidy_kind(&mut self, contig: ContigId, kind: ContigPloidyKind) {
        self.change_catalog_meta(CatalogMetaChange::ContigKind { contig, kind });
    }

    /// Replaces the pseudoautosomal region (`PAR`) definitions.
    pub fn set_par_intervals(&mut self, par: ParIntervals) {
        self.change_catalog_meta(CatalogMetaChange::Par(par));
    }

    /// Pseudoautosomal regions of the store.
    #[must_use]
    pub const fn par_intervals(&self) -> &ParIntervals {
        &self.staged.par
    }

    /// Descriptor of the store's coordinate system, `None` while it is not recorded.
    #[must_use]
    pub fn coord_system(&self) -> Option<&str> {
        Some(self.staged.coord_system.as_str()).filter(|name| !name.is_empty())
    }

    /// Records the coordinate system of all alleles in the store and takes over its
    /// pseudoautosomal regions. An assembly this crate does not know has none, unless they were set
    /// with [`Self::set_par_intervals`] before. A store that has the same assembly under another
    /// [name](warptile_core::assembly_names) keeps that name, which its allele identifiers contain.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the store already has another coordinate system: alleles of
    /// two assemblies cannot be compared.
    pub fn set_coord_system(&mut self, descriptor: &str) -> Result<(), CoreError> {
        if descriptor.is_empty() {
            return Err(CoreError::Codec("empty coordinate system name".to_owned()));
        }
        match self.coord_system() {
            Some(current) if current == descriptor => return Ok(()),
            Some(current) if is_same_assembly(current, descriptor) => return Ok(()),
            Some(current) => {
                return Err(CoreError::Codec(format!(
                    "the store uses coordinate system {current}; data of {descriptor} needs a store \
                     of its own"
                )));
            }
            None => {}
        }
        let par = if self.staged.par == ParIntervals::grch38() {
            ParIntervals::of_assembly(descriptor).unwrap_or_default()
        } else {
            self.staged.par.clone()
        };
        self.change_catalog_meta(CatalogMetaChange::CoordSystem {
            name: descriptor.to_owned(),
            par,
        });
        Ok(())
    }

    /// Updates the locus query policy (`min_ref_band`, `min_dp`).
    pub fn set_query_policy(&mut self, policy: QueryPolicy) {
        self.change_catalog_meta(CatalogMetaChange::Policy(policy));
    }

    /// Sets the static genomic [`AssayScope`] of `modality`.
    pub fn set_assay_scope(&mut self, modality: ModalitySlot, scope: AssayScope) {
        self.change_catalog_meta(CatalogMetaChange::AssayScope { modality, scope });
    }

    /// Sets mappability, site QC, and targeted resolution pass state for `(window, modality)`.
    pub fn set_modality_site_qc(
        &mut self,
        window: WindowId,
        modality: ModalitySlot,
        qc: ModalityQcState,
    ) {
        self.change_catalog_meta(CatalogMetaChange::SiteQc {
            window,
            modality,
            qc,
        });
    }

    /// Updates the catalog's [`StorageProfile`].
    pub fn set_storage_profile(&mut self, profile: StorageProfile) {
        self.change_catalog_meta(CatalogMetaChange::Profile(profile));
    }
}
