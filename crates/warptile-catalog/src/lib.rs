//! Atomic CAS MVCC manifest, `.blob` pack manager, inline/Puffin MVCC deletion vectors,
//! stripe-sharded durable `MemWAL`, 5%-threshold single-stripe compactor, and unified
//! [`WarptileEngine`] facade.
//!
//! # Architecture
//!
//! - [`kv`]: `SlateDB`-ready [`CatalogKvStore`] contract with [`ObjectStoreCatalogKv`] (real
//!   `object_store` conditional `PutMode::Create` / `PutMode::Update` CAS across `InMemory` and
//!   `LocalFileSystem`) and [`InMemoryCatalogKv`].
//! - [`manifest`]: immutable numbered [`ManifestSnapshot`] (`MAGIC_MANIFEST_V1`, CRC32-framed
//!   binary + JSON export) and optimistic-concurrency [`ManifestManager`].
//! - [`blob_pack`]: `.blob` containers (`MAGIC_BLOB_PACK_V1`, up to 64 `.warp` capsules per pack)
//!   with [`BlobPackBuilder`], [`BlobPackReader`], and [`BlobPackManager`] (`GetRange` single-IOP
//!   capsule reads).
//! - [`deletion_vectors`]: per-stripe [`StripeMvccVector`] with inline (`< 1 KiB`) and Puffin
//!   (`PFA1`, `>= 1 KiB`) CRC32-framed serialization and exact 5% compaction threshold detection.
//! - [`memwal`]: stripe-sharded durable [`ShardedMemWal`] indexed by `(WindowId, SubjectStripeId)`
//!   with snapshot-isolated views and CRC32-framed segment recovery.
//! - [`compactor`]: single-stripe [`StripeCompactor`] rewriting only the target stripe, purging
//!   tombstoned subjects, and reclassifying Common (`k_stripe >= 512`) vs. Rare (`< 512`) alleles.
//! - [`engine`]: unified [`WarptileEngine`] exposing ingestion, replacement, GDPR shredding,
//!   detached `FieldId` column swaps, allele annotations, single-stripe compaction, and exact
//!   Three-Factor Callability / `ANDNOT` cascade / ploidy / `*` / somatic-isolated queries.

pub mod blob_pack;
mod blob_pack_manager;
pub mod compactor;
pub mod deletion_vectors;
pub mod engine;
mod engine_admin;
mod engine_ops;
pub mod facts;
mod facts_derive;
pub mod frame;
pub mod kv;
mod kv_object_store;
pub mod manifest;
mod manifest_manager;
pub mod memwal;
pub mod model;
pub mod query;
pub mod stripe_state;

pub use blob_pack::{
    BlobPackBuilder, BlobPackDescriptor, BlobPackManager, BlobPackReader, BlobSlotEntry,
    CapsuleLocation, SealedBlobPack,
};
pub use compactor::{
    CompactionDecision, CompactionOptions, PlaneChange, StripeCompactionInput,
    StripeCompactionResult, StripeCompactor,
};
pub use deletion_vectors::{
    COMPACTION_TOMBSTONE_THRESHOLD, EncodedVector, INLINE_VECTOR_LIMIT, StripeMvccVector,
};
pub use engine::{EngineConfig, WarptileEngine};
pub use facts::{
    BandFact, CallFact, Fact, PloidyFact, SlotKind, StarFact, WindowFact, WitnessFact,
    allele_linear_locus, derive_callset_facts, split_by_window,
};
pub use kv::{
    CasStrategy, CatalogKvStore, InMemoryCatalogKv, KvValue, KvVersion, ObjectStoreCatalogKv,
};
pub use manifest::{
    AnnotationTable, CallsetDescriptor, ColumnVersionRef, DetachedColumnDescriptor,
    HeaderTemplateEntry, ManifestManager, ManifestSnapshot, ModalityQcState, QueryPolicy,
    StripeStateRef, SuperTileDescriptor, VectorRef,
};
pub use memwal::{
    CATALOG_WINDOW, CallsetRegistration, MemWalView, RetireReason, ShardedMemWal,
    WINDOW_GLOBAL_STRIPE, WalEntry, WalRecord, WalSegmentRef, WalShardKey,
};
pub use model::{
    AlleleConsequence, CallsetStatus, CallsetSubmission, CarrierCall, ConsequenceSet,
    EngineSummary, IngestReceipt, LocusQuery, LocusQueryResult, PairwiseConcordance,
    PloidyInterval, SomaticHit, WitnessHit,
};
pub use query::{LocusResolution, QueryContext, ResolvedSubject};
pub use stripe_state::{AllelePlane, PlaneEntry, WindowStripeState};
