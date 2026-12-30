//! Core domain types, universal `AlleleUid`/VRS digests, `VCFv4.5` local-allele algebra,
//! panic-free wire framing, and shared trait boundaries for Warptile.

pub mod allele;
pub mod allele_uid_inline;
pub mod bits;
pub mod c4gh;
pub mod c4gh_primitives;
pub mod consequence;
pub mod crash;
pub mod duo;
mod duo_registry;
pub mod error;
pub mod hash;
pub mod ids;
pub mod modality;
pub mod ploidy;
pub mod popgen;
pub mod records;
pub mod seqcol;
pub mod traits;
pub mod vcf45;
pub mod vrs;
pub mod wire;

pub use allele::{
    AlleleFlags, AllelePayload, AlleleUid, CoordSystemDigest, LocusAnchor, OrientedNodeStep,
    SvClaim, normalize_linear_allele, sha512t24u, sha512t24u_b64url,
};
pub use allele_uid_inline::{
    AlleleUidEncoding, INLINE_ALLELE_TAG, InlineLinearAllele, MAX_INLINE_BASES_PER_SIDE,
};
pub use consequence::{CONSEQUENCE_CLASS_COUNT, ConsequenceClass, ConsequenceSet};
pub use crash::crash_point;
pub use error::CoreError;
pub use hash::{AlleleUidBuildHasher, AlleleUidHashMap, AlleleUidHashSet, AlleleUidHasher};
pub use ids::{
    BILLION_SUBJECT_STRIPES, BlobPackId, ByteLen, ByteOffset, CAPSULES_PER_BLOB_PACK,
    COMMON_PLANE_THRESHOLD, CallsetId, CatalogEpochId, CohortCount, ContigId, FieldId,
    GlobalSubjectId, LocalSubjectId, MAX_STRIPES_PER_SUPERTILE, PackSlot, STRIPE_WIDTH,
    SnapshotSeq, SubjectStripeId, SuperTileId, WINDOW_SIZE_BP, WindowId, WindowOffset,
};
pub use modality::{
    AssayScope, CallsetDomain, LogMicroVaf, ModalitySlot, PartitionKind, PrecedenceOrder,
    VariantClass,
};
pub use ploidy::{
    CallabilityBand, ContigPloidyKind, LogHeteroplasmy, ParIntervals, PloidyException,
    SexKaryotype, assembly_names, expected_ploidy,
};
pub use popgen::{SitePopgenStats, hwe_exact_p, hwe_mid_p, inbreeding_coeff_f};
pub use records::{
    CapsuleDeltaEvent, CapsuleVariantRecord, ExtTagValue, LocusAnSummary, MissingQuality, OneCopy,
    RefBlockAttrs, ReferenceBlockInterval, SpanningDeletionInterval, SubthresholdWitness,
};
pub use traits::{
    AssemblyCapsule, CompressedContigBlock, EnvelopeCryptor, FlaggerState, HaploidQvInterval,
    StorageProfile,
};
pub use vcf45::{GenotypeCall, LocalAlleleProjection, PhaseInfo};
