//! Immutable `.warp` capsules, header dedup, `WARPENC1` envelopes, assembly projection, and `CapsuleDiffer`.
//!
//! - [`header_store`]: SHA-256 deduplicated `VCF` header templates and provenance diffs.
//! - [`crypto`]: `WARPENC1` 64-KiB segmented `ChaCha20-Poly1305` AEAD envelopes with AAD section
//!   binding, persistent `0600` [`FileEnvelopeKeyring`], and GDPR crypto-shredding.
//! - [`mod@format`], [`writer`], [`reader`]: the seekable `.warp` v1 binary format with
//!   Lossless Clinical and Quantized Biobank modes.
//! - [`assembly`]: `PAF`/`GAF` `cg:Z:` *de novo* assembly capsules.
//! - [`differ`]: streaming, window-clipped `CapsuleDiffer`.

#![forbid(unsafe_code)]

pub mod assembly;
pub mod c4gh_stream;
pub mod chunk;
pub mod cigar;
pub mod crypto;
mod decode_limit;
pub mod differ;
pub mod format;
mod group;
mod group_v2;
mod group_v2_calls;
mod group_v2_lossless;
mod group_v2_quant;
mod group_v2_reads;
pub mod header_store;
mod keyring_disk;
mod keyring_file;
mod keyring_mem;
pub mod kms_keyring;
pub mod kms_provider;
mod merge;
#[cfg(test)]
mod mutation_tests;
pub mod quantize;
mod quantized_phase;
mod quantized_source;
pub mod reader;
mod reads;
pub mod record_codec;
mod section;
mod shared_tags;
mod site_calls;
mod uid_cache;
mod wire_ext;
pub mod writer;

pub use assembly::{PafGafAssemblyCapsule, qv_interval_band, reverse_complement};
pub use c4gh_stream::{C4ghDecryptReader, C4ghEncryptWriter};
pub use chunk::{MAX_CHUNK_ORD, SealedContigChunk, contig_chunk_section_id};
pub use cigar::{
    AlignmentFormat, AssemblyAlignment, CigarOp, parse_alignment_line, parse_cg_cigar,
};
pub use crypto::{
    ChaCha20EnvelopeCryptor, FileEnvelopeKeyring, InMemoryEnvelopeKeyring, MAGIC_KEYRING_V1,
    MAGIC_WARPENC_V1, WARPENC_MAGIC, open_envelope, open_envelope_with_aad, seal_envelope,
    seal_envelope_with_aad,
};
pub use decode_limit::{
    COPY_RATIO, DECODE_FLOOR_BYTES, DECODE_RATIO, FREE_COPY_BYTES, MAX_COPIED_GROUP_BYTES,
    MAX_DECODED_GROUP_BYTES,
};
pub use differ::{
    CapsuleDiffer, MIN_SPANNING_DELETION_BP, canonical_event_key, clip_to_windows,
    linear_spanning_deletion, record_spanning_deletion,
};
pub use format::{
    CapsuleContigData, CapsuleHeader, CapsuleMode, ContigDirectoryEntry, GRAPH_CONTIG,
    MAX_ASSEMBLY_CONTIG_BYTES, MAX_SECTION_BYTES, MODE_FLAG_ENCRYPTED, MODE_FLAG_HEADER_BOUND,
    MODE_FLAG_RAW_SECTIONS, MetadataSection, WarpCapsuleData, WarpFooter, record_contig,
};
pub use group_v2_calls::StoredCall;
pub use header_store::{
    CallsetProvenanceDiff, HeaderLinePatch, HeaderTemplateStore, VcfHeaderTemplate,
    reconstruct_header, split_vcf_header,
};
pub use kms_keyring::{
    CloudKmsSpec, EncryptedStripeKeyring, KmsKekProvider, LocalKmsProvider,
    MAGIC_STRIPE_KEYRING_V1, ReadOnlyStripeKeyring, ShredAuditCertificate,
    stripe_keyring_object_key,
};
pub use quantize::{GT_FLAG_OTHER_ALT, PackedQuality, QuantizedCall};
pub use quantized_phase::CallPhaseSet;
pub use quantized_source::QuantizedSource;
pub use reader::{CapsuleOpenOptions, WarpCapsuleReader};
pub use reads::{CallReads, LARGEST_ROUNDED_DEPTH, ReadCount, ReadShare, StoredReads};
pub use shared_tags::SharedTags;
pub use site_calls::{SiteCall, SiteCallIter, SiteCalls};
pub use uid_cache::{UidCacheStats, reset_thread_uid_cache_stats, thread_uid_cache_stats};
pub use writer::WarpCapsuleWriter;
pub use zeroize::{Zeroize, Zeroizing};
