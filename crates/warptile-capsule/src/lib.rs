//! Immutable `.warp` capsules, header dedup, `Crypt4GH` envelopes, assembly projection, and `CapsuleDiffer`.
//!
//! - [`header_store`]: SHA-256 deduplicated `VCF` header templates and provenance diffs.
//! - [`crypto`]: `Crypt4GH`-compatible 64-KiB segmented `ChaCha20-Poly1305` envelopes with
//!   GDPR crypto-shredding.
//! - [`mod@format`], [`writer`], [`reader`]: the seekable `.warp` v1 binary format with
//!   Lossless Clinical and Quantized Biobank modes.
//! - [`assembly`]: `PAF`/`GAF` `cg:Z:` *de novo* assembly capsules.
//! - [`differ`]: streaming, window-clipped `CapsuleDiffer`.

#![forbid(unsafe_code)]

pub mod assembly;
pub mod cigar;
pub mod crypto;
pub mod differ;
pub mod format;
mod group;
pub mod header_store;
pub mod quantize;
pub mod reader;
pub mod record_codec;
mod section;
mod wire_ext;
pub mod writer;

pub use assembly::{PafGafAssemblyCapsule, qv_interval_band};
pub use cigar::{
    AlignmentFormat, AssemblyAlignment, CigarOp, parse_alignment_line, parse_cg_cigar,
};
pub use crypto::{ChaCha20EnvelopeCryptor, InMemoryEnvelopeKeyring, open_envelope, seal_envelope};
pub use differ::{CapsuleDiffer, canonical_event_key, clip_to_windows};
pub use format::{
    CapsuleContigData, CapsuleHeader, CapsuleMode, ContigDirectoryEntry, GRAPH_CONTIG,
    MetadataSection, WarpCapsuleData, WarpFooter, record_contig,
};
pub use header_store::{
    CallsetProvenanceDiff, HeaderLinePatch, HeaderTemplateStore, VcfHeaderTemplate,
    reconstruct_header, split_vcf_header,
};
pub use quantize::{PackedQuality, QuantizedCall};
pub use reader::WarpCapsuleReader;
pub use writer::WarpCapsuleWriter;
