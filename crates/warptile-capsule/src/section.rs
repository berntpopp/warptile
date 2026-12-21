//! Sealing/opening of individually seekable capsule sections (metadata and contig groups).
//!
//! Every section plaintext is prefixed with `callset_id (u64) | section_id (u32)` so a
//! decrypted section cannot be spliced into another capsule or another contig slot. The
//! prefixed plaintext is Zstd-compressed and, for encrypted capsules, wrapped in a
//! `Crypt4GH`-compatible envelope. CRC32 is computed over the stored bytes.

use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    ByteLen, ByteOffset, CallsetId, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId,
    PartitionKind,
};

use crate::format::{CapsuleMode, MetadataSection, ZSTD_LEVEL, wire_u32};
use crate::header_store::CallsetProvenanceDiff;
use crate::record_codec::{decode_partition, partition_byte};

/// Section identifier of the capsule metadata section.
pub(crate) const METADATA_SECTION_ID: u32 = u32::MAX;
const METADATA_VERSION: u8 = 1;

/// Returns the section identifier of a contig group.
pub(crate) fn contig_section_id(contig: ContigId) -> u32 {
    u32::from(contig.0)
}

/// Encryption context for sealing/opening sections.
#[derive(Clone, Copy)]
pub(crate) struct SectionCtx<'a> {
    pub callset: CallsetId,
    pub subject: GlobalSubjectId,
    pub cryptor: Option<&'a dyn EnvelopeCryptor>,
}

/// Stored section bytes plus their uncompressed length and CRC32.
pub(crate) struct SealedSection {
    pub stored: Vec<u8>,
    pub raw_len: u32,
    pub crc32: u32,
}

/// Prefixes, compresses, and optionally encrypts a section payload.
pub(crate) fn seal_section(
    ctx: SectionCtx<'_>,
    section_id: u32,
    payload: &[u8],
) -> Result<SealedSection, CoreError> {
    let mut w = WireWriter::with_capacity(payload.len().saturating_add(12));
    w.write_u64(ctx.callset.0);
    w.write_u32(section_id);
    w.write_raw(payload);
    let raw_len = wire_u32(w.len(), "section raw length")?;
    let compressed = zstd::bulk::compress(w.as_slice(), ZSTD_LEVEL)
        .map_err(|e| CoreError::Codec(format!("zstd compression failed: {e}")))?;
    let stored = match ctx.cryptor {
        Some(cryptor) => cryptor.encrypt(ctx.subject, &compressed)?,
        None => compressed,
    };
    let crc32 = crc32fast::hash(&stored);
    Ok(SealedSection {
        stored,
        raw_len,
        crc32,
    })
}

/// Verifies, optionally decrypts, decompresses, and strips the prefix of a section.
pub(crate) fn open_section(
    ctx: SectionCtx<'_>,
    encrypted: bool,
    section_id: u32,
    stored: &[u8],
    raw_len: u32,
    crc32: u32,
) -> Result<Vec<u8>, CoreError> {
    verify_crc32(stored, crc32)?;
    let decrypted;
    let compressed = if encrypted {
        let cryptor = ctx.cryptor.ok_or_else(|| {
            CoreError::DecryptionFailed("capsule is encrypted but no cryptor was supplied".into())
        })?;
        decrypted = cryptor.decrypt(ctx.subject, stored)?;
        decrypted.as_slice()
    } else {
        stored
    };
    let capacity = usize::try_from(raw_len).map_err(|_| CoreError::IntegerOverflow {
        context: "section raw length (usize)",
    })?;
    let plain = zstd::bulk::decompress(compressed, capacity)
        .map_err(|e| CoreError::Codec(format!("zstd decompression failed: {e}")))?;
    if plain.len() != capacity {
        return Err(CoreError::Codec(format!(
            "section length mismatch: expected {capacity}, got {}",
            plain.len()
        )));
    }
    let mut cur = WireCursor::new(&plain);
    let callset = cur.read_u64()?;
    let id = cur.read_u32()?;
    if callset != ctx.callset.0 || id != section_id {
        return Err(CoreError::Codec(format!(
            "section binding mismatch: callset {callset}/section {id}, expected {}/{section_id}",
            ctx.callset.0
        )));
    }
    let rest = cur.read_slice(cur.remaining())?;
    Ok(rest.to_vec())
}

/// Capsule-level metadata stored in the metadata section.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CapsuleMetadata {
    pub mode: CapsuleMode,
    pub partition: PartitionKind,
    pub provenance: CallsetProvenanceDiff,
    pub spanning_total: u64,
    pub witness_total: u64,
}

/// Encodes the metadata section plaintext.
pub(crate) fn encode_metadata(meta: &CapsuleMetadata) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_u8(METADATA_VERSION);
    w.write_u8(match meta.mode {
        CapsuleMode::LosslessClinical => 0,
        CapsuleMode::QuantizedBiobank => 1,
    });
    w.write_u8(partition_byte(meta.partition));
    meta.provenance.wire_encode_into(&mut w)?;
    w.write_varint_u64(meta.spanning_total);
    w.write_varint_u64(meta.witness_total);
    Ok(w.into_bytes())
}

/// Decodes the metadata section plaintext.
pub(crate) fn decode_metadata(bytes: &[u8]) -> Result<CapsuleMetadata, CoreError> {
    let mut cur = WireCursor::new(bytes);
    if cur.read_u8()? != METADATA_VERSION {
        return Err(CoreError::Codec(
            "unsupported capsule metadata version".to_owned(),
        ));
    }
    let mode = match cur.read_u8()? {
        0 => CapsuleMode::LosslessClinical,
        1 => CapsuleMode::QuantizedBiobank,
        other => return Err(CoreError::Codec(format!("invalid capsule mode {other}"))),
    };
    let partition = decode_partition(cur.read_u8()?)?;
    let provenance = CallsetProvenanceDiff::wire_decode_from(&mut cur)?;
    let spanning_total = cur.read_varint_u64()?;
    let witness_total = cur.read_varint_u64()?;
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes in capsule metadata".to_owned(),
        ));
    }
    Ok(CapsuleMetadata {
        mode,
        partition,
        provenance,
        spanning_total,
        witness_total,
    })
}

impl MetadataSection {
    pub(crate) fn encode_into(&self, w: &mut WireWriter) {
        w.write_u64(self.offset.0);
        w.write_u32(self.stored_len.0);
        w.write_u32(self.raw_len.0);
        w.write_u32(self.crc32);
    }

    pub(crate) fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        Ok(Self {
            offset: ByteOffset(cur.read_u64()?),
            stored_len: ByteLen(cur.read_u32()?),
            raw_len: ByteLen(cur.read_u32()?),
            crc32: cur.read_u32()?,
        })
    }
}
