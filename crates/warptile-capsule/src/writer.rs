//! `.warp` v1 capsule writer.
//!
//! File layout: `64-byte header | metadata section | contig group sections (ascending
//! ContigId) | directory | 32-byte footer`. The directory holds the metadata section
//! locator followed by one [`ContigDirectoryEntry`] per group so readers can seek and
//! decompress a single contig.

use std::collections::BTreeMap;

use warptile_core::wire::WireWriter;
use warptile_core::{ByteLen, ByteOffset, ContigId, CoreError, EnvelopeCryptor, PartitionKind};

use crate::format::{
    CapsuleHeader, CapsuleMode, ContigDirectoryEntry, MODE_FLAG_ENCRYPTED, MODE_FLAG_QUANTIZED,
    MODE_FLAG_SOMATIC, MetadataSection, WarpCapsuleData, WarpFooter, record_contig, wire_u32,
};
use crate::group::{GroupInput, encode_group};
use crate::section::{
    CapsuleMetadata, METADATA_SECTION_ID, SectionCtx, contig_section_id, encode_metadata,
    seal_directory, seal_section,
};
use crate::wire_ext::len_u64;

/// Stateless writer producing immutable `.warp` v1 capsule bytes.
#[derive(Debug, Clone, Copy, Default)]
pub struct WarpCapsuleWriter;

/// Groups every list of `data` by contig (ascending), preserving relative order.
fn group_by_contig(data: &WarpCapsuleData) -> BTreeMap<ContigId, GroupInput<'_>> {
    let mut groups: BTreeMap<ContigId, GroupInput<'_>> = BTreeMap::new();
    for rec in &data.records {
        groups
            .entry(record_contig(rec))
            .or_default()
            .records
            .push(rec);
    }
    for block in &data.ref_blocks {
        groups
            .entry(block.contig)
            .or_default()
            .ref_blocks
            .push(block);
    }
    for span in &data.spanning_deletions {
        groups.entry(span.contig).or_default().spanning.push(span);
    }
    for wit in &data.witnesses {
        groups.entry(wit.contig).or_default().witnesses.push(wit);
    }
    groups
}

const fn mode_flags(data: &WarpCapsuleData, encrypted: bool) -> u8 {
    let mut flags = 0;
    if matches!(data.mode, CapsuleMode::QuantizedBiobank) {
        flags |= MODE_FLAG_QUANTIZED;
    }
    if matches!(data.partition, PartitionKind::SomaticDisjoint) {
        flags |= MODE_FLAG_SOMATIC;
    }
    if encrypted {
        flags |= MODE_FLAG_ENCRYPTED;
    }
    flags
}

impl WarpCapsuleWriter {
    /// Serializes `data` into `.warp` v1 bytes, encrypting every section and the contig directory
    /// when `cryptor` is set.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if counts/offsets exceed wire widths,
    /// [`CoreError::Codec`] on compression failure, or any [`EnvelopeCryptor`] error
    /// (e.g., [`CoreError::CryptoShredded`]).
    pub fn write(
        data: &WarpCapsuleData,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<u8>, CoreError> {
        let groups = group_by_contig(data);
        let encrypted = cryptor.is_some();
        let group_count = wire_u32(groups.len(), "contig group count")?;
        let ctx = SectionCtx {
            callset: data.callset_id,
            subject: data.subject,
            cryptor,
        };
        let header = CapsuleHeader {
            callset_id: data.callset_id,
            subject: data.subject,
            catalog_epoch: data.catalog_epoch,
            modality: data.modality,
            mode_flags: mode_flags(data, encrypted),
            // Omit contig_count from the cleartext header when encrypted so XX (23) vs XY (24)
            // chrY presence is concealed inside the AEAD-authenticated directory envelope.
            contig_count: if encrypted { 0 } else { group_count },
            header_template_sha256: data.header_template_sha256,
        };
        let mut out = WireWriter::new();
        out.write_raw(&header.encode());

        let metadata = CapsuleMetadata {
            mode: data.mode,
            partition: data.partition,
            provenance: data.provenance.clone(),
            spanning_total: len_u64(data.spanning_deletions.len())?,
            witness_total: len_u64(data.witnesses.len())?,
        };
        let sealed = seal_section(ctx, METADATA_SECTION_ID, &encode_metadata(&metadata)?)?;
        let meta_section = MetadataSection {
            offset: ByteOffset(len_u64(out.len())?),
            stored_len: ByteLen(wire_u32(sealed.stored.len(), "metadata length")?),
            raw_len: ByteLen(sealed.raw_len),
            crc32: sealed.crc32,
        };
        out.write_raw(&sealed.stored);

        let mut entries = Vec::with_capacity(groups.len());
        for (contig, input) in &groups {
            let plain = encode_group(input, data.mode)?;
            let sealed = seal_section(ctx, contig_section_id(*contig), &plain)?;
            entries.push(ContigDirectoryEntry {
                contig: *contig,
                record_count: wire_u32(input.records.len(), "group record count")?,
                ref_block_count: wire_u32(input.ref_blocks.len(), "group ref block count")?,
                spanning_count: wire_u32(input.spanning.len(), "group spanning count")?,
                witness_count: wire_u32(input.witnesses.len(), "group witness count")?,
                offset: ByteOffset(len_u64(out.len())?),
                stored_len: ByteLen(wire_u32(sealed.stored.len(), "group stored length")?),
                raw_len: ByteLen(sealed.raw_len),
                crc32: sealed.crc32,
            });
            out.write_raw(&sealed.stored);
        }

        let directory_offset = ByteOffset(len_u64(out.len())?);
        let mut dir = WireWriter::new();
        meta_section.encode_into(&mut dir);
        dir.write_u32(group_count);
        for entry in &entries {
            entry.encode_into(&mut dir);
        }
        let stored_dir = seal_directory(ctx, dir.as_slice())?;
        out.write_raw(&stored_dir);

        let footer = WarpFooter {
            directory_offset,
            directory_len: ByteLen(wire_u32(stored_dir.len(), "directory length")?),
            record_count: wire_u32(data.records.len(), "record count")?,
            ref_block_count: wire_u32(data.ref_blocks.len(), "ref block count")?,
            payload_crc32: out.crc32(),
        };
        out.write_raw(&footer.encode());
        Ok(out.into_bytes())
    }
}
