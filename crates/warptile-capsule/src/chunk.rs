//! Native multi-chunk contig sealing and zero-recompression `.warp` capsule stitching.
//!
//! Streaming ingest pipelines can seal per-contig batches once via
//! [`crate::WarpCapsuleWriter::seal_chunks_from_data`] and later stitch those pre-sealed
//! [`SealedContigChunk`]s into a valid `.warp` v1 capsule via
//! [`crate::WarpCapsuleWriter::stitch_chunks`] with zero decompression, zero recompression,
//! and zero re-encryption.

use std::collections::BTreeMap;
use std::ops::Range;

use warptile_core::wire::WireWriter;
use warptile_core::{
    ByteLen, ByteOffset, CapsuleVariantRecord, ContigId, CoreError, EnvelopeCryptor, PartitionKind,
};

use crate::decode_limit::fits_default_limits;
use crate::format::{
    CapsuleHeader, CapsuleMode, ContigDirectoryEntry, MAX_SECTION_BYTES, MODE_FLAG_ENCRYPTED,
    MODE_FLAG_HEADER_BOUND, MODE_FLAG_QUANTIZED, MODE_FLAG_RAW_SECTIONS, MODE_FLAG_SOMATIC,
    MetadataSection, WarpCapsuleData, WarpFooter, ZSTD_LEVEL, record_contig, to_usize,
    validate_raw_and_encrypted, wire_u32,
};
use crate::group::{GroupInput, encode_group, encode_group_v1};
use crate::section::{
    CapsuleMetadata, METADATA_SECTION_ID, SECTION_PREFIX_LEN, SectionCtx, encode_metadata,
    seal_directory, seal_section,
};
use crate::shared_tags::SharedTags;
use crate::wire_ext::len_u64;

/// Maximum valid chunk ordinal per contig (`65_534`, i.e., strictly `< 65_535`).
///
/// Bounding `chunk_ord < 65_535` guarantees every `(contig, chunk_ord)` maps to a unique
/// `u32` section identifier (and AEAD AAD) that never collides with
/// `DIRECTORY_SECTION_ID` (`u32::MAX - 1`) or `METADATA_SECTION_ID` (`u32::MAX`).
pub const MAX_CHUNK_ORD: u16 = u16::MAX - 1;

/// Computes the deterministic `u32` section identifier for `(contig, chunk_ord)`.
///
/// - `chunk_ord == 0` yields `u32::from(contig.0)` (100% backward compatible with
///   single-chunk `.warp` v1 capsules).
/// - `chunk_ord > 0` yields `(u32::from(chunk_ord) << 16) | u32::from(contig.0)`.
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] if `chunk_ord >= 65_535` (exceeds [`MAX_CHUNK_ORD`]).
pub fn contig_chunk_section_id(contig: ContigId, chunk_ord: u16) -> Result<u32, CoreError> {
    if chunk_ord > MAX_CHUNK_ORD {
        return Err(CoreError::IntegerOverflow {
            context: "contig chunk ordinal (must be < 65535)",
        });
    }
    if chunk_ord == 0 {
        Ok(u32::from(contig.0))
    } else {
        Ok((u32::from(chunk_ord) << 16) | u32::from(contig.0))
    }
}

/// One pre-sealed contig chunk ready for zero-recompression `.warp` capsule stitching.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SealedContigChunk {
    /// Contig identifier of the chunk.
    pub contig: ContigId,
    /// Zero-based sequential chunk ordinal within `contig` (`0..=MAX_CHUNK_ORD`).
    pub chunk_ord: u16,
    /// Number of variant records encoded in this chunk.
    pub record_count: u32,
    /// Number of reference block intervals encoded in this chunk.
    pub ref_block_count: u32,
    /// Number of spanning deletion intervals encoded in this chunk.
    pub spanning_count: u32,
    /// Number of sub-threshold witnesses encoded in this chunk.
    pub witness_count: u32,
    /// Uncompressed section length (including the 12-byte `callset_id || section_id` prefix).
    pub raw_len: u32,
    /// IEEE CRC32 of `stored`.
    pub crc32: u32,
    /// Stored section bytes (raw prefixed payload, Zstd frame, or `WARPENC1` AEAD envelope).
    pub stored: Vec<u8>,
}

impl SealedContigChunk {
    /// Number of records and intervals.
    pub(crate) fn items(&self) -> usize {
        let counts = [
            self.record_count,
            self.ref_block_count,
            self.spanning_count,
            self.witness_count,
        ];
        let counts = counts.map(|n| usize::try_from(n).unwrap_or(usize::MAX));
        counts.into_iter().fold(0, usize::saturating_add)
    }
}

/// Groups `records`, which are some of `data`, by contig (ascending) with their `shared` tags if
/// there are any, preserving relative order. The other lists of `data` are added `with_rest`.
fn group_part<'a>(
    data: &'a WarpCapsuleData,
    records: &'a [CapsuleVariantRecord],
    shared: &[Option<SharedTags<'a>>],
    with_rest: bool,
) -> BTreeMap<ContigId, GroupInput<'a>> {
    let mut groups: BTreeMap<ContigId, GroupInput<'a>> = BTreeMap::new();
    let mut shared = shared.iter();
    for rec in records {
        let group = groups.entry(record_contig(rec)).or_default();
        group.records.push(rec);
        group.shared.extend(shared.next().copied());
    }
    if !with_rest {
        return groups;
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

/// Computes the `.warp` header `mode_flags` byte for `data`, `encrypted`, and `raw_sections`.
pub(crate) const fn mode_flags(data: &WarpCapsuleData, encrypted: bool, raw_sections: bool) -> u8 {
    let mut flags = 0;
    if matches!(data.mode, CapsuleMode::QuantizedBiobank) {
        flags |= MODE_FLAG_QUANTIZED;
    }
    if matches!(data.partition, PartitionKind::SomaticDisjoint) {
        flags |= MODE_FLAG_SOMATIC;
    }
    if encrypted {
        flags |= MODE_FLAG_ENCRYPTED | MODE_FLAG_HEADER_BOUND;
    }
    if raw_sections {
        flags |= MODE_FLAG_RAW_SECTIONS;
    }
    flags
}

/// Groups `data` by contig, encodes each group in `data.mode`, and seals it once into a
/// [`SealedContigChunk`], advancing `next_chunk_ord` per emitted contig on success.
pub(crate) fn seal_chunks_from_data(
    data: &WarpCapsuleData,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
    next_chunk_ord: &mut BTreeMap<ContigId, u16>,
) -> Result<Vec<SealedContigChunk>, CoreError> {
    let how = Sealing {
        raw_sections,
        ..Sealing::default()
    };
    seal_chunks_with(data, cryptor, how, next_chunk_ord)
}

/// Same as [`seal_chunks_from_data`] but encodes each contig group in legacy `group v1` format.
pub(crate) fn seal_chunks_from_data_v1(
    data: &WarpCapsuleData,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
    next_chunk_ord: &mut BTreeMap<ContigId, u16>,
) -> Result<Vec<SealedContigChunk>, CoreError> {
    let how = Sealing {
        raw_sections,
        encoder: encode_group_v1,
        ..Sealing::default()
    };
    seal_chunks_with(data, cryptor, how, next_chunk_ord)
}

/// One encoded chunk of a contig group before sealing.
pub(crate) struct EncodedPart<'a> {
    contig: ContigId,
    chunk_ord: u16,
    input: GroupInput<'a>,
    plain: Vec<u8>,
}

/// Encodes `input`, halving it until every part respects the section and decode limits, so the
/// writer never emits a capsule that the default reader would reject.
fn encode_within_limits<'a>(
    contig: ContigId,
    mut input: GroupInput<'a>,
    mode: CapsuleMode,
    encoder: Encoder,
    out: &mut Vec<EncodedPart<'a>>,
) -> Result<(), CoreError> {
    let plain = encoder(&input, mode)?;
    let max_plain =
        to_usize(MAX_SECTION_BYTES, "section limit")?.saturating_sub(SECTION_PREFIX_LEN);
    let fits = plain.len() <= max_plain && fits_default_limits(&input, mode, plain.len());
    if fits || !input.is_divisible() {
        out.push(EncodedPart {
            contig,
            chunk_ord: 0,
            input,
            plain,
        });
        return Ok(());
    }
    drop(plain);
    let tail = input.split_off_half();
    encode_within_limits(contig, input, mode, encoder, out)?;
    encode_within_limits(contig, tail, mode, encoder, out)
}

/// The chunks of `input`, numbered from `first_ord` on.
pub(crate) fn encode_parts(
    contig: ContigId,
    input: GroupInput<'_>,
    mode: CapsuleMode,
    encoder: Encoder,
    first_ord: u16,
) -> Result<Vec<EncodedPart<'_>>, CoreError> {
    let mut parts = Vec::new();
    encode_within_limits(contig, input, mode, encoder, &mut parts)?;
    let mut chunk_ord = first_ord;
    for part in &mut parts {
        part.chunk_ord = chunk_ord;
        chunk_ord = chunk_ord.saturating_add(1);
    }
    Ok(parts)
}

pub(crate) fn seal_part(
    ctx: SectionCtx<'_>,
    part: EncodedPart<'_>,
) -> Result<SealedContigChunk, CoreError> {
    let input = part.input;
    let section_id = contig_chunk_section_id(part.contig, part.chunk_ord)?;
    let sealed = seal_section(ctx, section_id, &part.plain)?;
    Ok(SealedContigChunk {
        contig: part.contig,
        chunk_ord: part.chunk_ord,
        record_count: wire_u32(input.records.len(), "group record count")?,
        ref_block_count: wire_u32(input.ref_blocks.len(), "group ref block count")?,
        spanning_count: wire_u32(input.spanning.len(), "group spanning count")?,
        witness_count: wire_u32(input.witnesses.len(), "group witness count")?,
        raw_len: sealed.raw_len,
        crc32: sealed.crc32,
        stored: sealed.stored,
    })
}

/// Encoder of the payload of a contig group.
type Encoder = fn(&GroupInput<'_>, CapsuleMode) -> Result<Vec<u8>, CoreError>;

/// How [`seal_chunks_with`] writes chunks.
pub(crate) struct Sealing<'a> {
    pub raw_sections: bool,
    pub zstd_level: i32,
    /// The records to write, all if `None`.
    pub rows: Option<Range<usize>>,
    /// Tags of each of these records besides its own, or empty.
    pub shared: &'a [Option<SharedTags<'a>>],
    pub encoder: Encoder,
}

impl Default for Sealing<'_> {
    fn default() -> Self {
        Self {
            raw_sections: false,
            zstd_level: ZSTD_LEVEL,
            rows: None,
            shared: &[],
            encoder: encode_group,
        }
    }
}

pub(crate) fn seal_chunks_with(
    data: &WarpCapsuleData,
    cryptor: Option<&dyn EnvelopeCryptor>,
    how: Sealing<'_>,
    next_chunk_ord: &mut BTreeMap<ContigId, u16>,
) -> Result<Vec<SealedContigChunk>, CoreError> {
    let Sealing {
        raw_sections,
        zstd_level,
        rows,
        shared,
        encoder,
    } = how;
    validate_raw_and_encrypted(raw_sections, cryptor.is_some())?;
    let rows = rows.unwrap_or(0..data.records.len());
    let with_rest = rows.start == 0;
    let records = data.records.get(rows);
    let records = records.filter(|r| shared.is_empty() || shared.len() == r.len());
    let records = records.ok_or_else(|| {
        CoreError::Codec("shared tags do not match the records of a capsule".to_owned())
    })?;
    let groups = group_part(data, records, shared, with_rest);
    let ctx = SectionCtx {
        callset: data.callset_id,
        subject: data.subject,
        cryptor,
        raw_sections,
        bound_header: None,
        zstd_level,
    };
    let mut parts = Vec::with_capacity(groups.len());
    for (contig, input) in groups {
        let first_ord = next_chunk_ord.get(&contig).copied().unwrap_or(0);
        parts.extend(encode_parts(contig, input, data.mode, encoder, first_ord)?);
    }
    let chunks = parts.into_iter().map(|part| seal_part(ctx, part));
    let chunks = chunks.collect::<Result<Vec<_>, _>>()?;
    for chunk in &chunks {
        next_chunk_ord.insert(chunk.contig, chunk.chunk_ord.saturating_add(1));
    }
    Ok(chunks)
}

/// Validates sorted chunk ordinals (`0..k` per contig, `k <= 65_535`) and sums capsule totals.
pub(crate) fn validate_and_sum_chunks(
    chunks: &[SealedContigChunk],
) -> Result<(u32, u32, u64, u64), CoreError> {
    let mut prev_contig: Option<ContigId> = None;
    let mut expected_ord: u16 = 0;
    let mut total_records: u32 = 0;
    let mut total_ref_blocks: u32 = 0;
    let mut total_spanning: u64 = 0;
    let mut total_witnesses: u64 = 0;
    for chunk in chunks {
        if prev_contig != Some(chunk.contig) {
            prev_contig = Some(chunk.contig);
            expected_ord = 0;
        }
        if chunk.chunk_ord > MAX_CHUNK_ORD {
            return Err(CoreError::IntegerOverflow {
                context: "contig chunk ordinal (must be < 65535)",
            });
        }
        if chunk.chunk_ord != expected_ord {
            return Err(CoreError::Codec(format!(
                "non-contiguous chunk ordinal {} for contig {:?}, expected {expected_ord}",
                chunk.chunk_ord, chunk.contig
            )));
        }
        expected_ord = expected_ord
            .checked_add(1)
            .ok_or(CoreError::IntegerOverflow {
                context: "contig chunk ordinal (must be < 65535)",
            })?;
        total_records =
            total_records
                .checked_add(chunk.record_count)
                .ok_or(CoreError::IntegerOverflow {
                    context: "record count",
                })?;
        total_ref_blocks = total_ref_blocks.checked_add(chunk.ref_block_count).ok_or(
            CoreError::IntegerOverflow {
                context: "ref block count",
            },
        )?;
        total_spanning = total_spanning
            .checked_add(u64::from(chunk.spanning_count))
            .ok_or(CoreError::IntegerOverflow {
                context: "spanning total",
            })?;
        total_witnesses = total_witnesses
            .checked_add(u64::from(chunk.witness_count))
            .ok_or(CoreError::IntegerOverflow {
                context: "witness total",
            })?;
    }
    Ok((
        total_records,
        total_ref_blocks,
        total_spanning,
        total_witnesses,
    ))
}

/// Stitches pre-sealed [`SealedContigChunk`]s into a complete `.warp` v1 capsule without
/// decompressing, recompressing, or re-encrypting any chunk payload.
pub(crate) fn stitch_chunks(
    template: &WarpCapsuleData,
    mut chunks: Vec<SealedContigChunk>,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
) -> Result<Vec<u8>, CoreError> {
    let encrypted = cryptor.is_some();
    validate_raw_and_encrypted(raw_sections, encrypted)?;
    chunks.sort_by_key(|c| (c.contig, c.chunk_ord));
    let (total_records, total_ref_blocks, total_spanning, total_witnesses) =
        validate_and_sum_chunks(&chunks)?;
    let group_count = wire_u32(chunks.len(), "contig group count")?;
    let header = CapsuleHeader {
        callset_id: template.callset_id,
        subject: template.subject,
        catalog_epoch: template.catalog_epoch,
        modality: template.modality,
        mode_flags: mode_flags(template, encrypted, raw_sections),
        // Omit contig_count from the cleartext header when encrypted so XX (23) vs XY (24)
        // chrY presence is concealed inside the AEAD-authenticated directory envelope.
        contig_count: if encrypted { 0 } else { group_count },
        header_template_sha256: template.header_template_sha256,
    };
    let header_bytes = header.encode();
    let ctx = SectionCtx {
        callset: template.callset_id,
        subject: template.subject,
        cryptor,
        raw_sections,
        bound_header: header.is_header_bound().then_some(header_bytes.as_slice()),
        zstd_level: ZSTD_LEVEL,
    };
    let mut out = WireWriter::new();
    out.write_raw(&header_bytes);

    let metadata = CapsuleMetadata {
        mode: template.mode,
        partition: template.partition,
        provenance: template.provenance.clone(),
        spanning_total: total_spanning,
        witness_total: total_witnesses,
        site_calls: template.site_calls.clone(),
        keeps_phase_sets: template.keeps_phase_sets,
    };
    let sealed_meta = seal_section(ctx, METADATA_SECTION_ID, &encode_metadata(&metadata)?)?;
    let meta_section = MetadataSection {
        offset: ByteOffset(len_u64(out.len())?),
        stored_len: ByteLen(wire_u32(sealed_meta.stored.len(), "metadata length")?),
        raw_len: ByteLen(sealed_meta.raw_len),
        crc32: sealed_meta.crc32,
    };
    out.write_raw(&sealed_meta.stored);

    let mut entries = Vec::with_capacity(chunks.len());
    for chunk in chunks {
        entries.push(ContigDirectoryEntry {
            contig: chunk.contig,
            record_count: chunk.record_count,
            ref_block_count: chunk.ref_block_count,
            spanning_count: chunk.spanning_count,
            witness_count: chunk.witness_count,
            offset: ByteOffset(len_u64(out.len())?),
            stored_len: ByteLen(wire_u32(chunk.stored.len(), "group stored length")?),
            raw_len: ByteLen(chunk.raw_len),
            crc32: chunk.crc32,
        });
        out.write_raw(&chunk.stored);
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
        record_count: total_records,
        ref_block_count: total_ref_blocks,
        payload_crc32: out.crc32(),
    };
    out.write_raw(&footer.encode());
    Ok(out.into_bytes())
}

#[cfg(test)]
mod tests {
    use warptile_core::ContigId;

    use super::{MAX_CHUNK_ORD, contig_chunk_section_id};
    use crate::section::{DIRECTORY_SECTION_ID, METADATA_SECTION_ID};

    #[test]
    fn chunk_section_id_is_backward_compatible_and_collision_free() {
        assert_eq!(contig_chunk_section_id(ContigId(0), 0).ok(), Some(0));
        assert_eq!(contig_chunk_section_id(ContigId(1), 0).ok(), Some(1));
        assert_eq!(
            contig_chunk_section_id(ContigId(u16::MAX), 0).ok(),
            Some(u32::from(u16::MAX))
        );
        assert_eq!(
            contig_chunk_section_id(ContigId(1), 1).ok(),
            Some((1_u32 << 16) | 1)
        );
        let max_valid = contig_chunk_section_id(ContigId(u16::MAX), MAX_CHUNK_ORD).ok();
        assert_eq!(max_valid, Some(0xFFFE_FFFF));
        assert_ne!(max_valid, Some(DIRECTORY_SECTION_ID));
        assert_ne!(max_valid, Some(METADATA_SECTION_ID));
        assert!(contig_chunk_section_id(ContigId(0), u16::MAX).is_err());
        assert!(contig_chunk_section_id(ContigId(u16::MAX), u16::MAX).is_err());
    }
}
