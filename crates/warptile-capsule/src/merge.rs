//! Joins the small chunks that a streaming import seals for every window.
//!
//! Each chunk has its own directory entry, lanes and, if encrypted, envelope. For a whole genome
//! these take more space than the calls, and short lanes compress badly.

use warptile_core::{ContigId, CoreError, EnvelopeCryptor};
use zeroize::{Zeroize as _, Zeroizing};

use crate::chunk::{
    SealedContigChunk, contig_chunk_section_id, encode_parts, seal_part, validate_and_sum_chunks,
};
use crate::crypto::WARPENC_MAGIC;
use crate::decode_limit::DecodeBudget;
use crate::format::{WarpCapsuleData, ZSTD_LEVEL, validate_raw_and_encrypted};
use crate::group::{DecodedGroup, GroupInput, GroupRecords, decode_group, encode_group};
use crate::quantize::PackedQuality;
use crate::section::{SectionCtx, open_section, seal_section};

/// Records and intervals after which a joined chunk ends. More would hardly save space.
const MAX_JOINED: usize = 16_384;

/// Decoded chunks that become one.
struct Joined {
    contig: ContigId,
    group: DecodedGroup,
    /// Stored qualities of the records of a quantized capsule, which cannot be computed again from
    /// the rounded values.
    packed: Vec<PackedQuality>,
}

impl Joined {
    const fn new(contig: ContigId) -> Self {
        Self {
            contig,
            group: DecodedGroup {
                records: GroupRecords::Lossless(Vec::new()),
                ref_blocks: Vec::new(),
                spanning: Vec::new(),
                witnesses: Vec::new(),
            },
            packed: Vec::new(),
        }
    }

    fn add(&mut self, data: &WarpCapsuleData, group: DecodedGroup) {
        let GroupRecords::Lossless(records) = &mut self.group.records else {
            return;
        };
        match group.records {
            GroupRecords::Lossless(new) => records.extend(new),
            GroupRecords::Quantized(calls) => {
                self.packed.extend(calls.iter().map(|c| c.quality));
                records.extend(calls.iter().map(|c| c.to_record(data.partition)));
            }
        }
        self.group.ref_blocks.extend(group.ref_blocks);
        self.group.spanning.extend(group.spanning);
        self.group.witnesses.extend(group.witnesses);
    }

    fn seal(
        self,
        data: &WarpCapsuleData,
        ctx: SectionCtx<'_>,
        out: &mut Vec<SealedContigChunk>,
    ) -> Result<(), CoreError> {
        let GroupRecords::Lossless(records) = &self.group.records else {
            return Ok(());
        };
        let input = GroupInput {
            records: records.iter().collect(),
            ref_blocks: self.group.ref_blocks.iter().collect(),
            spanning: self.group.spanning.iter().collect(),
            witnesses: self.group.witnesses.iter().collect(),
            packed: self.packed,
            shared: Vec::new(),
        };
        let last = out.last().filter(|c| c.contig == self.contig);
        let first_ord = last.map_or(0, |c| c.chunk_ord.saturating_add(1));
        let parts = encode_parts(self.contig, input, data.mode, encode_group, first_ord)?;
        for part in parts {
            out.push(seal_part(ctx, part)?);
        }
        Ok(())
    }
}

/// Joins consecutive `chunks` of the capsule `data`, which must be sorted by contig and ordinal,
/// up to a useful size. The records and intervals and their order stay the same.
///
/// When `input_raw` is `true`, incoming chunks are opened as unencrypted raw sections
/// (`cryptor = None`, `raw_sections = true`) and each joined chunk is compressed and encrypted
/// once with `(cryptor, raw_sections)`. When `input_raw` is `false`, incoming chunks are opened
/// with `(cryptor, raw_sections)`.
pub(crate) fn join_chunks(
    data: &WarpCapsuleData,
    chunks: Vec<SealedContigChunk>,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
    input_raw: bool,
) -> Result<Vec<SealedContigChunk>, CoreError> {
    join_chunks_with(data, chunks, cryptor, raw_sections, input_raw, true)
}

/// Joins chronologically ordered raw chunks of the same contig without requiring distinct `u16`
/// input `chunk_ord`s (M-1: prevents `u16` chunk-ordinal overflow on biobank-scale multi-million
/// variant dual-axis streaming ingests).
pub(crate) fn join_raw_chunks_in_order(
    data: &WarpCapsuleData,
    chunks: Vec<SealedContigChunk>,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
) -> Result<Vec<SealedContigChunk>, CoreError> {
    join_chunks_with(data, chunks, cryptor, raw_sections, true, false)
}

fn join_chunks_with(
    data: &WarpCapsuleData,
    chunks: Vec<SealedContigChunk>,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
    input_raw: bool,
    validate_ords: bool,
) -> Result<Vec<SealedContigChunk>, CoreError> {
    validate_raw_and_encrypted(raw_sections, cryptor.is_some())?;
    if validate_ords {
        let _ = validate_and_sum_chunks(&chunks)?;
    }
    let open_encrypted = !input_raw && cryptor.is_some();
    let open_ctx = SectionCtx {
        callset: data.callset_id,
        subject: data.subject,
        cryptor: if input_raw { None } else { cryptor },
        raw_sections: input_raw || raw_sections,
        bound_header: None,
        zstd_level: ZSTD_LEVEL,
    };
    let seal_ctx = SectionCtx {
        callset: data.callset_id,
        subject: data.subject,
        cryptor,
        raw_sections,
        bound_header: None,
        zstd_level: ZSTD_LEVEL,
    };
    let same_format = !input_raw || (raw_sections && cryptor.is_none());
    let mut out = Vec::new();
    let mut chunks = chunks.into_iter().peekable();
    while let Some(first) = chunks.next() {
        let contig = first.contig;
        let mut size = first.items();
        let mut same = vec![first];
        while let Some(next) =
            chunks.next_if(|c| c.contig == contig && size.saturating_add(c.items()) <= MAX_JOINED)
        {
            size = size.saturating_add(next.items());
            same.push(next);
        }
        let next_ord = out
            .last()
            .filter(|c: &&SealedContigChunk| c.contig == contig)
            .map_or(0, |c| c.chunk_ord.saturating_add(1));
        if let [only] = same.as_slice() {
            // Never take the verbatim shortcut when expecting encrypted input unless the stored
            // payload actually begins with `WARPENC1` (prevents embedding unencrypted Zstd bytes).
            if same_format
                && only.chunk_ord == next_ord
                && (!open_encrypted || only.stored.starts_with(&WARPENC_MAGIC))
            {
                out.append(&mut same);
                continue;
            }
            // Single chunk needing only a format/ordinal reseal: skip decode/encode of the group.
            let Some(mut only) = same.pop() else {
                continue;
            };
            let old_section = contig_chunk_section_id(contig, only.chunk_ord)?;
            let plain = Zeroizing::new(open_section(
                open_ctx,
                open_encrypted,
                old_section,
                &only.stored,
                only.raw_len,
                only.crc32,
            )?);
            if input_raw && cryptor.is_some() {
                only.stored.zeroize();
            }
            let new_section = contig_chunk_section_id(contig, next_ord)?;
            let sealed = seal_section(seal_ctx, new_section, &plain)?;
            out.push(SealedContigChunk {
                contig,
                chunk_ord: next_ord,
                record_count: only.record_count,
                ref_block_count: only.ref_block_count,
                spanning_count: only.spanning_count,
                witness_count: only.witness_count,
                raw_len: sealed.raw_len,
                crc32: sealed.crc32,
                stored: sealed.stored,
            });
            continue;
        }
        let mut joined = Joined::new(contig);
        for mut chunk in same {
            let section = contig_chunk_section_id(contig, chunk.chunk_ord)?;
            let plain = Zeroizing::new(open_section(
                open_ctx,
                open_encrypted,
                section,
                &chunk.stored,
                chunk.raw_len,
                chunk.crc32,
            )?);
            if input_raw && cryptor.is_some() {
                chunk.stored.zeroize();
            }
            // The parts were written by this import, so they need no limit for foreign files.
            let mut budget = DecodeBudget::new(Some(u64::MAX));
            joined.add(data, decode_group(&plain, contig, data.mode, &mut budget)?);
        }
        joined.seal(data, seal_ctx, &mut out)?;
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::collections::BTreeMap;

    use warptile_core::{
        CallabilityBand, CallsetId, ContigId, GlobalSubjectId, ModalitySlot, RefBlockAttrs,
        ReferenceBlockInterval,
    };

    use crate::{CapsuleMode, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter};

    #[test]
    fn m1_join_raw_chunks_in_order_handles_over_65535_spills_without_u16_overflow() {
        // Seal 66,000 tiny single-interval raw chunks (all chunk_ord=0, > u16::MAX) on contig 0
        // and verify join_raw_chunks_in_order coalesces them cleanly without u16 overflow.
        let template = WarpCapsuleData::new(
            CallsetId(1),
            GlobalSubjectId(1),
            ModalitySlot::from_u8(0).unwrap(),
            CapsuleMode::LosslessClinical,
        );
        let mut sample_block = template.clone();
        sample_block.ref_blocks.push(ReferenceBlockInterval {
            contig: ContigId(0),
            start_0based: 0,
            end_0based_excl: 1,
            band: CallabilityBand::Band3HighPass,
            min_dp: 20,
            min_gq: 50,
            attrs: RefBlockAttrs::default(),
        });
        let single_chunk = WarpCapsuleWriter::seal_chunks_from_data(
            &sample_block,
            None,
            true,
            &mut BTreeMap::new(),
        )
        .unwrap()
        .pop()
        .unwrap();
        let total_spills = 66_000_usize;
        let chunks = vec![single_chunk; total_spills];
        let encoded =
            WarpCapsuleWriter::join_raw_chunks_in_order(&template, chunks, None, false).unwrap();
        let reader = WarpCapsuleReader::open(&encoded, None).unwrap();
        let decoded = reader.read_contig(ContigId(0)).unwrap();
        assert_eq!(decoded.ref_blocks.len(), total_spills);
        // Final capsule directory has only ceil(66000 / 16384) = 5 chunks!
        assert!(reader.directory().len() <= 8);
    }
}
