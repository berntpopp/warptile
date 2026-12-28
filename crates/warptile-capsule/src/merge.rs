//! Joins the small chunks that a streaming import seals for every window.
//!
//! Each chunk has its own directory entry, lanes and, if encrypted, envelope. For a whole genome
//! these take more space than the calls, and short lanes compress badly.

use warptile_core::{ContigId, CoreError, EnvelopeCryptor};

use crate::chunk::{SealedContigChunk, contig_chunk_section_id, encode_parts, seal_part};
use crate::decode_limit::DecodeBudget;
use crate::format::{WarpCapsuleData, ZSTD_LEVEL};
use crate::group::{DecodedGroup, GroupInput, GroupRecords, decode_group, encode_group};
use crate::quantize::PackedQuality;
use crate::section::{SectionCtx, open_section};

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
pub(crate) fn join_chunks(
    data: &WarpCapsuleData,
    chunks: Vec<SealedContigChunk>,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
) -> Result<Vec<SealedContigChunk>, CoreError> {
    let ctx = SectionCtx {
        callset: data.callset_id,
        subject: data.subject,
        cryptor,
        raw_sections,
        bound_header: None,
        zstd_level: ZSTD_LEVEL,
    };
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
            .filter(|c: &&SealedContigChunk| c.contig == contig);
        let next_ord = next_ord.map_or(0, |c| c.chunk_ord.saturating_add(1));
        if let [only] = same.as_slice()
            && only.chunk_ord == next_ord
        {
            out.append(&mut same);
            continue;
        }
        let mut joined = Joined::new(contig);
        for chunk in same {
            let section = contig_chunk_section_id(contig, chunk.chunk_ord)?;
            let plain = open_section(
                ctx,
                cryptor.is_some(),
                section,
                &chunk.stored,
                chunk.raw_len,
                chunk.crc32,
            )?;
            // The parts were written by this import, so they need no limit for foreign files.
            let mut budget = DecodeBudget::new(Some(u64::MAX));
            joined.add(data, decode_group(&plain, contig, data.mode, &mut budget)?);
        }
        joined.seal(data, ctx, &mut out)?;
    }
    Ok(out)
}
