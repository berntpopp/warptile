//! `.warp` v1 capsule reader with single-contig seekable decompression.

use std::sync::atomic::{AtomicU64, Ordering};

use warptile_core::wire::{WireCursor, verify_crc32};
use warptile_core::{ContigId, CoreError, EnvelopeCryptor, PartitionKind};

use crate::chunk::contig_chunk_section_id;
use crate::decode_limit::DecodeBudget;
use crate::format::{
    CapsuleContigData, CapsuleHeader, CapsuleMode, ContigDirectoryEntry, DIRECTORY_ENTRY_LEN,
    MetadataSection, WARP_FOOTER_LEN, WARP_HEADER_LEN, WarpCapsuleData, WarpFooter, ZSTD_LEVEL,
    to_usize,
};
use crate::group::{DecodedGroup, GroupRecords, decode_group};
use crate::group_v2_calls::{StoredCall, decode_calls};
use crate::group_v2_reads::{Wanted, decode_reads};
use crate::header_store::CallsetProvenanceDiff;
use crate::quantize::QuantizedCall;
use crate::reads::StoredReads;
use crate::section::{
    CapsuleMetadata, METADATA_SECTION_ID, SectionCtx, decode_metadata, open_directory, open_section,
};
use crate::site_calls::SiteCalls;

/// Decodes a part of the records of a chunk, and counts all.
type DecodeAt<W, T> =
    fn(&[u8], ContigId, CapsuleMode, W, &mut DecodeBudget) -> Result<(Vec<T>, usize), CoreError>;

/// Policy applied while opening and decoding a capsule.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CapsuleOpenOptions {
    /// Reject capsules that are not envelope-encrypted.
    ///
    /// A plaintext capsule is only CRC-protected, so without this anyone able to write the file
    /// could replace an encrypted capsule with a forged plaintext one unnoticed.
    pub require_encrypted: bool,
    /// Decoded-memory limit per contig group, replacing the default rule described at
    /// [`crate::MAX_DECODED_GROUP_BYTES`]. Raise it only for trusted capsules.
    pub max_decoded_group_bytes: Option<u64>,
    /// Drops the preserved `INFO` and `FORMAT` extras of every chunk after decoding it, for callers
    /// that need only genotypes. They can take most of the memory.
    pub skip_ext_tags: bool,
}

/// Zero-copy reader over immutable `.warp` v1 capsule bytes.
pub struct WarpCapsuleReader<'a> {
    bytes: &'a [u8],
    cryptor: Option<&'a dyn EnvelopeCryptor>,
    header: CapsuleHeader,
    footer: WarpFooter,
    metadata: CapsuleMetadata,
    directory: Vec<ContigDirectoryEntry>,
    options: CapsuleOpenOptions,
    groups_decoded: AtomicU64,
}

impl std::fmt::Debug for WarpCapsuleReader<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("WarpCapsuleReader")
            .field("len", &self.bytes.len())
            .field("header", &self.header)
            .field("footer", &self.footer)
            .field("directory", &self.directory)
            .finish_non_exhaustive()
    }
}

fn byte_range(bytes: &[u8], offset: u64, len: u32) -> Result<&[u8], CoreError> {
    let start = to_usize(offset, "section offset")?;
    let end = start
        .checked_add(to_usize(u64::from(len), "section length")?)
        .ok_or(CoreError::IntegerOverflow {
            context: "section end offset",
        })?;
    bytes.get(start..end).ok_or(CoreError::WireEof {
        needed: end,
        remaining: bytes.len(),
    })
}

fn extend_vec<T>(dst: &mut Vec<T>, mut src: Vec<T>) {
    if dst.is_empty() {
        *dst = src;
    } else {
        dst.append(&mut src);
    }
}

impl<'a> WarpCapsuleReader<'a> {
    /// Opens a capsule: validates header, footer, whole-file CRC32, directory, and metadata.
    ///
    /// No contig group is decompressed until requested.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`],
    /// [`CoreError::WireEof`], [`CoreError::Codec`], [`CoreError::DecryptionFailed`], or
    /// [`CoreError::CryptoShredded`] when the subject key was destroyed.
    pub fn open(
        bytes: &'a [u8],
        cryptor: Option<&'a dyn EnvelopeCryptor>,
    ) -> Result<Self, CoreError> {
        Self::open_with(bytes, cryptor, CapsuleOpenOptions::default())
    }

    /// Opens a capsule like [`Self::open`] under an explicit [`CapsuleOpenOptions`] policy.
    ///
    /// # Errors
    /// As [`Self::open`], plus [`CoreError::DecryptionFailed`] if `options.require_encrypted` is
    /// set and the capsule is not encrypted.
    pub fn open_with(
        bytes: &'a [u8],
        cryptor: Option<&'a dyn EnvelopeCryptor>,
        options: CapsuleOpenOptions,
    ) -> Result<Self, CoreError> {
        let min_len = WARP_HEADER_LEN + WARP_FOOTER_LEN;
        if bytes.len() < min_len {
            return Err(CoreError::WireEof {
                needed: min_len,
                remaining: bytes.len(),
            });
        }
        let mut header = CapsuleHeader::decode(bytes)?;
        if options.require_encrypted && !header.is_encrypted() {
            return Err(CoreError::DecryptionFailed(
                "capsule is not encrypted but encryption is required".to_owned(),
            ));
        }
        let (body, footer_bytes) = bytes.split_at(bytes.len() - WARP_FOOTER_LEN);
        let footer = WarpFooter::decode(footer_bytes)?;
        verify_crc32(body, footer.payload_crc32)?;
        let stored_dir = byte_range(body, footer.directory_offset.0, footer.directory_len.0)?;
        let dir_end = to_usize(footer.directory_offset.0, "directory offset")?
            .saturating_add(stored_dir.len());
        if dir_end != body.len() {
            return Err(CoreError::Codec(
                "directory does not end at footer".to_owned(),
            ));
        }
        let ctx = SectionCtx {
            callset: header.callset_id,
            subject: header.subject,
            cryptor,
            raw_sections: header.is_raw_sections(),
            bound_header: header
                .is_header_bound()
                .then(|| bytes.get(..WARP_HEADER_LEN))
                .flatten(),
            zstd_level: ZSTD_LEVEL,
        };
        let dir_plain = open_directory(ctx, header.is_encrypted(), stored_dir)?;
        let expected_contigs = if header.is_encrypted() && header.contig_count == 0 {
            None
        } else {
            Some(header.contig_count)
        };
        let (meta_section, directory) = parse_directory(&dir_plain, expected_contigs)?;
        verify_footer_totals(&footer, &directory)?;
        header.contig_count =
            u32::try_from(directory.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "directory contig count (u32)",
            })?;
        let stored = byte_range(body, meta_section.offset.0, meta_section.stored_len.0)?;
        let plain = open_section(
            ctx,
            header.is_encrypted(),
            METADATA_SECTION_ID,
            stored,
            meta_section.raw_len.0,
            meta_section.crc32,
        )?;
        let metadata = decode_metadata(&plain)?;
        if metadata.mode != header.mode() || metadata.partition != header.partition() {
            return Err(CoreError::Codec(
                "metadata disagrees with header flags".to_owned(),
            ));
        }
        Ok(Self {
            bytes,
            cryptor,
            header,
            footer,
            metadata,
            directory,
            options,
            groups_decoded: AtomicU64::new(0),
        })
    }

    /// Returns the decoded 64-byte file header.
    #[must_use]
    pub const fn header(&self) -> &CapsuleHeader {
        &self.header
    }

    /// Returns the decoded 32-byte footer.
    #[must_use]
    pub const fn footer(&self) -> &WarpFooter {
        &self.footer
    }

    /// Returns the capsule fidelity mode.
    #[must_use]
    pub const fn mode(&self) -> CapsuleMode {
        self.metadata.mode
    }

    /// Returns the capsule partition.
    #[must_use]
    pub const fn partition(&self) -> PartitionKind {
        self.metadata.partition
    }

    /// Returns the per-callset provenance diff.
    #[must_use]
    pub const fn provenance(&self) -> &CallsetProvenanceDiff {
        &self.metadata.provenance
    }

    /// Whether the capsule has the phase sets of its source file. Quantized capsules of older
    /// releases do not, and neither do those of files that declare none.
    #[must_use]
    pub const fn keeps_phase_sets(&self) -> bool {
        matches!(self.metadata.mode, CapsuleMode::LosslessClinical)
            || self.metadata.keeps_phase_sets
    }

    /// Returns the genotypes by source line, if the capsule has them.
    #[must_use]
    pub const fn site_calls(&self) -> Option<&SiteCalls> {
        self.metadata.site_calls.as_ref()
    }

    /// Returns the contig directory (non-decreasing `ContigId`, one entry per chunk).
    #[must_use]
    pub fn directory(&self) -> &[ContigDirectoryEntry] {
        &self.directory
    }

    /// Lists unique contigs present in the capsule (strictly ascending).
    #[must_use]
    pub fn list_contigs(&self) -> Vec<ContigId> {
        let mut out: Vec<ContigId> = self.directory.iter().map(|e| e.contig).collect();
        out.dedup();
        out
    }

    /// Lists unique contigs present in the capsule (strictly ascending).
    #[must_use]
    pub fn contigs(&self) -> Vec<ContigId> {
        self.list_contigs()
    }

    /// Returns how many contig groups/chunks have been decoded by this reader so far.
    #[must_use]
    pub fn groups_decoded(&self) -> u64 {
        self.groups_decoded.load(Ordering::Relaxed)
    }

    fn open_entry(
        &self,
        entry: &ContigDirectoryEntry,
        chunk_ord: u16,
    ) -> Result<Vec<u8>, CoreError> {
        let ctx = SectionCtx {
            callset: self.header.callset_id,
            subject: self.header.subject,
            cryptor: self.cryptor,
            raw_sections: self.header.is_raw_sections(),
            bound_header: None,
            zstd_level: ZSTD_LEVEL,
        };
        let section_id = contig_chunk_section_id(entry.contig, chunk_ord)?;
        let stored = byte_range(self.bytes, entry.offset.0, entry.stored_len.0)?;
        let plain = open_section(
            ctx,
            self.header.is_encrypted(),
            section_id,
            stored,
            entry.raw_len.0,
            entry.crc32,
        )?;
        self.groups_decoded.fetch_add(1, Ordering::Relaxed);
        Ok(plain)
    }

    fn decode_entry(
        &self,
        entry: &ContigDirectoryEntry,
        chunk_ord: u16,
        budget: &mut DecodeBudget,
    ) -> Result<DecodedGroup, CoreError> {
        let plain = self.open_entry(entry, chunk_ord)?;
        let group = decode_group(&plain, entry.contig, self.metadata.mode, budget)?;
        let record_count = match &group.records {
            GroupRecords::Lossless(r) => r.len(),
            GroupRecords::Quantized(q) => q.len(),
        };
        let counts_match = usize::try_from(entry.record_count).ok() == Some(record_count)
            && usize::try_from(entry.ref_block_count).ok() == Some(group.ref_blocks.len())
            && usize::try_from(entry.spanning_count).ok() == Some(group.spanning.len())
            && usize::try_from(entry.witness_count).ok() == Some(group.witnesses.len());
        if !counts_match {
            return Err(CoreError::Codec(
                "contig group counts disagree with directory".to_owned(),
            ));
        }
        Ok(group)
    }

    fn contig_entries(&self, contig: ContigId) -> &[ContigDirectoryEntry] {
        let start = self.directory.partition_point(|e| e.contig < contig);
        let end = self.directory.partition_point(|e| e.contig <= contig);
        self.directory.get(start..end).unwrap_or_default()
    }

    /// Reads a single contig, opening only that contig's chunk(s) and merging them in chunk order.
    ///
    /// Quantized capsules return representative (lossy) records. A contig absent from
    /// the capsule yields empty data.
    ///
    /// # Errors
    /// Returns [`CoreError::ChecksumMismatch`], [`CoreError::Codec`], or envelope errors.
    pub fn read_contig(&self, contig: ContigId) -> Result<CapsuleContigData, CoreError> {
        self.read_contig_within(contig, &mut self.decode_budget())
    }

    fn decode_budget(&self) -> DecodeBudget {
        DecodeBudget::new(self.options.max_decoded_group_bytes)
    }

    fn read_contig_within(
        &self,
        contig: ContigId,
        budget: &mut DecodeBudget,
    ) -> Result<CapsuleContigData, CoreError> {
        let entries = self.contig_entries(contig);
        if entries.is_empty() {
            return Ok(CapsuleContigData::empty(contig));
        }
        let mut out = CapsuleContigData::empty(contig);
        for (idx, entry) in entries.iter().enumerate() {
            let chunk_ord = u16::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                context: "contig chunk ordinal (u16)",
            })?;
            let group = self.decode_entry(entry, chunk_ord, budget)?;
            match group.records {
                GroupRecords::Lossless(mut records) => {
                    if self.options.skip_ext_tags {
                        for rec in &mut records {
                            rec.ext_tags = Vec::new();
                        }
                    }
                    extend_vec(&mut out.records, records);
                }
                GroupRecords::Quantized(calls) => {
                    out.records
                        .extend(calls.iter().map(|c| c.to_record(self.metadata.partition)));
                }
            }
            extend_vec(&mut out.ref_blocks, group.ref_blocks);
            extend_vec(&mut out.spanning_deletions, group.spanning);
            extend_vec(&mut out.witnesses, group.witnesses);
        }
        Ok(out)
    }

    /// Reads one contig as Quantized Biobank calls (derived on the fly for lossless capsules).
    ///
    /// # Errors
    /// Same as [`Self::read_contig`].
    pub fn read_quantized_contig(&self, contig: ContigId) -> Result<Vec<QuantizedCall>, CoreError> {
        let entries = self.contig_entries(contig);
        if entries.is_empty() {
            return Ok(Vec::new());
        }
        let mut budget = self.decode_budget();
        let mut out = Vec::new();
        for (idx, entry) in entries.iter().enumerate() {
            let chunk_ord = u16::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                context: "contig chunk ordinal (u16)",
            })?;
            match self.decode_entry(entry, chunk_ord, &mut budget)?.records {
                GroupRecords::Quantized(calls) => extend_vec(&mut out, calls),
                GroupRecords::Lossless(records) => {
                    out.extend(records.iter().map(QuantizedCall::from_record));
                }
            }
        }
        Ok(out)
    }

    /// The read depths of all records at the ascending 0-based positions `wanted`, possibly among
    /// others, in the order of the records. Much faster than [`Self::read_contig`].
    ///
    /// A position repeats in `wanted` for each allele that is asked for there. The allele of a record
    /// is only given where a position leaves a choice, or everywhere with `all_alleles`.
    ///
    /// # Errors
    /// Same as [`Self::read_contig`].
    pub fn read_call_reads(
        &self,
        contig: ContigId,
        wanted: &[u32],
        all_alleles: bool,
    ) -> Result<Vec<StoredReads>, CoreError> {
        let read = |all_alleles| {
            let wanted = Wanted {
                positions: wanted,
                all_alleles,
            };
            self.read_at(contig, wanted, decode_reads)
        };
        let found = read(all_alleles)?;
        // A record is the only one at its position in its chunk, but another chunk can have more.
        let is_unclear = |pair: &[StoredReads]| match pair {
            [a, b] => {
                let is_named = a.allele_uid.is_some() && b.allele_uid.is_some();
                a.pos_0based > b.pos_0based || a.pos_0based == b.pos_0based && !is_named
            }
            _ => false,
        };
        if !all_alleles && found.windows(2).any(is_unclear) {
            return read(true);
        }
        Ok(found)
    }

    /// Genotype and phase of all records at the ascending 0-based positions `wanted`, possibly among
    /// others, in the order of the records. Much faster than [`Self::read_contig`].
    ///
    /// # Errors
    /// Same as [`Self::read_contig`].
    pub fn read_stored_calls(
        &self,
        contig: ContigId,
        wanted: &[u32],
    ) -> Result<Vec<StoredCall>, CoreError> {
        self.read_at(contig, wanted, decode_calls)
    }

    /// Decodes something of the records at `wanted` with `decode`, which also returns the number of
    /// all records of a chunk.
    fn read_at<W: Copy, T>(
        &self,
        contig: ContigId,
        wanted: W,
        decode: DecodeAt<W, T>,
    ) -> Result<Vec<T>, CoreError> {
        let mut budget = self.decode_budget();
        let mut out = Vec::new();
        for (chunk_ord, entry) in (0_u16..).zip(self.contig_entries(contig)) {
            let plain = self.open_entry(entry, chunk_ord)?;
            let mode = self.metadata.mode;
            let (found, n_records) = decode(&plain, contig, mode, wanted, &mut budget)?;
            if usize::try_from(entry.record_count).ok() != Some(n_records) {
                return Err(CoreError::Codec(
                    "contig group counts disagree with directory".to_owned(),
                ));
            }
            extend_vec(&mut out, found);
        }
        Ok(out)
    }

    /// Reads the whole capsule (all contig groups/chunks, ascending `ContigId`).
    ///
    /// # Errors
    /// Same as [`Self::read_contig`].
    pub fn read_all(&self) -> Result<WarpCapsuleData, CoreError> {
        let mut data = WarpCapsuleData::new(
            self.header.callset_id,
            self.header.subject,
            self.header.modality,
            self.metadata.mode,
        );
        data.catalog_epoch = self.header.catalog_epoch;
        data.partition = self.metadata.partition;
        data.header_template_sha256 = self.header.header_template_sha256;
        data.provenance = self.metadata.provenance.clone();
        data.site_calls.clone_from(&self.metadata.site_calls);
        data.keeps_phase_sets = self.metadata.keeps_phase_sets;
        let mut budget = self.decode_budget();
        for contig in self.list_contigs() {
            let mut part = self.read_contig_within(contig, &mut budget)?;
            data.records.append(&mut part.records);
            data.ref_blocks.append(&mut part.ref_blocks);
            data.spanning_deletions.append(&mut part.spanning_deletions);
            data.witnesses.append(&mut part.witnesses);
        }
        let totals_match = usize::try_from(self.footer.record_count).ok()
            == Some(data.records.len())
            && usize::try_from(self.footer.ref_block_count).ok() == Some(data.ref_blocks.len())
            && usize::try_from(self.metadata.spanning_total).ok()
                == Some(data.spanning_deletions.len())
            && usize::try_from(self.metadata.witness_total).ok() == Some(data.witnesses.len());
        if !totals_match {
            return Err(CoreError::Codec(
                "capsule totals disagree with footer".to_owned(),
            ));
        }
        Ok(data)
    }
}

/// Checks the unauthenticated footer totals against the directory.
fn verify_footer_totals(
    footer: &WarpFooter,
    directory: &[ContigDirectoryEntry],
) -> Result<(), CoreError> {
    let sum = |field: fn(&ContigDirectoryEntry) -> u32| -> u64 {
        directory.iter().map(|e| u64::from(field(e))).sum()
    };
    if sum(|e| e.record_count) != u64::from(footer.record_count)
        || sum(|e| e.ref_block_count) != u64::from(footer.ref_block_count)
    {
        return Err(CoreError::Codec(
            "footer totals disagree with directory".to_owned(),
        ));
    }
    Ok(())
}

fn parse_directory(
    dir: &[u8],
    expected_contig_count: Option<u32>,
) -> Result<(MetadataSection, Vec<ContigDirectoryEntry>), CoreError> {
    let mut cur = WireCursor::new(dir);
    let meta = MetadataSection::decode_from(&mut cur)?;
    let count = cur.read_u32()?;
    if let Some(contig_count) = expected_contig_count
        && count != contig_count
    {
        return Err(CoreError::Codec(format!(
            "directory lists {count} groups, header declares {contig_count}"
        )));
    }
    let n = to_usize(u64::from(count), "directory entry count")?;
    if n.saturating_mul(DIRECTORY_ENTRY_LEN) != cur.remaining() {
        return Err(CoreError::Codec("directory length mismatch".to_owned()));
    }
    let mut entries: Vec<ContigDirectoryEntry> = Vec::with_capacity(n);
    let mut contig_run: u32 = 0;
    for _ in 0..n {
        let entry = ContigDirectoryEntry::decode_from(&mut cur)?;
        if let Some(prev) = entries.last() {
            if prev.contig > entry.contig {
                return Err(CoreError::Codec(
                    "directory contigs not non-decreasing".to_owned(),
                ));
            }
            if prev.contig == entry.contig {
                contig_run = contig_run.saturating_add(1);
                if contig_run >= u32::from(u16::MAX) {
                    return Err(CoreError::Codec(format!(
                        "contig {:?} exceeds maximum chunk count {}",
                        entry.contig,
                        u16::MAX
                    )));
                }
            } else {
                contig_run = 0;
            }
        }
        entries.push(entry);
    }
    Ok((meta, entries))
}
