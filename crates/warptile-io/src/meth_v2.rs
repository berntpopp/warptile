//! `WMTH\x02` indexed per-person methylation codec (`s<sid>.wmeth`).
//!
//! Stores one file per subject with a `64 kb` block index for `O(1)` region seeks,
//! Structure-of-Arrays `(pos_delta, n, min(k, n-k) + side)` Zstd compression (~0.9-1.1 B/site),
//! per-block AEAD encryption sealed under the subject's KEK, caller/model/chemistry metadata,
//! and transparent legacy `WMTH\x01` read compatibility.

#[path = "meth_v2_block.rs"]
mod block;
#[path = "meth_v2_legacy.rs"]
mod legacy;

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom};
use std::path::Path;

use block::{block_aad, decode_soa_block, encode_soa_block, parse_header_meta, parse_index_bytes};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};

pub use legacy::{
    METH_V2_SENTINEL_NAME, MethFileKind, decode_legacy_v1_payload, list_meth_files,
    parse_meth_filename, v2_sentinel_bytes,
};

/// Magic header for `WMTH\x02` indexed per-person methylation files.
pub const MAGIC_METH_V2: [u8; 8] = *b"WMTH\x02\x00\x00\x00";
/// Magic header for legacy `WMTH\x01` methylation catalogs.
pub const MAGIC_METH_V1: [u8; 8] = *b"WMTH\x01\x00\x00\x00";
/// Fixed 4-byte EOF trailer magic for `WMTH\x02`.
pub const TRAILER_MAGIC_V2: [u8; 4] = *b"WM2E";
/// Genomic block width (`64 kb`, matching Warptile's `WINDOW_SIZE_BP`).
pub const METH_BLOCK_SIZE_BP: u32 = 65_536;
/// Header flag indicating per-block AEAD encryption under the subject KEK.
pub const METH_V2_FLAG_ENCRYPTED: u32 = 1 << 0;

const TRAILER_LEN: u64 = 24;
const INDEX_ENTRY_LEN: usize = 32;
const MAX_INDEX_BYTES: u64 = 64 * 1024 * 1024;
const MAX_MOD_BPS: u16 = 10_000;

/// Modified cytosine base tracked in `WMTH\x02`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum MethV2ModKind {
    /// 5-methylcytosine (`5mC`, `bedMethyl` code `m`).
    M5mC = 0,
    /// 5-hydroxymethylcytosine (`5hmC`, `bedMethyl` code `h`).
    M5hmC = 1,
}

impl MethV2ModKind {
    /// Canonical label for SQL/TSV output.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::M5mC => "5mC",
            Self::M5hmC => "5hmC",
        }
    }

    /// Single-character `bedMethyl` modification code.
    #[must_use]
    pub const fn bedmethyl_code(self) -> &'static str {
        match self {
            Self::M5mC => "m",
            Self::M5hmC => "h",
        }
    }

    /// Decodes a wire tag into [`Self`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on unknown tags.
    pub fn from_u8(v: u8) -> Result<Self, CoreError> {
        match v {
            0 => Ok(Self::M5mC),
            1 => Ok(Self::M5hmC),
            _ => Err(CoreError::Codec(format!("unknown WMTH mod_kind tag {v}"))),
        }
    }
}

/// Haplotype partition for a `WMTH\x02` methylation track.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum MethV2Haplotype {
    /// Combined all-reads track (legacy wire tag `0` / `unphased`).
    Combined = 0,
    /// Haplotype 1 (`HP1`).
    Hap1 = 1,
    /// Haplotype 2 (`HP2`).
    Hap2 = 2,
    /// Reads lacking an `HP` tag (`modkit --partition-tag HP` ungrouped; disjoint from `HP1`/`HP2`).
    Unassigned = 3,
}

impl MethV2Haplotype {
    /// Canonical label for SQL/TSV output.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Combined => "combined",
            Self::Hap1 => "hap1",
            Self::Hap2 => "hap2",
            Self::Unassigned => "unassigned",
        }
    }

    /// Decodes a wire tag into [`Self`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on unknown tags.
    pub fn from_u8(v: u8) -> Result<Self, CoreError> {
        match v {
            0 => Ok(Self::Combined),
            1 => Ok(Self::Hap1),
            2 => Ok(Self::Hap2),
            3 => Ok(Self::Unassigned),
            _ => Err(CoreError::Codec(format!("unknown WMTH haplotype tag {v}"))),
        }
    }
}

/// Exact `CpG` site observation `(pos_0based, n, k)` stored in `WMTH\x02`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MethV2Site {
    /// 0-based genomic coordinate of the `CpG` cytosine.
    pub pos_0based: u32,
    /// Valid read coverage (`Nvalid_cov`, `n`).
    pub valid_cov: u16,
    /// Modified read count (`Nmod`, `k <= n`).
    pub mod_count: u16,
}

impl MethV2Site {
    /// Methylation fraction `k / n` in `[0.0, 1.0]` (`0.0` if `n == 0`).
    #[must_use]
    pub fn beta(self) -> f64 {
        if self.valid_cov == 0 {
            0.0
        } else {
            f64::from(self.mod_count.min(self.valid_cov)) / f64::from(self.valid_cov)
        }
    }

    /// Methylation fraction in basis points (`0..=10_000`) for `WMTH\x01` / `MethSite` compat.
    #[must_use]
    pub fn mod_bps(self) -> u16 {
        if self.valid_cov == 0 {
            return 0;
        }
        let n = u64::from(self.valid_cov);
        let k = u64::from(self.mod_count.min(self.valid_cov));
        let bps = (k
            .saturating_mul(u64::from(MAX_MOD_BPS))
            .saturating_add(n / 2))
            / n;
        u16::try_from(bps).unwrap_or(MAX_MOD_BPS).min(MAX_MOD_BPS)
    }

    /// Constructs from legacy `(pos_0based, valid_cov, mod_bps)`.
    #[must_use]
    pub fn from_bps(pos_0based: u32, valid_cov: u16, mod_bps: u16) -> Self {
        let n = u64::from(valid_cov);
        let bps = u64::from(mod_bps.min(MAX_MOD_BPS));
        let k = (n.saturating_mul(bps).saturating_add(5_000)) / u64::from(MAX_MOD_BPS);
        let mod_count = u16::try_from(k).unwrap_or(valid_cov).min(valid_cov);
        Self {
            pos_0based,
            valid_cov,
            mod_count,
        }
    }
}

/// Non-PII provenance metadata stored in the `WMTH\x02` file header.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MethV2Metadata {
    /// Calling tool (e.g. `"modkit"`, `"pb-CpG-tools"`, `"dorado"`).
    pub caller: String,
    /// Basecalling / methylation model identifier.
    pub model: String,
    /// Sequencing chemistry (e.g. `"R10.4.1"`, `"Revio"`).
    pub chemistry: String,
    /// Whether `+` and `-` `CpG` strands were collapsed to the canonical `+` coordinate.
    pub strand_normalized: bool,
}

/// Fixed-width `32`-byte block index entry for `O(1)` `64 kb` region seeks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MethV2BlockIndexEntry {
    pub contig_idx: u32,
    pub mod_kind: MethV2ModKind,
    pub haplotype: MethV2Haplotype,
    pub window_idx: u32,
    pub site_count: u32,
    pub byte_offset: u64,
    pub byte_len: u32,
    pub block_crc32: u32,
}

/// Track key within a single person's `WMTH\x02` file.
pub type MethV2TrackKey = (String, MethV2ModKind, MethV2Haplotype);

/// In-memory representation of one person's `WMTH\x02` file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MethV2SubjectData {
    pub subject_id: GlobalSubjectId,
    pub metadata: MethV2Metadata,
    /// Sorted `CpG` sites keyed by `(contig_name, mod_kind, haplotype)`.
    pub tracks: BTreeMap<MethV2TrackKey, Vec<MethV2Site>>,
}

impl MethV2SubjectData {
    /// Creates an empty per-subject container.
    #[must_use]
    pub fn new(subject_id: GlobalSubjectId, metadata: MethV2Metadata) -> Self {
        Self {
            subject_id,
            metadata,
            tracks: BTreeMap::new(),
        }
    }

    /// Encodes this subject's tracks into `WMTH\x02` bytes with `64 kb` `SoA` blocks and optional
    /// per-block AEAD encryption sealed under `subject_id`'s key.
    ///
    /// # Errors
    /// Returns [`CoreError`] on unsorted sites, encryption failure, or integer overflow.
    #[expect(
        clippy::too_many_lines,
        reason = "header + SoA block loop + sorted index + trailer"
    )]
    pub fn encode(&self, cryptor: Option<&dyn EnvelopeCryptor>) -> Result<Vec<u8>, CoreError> {
        let mut contig_names: Vec<String> = Vec::new();
        let mut contig_idx_map: BTreeMap<&str, u32> = BTreeMap::new();
        for (contig, _, _) in self.tracks.keys() {
            if !contig_idx_map.contains_key(contig.as_str()) {
                let idx = len_u32(contig_names.len(), "WMTHv2 contig count")?;
                contig_idx_map.insert(contig.as_str(), idx);
                contig_names.push(contig.clone());
            }
        }

        let mut out = WireWriter::new();
        out.write_raw(&MAGIC_METH_V2);
        let flags = if cryptor.is_some() {
            METH_V2_FLAG_ENCRYPTED
        } else {
            0
        };
        out.write_u32(flags);
        out.write_u64(self.subject_id.0);

        let mut meta_buf = WireWriter::new();
        meta_buf.write_str_u32(&self.metadata.caller)?;
        meta_buf.write_str_u32(&self.metadata.model)?;
        meta_buf.write_str_u32(&self.metadata.chemistry)?;
        meta_buf.write_u8(u8::from(self.metadata.strand_normalized));
        meta_buf.write_u32(len_u32(contig_names.len(), "WMTHv2 contig table")?);
        for name in &contig_names {
            meta_buf.write_str_u32(name)?;
        }
        out.write_bytes_u32(meta_buf.as_slice())?;
        let header_crc = out.crc32();
        out.write_u32(header_crc);

        let mut index_entries: Vec<MethV2BlockIndexEntry> = Vec::new();
        for ((contig, mod_kind, haplotype), sites) in &self.tracks {
            if sites.is_empty() {
                continue;
            }
            let Some(&contig_idx) = contig_idx_map.get(contig.as_str()) else {
                continue;
            };
            let mut cursor = 0_usize;
            while let Some(first) = sites.get(cursor) {
                let window_idx = first.pos_0based / METH_BLOCK_SIZE_BP;
                let mut end = cursor.saturating_add(1);
                let mut prev_pos = first.pos_0based;
                while let Some(next) = sites.get(end) {
                    if next.pos_0based <= prev_pos {
                        return Err(CoreError::Codec(
                            "WMTHv2 sites must be strictly ascending".to_owned(),
                        ));
                    }
                    if next.pos_0based / METH_BLOCK_SIZE_BP != window_idx {
                        break;
                    }
                    prev_pos = next.pos_0based;
                    end = end.saturating_add(1);
                }
                let block_sites = sites.get(cursor..end).unwrap_or_default();
                let compressed = encode_soa_block(window_idx, block_sites)?;
                let payload = if let Some(cr) = cryptor {
                    let aad = block_aad(self.subject_id, contig, *mod_kind, *haplotype, window_idx);
                    cr.encrypt_with_aad(self.subject_id, &compressed, &aad)?
                } else {
                    compressed
                };
                let byte_offset =
                    u64::try_from(out.len()).map_err(|_| CoreError::IntegerOverflow {
                        context: "WMTHv2 block offset",
                    })?;
                let byte_len = len_u32(payload.len(), "WMTHv2 block len")?;
                let block_crc32 = crc32fast_hash(&payload);
                out.write_raw(&payload);
                index_entries.push(MethV2BlockIndexEntry {
                    contig_idx,
                    mod_kind: *mod_kind,
                    haplotype: *haplotype,
                    window_idx,
                    site_count: len_u32(block_sites.len(), "WMTHv2 block site count")?,
                    byte_offset,
                    byte_len,
                    block_crc32,
                });
                cursor = end;
            }
        }

        index_entries.sort_by_key(|e| (e.contig_idx, e.mod_kind, e.haplotype, e.window_idx));
        let index_offset = u64::try_from(out.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "WMTHv2 index offset",
        })?;
        let mut idx_writer =
            WireWriter::with_capacity(index_entries.len().saturating_mul(INDEX_ENTRY_LEN) + 4);
        idx_writer.write_u32(len_u32(index_entries.len(), "WMTHv2 index entry count")?);
        for e in &index_entries {
            idx_writer.write_u32(e.contig_idx);
            idx_writer.write_u8(e.mod_kind as u8);
            idx_writer.write_u8(e.haplotype as u8);
            idx_writer.write_u16(0);
            idx_writer.write_u32(e.window_idx);
            idx_writer.write_u32(e.site_count);
            idx_writer.write_u64(e.byte_offset);
            idx_writer.write_u32(e.byte_len);
            idx_writer.write_u32(e.block_crc32);
        }
        let index_crc32 = idx_writer.crc32();
        let index_len =
            u64::try_from(idx_writer.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "WMTHv2 index len",
            })?;
        out.write_raw(idx_writer.as_slice());
        out.write_u64(index_offset);
        out.write_u64(index_len);
        out.write_u32(index_crc32);
        out.write_raw(&TRAILER_MAGIC_V2);
        Ok(out.into_bytes())
    }
}

/// Random-access `O(1)`-seek reader for a `WMTH\x02` per-person file.
#[derive(Debug)]
pub struct MethV2Reader {
    file: File,
    pub flags: u32,
    pub subject_id: GlobalSubjectId,
    pub metadata: MethV2Metadata,
    pub contigs: Vec<String>,
    contig_lookup: BTreeMap<String, u32>,
    index: Vec<MethV2BlockIndexEntry>,
    /// Number of blocks decoded by this reader instance (useful for `O(1)` seek tests).
    blocks_decoded: u64,
}

impl MethV2Reader {
    /// Opens a `WMTH\x02` file, reading only the header, trailer, and block index (0 data blocks).
    ///
    /// # Errors
    /// Returns [`CoreError`] on I/O, magic, CRC, or truncation errors.
    pub fn open(path: &Path) -> Result<Self, CoreError> {
        let mut file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
        let file_len = file
            .metadata()
            .map_err(|e| CoreError::Storage(format!("stat {}: {e}", path.display())))?
            .len();
        if file_len < 24 + TRAILER_LEN {
            return Err(CoreError::Codec(format!(
                "truncated WMTHv2 file {}",
                path.display()
            )));
        }

        // 1. Read fixed 24-byte EOF trailer.
        file.seek(SeekFrom::Start(file_len.saturating_sub(TRAILER_LEN)))
            .map_err(|e| CoreError::Storage(format!("seek trailer {}: {e}", path.display())))?;
        let mut trailer = [0_u8; 24];
        file.read_exact(&mut trailer)
            .map_err(|e| CoreError::Storage(format!("read trailer {}: {e}", path.display())))?;
        let mut tcur = WireCursor::new(&trailer);
        let index_offset = tcur.read_u64()?;
        let index_len = tcur.read_u64()?;
        let index_crc32 = tcur.read_u32()?;
        let trailer_magic = tcur.read_array::<4>()?;
        if trailer_magic != TRAILER_MAGIC_V2 {
            return Err(CoreError::Codec("invalid WMTHv2 trailer magic".to_owned()));
        }
        if index_len > MAX_INDEX_BYTES
            || index_offset.saturating_add(index_len) > file_len.saturating_sub(TRAILER_LEN)
        {
            return Err(CoreError::Codec(
                "WMTHv2 index range out of bounds".to_owned(),
            ));
        }

        // 2. Read header (`magic + flags + subject_id + meta_len + meta + header_crc`).
        file.seek(SeekFrom::Start(0))
            .map_err(|e| CoreError::Storage(format!("seek header {}: {e}", path.display())))?;
        let mut fixed_hdr = [0_u8; 24];
        file.read_exact(&mut fixed_hdr)
            .map_err(|e| CoreError::Storage(format!("read header {}: {e}", path.display())))?;
        CoreError::reject_newer(MAGIC_METH_V2, &fixed_hdr)?;
        let mut hcur = WireCursor::new(&fixed_hdr);
        hcur.expect_magic(MAGIC_METH_V2)?;
        let flags = hcur.read_u32()?;
        let subject_id = GlobalSubjectId(hcur.read_u64()?);
        let meta_len = hcur.read_u32()?;
        if u64::from(meta_len) > MAX_INDEX_BYTES
            || 24_u64.saturating_add(u64::from(meta_len)).saturating_add(4) > index_offset
        {
            return Err(CoreError::Codec(
                "WMTHv2 metadata length out of bounds".to_owned(),
            ));
        }
        let meta_len_usize = usize::try_from(meta_len).map_err(|_| CoreError::IntegerOverflow {
            context: "WMTHv2 meta_len",
        })?;
        let mut meta_and_crc = vec![0_u8; meta_len_usize.saturating_add(4)];
        file.read_exact(&mut meta_and_crc)
            .map_err(|e| CoreError::Storage(format!("read meta {}: {e}", path.display())))?;
        let (meta_bytes, crc_bytes) = meta_and_crc.split_at(meta_len_usize);
        let stored_hdr_crc = u32::from_le_bytes(
            crc_bytes
                .try_into()
                .map_err(|_| CoreError::Codec("truncated WMTHv2 header CRC".to_owned()))?,
        );
        let mut hdr_crc_buf = Vec::with_capacity(24_usize.saturating_add(meta_len_usize));
        hdr_crc_buf.extend_from_slice(&fixed_hdr);
        hdr_crc_buf.extend_from_slice(meta_bytes);
        verify_crc32(&hdr_crc_buf, stored_hdr_crc)?;

        let (metadata, contigs, contig_lookup) = parse_header_meta(meta_bytes)?;

        // 3. Read and verify block index.
        file.seek(SeekFrom::Start(index_offset))
            .map_err(|e| CoreError::Storage(format!("seek index {}: {e}", path.display())))?;
        let index_len_usize =
            usize::try_from(index_len).map_err(|_| CoreError::IntegerOverflow {
                context: "WMTHv2 index_len",
            })?;
        let mut idx_bytes = vec![0_u8; index_len_usize];
        file.read_exact(&mut idx_bytes)
            .map_err(|e| CoreError::Storage(format!("read index {}: {e}", path.display())))?;
        verify_crc32(&idx_bytes, index_crc32)?;
        let index = parse_index_bytes(&idx_bytes, index_offset)?;

        Ok(Self {
            file,
            flags,
            subject_id,
            metadata,
            contigs,
            contig_lookup,
            index,
            blocks_decoded: 0,
        })
    }

    /// Returns `true` if blocks in this file are per-block AEAD encrypted.
    #[must_use]
    pub const fn is_encrypted(&self) -> bool {
        (self.flags & METH_V2_FLAG_ENCRYPTED) != 0
    }

    /// Total number of `64 kb` blocks in the file index.
    #[must_use]
    pub const fn block_count(&self) -> usize {
        self.index.len()
    }

    /// Cumulative number of blocks read and decoded by this reader instance.
    #[must_use]
    pub const fn blocks_decoded(&self) -> u64 {
        self.blocks_decoded
    }

    /// Reads sites in `[start_0based, end_0based_excl)` on `contig` using `O(1)` block seeks.
    ///
    /// Fails closed if the file is encrypted and `cryptor` is `None`.
    ///
    /// # Errors
    /// Returns [`CoreError`] on missing key, decryption/CRC failure, or I/O error.
    pub fn read_region(
        &mut self,
        contig: &str,
        start_0based: u32,
        end_0based_excl: u32,
        mod_filter: Option<MethV2ModKind>,
        hap_filter: Option<MethV2Haplotype>,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<BTreeMap<(MethV2ModKind, MethV2Haplotype), Vec<MethV2Site>>, CoreError> {
        let mut out: BTreeMap<(MethV2ModKind, MethV2Haplotype), Vec<MethV2Site>> = BTreeMap::new();
        if start_0based >= end_0based_excl {
            return Ok(out);
        }
        let Some(&contig_idx) = self.contig_lookup.get(contig) else {
            return Ok(out);
        };
        let win_lo = start_0based / METH_BLOCK_SIZE_BP;
        let win_hi = end_0based_excl.saturating_sub(1) / METH_BLOCK_SIZE_BP;

        // Binary search to the first entry for `contig_idx`.
        let start_idx = self.index.partition_point(|e| e.contig_idx < contig_idx);
        let matching: Vec<MethV2BlockIndexEntry> = self
            .index
            .get(start_idx..)
            .unwrap_or_default()
            .iter()
            .take_while(|e| e.contig_idx == contig_idx)
            .filter(|e| {
                e.window_idx >= win_lo
                    && e.window_idx <= win_hi
                    && mod_filter.is_none_or(|m| m == e.mod_kind)
                    && hap_filter.is_none_or(|h| h == e.haplotype)
            })
            .copied()
            .collect();

        for entry in matching {
            let sites = self.read_block(&entry, contig, cryptor)?;
            let dst = out.entry((entry.mod_kind, entry.haplotype)).or_default();
            for s in sites {
                if s.pos_0based >= start_0based && s.pos_0based < end_0based_excl {
                    dst.push(s);
                }
            }
        }
        Ok(out)
    }

    /// Reads all tracks and sites in the file.
    ///
    /// # Errors
    /// Returns [`CoreError`] on missing key, decryption/CRC failure, or I/O error.
    pub fn read_all(
        &mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<MethV2SubjectData, CoreError> {
        let mut tracks: BTreeMap<MethV2TrackKey, Vec<MethV2Site>> = BTreeMap::new();
        let entries = self.index.clone();
        for entry in entries {
            let contig = self
                .contigs
                .get(usize::try_from(entry.contig_idx).unwrap_or(usize::MAX))
                .cloned()
                .ok_or_else(|| CoreError::Codec("WMTHv2 invalid contig_idx".to_owned()))?;
            let sites = self.read_block(&entry, &contig, cryptor)?;
            tracks
                .entry((contig, entry.mod_kind, entry.haplotype))
                .or_default()
                .extend(sites);
        }
        Ok(MethV2SubjectData {
            subject_id: self.subject_id,
            metadata: self.metadata.clone(),
            tracks,
        })
    }

    fn read_block(
        &mut self,
        entry: &MethV2BlockIndexEntry,
        contig: &str,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<MethV2Site>, CoreError> {
        if self.is_encrypted() && cryptor.is_none() {
            return Err(CoreError::Storage(
                "encrypted WMTHv2 methylation file cannot be read without the store keyring"
                    .to_owned(),
            ));
        }
        self.file
            .seek(SeekFrom::Start(entry.byte_offset))
            .map_err(|e| CoreError::Storage(format!("seek WMTHv2 block: {e}")))?;
        let len = usize::try_from(entry.byte_len).map_err(|_| CoreError::IntegerOverflow {
            context: "WMTHv2 block len",
        })?;
        let mut payload = vec![0_u8; len];
        self.file
            .read_exact(&mut payload)
            .map_err(|e| CoreError::Storage(format!("read WMTHv2 block: {e}")))?;
        verify_crc32(&payload, entry.block_crc32)?;
        let compressed = if self.is_encrypted() {
            let cr = cryptor.ok_or_else(|| {
                CoreError::Storage(
                    "encrypted WMTHv2 methylation file cannot be read without the store keyring"
                        .to_owned(),
                )
            })?;
            let aad = block_aad(
                self.subject_id,
                contig,
                entry.mod_kind,
                entry.haplotype,
                entry.window_idx,
            );
            cr.decrypt_with_aad(self.subject_id, &payload, &aad)?
        } else {
            payload
        };
        let sites = decode_soa_block(entry.window_idx, entry.site_count, &compressed)?;
        self.blocks_decoded = self.blocks_decoded.saturating_add(1);
        Ok(sites)
    }
}

fn crc32fast_hash(bytes: &[u8]) -> u32 {
    let mut w = WireWriter::with_capacity(bytes.len());
    w.write_raw(bytes);
    w.crc32()
}

pub(super) fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}
