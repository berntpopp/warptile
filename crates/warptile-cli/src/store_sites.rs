//! `alleles.wmeta` v3: the sites of a store in one independently readable block per `64 kb`
//! window, so that a region needs neither the rest of the file nor its allele identifiers.
//!
//! Layout, integers little-endian (`MAGIC_ALLELES_WMETA_V3 = b"WMTA\x03\x00\x00\x00"`):
//! - `magic[8] | directory_len(u32) | directory_crc32(u32) | directory | blocks`
//! - The directory has one 22-byte entry per window, ascending: `contig(u16) | window_idx(u32) |
//!   site_count(u32) | raw_len(u32) | packed_len(u32) | packed_crc32(u32)`. Blocks follow in the
//!   same order without gaps.
//! - A block is a Zstd frame of `allele_digest[32] | payload`. The digest is
//!   [`allele_list_digest`] of the block's alleles; the payload is a v2 payload, see
//!   [`crate::store_meta_v2`].

use std::fs::File;
use std::io::{ErrorKind, Read as _, Seek as _, SeekFrom};
use std::ops::Range;
use std::path::Path;

use rayon::prelude::*;
use warptile_catalog::allele_list_digest;
use warptile_codec::zstd_decompress_exact;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{AlleleUid, ContigId, CoreError, WindowId};
use warptile_io::CohortVariantSite;

use crate::store_meta_bin::ALLELES_WMETA_ZSTD_LEVEL;
use crate::store_meta_v2::{
    PendingSite, decode_alleles_wmeta_v2_payload, decode_v2_pending, encode_v2_payload,
    is_canonical_linear_uid, materialize_site,
};

/// Magic of `alleles.wmeta` v3.
pub const MAGIC_ALLELES_WMETA_V3: [u8; 8] = *b"WMTA\x03\x00\x00\x00";

const DIGEST_LEN: usize = 32;
const ENTRY_LEN: usize = 22;
const HEADER_LEN: usize = 16;
/// Bytes between two blocks that are read with them.
const LARGEST_GAP: u64 = 1 << 16;
const MAX_BLOCK_BYTES: usize = 1 << 30;

/// Window of a site.
pub fn window_of(site: &CohortVariantSite) -> WindowId {
    WindowId::from_linear_pos(site.contig, site.pos_0based).0
}

fn to_u32(value: usize) -> Result<u32, CoreError> {
    u32::try_from(value).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta v3 length (u32)",
    })
}

fn to_usize(value: u32) -> Result<usize, CoreError> {
    usize::try_from(value).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta v3 length (usize)",
    })
}

/// Decompressed sites of one window.
pub struct SiteBlock {
    count: usize,
    digest: [u8; DIGEST_LEN],
    /// Digest, then payload.
    raw: Vec<u8>,
}

impl SiteBlock {
    /// Holds sites that are already in memory, which must be sorted.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unsorted sites.
    pub fn from_sites(sites: &[CohortVariantSite]) -> Result<Self, CoreError> {
        Self::encode(sites, &vec![false; sites.len()])
    }

    /// Same as [`Self::from_sites`], in the smallest form.
    ///
    /// # Errors
    /// Same as [`Self::from_sites`].
    pub fn for_storage(sites: &[CohortVariantSite]) -> Result<Self, CoreError> {
        let computed: Vec<bool> = sites.iter().map(is_canonical_linear_uid).collect();
        Self::encode(sites, &computed)
    }

    fn encode(sites: &[CohortVariantSite], is_computed: &[bool]) -> Result<Self, CoreError> {
        let digest = allele_list_digest(sites.iter().map(|s| &s.allele_uid));
        let mut raw = digest.to_vec();
        if !sites.is_empty() {
            raw.extend_from_slice(encode_v2_payload(sites, is_computed)?.as_slice());
        }
        Ok(Self {
            count: sites.len(),
            digest,
            raw,
        })
    }

    /// Reads what [`Self::raw`] gave for `count` sites.
    ///
    /// # Errors
    /// Returns [`CoreError`] for data shorter than a digest.
    pub fn from_raw(count: usize, raw: Vec<u8>) -> Result<Self, CoreError> {
        Ok(Self {
            count,
            digest: WireCursor::new(&raw).read_array()?,
            raw,
        })
    }

    /// Digest and encoded sites.
    pub fn raw(&self) -> &[u8] {
        &self.raw
    }

    /// Number of sites.
    pub const fn count(&self) -> usize {
        self.count
    }

    /// [`allele_list_digest`] of the sites.
    pub const fn digest(&self) -> &[u8; DIGEST_LEN] {
        &self.digest
    }

    fn payload(&self) -> &[u8] {
        self.raw.get(DIGEST_LEN..).unwrap_or_default()
    }

    /// Positions and alleles in order, without the cost of computing identifiers.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn labels(&self) -> Result<Vec<PendingSite<'_>>, CoreError> {
        decode_v2_pending(self.payload(), self.count)
    }

    /// The complete sites at one position.
    ///
    /// # Errors
    /// Returns decoding errors.
    fn sites_at(&self, pos_0based: u32) -> Result<Vec<CohortVariantSite>, CoreError> {
        let labels = self.labels()?;
        let here = labels.iter().filter(|s| s.pos_0based == pos_0based);
        here.map(materialize_site).collect()
    }

    /// The identifiers of the alleles in order.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn alleles(&self) -> Result<Vec<AlleleUid>, CoreError> {
        let labels = self.labels()?;
        let sites = labels.iter().map(materialize_site);
        sites.map(|site| Ok(site?.allele_uid)).collect()
    }

    /// The complete sites in order.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn sites(&self) -> Result<Vec<CohortVariantSite>, CoreError> {
        decode_alleles_wmeta_v2_payload(self.payload(), self.count)
    }
}

/// Encodes `sites`, which must be sorted by `(contig, pos_0based, allele_uid)`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for unsorted sites or [`CoreError::IntegerOverflow`] if a window
/// is too large.
pub fn encode(sites: &[CohortVariantSite]) -> Result<Vec<u8>, CoreError> {
    let windows: Vec<&[CohortVariantSite]> = sites
        .chunk_by(|a, b| window_of(a) == window_of(b))
        .collect();
    let blocks: Vec<RawBlock> = windows
        .par_iter()
        .filter_map(|sites| sites.first().map(|first| (window_of(first), sites)))
        .map(|(window, sites)| {
            let block = SiteBlock::for_storage(sites)?;
            Ok(RawBlock {
                window,
                count: block.count,
                raw: block.raw,
            })
        })
        .collect::<Result<_, CoreError>>()?;
    pack_blocks(MAGIC_ALLELES_WMETA_V3, &blocks)
}

/// Uncompressed data of one window with `count` sites.
pub struct RawBlock {
    /// Window of the sites.
    pub window: WindowId,
    /// Number of sites.
    pub count: usize,
    /// Content before compression.
    pub raw: Vec<u8>,
}

/// Compresses `blocks` and writes them after a directory, as described for this module.
///
/// # Errors
/// Returns [`CoreError::Codec`] for blocks that do not ascend by window or
/// [`CoreError::IntegerOverflow`] if one is too large.
pub fn pack_blocks(magic: [u8; 8], blocks: &[RawBlock]) -> Result<Vec<u8>, CoreError> {
    if !blocks.is_sorted_by(|a, b| a.window < b.window) {
        return Err(CoreError::Codec(
            "alleles.wmeta sites must be sorted by position".to_owned(),
        ));
    }
    // The reader would refuse it.
    if blocks.iter().any(|block| block.raw.len() > MAX_BLOCK_BYTES) {
        return Err(CoreError::IntegerOverflow {
            context: "size of the data of one window",
        });
    }
    let packed: Vec<Vec<u8>> = blocks
        .par_iter()
        .map(|block| {
            zstd::bulk::compress(&block.raw, ALLELES_WMETA_ZSTD_LEVEL)
                .map_err(|e| CoreError::Codec(format!("compress alleles.wmeta: {e}")))
        })
        .collect::<Result<_, CoreError>>()?;
    let mut directory = WireWriter::with_capacity(blocks.len().saturating_mul(ENTRY_LEN));
    for (block, packed) in blocks.iter().zip(&packed) {
        directory.write_u16(block.window.contig.0);
        directory.write_u32(block.window.window_idx);
        directory.write_u32(to_u32(block.count)?);
        directory.write_u32(to_u32(block.raw.len())?);
        directory.write_u32(to_u32(packed.len())?);
        directory.write_u32(crc32(packed));
    }
    let body: usize = packed.iter().map(Vec::len).sum();
    let mut out = WireWriter::with_capacity(HEADER_LEN + directory.len() + body);
    out.write_raw(&magic);
    out.write_u32(to_u32(directory.len())?);
    out.write_u32(directory.crc32());
    out.write_raw(directory.as_slice());
    for packed in &packed {
        out.write_raw(packed);
    }
    Ok(out.into_bytes())
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut w = WireWriter::with_capacity(bytes.len());
    w.write_raw(bytes);
    w.crc32()
}

/// Decodes all sites of a v3 file.
///
/// # Errors
/// Returns magic, checksum or decoding errors.
pub fn decode(bytes: &[u8]) -> Result<Vec<CohortVariantSite>, CoreError> {
    let mut cur = WireCursor::new(bytes);
    cur.expect_magic(MAGIC_ALLELES_WMETA_V3)?;
    let directory_len = to_usize(cur.read_u32()?)?;
    let crc = cur.read_u32()?;
    let entries = decode_directory(cur.read_slice(directory_len)?, crc)?;
    let body = cur.read_slice(cur.remaining())?;
    let expected = entries.last().map_or(0, |e| e.packed.end);
    if u64::try_from(body.len()).ok() != Some(expected) {
        return Err(CoreError::Codec(format!(
            "alleles.wmeta holds {} bytes of sites, its directory lists {expected}",
            body.len()
        )));
    }
    let per_window: Vec<Vec<CohortVariantSite>> = entries
        .par_iter()
        .map(|entry| entry.unpack(body, 0)?.sites())
        .collect::<Result<_, CoreError>>()?;
    Ok(per_window.into_iter().flatten().collect())
}

/// Directory entry of one window.
#[derive(Debug, Clone)]
pub struct SiteEntry {
    /// Window of the sites.
    pub window: WindowId,
    count: usize,
    raw_len: usize,
    /// Compressed bytes, relative to the first block.
    packed: Range<u64>,
    crc32: u32,
}

impl SiteEntry {
    /// Number of sites.
    pub const fn count(&self) -> usize {
        self.count
    }

    /// Unpacks the sites from `bytes`, which start at block offset `base`.
    fn unpack(&self, bytes: &[u8], base: u64) -> Result<SiteBlock, CoreError> {
        SiteBlock::from_raw(self.count, self.unpack_raw(bytes, base)?)
    }

    fn unpack_raw(&self, bytes: &[u8], base: u64) -> Result<Vec<u8>, CoreError> {
        let at = |offset: u64| usize::try_from(offset.saturating_sub(base)).unwrap_or(usize::MAX);
        let packed = bytes
            .get(at(self.packed.start)..at(self.packed.end))
            .ok_or_else(|| CoreError::Codec("alleles.wmeta is truncated".to_owned()))?;
        verify_crc32(packed, self.crc32)?;
        zstd_decompress_exact(packed, self.raw_len, usize::MAX, "alleles.wmeta block")
    }
}

fn decode_directory(bytes: &[u8], crc: u32) -> Result<Vec<SiteEntry>, CoreError> {
    verify_crc32(bytes, crc)?;
    let mut cur = WireCursor::new(bytes);
    let mut entries: Vec<SiteEntry> = Vec::with_capacity(bytes.len() / ENTRY_LEN);
    let mut start = 0_u64;
    while !cur.is_eof() {
        let window = WindowId {
            contig: ContigId(cur.read_u16()?),
            window_idx: cur.read_u32()?,
        };
        let count = to_usize(cur.read_u32()?)?;
        let raw_len = to_usize(cur.read_u32()?)?;
        let end = start.saturating_add(u64::from(cur.read_u32()?));
        let crc32 = cur.read_u32()?;
        if raw_len > MAX_BLOCK_BYTES || entries.last().is_some_and(|e| e.window >= window) {
            return Err(CoreError::Codec(
                "alleles.wmeta directory is inconsistent".to_owned(),
            ));
        }
        entries.push(SiteEntry {
            window,
            count,
            raw_len,
            packed: start..end,
            crc32,
        });
        start = end;
    }
    Ok(entries)
}

/// An open v3 file from which single windows are read.
pub struct SiteFile {
    file: File,
    /// Ascending by window.
    entries: Vec<SiteEntry>,
    /// Offset of the first block in the file.
    body: u64,
}

impl SiteFile {
    /// Opens `path` and reads its directory; `None` if the file does not exist or has an older
    /// format.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
    pub fn open(path: &Path) -> Result<Option<Self>, CoreError> {
        match File::open(path) {
            Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
            opened => {
                let file = opened.map_err(|e| storage_err(path, &e))?;
                Self::section(path, file, 0, MAGIC_ALLELES_WMETA_V3)
            }
        }
    }

    /// Reads the directory of what [`pack_blocks`] wrote at `offset` of `file`; `None` if there is
    /// other data.
    ///
    /// # Errors
    /// Same as [`Self::open`].
    pub fn section(
        path: &Path,
        mut file: File,
        offset: u64,
        magic: [u8; 8],
    ) -> Result<Option<Self>, CoreError> {
        let io_err = |e: std::io::Error| storage_err(path, &e);
        file.seek(SeekFrom::Start(offset)).map_err(io_err)?;
        let mut header = Vec::with_capacity(HEADER_LEN);
        file.by_ref()
            .take(16)
            .read_to_end(&mut header)
            .map_err(io_err)?;
        if !header.starts_with(&magic) {
            return Ok(None);
        }
        let mut cur = WireCursor::new(&header);
        cur.expect_magic(magic)?;
        let directory_len = cur.read_u32()?;
        let crc = cur.read_u32()?;
        let mut directory = Vec::new();
        file.by_ref()
            .take(u64::from(directory_len))
            .read_to_end(&mut directory)
            .map_err(io_err)?;
        Ok(Some(Self {
            entries: decode_directory(&directory, crc)?,
            file,
            body: offset
                .saturating_add(16)
                .saturating_add(directory_len.into()),
        }))
    }

    /// All windows with data, ascending.
    pub fn entries(&self) -> &[SiteEntry] {
        &self.entries
    }

    /// Entries of the windows of `contig` that overlap the 0-based half-open `range`.
    fn entries_in(&self, contig: ContigId, range: &Range<u32>) -> Vec<SiteEntry> {
        if range.is_empty() {
            return Vec::new();
        }
        let first = WindowId::from_linear_pos(contig, range.start).0;
        let last = WindowId::from_linear_pos(contig, range.end.saturating_sub(1)).0;
        self.entries
            .iter()
            .filter(|e| (first..=last).contains(&e.window))
            .cloned()
            .collect()
    }

    /// Reads the consecutive blocks of `entries`; [`SiteBytes::unpack`] decodes them.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors.
    pub fn read(&mut self, entries: &[SiteEntry]) -> Result<SiteBytes, CoreError> {
        let mut ranges: Vec<Range<u64>> = Vec::new();
        for entry in entries {
            match ranges.last_mut() {
                Some(last) if entry.packed.start <= last.end.saturating_add(LARGEST_GAP) => {
                    last.end = last.end.max(entry.packed.end);
                }
                _ => ranges.push(entry.packed.clone()),
            }
        }
        let mut runs = Vec::with_capacity(ranges.len());
        for Range { start, end } in ranges {
            let mut bytes = Vec::new();
            self.file
                .seek(SeekFrom::Start(self.body.saturating_add(start)))
                .and_then(|_| {
                    self.file
                        .by_ref()
                        .take(end.saturating_sub(start))
                        .read_to_end(&mut bytes)
                })
                .map_err(|e| storage_err(Path::new("alleles.wmeta"), &e))?;
            runs.push((start, bytes));
        }
        Ok(SiteBytes { runs })
    }
}

fn storage_err(path: &Path, e: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("read {}: {e}", path.display()))
}

/// Compressed blocks read by [`SiteFile::read`].
pub struct SiteBytes {
    /// Offset and content, ascending.
    runs: Vec<(u64, Vec<u8>)>,
}

impl SiteBytes {
    /// Decodes the block of `entry`, which must be among those that were read.
    ///
    /// # Errors
    /// Returns checksum or decoding errors.
    fn unpack(&self, entry: &SiteEntry) -> Result<SiteBlock, CoreError> {
        SiteBlock::from_raw(entry.count, self.unpack_raw(entry)?)
    }

    /// [`RawBlock::raw`] of `entry`, which must be among those that were read.
    ///
    /// # Errors
    /// Returns checksum or decompression errors.
    pub fn unpack_raw(&self, entry: &SiteEntry) -> Result<Vec<u8>, CoreError> {
        let after = self
            .runs
            .partition_point(|(start, _)| *start <= entry.packed.start);
        let run = after.checked_sub(1).and_then(|i| self.runs.get(i));
        let (start, bytes) = run.map_or((0, &[][..]), |(start, bytes)| (*start, bytes));
        entry.unpack_raw(bytes, start)
    }
}

/// Part of `sites`, which must be sorted, in `window`.
pub fn sites_of(sites: &[CohortVariantSite], window: WindowId) -> &[CohortVariantSite] {
    let lo = sites.partition_point(|s| window_of(s) < window);
    let hi = sites.partition_point(|s| window_of(s) <= window);
    sites.get(lo..hi).unwrap_or_default()
}

/// The sites of a store, read window by window.
pub enum RegionSites<'a> {
    /// Read on demand.
    File(SiteFile),
    /// All sites, sorted.
    Loaded(&'a [CohortVariantSite]),
}

/// Sites of a run of windows, see [`RegionSites::read`].
pub enum SiteBatch<'a> {
    /// Compressed blocks and their entries, ascending by window.
    Packed(SiteBytes, Vec<SiteEntry>),
    /// All sites, sorted.
    Loaded(&'a [CohortVariantSite]),
}

impl<'a> RegionSites<'a> {
    /// All windows that hold sites, ascending.
    pub fn all_windows(&self) -> Vec<WindowId> {
        match self {
            Self::File(file) => file.entries.iter().map(|e| e.window).collect(),
            Self::Loaded(sites) => {
                let mut windows: Vec<WindowId> = sites.iter().map(window_of).collect();
                windows.dedup();
                windows
            }
        }
    }

    /// All windows that hold sites, ascending, and a number that no `REF` in it has more bases than.
    pub fn longest_refs(&self) -> Vec<(WindowId, u64)> {
        let length = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
        match self {
            // Blocks spell out every base.
            Self::File(file) => {
                let entries = file.entries.iter();
                entries.map(|e| (e.window, length(e.raw_len))).collect()
            }
            Self::Loaded(sites) => {
                let mut out: Vec<(WindowId, u64)> = Vec::new();
                for site in *sites {
                    let (window, bases) = (window_of(site), length(site.ref_bases.len()));
                    match out.last_mut() {
                        Some((last, longest)) if *last == window => *longest = bases.max(*longest),
                        _ => out.push((window, bases)),
                    }
                }
                out
            }
        }
    }

    /// Number of sites.
    pub fn count(&self) -> usize {
        match self {
            Self::File(file) => file.entries.iter().map(SiteEntry::count).sum(),
            Self::Loaded(sites) => sites.len(),
        }
    }

    /// Windows of `contig` overlapping `range` that hold sites, ascending.
    pub fn windows(&self, contig: ContigId, range: &Range<u32>) -> Vec<WindowId> {
        match self {
            Self::File(file) => file
                .entries_in(contig, range)
                .iter()
                .map(|e| e.window)
                .collect(),
            Self::Loaded(sites) => {
                let before =
                    |pos| sites.partition_point(|s| (s.contig, s.pos_0based) < (contig, pos));
                let here = sites.get(before(range.start)..before(range.end));
                let mut windows: Vec<WindowId> =
                    here.unwrap_or_default().iter().map(window_of).collect();
                windows.dedup();
                windows
            }
        }
    }

    /// Sites at `pos` of `contig`, read from the block of its window alone.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors, and checksum or decoding errors.
    pub fn at(&mut self, contig: ContigId, pos: u32) -> Result<Vec<CohortVariantSite>, CoreError> {
        let window = WindowId::from_linear_pos(contig, pos).0;
        if self
            .windows(contig, &(pos..pos.saturating_add(1)))
            .is_empty()
        {
            return Ok(Vec::new());
        }
        self.read(window, window)?.window(window)?.sites_at(pos)
    }

    /// Reads the sites of all windows from `first` to `last` of one contig.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors.
    pub fn read(&mut self, first: WindowId, last: WindowId) -> Result<SiteBatch<'a>, CoreError> {
        self.read_where(|window| (first..=last).contains(&window))
    }

    /// Reads the sites of the windows for which `wanted` holds.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors.
    pub fn read_where(
        &mut self,
        wanted: impl Fn(WindowId) -> bool,
    ) -> Result<SiteBatch<'a>, CoreError> {
        match self {
            Self::File(file) => {
                let entries = file.entries.iter().filter(|e| wanted(e.window));
                let entries: Vec<SiteEntry> = entries.cloned().collect();
                Ok(SiteBatch::Packed(file.read(&entries)?, entries))
            }
            Self::Loaded(sites) => Ok(SiteBatch::Loaded(sites)),
        }
    }
}

impl SiteBatch<'_> {
    /// Sites of `window`, which must be among those that were read.
    ///
    /// # Errors
    /// Returns checksum or decoding errors.
    pub fn window(&self, window: WindowId) -> Result<SiteBlock, CoreError> {
        match self {
            Self::Packed(bytes, entries) => entries
                .iter()
                .find(|e| e.window == window)
                .map_or_else(|| SiteBlock::from_sites(&[]), |entry| bytes.unpack(entry)),
            Self::Loaded(sites) => SiteBlock::from_sites(sites_of(sites, window)),
        }
    }
}

#[cfg(test)]
#[path = "store_sites_tests.rs"]
mod tests;
