//! The site index of a store: one independently readable block per `64 kb` window, so that a region
//! needs neither the other sites nor its allele identifiers. The blocks are in files of the format
//! below, which `alleles.wmeta` v4 lists, see [`mod@parts`]. Older releases have one such file, named
//! `alleles.wmeta`, and layers of annotations and coverage have it as a section.
//!
//! Layout, integers little-endian (`MAGIC_ALLELES_WMETA_V3 = b"WMTA\x03\x00\x00\x00"`):
//! - `magic[8] | directory_len(u32) | directory_crc32(u32) | directory | blocks`
//! - The directory has one 22-byte entry per window, ascending: `contig(u16) | window_idx(u32) |
//!   site_count(u32) | raw_len(u32) | packed_len(u32) | packed_crc32(u32)`. Blocks follow in the
//!   same order without gaps.
//! - A block is a Zstd frame of `allele_digest[32] | payload`. The digest is
//!   [`allele_list_digest`] of the block's alleles; the payload is a v2 payload, see
//!   [`crate::store_meta_v2`].

mod edit;
mod packed;
mod parts;
mod region;

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom};
use std::ops::Range;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use warptile_catalog::allele_list_digest;
use warptile_codec::zstd_decompress_exact;
use warptile_core::wire::{WireCursor, verify_crc32};
use warptile_core::{AlleleUid, ContigId, CoreError, WindowId};
use warptile_io::CohortVariantSite;

pub use self::edit::{edit, find};
pub use self::packed::{PackedBlock, RawBlock, pack_blocks};
pub use self::parts::{Changes, MAGIC_ALLELES_WMETA_V4, PARTS_DIR, write};
pub use self::region::{RegionSites, SiteBatch, sites_of};
use crate::store_meta_v2::{
    PendingSite, decode_alleles_wmeta_v2_payload, decode_v2_pending, encode_v2_payload,
    is_canonical_linear_uid, materialize_site,
};

/// Magic of `alleles.wmeta` v3 and of the files that v4 lists.
pub const MAGIC_ALLELES_WMETA_V3: [u8; 8] = *b"WMTA\x03\x00\x00\x00";

const DIGEST_LEN: usize = 32;
const ENTRY_LEN: usize = 22;
const HEADER_LEN: usize = 16;
/// Bytes between two blocks that are read with them.
const LARGEST_GAP: u64 = 1 << 16;
const MAX_BLOCK_BYTES: usize = 1 << 30;
/// Windows whose blocks are in memory together while many are decoded.
const WINDOWS_AT_ONCE: usize = 256;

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

    fn pack(self, window: WindowId) -> Result<PackedBlock<'static>, CoreError> {
        if self.raw.len() > MAX_BLOCK_BYTES {
            return Err(CoreError::IntegerOverflow {
                context: "size of the data of one window",
            });
        }
        packed::pack(&RawBlock {
            window,
            count: self.count,
            raw: self.raw,
        })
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

    /// The complete sites at some positions.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn sites_at(&self, positions: &BTreeSet<u32>) -> Result<Vec<CohortVariantSite>, CoreError> {
        let labels = self.labels()?;
        let here = labels.iter().filter(|s| positions.contains(&s.pos_0based));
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
    let blocks = per_window(sites, |window, sites| {
        let block = SiteBlock::for_storage(sites)?;
        Ok(RawBlock {
            window,
            count: block.count,
            raw: block.raw,
        })
    })?;
    pack_blocks(MAGIC_ALLELES_WMETA_V3, &blocks)
}

/// All windows of `sites`, which must be sorted, for [`write()`].
///
/// # Errors
/// Same as [`encode`].
pub fn all_windows(sites: &[CohortVariantSite]) -> Result<Changes, CoreError> {
    let blocks = per_window(sites, |window, sites| {
        Ok((window, Some(SiteBlock::for_storage(sites)?.pack(window)?)))
    })?;
    if !blocks.is_sorted_by(|a, b| a.0 < b.0) {
        return Err(CoreError::Codec(
            "alleles.wmeta sites must be sorted by position".to_owned(),
        ));
    }
    Ok(blocks.into_iter().collect())
}

fn per_window<T: Send>(
    sites: &[CohortVariantSite],
    encode: impl Fn(WindowId, &[CohortVariantSite]) -> Result<T, CoreError> + Sync,
) -> Result<Vec<T>, CoreError> {
    let windows: Vec<&[CohortVariantSite]> = sites
        .chunk_by(|a, b| window_of(a) == window_of(b))
        .collect();
    let windows = windows.par_iter();
    let windows = windows.filter_map(|sites| sites.first().map(|s| (window_of(s), *sites)));
    windows
        .map(|(window, sites)| encode(window, sites))
        .collect()
}

/// Splits a v3 file into its directory and its blocks.
fn parse(bytes: &[u8]) -> Result<(Vec<SiteEntry>, &[u8]), CoreError> {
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
    Ok((entries, body))
}

/// Decodes all sites of a v3 file.
///
/// # Errors
/// Returns magic, checksum or decoding errors.
pub fn decode(bytes: &[u8]) -> Result<Vec<CohortVariantSite>, CoreError> {
    let (entries, body) = parse(bytes)?;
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

    /// The compressed block in `bytes`, which start at block offset `base`.
    fn packed_in<'a>(&self, bytes: &'a [u8], base: u64) -> Result<&'a [u8], CoreError> {
        let at = |offset: u64| usize::try_from(offset.saturating_sub(base)).unwrap_or(usize::MAX);
        bytes
            .get(at(self.packed.start)..at(self.packed.end))
            .ok_or_else(|| CoreError::Codec("alleles.wmeta is truncated".to_owned()))
    }

    fn unpack_raw(&self, bytes: &[u8], base: u64) -> Result<Vec<u8>, CoreError> {
        let packed = self.packed_in(bytes, base)?;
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

/// An open site index, or a section of blocks in another file, from which single windows are read.
pub struct SiteFile {
    /// Ascending by window. Their blocks are numbered through all files.
    entries: Vec<SiteEntry>,
    parts: Vec<SitePart>,
}

/// A file with blocks.
struct SitePart {
    /// `None` if it is opened for every read.
    file: Option<File>,
    path: PathBuf,
    /// Offset of the first block in the file.
    body: u64,
    /// The blocks in it, numbered through all files.
    packed: Range<u64>,
    /// Their [`SiteFile::entries`].
    entries: Range<usize>,
    /// Entry in the list of files, unless this is the only one.
    listed: Option<parts::PartRef>,
}

impl SitePart {
    /// Reads the blocks at `range`.
    fn read(&mut self, range: &Range<u64>) -> Result<Vec<u8>, CoreError> {
        let mut opened = None;
        let file = match &mut self.file {
            Some(file) => file,
            None => opened.insert(self.reopen()?),
        };
        let mut bytes = Vec::new();
        let start = range.start.saturating_sub(self.packed.start);
        file.seek(SeekFrom::Start(self.body.saturating_add(start)))
            .and_then(|_| {
                file.take(range.end.saturating_sub(range.start))
                    .read_to_end(&mut bytes)
            })
            .map_err(|e| storage_err(&self.path, &e))?;
        Ok(bytes)
    }
}

impl SiteFile {
    /// Opens the site index `path` and reads its directory; `None` if the file does not exist or
    /// has a format older than v3.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
    pub fn open(path: &Path) -> Result<Option<Self>, CoreError> {
        parts::open(path)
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
        let entries = decode_directory(&directory, crc)?;
        let part = SitePart {
            file: Some(file),
            path: path.to_owned(),
            body: offset
                .saturating_add(16)
                .saturating_add(directory_len.into()),
            packed: 0..entries.last().map_or(0, |e| e.packed.end),
            entries: 0..entries.len(),
            listed: None,
        };
        Ok(Some(Self {
            entries,
            parts: vec![part],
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

    /// Reads the block of `window`; `None` if it has no sites.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors.
    pub fn window(
        &mut self,
        window: WindowId,
    ) -> Result<Option<(SiteBytes, SiteEntry)>, CoreError> {
        let at = self.entries.binary_search_by_key(&window, |e| e.window);
        let Some(entry) = at.ok().and_then(|at| self.entries.get(at)).cloned() else {
            return Ok(None);
        };
        Ok(Some((self.read(std::slice::from_ref(&entry))?, entry)))
    }

    /// Reads the consecutive blocks of `entries`; [`SiteBytes::unpack`] decodes them.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors.
    pub fn read(&mut self, entries: &[SiteEntry]) -> Result<SiteBytes, CoreError> {
        // Ranges with the end of the part that they are in.
        let mut ranges: Vec<(Range<u64>, u64)> = Vec::new();
        for entry in entries {
            match ranges.last_mut() {
                Some((last, end))
                    if entry.packed.end <= *end
                        && entry.packed.start <= last.end.saturating_add(LARGEST_GAP) =>
                {
                    last.end = last.end.max(entry.packed.end);
                }
                _ => {
                    let end = self.part_of(entry).map_or(0, |part| part.packed.end);
                    ranges.push((entry.packed.clone(), end));
                }
            }
        }
        let mut runs = Vec::with_capacity(ranges.len());
        for (range, end) in ranges {
            let part = self.parts.partition_point(|part| part.packed.end < end);
            if let Some(part) = self.parts.get_mut(part) {
                runs.push((range.start, part.read(&range)?));
            }
        }
        Ok(SiteBytes { runs })
    }

    fn part_of(&self, entry: &SiteEntry) -> Option<&SitePart> {
        let at = self
            .parts
            .partition_point(|part| part.packed.end < entry.packed.end);
        self.parts.get(at)
    }

    /// Every site.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors, and checksum or decoding errors.
    pub fn sites(&mut self) -> Result<Vec<CohortVariantSite>, CoreError> {
        self.decode_all(SiteBlock::sites)
    }

    /// The identifiers of all alleles.
    ///
    /// # Errors
    /// Same as [`Self::sites`].
    pub fn alleles(&mut self) -> Result<Vec<AlleleUid>, CoreError> {
        self.decode_all(SiteBlock::alleles)
    }

    fn decode_all<T: Send>(
        &mut self,
        decode: impl Fn(&SiteBlock) -> Result<Vec<T>, CoreError> + Sync,
    ) -> Result<Vec<T>, CoreError> {
        let mut out = Vec::with_capacity(self.entries.iter().map(SiteEntry::count).sum());
        let entries = self.entries.clone();
        for entries in entries.chunks(WINDOWS_AT_ONCE) {
            let bytes = self.read(entries)?;
            let decoded: Vec<Vec<T>> = entries
                .par_iter()
                .map(|entry| decode(&bytes.unpack(entry)?))
                .collect::<Result<_, CoreError>>()?;
            out.extend(decoded.into_iter().flatten());
        }
        Ok(out)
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
    pub fn unpack(&self, entry: &SiteEntry) -> Result<SiteBlock, CoreError> {
        SiteBlock::from_raw(entry.count, self.unpack_raw(entry)?)
    }

    /// [`RawBlock::raw`] of `entry`, which must be among those that were read.
    ///
    /// # Errors
    /// Returns checksum or decompression errors.
    pub fn unpack_raw(&self, entry: &SiteEntry) -> Result<Vec<u8>, CoreError> {
        let (start, bytes) = self.run_of(entry);
        entry.unpack_raw(bytes, start)
    }

    fn run_of(&self, entry: &SiteEntry) -> (u64, &[u8]) {
        let after = self
            .runs
            .partition_point(|(start, _)| *start <= entry.packed.start);
        let run = after.checked_sub(1).and_then(|i| self.runs.get(i));
        run.map_or((0, &[][..]), |(start, bytes)| (*start, bytes))
    }

    /// The block of `entry` as it is, which must be among those that were read.
    fn packed(&self, entry: &SiteEntry) -> Result<PackedBlock<'_>, CoreError> {
        let (start, bytes) = self.run_of(entry);
        let bytes = entry.packed_in(bytes, start)?;
        verify_crc32(bytes, entry.crc32)?;
        Ok(PackedBlock {
            window: entry.window,
            count: entry.count,
            raw_len: entry.raw_len,
            crc32: entry.crc32,
            bytes: bytes.into(),
        })
    }
}

#[cfg(test)]
#[path = "store_sites_tests.rs"]
mod tests;
