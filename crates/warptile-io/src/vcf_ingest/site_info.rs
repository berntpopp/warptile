//! `INFO` of the lines of an import, held once for all samples.

use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::BTreeMap;

use rayon::prelude::*;
use warptile_capsule::SharedTags;
use warptile_core::wire::WireWriter;
use warptile_core::{CoreError, ExtTagValue};

#[cfg(test)]
use super::bulk_parse::{HeaderInfo, info_tags};

/// Encoded `INFO` up to which it is held as it is. More is compressed.
const MAX_PLAIN: usize = 256 * 1024 * 1024;
/// Encoded `INFO` after which a block ends.
const BLOCK_BYTES: usize = 1024 * 1024;
/// Number of lines encoded together into one shared buffer per Rayon task.
const ENCODE_CHUNK: usize = 256;
const ZSTD_LEVEL: i32 = 1;

thread_local! {
    static INFO_COMPRESSOR: RefCell<Option<zstd::bulk::Compressor<'static>>> =
        const { RefCell::new(None) };
    static INFO_DECOMPRESSOR: RefCell<Option<zstd::bulk::Decompressor<'static>>> =
        const { RefCell::new(None) };
}

fn decompress_info_block(packed: &[u8], len: usize) -> Result<Vec<u8>, CoreError> {
    INFO_DECOMPRESSOR.with(|cell| {
        if let Ok(mut guard) = cell.try_borrow_mut() {
            if guard.is_none() {
                let created = zstd::bulk::Decompressor::new()
                    .map_err(|e| CoreError::Codec(format!("INFO decompressor init failed: {e}")))?;
                *guard = Some(created);
            }
            if let Some(decompressor) = guard.as_mut() {
                return decompressor
                    .decompress(packed, len)
                    .map_err(|e| CoreError::Codec(format!("INFO decompression failed: {e}")));
            }
        }
        zstd::bulk::decompress(packed, len)
            .map_err(|e| CoreError::Codec(format!("INFO decompression failed: {e}")))
    })
}

fn compress_info_block(plain: &[u8]) -> Result<Vec<u8>, CoreError> {
    INFO_COMPRESSOR.with(|cell| {
        if let Ok(mut guard) = cell.try_borrow_mut() {
            if guard.is_none() {
                let created = zstd::bulk::Compressor::new(ZSTD_LEVEL)
                    .map_err(|e| CoreError::Codec(format!("INFO compressor init failed: {e}")))?;
                *guard = Some(created);
            }
            if let Some(compressor) = guard.as_mut() {
                return compressor
                    .compress(plain)
                    .map_err(|e| CoreError::Codec(format!("INFO compression failed: {e}")));
            }
        }
        zstd::bulk::compress(plain, ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("INFO compression failed: {e}")))
    })
}

/// Encoded `INFO` tags of each site.
#[derive(Debug)]
pub(super) struct SiteInfo {
    sites: Vec<SiteTags>,
    blocks: Vec<Block>,
    open: Vec<u8>,
    total: usize,
    pub(super) max_plain: usize,
    pub(super) block_bytes: usize,
}

#[derive(Debug, Clone, Copy)]
struct SiteTags {
    block: u32,
    start: u32,
    len: u32,
    count: u32,
    /// Length of the `INFO` column.
    text: u32,
}

#[derive(Debug)]
enum Block {
    Plain(Vec<u8>),
    Packed(Vec<u8>, usize),
}

struct EncodedEntry {
    start: usize,
    len: usize,
    count: usize,
    text: usize,
}

/// Blocks with the `INFO` of some sites, see [`SiteInfo::load`].
pub(super) struct LoadedInfo<'a> {
    info: &'a SiteInfo,
    blocks: BTreeMap<u32, Cow<'a, [u8]>>,
}

fn to_u32(n: usize) -> Result<u32, CoreError> {
    u32::try_from(n).map_err(|_| CoreError::IntegerOverflow {
        context: "INFO of the sites of an import (u32)",
    })
}

fn to_usize(n: u32) -> usize {
    usize::try_from(n).unwrap_or(usize::MAX)
}

impl Default for SiteInfo {
    fn default() -> Self {
        Self {
            sites: Vec::new(),
            blocks: Vec::new(),
            open: Vec::new(),
            total: 0,
            max_plain: MAX_PLAIN,
            block_bytes: BLOCK_BYTES,
        }
    }
}

impl SiteInfo {
    /// Adds pre-parsed `INFO` tags `(info_text_len, tags)` of consecutive lines. Returns the site
    /// number of each line, `None` for a line without tags.
    pub(super) fn add_tags(
        &mut self,
        lines: &[(usize, &[(String, ExtTagValue)])],
    ) -> Result<Vec<Option<usize>>, CoreError> {
        let encode_chunk = |chunk: &[(usize, &[(String, ExtTagValue)])]| {
            let mut w = WireWriter::with_capacity(chunk.len().saturating_mul(64));
            let mut entries = Vec::with_capacity(chunk.len());
            for &(text, tags) in chunk {
                if tags.is_empty() {
                    entries.push(EncodedEntry {
                        start: 0,
                        len: 0,
                        count: 0,
                        text,
                    });
                    continue;
                }
                let start = w.len();
                SharedTags::encode_into(&mut w, tags)?;
                entries.push(EncodedEntry {
                    start,
                    len: w.len().saturating_sub(start),
                    count: tags.len(),
                    text,
                });
            }
            Ok((w.into_bytes(), entries))
        };
        let chunks: Vec<(Vec<u8>, Vec<EncodedEntry>)> =
            if lines.len() <= ENCODE_CHUNK || rayon::current_thread_index().is_some() {
                lines
                    .chunks(ENCODE_CHUNK)
                    .map(encode_chunk)
                    .collect::<Result<_, CoreError>>()?
            } else {
                lines
                    .par_chunks(ENCODE_CHUNK)
                    .map(encode_chunk)
                    .collect::<Result<_, CoreError>>()?
            };

        let mut out = Vec::with_capacity(lines.len());
        for (buf, entries) in chunks {
            for entry in entries {
                if entry.count == 0 {
                    out.push(None);
                    continue;
                }
                let end = entry.start.saturating_add(entry.len);
                let bytes = buf.get(entry.start..end).unwrap_or_default();
                if !self.open.is_empty()
                    && self.open.len().saturating_add(bytes.len()) > self.block_bytes
                {
                    self.close_block()?;
                }
                out.push(Some(self.sites.len()));
                self.sites.push(SiteTags {
                    block: to_u32(self.blocks.len())?,
                    start: to_u32(self.open.len())?,
                    len: to_u32(bytes.len())?,
                    count: to_u32(entry.count)?,
                    text: to_u32(entry.text)?,
                });
                self.open.extend_from_slice(bytes);
            }
        }
        Ok(out)
    }

    /// Parses and adds the `INFO` columns of consecutive lines.
    #[cfg(test)]
    pub(super) fn add_lines(
        &mut self,
        lines: &[&str],
        header: &HeaderInfo,
    ) -> Result<Vec<Option<usize>>, CoreError> {
        let parsed: Vec<(usize, Vec<(String, ExtTagValue)>)> = lines
            .par_iter()
            .map(|info| (info.len(), info_tags(info, header)))
            .collect();
        let slices: Vec<(usize, &[(String, ExtTagValue)])> = parsed
            .iter()
            .map(|(len, tags)| (*len, tags.as_slice()))
            .collect();
        self.add_tags(&slices)
    }

    /// Must follow the last [`Self::add_tags`].
    pub(super) fn finish(&mut self) -> Result<(), CoreError> {
        self.close_block()
    }

    fn close_block(&mut self) -> Result<(), CoreError> {
        if self.open.is_empty() {
            return Ok(());
        }
        let mut plain = std::mem::take(&mut self.open);
        self.total = self.total.saturating_add(plain.len());
        self.blocks.push(if self.total > self.max_plain {
            let packed = compress_info_block(&plain)?;
            Block::Packed(packed, plain.len())
        } else {
            plain.shrink_to_fit();
            Block::Plain(plain)
        });
        Ok(())
    }

    pub(super) const fn is_empty(&self) -> bool {
        self.sites.is_empty()
    }

    /// Length of the `INFO` column of `site`.
    pub(super) fn text_len(&self, site: usize) -> usize {
        self.sites.get(site).map_or(0, |s| to_usize(s.text))
    }

    /// Makes the tags of `sites` available.
    pub(super) fn load(
        &self,
        sites: impl Iterator<Item = usize>,
    ) -> Result<LoadedInfo<'_>, CoreError> {
        let mut blocks = BTreeMap::new();
        let mut last = None;
        for tags in sites.filter_map(|site| self.sites.get(site)) {
            if last == Some(tags.block) || blocks.contains_key(&tags.block) {
                continue;
            }
            last = Some(tags.block);
            let bytes = match self.blocks.get(to_usize(tags.block)) {
                Some(Block::Plain(bytes)) => Cow::Borrowed(bytes.as_slice()),
                Some(Block::Packed(packed, len)) => {
                    Cow::Owned(decompress_info_block(packed, *len)?)
                }
                None => return Err(CoreError::Codec("INFO of a site is missing".to_owned())),
            };
            blocks.insert(tags.block, bytes);
        }
        Ok(LoadedInfo { info: self, blocks })
    }
}

impl LoadedInfo<'_> {
    /// The tags of `site`, which come after the first `at` tags of its record.
    pub(super) fn tags(&self, site: usize, at: usize) -> Result<SharedTags<'_>, CoreError> {
        let missing = || CoreError::Codec("INFO of a site is missing".to_owned());
        let tags = self.info.sites.get(site).ok_or_else(missing)?;
        let start = to_usize(tags.start);
        let end = start.saturating_add(to_usize(tags.len));
        let block = self.blocks.get(&tags.block).ok_or_else(missing)?;
        Ok(SharedTags {
            at,
            count: to_usize(tags.count),
            encoded: block.get(start..end).ok_or_else(missing)?,
        })
    }

    /// As [`Self::tags`], decoded.
    pub(super) fn decoded(&self, site: usize) -> Result<Vec<(String, ExtTagValue)>, CoreError> {
        self.tags(site, 0)?.decode()
    }
}
