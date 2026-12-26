//! Adds sites to an encoded file. Only the blocks of their windows are decoded.

use std::borrow::Cow;

use rayon::prelude::*;
use warptile_core::CoreError;
use warptile_io::CohortVariantSite;

use super::packed::{PackedBlock, RawBlock, pack, write_file};
use super::{MAGIC_ALLELES_WMETA_V3, MAX_BLOCK_BYTES, SiteBlock, SiteEntry, parse, window_of};
use crate::store_meta_bin::sort_and_dedup_sites;

/// The v3 file `bytes` with the sites `added`, which must be sorted, or `None` if it has all of
/// them. The result is what [`super::encode`] gives for all sites. Of sites with the same allele,
/// the one in the file stays.
///
/// # Errors
/// Returns magic, checksum or decoding errors of the file, and errors of encoding a block.
pub fn merge(bytes: &[u8], added: &[CohortVariantSite]) -> Result<Option<Vec<u8>>, CoreError> {
    let (entries, body) = parse(bytes)?;
    let groups: Vec<&[CohortVariantSite]> = added
        .chunk_by(|a, b| window_of(a) == window_of(b))
        .collect();
    let changed: Vec<PackedBlock<'_>> = groups
        .par_iter()
        .filter_map(|sites| merge_window(&entries, body, sites).transpose())
        .collect::<Result<_, CoreError>>()?;
    if changed.is_empty() {
        return Ok(None);
    }
    let is_changed = |entry: &SiteEntry| {
        let found = changed.binary_search_by_key(&entry.window, |block| block.window);
        found.is_ok()
    };
    let mut blocks = Vec::with_capacity(entries.len().saturating_add(changed.len()));
    for entry in entries.iter().filter(|entry| !is_changed(entry)) {
        blocks.push(PackedBlock {
            window: entry.window,
            count: entry.count,
            raw_len: entry.raw_len,
            crc32: entry.crc32,
            bytes: Cow::Borrowed(entry.packed_in(body, 0)?),
        });
    }
    blocks.extend(changed);
    blocks.sort_unstable_by_key(|block| block.window);
    write_file(MAGIC_ALLELES_WMETA_V3, &blocks).map(Some)
}

/// The new block of the window of `added`; `None` if the file has all of these sites.
fn merge_window<'a>(
    entries: &[SiteEntry],
    body: &[u8],
    added: &[CohortVariantSite],
) -> Result<Option<PackedBlock<'a>>, CoreError> {
    let Some(window) = added.first().map(window_of) else {
        return Ok(None);
    };
    let stored = entries.binary_search_by_key(&window, |entry| entry.window);
    let mut sites = match stored.ok().and_then(|at| entries.get(at)) {
        Some(entry) => entry.unpack(body, 0)?.sites()?,
        None => Vec::new(),
    };
    let before = sites.len();
    sites.extend_from_slice(added);
    sort_and_dedup_sites(&mut sites);
    if sites.len() == before {
        return Ok(None);
    }
    let block = SiteBlock::for_storage(&sites)?;
    if block.raw.len() > MAX_BLOCK_BYTES {
        return Err(CoreError::IntegerOverflow {
            context: "size of the data of one window",
        });
    }
    let raw = RawBlock {
        window,
        count: block.count,
        raw: block.raw,
    };
    pack(&raw).map(Some)
}
