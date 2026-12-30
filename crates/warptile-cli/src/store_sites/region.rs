//! The sites of a store, read window by window or all in memory.

use std::collections::BTreeSet;
use std::ops::Range;

use warptile_catalog::allele_linear_locus;
use warptile_core::{ContigId, CoreError, WindowId};
use warptile_io::CohortVariantSite;

use super::{SiteBlock, SiteBytes, SiteEntry, SiteFile, window_of};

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
                    let span = allele_linear_locus(&site.allele_uid)
                        .map_or(0_u64, |(_, _, len)| u64::from(len));
                    let bases = length(site.ref_bases.len()).max(span);
                    let window = window_of(site);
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
        let sites = self.read(window, window)?.window(window)?;
        sites.sites_at(&BTreeSet::from([pos]))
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
                .binary_search_by_key(&window, |e| e.window)
                .ok()
                .and_then(|idx| entries.get(idx))
                .map_or_else(|| SiteBlock::from_sites(&[]), |entry| bytes.unpack(entry)),
            Self::Loaded(sites) => SiteBlock::from_sites(sites_of(sites, window)),
        }
    }
}
