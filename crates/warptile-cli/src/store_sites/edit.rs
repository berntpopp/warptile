//! Adds sites to the stored ones and removes some. Only the blocks of their windows are decoded.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use rayon::prelude::*;
use warptile_catalog::allele_linear_locus;
use warptile_core::{AlleleUid, CoreError, WindowId};
use warptile_io::CohortVariantSite;

use super::{Changes, PackedBlock, SiteBlock, SiteEntry, SiteFile, WINDOWS_AT_ONCE, window_of};
use crate::store_meta_v2::{is_canonical_linear_uid, materialize_site};

/// The windows that change if the sites `added`, which must be sorted, join those of `file` and the
/// alleles `removed` leave them. Of sites with the same allele, the one in the file stays.
///
/// # Errors
/// Returns read, checksum or decoding errors of the file, and errors of encoding a block.
pub fn edit(
    file: &mut SiteFile,
    added: &[CohortVariantSite],
    removed: &BTreeSet<AlleleUid>,
) -> Result<Changes, CoreError> {
    let mut windows: BTreeMap<WindowId, Edit<'_>> = BTreeMap::new();
    for sites in added.chunk_by(|a, b| window_of(a) == window_of(b)) {
        if let Some(first) = sites.first() {
            windows.entry(window_of(first)).or_default().added = sites;
        }
    }
    for (window, removed) in by_window(removed) {
        windows.entry(window).or_default().removed = removed;
    }
    let windows: Vec<(WindowId, Edit<'_>)> = windows.into_iter().collect();
    let mut out = Changes::new();
    each_window(
        file,
        &windows,
        |window, block, edit| edit.apply(window, block.as_ref()),
        &mut out,
    )?;
    Ok(out)
}

/// The sites of those of `alleles` that `file` has, in order.
///
/// # Errors
/// Returns read, checksum or decoding errors.
pub fn find(
    file: &mut SiteFile,
    alleles: &BTreeSet<AlleleUid>,
) -> Result<Vec<CohortVariantSite>, CoreError> {
    let windows: Vec<(WindowId, BTreeSet<&AlleleUid>)> = by_window(alleles).into_iter().collect();
    let mut found: Vec<Vec<CohortVariantSite>> = Vec::new();
    let find = |_, block: Option<SiteBlock>, alleles: &BTreeSet<&AlleleUid>| {
        let Some(block) = block else {
            return Ok(None);
        };
        let mut sites = sites_near(&block, alleles)?;
        sites.retain(|site| alleles.contains(&site.allele_uid));
        Ok(Some(sites))
    };
    each_window(file, &windows, find, &mut found)?;
    Ok(found.into_iter().flatten().collect())
}

/// The windows that can have the alleles. Only those with a position are in the site index.
fn by_window(alleles: &BTreeSet<AlleleUid>) -> BTreeMap<WindowId, BTreeSet<&AlleleUid>> {
    let mut out: BTreeMap<WindowId, BTreeSet<&AlleleUid>> = BTreeMap::new();
    for allele in alleles {
        if let Some((contig, pos, _)) = allele_linear_locus(allele) {
            let window = WindowId::from_linear_pos(contig, pos).0;
            out.entry(window).or_default().insert(allele);
        }
    }
    out
}

/// Calls `each` with every window of `windows`, which must ascend, and its stored block.
fn each_window<W: Sync, T: Send>(
    file: &mut SiteFile,
    windows: &[(WindowId, W)],
    each: impl Fn(WindowId, Option<SiteBlock>, &W) -> Result<Option<T>, CoreError> + Sync,
    out: &mut impl Extend<T>,
) -> Result<(), CoreError> {
    for windows in windows.chunks(WINDOWS_AT_ONCE) {
        let entries: Vec<Option<SiteEntry>> = windows
            .iter()
            .map(|(window, _)| {
                let at = file.entries.binary_search_by_key(window, |e| e.window);
                at.ok().and_then(|at| file.entries.get(at)).cloned()
            })
            .collect();
        let stored: Vec<SiteEntry> = entries.iter().flatten().cloned().collect();
        let bytes = file.read(&stored)?;
        let results: Vec<Option<T>> = windows
            .par_iter()
            .zip(&entries)
            .map(|((window, what), entry)| {
                let block = entry.as_ref().map(|entry| bytes.unpack(entry));
                each(*window, block.transpose()?, what)
            })
            .collect::<Result<_, CoreError>>()?;
        out.extend(results.into_iter().flatten());
    }
    Ok(())
}

/// The sites at the positions of `alleles`.
fn sites_near(
    block: &SiteBlock,
    alleles: &BTreeSet<&AlleleUid>,
) -> Result<Vec<CohortVariantSite>, CoreError> {
    let places = alleles.iter().filter_map(|uid| allele_linear_locus(uid));
    let places: HashSet<u32> = places.map(|(_, pos, _)| pos).collect();
    let labels = block.labels()?;
    let near = labels.iter().filter(|l| places.contains(&l.pos_0based));
    near.map(materialize_site).collect()
}

/// What happens to a window.
#[derive(Default)]
struct Edit<'a> {
    added: &'a [CohortVariantSite],
    removed: BTreeSet<&'a AlleleUid>,
}

impl Edit<'_> {
    /// The window after the change; `None` if nothing changes.
    fn apply(
        &self,
        window: WindowId,
        block: Option<&SiteBlock>,
    ) -> Result<Option<(WindowId, Option<PackedBlock<'static>>)>, CoreError> {
        let mut concerned = self.removed.clone();
        concerned.extend(self.added.iter().map(|site| &site.allele_uid));
        let known = block.map(|block| sites_near(block, &concerned));
        let known: HashSet<AlleleUid> = known
            .transpose()?
            .into_iter()
            .flatten()
            .map(|site| site.allele_uid)
            .collect();
        let is_new = |site: &&CohortVariantSite| !known.contains(&site.allele_uid);
        let new: Vec<&CohortVariantSite> = self.added.iter().filter(is_new).collect();
        if new.is_empty() && !self.removed.iter().any(|uid| known.contains(uid)) {
            return Ok(None);
        }
        // Each site, and whether its identifier follows from it, which takes long to find out.
        let mut sites: Vec<(CohortVariantSite, bool)> = Vec::new();
        if let Some(block) = block {
            for label in &block.labels()? {
                let site = materialize_site(label)?;
                if !self.removed.contains(&site.allele_uid) {
                    sites.push((site, label.is_computed()));
                }
            }
        }
        sites.extend(
            new.into_iter()
                .map(|s| (s.clone(), is_canonical_linear_uid(s))),
        );
        if sites.is_empty() {
            return Ok(Some((window, None)));
        }
        let key = |s: &CohortVariantSite| (s.contig, s.pos_0based, s.allele_uid);
        sites.sort_by_key(|(site, _)| key(site));
        sites.dedup_by(|(a, _), (b, _)| key(a) == key(b));
        let (sites, is_computed): (Vec<_>, Vec<_>) = sites.into_iter().unzip();
        let block = SiteBlock::encode(&sites, &is_computed)?;
        Ok(Some((window, Some(block.pack(window)?))))
    }
}
