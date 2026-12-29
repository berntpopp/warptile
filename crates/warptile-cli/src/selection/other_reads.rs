//! What is known about the reads of calls without an allele, besides the witnesses in the tiles.
//!
//! A site list says for each line of a bulk load which genotypes had reads. Files that were not loaded in
//! bulk have no list, but their capsules can have the line itself.

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_analytics::{KnownReads, KnownReadsByAllele};
use warptile_catalog::{CallsetDescriptor, WarptileEngine};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CallsetId, ContigId, CoordSystemDigest, CoreError, LocalSubjectId,
    ModalitySlot, SubjectStripeId, WINDOW_SIZE_BP, WindowId,
};
use warptile_io::{SiteList, SiteReads};

use super::open_calls::OpenCalls;
use crate::site_lists::SiteLists;
use crate::store_open::coord_system_of;

pub type Place = (SubjectStripeId, ModalitySlot);

/// A site list and the current callsets of its load.
struct Load {
    bytes: Vec<u8>,
    starts: Vec<Option<(ContigId, u32)>>,
    /// Subjects with a current callset, one bit each.
    current: BTreeMap<Place, Arc<[u64]>>,
    /// By sample of the list.
    samples: Vec<Option<(Place, LocalSubjectId)>>,
}

/// See the [module](self).
pub struct OtherReads {
    coord_system: CoordSystemDigest,
    loads: Vec<Load>,
    /// Subjects whose capsule can have lines in which they lack the allele.
    with_lines: BTreeMap<Place, Vec<u64>>,
}

fn bit(local: LocalSubjectId) -> (usize, u64) {
    (usize::from(local.0 >> 6), 1 << (local.0 & 63))
}

fn insert(words: &mut Vec<u64>, local: LocalSubjectId) {
    let (nth, bit) = bit(local);
    if nth >= words.len() {
        words.resize(nth + 1, 0);
    }
    if let Some(word) = words.get_mut(nth) {
        *word |= bit;
    }
}

/// Subjects of a mask with one bit each.
pub(super) fn members(words: &[u64]) -> impl Iterator<Item = LocalSubjectId> + '_ {
    let words = (0_u16..).step_by(64).zip(words);
    words.flat_map(|(start, &word)| {
        let bits = (0_u16..64).filter(move |bit| word >> bit & 1 == 1);
        bits.map(move |bit| LocalSubjectId(start + bit))
    })
}

impl OtherReads {
    /// Finds the site lists of the current callsets of a store, which are those of `calls`.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub fn of_store(
        lists: &SiteLists,
        engine: &WarptileEngine,
        calls: &OpenCalls<'_>,
    ) -> Result<Self, CoreError> {
        let callsets = calls.capsules.callsets();
        let current = calls.callsets.iter().map(|callset| callset.id);
        let current = current.filter_map(|id| Some((id, callsets.get(&id)?)));
        // Without `.warp` capsules, a stored version has only what the tiles have.
        let have_lines = !engine.storage_profile().is_locus_only();
        let coord_system = CoordSystemDigest::from_descriptor(coord_system_of(engine));
        Self::open(lists, coord_system, current, have_lines)
    }

    /// Finds the site lists of the current callsets. `have_lines` tells whether capsules have source
    /// lines.
    fn open(
        lists: &SiteLists,
        coord_system: CoordSystemDigest,
        current: impl IntoIterator<Item = (CallsetId, CallsetDescriptor)>,
        have_lines: bool,
    ) -> Result<Self, CoreError> {
        let mut callsets = BTreeMap::new();
        for (id, callset) in current {
            let stripe = callset.subject.stripe_id()?;
            let place = ((stripe, callset.modality), callset.subject.local_id());
            callsets.insert(id, (place, have_lines && callset.location.is_some()));
        }
        let mut loads = Vec::new();
        for id in lists.ids()? {
            let bytes = lists.read(id)?;
            let list = SiteList::open(&bytes)?;
            let samples = list.callsets().iter().map(|id| callsets.remove(id));
            let samples: Vec<_> = samples.map(|c| c.map(|(place, _)| place)).collect();
            let mut current: BTreeMap<Place, Vec<u64>> = BTreeMap::new();
            for (place, local) in samples.iter().flatten() {
                insert(current.entry(*place).or_default(), *local);
            }
            if !current.is_empty() {
                let starts = list.block_starts()?;
                let current = current.into_iter();
                loads.push(Load {
                    starts,
                    samples,
                    current: current.map(|(p, words)| (p, words.into())).collect(),
                    bytes,
                });
            }
        }
        let mut with_lines: BTreeMap<Place, Vec<u64>> = BTreeMap::new();
        for ((place, local), has_capsule) in callsets.into_values() {
            if has_capsule {
                insert(with_lines.entry(place).or_default(), local);
            }
        }
        Ok(Self {
            coord_system,
            loads,
            with_lines,
        })
    }

    /// Whether the capsule of a callset can have the line of a genotype without the allele.
    pub fn has_lines(&self, place: Place, nth: usize) -> u64 {
        let words = self.with_lines.get(&place);
        words.and_then(|w| w.get(nth)).copied().unwrap_or(0)
    }

    /// Who is known to have few reads of `alleles` of a window without a witness of them.
    pub fn of_window<'u>(
        &self,
        window: WindowId,
        alleles: impl IntoIterator<Item = &'u AlleleUid>,
    ) -> Result<KnownReadsByAllele, CoreError> {
        let mut out: KnownReadsByAllele =
            alleles.into_iter().map(|uid| (*uid, Vec::new())).collect();
        let start = u32::try_from(window.start_pos_0based()).unwrap_or(u32::MAX);
        let range = start..start.saturating_add(WINDOW_SIZE_BP);
        for load in &self.loads {
            let list = SiteList::open(&load.bytes)?;
            let mut lines: AlleleUidHashMap<Vec<Option<Arc<SiteReads>>>> =
                AlleleUidHashMap::default();
            for line in list.reads_in(&load.starts, window.contig, &range, self.coord_system)? {
                if out.contains_key(&line.allele_uid) {
                    lines.entry(line.allele_uid).or_default().push(line.reads);
                }
            }
            for (uid, lines) in lines {
                // Where lines repeat an allele, all of them must have reads.
                let lines: Option<Vec<Arc<SiteReads>>> = lines.into_iter().collect();
                if let (Some(lines), Some(known)) = (lines, out.get_mut(&uid)) {
                    known.extend(load.known(&lines));
                }
            }
        }
        Ok(out)
    }
}

impl Load {
    fn known(&self, lines: &[Arc<SiteReads>]) -> Vec<KnownReads> {
        let without_depths = lines.iter().flat_map(|line| &line.without_depths);
        let without_total: Option<Vec<&Vec<u32>>> = lines
            .iter()
            .map(|line| line.without_total.as_ref())
            .collect();
        let depths = self.without(&self.current, without_depths);
        let shares = without_total.map_or_else(
            || {
                let nobody = depths.keys().map(|place| (*place, Arc::default()));
                nobody.collect()
            },
            |samples| self.without(&depths, samples.into_iter().flatten()),
        );
        let known = depths.into_iter().zip(shares.into_values());
        let known = known.map(|(((stripe, modality), depths), shares)| KnownReads {
            stripe,
            modality,
            depths,
            shares,
        });
        known.collect()
    }

    /// The masks without some samples of the list.
    fn without<'s>(
        &self,
        masks: &BTreeMap<Place, Arc<[u64]>>,
        samples: impl Iterator<Item = &'s u32>,
    ) -> BTreeMap<Place, Arc<[u64]>> {
        let mut out = masks.clone();
        for &sample in samples {
            let sample = usize::try_from(sample)
                .ok()
                .and_then(|n| self.samples.get(n));
            if let Some((place, local)) = sample.copied().flatten() {
                let (nth, bit) = bit(local);
                let word = out.get_mut(&place).map(Arc::make_mut);
                if let Some(word) = word.and_then(|words| words.get_mut(nth)) {
                    *word &= !bit;
                }
            }
        }
        out
    }
}
