//! Treats the genotypes of subjects without enough reads at a position as missing.

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_core::{CoreError, GlobalSubjectId, WindowId};

use crate::analytics::u64_to_f64;
use crate::analytics_genes::{GenePlan, GeneTestOptions};
use crate::analytics_gwas::GwasPlan;
use crate::analytics_sites::SiteGenotypes;

/// A position at which a track starts or stops being covered.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct CoverageChange {
    /// 0-based position from which on the change applies.
    pub pos: u32,
    /// Number of the track.
    pub track: u32,
    /// Whether there are enough reads from here on.
    pub covered: bool,
}

type Read = dyn Fn(WindowId) -> Result<Vec<CoverageChange>, CoreError> + Send + Sync;

/// Where which subjects have enough reads for a genotype.
///
/// Coverage is stored as tracks, and subjects can share one, such as the target regions of a
/// capture kit.
#[derive(Clone)]
pub struct DepthFilter {
    track_of: BTreeMap<GlobalSubjectId, u32>,
    read: Arc<Read>,
}

impl DepthFilter {
    /// `read` returns the changes of all tracks in a window, sorted. At the start of a window no
    /// track is covered. Subjects without a track are never covered.
    pub fn new(
        track_of: BTreeMap<GlobalSubjectId, u32>,
        read: impl Fn(WindowId) -> Result<Vec<CoverageChange>, CoreError> + Send + Sync + 'static,
    ) -> Self {
        Self {
            track_of,
            read: Arc::new(read),
        }
    }
}

impl GwasPlan {
    /// Treats genotypes without enough reads as missing.
    pub fn require_depth(&mut self, filter: DepthFilter) {
        self.index.require_depth(filter);
    }
}

impl GenePlan {
    /// Treats genotypes without enough reads as missing.
    pub fn require_depth(&mut self, filter: DepthFilter) {
        self.index.require_depth(filter);
    }
}

impl GeneTestOptions {
    /// Whether enough subjects of each group, `called` of `n`, have a genotype.
    pub(crate) fn accepts(&self, called: [u64; 2], n: [u64; 2]) -> bool {
        // A quantitative trait has one group.
        let rates: Vec<f64> = called
            .iter()
            .zip(&n)
            .filter(|(_, n)| **n > 0)
            .map(|(called, n)| u64_to_f64(*called) / u64_to_f64(*n))
            .collect();
        let least = rates.iter().copied().fold(1.0, f64::min);
        let most = rates.iter().copied().fold(0.0, f64::max);
        least >= self.min_call_rate && most - least <= self.max_call_rate_difference
    }
}

/// A [`DepthFilter`] for a list of subjects.
pub(crate) struct IndexedDepth {
    /// Indices of the subjects of each track.
    members: Vec<Vec<u32>>,
    subjects: usize,
    filter: DepthFilter,
}

impl IndexedDepth {
    pub(crate) fn new(filter: DepthFilter, subjects: &[GlobalSubjectId]) -> Self {
        let mut members: Vec<Vec<u32>> = Vec::new();
        for (subject, index) in subjects.iter().zip(0_u32..) {
            let track = filter.track_of.get(subject);
            if let Some(track) = track.and_then(|t| usize::try_from(*t).ok()) {
                if track >= members.len() {
                    members.resize(track.saturating_add(1), Vec::new());
                }
                if let Some(list) = members.get_mut(track) {
                    list.push(index);
                }
            }
        }
        Self {
            members,
            subjects: subjects.len(),
            filter,
        }
    }

    pub(crate) fn window(&self, window: WindowId) -> Result<WindowDepth<'_>, CoreError> {
        Ok(WindowDepth {
            of: self,
            changes: (self.filter.read)(window)?.into_iter().peekable(),
            covered: vec![0; self.subjects.div_ceil(64)],
        })
    }
}

/// The subjects with enough reads at a position that moves through a window.
pub(crate) struct WindowDepth<'a> {
    of: &'a IndexedDepth,
    changes: std::iter::Peekable<std::vec::IntoIter<CoverageChange>>,
    /// One bit per subject.
    covered: Vec<u64>,
}

fn has(bits: &[u64], subject: u32) -> bool {
    let word = usize::try_from(subject >> 6).ok().and_then(|i| bits.get(i));
    word.is_some_and(|w| w >> (subject & 63) & 1 == 1)
}

impl WindowDepth<'_> {
    /// Makes the genotypes at `site` missing that lack reads. Positions must not descend.
    ///
    /// Subjects without a copy of the locus stay as they are. The counts of the whole cohort in
    /// `site` are left alone.
    pub(crate) fn apply(&mut self, site: &mut SiteGenotypes) {
        while let Some(change) = self.changes.next_if(|c| c.pos <= site.pos) {
            let track = usize::try_from(change.track).ok();
            for subject in track
                .and_then(|t| self.of.members.get(t))
                .into_iter()
                .flatten()
            {
                let word = usize::try_from(subject >> 6).ok();
                if let Some(word) = word.and_then(|i| self.covered.get_mut(i)) {
                    let bit = 1_u64 << (subject & 63);
                    *word = if change.covered {
                        *word | bit
                    } else {
                        *word & !bit
                    };
                }
            }
        }
        site.carriers.retain(|c| has(&self.covered, c.0));
        let differences = &mut site.differences;
        differences.retain(|d| has(&self.covered, d.subject));
        for list in [
            &mut site.haploid,
            &mut site.star,
            &mut site.two_stars,
            &mut site.missing,
        ] {
            list.retain(|s| has(&self.covered, *s));
        }
        // Absent subjects are few or none, except on chrY.
        site.absent.sort_unstable();
        let mut left = self.of.subjects;
        for (word, start) in self.covered.iter().zip((0_u32..).step_by(64)) {
            let here = left.min(64);
            left = left.saturating_sub(here);
            let members = u64::MAX.checked_shr(u32::try_from(64 - here).unwrap_or(0));
            let mut open = !word & members.unwrap_or(0);
            while open != 0 {
                let subject = start.saturating_add(open.trailing_zeros());
                if site.absent.is_empty() || site.absent.binary_search(&subject).is_err() {
                    site.missing.push(subject);
                }
                open &= open - 1;
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use warptile_core::ContigId;

    #[test]
    fn groups_need_similar_call_rates() {
        let options = GeneTestOptions {
            max_call_rate_difference: 0.05,
            ..GeneTestOptions::default()
        };
        assert!(options.accepts([90, 95], [100, 100]));
        assert!(!options.accepts([89, 90], [100, 100]));
        assert!(!options.accepts([90, 100], [100, 100]));
        assert!(options.accepts([90, 0], [100, 0]));
    }

    #[test]
    fn genotypes_without_reads_become_missing() {
        let ids: Vec<GlobalSubjectId> = (0..130).map(GlobalSubjectId).collect();
        // Track 0 for even subjects, 1 for odd ones, and none for the last.
        let track_of = ids.iter().take(129);
        let track_of = track_of.map(|s| (*s, u32::from(s.0 % 2 == 1))).collect();
        let change = |pos, track, covered| CoverageChange {
            pos,
            track,
            covered,
        };
        let changes = vec![
            change(10, 0, true),
            change(20, 0, false),
            change(20, 1, true),
        ];
        let filter = DepthFilter::new(track_of, move |_| Ok(changes.clone()));
        let depth = IndexedDepth::new(filter, &ids);
        let id = WindowId {
            contig: ContigId(0),
            window_idx: 0,
        };
        let mut window = depth.window(id).unwrap();
        let mut at = |pos| {
            let mut site = SiteGenotypes {
                pos,
                carriers: vec![(3, 1), (4, 2), (129, 1)],
                missing: vec![6, 7],
                absent: vec![100, 9],
                haploid: vec![3, 4],
                ..SiteGenotypes::default()
            };
            window.apply(&mut site);
            site.missing.sort_unstable();
            site
        };
        let site = at(9);
        assert!(site.carriers.is_empty() && site.haploid.is_empty());
        assert_eq!(site.missing.len(), 128);
        let site = at(10);
        assert_eq!((site.carriers, site.haploid), (vec![(4, 2)], vec![4]));
        // The odd ones but 9, the last being odd too, and 6.
        assert_eq!(site.missing.len(), 65);
        assert!(site.missing.contains(&6) && !site.missing.contains(&9));
        let site = at(25);
        assert_eq!((site.carriers, site.haploid), (vec![(3, 1)], vec![3]));
        // The even ones but 100, 7, and the last, which has no track.
        assert_eq!(site.missing.len(), 66);
    }
}
