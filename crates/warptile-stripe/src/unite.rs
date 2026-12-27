//! Adds the subjects of one [`SuperTile`] to another, plane by plane.
//!
//! A new subject only sets new bits, so nothing about the others has to be taken apart. The result
//! equals the tile built from the calls of both sides at once.

use std::collections::{BTreeMap, HashSet};

use croaring::Bitmap;
use warptile_core::{AlleleUid, CoreError, LocalSubjectId, ModalitySlot, SubjectStripeId};

use crate::boundary::{BoundaryIndex, BoundarySurrogate};
use crate::callability::CallabilityPlane;
use crate::own_calls::OwnCalls;
use crate::planes::{LEGACY_GQ_BIN_BASE, PlaneKind, SitePlane, quantize_gq};
use crate::section::{ModalitySection, StarEntry, WitnessEntry};
use crate::section_phase::SectionPhase;
use crate::somatic::SomaticPlane;
use crate::supertile::{SuperTile, SuperTileBuilder, TileAllele};
use crate::wirefmt::to_usize;

pub(crate) fn mismatch(what: &str) -> CoreError {
    CoreError::Codec(format!("tiles cannot be united: {what}"))
}

/// New directory index of each allele, by its index in one of the two tiles.
#[derive(Debug)]
pub(crate) struct Renumbering(Vec<u32>);

impl Renumbering {
    pub(crate) const fn new(numbers: Vec<u32>) -> Self {
        Self(numbers)
    }

    fn get(&self, old: u32) -> Option<u32> {
        self.0.get(usize::try_from(old).ok()?).copied()
    }

    fn of(&self, old: u32) -> Result<u32, CoreError> {
        self.get(old).ok_or_else(|| mismatch("unknown allele"))
    }
}

/// Position of the first witness of an allele that has no calls: subject, modality, allele.
type WitnessKey = (LocalSubjectId, ModalitySlot, AlleleUid);

/// Alleles of the two tiles in the order in which a new tile gets them: those with calls ascending,
/// then those that only witnesses name, by their first witness.
fn united_directory(tiles: [&SuperTile; 2]) -> Vec<TileAllele> {
    let mut called: Vec<TileAllele> = Vec::new();
    let mut witnessed: BTreeMap<AlleleUid, (WitnessKey, TileAllele)> = BTreeMap::new();
    for tile in tiles {
        let sightings = tile.sections.values().flat_map(|section| {
            let all = section.witnesses.iter();
            all.map(|w| (w.local, section.modality, w.witness.allele_uid))
        });
        let mut first: BTreeMap<AlleleUid, WitnessKey> = BTreeMap::new();
        for key in sightings {
            let known = first.entry(key.2).or_insert(key);
            *known = key.min(*known);
        }
        let named = if first.is_empty() {
            HashSet::new()
        } else {
            tile.called_alleles()
        };
        for (idx, allele) in (0_u32..).zip(&tile.alleles) {
            match first.get(&allele.uid) {
                Some(key) if !named.contains(&idx) => {
                    let entry = witnessed.entry(allele.uid).or_insert((*key, *allele));
                    entry.0 = entry.0.min(*key);
                }
                _ => called.push(*allele),
            }
        }
    }
    called.sort_unstable_by_key(|a| a.uid);
    called.dedup_by_key(|a| a.uid);
    let is_called = |uid: &AlleleUid| called.binary_search_by_key(uid, |a| a.uid).is_ok();
    witnessed.retain(|uid, _| !is_called(uid));
    let mut witnessed: Vec<(WitnessKey, TileAllele)> = witnessed.into_values().collect();
    witnessed.sort_unstable_by_key(|(key, _)| *key);
    called.extend(witnessed.into_iter().map(|(_, allele)| allele));
    called
}

impl SuperTile {
    /// Indices of the alleles that calls name.
    fn called_alleles(&self) -> HashSet<u32> {
        let mut named: HashSet<u32> = self.somatic.iter().map(SomaticPlane::allele_idx).collect();
        for section in self.sections.values() {
            named.extend(section.sites.iter().map(SitePlane::allele_idx));
            named.extend(section.own_calls.iter().map(|o| o.allele_idx));
            named.extend(section.heteroplasmy.iter().map(|h| h.allele_idx));
        }
        named
    }

    /// Whether [`Self::unite`] can add other subjects to this tile. It cannot to tiles in an older
    /// form, which must be built again from their calls. A tile that was decoded without its phase
    /// can be united, but not encoded.
    #[must_use]
    pub fn is_unitable(&self) -> bool {
        self.sections.values().all(ModalitySection::is_unitable)
    }

    /// Subjects with germline data, by stripe and modality.
    pub fn subjects(&self) -> impl Iterator<Item = (SubjectStripeId, ModalitySlot, &Bitmap)> {
        let sections = self.sections.values();
        sections.map(|s| (s.stripe, s.modality, s.callability.active()))
    }

    /// Whether some subject has data of the same kind in both tiles.
    #[must_use]
    pub fn shares_subjects(&self, other: &Self) -> bool {
        let germline = self.sections.iter().any(|(key, section)| {
            let theirs = other.sections.get(key);
            theirs.is_some_and(|t| {
                let ours = section.callability.active();
                ours.intersect(t.callability.active())
            })
        });
        let carriers = |tile: &Self| -> BTreeMap<(SubjectStripeId, ModalitySlot), Bitmap> {
            let mut sets: BTreeMap<_, Bitmap> = BTreeMap::new();
            for plane in &tile.somatic {
                let set = sets.entry((plane.stripe(), plane.modality())).or_default();
                set.or_inplace(&plane.carriers());
            }
            sets
        };
        germline || {
            let theirs = carriers(other);
            let mut ours = carriers(self).into_iter();
            ours.any(|(key, set)| theirs.get(&key).is_some_and(|t| t.intersect(&set)))
        }
    }

    /// The tile with the subjects of both sides.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the tiles are of different windows, share subjects or are not
    /// both [unitable](Self::is_unitable), and builder errors.
    pub fn unite(self, other: Self) -> Result<Self, CoreError> {
        if self.id != other.id {
            return Err(mismatch("different windows"));
        }
        if !self.is_unitable() || !other.is_unitable() {
            return Err(mismatch("a section needs to be built again"));
        }
        if self.shares_subjects(&other) {
            return Err(mismatch("shared subjects"));
        }
        let alleles = united_directory([&self, &other]);
        let mut builder = SuperTileBuilder::with_allele_capacity(self.id, alleles.len());
        for allele in alleles {
            builder.add_allele(allele.uid, allele.pos_0based)?;
        }
        let renumber = |tile: &Self| -> Result<Renumbering, CoreError> {
            let new = tile.alleles.iter().map(|a| {
                let idx = builder.tile.uid_to_idx.get(&a.uid).copied();
                idx.ok_or_else(|| mismatch("unknown allele"))
            });
            new.collect::<Result<_, _>>().map(Renumbering)
        };
        let numbers = [renumber(&self)?, renumber(&other)?];

        let surrogates = [&self.boundary, &other.boundary];
        let surrogates: Vec<BoundarySurrogate> = surrogates
            .iter()
            .flat_map(|b| b.surrogates())
            .copied()
            .collect();
        if !surrogates.is_empty() {
            builder.set_boundary(BoundaryIndex::build(self.id.window, surrogates)?)?;
        }

        let mut sections: BTreeMap<_, ModalitySection> = BTreeMap::new();
        let mut somatic: BTreeMap<_, Vec<_>> = BTreeMap::new();
        for (tile, numbers) in [self, other].into_iter().zip(&numbers) {
            for (key, mut section) in tile.sections {
                section.renumber(numbers)?;
                let united = match sections.remove(&key) {
                    Some(before) => before.unite(section)?,
                    None => section,
                };
                sections.insert(key, united);
            }
            for plane in tile.somatic {
                let allele = numbers.of(plane.allele_idx())?;
                let entries = somatic.entry((plane.modality(), allele, plane.stripe()));
                entries.or_default().extend_from_slice(plane.entries());
            }
        }
        for section in sections.into_values() {
            builder.insert_section(section)?;
        }
        for ((modality, allele, stripe), entries) in somatic {
            builder.add_somatic(SomaticPlane::new(stripe, modality, allele, entries)?)?;
        }
        let mut tile = builder.build()?;
        tile.sort_witnesses();
        Ok(tile)
    }

    /// Orders the witnesses of all sections by allele, then subject.
    fn sort_witnesses(&mut self) {
        let numbers = &self.uid_to_idx;
        for section in self.sections.values_mut() {
            section.sort_witnesses(|uid| numbers.get(uid).copied());
        }
    }
}

impl ModalitySection {
    /// Orders the witnesses by the number of their allele, then by subject.
    pub(crate) fn sort_witnesses(&mut self, number: impl Fn(&AlleleUid) -> Option<u32>) {
        let key = |w: &WitnessEntry| (number(&w.witness.allele_uid).unwrap_or(u32::MAX), w.local);
        self.witnesses.sort_by_cached_key(key);
    }

    pub(crate) fn is_unitable(&self) -> bool {
        let phase_is_known = match &self.phase {
            SectionPhase::Loaded(_) | SectionPhase::NotLoaded => true,
            // Without phased calls there was nothing to store.
            SectionPhase::Unknown => self.sites.iter().all(|s| s.phased().is_empty()),
            SectionPhase::Stored(_) => false,
        };
        let has_legacy_gq = |s: &SitePlane| s.gq_bins().first() >= Some(&LEGACY_GQ_BIN_BASE);
        phase_is_known
            && self.callability.bsi().is_whole()
            && self.site_qc_fail.is_empty()
            && self.targeted.is_empty()
            && !self.sites.iter().any(has_legacy_gq)
    }

    pub(crate) fn renumber(&mut self, numbers: &Renumbering) -> Result<(), CoreError> {
        for site in &mut self.sites {
            site.set_allele_idx(numbers.of(site.allele_idx())?);
        }
        for own in &mut self.own_calls {
            own.allele_idx = numbers.of(own.allele_idx)?;
        }
        for entry in &mut self.heteroplasmy {
            entry.allele_idx = numbers.of(entry.allele_idx)?;
        }
        self.phase.remap_alleles(|old| numbers.get(old));
        self.sites.sort_by_key(SitePlane::allele_idx);
        Ok(())
    }

    /// Union with a section of other subjects, whose alleles have the same numbers.
    pub(crate) fn unite(self, other: Self) -> Result<Self, CoreError> {
        if self.scope != other.scope {
            return Err(mismatch("different scope"));
        }
        let window = self.callability.window();
        let bsi = self.callability.bsi().clone();
        let bsi = bsi.unite(other.callability.bsi().clone());
        let bsi = bsi.ok_or_else(|| mismatch("shared subjects"))?;
        let callability = CallabilityPlane::from_bsi(window, bsi);
        let plane = |phase| match phase {
            SectionPhase::Loaded(plane) => plane,
            _ => warptile_codec::PhasePlane::default(),
        };
        let is_loaded = |s: &Self| !matches!(s.phase, SectionPhase::NotLoaded);
        let is_loaded = is_loaded(&self) && is_loaded(&other);
        let phase = plane(self.phase).unite(plane(other.phase));

        let mut out = Self::new(self.stripe, self.modality, callability);
        out.scope = self.scope;
        out.sites = unite_sites(self.sites, other.sites)?;
        out.spanning_deletions = self.spanning_deletions.unite(other.spanning_deletions);
        out.stars = unite_stars(self.stars, other.stars);
        out.own_calls = unite_own_calls(self.own_calls, other.own_calls);
        // Lists hold the entries of a subject together, in the order they had.
        out.ploidy = joined(self.ploidy, other.ploidy);
        out.ploidy.sort_by_key(|p| (p.local, p.start_0based));
        out.star_ploidy = joined(self.star_ploidy, other.star_ploidy);
        out.star_ploidy.sort_by_key(|p| (p.local, p.start_0based));
        // Sorted by the caller: witnesses name alleles by their identifier.
        out.witnesses = joined(self.witnesses, other.witnesses);
        // Levels of calls without a copy come before those of carriers.
        let mut levels = joined(self.heteroplasmy, other.heteroplasmy);
        let carries = |idx: u32, local: LocalSubjectId| {
            let at = out.sites.binary_search_by_key(&idx, SitePlane::allele_idx);
            let site = at.ok().and_then(|at| out.sites.get(at));
            site.is_some_and(|s| s.carriers().contains(u32::from(local.0)))
        };
        levels.sort_by_cached_key(|h| (carries(h.allele_idx, h.local), h.allele_idx, h.local));
        out.heteroplasmy = levels;
        if !is_loaded {
            out.phase = SectionPhase::NotLoaded;
            return Ok(out);
        }
        Ok(out.with_phase(phase))
    }
}

fn joined<T>(mut first: Vec<T>, second: Vec<T>) -> Vec<T> {
    first.extend(second);
    first
}

/// Merges two lists that ascend by `key`; `join` combines entries with the same key.
fn merged<T, K: Ord>(
    first: Vec<T>,
    second: Vec<T>,
    key: impl Fn(&T) -> K,
    mut join: impl FnMut(T, T) -> Result<T, CoreError>,
) -> Result<Vec<T>, CoreError> {
    let mut out = Vec::with_capacity(first.len().max(second.len()));
    let mut second = second.into_iter().peekable();
    for item in first {
        let at = key(&item);
        while let Some(earlier) = second.next_if(|other| key(other) < at) {
            out.push(earlier);
        }
        out.push(match second.next_if(|other| key(other) == at) {
            Some(same) => join(item, same)?,
            None => item,
        });
    }
    out.extend(second);
    Ok(out)
}

fn unite_sites(a: Vec<SitePlane>, b: Vec<SitePlane>) -> Result<Vec<SitePlane>, CoreError> {
    merged(a, b, SitePlane::allele_idx, |a, b| a.unite(&b))
}

fn unite_stars(a: Vec<StarEntry>, b: Vec<StarEntry>) -> Vec<StarEntry> {
    let join = |mut a: StarEntry, b: StarEntry| {
        a.star_het.or_inplace(&b.star_het);
        a.star_hom.or_inplace(&b.star_hom);
        Ok(a)
    };
    merged(a, b, |s| s.pos_0based, join).unwrap_or_default()
}

fn unite_own_calls(a: Vec<OwnCalls>, b: Vec<OwnCalls>) -> Vec<OwnCalls> {
    let join = |mut a: OwnCalls, b: OwnCalls| {
        a.missing.or_inplace(&b.missing);
        a.single.or_inplace(&b.single);
        Ok(a)
    };
    merged(a, b, |o| o.allele_idx, join).unwrap_or_default()
}

impl SitePlane {
    /// Union with the carriers `other` of the same allele, who are other subjects.
    fn unite(&self, other: &Self) -> Result<Self, CoreError> {
        let carriers = self.carriers().or(other.carriers());
        let gq_bins = match PlaneKind::classify(carriers.cardinality()) {
            PlaneKind::Common => Vec::new(),
            PlaneKind::Rare => united_bins(self, other)?,
        };
        Self::new(
            self.allele_idx(),
            carriers,
            self.hom_alt().or(other.hom_alt()),
            self.phased().or(other.phased()),
            self.pass().or(other.pass()),
            gq_bins,
        )
    }

    /// Quality bin of every carrier, also where the plane stores none.
    fn all_bins(&self) -> Result<Vec<u8>, CoreError> {
        if self.gq_bins().is_empty() {
            let count = u32::try_from(self.k_stripe()).unwrap_or(u32::MAX);
            return Ok(vec![quantize_gq(0); to_usize(count, "carrier count")?]);
        }
        Ok(self.gq_bins().to_vec())
    }
}

fn united_bins(a: &SitePlane, b: &SitePlane) -> Result<Vec<u8>, CoreError> {
    let bins = joined(a.all_bins()?, b.all_bins()?);
    if a.carriers().maximum() < b.carriers().minimum() {
        return Ok(bins);
    }
    let ids = a.carriers().iter().chain(b.carriers().iter());
    let mut calls: Vec<(u32, u8)> = ids.zip(bins).collect();
    calls.sort_unstable_by_key(|(id, _)| *id);
    Ok(calls.into_iter().map(|(_, bin)| bin).collect())
}
