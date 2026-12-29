//! Per-site genotypes of a chosen list of subjects, shared by polygenic scoring and GWAS.

use std::collections::BTreeMap;

use croaring::Bitmap;
use warptile_codec::{SubjectSet, harley_seal_diploid_counts};
use warptile_core::bits::{copy_bits, numbers};
use warptile_core::{
    AlleleUid, ContigPloidyKind, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot,
    SexKaryotype, SubjectStripeId, WindowId, expected_ploidy,
};
use warptile_stripe::SitePlane;

use crate::analytics_depth::{DepthFilter, IndexedDepth};
use crate::analytics_dosages::{Difference, IndexedDosages};
use crate::engine::WarptileEngine;
use crate::query::QueryContext;
use crate::query_bits::Bits;
use crate::query_stripe::StripeScan;
use crate::query_window::{RegionRequest, Visit, WindowScan};

/// With fewer carriers than one in so many subjects, lists are shorter than planes.
const SUBJECTS_PER_CARRIER: u64 = 16;

/// Subjects of an analysis in ascending order, with constant-time lookup by stripe.
pub(crate) struct SubjectIndex {
    pub(crate) subjects: Vec<GlobalSubjectId>,
    by_stripe: BTreeMap<SubjectStripeId, StripeMembers>,
    depth: Option<IndexedDepth>,
    pub(crate) dosages: Option<IndexedDosages>,
    /// Whether [`SiteGenotypes::planes`] may replace long lists of carriers.
    planes: bool,
}

#[derive(Default)]
struct StripeMembers {
    /// Membership bits by stripe-local subject.
    words: Vec<u64>,
    /// Subject index by stripe-local subject (`u32::MAX` for non-members).
    index: Vec<u32>,
    count: u64,
    /// Members with consecutive numbers here and in the index. Empty if there are too many such runs to
    /// copy bits instead of listing subjects.
    runs: Vec<Run>,
}

/// Neighbouring subjects.
struct Run {
    /// Stripe-local number of the first.
    local: usize,
    /// Its number in [`SubjectIndex::subjects`].
    index: usize,
    len: usize,
}

impl SubjectIndex {
    /// `subjects` in any order; those that repeat count once.
    pub(crate) fn new(mut subjects: Vec<GlobalSubjectId>) -> Result<Self, CoreError> {
        if !subjects.is_sorted() {
            subjects.sort_unstable();
        }
        subjects.dedup();
        subjects.shrink_to_fit();
        let mut by_stripe: BTreeMap<SubjectStripeId, StripeMembers> = BTreeMap::new();
        for (&subject, idx) in subjects.iter().zip(0_u32..) {
            let members = by_stripe.entry(subject.stripe_id()?).or_default();
            let local = subject.local_id().0;
            let slot = usize::from(local);
            if slot >= members.index.len() {
                members.index.resize(slot.saturating_add(1), u32::MAX);
                members
                    .words
                    .resize(usize::from(local >> 6).saturating_add(1), 0);
            }
            members.count = members.count.saturating_add(1);
            if let Some(i) = members.index.get_mut(slot) {
                *i = idx;
            }
            if let Some(w) = members.words.get_mut(usize::from(local >> 6)) {
                *w |= 1_u64 << (local & 63);
            }
        }
        for members in by_stripe.values_mut() {
            members.runs = members.find_runs();
        }
        Ok(Self {
            subjects,
            by_stripe,
            depth: None,
            dosages: None,
            planes: false,
        })
    }

    /// Lets [`for_each_site`] give the carriers of common alleles as [`SiteGenotypes::planes`].
    pub(crate) const fn accept_planes(&mut self) {
        self.planes = true;
    }

    /// Makes [`for_each_site`] treat genotypes without enough reads as missing.
    pub(crate) fn require_depth(&mut self, filter: DepthFilter) {
        self.depth = Some(IndexedDepth::new(filter, &self.subjects));
    }

    /// Every live subject, or only those with `modality`.
    pub(crate) fn live(
        engine: &WarptileEngine,
        modality: Option<ModalitySlot>,
    ) -> Result<Self, CoreError> {
        engine.query_context().ensure_hydrated()?;
        let mut subjects = Vec::new();
        for (&stripe, vector) in &engine.vectors {
            let mut active = Bitmap::new();
            for m in ModalitySlot::ALL {
                if modality.is_none_or(|only| only == m) {
                    active.or_inplace(&vector.effective_active(m));
                }
            }
            subjects.extend(
                active
                    .iter()
                    .filter_map(|raw| u16::try_from(raw).ok())
                    .map(|l| GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(l)))
                    .filter(|s| !engine.staged.shredded_subjects.contains(s)),
            );
        }
        Self::new(subjects)
    }

    /// Those of [`Self::live`] that are in `people`, ascending, if they are given.
    pub(crate) fn live_among(
        engine: &WarptileEngine,
        modality: Option<ModalitySlot>,
        people: Option<&[GlobalSubjectId]>,
    ) -> Result<Self, CoreError> {
        let mut live = Self::live(engine, modality)?;
        let Some(people) = people else {
            return Ok(live);
        };
        live.subjects.retain(|s| people.binary_search(s).is_ok());
        Self::new(live.subjects)
    }
}

impl StripeMembers {
    fn find_runs(&self) -> Vec<Run> {
        let mut runs: Vec<Run> = Vec::new();
        for (local, &index) in self.index.iter().enumerate() {
            let Some(index) = usize::try_from(index).ok().filter(|_| index != u32::MAX) else {
                continue;
            };
            let is_full = runs.len() >= self.words.len();
            match runs.last_mut() {
                Some(run) if local == run.local.saturating_add(run.len) => {
                    run.len = run.len.saturating_add(1);
                }
                _ if is_full => return Vec::new(),
                _ => runs.push(Run {
                    local,
                    index,
                    len: 1,
                }),
            }
        }
        runs
    }

    /// Copies the bits of the members in `from`, which has one bit per stripe-local subject, to a
    /// plane of all subjects.
    fn copy_bits(&self, from: &[u64], out: &mut [u64]) {
        for run in &self.runs {
            copy_bits(from, run.local, out, run.index, run.len);
        }
    }

    fn index_of(&self, local: u32) -> Option<u32> {
        self.index
            .get(usize::try_from(local).ok()?)
            .copied()
            .filter(|&i| i != u32::MAX)
    }

    /// Members for which `keep(word index, member bits)` leaves a bit set.
    fn select(&self, keep: impl Fn(usize, u64) -> u64, out: &mut Vec<u32>) {
        for (i, &members) in self.words.iter().enumerate() {
            let mut word = keep(i, members) & members;
            while word != 0 {
                let slot = i
                    .saturating_mul(64)
                    .saturating_add(usize::try_from(word.trailing_zeros()).unwrap_or(0));
                out.extend(self.index.get(slot));
                word &= word - 1;
            }
        }
    }
}

/// Genotypes of one allele. Subject lists hold indices into [`SubjectIndex::subjects`].
#[derive(Debug, Clone, Default)]
pub(crate) struct SiteGenotypes {
    pub(crate) pos: u32,
    pub(crate) uid: Option<AlleleUid>,
    /// Whether any stripe's data mentions the allele.
    pub(crate) known: bool,
    /// Counts over the whole cohort, not only the indexed subjects.
    pub(crate) ac: u64,
    pub(crate) an: u64,
    pub(crate) star_ac: u64,
    /// Subjects with a copy of the allele, also over the whole cohort.
    pub(crate) with_copies: u64,
    /// Subjects with one or two copies, without those in `planes`.
    pub(crate) carriers: Vec<(u32, u8)>,
    /// More subjects with one and with two copies, as one bit per subject. Empty unless
    /// [`SubjectIndex::accept_planes`] was called.
    pub(crate) planes: [Vec<u64>; 2],
    /// Subjects without a genotype.
    pub(crate) missing: Vec<u32>,
    /// Subjects without a copy of the locus (such as chrY in females).
    pub(crate) absent: Vec<u32>,
    /// Subjects with one copy of the locus.
    pub(crate) haploid: Vec<u32>,
    /// Subjects with at least one `*` copy.
    pub(crate) star: Vec<u32>,
    /// Whether the dosages of the site were looked up.
    pub(crate) has_dosages: bool,
    /// Subjects with a genotype and another dosage than its copies, ascending.
    pub(crate) differences: Vec<Difference>,
    /// Memory for the carriers and homozygous carriers of a plane.
    pub(crate) scratch: [Vec<u32>; 2],
    /// Memory for those of a stripe as bits.
    pub(crate) stripe: [Vec<u64>; 2],
}

/// Replaces `out` by the members of `set`, ascending.
fn read_members(set: &SubjectSet, out: &mut Vec<u32>) {
    if let Some(words) = set.words() {
        out.clear();
        out.extend(numbers(words));
        return;
    }
    let set = set.bitmap();
    // Reading all at once is several times faster than stepping through them.
    out.resize(usize::try_from(set.cardinality()).unwrap_or(0), 0);
    let read = set.iter().next_many(out);
    out.truncate(read);
}

impl SiteGenotypes {
    /// Forgets the site but keeps the memory of its lists.
    pub(crate) fn reset(&mut self) {
        (self.pos, self.uid, self.known, self.has_dosages) = (0, None, false, false);
        (self.ac, self.an, self.star_ac, self.with_copies) = (0, 0, 0, 0);
        self.carriers.clear();
        self.differences.clear();
        self.planes.iter_mut().for_each(Vec::clear);
        for list in [
            &mut self.missing,
            &mut self.absent,
            &mut self.haploid,
            &mut self.star,
        ] {
            list.clear();
        }
    }

    /// Adds a stripe where every member has two copies of the locus and a genotype without `*`, which
    /// is missing for those in `rejected`, in ascending order. With `planes`, common alleles go to the
    /// planes of so many subjects.
    fn add_called(
        &mut self,
        members: &StripeMembers,
        plane: Option<&SitePlane>,
        rejected: &[u16],
        planes: Option<usize>,
    ) {
        let rejected_u32 = rejected.iter().map(|local| u32::from(*local));
        let before = self.missing.len();
        self.missing
            .extend(rejected_u32.clone().filter_map(|l| members.index_of(l)));
        let missing = self.missing.len().saturating_sub(before);
        let called = members.count.saturating_sub(count(missing));
        self.an = self.an.saturating_add(called.saturating_mul(2));
        let Some(plane) = plane else {
            return;
        };
        let left_out = rejected_u32
            .clone()
            .filter(|&l| u16::try_from(l).is_ok_and(|id| plane.contains_carrier(id)));
        let carriers = plane.k_stripe();
        let carriers = carriers.saturating_sub(count(left_out.count()));
        self.with_copies = self.with_copies.saturating_add(carriers);
        if let Some(subjects) = planes
            && !members.runs.is_empty()
            && !is_rare(carriers, members.count)
        {
            let [mut one, mut two] = std::mem::take(&mut self.stripe);
            fill_called_plane_words(plane, members.words.len(), rejected, [&mut one, &mut two]);
            let [c_all, c_hom] = harley_seal_diploid_counts(&one, &two, &members.words);
            let copies = c_all.saturating_add(c_hom);
            for (one, two) in one.iter_mut().zip(&two) {
                *one &= !two;
            }
            self.add_planes(members, subjects, [&one, &two]);
            self.stripe = [one, two];
            self.ac = self.ac.saturating_add(copies);
            return;
        }
        let first = self.carriers.len();
        if let (Some(rare_all), Some(rare_hom)) = (plane.rare_carriers(), plane.rare_hom_alt()) {
            self.carriers.reserve(rare_all.len());
            let mut hom = rare_hom.iter().copied().peekable();
            let mut rej = rejected_u32.peekable();
            for &id in rare_all {
                let raw = u32::from(id);
                while rej.next_if(|&r| r < raw).is_some() {}
                let is_hom = hom.next_if_eq(&id).is_some();
                if rej.peek() == Some(&raw) {
                    continue;
                }
                if let Some(i) = members.index_of(raw) {
                    self.carriers.push((i, if is_hom { 2 } else { 1 }));
                }
            }
            let copies = self.carriers.iter().skip(first).map(|&(_, d)| u64::from(d));
            self.ac = self.ac.saturating_add(copies.sum());
            return;
        }
        let [all, hom_alt] = &mut self.scratch;
        for (set, out) in plane.sets().into_iter().zip([&mut *all, &mut *hom_alt]) {
            read_members(set, out);
            if !rejected.is_empty() {
                let mut rej = rejected_u32.clone().peekable();
                out.retain(|local| {
                    while rej.next_if(|r| r < local).is_some() {}
                    rej.peek() != Some(local)
                });
            }
        }
        self.carriers.reserve(all.len());
        let mut hom = hom_alt.iter().peekable();
        for raw in all {
            if hom.next_if_eq(&&*raw).is_none()
                && let Some(i) = members.index_of(*raw)
            {
                self.carriers.push((i, 1));
            }
        }
        let hom = hom_alt.iter();
        let hom = hom.filter_map(|&raw| Some((members.index_of(raw)?, 2)));
        self.carriers.extend(hom);
        let copies = self.carriers.iter().skip(first).map(|&(_, d)| u64::from(d));
        self.ac = self.ac.saturating_add(copies.sum());
    }

    /// Adds the members of a stripe with one and with two copies to the planes of all `subjects`.
    fn add_planes(&mut self, members: &StripeMembers, subjects: usize, copies: [&[u64]; 2]) {
        for (plane, from) in self.planes.iter_mut().zip(copies) {
            plane.resize(subjects.div_ceil(64), 0);
            members.copy_bits(from, plane);
        }
    }

    fn add_stripe(
        &mut self,
        members: Option<&StripeMembers>,
        known: bool,
        scan: &StripeScan<'_>,
        planes: Option<usize>,
    ) {
        let state = &scan.state;
        self.known |= known;
        self.an = self.an.saturating_add(state.an_total);
        self.star_ac = self.star_ac.saturating_add(state.star_ac);
        let doses = [&scan.dose.one, &scan.dose.two];
        let [one, two] = doses.map(Bits::popcnt);
        let carriers = one.saturating_add(two);
        self.with_copies = self.with_copies.saturating_add(carriers);
        self.ac = self.ac.saturating_add(carriers).saturating_add(two);
        let Some(members) = members else {
            return;
        };
        if let Some(subjects) = planes
            && !members.runs.is_empty()
            && !is_rare(carriers, members.count)
        {
            self.add_planes(members, subjects, doses.map(Bits::as_words));
        } else {
            for (bits, dosage) in doses.into_iter().zip([1, 2]) {
                self.carriers.extend(
                    bits.iter()
                        .filter_map(|l| Some((members.index_of(u32::from(l.0))?, dosage))),
                );
            }
        }
        let word = |bits: &[u64], i: usize| bits.get(i).copied().unwrap_or(0);
        let taken = state.taken.as_words();
        members.select(|i, _| !word(taken, i), &mut self.missing);
        if state.zero_ploidy > 0 {
            let zero = state.zero.as_words();
            members.select(|i, _| word(zero, i), &mut self.absent);
        }
        if state.has_hap {
            let hap = state.hap.as_words();
            members.select(|i, _| word(hap, i), &mut self.haploid);
        }
        if state.has_star {
            let (one, two) = (state.star_one.as_words(), state.star_two.as_words());
            members.select(|i, _| word(one, i) | word(two, i), &mut self.star);
        }
    }
}

fn fill_called_plane_words(
    plane: &SitePlane,
    word_len: usize,
    rejected: &[u16],
    [one, two]: [&mut Vec<u64>; 2],
) {
    if let (Some(rare_all), Some(rare_hom)) = (plane.rare_carriers(), plane.rare_hom_alt()) {
        for (out, ids) in [(&mut *one, rare_all), (&mut *two, rare_hom)] {
            out.clear();
            out.resize(word_len, 0);
            for &id in ids {
                if let Some(w) = out.get_mut(usize::from(id >> 6)) {
                    *w |= 1_u64 << (id & 63);
                }
            }
        }
    } else {
        for (out, set) in [(&mut *one, plane.sets()[0]), (&mut *two, plane.sets()[1])] {
            out.clear();
            if let Some(words) = set.words() {
                out.extend_from_slice(words);
            }
            out.resize(word_len, 0);
            if set.words().is_none() {
                set.bitmap().word_range_to_bitset(0, out);
            }
        }
    }
    for out in [one, two] {
        for &local in rejected {
            if let Some(word) = out.get_mut(usize::from(local >> 6)) {
                *word &= !(1_u64 << (local & 63));
            }
        }
    }
}

fn count(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// Whether lists of so many carriers are shorter than planes of so many subjects.
pub(crate) const fn is_rare(carriers: u64, subjects: u64) -> bool {
    carriers.saturating_mul(SUBJECTS_PER_CARRIER) < subjects
}

/// Copies of the locus expected for each subject, used to impute missing genotypes. They can be wrong
/// if a page of karyotypes cannot be read; then [`KaryotypeTable::ensure_read`] fails, which
/// [`for_each_site`] calls.
///
/// [`KaryotypeTable::ensure_read`]: crate::karyotype_table::KaryotypeTable::ensure_read
pub(crate) fn expected_copies(
    ctx: QueryContext<'_>,
    window: WindowId,
    pos: u32,
    subject: GlobalSubjectId,
) -> u8 {
    match ctx.manifest.contig_kind(window.contig) {
        ContigPloidyKind::Autosome => 2,
        kind => expected_ploidy(
            ctx.partitions
                .karyotype(subject)
                .unwrap_or(SexKaryotype::Unknown),
            kind,
            pos,
            &ctx.manifest.par,
        ),
    }
}

/// Calls `visit` with the genotypes of every requested site of `window`, ascending. It may take them.
///
/// # Errors
/// Returns `.wtl` storage or decoding errors, or the first error of `visit`.
pub(crate) fn for_each_site(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    request: &RegionRequest<'_>,
    mut visit: impl FnMut(&mut SiteGenotypes) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let mut scan = WindowScan::load(ctx, window, request)?;
    scan.expect_called(|stripe| index.by_stripe.get(&stripe).map(|m| m.words.as_slice()));
    let sites = scan.sites.clone();
    let scanned = scan.stripe_ids();
    let depth = index.depth.as_ref();
    let planes = (index.planes && depth.is_none()).then_some(index.subjects.len());
    let mut depth = depth.map(|d| d.window(window)).transpose()?;
    let dosages = index.dosages.as_ref().map(|d| d.window(window));
    let mut dosages = dosages.transpose()?;
    let mut first = 0_usize;
    // One entry per allele of the position. Entries are used again to save allocations.
    let mut pending: Vec<SiteGenotypes> = Vec::new();
    let ensure = |pending: &mut Vec<SiteGenotypes>, slot: usize| {
        if slot >= pending.len() {
            pending.resize_with(slot.saturating_add(1), SiteGenotypes::default);
        }
    };
    scan.visit(|event| match event {
        Visit::Stripe { site, known, scan } => {
            let slot = site.saturating_sub(first);
            ensure(&mut pending, slot);
            if let Some(genotypes) = pending.get_mut(slot) {
                let members = index.by_stripe.get(&scan.stripe);
                genotypes.add_stripe(members, known, scan, planes);
            }
            Ok(())
        }
        Visit::Called {
            site,
            known,
            stripe,
            plane,
            rejected,
        } => {
            let slot = site.saturating_sub(first);
            ensure(&mut pending, slot);
            if let Some(genotypes) = pending.get_mut(slot)
                && let Some(members) = index.by_stripe.get(&stripe)
            {
                genotypes.known |= known;
                genotypes.add_called(members, plane, rejected, planes);
            }
            Ok(())
        }
        Visit::PositionDone(range) => {
            first = range.end;
            if pending.len() < range.len() {
                pending.resize_with(range.len(), SiteGenotypes::default);
            }
            let sites = sites.get(range).unwrap_or_default();
            for (genotypes, &(pos, uid)) in pending.iter_mut().zip(sites) {
                genotypes.pos = pos;
                genotypes.uid = Some(uid);
                for (stripe, members) in &index.by_stripe {
                    if !scanned.contains(stripe) {
                        members.select(|_, bits| bits, &mut genotypes.missing);
                    }
                }
                if let Some(dosages) = &mut dosages {
                    dosages.apply(genotypes)?;
                }
                if let Some(depth) = &mut depth {
                    depth.apply(genotypes);
                }
                visit(genotypes)?;
                genotypes.reset();
            }
            Ok(())
        }
    })?;
    // What `visit` asked for with `expected_copies`.
    ctx.partitions.karyotypes.ensure_read()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    #[test]
    fn bits_are_copied_to_the_numbers_of_the_subjects() {
        // Two stripes, the first with a gap at the start and one or more in between.
        for gap in [1_u64, 63, 64, 65, 200] {
            let first = (gap..400).filter(|s| !(gap + 70..gap + 75).contains(s));
            let second = (65_536..65_536 + 130).filter(|s| s % 97 != 0);
            let subjects: Vec<u64> = first.chain(second).collect();
            let set = subjects.iter().map(|&s| GlobalSubjectId(s)).collect();
            let index = SubjectIndex::new(set).unwrap();
            let mut plane = vec![0_u64; subjects.len().div_ceil(64)];
            let has = |s: u64| (s * s) % 7 < 3;
            for (stripe, members) in &index.by_stripe {
                assert!(!members.runs.is_empty());
                let mut local = vec![0_u64; members.words.len()];
                for s in 0..u64::try_from(local.len()).unwrap() * 64 {
                    let global = u64::from(stripe.0) * 65_536 + s;
                    local[usize::try_from(s / 64).unwrap()] |= u64::from(has(global)) << (s % 64);
                }
                members.copy_bits(&local, &mut plane);
            }
            for (i, &s) in subjects.iter().enumerate() {
                assert_eq!(plane[i / 64] >> (i % 64) & 1, u64::from(has(s)), "{s}");
            }
            let last = plane.last().unwrap();
            assert_eq!(
                last.checked_shr(u32::try_from(subjects.len() % 64).unwrap())
                    .unwrap_or(0),
                0
            );
        }
    }

    #[test]
    fn scattered_subjects_are_listed() {
        let subjects = (0..500).filter(|s| s % 2 == 0).map(GlobalSubjectId);
        let index = SubjectIndex::new(subjects.collect()).unwrap();
        assert!(index.by_stripe.values().all(|m| m.runs.is_empty()));
    }
}
