//! Per-site genotypes of a chosen list of subjects, shared by polygenic scoring and GWAS.

use std::collections::{BTreeMap, BTreeSet};
use std::time::{Duration, Instant};

use croaring::Bitmap;
use rayon::prelude::*;
use warptile_core::{
    AlleleUid, ContigPloidyKind, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot,
    SubjectStripeId, WindowId, expected_ploidy,
};
use warptile_stripe::SitePlane;

use crate::analytics_depth::{DepthFilter, IndexedDepth};
use crate::engine::WarptileEngine;
use crate::query::QueryContext;
use crate::query_stripe::StripeScan;
use crate::query_window::{RegionRequest, Visit, WindowScan};

/// Most windows per thread of which [`map_windows_in_order`] holds results.
const MOST_PER_THREAD: usize = 256;
/// Parts of a batch of windows, per thread.
const PARTS_PER_THREAD: usize = 16;

/// Subjects of an analysis in ascending order, with constant-time lookup by stripe.
pub(crate) struct SubjectIndex {
    pub(crate) subjects: Vec<GlobalSubjectId>,
    by_stripe: BTreeMap<SubjectStripeId, StripeMembers>,
    depth: Option<IndexedDepth>,
}

#[derive(Default)]
struct StripeMembers {
    /// Membership bits by stripe-local subject.
    words: Vec<u64>,
    /// Subject index by stripe-local subject (`u32::MAX` for non-members).
    index: Vec<u32>,
    count: u64,
}

impl SubjectIndex {
    pub(crate) fn new(subjects: BTreeSet<GlobalSubjectId>) -> Result<Self, CoreError> {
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
        Ok(Self {
            subjects: subjects.into_iter().collect(),
            by_stripe,
            depth: None,
        })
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
        let mut subjects = BTreeSet::new();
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
}

impl StripeMembers {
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
    /// Subjects with one or two copies.
    pub(crate) carriers: Vec<(u32, u8)>,
    /// Subjects without a genotype.
    pub(crate) missing: Vec<u32>,
    /// Subjects without a copy of the locus (such as chrY in females).
    pub(crate) absent: Vec<u32>,
    /// Subjects with one copy of the locus.
    pub(crate) haploid: Vec<u32>,
    /// Subjects with at least one `*` copy.
    pub(crate) star: Vec<u32>,
    /// Memory for the carriers and homozygous carriers of a plane.
    pub(crate) scratch: [Vec<u32>; 2],
}

/// Replaces `out` by the members of `set`, ascending.
fn read_members(set: &Bitmap, out: &mut Vec<u32>) {
    // Reading all at once is several times faster than stepping through them.
    out.resize(usize::try_from(set.cardinality()).unwrap_or(0), 0);
    let read = set.iter().next_many(out);
    out.truncate(read);
}

impl SiteGenotypes {
    /// Forgets the site but keeps the memory of its lists.
    fn reset(&mut self) {
        (self.pos, self.uid, self.known) = (0, None, false);
        (self.ac, self.an, self.star_ac) = (0, 0, 0);
        self.carriers.clear();
        for list in [
            &mut self.missing,
            &mut self.absent,
            &mut self.haploid,
            &mut self.star,
        ] {
            list.clear();
        }
    }

    /// Adds a stripe where every member has two copies of the locus and a genotype without `*`.
    fn add_called(&mut self, members: &StripeMembers, plane: Option<&SitePlane>) {
        self.an = self.an.saturating_add(members.count.saturating_mul(2));
        let Some(plane) = plane else {
            return;
        };
        let first = self.carriers.len();
        let [all, hom_alt] = &mut self.scratch;
        read_members(plane.carriers(), all);
        read_members(plane.hom_alt(), hom_alt);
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

    fn add_stripe(&mut self, members: Option<&StripeMembers>, known: bool, scan: &StripeScan<'_>) {
        let state = &scan.state;
        self.known |= known;
        self.an = self.an.saturating_add(state.an_total);
        self.star_ac = self.star_ac.saturating_add(state.star_ac);
        self.ac = self.ac.saturating_add(scan.dose.ac());
        let Some(members) = members else {
            return;
        };
        for (bits, dosage) in [(&scan.dose.one, 1), (&scan.dose.two, 2)] {
            self.carriers.extend(
                bits.iter()
                    .filter_map(|l| Some((members.index_of(u32::from(l.0))?, dosage))),
            );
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

/// Copies of the locus expected for each subject, used to impute missing genotypes.
pub(crate) fn expected_copies(
    ctx: QueryContext<'_>,
    window: WindowId,
    pos: u32,
    subject: GlobalSubjectId,
) -> u8 {
    match ctx.manifest.contig_kind(window.contig) {
        ContigPloidyKind::Autosome => 2,
        kind => expected_ploidy(
            ctx.partitions.karyotype(subject),
            kind,
            pos,
            &ctx.manifest.par,
        ),
    }
}

/// Calls `visit` with the genotypes of every requested site of `window`, ascending.
///
/// # Errors
/// Returns `.wtl` storage or decoding errors, or the first error of `visit`.
pub(crate) fn for_each_site(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    request: &RegionRequest<'_>,
    mut visit: impl FnMut(&SiteGenotypes) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let mut scan = WindowScan::load(ctx, window, request)?;
    scan.expect_called(|stripe| index.by_stripe.get(&stripe).map(|m| m.words.as_slice()));
    let sites = scan.sites.clone();
    let scanned = scan.stripe_ids();
    let depth = index.depth.as_ref();
    let mut depth = depth.map(|d| d.window(window)).transpose()?;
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
                genotypes.add_stripe(index.by_stripe.get(&scan.stripe), known, scan);
            }
            Ok(())
        }
        Visit::Called {
            site,
            known,
            stripe,
            plane,
        } => {
            let slot = site.saturating_sub(first);
            ensure(&mut pending, slot);
            if let Some(genotypes) = pending.get_mut(slot)
                && let Some(members) = index.by_stripe.get(&stripe)
            {
                genotypes.known |= known;
                genotypes.add_called(members, plane);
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
                if let Some(depth) = &mut depth {
                    depth.apply(genotypes);
                }
                visit(genotypes)?;
                genotypes.reset();
            }
            Ok(())
        }
    })
}

/// Maps `windows` in parallel and hands the results to `merge` in window order, holding only a few
/// results at a time, so floating-point sums do not depend on scheduling.
///
/// A thread gets several windows at once if they take little time, as those of chip data do.
///
/// # Errors
/// Returns the first error of `map`.
pub(crate) fn map_windows_in_order<T: Sync, R: Send>(
    windows: &[T],
    map: impl Fn(&T) -> Result<R, CoreError> + Sync,
    mut merge: impl FnMut(R),
) -> Result<(), CoreError> {
    let threads = rayon::current_num_threads().max(1);
    let (mut left, mut size) = (windows, threads.saturating_mul(4));
    while !left.is_empty() {
        let (now, later) = left.split_at(size.min(left.len()));
        left = later;
        let started = Instant::now();
        // The threads wait for the last part of a batch, so that parts have to be small.
        let part = (now.len() / threads.saturating_mul(PARTS_PER_THREAD)).max(1);
        let results = now.par_iter().with_min_len(part).map(&map);
        let results: Vec<R> = results.collect::<Result<_, _>>()?;
        let elapsed = started.elapsed();
        if elapsed < Duration::from_millis(100) {
            let most = threads.saturating_mul(MOST_PER_THREAD);
            size = size.saturating_mul(2).min(most);
        } else if elapsed > Duration::from_millis(400) {
            size = (size / 2).max(threads.saturating_mul(4));
        }
        results.into_iter().for_each(&mut merge);
    }
    Ok(())
}
