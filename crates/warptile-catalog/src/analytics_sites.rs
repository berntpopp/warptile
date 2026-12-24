//! Per-site genotypes of a chosen list of subjects, shared by polygenic scoring and GWAS.

use std::collections::{BTreeMap, BTreeSet};

use croaring::Bitmap;
use rayon::prelude::*;
use warptile_core::{
    AlleleUid, ContigPloidyKind, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot,
    SubjectStripeId, WindowId, expected_ploidy,
};

use crate::engine::WarptileEngine;
use crate::query::QueryContext;
use crate::query_stripe::StripeScan;
use crate::query_window::{RegionRequest, Visit, WindowScan};

/// Subjects of an analysis in ascending order, with constant-time lookup by stripe.
pub(crate) struct SubjectIndex {
    pub(crate) subjects: Vec<GlobalSubjectId>,
    by_stripe: BTreeMap<SubjectStripeId, StripeMembers>,
}

#[derive(Default)]
struct StripeMembers {
    /// Membership bits by stripe-local subject.
    words: Vec<u64>,
    /// Subject index by stripe-local subject (`u32::MAX` for non-members).
    index: Vec<u32>,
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
        })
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
    fn index_of(&self, local: u16) -> Option<u32> {
        self.index
            .get(usize::from(local))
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
}

impl SiteGenotypes {
    fn add_stripe(&mut self, members: Option<&StripeMembers>, known: bool, scan: &StripeScan<'_>) {
        let state = &scan.state;
        self.known |= known;
        self.an = self.an.saturating_add(state.an_total);
        self.star_ac = self.star_ac.saturating_add(state.star_ac);
        self.ac = self.ac.saturating_add(scan.dose.counts().ac);
        let Some(members) = members else {
            return;
        };
        for (bits, dosage) in [(&scan.dose.one, 1), (&scan.dose.two, 2)] {
            self.carriers.extend(
                bits.iter()
                    .filter_map(|l| Some((members.index_of(l.0)?, dosage))),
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
    let sites = scan.sites.clone();
    let scanned = scan.stripe_ids();
    let mut first = 0_usize;
    let mut pending: Vec<SiteGenotypes> = Vec::new();
    scan.visit(|event| match event {
        Visit::Stripe { site, known, scan } => {
            let slot = site.saturating_sub(first);
            if slot >= pending.len() {
                pending.resize_with(slot.saturating_add(1), SiteGenotypes::default);
            }
            if let Some(genotypes) = pending.get_mut(slot) {
                genotypes.add_stripe(index.by_stripe.get(&scan.stripe), known, scan);
            }
            Ok(())
        }
        Visit::PositionDone(range) => {
            first = range.end;
            pending.resize_with(range.len(), SiteGenotypes::default);
            for (mut genotypes, &(pos, uid)) in
                pending.drain(..).zip(sites.get(range).unwrap_or_default())
            {
                genotypes.pos = pos;
                genotypes.uid = Some(uid);
                for (stripe, members) in &index.by_stripe {
                    if !scanned.contains(stripe) {
                        members.select(|_, bits| bits, &mut genotypes.missing);
                    }
                }
                visit(&genotypes)?;
            }
            Ok(())
        }
    })
}

/// Maps `windows` in parallel and hands the results to `merge` in window order, holding only a few
/// results at a time, so floating-point sums do not depend on scheduling.
///
/// # Errors
/// Returns the first error of `map`.
pub(crate) fn map_windows_in_order<T: Sync, R: Send>(
    windows: &[T],
    map: impl Fn(&T) -> Result<R, CoreError> + Sync,
    mut merge: impl FnMut(R),
) -> Result<(), CoreError> {
    let batch = rayon::current_num_threads().saturating_mul(4).max(1);
    for chunk in windows.chunks(batch) {
        let results: Vec<R> = chunk.par_iter().map(&map).collect::<Result<_, _>>()?;
        results.into_iter().for_each(&mut merge);
    }
    Ok(())
}
