//! Treats genotypes that fail a condition as missing, for all scans of an engine.
//!
//! The condition is asked for every allele that a subject carries at a position. If it does not hold
//! for one of them, the callset has no genotype there: the subject counts as missing, and neither as a
//! subject without the allele nor with the genotype of another technology. Genotypes without any allele
//! are kept, as the store has no quality or depth of theirs.
//!
//! [`StripeScan`] applies this after the precedence of the technologies, so that every read path sees
//! the same genotypes.

use std::collections::{BTreeMap, VecDeque};
use std::fmt;
use std::sync::{Arc, Mutex, PoisonError};

use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, PrecedenceOrder,
    SubjectStripeId, VariantClass, WindowId,
};

use crate::analytics_group_condition::{GenotypeCondition, GroupVerdict};
use crate::engine::WarptileEngine;
use crate::query::{QueryContext, ScanSubjects};
use crate::query_bits::Bits;
use crate::query_eval::{ExpectedPloidy, LocusState};
use crate::query_stripe::StripeScan;
use crate::query_window::{RegionRequest, Visit, WindowScan};

/// Windows whose rejected genotypes are kept, as several scans of one follow each other.
const KEPT_WINDOWS: usize = 64;

fn offset_in(window: WindowId, pos: u32) -> Option<u16> {
    let offset = u64::from(pos).checked_sub(window.start_pos_0based())?;
    u16::try_from(offset).ok()
}

/// Genotypes of a window that count as missing.
#[derive(Debug, Default)]
pub struct RejectedCalls {
    /// Offset in the window in the upper half, and the stripe-local subject in the lower one.
    calls: BTreeMap<(SubjectStripeId, ModalitySlot), Vec<u32>>,
}

impl RejectedCalls {
    /// Collects genotypes as subject, technology and 0-based position in `window`.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for a position outside of the window, and
    /// [`CoreError::IntegerOverflow`] if a subject cannot map to a stripe.
    pub fn new(
        window: WindowId,
        calls: impl IntoIterator<Item = (GlobalSubjectId, ModalitySlot, u32)>,
    ) -> Result<Self, CoreError> {
        let mut out = Self::default();
        for (subject, modality, pos) in calls {
            let offset = offset_in(window, pos).ok_or(CoreError::InvalidInterval {
                start: pos,
                end: pos.saturating_add(1),
            })?;
            out.add(subject.stripe_id()?, modality, offset, subject.local_id());
        }
        out.sort();
        Ok(out)
    }

    fn add(&mut self, id: SubjectStripeId, by: ModalitySlot, offset: u16, local: LocalSubjectId) {
        let call = u32::from(offset) << 16 | u32::from(local.0);
        self.calls.entry((id, by)).or_default().push(call);
    }

    fn sort(&mut self) {
        for calls in self.calls.values_mut() {
            calls.sort_unstable();
            calls.dedup();
            calls.shrink_to_fit();
        }
    }

    /// Number of genotypes.
    #[must_use]
    pub fn len(&self) -> usize {
        self.calls.values().map(Vec::len).sum()
    }

    /// Whether no genotype is missing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.calls.is_empty()
    }

    /// Stripe-local subjects with a rejected genotype at an offset.
    fn at(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        offset: u16,
    ) -> impl Iterator<Item = u16> {
        let calls = self.calls.get(&(stripe, modality));
        let calls = calls.map(Vec::as_slice).unwrap_or_default();
        let first = calls.partition_point(|call| call >> 16 < u32::from(offset));
        let here = calls.iter().skip(first);
        let here = here.take_while(move |call| *call >> 16 == u32::from(offset));
        here.filter_map(|call| u16::try_from(call & 0xffff).ok())
    }
}

/// A genotype for which the tiles do not decide a condition.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UndecidedCall {
    /// Zero-based position.
    pub pos_0based: u32,
    /// The allele.
    pub allele_uid: AlleleUid,
    /// The subject.
    pub subject: GlobalSubjectId,
    /// Technology of its callset.
    pub modality: ModalitySlot,
    /// Number that the condition gave.
    pub case: u16,
}

enum Rejected {
    /// The tiles decide the condition whenever a window is read.
    ByTiles {
        condition: GenotypeCondition,
        kept: Mutex<VecDeque<(WindowId, Arc<RejectedCalls>)>>,
    },
    Known(BTreeMap<WindowId, Arc<RejectedCalls>>),
}

/// Which genotypes count as missing, see [`WarptileEngine::set_call_filter`].
pub struct CallFilter {
    rejected: Rejected,
    /// Number of rejected genotypes of the windows read so far.
    counts: Mutex<BTreeMap<WindowId, usize>>,
}

impl fmt::Debug for CallFilter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("CallFilter").finish_non_exhaustive()
    }
}

impl CallFilter {
    /// Rejects genotypes with an allele for which `condition`, which must not depend on the coverage
    /// or be open for carriers, does not hold.
    #[must_use]
    pub fn by_tiles(condition: GenotypeCondition) -> Self {
        Self::of(Rejected::ByTiles {
            condition,
            kept: Mutex::default(),
        })
    }

    /// Rejects these genotypes.
    #[must_use]
    pub fn known(calls: BTreeMap<WindowId, RejectedCalls>) -> Self {
        let calls = calls.into_iter().map(|(id, calls)| (id, Arc::new(calls)));
        Self::of(Rejected::Known(calls.collect()))
    }

    fn of(rejected: Rejected) -> Self {
        Self {
            rejected,
            counts: Mutex::default(),
        }
    }

    /// Number of rejected genotypes in the windows read so far, where one that several technologies
    /// have counts for each.
    #[must_use]
    pub fn rejected_calls(&self) -> usize {
        let counts = self.counts.lock().unwrap_or_else(PoisonError::into_inner);
        counts.values().sum()
    }

    /// The rejected genotypes of a window.
    pub(crate) fn window(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
    ) -> Result<Arc<RejectedCalls>, CoreError> {
        let calls = match &self.rejected {
            Rejected::Known(calls) => calls.get(&window).cloned().unwrap_or_default(),
            Rejected::ByTiles { condition, kept } => {
                let find = |kept: &VecDeque<(WindowId, Arc<RejectedCalls>)>| {
                    let mut kept = kept.iter();
                    kept.find(|(id, _)| *id == window).map(|(_, c)| c.clone())
                };
                let lock = || kept.lock().unwrap_or_else(PoisonError::into_inner);
                if let Some(calls) = find(&lock()) {
                    return Ok(calls);
                }
                let mut calls = RejectedCalls::default();
                for_each_failing(ctx, window, condition, |stripe, call| {
                    // Positions of a scan are in its window.
                    if let Some(offset) = offset_in(window, call.pos) {
                        calls.add(stripe, call.modality, offset, call.subject.local_id());
                    }
                })?;
                calls.sort();
                let calls = Arc::new(calls);
                let mut kept = lock();
                if kept.len() >= KEPT_WINDOWS {
                    kept.pop_front();
                }
                kept.push_back((window, calls.clone()));
                calls
            }
        };
        let mut counts = self.counts.lock().unwrap_or_else(PoisonError::into_inner);
        counts.insert(window, calls.len());
        Ok(calls)
    }
}

/// A genotype for which a condition does not hold.
struct Failing {
    pos: u32,
    uid: AlleleUid,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    /// Of [`GroupVerdict::Open`].
    case: Option<u16>,
}

/// Visits the carriers of each allele of a window for whom `condition` does not hold, by technology.
fn for_each_failing(
    ctx: QueryContext<'_>,
    window: WindowId,
    condition: &GenotypeCondition,
    mut visit: impl FnMut(SubjectStripeId, Failing),
) -> Result<(), CoreError> {
    let Some((_, row)) = condition.rows().first() else {
        return Ok(());
    };
    let ctx = QueryContext {
        call_filter: None,
        scanned: ScanSubjects::All,
        ..ctx
    };
    let used = |modality: &ModalitySlot| {
        let mut vectors = ctx.vectors.values();
        vectors.any(|vector| !vector.effective_active(*modality).is_empty())
    };
    for modality in ModalitySlot::ALL.into_iter().filter(used) {
        let request = RegionRequest {
            contig: window.contig,
            range: 0..u32::MAX,
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: Some(modality),
            alleles: None,
        };
        let mut scan = WindowScan::load(ctx, window, &request)?;
        if condition.needs_gq() {
            scan.load_exact_quality()?;
        }
        let sites = scan.sites.clone();
        scan.visit(|event| {
            let Visit::Stripe { site, scan, .. } = event else {
                return Ok(());
            };
            let Some(&(pos, uid)) = sites.get(site) else {
                return Ok(());
            };
            if scan.dose.is_empty() {
                return Ok(());
            }
            let calls = scan.stripe_locus(Some(uid));
            calls.for_each_call(&scan.state, |modality, local, gq, pass| {
                let dosage = scan.dose.dosage_of(local.0);
                if dosage == 0 {
                    return;
                }
                let is_het = dosage == 1 && scan.state.dip.contains(local.0);
                let case = match row.carrier(is_het, pass, gq) {
                    GroupVerdict::Holds => return,
                    GroupVerdict::Fails => None,
                    GroupVerdict::Open(case) => Some(case),
                };
                let failing = Failing {
                    pos,
                    uid,
                    subject: GlobalSubjectId::from_stripe_and_local(scan.stripe, local),
                    modality,
                    case,
                };
                visit(scan.stripe, failing);
            });
            Ok(())
        })?;
    }
    Ok(())
}

impl WarptileEngine {
    /// Lets all following scans of this handle treat the genotypes that `filter` rejects as missing.
    /// Nothing is persisted, and stored summaries are not used as long as there is a filter.
    pub fn set_call_filter(&mut self, filter: Option<CallFilter>) {
        self.call_filter = filter.map(Box::new);
    }

    /// The filter given to [`Self::set_call_filter`].
    #[must_use]
    pub fn call_filter(&self) -> Option<&CallFilter> {
        self.call_filter.as_deref()
    }

    /// Genotypes of a window with an allele for which `condition` fails, as [`RejectedCalls::new`]
    /// takes them, and those that it leaves open.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    #[expect(clippy::type_complexity, reason = "two plain lists")]
    pub fn failing_calls(
        &self,
        window: WindowId,
        condition: &GenotypeCondition,
    ) -> Result<
        (
            Vec<(GlobalSubjectId, ModalitySlot, u32)>,
            Vec<UndecidedCall>,
        ),
        CoreError,
    > {
        let (mut failing, mut open) = (Vec::new(), Vec::new());
        for_each_failing(self.query_context(), window, condition, |_, call| {
            let Some(case) = call.case else {
                failing.push((call.subject, call.modality, call.pos));
                return;
            };
            open.push(UndecidedCall {
                pos_0based: call.pos,
                allele_uid: call.uid,
                subject: call.subject,
                modality: call.modality,
                case,
            });
        })?;
        Ok((failing, open))
    }
}

/// Rejected genotypes of the window of a scan.
#[derive(Clone)]
pub(crate) struct RejectedHere {
    calls: Arc<RejectedCalls>,
    window: WindowId,
}

impl RejectedHere {
    /// `None` without a filter, or if it rejects nothing in the window.
    pub(crate) fn of(ctx: QueryContext<'_>, window: WindowId) -> Result<Option<Self>, CoreError> {
        let calls = ctx.call_filter.map(|filter| filter.window(ctx, window));
        let calls = calls.transpose()?.filter(|calls| !calls.is_empty());
        Ok(calls.map(|calls| Self { calls, window }))
    }

    pub(crate) fn at(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        pos: u32,
    ) -> impl Iterator<Item = u16> {
        let calls =
            offset_in(self.window, pos).map(|offset| self.calls.at(stripe, modality, offset));
        calls.into_iter().flatten()
    }
}

impl LocusState {
    /// Takes the genotypes of `subjects` away.
    fn remove(&mut self, subjects: &Bits, expected: &ExpectedPloidy, par: bool) {
        let planes = [
            &mut self.taken,
            &mut self.hap,
            &mut self.dip,
            &mut self.star_one,
            &mut self.star_two,
        ];
        for plane in planes.into_iter().chain(&mut self.claimed) {
            plane.andnot(subjects);
        }
        self.finish_counts(expected, par);
    }
}

impl StripeScan<'_> {
    /// Makes rejected genotypes at the current position missing, after an evaluation.
    pub(crate) fn reject_calls(&mut self, par: bool) {
        let Some(rejected) = &self.rejected else {
            return;
        };
        let mut found: Option<Bits> = None;
        for (evidence, claimed) in self.evidence.iter().zip(&self.state.claimed) {
            for local in rejected.at(self.stripe, evidence.modality, self.pos) {
                if claimed.contains(local) {
                    let found = found.get_or_insert_with(|| Bits::new(self.words));
                    found.set(local);
                }
            }
        }
        if let Some(found) = found {
            self.state.remove(&found, &self.expected, par);
        }
    }
}
