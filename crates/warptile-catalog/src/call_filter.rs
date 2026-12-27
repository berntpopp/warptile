//! Treats genotypes that fail a condition as missing, for all scans of an engine.
//!
//! The condition is asked for every allele that a subject carries at a position. An allele for which it
//! does not hold is missing: the subject counts neither as one without the allele nor with the genotype
//! of another technology. The other alleles of the position are judged apart, as if each were on a line
//! of its own. For them the genotype is missing only if values of the whole call, such as its quality,
//! already rule the condition out. Genotypes without any allele are kept, as the store has no quality
//! or depth of theirs.
//!
//! [`StripeScan`] applies this after the precedence of the technologies, so that every read path sees
//! the same genotypes.

use std::collections::{BTreeMap, VecDeque};
use std::fmt;
use std::sync::{Arc, Mutex, PoisonError};

use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, SubjectStripeId,
    VariantClass, WindowId,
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

/// A genotype that counts as missing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RejectedCall {
    /// Zero-based position.
    pub pos_0based: u32,
    /// The only allele for which it is missing, or `None` if it is for all of the position.
    pub allele_uid: Option<AlleleUid>,
    /// The subject.
    pub subject: GlobalSubjectId,
    /// Technology of its callset.
    pub modality: ModalitySlot,
}

/// Offset in the window, and what else calls have in common. `None` as the allele comes first.
type Place = (u16, Option<AlleleUid>, SubjectStripeId, ModalitySlot);

/// Genotypes of a window that count as missing.
#[derive(Debug, Default)]
pub struct RejectedCalls {
    /// Stripe-local subjects, which may repeat.
    calls: BTreeMap<Place, Vec<u16>>,
}

impl RejectedCalls {
    /// Adds a genotype of `window`.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for a position outside of the window, and
    /// [`CoreError::IntegerOverflow`] if the subject cannot map to a stripe.
    pub fn add(&mut self, window: WindowId, call: &RejectedCall) -> Result<(), CoreError> {
        let pos = call.pos_0based;
        let offset = offset_in(window, pos).ok_or(CoreError::InvalidInterval {
            start: pos,
            end: pos.saturating_add(1),
        })?;
        let stripe = call.subject.stripe_id()?;
        let place = (offset, call.allele_uid, stripe, call.modality);
        let calls = self.calls.entry(place).or_default();
        calls.push(call.subject.local_id().0);
        Ok(())
    }

    /// Number of missing genotypes, however many alleles they are missing for.
    #[must_use]
    pub fn len(&self) -> usize {
        let mut out = 0_usize;
        let mut here: Vec<(SubjectStripeId, ModalitySlot, u16)> = Vec::new();
        let mut places = self.calls.iter().peekable();
        while let Some((&(offset, _, stripe, modality), calls)) = places.next() {
            here.extend(calls.iter().map(|local| (stripe, modality, *local)));
            if places.peek().is_none_or(|(next, _)| next.0 != offset) {
                here.sort_unstable();
                here.dedup();
                out = out.saturating_add(here.len());
                here.clear();
            }
        }
        out
    }

    /// Whether no genotype is missing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.calls.is_empty()
    }

    fn at(&self, place: &Place) -> &[u16] {
        self.calls.get(place).map_or(&[], Vec::as_slice)
    }
}

/// Conditions on a call and an allele that it has.
#[derive(Debug)]
pub struct CallConditions {
    /// Whether the call counts for the allele.
    pub own: GenotypeCondition,
    /// Whether it counts for the other alleles of the position. Holds wherever `own` does.
    pub of_call: GenotypeCondition,
}

/// A genotype for which the tiles do not decide [`CallConditions`].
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
    /// Verdict of [`CallConditions::own`].
    pub own: GroupVerdict,
    /// Verdict of [`CallConditions::of_call`].
    pub of_call: GroupVerdict,
}

enum Rejected {
    /// The tiles decide the condition whenever a window is read.
    ByTiles {
        conditions: CallConditions,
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
    /// Rejects genotypes for which `conditions`, which must not depend on the coverage or be open for
    /// carriers, do not hold.
    #[must_use]
    pub fn by_tiles(conditions: CallConditions) -> Self {
        Self::of(Rejected::ByTiles {
            conditions,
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
            Rejected::ByTiles { conditions, kept } => {
                let find = |kept: &VecDeque<(WindowId, Arc<RejectedCalls>)>| {
                    let mut kept = kept.iter();
                    kept.find(|(id, _)| *id == window).map(|(_, c)| c.clone())
                };
                let lock = || kept.lock().unwrap_or_else(PoisonError::into_inner);
                if let Some(calls) = find(&lock()) {
                    return Ok(calls);
                }
                // There are no open calls.
                let calls = Arc::new(failing_calls(ctx, window, conditions, |_| {})?);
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

/// The genotypes of a window for which `conditions` do not hold, by technology. Those for which the
/// tiles leave this open go to `open`, ascending by position and allele.
fn failing_calls(
    ctx: QueryContext<'_>,
    window: WindowId,
    conditions: &CallConditions,
    mut open: impl FnMut(&UndecidedCall),
) -> Result<RejectedCalls, CoreError> {
    let mut out = RejectedCalls::default();
    let rows = [&conditions.own, &conditions.of_call].map(|c| c.rows().first());
    let [Some((_, own_row)), Some((_, call_row))] = rows else {
        return Ok(out);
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
        if conditions.own.needs_gq() || conditions.of_call.needs_gq() {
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
            let Some(offset) = offset_in(window, pos) else {
                return Ok(());
            };
            let [mut own_failing, mut call_failing] = [Vec::new(), Vec::new()];
            calls.for_each_call(&scan.state, |modality, local, gq, pass| {
                let dosage = scan.dose.dosage_of(local.0);
                if dosage == 0 {
                    return;
                }
                let is_het = dosage == 1 && scan.state.dip.contains(local.0);
                let own = own_row.carrier(is_het, pass, gq);
                if own == GroupVerdict::Holds {
                    return;
                }
                let of_call = call_row.carrier(is_het, pass, gq);
                match (own, of_call) {
                    (_, GroupVerdict::Fails) => call_failing.push(local.0),
                    (GroupVerdict::Fails, GroupVerdict::Holds) => own_failing.push(local.0),
                    _ => open(&UndecidedCall {
                        pos_0based: pos,
                        allele_uid: uid,
                        subject: GlobalSubjectId::from_stripe_and_local(scan.stripe, local),
                        modality,
                        own,
                        of_call,
                    }),
                }
            });
            for (allele, failing) in [(None, call_failing), (Some(uid), own_failing)] {
                if !failing.is_empty() {
                    let place = (offset, allele, scan.stripe, modality);
                    out.calls.entry(place).or_default().extend(failing);
                }
            }
            Ok(())
        })?;
    }
    Ok(out)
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

    /// Genotypes of a window for which `conditions` do not hold. Those for which the tiles leave this
    /// open go to `open`, by technology and ascending by position and allele.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub fn failing_calls(
        &self,
        window: WindowId,
        conditions: &CallConditions,
        open: impl FnMut(&UndecidedCall),
    ) -> Result<RejectedCalls, CoreError> {
        self.leaving_tile_cache(window, || {
            failing_calls(self.query_context(), window, conditions, open)
        })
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

    /// Stripe-local subjects whose genotype of `modality` at `pos` is missing for all alleles, or only
    /// for `allele`.
    fn at(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        pos: u32,
        allele: Option<AlleleUid>,
    ) -> &[u16] {
        let offset = offset_in(self.window, pos);
        offset.map_or(&[], |offset| {
            self.calls.at(&(offset, allele, stripe, modality))
        })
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
    /// Makes genotypes at the current position missing that are rejected for all alleles, or only for
    /// `allele`, after an evaluation.
    pub(crate) fn reject_calls(&mut self, allele: Option<AlleleUid>, par: bool) {
        let Some(rejected) = &self.rejected else {
            return;
        };
        let mut found: Option<Bits> = None;
        for (evidence, claimed) in self.evidence.iter().zip(&self.state.claimed) {
            for &local in rejected.at(self.stripe, evidence.modality, self.pos, allele) {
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

    /// Whether [`Self::reject_calls`] can change something for `allele` alone.
    pub(crate) fn rejects_only(&self, allele: AlleleUid) -> bool {
        self.rejected.as_ref().is_some_and(|rejected| {
            let mut modalities = self.evidence.iter().map(|evidence| evidence.modality);
            modalities.any(|m| {
                !rejected
                    .at(self.stripe, m, self.pos, Some(allele))
                    .is_empty()
            })
        })
    }

    /// Replaces `out` by the subjects whose genotype at `pos` is rejected for `allele`, ascending,
    /// where [`Self::seek_called`] holds.
    pub(crate) fn rejected_of(&self, pos: u32, allele: AlleleUid, out: &mut Vec<u16>) {
        out.clear();
        if let (Some(rejected), Some(evidence)) = (&self.rejected, self.evidence.first()) {
            for allele in [None, Some(allele)] {
                out.extend(rejected.at(self.stripe, evidence.modality, pos, allele));
            }
            out.sort_unstable();
            out.dedup();
        }
    }
}
