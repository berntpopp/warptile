//! Opt-in `--assume-hom-ref` policy and multi-modality promotion evaluator (`#70`, `#83.5`).

use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

use warptile_core::{ContigId, CoreError, SubjectStripeId, WindowId};

use super::ModEvidence;

type SubjectCoverageMaskFn =
    Arc<dyn Fn(SubjectStripeId, ContigId, u32, &mut [u64]) -> Result<(), CoreError> + Send + Sync>;

/// Opt-in policy treating absent (`Band0Uncallable`) genotypes as homozygous-reference (`0/0`),
/// matching `bcftools merge -0` semantics genome-wide, within target BED intervals (`#70`), or
/// scoped per subject to `.wcov` coverage/target tracks (`#83.5`).
#[derive(Clone)]
pub struct AssumeHomRef {
    /// Optional sorted, merged 0-based half-open intervals `[start, end)` per contig.
    /// `None` applies genome-wide across all contigs and positions.
    targets: Option<BTreeMap<ContigId, Vec<(u32, u32)>>>,
    /// Optional per-subject coverage mask resolver for `--assume-hom-ref-coverage` (`#83.5`).
    subject_coverage: Option<SubjectCoverageMaskFn>,
    /// Optional SHA-256 fingerprint of the `.wcov` coverage layer for cache/LOCO digests.
    coverage_digest: Option<[u8; 32]>,
}

impl fmt::Debug for AssumeHomRef {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AssumeHomRef")
            .field("targets", &self.targets)
            .field("has_subject_coverage", &self.subject_coverage.is_some())
            .field("coverage_digest", &self.coverage_digest)
            .finish()
    }
}

impl PartialEq for AssumeHomRef {
    fn eq(&self, other: &Self) -> bool {
        self.targets == other.targets
            && self.coverage_digest == other.coverage_digest
            && match (&self.subject_coverage, &other.subject_coverage) {
                (None, None) => true,
                (Some(a), Some(b)) => Arc::ptr_eq(a, b),
                _ => false,
            }
    }
}

impl Eq for AssumeHomRef {}

impl AssumeHomRef {
    /// Treats absent genotypes as hom-ref (`0/0`) across all contigs and positions.
    #[must_use]
    pub const fn genome_wide() -> Self {
        Self {
            targets: None,
            subject_coverage: None,
            coverage_digest: None,
        }
    }

    /// Treats absent genotypes as hom-ref (`0/0`) only at spans overlapping `targets`.
    #[must_use]
    pub fn with_targets(mut targets: BTreeMap<ContigId, Vec<(u32, u32)>>) -> Self {
        for spans in targets.values_mut() {
            spans.sort_unstable();
            let mut merged: Vec<(u32, u32)> = Vec::with_capacity(spans.len());
            for (start, end) in spans.drain(..) {
                if start >= end {
                    continue;
                }
                if let Some(last) = merged.last_mut()
                    && start <= last.1
                {
                    last.1 = last.1.max(end);
                } else {
                    merged.push((start, end));
                }
            }
            *spans = merged;
        }
        Self {
            targets: Some(targets),
            subject_coverage: None,
            coverage_digest: None,
        }
    }

    /// Restricts hom-ref promotion per subject via `fill_mask(stripe, contig, pos, mask)`, where
    /// bit `local_id` is set iff `(stripe, local_id)` is covered at `(contig, pos)` (`#83.5`).
    #[must_use]
    pub fn with_subject_coverage<F>(mut self, fill_mask: F) -> Self
    where
        F: Fn(SubjectStripeId, ContigId, u32, &mut [u64]) -> Result<(), CoreError>
            + Send
            + Sync
            + 'static,
    {
        self.subject_coverage = Some(Arc::new(fill_mask));
        self
    }

    /// Attaches the `.wcov` coverage sidecar SHA-256 fingerprint for LOCO/cache invalidation.
    #[must_use]
    pub const fn with_coverage_digest(mut self, digest: [u8; 32]) -> Self {
        self.coverage_digest = Some(digest);
        self
    }

    /// Returns the attached `.wcov` coverage sidecar SHA-256 fingerprint, if any.
    #[must_use]
    pub const fn coverage_digest(&self) -> Option<&[u8; 32]> {
        self.coverage_digest.as_ref()
    }

    /// Fills `mask` with per-subject coverage bits at `(stripe, contig, pos)`. Returns `Ok(true)`
    /// when a subject-coverage predicate is active, or `Ok(false)` when all subjects are eligible.
    ///
    /// # Errors
    /// Propagates any `.wcov` I/O or decode error from the coverage callback.
    pub(crate) fn fill_subject_coverage(
        &self,
        stripe: SubjectStripeId,
        contig: ContigId,
        pos: u32,
        mask: &mut [u64],
    ) -> Result<bool, CoreError> {
        let Some(fill) = &self.subject_coverage else {
            return Ok(false);
        };
        mask.fill(0);
        fill(stripe, contig, pos, mask)?;
        Ok(true)
    }

    /// Returns `true` when `(contig, pos)` lies within the assume-hom-ref scope.
    #[must_use]
    pub fn covers(&self, contig: ContigId, pos: u32) -> bool {
        self.covers_span(contig, pos, 1)
    }

    /// Returns `true` when the half-open reference span `[start, start + len.max(1))` overlaps at
    /// least one target interval (always `true` when genome-wide, `#70` / M5).
    #[must_use]
    pub fn covers_span(&self, contig: ContigId, start: u32, len: u32) -> bool {
        let Some(targets) = &self.targets else {
            return true;
        };
        let Some(spans) = targets.get(&contig) else {
            return false;
        };
        let end = start.saturating_add(len.max(1));
        let idx = spans.partition_point(|&(_, span_end)| span_end <= start);
        spans
            .get(idx)
            .is_some_and(|&(span_start, _)| span_start < end)
    }

    /// Returns `true` when scoped to explicit target BED intervals or per-subject coverage tracks.
    #[must_use]
    pub const fn has_targets(&self) -> bool {
        self.targets.is_some() || self.subject_coverage.is_some()
    }

    /// Returns `true` when per-subject `.wcov` coverage scoping is active (`#83.5`).
    #[must_use]
    pub const fn has_subject_coverage(&self) -> bool {
        self.subject_coverage.is_some()
    }

    /// Returns the merged target BED intervals per contig, or `None` when genome-wide.
    #[must_use]
    pub const fn targets(&self) -> Option<&BTreeMap<ContigId, Vec<(u32, u32)>>> {
        self.targets.as_ref()
    }

    /// Returns `true` when `window` overlaps at least one target interval (always `true` if
    /// genome-wide).
    #[must_use]
    pub fn overlaps_window(&self, window: WindowId) -> bool {
        let Some(targets) = &self.targets else {
            return true;
        };
        let Some(spans) = targets.get(&window.contig) else {
            return false;
        };
        let win_start = u32::try_from(window.start_pos_0based()).unwrap_or(u32::MAX);
        let win_end = u32::try_from(window.end_pos_0based()).unwrap_or(u32::MAX);
        let idx = spans.partition_point(|&(_, end)| end <= win_start);
        spans.get(idx).is_some_and(|&(start, _)| start < win_end)
    }
}

/// Promotes absent subjects to passing hom-ref (`0/0`) using an optional precomputed per-subject
/// coverage bitmask (`None` promotes all active subjects without evidence).
pub(crate) fn apply_assume_hom_ref_with_mask(mods: &mut [ModEvidence], cov_mask: Option<&[u64]>) {
    let words = mods.first().map_or(0, |m| m.ref_pass.as_words().len());
    for w in 0..words {
        let allowed = cov_mask.map_or(u64::MAX, |mask| mask.get(w).copied().unwrap_or(0));
        if allowed == 0 {
            continue;
        }
        let mut claimed = 0_u64;
        for m in mods.iter() {
            claimed |= m.any_evidence_word(w);
        }
        for m in mods.iter_mut() {
            if !m.in_scope {
                continue;
            }
            let active = m.active.as_words().get(w).copied().unwrap_or(0);
            let promote = active & allowed & !claimed;
            if promote != 0 {
                if let Some(slot) = m.ref_pass.words_mut().get_mut(w) {
                    *slot |= promote;
                }
                if let Some(slot) = m.called.words_mut().get_mut(w) {
                    *slot |= promote;
                }
                claimed |= promote;
            }
        }
    }
}

/// Promotes absent subjects to passing hom-ref (`0/0`) ONLY when *no* in-scope modality in `mods`
/// has any evidence for that subject (called ref at any band, carrier, explicit `*`, inferred `*`,
/// or explicit `./.` `Band0` interval), assigning the promoted subject to the highest-precedence
/// in-scope modality (`#70` B1 + H1, `#83.5` per-subject `.wcov` mask).
///
/// # Errors
/// Propagates any `.wcov` I/O or decode error from `policy`.
pub(crate) fn apply_assume_hom_ref_all(
    mods: &mut [ModEvidence],
    stripe: SubjectStripeId,
    contig: ContigId,
    pos: u32,
    policy: Option<&AssumeHomRef>,
) -> Result<(), CoreError> {
    let words = mods.first().map_or(0, |m| m.ref_pass.as_words().len());
    if words == 0 {
        return Ok(());
    }
    let cov_mask = if let Some(p) = policy.filter(|p| p.has_subject_coverage()) {
        let mut mask = vec![0_u64; words];
        p.fill_subject_coverage(stripe, contig, pos, &mut mask)?;
        Some(mask)
    } else {
        None
    };
    apply_assume_hom_ref_with_mask(mods, cov_mask.as_deref());
    Ok(())
}
