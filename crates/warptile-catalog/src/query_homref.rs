//! Opt-in `--assume-hom-ref` policy and multi-modality promotion evaluator (`#70`).

use std::collections::BTreeMap;

use warptile_core::{ContigId, WindowId};

use super::ModEvidence;

/// Opt-in policy treating absent (`Band0Uncallable`) genotypes as homozygous-reference (`0/0`),
/// matching `bcftools merge -0` semantics genome-wide or within target BED intervals (`#70`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssumeHomRef {
    /// Optional sorted, merged 0-based half-open intervals `[start, end)` per contig.
    /// `None` applies genome-wide across all contigs and positions.
    targets: Option<BTreeMap<ContigId, Vec<(u32, u32)>>>,
}

impl AssumeHomRef {
    /// Treats absent genotypes as hom-ref (`0/0`) across all contigs and positions.
    #[must_use]
    pub const fn genome_wide() -> Self {
        Self { targets: None }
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
        }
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

    /// Returns `true` when scoped to explicit target BED intervals rather than genome-wide.
    #[must_use]
    pub const fn has_targets(&self) -> bool {
        self.targets.is_some()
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

/// Promotes absent subjects to passing hom-ref (`0/0`) ONLY when *no* in-scope modality in `mods`
/// has any evidence for that subject (called ref at any band, carrier, explicit `*`, inferred `*`,
/// or explicit `./.` `Band0` interval), assigning the promoted subject to the highest-precedence
/// in-scope modality (`#70` B1 + H1).
pub(crate) fn apply_assume_hom_ref_all(mods: &mut [ModEvidence]) {
    let words = mods.first().map_or(0, |m| m.ref_pass.as_words().len());
    for w in 0..words {
        let mut claimed = 0_u64;
        for m in mods.iter() {
            claimed |= m.any_evidence_word(w);
        }
        for m in mods.iter_mut() {
            if !m.in_scope {
                continue;
            }
            let active = m.active.as_words().get(w).copied().unwrap_or(0);
            let promote = active & !claimed;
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
