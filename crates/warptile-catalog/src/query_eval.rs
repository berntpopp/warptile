//! Shared locus evaluator: the single place where callability, spanning deletions, ploidy and
//! modality precedence combine into called genotypes.
//!
//! Every read path (region summary, single locus, `MemWAL` overlay, range reads, PRS, GWAS, ROH)
//! fills one [`ModEvidence`] per modality and evaluates it here, so compacted and uncompacted data
//! cannot disagree.
//!
//! Rules (`.planning/CORRECTNESS_CONTRACT.md`, sections 1, 3 and 5):
//! * an explicit genotype (reference band, carrier or explicit `*`) always beats a `*` inferred
//!   from an upstream deletion, in every modality;
//! * an inferred `*` applies only where the subject has no usable explicit call, and never where
//!   the same modality called the site below the quality policy;
//! * two overlapping heterozygous deletions of one subject are `*/*`;
//! * an inferred `*` has the ploidy called with its deletion, if that is recorded;
//! * the copies of the queried allele come first, `*` of another record only has what they leave;
//! * explicit ploidy exceptions win over the karyotype-derived ploidy.

use std::collections::BTreeMap;

use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, ModalitySlot, SexKaryotype, SubjectStripeId, WindowId,
    expected_ploidy,
};

use crate::query::QueryContext;
use crate::query_bits::Bits;
use crate::query_overlay::PlaneKind;

/// Opt-in policy treating uncalled (`Band0Uncallable`) positions as homozygous-reference (`0/0`),
/// matching `bcftools merge -0` semantics genome-wide or within target BED intervals (`#70`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssumeHomRef {
    /// Optional sorted, merged 0-based half-open intervals `[start, end)` per contig.
    /// `None` applies genome-wide across all contigs and positions.
    targets: Option<BTreeMap<ContigId, Vec<(u32, u32)>>>,
}

impl AssumeHomRef {
    /// Treats `Band0Uncallable` as hom-ref (`0/0`) across all contigs and positions.
    #[must_use]
    pub const fn genome_wide() -> Self {
        Self { targets: None }
    }

    /// Treats `Band0Uncallable` as hom-ref (`0/0`) only at positions overlapping `targets`.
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
        let Some(targets) = &self.targets else {
            return true;
        };
        let Some(spans) = targets.get(&contig) else {
            return false;
        };
        let idx = spans.partition_point(|&(start, _)| start <= pos);
        idx > 0 && spans.get(idx - 1).is_some_and(|&(_, end)| pos < end)
    }

    /// Returns `true` when scoped to explicit target BED intervals rather than genome-wide.
    #[must_use]
    pub const fn has_targets(&self) -> bool {
        self.targets.is_some()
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

/// Evidence of one modality at one locus. Subjects outside `active` are ignored.
#[derive(Debug, Clone)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "each flag says independently whether a mask below can be skipped"
)]
pub struct ModEvidence {
    /// Modality slot.
    pub modality: ModalitySlot,
    /// Live subjects of this modality.
    pub(crate) active: Bits,
    /// `false` when assay scope or site QC excludes the locus.
    pub(crate) in_scope: bool,
    /// Reference band at or above the policy band.
    pub(crate) ref_pass: Bits,
    /// Any called reference band (`>= Band1Low`), whatever the policy.
    pub(crate) called: Bits,
    /// Carriers of any allele at the locus.
    pub(crate) carriers: Bits,
    pub(crate) star_het: Bits,
    pub(crate) star_hom: Bits,
    pub(crate) inferred_het: Bits,
    pub(crate) inferred_hom: Bits,
    pub(crate) ploidy_zero: Bits,
    pub(crate) ploidy_hap: Bits,
    pub(crate) ploidy_dip: Bits,
    /// Subjects whose inferred `*` comes from a deletion called on one / two copies.
    pub(crate) star_hap: Bits,
    pub(crate) star_dip: Bits,
    pub(crate) has_star: bool,
    pub(crate) has_inferred: bool,
    pub(crate) has_ploidy: bool,
    pub(crate) has_star_ploidy: bool,
}

impl ModEvidence {
    pub(crate) fn new(modality: ModalitySlot, active: Bits, words: usize) -> Self {
        let empty = || Bits::new(words);
        Self {
            modality,
            active,
            in_scope: true,
            ref_pass: empty(),
            called: empty(),
            carriers: empty(),
            star_het: empty(),
            star_hom: empty(),
            inferred_het: empty(),
            inferred_hom: empty(),
            ploidy_zero: empty(),
            ploidy_hap: empty(),
            ploidy_dip: empty(),
            star_hap: empty(),
            star_dip: empty(),
            has_star: false,
            has_inferred: false,
            has_ploidy: false,
            has_star_ploidy: false,
        }
    }

    /// Forgets everything that depends on the locus.
    pub(crate) fn reset(&mut self) {
        self.ref_pass.clear_all();
        self.called.clear_all();
        self.carriers.clear_all();
        if std::mem::take(&mut self.has_star) {
            self.star_het.clear_all();
            self.star_hom.clear_all();
        }
        if std::mem::take(&mut self.has_inferred) {
            self.inferred_het.clear_all();
            self.inferred_hom.clear_all();
        }
        if std::mem::take(&mut self.has_ploidy) {
            self.ploidy_zero.clear_all();
            self.ploidy_hap.clear_all();
            self.ploidy_dip.clear_all();
        }
        if std::mem::take(&mut self.has_star_ploidy) {
            self.star_hap.clear_all();
            self.star_dip.clear_all();
        }
    }

    /// Drops every subject outside `mask` from the locus evidence.
    pub(crate) fn retain(&mut self, mask: &Bits) {
        self.ref_pass.and(mask);
        self.called.and(mask);
        self.carriers.and(mask);
        if self.has_star {
            self.star_het.and(mask);
            self.star_hom.and(mask);
        }
        if self.has_inferred {
            self.inferred_het.and(mask);
            self.inferred_hom.and(mask);
        }
        if self.has_ploidy {
            self.ploidy_zero.and(mask);
            self.ploidy_hap.and(mask);
            self.ploidy_dip.and(mask);
        }
        if self.has_star_ploidy {
            self.star_hap.and(mask);
            self.star_dip.and(mask);
        }
    }

    /// Records a ploidy exception of one subject.
    pub(crate) fn set_ploidy(&mut self, kind: PlaneKind, local: u16) {
        match kind {
            PlaneKind::PloidyZero => self.ploidy_zero.set(local),
            PlaneKind::PloidyHap => self.ploidy_hap.set(local),
            _ => self.ploidy_dip.set(local),
        }
        self.has_ploidy = true;
    }

    /// Records the called ploidy of the deletions behind the inferred `*` of one subject.
    pub(crate) fn set_star_ploidy(&mut self, copies: u8, local: u16) {
        match copies {
            0 => return,
            1 => self.star_hap.set(local),
            _ => self.star_dip.set(local),
        }
        self.has_star_ploidy = true;
    }

    /// Promotes uncalled (`Band0Uncallable`) active subjects in this modality to passing hom-ref
    /// (`0/0`), while preserving inferred spanning deletions (`*`) and explicit low-GQ ref calls
    /// that failed `--min-gq` (`called & !ref_pass`).
    pub(crate) fn apply_assume_hom_ref(&mut self) {
        if !self.in_scope {
            return;
        }
        let words = self.ref_pass.as_words().len();
        for w in 0..words {
            let active = self.active.as_words().get(w).copied().unwrap_or(0);
            let ref_pass = self.ref_pass.as_words().get(w).copied().unwrap_or(0);
            let called = self.called.as_words().get(w).copied().unwrap_or(0);
            let inferred = if self.has_inferred {
                self.inferred_het.as_words().get(w).copied().unwrap_or(0)
                    | self.inferred_hom.as_words().get(w).copied().unwrap_or(0)
            } else {
                0
            };
            // Only subjects that are truly uncalled (`!called`) and not covered by an inferred
            // spanning deletion (`!inferred`) are promoted to `0/0`.
            let promote = active & !called & !inferred;
            if let Some(slot) = self.ref_pass.words_mut().get_mut(w) {
                *slot = ref_pass | promote;
            }
            if let Some(slot) = self.called.words_mut().get_mut(w) {
                *slot = called | promote;
            }
        }
    }

    fn explicit(&self, out: &mut Bits) {
        out.copy_from(&self.ref_pass);
        out.or(&self.carriers);
        if self.has_star {
            out.or(&self.star_het);
            out.or(&self.star_hom);
        }
        out.and(&self.active);
    }

    /// Inferred `*` that no explicit call of this modality overrides (`explicit` from above).
    fn usable_inferred(&self, explicit: &Bits, out: &mut Bits) {
        out.copy_from(&self.inferred_het);
        out.or(&self.inferred_hom);
        out.and(&self.active);
        out.andnot(&self.called);
        out.andnot(explicit);
    }
}

/// Karyotype-derived ploidy of one stripe on one contig.
#[derive(Debug, Clone)]
pub struct ExpectedPloidy {
    kind: ContigPloidyKind,
    par: PloidyMasks,
    non_par: PloidyMasks,
    /// Known non-female subjects, excluded from chrX Hardy-Weinberg counts outside the PAR.
    not_female: Bits,
}

#[derive(Debug, Clone)]
struct PloidyMasks {
    hap: Bits,
    dip: Bits,
}

impl ExpectedPloidy {
    pub(crate) const fn is_autosome(&self) -> bool {
        matches!(self.kind, ContigPloidyKind::Autosome)
    }

    /// Mask of the subjects without a copy of the locus, inside or outside the pseudoautosomal
    /// regions. Empty if there are none.
    #[must_use]
    pub fn without_copy(&self, par: bool) -> Vec<u64> {
        if self.is_autosome() {
            return Vec::new();
        }
        let table = if par { &self.par } else { &self.non_par };
        let words = table.hap.as_words().iter().zip(table.dip.as_words());
        let words: Vec<u64> = words.map(|(hap, dip)| !(hap | dip)).collect();
        if words.iter().all(|&w| w == 0) {
            return Vec::new();
        }
        words
    }

    /// Loads karyotype-derived ploidy masks for one stripe on one contig.
    ///
    /// # Errors
    /// Returns storage or codec errors if karyotype pages cannot be read.
    pub fn new(
        ctx: QueryContext<'_>,
        contig: ContigId,
        stripe: SubjectStripeId,
        words: usize,
    ) -> Result<Self, CoreError> {
        let kind = ctx.manifest.contig_kind(contig);
        let mut known: Vec<(u16, SexKaryotype)> = Vec::new();
        if matches!(kind, ContigPloidyKind::ChrX | ContigPloidyKind::ChrY)
            && let Some(map) = ctx.partitions.stripe_karyotypes(stripe)?
        {
            known.extend(map.iter().map(|(local, karyotype)| (local.0, karyotype)));
        }
        Ok(Self::from_karyotypes(kind, &known, words))
    }

    /// Ploidy table for `kind`; subjects missing from `known` have an unknown karyotype.
    pub(crate) fn from_karyotypes(
        kind: ContigPloidyKind,
        known: &[(u16, SexKaryotype)],
        words: usize,
    ) -> Self {
        // Position 0 lies in a one-base pseudo-PAR so both region classes can be tabulated.
        let par = warptile_core::ParIntervals {
            x_par: vec![(0, 1)],
            y_par: vec![(0, 1)],
        };
        let table = |pos: u32| {
            let mut masks = PloidyMasks {
                hap: Bits::new(words),
                dip: Bits::new(words),
            };
            match expected_ploidy(SexKaryotype::Unknown, kind, pos, &par) {
                0 => {}
                1 => masks.hap.words_mut().fill(u64::MAX),
                _ => masks.dip.words_mut().fill(u64::MAX),
            }
            for &(local, karyotype) in known {
                masks.hap.clear(local);
                masks.dip.clear(local);
                match expected_ploidy(karyotype, kind, pos, &par) {
                    0 => {}
                    1 => masks.hap.set(local),
                    _ => masks.dip.set(local),
                }
            }
            masks
        };
        let mut not_female = Bits::new(words);
        for &(local, karyotype) in known {
            if !matches!(karyotype, SexKaryotype::XX | SexKaryotype::Unknown) {
                not_female.set(local);
            }
        }
        Self {
            kind,
            par: table(0),
            non_par: table(1),
            not_female,
        }
    }
}

/// Resolved genotype state of one stripe at one locus, shared by all alleles there.
#[derive(Debug, Clone)]
pub struct LocusState {
    /// Subjects claimed by each evidence entry (non-zero ploidy), in the order of the entries.
    pub claimed: Vec<Bits>,
    /// Haploid called subjects.
    pub hap: Bits,
    /// Diploid called subjects.
    pub dip: Bits,
    /// Subjects with exactly one `*` copy.
    pub star_one: Bits,
    /// Subjects with exactly two `*` copies.
    pub star_two: Bits,
    /// Subjects whose inferred `*` has a called ploidy of one / two copies.
    inferred_hap: Bits,
    inferred_dip: Bits,
    /// Whether any `*` copy is present.
    pub has_star: bool,
    /// Whether any haploid call is present.
    pub has_hap: bool,
    pub(crate) callable: u64,
    /// Total allele number (including `*`).
    pub an_total: u64,
    /// Allele count of `*`.
    pub star_ac: u64,
    /// Number of subjects with zero expected ploidy.
    pub zero_ploidy: u64,
    /// Subjects counted for Hardy-Weinberg statistics (diploid, no `*`, not a known male on X).
    pub hwe: Bits,
    pub(crate) hwe_subjects: u64,
    /// Every subject with evidence, including those without a gene copy (`zero`).
    pub taken: Bits,
    explicit: Vec<Bits>,
    /// Subjects with evidence but ploidy 0; meaningful when `zero_ploidy > 0`.
    pub zero: Bits,
    tmp: Bits,
}

impl LocusState {
    pub(crate) fn new(entries: usize, words: usize) -> Self {
        let empty = || Bits::new(words);
        Self {
            claimed: (0..entries).map(|_| empty()).collect(),
            hap: empty(),
            dip: empty(),
            star_one: empty(),
            star_two: empty(),
            inferred_hap: empty(),
            inferred_dip: empty(),
            has_star: false,
            has_hap: false,
            callable: 0,
            an_total: 0,
            star_ac: 0,
            zero_ploidy: 0,
            hwe: empty(),
            hwe_subjects: 0,
            taken: empty(),
            explicit: (0..entries).map(|_| empty()).collect(),
            zero: empty(),
            tmp: empty(),
        }
    }

    /// Subjects with an explicit genotype in an evidence entry.
    pub(crate) fn explicit(&self, entry: usize) -> Option<&Bits> {
        self.explicit.get(entry)
    }

    /// Copies of `*` carried by a claimed subject.
    pub(crate) fn star_of(&self, local: u16) -> u8 {
        if !self.has_star {
            0
        } else if self.star_two.contains(local) {
            2
        } else {
            u8::from(self.star_one.contains(local))
        }
    }

    /// Effective ploidy of a claimed subject.
    pub(crate) fn ploidy_of(&self, local: u16) -> u8 {
        if self.dip.contains(local) {
            2
        } else {
            u8::from(self.hap.contains(local))
        }
    }

    /// Resolves the locus. `mods` must be in precedence order.
    pub(crate) fn evaluate(&mut self, mods: &[ModEvidence], expected: &ExpectedPloidy, par: bool) {
        self.taken.clear_all();
        self.has_star = mods
            .iter()
            .any(|m| m.in_scope && (m.has_star || m.has_inferred));
        if self.has_star {
            self.star_one.clear_all();
            self.star_two.clear_all();
        }
        for ((m, claimed), explicit) in mods.iter().zip(&mut self.claimed).zip(&mut self.explicit) {
            claimed.clear_all();
            if !m.in_scope {
                explicit.clear_all();
                continue;
            }
            m.explicit(explicit);
            claimed.copy_from(explicit);
            claimed.andnot(&self.taken);
            self.taken.or(claimed);
            if m.has_star {
                self.star_two.or_and(claimed, &m.star_hom);
                self.star_one.or_and(claimed, &m.star_het);
            }
        }
        let has_star_ploidy = mods.iter().any(|m| m.has_star_ploidy);
        if has_star_ploidy {
            self.inferred_hap.clear_all();
            self.inferred_dip.clear_all();
        }
        for ((m, claimed), explicit) in mods.iter().zip(&mut self.claimed).zip(&self.explicit) {
            if !m.in_scope || !m.has_inferred {
                continue;
            }
            m.usable_inferred(explicit, &mut self.tmp);
            self.tmp.andnot(&self.taken);
            self.taken.or(&self.tmp);
            claimed.or(&self.tmp);
            self.star_two.or_and(&self.tmp, &m.inferred_hom);
            self.star_one.or_and(&self.tmp, &m.inferred_het);
            if m.has_star_ploidy {
                self.inferred_dip.or_and(&self.tmp, &m.star_dip);
                self.inferred_hap.or_and(&self.tmp, &m.star_hap);
                self.inferred_hap.andnot(&m.star_dip);
            }
        }
        self.apply_ploidy(mods, expected, par);
        self.finish_counts(expected, par);
    }

    fn apply_ploidy(&mut self, mods: &[ModEvidence], expected: &ExpectedPloidy, par: bool) {
        let table = if par {
            &expected.par
        } else {
            &expected.non_par
        };
        self.has_hap = !matches!(expected.kind, ContigPloidyKind::Autosome)
            || mods.iter().any(|m| m.has_ploidy || m.has_star_ploidy);
        if !self.has_hap {
            self.dip.copy_from(&self.taken);
            self.zero_ploidy = 0;
            return;
        }
        self.hap.clear_all();
        self.dip.clear_all();
        for (m, claimed) in mods.iter().zip(&mut self.claimed) {
            self.tmp.copy_from(claimed);
            if m.has_ploidy {
                self.tmp.andnot(&m.ploidy_zero);
            }
            if m.has_star_ploidy {
                self.dip.or_and(&self.tmp, &self.inferred_dip);
                self.tmp.andnot(&self.inferred_dip);
                self.hap.or_and(&self.tmp, &self.inferred_hap);
                self.tmp.andnot(&self.inferred_hap);
            }
            if m.has_ploidy {
                // Ingest settled lines that disagree, so exceptions overlap only where one was
                // given for a region. The lowest copy number wins then.
                self.hap.or_and(&self.tmp, &m.ploidy_hap);
                self.tmp.andnot(&m.ploidy_hap);
                self.dip.or_and(&self.tmp, &m.ploidy_dip);
                self.tmp.andnot(&m.ploidy_dip);
            }
            self.hap.or_and(&self.tmp, &table.hap);
            self.dip.or_and(&self.tmp, &table.dip);
        }
        self.zero.copy_from(&self.taken);
        self.zero.andnot(&self.hap);
        self.zero.andnot(&self.dip);
        self.zero_ploidy = self.zero.popcnt();
        if self.zero_ploidy > 0 {
            for claimed in &mut self.claimed {
                claimed.andnot(&self.zero);
            }
        }
    }

    pub(crate) fn finish_counts(&mut self, expected: &ExpectedPloidy, par: bool) {
        let n_dip = self.dip.popcnt();
        let n_hap = if self.has_hap { self.hap.popcnt() } else { 0 };
        self.callable = n_dip.saturating_add(n_hap);
        self.an_total = n_dip.saturating_mul(2).saturating_add(n_hap);
        self.hwe.copy_from(&self.dip);
        self.star_ac = 0;
        if self.has_star {
            clamp_stars(
                &mut self.star_one,
                &mut self.star_two,
                &self.dip,
                self.has_hap.then_some(&self.hap),
                &mut self.tmp,
            );
            self.star_ac = self
                .star_one
                .popcnt()
                .saturating_add(self.star_two.popcnt().saturating_mul(2));
            self.hwe.andnot(&self.star_one);
            self.hwe.andnot(&self.star_two);
        }
        if expected.kind == ContigPloidyKind::ChrX && !par {
            self.hwe.andnot(&expected.not_female);
            self.hwe_subjects = self.hwe.popcnt();
        } else if self.has_star {
            self.hwe_subjects = self.hwe.popcnt();
        } else {
            self.hwe_subjects = n_dip;
        }
    }
}

/// Reduces `*` copies to the ploidy and makes the one-copy and two-copy sets disjoint.
fn clamp_stars(one: &mut Bits, two: &mut Bits, dip: &Bits, hap: Option<&Bits>, tmp: &mut Bits) {
    one.andnot(two);
    if let Some(hap) = hap {
        tmp.copy_from(two);
        tmp.and(hap);
        one.or(tmp);
        tmp.copy_from(dip);
        tmp.or(hap);
        one.and(tmp);
    } else {
        one.and(dip);
    }
    two.and(dip);
}

/// Allele counts of one stripe.
#[path = "query_eval_dose.rs"]
mod dose;
pub use dose::AlleleDose;
