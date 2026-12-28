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

use croaring::Bitmap;
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, ModalitySlot, SexKaryotype, SubjectStripeId,
    expected_ploidy,
};

use crate::query::QueryContext;
use crate::query_bits::{Bits, Locals};
use crate::query_overlay::PlaneKind;

/// Evidence of one modality at one locus. Subjects outside `active` are ignored.
#[derive(Debug, Clone)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "each flag says independently whether a mask below can be skipped"
)]
pub(crate) struct ModEvidence {
    pub(crate) modality: ModalitySlot,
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
pub(crate) struct ExpectedPloidy {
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
    pub(crate) fn without_copy(&self, par: bool) -> Vec<u64> {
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

    pub(crate) fn new(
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
pub(crate) struct LocusState {
    /// Subjects claimed by each evidence entry (non-zero ploidy), in the order of the entries.
    pub(crate) claimed: Vec<Bits>,
    pub(crate) hap: Bits,
    pub(crate) dip: Bits,
    /// Subjects with exactly one / two `*` copies.
    pub(crate) star_one: Bits,
    pub(crate) star_two: Bits,
    /// Subjects whose inferred `*` has a called ploidy of one / two copies.
    inferred_hap: Bits,
    inferred_dip: Bits,
    pub(crate) has_star: bool,
    pub(crate) has_hap: bool,
    pub(crate) callable: u64,
    pub(crate) an_total: u64,
    pub(crate) star_ac: u64,
    pub(crate) zero_ploidy: u64,
    /// Subjects counted for Hardy-Weinberg statistics (diploid, no `*`, not a known male on X).
    pub(crate) hwe: Bits,
    pub(crate) hwe_subjects: u64,
    /// Every subject with evidence, including those without a gene copy (`zero`).
    pub(crate) taken: Bits,
    explicit: Vec<Bits>,
    /// Subjects with evidence but ploidy 0; meaningful when `zero_ploidy > 0`.
    pub(crate) zero: Bits,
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
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct DoseCounts {
    pub(crate) ac: u64,
    pub(crate) ac_pass: u64,
    pub(crate) carriers: u64,
    pub(crate) hom_alt: u64,
}

/// Dosage of one allele across the subjects of one stripe.
#[derive(Debug, Clone)]
pub(crate) struct AlleleDose {
    pub(crate) one: Bits,
    pub(crate) two: Bits,
    pub(crate) pass: Bits,
    raw: Bits,
    hom: Bits,
}

impl AlleleDose {
    pub(crate) fn new(words: usize) -> Self {
        let empty = || Bits::new(words);
        Self {
            one: empty(),
            two: empty(),
            pass: empty(),
            raw: empty(),
            hom: empty(),
        }
    }

    pub(crate) fn reset(&mut self) {
        self.one.clear_all();
        self.two.clear_all();
        self.pass.clear_all();
    }

    /// Clamped dosage of one subject.
    pub(crate) fn dosage_of(&self, local: u16) -> u8 {
        if self.two.contains(local) {
            2
        } else {
            u8::from(self.one.contains(local))
        }
    }

    /// Copies of the allele.
    pub(crate) fn ac(&self) -> u64 {
        let two = self.two.popcnt().saturating_mul(2);
        self.one.popcnt().saturating_add(two)
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.one.is_empty() && self.two.is_empty()
    }

    pub(crate) fn counts(&self) -> DoseCounts {
        let (one, two) = (self.one.popcnt(), self.two.popcnt());
        if one == 0 && two == 0 {
            return DoseCounts::default();
        }
        DoseCounts {
            ac: one.saturating_add(two.saturating_mul(2)),
            ac_pass: self
                .one
                .and_popcnt(&self.pass)
                .saturating_add(self.two.and_popcnt(&self.pass).saturating_mul(2)),
            carriers: one.saturating_add(two),
            hom_alt: two,
        }
    }

    /// Adds the carriers of evidence entry `entry`; `mask` limits which subjects may contribute. `pass`
    /// are those that pass, `None` if all do.
    pub(crate) fn add_carriers<'a>(
        &mut self,
        state: &LocusState,
        entry: usize,
        mask: Option<&Bits>,
        carriers: impl Into<Locals<'a>>,
        hom_alt: impl Into<Locals<'a>>,
        pass: Option<&Bitmap>,
    ) {
        let Some(claimed) = state.claimed.get(entry) else {
            return;
        };
        self.raw.load_bitmap(carriers);
        self.raw.and(claimed);
        if let Some(mask) = mask {
            self.raw.and(mask);
        }
        self.hom.load_bitmap(hom_alt);
        self.hom.and(&self.raw);
        self.raw.andnot(&self.hom);
        if state.has_hap {
            let words = self.hom.words_mut().iter_mut().zip(self.raw.words_mut());
            for ((hom, het), dip) in words.zip(state.dip.as_words()) {
                *het |= *hom & !dip;
                *hom &= dip;
            }
        }
        self.one.or(&self.raw);
        self.two.or(&self.hom);
        self.raw.or(&self.hom);
        if let Some(pass) = pass {
            self.hom.load_bitmap(pass);
            self.pass.or_and(&self.raw, &self.hom);
        } else {
            self.pass.or(&self.raw);
        }
    }

    /// Adds one uncompacted call of evidence entry `entry`.
    pub(crate) fn add_call(
        &mut self,
        state: &LocusState,
        entry: usize,
        local: u16,
        dosage: u8,
        pass: bool,
    ) {
        if !state.claimed.get(entry).is_some_and(|c| c.contains(local)) {
            return;
        }
        match dosage.min(state.ploidy_of(local)) {
            0 => return,
            1 => {
                if !self.two.contains(local) {
                    self.one.set(local);
                }
            }
            _ => {
                self.one.clear(local);
                self.two.set(local);
            }
        }
        if pass {
            self.pass.set(local);
        }
    }
}
