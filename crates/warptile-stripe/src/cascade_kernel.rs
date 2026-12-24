//! Register-fused single-pass cache-line (`[u64; 8]`) scalar count kernels for the bitwise
//! `ANDNOT` precedence cascade.
//!
//! Processing `128` blocks of `[u64; 8]` (`64` bytes = one cache line = `512` bits) keeps
//! `claimed` and carrier accumulators pinned in SIMD vector registers across all active
//! modalities, eliminating `[StripeBitset; 8]` scratch spills and heap allocations.

use warptile_core::{ContigPloidyKind, ModalitySlot, ParIntervals};

use crate::bitset::{EMPTY_STRIPE_BITSET, FULL_STRIPE_BITSET, STRIPE_WORDS, StripeBitset};
use crate::cascade::{CascadeConfig, CascadeCounts, KaryotypeMasks, ModalityCallabilityInputs};
use crate::cascade_full::{GeneralBlockRegs, apply_general_mod_block};

/// Borrowed view over one modality's cascade bitsets (zero-copy for sparse/lazy callers).
#[derive(Clone, Copy)]
pub(crate) struct BorrowedModalityInputs<'a> {
    pub(crate) modality: ModalitySlot,
    pub(crate) tech_mappability_and_site_pass: bool,
    pub(crate) assay_scope_mask: &'a StripeBitset,
    pub(crate) sample_ref_pass_mask: &'a StripeBitset,
    pub(crate) locus_pass_mask: Option<&'a StripeBitset>,
    pub(crate) is_targeted_resolution_pass: Option<&'a StripeBitset>,
    pub(crate) het_carriers: &'a StripeBitset,
    pub(crate) hom_alt_carriers: &'a StripeBitset,
    pub(crate) star_het: &'a StripeBitset,
    pub(crate) star_hom: &'a StripeBitset,
    pub(crate) ploidy_zero: &'a StripeBitset,
    pub(crate) ploidy_haploid: &'a StripeBitset,
    pub(crate) ploidy_diploid: &'a StripeBitset,
    pub(crate) known_no_ploidy_exc: bool,
}

impl<'a> BorrowedModalityInputs<'a> {
    pub(crate) const fn empty(modality: ModalitySlot) -> Self {
        Self {
            modality,
            tech_mappability_and_site_pass: true,
            assay_scope_mask: &EMPTY_STRIPE_BITSET,
            sample_ref_pass_mask: &EMPTY_STRIPE_BITSET,
            locus_pass_mask: None,
            is_targeted_resolution_pass: None,
            het_carriers: &EMPTY_STRIPE_BITSET,
            hom_alt_carriers: &EMPTY_STRIPE_BITSET,
            star_het: &EMPTY_STRIPE_BITSET,
            star_hom: &EMPTY_STRIPE_BITSET,
            ploidy_zero: &EMPTY_STRIPE_BITSET,
            ploidy_haploid: &EMPTY_STRIPE_BITSET,
            ploidy_diploid: &EMPTY_STRIPE_BITSET,
            known_no_ploidy_exc: true,
        }
    }

    pub(crate) fn from_owned(input: &'a ModalityCallabilityInputs) -> Self {
        Self {
            modality: input.modality,
            tech_mappability_and_site_pass: input.tech_mappability_and_site_pass,
            assay_scope_mask: &input.assay_scope_mask,
            sample_ref_pass_mask: &input.sample_ref_pass_mask,
            locus_pass_mask: input.locus_pass_mask.as_ref(),
            is_targeted_resolution_pass: input.is_targeted_resolution_pass.as_ref(),
            het_carriers: &input.het_carriers,
            hom_alt_carriers: &input.hom_alt_carriers,
            star_het: &input.star_het,
            star_hom: &input.star_hom,
            ploidy_zero: &input.ploidy_zero,
            ploidy_haploid: &input.ploidy_haploid,
            ploidy_diploid: &input.ploidy_diploid,
            known_no_ploidy_exc: false,
        }
    }

    pub(crate) const fn is_globally_uncallable(&self) -> bool {
        !self.tech_mappability_and_site_pass
            || (self.modality.is_targeted() && self.is_targeted_resolution_pass.is_none())
    }
}

#[derive(Clone, Copy)]
pub(crate) struct PreparedMod<'a> {
    pub(crate) slot_idx: usize,
    pub(crate) has_extra_gate: bool,
    pub(crate) has_ploidy_exc: bool,
    pub(crate) scope: &'a [u64; STRIPE_WORDS],
    pub(crate) ref_pass: &'a [u64; STRIPE_WORDS],
    pub(crate) locus_pass: &'a [u64; STRIPE_WORDS],
    pub(crate) res_pass: &'a [u64; STRIPE_WORDS],
    pub(crate) het: &'a [u64; STRIPE_WORDS],
    pub(crate) hom: &'a [u64; STRIPE_WORDS],
    pub(crate) star_one: &'a [u64; STRIPE_WORDS],
    pub(crate) star_two: &'a [u64; STRIPE_WORDS],
    pub(crate) p0: &'a [u64; STRIPE_WORDS],
    pub(crate) p1: &'a [u64; STRIPE_WORDS],
    pub(crate) p2: &'a [u64; STRIPE_WORDS],
}

impl<'a> PreparedMod<'a> {
    pub(crate) const fn dummy() -> Self {
        let z = EMPTY_STRIPE_BITSET.words();
        let f = FULL_STRIPE_BITSET.words();
        Self {
            slot_idx: 0,
            has_extra_gate: false,
            has_ploidy_exc: false,
            scope: z,
            ref_pass: z,
            locus_pass: f,
            res_pass: f,
            het: z,
            hom: z,
            star_one: z,
            star_two: z,
            p0: z,
            p1: z,
            p2: z,
        }
    }

    pub(crate) fn from_borrowed(input: BorrowedModalityInputs<'a>) -> Self {
        let full = FULL_STRIPE_BITSET.words();
        let has_extra_gate =
            input.locus_pass_mask.is_some() || input.is_targeted_resolution_pass.is_some();
        let has_ploidy_exc = !input.known_no_ploidy_exc
            && (!input.ploidy_zero.is_empty()
                || !input.ploidy_haploid.is_empty()
                || !input.ploidy_diploid.is_empty());
        Self {
            slot_idx: usize::from(input.modality.as_u8()),
            has_extra_gate,
            has_ploidy_exc,
            scope: input.assay_scope_mask.words(),
            ref_pass: input.sample_ref_pass_mask.words(),
            locus_pass: input.locus_pass_mask.map_or(full, StripeBitset::words),
            res_pass: input
                .is_targeted_resolution_pass
                .map_or(full, StripeBitset::words),
            het: input.het_carriers.words(),
            hom: input.hom_alt_carriers.words(),
            star_one: input.star_het.words(),
            star_two: input.star_hom.words(),
            p0: input.ploidy_zero.words(),
            p1: input.ploidy_haploid.words(),
            p2: input.ploidy_diploid.words(),
        }
    }

    #[inline]
    pub(crate) fn block(words: &'a [u64; STRIPE_WORDS], blk_idx: usize) -> Option<&'a [u64; 8]> {
        words.as_chunks::<8>().0.get(blk_idx)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum PloidyRegime {
    UniformDiploid,
    UniformHaploid,
    ChrXPar,
    ChrXNonPar,
    ChrY,
}

pub(crate) fn classify_ploidy(
    kind: ContigPloidyKind,
    pos_0based: u32,
    par: &ParIntervals,
    karyotypes: &KaryotypeMasks,
) -> PloidyRegime {
    match kind {
        ContigPloidyKind::Autosome => PloidyRegime::UniformDiploid,
        ContigPloidyKind::Mitochondrial => PloidyRegime::UniformHaploid,
        ContigPloidyKind::ChrX => {
            if par.is_x_par(pos_0based) {
                if karyotypes.xo.is_empty() {
                    PloidyRegime::UniformDiploid
                } else {
                    PloidyRegime::ChrXPar
                }
            } else {
                PloidyRegime::ChrXNonPar
            }
        }
        ContigPloidyKind::ChrY => PloidyRegime::ChrY,
    }
}

#[inline]
pub(crate) fn expected_ploidy_block(
    regime: PloidyRegime,
    karyotypes: &KaryotypeMasks,
    blk_idx: usize,
) -> ([u64; 8], [u64; 8]) {
    match regime {
        PloidyRegime::UniformDiploid => ([0_u64; 8], [u64::MAX; 8]),
        PloidyRegime::UniformHaploid => ([u64::MAX; 8], [0_u64; 8]),
        PloidyRegime::ChrXPar | PloidyRegime::ChrXNonPar | PloidyRegime::ChrY => {
            let z = &[0_u64; 8];
            let xx = karyotypes
                .xx
                .words()
                .as_chunks::<8>()
                .0
                .get(blk_idx)
                .unwrap_or(z);
            let xy = karyotypes
                .xy
                .words()
                .as_chunks::<8>()
                .0
                .get(blk_idx)
                .unwrap_or(z);
            let xo = karyotypes
                .xo
                .words()
                .as_chunks::<8>()
                .0
                .get(blk_idx)
                .unwrap_or(z);
            let xxy = karyotypes
                .xxy
                .words()
                .as_chunks::<8>()
                .0
                .get(blk_idx)
                .unwrap_or(z);
            let xyy = karyotypes
                .xyy
                .words()
                .as_chunks::<8>()
                .0
                .get(blk_idx)
                .unwrap_or(z);
            let mut hap = [0_u64; 8];
            let mut dip = [0_u64; 8];
            for ((((((h, d), &w_xx), &w_xy), &w_xo), &w_xxy), &w_xyy) in hap
                .iter_mut()
                .zip(dip.iter_mut())
                .zip(xx.iter())
                .zip(xy.iter())
                .zip(xo.iter())
                .zip(xxy.iter())
                .zip(xyy.iter())
            {
                match regime {
                    PloidyRegime::ChrXPar => {
                        let is_hap = w_xo & !(w_xx | w_xy);
                        *h = is_hap;
                        *d = !is_hap;
                    }
                    PloidyRegime::ChrXNonPar => {
                        let prior4 = w_xx | w_xy | w_xo | w_xxy;
                        let is_hap = ((w_xy | w_xo) & !w_xx) | (w_xyy & !prior4);
                        *h = is_hap;
                        *d = !is_hap;
                    }
                    PloidyRegime::ChrY => {
                        let prior3 = w_xx | w_xy | w_xo;
                        let prior4 = prior3 | w_xxy;
                        let unknown = !(prior4 | w_xyy);
                        *h = (w_xy & !w_xx) | (w_xxy & !prior3) | unknown;
                        *d = w_xyy & !prior4;
                    }
                    PloidyRegime::UniformDiploid | PloidyRegime::UniformHaploid => {}
                }
            }
            (hap, dip)
        }
    }
}

#[inline]
pub(crate) fn collect_active_mods<'a>(
    config: &CascadeConfig,
    inputs: &[BorrowedModalityInputs<'a>],
) -> ([PreparedMod<'a>; 8], usize) {
    let mut buf = [PreparedMod::dummy(); 8];
    let mut len = 0_usize;
    for slot in config.precedence.0 {
        let Some(input) = inputs.iter().find(|i| i.modality == slot) else {
            continue;
        };
        if input.is_globally_uncallable() {
            continue;
        }
        if let Some(dst) = buf.get_mut(len) {
            *dst = PreparedMod::from_borrowed(*input);
            len += 1;
        }
    }
    (buf, len)
}

/// Zero-allocation register-fused scalar cascade over borrowed modality inputs.
pub(crate) fn evaluate_borrowed_counts(
    config: &CascadeConfig,
    pos_0based: u32,
    cohort_mask: &StripeBitset,
    inputs: &[BorrowedModalityInputs<'_>],
) -> CascadeCounts {
    let (buf, active_len) = collect_active_mods(config, inputs);
    let active_mods = buf.get(..active_len).unwrap_or_default();
    if active_mods.is_empty() {
        return CascadeCounts::default();
    }
    let regime = classify_ploidy(
        config.contig_ploidy_kind,
        pos_0based,
        &config.par,
        &config.karyotypes,
    );
    let any_ploidy_exc = active_mods.iter().any(|m| m.has_ploidy_exc);
    let cohort_blocks = cohort_mask.words().as_chunks::<8>().0;

    if !any_ploidy_exc && regime == PloidyRegime::UniformDiploid {
        return counts_uniform_diploid(cohort_blocks, active_mods);
    }
    if !any_ploidy_exc && regime == PloidyRegime::UniformHaploid {
        return counts_uniform_haploid(cohort_blocks, active_mods);
    }
    counts_general(cohort_blocks, active_mods, regime, &config.karyotypes)
}

/// 8-plane vertical bit-sliced SIMD popcount accumulator over up to `128` `[u64; 8]` blocks.
#[derive(Default)]
struct BitSlicedPopcnt8 {
    planes: [[u64; 8]; 8],
}

impl BitSlicedPopcnt8 {
    #[inline]
    fn add_block(&mut self, block: &[u64; 8]) {
        let mut any = 0_u64;
        for &w in block {
            any |= w;
        }
        if any == 0 {
            return;
        }
        let mut carry = *block;
        for plane in &mut self.planes {
            let mut next_any = 0_u64;
            for (p, c) in plane.iter_mut().zip(carry.iter_mut()) {
                let next_carry = *p & *c;
                *p ^= *c;
                *c = next_carry;
                next_any |= next_carry;
            }
            if next_any == 0 {
                break;
            }
        }
    }

    #[inline]
    fn total(&self) -> u64 {
        let mut sum = 0_u64;
        for (bit, plane) in self.planes.iter().enumerate() {
            let mut ones = 0_u64;
            for &w in plane {
                ones += u64::from(w.count_ones());
            }
            sum += ones << bit;
        }
        sum
    }
}

#[derive(Default)]
struct DiploidBlockRegs {
    claimed: [u64; 8],
    acc_hom: [u64; 8],
    acc_het: [u64; 8],
    star_two: [u64; 8],
    star_one: [u64; 8],
}

#[inline]
fn apply_diploid_mod_block(
    regs: &mut DiploidBlockRegs,
    cohort_blk: &[u64; 8],
    m: &PreparedMod<'_>,
    blk_idx: usize,
) {
    let (Some(scope_blk), Some(ref_blk), Some(het_blk), Some(hom_blk), Some(s1_blk), Some(s2_blk)) = (
        PreparedMod::block(m.scope, blk_idx),
        PreparedMod::block(m.ref_pass, blk_idx),
        PreparedMod::block(m.het, blk_idx),
        PreparedMod::block(m.hom, blk_idx),
        PreparedMod::block(m.star_one, blk_idx),
        PreparedMod::block(m.star_two, blk_idx),
    ) else {
        return;
    };
    if m.has_extra_gate {
        let (Some(loc_blk), Some(tgt_blk)) = (
            PreparedMod::block(m.locus_pass, blk_idx),
            PreparedMod::block(m.res_pass, blk_idx),
        ) else {
            return;
        };
        for lane in 0..8_usize {
            let coh = cohort_blk.get(lane).copied().unwrap_or(0);
            let sc = scope_blk.get(lane).copied().unwrap_or(0);
            let rp = ref_blk.get(lane).copied().unwrap_or(0);
            let lp = loc_blk.get(lane).copied().unwrap_or(u64::MAX);
            let tg = tgt_blk.get(lane).copied().unwrap_or(u64::MAX);
            let in_het = het_blk.get(lane).copied().unwrap_or(0);
            let in_hom = hom_blk.get(lane).copied().unwrap_or(0);
            let in_s1 = s1_blk.get(lane).copied().unwrap_or(0);
            let in_s2 = s2_blk.get(lane).copied().unwrap_or(0);
            let cl_prev = regs.claimed.get(lane).copied().unwrap_or(0);
            let eff = (sc & (rp | in_het | in_hom | in_s1 | in_s2) & lp & tg & coh) & !cl_prev;
            if let Some(d) = regs.claimed.get_mut(lane) {
                *d = cl_prev | eff;
            }
            let norm_het = in_het & !in_hom;
            let norm_s2 = in_s2 & !(in_hom | norm_het);
            let norm_s1 = in_s1 & !(in_hom | norm_s2);
            if let Some(d) = regs.acc_hom.get_mut(lane) {
                *d |= in_hom & eff;
            }
            if let Some(d) = regs.acc_het.get_mut(lane) {
                *d |= norm_het & eff;
            }
            if let Some(d) = regs.star_two.get_mut(lane) {
                *d |= norm_s2 & eff;
            }
            if let Some(d) = regs.star_one.get_mut(lane) {
                *d |= norm_s1 & eff;
            }
        }
    } else {
        for lane in 0..8_usize {
            let coh = cohort_blk.get(lane).copied().unwrap_or(0);
            let sc = scope_blk.get(lane).copied().unwrap_or(0);
            let rp = ref_blk.get(lane).copied().unwrap_or(0);
            let in_het = het_blk.get(lane).copied().unwrap_or(0);
            let in_hom = hom_blk.get(lane).copied().unwrap_or(0);
            let in_s1 = s1_blk.get(lane).copied().unwrap_or(0);
            let in_s2 = s2_blk.get(lane).copied().unwrap_or(0);
            let cl_prev = regs.claimed.get(lane).copied().unwrap_or(0);
            let eff = (sc & (rp | in_het | in_hom | in_s1 | in_s2) & coh) & !cl_prev;
            if let Some(d) = regs.claimed.get_mut(lane) {
                *d = cl_prev | eff;
            }
            let norm_het = in_het & !in_hom;
            let norm_s2 = in_s2 & !(in_hom | norm_het);
            let norm_s1 = in_s1 & !(in_hom | norm_s2);
            if let Some(d) = regs.acc_hom.get_mut(lane) {
                *d |= in_hom & eff;
            }
            if let Some(d) = regs.acc_het.get_mut(lane) {
                *d |= norm_het & eff;
            }
            if let Some(d) = regs.star_two.get_mut(lane) {
                *d |= norm_s2 & eff;
            }
            if let Some(d) = regs.star_one.get_mut(lane) {
                *d |= norm_s1 & eff;
            }
        }
    }
}

fn counts_uniform_diploid(
    cohort_blocks: &[[u64; 8]],
    active_mods: &[PreparedMod<'_>],
) -> CascadeCounts {
    let mut dip_acc = BitSlicedPopcnt8::default();
    let mut hom_acc = BitSlicedPopcnt8::default();
    let mut het_acc = BitSlicedPopcnt8::default();
    let mut s2_acc = BitSlicedPopcnt8::default();
    let mut s1_acc = BitSlicedPopcnt8::default();

    for (blk_idx, cohort_blk) in cohort_blocks.iter().take(STRIPE_WORDS / 8).enumerate() {
        let mut regs = DiploidBlockRegs::default();
        for m in active_mods {
            apply_diploid_mod_block(&mut regs, cohort_blk, m, blk_idx);
        }
        dip_acc.add_block(&regs.claimed);
        hom_acc.add_block(&regs.acc_hom);
        het_acc.add_block(&regs.acc_het);
        s2_acc.add_block(&regs.star_two);
        s1_acc.add_block(&regs.star_one);
    }

    let dip_cnt = dip_acc.total();
    let dip_hom_cnt = hom_acc.total();
    let dip_het_cnt = het_acc.total();
    let star_ac = 2 * s2_acc.total() + s1_acc.total();
    let an_total = 2 * dip_cnt;
    CascadeCounts {
        ac: 2 * dip_hom_cnt + dip_het_cnt,
        hom_alt_count: dip_hom_cnt,
        hemizygous_count: 0,
        an_non_star: an_total.saturating_sub(star_ac),
        star_ac,
        an_total_with_star: an_total,
        callable_subjects: dip_cnt,
    }
}

fn counts_uniform_haploid(
    cohort_blocks: &[[u64; 8]],
    active_mods: &[PreparedMod<'_>],
) -> CascadeCounts {
    let mut hap_acc = BitSlicedPopcnt8::default();
    let mut alt_acc = BitSlicedPopcnt8::default();
    let mut star_acc = BitSlicedPopcnt8::default();

    for (blk_idx, cohort_blk) in cohort_blocks.iter().take(STRIPE_WORDS / 8).enumerate() {
        let mut claimed = [0_u64; 8];
        let mut acc_alt = [0_u64; 8];
        let mut acc_star = [0_u64; 8];

        for m in active_mods {
            let (
                Some(scope_blk),
                Some(ref_blk),
                Some(loc_blk),
                Some(tgt_blk),
                Some(het_blk),
                Some(hom_blk),
                Some(s1_blk),
                Some(s2_blk),
            ) = (
                PreparedMod::block(m.scope, blk_idx),
                PreparedMod::block(m.ref_pass, blk_idx),
                PreparedMod::block(m.locus_pass, blk_idx),
                PreparedMod::block(m.res_pass, blk_idx),
                PreparedMod::block(m.het, blk_idx),
                PreparedMod::block(m.hom, blk_idx),
                PreparedMod::block(m.star_one, blk_idx),
                PreparedMod::block(m.star_two, blk_idx),
            )
            else {
                continue;
            };
            for lane in 0..8_usize {
                let coh = cohort_blk.get(lane).copied().unwrap_or(0);
                let sc = scope_blk.get(lane).copied().unwrap_or(0);
                let rp = ref_blk.get(lane).copied().unwrap_or(0);
                let in_het = het_blk.get(lane).copied().unwrap_or(0);
                let in_hom = hom_blk.get(lane).copied().unwrap_or(0);
                let in_s1 = s1_blk.get(lane).copied().unwrap_or(0);
                let in_s2 = s2_blk.get(lane).copied().unwrap_or(0);
                let gate = if m.has_extra_gate {
                    loc_blk.get(lane).copied().unwrap_or(u64::MAX)
                        & tgt_blk.get(lane).copied().unwrap_or(u64::MAX)
                } else {
                    u64::MAX
                };
                let cl_prev = claimed.get(lane).copied().unwrap_or(0);
                let eff = (sc & (rp | in_het | in_hom | in_s1 | in_s2) & gate & coh) & !cl_prev;
                if let Some(d) = claimed.get_mut(lane) {
                    *d = cl_prev | eff;
                }
                let alt = in_het | in_hom;
                if let Some(d) = acc_alt.get_mut(lane) {
                    *d |= alt & eff;
                }
                if let Some(d) = acc_star.get_mut(lane) {
                    *d |= ((in_s1 | in_s2) & !alt) & eff;
                }
            }
        }
        hap_acc.add_block(&claimed);
        alt_acc.add_block(&acc_alt);
        star_acc.add_block(&acc_star);
    }

    let hap_cnt = hap_acc.total();
    let hemi_cnt = alt_acc.total();
    let star_hap_cnt = star_acc.total();
    CascadeCounts {
        ac: hemi_cnt,
        hom_alt_count: 0,
        hemizygous_count: hemi_cnt,
        an_non_star: hap_cnt.saturating_sub(star_hap_cnt),
        star_ac: star_hap_cnt,
        an_total_with_star: hap_cnt,
        callable_subjects: hap_cnt,
    }
}

fn counts_general(
    cohort_blocks: &[[u64; 8]],
    active_mods: &[PreparedMod<'_>],
    regime: PloidyRegime,
    karyotypes: &KaryotypeMasks,
) -> CascadeCounts {
    let mut dip_cnt = 0_u64;
    let mut hap_cnt = 0_u64;
    let mut dip_hom_cnt = 0_u64;
    let mut dip_het_cnt = 0_u64;
    let mut hemi_cnt = 0_u64;
    let mut star_two_dip_cnt = 0_u64;
    let mut star_one_dip_cnt = 0_u64;
    let mut star_hap_cnt = 0_u64;

    for (blk_idx, cohort_blk) in cohort_blocks.iter().enumerate() {
        let (exp_hap, exp_dip) = expected_ploidy_block(regime, karyotypes, blk_idx);
        let mut regs = GeneralBlockRegs::default();
        for m in active_mods {
            let _ = apply_general_mod_block(&mut regs, cohort_blk, &exp_hap, &exp_dip, m, blk_idx);
        }
        for lane in 0..8_usize {
            let w_hap = regs.acc_hap.get(lane).copied().unwrap_or(0);
            let w_dip = regs.acc_dip.get(lane).copied().unwrap_or(0);
            let w_hom = regs.acc_hom.get(lane).copied().unwrap_or(0);
            let w_het = regs.acc_het.get(lane).copied().unwrap_or(0);
            let w_s2 = regs.star_two.get(lane).copied().unwrap_or(0);
            let w_s1 = regs.star_one.get(lane).copied().unwrap_or(0);
            let carriers = w_hom | w_het;
            let stars = w_s2 | w_s1;
            dip_hom_cnt += u64::from((w_hom & w_dip).count_ones());
            dip_het_cnt += u64::from((w_het & w_dip).count_ones());
            hemi_cnt += u64::from((carriers & w_hap).count_ones());
            star_two_dip_cnt += u64::from((w_s2 & w_dip).count_ones());
            star_one_dip_cnt += u64::from((w_s1 & w_dip).count_ones());
            star_hap_cnt += u64::from(((stars & !carriers) & w_hap).count_ones());
            dip_cnt += u64::from(w_dip.count_ones());
            hap_cnt += u64::from(w_hap.count_ones());
        }
    }

    let star_ac = 2 * star_two_dip_cnt + star_one_dip_cnt + star_hap_cnt;
    let an_total = 2 * dip_cnt + hap_cnt;
    CascadeCounts {
        ac: 2 * dip_hom_cnt + dip_het_cnt + hemi_cnt,
        hom_alt_count: dip_hom_cnt,
        hemizygous_count: hemi_cnt,
        an_non_star: an_total.saturating_sub(star_ac),
        star_ac,
        an_total_with_star: an_total,
        callable_subjects: dip_cnt + hap_cnt,
    }
}
