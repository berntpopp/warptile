//! Fused single-pass full cascade (`claimed_by_modality`, effective carrier bitsets, counts)
//! and hoisted pre-allocated pairwise concordance matrix builder.

use warptile_core::ModalitySlot;

use crate::bitset::{FULL_STRIPE_BITSET, STRIPE_WORDS, StripeBitset};
use crate::cascade::{CascadeConfig, CascadeResult, ConcordanceCell};
use crate::cascade_kernel::{
    BorrowedModalityInputs, PreparedMod, classify_ploidy, collect_active_mods,
    expected_ploidy_block,
};

#[derive(Default)]
pub(crate) struct GeneralBlockRegs {
    pub(crate) claimed: [u64; 8],
    pub(crate) acc_hap: [u64; 8],
    pub(crate) acc_dip: [u64; 8],
    pub(crate) acc_hom: [u64; 8],
    pub(crate) acc_het: [u64; 8],
    pub(crate) star_two: [u64; 8],
    pub(crate) star_one: [u64; 8],
}

#[inline]
pub(crate) fn apply_general_mod_block(
    regs: &mut GeneralBlockRegs,
    cohort_blk: &[u64; 8],
    exp_hap: &[u64; 8],
    exp_dip: &[u64; 8],
    m: &PreparedMod<'_>,
    blk_idx: usize,
) -> Option<[u64; 8]> {
    let (
        Some(scope_blk),
        Some(ref_blk),
        Some(loc_blk),
        Some(tgt_blk),
        Some(het_blk),
        Some(hom_blk),
        Some(s1_blk),
        Some(s2_blk),
        Some(p0_blk),
        Some(p1_blk),
        Some(p2_blk),
    ) = (
        PreparedMod::block(m.scope, blk_idx),
        PreparedMod::block(m.ref_pass, blk_idx),
        PreparedMod::block(m.locus_pass, blk_idx),
        PreparedMod::block(m.res_pass, blk_idx),
        PreparedMod::block(m.het, blk_idx),
        PreparedMod::block(m.hom, blk_idx),
        PreparedMod::block(m.star_one, blk_idx),
        PreparedMod::block(m.star_two, blk_idx),
        PreparedMod::block(m.p0, blk_idx),
        PreparedMod::block(m.p1, blk_idx),
        PreparedMod::block(m.p2, blk_idx),
    )
    else {
        return None;
    };
    let mut eff_out = [0_u64; 8];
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
        let cl_prev = regs.claimed.get(lane).copied().unwrap_or(0);
        let eff = (sc & (rp | in_het | in_hom | in_s1 | in_s2) & gate & coh) & !cl_prev;
        if let Some(cl_dst) = regs.claimed.get_mut(lane) {
            *cl_dst = cl_prev | eff;
        }
        if let Some(e_dst) = eff_out.get_mut(lane) {
            *e_dst = eff;
        }
        let eh = exp_hap.get(lane).copied().unwrap_or(0);
        let ed = exp_dip.get(lane).copied().unwrap_or(0);
        let (hap, dip) = if m.has_ploidy_exc {
            let p0 = p0_blk.get(lane).copied().unwrap_or(0);
            let p1 = p1_blk.get(lane).copied().unwrap_or(0);
            let p2 = p2_blk.get(lane).copied().unwrap_or(0);
            let hap_exc = p1 & !p0;
            let dip_exc = p2 & !(p0 | p1);
            let any_exc = p0 | p1 | p2;
            ((eh & !any_exc) | hap_exc, (ed & !any_exc) | dip_exc)
        } else {
            (eh, ed)
        };
        let nonzero = (hap | dip) & eff;
        let norm_het = in_het & !in_hom;
        let norm_s2 = in_s2 & !(in_hom | norm_het);
        let norm_s1 = in_s1 & !(in_hom | norm_s2);
        if let Some(d) = regs.acc_hap.get_mut(lane) {
            *d |= hap & eff;
        }
        if let Some(d) = regs.acc_dip.get_mut(lane) {
            *d |= dip & eff;
        }
        if let Some(d) = regs.acc_hom.get_mut(lane) {
            *d |= in_hom & nonzero;
        }
        if let Some(d) = regs.acc_het.get_mut(lane) {
            *d |= norm_het & nonzero;
        }
        if let Some(d) = regs.star_two.get_mut(lane) {
            *d |= norm_s2 & nonzero;
        }
        if let Some(d) = regs.star_one.get_mut(lane) {
            *d |= norm_s1 & nonzero;
        }
    }
    Some(eff_out)
}

fn empty_claimed_box() -> Box<[StripeBitset; 8]> {
    vec![StripeBitset::new(); 8]
        .into_boxed_slice()
        .try_into()
        .unwrap_or_else(|_| Box::new(std::array::from_fn(|_| StripeBitset::new())))
}

/// Fused single-pass full cascade producing per-modality claims, effective carrier bitsets,
/// exact scalar counts, and an optional hoisted pairwise concordance matrix.
pub(crate) fn evaluate_borrowed_full(
    config: &CascadeConfig,
    pos_0based: u32,
    cohort_mask: &StripeBitset,
    inputs: &[BorrowedModalityInputs<'_>],
    compute_concordance: bool,
) -> CascadeResult {
    let (buf, active_len) = collect_active_mods(config, inputs);
    let active_mods = buf.get(..active_len).unwrap_or_default();
    let regime = classify_ploidy(
        config.contig_ploidy_kind,
        pos_0based,
        &config.par,
        &config.karyotypes,
    );
    let cohort_blocks = cohort_mask.words().as_chunks::<8>().0;

    let mut claimed_words: Vec<[u64; STRIPE_WORDS]> = vec![[0_u64; STRIPE_WORDS]; 8];
    let mut eff_het_words = Box::new([0_u64; STRIPE_WORDS]);
    let mut eff_hom_words = Box::new([0_u64; STRIPE_WORDS]);
    let mut eff_star_words = Box::new([0_u64; STRIPE_WORDS]);

    let mut dip_cnt = 0_u64;
    let mut hap_cnt = 0_u64;
    let mut dip_hom_cnt = 0_u64;
    let mut dip_het_cnt = 0_u64;
    let mut hemi_cnt = 0_u64;
    let mut star_two_dip_cnt = 0_u64;
    let mut star_one_dip_cnt = 0_u64;
    let mut star_hap_cnt = 0_u64;

    if !active_mods.is_empty() {
        for (blk_idx, cohort_blk) in cohort_blocks.iter().enumerate() {
            let (exp_hap, exp_dip) = expected_ploidy_block(regime, &config.karyotypes, blk_idx);
            let mut regs = GeneralBlockRegs::default();
            let base_w = blk_idx.saturating_mul(8);
            for m in active_mods {
                if let Some(eff_blk) =
                    apply_general_mod_block(&mut regs, cohort_blk, &exp_hap, &exp_dip, m, blk_idx)
                    && let Some(mod_words) = claimed_words.get_mut(m.slot_idx)
                    && let Some(dst_slice) = mod_words.get_mut(base_w..base_w + 8)
                {
                    dst_slice.copy_from_slice(&eff_blk);
                }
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
                if let Some(dst) = eff_het_words.get_mut(base_w + lane) {
                    *dst = w_het;
                }
                if let Some(dst) = eff_hom_words.get_mut(base_w + lane) {
                    *dst = w_hom;
                }
                if let Some(dst) = eff_star_words.get_mut(base_w + lane) {
                    *dst = stars;
                }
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
    }

    let claimed_vec: Vec<StripeBitset> = claimed_words
        .into_iter()
        .map(StripeBitset::from_words)
        .collect();
    let claimed_by_modality: Box<[StripeBitset; 8]> = claimed_vec
        .into_boxed_slice()
        .try_into()
        .unwrap_or_else(|_| empty_claimed_box());
    let concordance_matrix = if compute_concordance {
        build_concordance_matrix(config, cohort_mask, inputs)
    } else {
        Vec::new()
    };
    let star_ac = 2 * star_two_dip_cnt + star_one_dip_cnt + star_hap_cnt;
    let an_total = 2 * dip_cnt + hap_cnt;
    CascadeResult {
        ac: 2 * dip_hom_cnt + dip_het_cnt + hemi_cnt,
        hom_alt_count: dip_hom_cnt,
        hemizygous_count: hemi_cnt,
        an_non_star: an_total.saturating_sub(star_ac),
        star_ac,
        an_total_with_star: an_total,
        callable_subjects: dip_cnt + hap_cnt,
        claimed_by_modality,
        effective_het_carriers: Box::new(StripeBitset::from_words(*eff_het_words)),
        effective_hom_carriers: Box::new(StripeBitset::from_words(*eff_hom_words)),
        effective_star_carriers: Box::new(StripeBitset::from_words(*eff_star_words)),
        concordance_matrix,
    }
}

struct HoistedConcordanceMod {
    slot: ModalitySlot,
    callable: Box<[u64; STRIPE_WORDS]>,
    norm_het: Box<[u64; STRIPE_WORDS]>,
    norm_hom: Box<[u64; STRIPE_WORDS]>,
    star_one: Box<[u64; STRIPE_WORDS]>,
    star_two: Box<[u64; STRIPE_WORDS]>,
    active_carriers: Box<[u64; STRIPE_WORDS]>,
}

fn prepare_concordance_mod(
    input: &BorrowedModalityInputs<'_>,
    cohort: &StripeBitset,
) -> HoistedConcordanceMod {
    let mut cal = Box::new([0_u64; STRIPE_WORDS]);
    let mut norm_het = Box::new([0_u64; STRIPE_WORDS]);
    let mut norm_hom = Box::new([0_u64; STRIPE_WORDS]);
    let mut star_one = Box::new([0_u64; STRIPE_WORDS]);
    let mut star_two = Box::new([0_u64; STRIPE_WORDS]);
    let mut active = Box::new([0_u64; STRIPE_WORDS]);
    let uncallable = input.is_globally_uncallable();
    let lp_words = input
        .locus_pass_mask
        .map_or(FULL_STRIPE_BITSET.words(), StripeBitset::words);
    let tg_words = input
        .is_targeted_resolution_pass
        .map_or(FULL_STRIPE_BITSET.words(), StripeBitset::words);

    for idx in 0..STRIPE_WORDS {
        let in_het = input.het_carriers.words().get(idx).copied().unwrap_or(0);
        let in_hom = input
            .hom_alt_carriers
            .words()
            .get(idx)
            .copied()
            .unwrap_or(0);
        let in_s1 = input.star_het.words().get(idx).copied().unwrap_or(0);
        let in_s2 = input.star_hom.words().get(idx).copied().unwrap_or(0);
        let hom = in_hom;
        let het = in_het & !hom;
        let s2 = in_s2 & !(hom | het);
        let s1 = in_s1 & !(hom | s2);
        if let Some(d) = norm_het.get_mut(idx) {
            *d = het;
        }
        if let Some(d) = norm_hom.get_mut(idx) {
            *d = hom;
        }
        if let Some(d) = star_one.get_mut(idx) {
            *d = s1;
        }
        if let Some(d) = star_two.get_mut(idx) {
            *d = s2;
        }
        if let Some(d) = active.get_mut(idx) {
            *d = het | hom | s1 | s2;
        }
        if !uncallable {
            let sc = input
                .assay_scope_mask
                .words()
                .get(idx)
                .copied()
                .unwrap_or(0);
            let rp = input
                .sample_ref_pass_mask
                .words()
                .get(idx)
                .copied()
                .unwrap_or(0);
            let lp = lp_words.get(idx).copied().unwrap_or(u64::MAX);
            let tg = tg_words.get(idx).copied().unwrap_or(u64::MAX);
            let coh = cohort.words().get(idx).copied().unwrap_or(0);
            if let Some(d) = cal.get_mut(idx) {
                *d = sc & (rp | in_het | in_hom | in_s1 | in_s2) & lp & tg & coh;
            }
        }
    }
    HoistedConcordanceMod {
        slot: input.modality,
        callable: cal,
        norm_het,
        norm_hom,
        star_one,
        star_two,
        active_carriers: active,
    }
}

/// Builds pairwise concordance cells pre-allocating `M * (M - 1) / 2` capacity and hoisting
/// `active_carriers` once per modality in a single fused pass per pair.
fn build_concordance_matrix(
    config: &CascadeConfig,
    cohort: &StripeBitset,
    inputs: &[BorrowedModalityInputs<'_>],
) -> Vec<ConcordanceCell> {
    let mut ordered: Vec<&BorrowedModalityInputs<'_>> = Vec::with_capacity(inputs.len());
    for slot in config.precedence.0 {
        if let Some(input) = inputs.iter().find(|i| i.modality == slot) {
            ordered.push(input);
        }
    }
    let m = ordered.len();
    if m < 2 {
        return Vec::new();
    }
    let prepared: Vec<HoistedConcordanceMod> = ordered
        .into_iter()
        .map(|inp| prepare_concordance_mod(inp, cohort))
        .collect();

    let pair_count = m.saturating_mul(m - 1) / 2;
    let mut cells = Vec::with_capacity(pair_count);
    for (idx, a) in prepared.iter().enumerate() {
        for b in prepared.iter().skip(idx + 1) {
            let mut conc_words = [0_u64; STRIPE_WORDS];
            let mut disc_words = [0_u64; STRIPE_WORDS];
            let mut overlap_callable = 0_u64;
            for w in 0..STRIPE_WORDS {
                let ov = a.callable.get(w).copied().unwrap_or(0)
                    & b.callable.get(w).copied().unwrap_or(0);
                overlap_callable += u64::from(ov.count_ones());
                let diff = (a.norm_het.get(w).copied().unwrap_or(0)
                    ^ b.norm_het.get(w).copied().unwrap_or(0))
                    | (a.norm_hom.get(w).copied().unwrap_or(0)
                        ^ b.norm_hom.get(w).copied().unwrap_or(0))
                    | (a.star_one.get(w).copied().unwrap_or(0)
                        ^ b.star_one.get(w).copied().unwrap_or(0))
                    | (a.star_two.get(w).copied().unwrap_or(0)
                        ^ b.star_two.get(w).copied().unwrap_or(0));
                let act = a.active_carriers.get(w).copied().unwrap_or(0);
                if let Some(c_dst) = conc_words.get_mut(w) {
                    *c_dst = ov & !diff & act;
                }
                if let Some(d_dst) = disc_words.get_mut(w) {
                    *d_dst = ov & diff;
                }
            }
            cells.push(ConcordanceCell {
                first: a.slot,
                second: b.slot,
                overlap_callable,
                concordant_carriers: StripeBitset::from_words(conc_words),
                discordant: StripeBitset::from_words(disc_words),
            });
        }
    }
    cells
}
