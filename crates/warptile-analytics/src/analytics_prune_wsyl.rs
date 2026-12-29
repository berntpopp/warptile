//! `WSYL` 64-site biological haplotype syllable LD (`r^2`) and direct `Correlated` extraction
//! for `analytics_prune` (#6 / #22).

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use warptile_codec::WsylBlock;
use warptile_core::{AlleleUid, CoreError, WindowId};

use crate::analytics::u64_to_f64;
use crate::analytics_gwas::wsyl::load_clean_wsyl_stripes;
use crate::analytics_prune::{Correlated, Sums};
use crate::analytics_site_planes::{SiteLimits, SitePlan};
use crate::analytics_sites::SubjectIndex;
use warptile_catalog::engine::WarptileEngine;

/// Exact diploid Pearson squared correlation `r^2` between `(block_a, bit_a)` and
/// `(block_b, bit_b)` over `subjects` (`0..universe`), using `O(U)` dictionary counts for
/// marginals and exact diploid cross-products (`< 1e-12` parity with dense bitplanes).
#[must_use]
pub fn wsyl_diploid_r2(
    block_a: &WsylBlock,
    bit_a: u8,
    block_b: &WsylBlock,
    bit_b: u8,
    subjects: &[u16],
) -> f64 {
    let n_u64 = u64::try_from(subjects.len()).unwrap_or(0);
    if n_u64 <= 1 {
        return 0.0;
    }
    let (mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0_u64, 0_u64, 0_u64, 0_u64, 0_u64);
    for &subj in subjects {
        let xa = u64::from(block_a.dosage(bit_a, subj));
        let xb = u64::from(block_b.dosage(bit_b, subj));
        sx += xa;
        sy += xb;
        sxx += xa * xa;
        syy += xb * xb;
        sxy += xa * xb;
    }
    let n = u64_to_f64(n_u64);
    let (fx, fy, fxx, fyy, fxy) = (
        u64_to_f64(sx),
        u64_to_f64(sy),
        u64_to_f64(sxx),
        u64_to_f64(syy),
        u64_to_f64(sxy),
    );
    let vx = n * fxx - fx * fx;
    let vy = n * fyy - fy * fy;
    if vx <= 0.0 || vy <= 0.0 {
        return 0.0;
    }
    let cov = n * fxy - fx * fy;
    (cov * cov) / (vx * vy)
}

/// One decoded pruning site entry `(pos_0based, allele_uid, Correlated)`.
pub(crate) type PruneSiteEntry = (u32, AlleleUid, Correlated);

struct LdSiteAcc {
    pos: u32,
    het: Vec<u64>,
    two: Vec<u64>,
    ones: u64,
    twos: u64,
}

fn accumulate_rare_ld(
    s: &crate::analytics_gwas::wsyl::CleanWsylStripe,
    range: &Range<u32>,
    wanted: Option<&BTreeSet<AlleleUid>>,
    words: usize,
    by_uid: &mut BTreeMap<AlleleUid, LdSiteAcc>,
) -> Result<(), CoreError> {
    let local_to_global: BTreeMap<u16, usize> = s
        .locals
        .iter()
        .copied()
        .zip(s.globals.iter().copied())
        .collect();
    for rare in &s.wire.rare_entries {
        let Some(ta) = s.tile.allele(rare.site_key())? else {
            continue;
        };
        if !range.contains(&ta.pos_0based) || wanted.is_some_and(|set| !set.contains(&ta.uid)) {
            continue;
        }
        let entry = by_uid.entry(ta.uid).or_insert_with(|| LdSiteAcc {
            pos: ta.pos_0based,
            het: vec![0_u64; words],
            two: vec![0_u64; words],
            ones: 0,
            twos: 0,
        });
        for (rank, &local) in rare.carriers().iter().enumerate() {
            let Some(&g_idx) = local_to_global.get(&local) else {
                continue;
            };
            let w = g_idx >> 6;
            let bit_mask = 1_u64 << (g_idx & 63);
            if rare.is_hom_alt(rank) {
                if let Some(slot) = entry.two.get_mut(w) {
                    *slot |= bit_mask;
                }
                entry.twos += 1;
            } else {
                if let Some(slot) = entry.het.get_mut(w) {
                    *slot |= bit_mask;
                }
                entry.ones += 1;
            }
        }
    }
    Ok(())
}

fn accumulate_stripe_ld(
    s: &crate::analytics_gwas::wsyl::CleanWsylStripe,
    range: &Range<u32>,
    wanted: Option<&BTreeSet<AlleleUid>>,
    words: usize,
    by_uid: &mut BTreeMap<AlleleUid, LdSiteAcc>,
) -> Result<(), CoreError> {
    for block in &s.wire.wsyl_blocks {
        let n_sites = block.site_keys().len();
        let mut site_het: Vec<Vec<u64>> = (0..n_sites).map(|_| vec![0_u64; words]).collect();
        let mut site_two: Vec<Vec<u64>> = (0..n_sites).map(|_| vec![0_u64; words]).collect();
        let mut site_ones = vec![0_u64; n_sites];
        let mut site_twos = vec![0_u64; n_sites];

        for (&local, &g_idx) in s.locals.iter().zip(&s.globals) {
            let s_idx = usize::from(local);
            let u0 = block.h0_syl().get(s_idx).copied().unwrap_or(0);
            let u1 = block.h1_syl().get(s_idx).copied().unwrap_or(0);
            if u0 == 0 && u1 == 0 {
                continue;
            }
            let p0 = block.dict().get(usize::from(u0)).copied().unwrap_or(0);
            let p1 = block.dict().get(usize::from(u1)).copied().unwrap_or(0);
            let mut het_bits = p0 ^ p1;
            let mut two_bits = p0 & p1;
            let w = g_idx >> 6;
            let bit_mask = 1_u64 << (g_idx & 63);
            while het_bits != 0 {
                let b = usize::try_from(het_bits.trailing_zeros()).unwrap_or(0);
                het_bits &= het_bits.wrapping_sub(1);
                if let Some(slot) = site_het.get_mut(b).and_then(|v| v.get_mut(w)) {
                    *slot |= bit_mask;
                }
                if let Some(c) = site_ones.get_mut(b) {
                    *c += 1;
                }
            }
            while two_bits != 0 {
                let b = usize::try_from(two_bits.trailing_zeros()).unwrap_or(0);
                two_bits &= two_bits.wrapping_sub(1);
                if let Some(slot) = site_two.get_mut(b).and_then(|v| v.get_mut(w)) {
                    *slot |= bit_mask;
                }
                if let Some(c) = site_twos.get_mut(b) {
                    *c += 1;
                }
            }
        }

        for (b, &allele_idx) in block.site_keys().iter().enumerate() {
            let Some(ta) = s.tile.allele(allele_idx)? else {
                continue;
            };
            if !range.contains(&ta.pos_0based) || wanted.is_some_and(|set| !set.contains(&ta.uid)) {
                continue;
            }
            let entry = by_uid.entry(ta.uid).or_insert_with(|| LdSiteAcc {
                pos: ta.pos_0based,
                het: vec![0_u64; words],
                two: vec![0_u64; words],
                ones: 0,
                twos: 0,
            });
            if let Some(h) = site_het.get(b) {
                for (dst, &src) in entry.het.iter_mut().zip(h) {
                    *dst |= src;
                }
            }
            if let Some(t) = site_two.get(b) {
                for (dst, &src) in entry.two.iter_mut().zip(t) {
                    *dst |= src;
                }
            }
            entry.ones = entry
                .ones
                .saturating_add(site_ones.get(b).copied().unwrap_or(0));
            entry.twos = entry
                .twos
                .saturating_add(site_twos.get(b).copied().unwrap_or(0));
        }
    }
    accumulate_rare_ld(s, range, wanted, words, by_uid)
}

fn collect_passing_pos_alleles(
    ctx: warptile_catalog::query::QueryContext<'_>,
    stripes: &[crate::analytics_gwas::wsyl::CleanWsylStripe],
    window: WindowId,
    range: &Range<u32>,
    wanted: Option<&BTreeSet<AlleleUid>>,
) -> Result<Option<BTreeMap<u32, BTreeSet<AlleleUid>>>, CoreError> {
    let mut pos_alleles: BTreeMap<u32, BTreeSet<AlleleUid>> = BTreeMap::new();
    for s in stripes {
        for (_, ta) in s.tile.alleles_in_range(range.start, range.end)? {
            if !ctx.manifest.site_passes(window, s.modality, ta.pos_0based) {
                return Ok(None);
            }
            if wanted.is_none_or(|set| set.contains(&ta.uid)) {
                pos_alleles.entry(ta.pos_0based).or_default().insert(ta.uid);
            }
        }
    }
    if let Some(req) = wanted {
        for uid in req {
            if let Some((_, pos, _)) = warptile_catalog::facts::allele_linear_locus(uid)
                && range.contains(&pos)
            {
                pos_alleles.entry(pos).or_default().insert(*uid);
            }
        }
    }
    Ok(Some(pos_alleles))
}

/// Directly loads `(pos, uid, Correlated)` sites for `window` from clean compacted phased `WSYL`
/// blocks without going through `WindowScan` or `RoaringBitmap` materialization.
///
/// Returns `Ok(None)` when the window does not satisfy the clean `WSYL` preconditions, allowing
/// `prune` to fall back seamlessly to `common_sites`.
pub(crate) fn try_load_wsyl_pruning_window(
    engine: &WarptileEngine,
    plan: &SitePlan,
    window: WindowId,
    limits: SiteLimits,
) -> Result<Option<Vec<PruneSiteEntry>>, CoreError> {
    if engine.call_filter().is_some() || plan.has_intervals() {
        return Ok(None);
    }
    let region = plan.region();
    if region.contig.is_some_and(|c| c != window.contig) {
        return Ok(Some(Vec::new()));
    }
    let people = plan.subjects().len();
    if people == 0 {
        return Ok(Some(Vec::new()));
    }
    let range = region.range();
    let wanted = plan.alleles.as_ref().and_then(|all| all.get(&window));
    if wanted.is_some_and(BTreeSet::is_empty) {
        return Ok(Some(Vec::new()));
    }
    let ctx = engine.query_context();
    let index = SubjectIndex::new(plan.subjects().to_vec())?;
    let Some(stripes) = load_clean_wsyl_stripes(ctx, &index, window, range.clone(), plan.modality)?
    else {
        return Ok(None);
    };
    let Some(pos_alleles) = collect_passing_pos_alleles(ctx, &stripes, window, &range, wanted)?
    else {
        return Ok(None);
    };

    let words = people.div_ceil(64);
    let total_copies = u64::try_from(people).unwrap_or(0).saturating_mul(2);
    let last_used = people % 64;
    let last_mask = if last_used == 0 {
        u64::MAX
    } else {
        (1_u64 << last_used) - 1
    };

    let mut by_uid: BTreeMap<AlleleUid, LdSiteAcc> = BTreeMap::new();
    for s in &stripes {
        accumulate_stripe_ld(s, &range, wanted, words, &mut by_uid)?;
    }

    let shared_positions = plan.shared_positions();
    let people_i64 = i64::try_from(people).unwrap_or(i64::MAX);
    let mut out = Vec::new();
    for (uid, acc) in by_uid {
        if !shared_positions && pos_alleles.get(&acc.pos).is_some_and(|set| set.len() > 1) {
            continue;
        }
        let alt = acc.ones.saturating_add(acc.twos.saturating_mul(2));
        let rarer = alt.min(total_copies.saturating_sub(alt));
        if total_copies == 0 || rarer == 0 {
            continue;
        }
        let maf = u64_to_f64(rarer) / u64_to_f64(total_copies);
        if maf < limits.min_maf || maf == 0.0 {
            continue;
        }
        let ones_i64 = i64::try_from(acc.ones).unwrap_or(i64::MAX);
        let twos_i64 = i64::try_from(acc.twos).unwrap_or(i64::MAX);
        let hom = people_i64.saturating_sub(ones_i64);
        let x = twos_i64.saturating_mul(2).saturating_sub(hom);
        let mut pairs: Vec<[u64; 2]> = acc
            .het
            .iter()
            .zip(&acc.two)
            .enumerate()
            .map(|(w_idx, (&h, &t))| {
                let mask = if w_idx + 1 == words {
                    last_mask
                } else {
                    u64::MAX
                };
                [mask & !h, t]
            })
            .collect();
        if let Some(last) = pairs.last_mut() {
            last[0] &= last_mask;
            last[1] &= last_mask;
        }
        let corr = Correlated::from_wsyl_parts(
            pairs,
            Sums {
                people: people_i64,
                x,
                xx: hom,
            },
            rarer,
            total_copies,
        );
        out.push((acc.pos, uid, corr));
    }
    out.sort_by_key(|&(pos, uid, _)| (pos, uid));
    Ok(Some(out))
}
