//! AF-parameterized 2-state log-space Viterbi Runs of Homozygosity (ROH) caller over `.wtl`
//! Super-Tiles and hot `MemWAL` shards.

use std::f64::consts::LN_10;

use serde::{Deserialize, Serialize};
use warptile_core::{
    ContigId, CoreError, GlobalSubjectId, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_sites::{SubjectIndex, for_each_site};
use crate::engine::WarptileEngine;
use crate::ordered::map_in_order;
use crate::query::QueryContext;
use crate::query_window::{RegionRequest, windows_in_range};

/// Probability floor preventing `ln(0)` under extreme genetic distances.
const MIN_PROB: f64 = 1e-300;

/// Parameters for the 2-state continuous-time Viterbi ROH hidden Markov model.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RohParams {
    /// Genetic recombination rate per base pair (default: `1e-8`, ~1 cM/Mb).
    pub rec_rate_per_bp: f64,
    /// Stationary prior probability of the autozygous (ROH) state (default: `0.01`).
    pub autozygous_prior: f64,
    /// Per-site genotyping error rate `epsilon` (default: `1e-3`).
    pub default_error_rate: f64,
    /// Minimum polymorphic site count required to emit a called ROH segment (default: `10`).
    pub min_sites: usize,
    /// Minimum span in base pairs (`end_0based_excl - start_0based`) to emit (default: `100_000`).
    pub min_length_bp: u32,
}

impl Default for RohParams {
    fn default() -> Self {
        Self {
            rec_rate_per_bp: 1e-8,
            autozygous_prior: 0.01,
            default_error_rate: 1e-3,
            min_sites: 10,
            min_length_bp: 100_000,
        }
    }
}

/// One autozygous Run of Homozygosity segment called by [`WarptileEngine::call_roh_subject`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RohSegment {
    /// Contig carrying the ROH segment.
    pub contig: ContigId,
    /// Inclusive 0-based start coordinate (first site in the segment).
    pub start_0based: u32,
    /// Exclusive 0-based end coordinate (`last_site_pos + 1`).
    pub end_0based_excl: u32,
    /// Segment length in base pairs (`end_0based_excl - start_0based`).
    pub length_bp: u32,
    /// Number of observed diploid polymorphic sites in the segment.
    pub site_count: usize,
    /// Number of homozygous alternate (`1/1`) sites in the segment.
    pub hom_alt_count: usize,
    /// Number of heterozygous (`0/1`) sites (sequencing errors / mutations) in the segment.
    pub het_count: usize,
    /// Phred-scaled log-likelihood ratio (`10 * log10(P(obs | Auto) / P(obs | Outbred))`).
    pub phred_quality: f64,
}

#[derive(Debug, Clone, Copy)]
struct ObservedSite {
    pos_0based: u32,
    af: f64,
    dosage: u8,
}

fn validate_roh_params(params: &RohParams) -> Result<(), CoreError> {
    if !params.rec_rate_per_bp.is_finite() || params.rec_rate_per_bp < 0.0 {
        return Err(CoreError::Codec(format!(
            "invalid ROH rec_rate_per_bp: {}",
            params.rec_rate_per_bp
        )));
    }
    if !params.autozygous_prior.is_finite()
        || params.autozygous_prior <= 0.0
        || params.autozygous_prior >= 1.0
    {
        return Err(CoreError::Codec(format!(
            "invalid ROH autozygous_prior {}: must lie in (0, 1)",
            params.autozygous_prior
        )));
    }
    if !params.default_error_rate.is_finite()
        || params.default_error_rate <= 0.0
        || params.default_error_rate >= 0.5
    {
        return Err(CoreError::Codec(format!(
            "invalid ROH default_error_rate {}: must lie in (0, 0.5)",
            params.default_error_rate
        )));
    }
    Ok(())
}

/// Computes `(log_emit_outbred, log_emit_autozygous)` for a diploid genotype (`0`, `1`, or `2`).
fn emission_log_probs(dosage: u8, af: f64, eps: f64) -> (f64, f64) {
    let p = af.clamp(eps, 1.0 - eps);
    let q = 1.0 - p;
    let one_minus_eps = 1.0 - eps;

    let (p_outbred, p_auto) = match dosage {
        0 => (one_minus_eps.mul_add(q * q, eps / 3.0), q * one_minus_eps),
        1 => (one_minus_eps.mul_add(2.0 * p * q, eps / 3.0), eps),
        _ => (one_minus_eps.mul_add(p * p, eps / 3.0), p * one_minus_eps),
    };
    (p_outbred.max(MIN_PROB).ln(), p_auto.max(MIN_PROB).ln())
}

/// Computes `[[log P(0->0), log P(0->1)], [log P(1->0), log P(1->1)]]` across `delta_bp`.
fn transition_log_probs(delta_bp: u32, rec_rate: f64, pi0: f64, pi1: f64) -> [[f64; 2]; 2] {
    let g = rec_rate * f64::from(delta_bp);
    // 1 - exp(-2g) computed via -exp_m1(-2g) to avoid cancellation at small genetic distances.
    let one_minus_exp = (-(-2.0 * g).exp_m1()).clamp(0.0, 1.0);
    let p01 = (one_minus_exp * pi1).clamp(MIN_PROB, 1.0 - MIN_PROB);
    let p00 = (1.0 - p01).clamp(MIN_PROB, 1.0);
    let p10 = (one_minus_exp * pi0).clamp(MIN_PROB, 1.0 - MIN_PROB);
    let p11 = (1.0 - p10).clamp(MIN_PROB, 1.0);
    [[p00.ln(), p01.ln()], [p10.ln(), p11.ln()]]
}

fn run_viterbi_roh(
    contig: ContigId,
    sites: &[ObservedSite],
    params: &RohParams,
) -> Vec<RohSegment> {
    let Some(first) = sites.first() else {
        return Vec::new();
    };
    let pi1 = params.autozygous_prior;
    let pi0 = 1.0 - pi1;
    let eps = params.default_error_rate;

    let mut emit_cache: Vec<(f64, f64)> = Vec::with_capacity(sites.len());
    let mut backptr: Vec<[u8; 2]> = Vec::with_capacity(sites.len());

    let (e0_init, e1_init) = emission_log_probs(first.dosage, first.af, eps);
    emit_cache.push((e0_init, e1_init));
    backptr.push([0, 1]);

    let mut prev_score = [pi0.ln() + e0_init, pi1.ln() + e1_init];
    let mut prev_pos = first.pos_0based;

    for site in sites.iter().skip(1) {
        let delta_bp = site.pos_0based.saturating_sub(prev_pos).max(1);
        let trans = transition_log_probs(delta_bp, params.rec_rate_per_bp, pi0, pi1);
        let (e0, e1) = emission_log_probs(site.dosage, site.af, eps);
        emit_cache.push((e0, e1));

        let s0_from_0 = prev_score[0] + trans[0][0];
        let s0_from_1 = prev_score[1] + trans[1][0];
        let (best0, bp0) = if s0_from_0 >= s0_from_1 {
            (s0_from_0 + e0, 0u8)
        } else {
            (s0_from_1 + e0, 1u8)
        };

        let s1_from_0 = prev_score[0] + trans[0][1];
        let s1_from_1 = prev_score[1] + trans[1][1];
        let (best1, bp1) = if s1_from_1 >= s1_from_0 {
            (s1_from_1 + e1, 1u8)
        } else {
            (s1_from_0 + e1, 0u8)
        };

        prev_score = [best0, best1];
        backptr.push([bp0, bp1]);
        prev_pos = site.pos_0based;
    }

    // Backtrack optimal state sequence.
    let n = sites.len();
    let mut path = vec![0u8; n];
    let mut state: u8 = u8::from(prev_score[1] > prev_score[0]);
    for idx in (0..n).rev() {
        if let Some(slot) = path.get_mut(idx) {
            *slot = state;
        }
        if idx > 0
            && let Some(bp_pair) = backptr.get(idx)
            && let Some(&prev_st) = bp_pair.get(usize::from(state))
        {
            state = prev_st;
        }
    }

    // Merge contiguous State-1 segments passing min_sites and min_length_bp.
    let mut segments = Vec::new();
    let mut idx = 0usize;
    while idx < n {
        if path.get(idx).copied() != Some(1) {
            idx += 1;
            continue;
        }
        let seg_start = idx;
        let mut hom_alt_count = 0usize;
        let mut het_count = 0usize;
        let mut llr = 0.0_f64;
        while idx < n && path.get(idx).copied() == Some(1) {
            if let Some(obs) = sites.get(idx) {
                if obs.dosage >= 2 {
                    hom_alt_count += 1;
                } else if obs.dosage == 1 {
                    het_count += 1;
                }
            }
            if let Some(&(e0, e1)) = emit_cache.get(idx) {
                llr += e1 - e0;
            }
            idx += 1;
        }
        let seg_end = idx - 1;
        let site_count = idx - seg_start;
        if let (Some(first_site), Some(last_site)) = (sites.get(seg_start), sites.get(seg_end)) {
            let start_0based = first_site.pos_0based;
            let end_0based_excl = last_site.pos_0based.saturating_add(1);
            let length_bp = end_0based_excl.saturating_sub(start_0based);
            if site_count >= params.min_sites && length_bp >= params.min_length_bp {
                let phred_quality = (llr.max(0.0) * 10.0) / LN_10;
                segments.push(RohSegment {
                    contig,
                    start_0based,
                    end_0based_excl,
                    length_bp,
                    site_count,
                    hom_alt_count,
                    het_count,
                    phred_quality,
                });
            }
        }
    }
    segments
}

impl WarptileEngine {
    /// Calls autozygous Runs of Homozygosity (ROH) for `subject` across
    /// `[start_0based, end_0based_excl)` on `contig` using an AF-parameterized 2-state log-space
    /// Viterbi HMM directly over `.wtl` Super-Tiles and hot `MemWAL` shards.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for invalid [`RohParams`], [`CoreError::IntegerOverflow`] if
    /// `subject` cannot map to a stripe, or `.wtl` storage/codec errors.
    pub fn call_roh_subject(
        &self,
        subject: GlobalSubjectId,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        params: &RohParams,
    ) -> Result<Vec<RohSegment>, CoreError> {
        validate_roh_params(params)?;
        if start_0based >= end_0based_excl {
            return Ok(Vec::new());
        }

        let index = SubjectIndex::new(vec![subject])?;
        let ctx = self.query_context();
        let request = RegionRequest {
            contig,
            range: start_0based..end_0based_excl,
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: None,
            alleles: None,
        };
        let windows = windows_in_range(ctx, contig, &request.range);
        let mut observed: Vec<ObservedSite> = Vec::new();
        map_in_order(
            &windows,
            |&window| observe_window(ctx, &index, window, &request, params.default_error_rate),
            |part| {
                observed.extend(part);
                Ok(())
            },
        )?;
        Ok(run_viterbi_roh(contig, &observed, params))
    }
}

/// The subject's diploid, `*`-free genotypes at the polymorphic positions of one window, using the
/// most frequent allele of each position.
fn observe_window(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    request: &RegionRequest<'_>,
    eps: f64,
) -> Result<Vec<ObservedSite>, CoreError> {
    let mut out = Vec::new();
    let mut best: Option<(u32, u64, Option<ObservedSite>)> = None;
    for_each_site(ctx, index, window, request, |site| {
        let an_non_star = site.an.saturating_sub(site.star_ac);
        if site.ac == 0 || an_non_star == 0 {
            return Ok(());
        }
        match best {
            Some((pos, ac, _)) if pos == site.pos && ac >= site.ac => return Ok(()),
            Some((pos, _, observed)) if pos != site.pos => out.extend(observed),
            _ => {}
        }
        let usable = [&site.missing, &site.absent, &site.haploid, &site.star]
            .iter()
            .all(|list| list.is_empty());
        let observed = usable.then(|| ObservedSite {
            pos_0based: site.pos,
            af: (u64_to_f64(site.ac) / u64_to_f64(an_non_star)).clamp(eps, 1.0 - eps),
            dosage: site.carriers.first().map_or(0, |&(_, dosage)| dosage),
        });
        best = Some((site.pos, site.ac, observed));
        Ok(())
    })?;
    out.extend(best.and_then(|(_, _, observed)| observed));
    Ok(out)
}
