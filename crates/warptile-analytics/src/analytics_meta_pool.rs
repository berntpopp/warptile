//! Cohort size pooling, annotation track union, REF/ALT harmonization, and LD covariance assembly.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::CoreError;

use super::{
    CohortVariantMap, GeneSummary, MetaGeneResult, MetaVariant, SvSpanKey, VariantKey,
    VariantSummary,
};
use crate::analytics::u64_to_f64;
use crate::analytics_staar::AnnotationScale;

pub(super) fn accumulate_cohort_sizes(
    summaries: &[&GeneSummary],
    out: &mut MetaGeneResult,
) -> Vec<u64> {
    let mut cohort_ans = Vec::with_capacity(summaries.len());
    for s in summaries {
        let pick = |val: u64, f: fn(&VariantSummary) -> u64, fallback: u64| {
            if val > 0 {
                val
            } else {
                s.variants.iter().map(f).max().unwrap_or(fallback)
            }
        };
        let cohort_n = pick(s.cohort_n, |v| v.n, 0);
        let cohort_cases = pick(s.cohort_cases, |v| v.n_cases, cohort_n);
        let cohort_ctrls = pick(s.cohort_controls, |v| v.n_controls, 0);
        let total_an = pick(s.cohort_an, |v| v.an, cohort_n.saturating_mul(2));
        out.n_total = out.n_total.saturating_add(cohort_n);
        out.n_cases = out.n_cases.saturating_add(cohort_cases);
        out.n_controls = out.n_controls.saturating_add(cohort_ctrls);
        cohort_ans.push(total_an);
    }
    cohort_ans
}

pub(super) fn build_track_union(
    summaries: &[&GeneSummary],
) -> (Vec<String>, Vec<Option<AnnotationScale>>) {
    let mut map: BTreeMap<String, Option<AnnotationScale>> = BTreeMap::new();
    let mut insert = |name: String, scale: Option<AnnotationScale>| {
        let entry = map.entry(name).or_insert(scale);
        if entry.is_none() {
            *entry = scale;
        }
    };
    for s in summaries {
        if s.annotation_names.is_empty() {
            let max_len = s
                .variants
                .iter()
                .map(|v| v.annotations.len())
                .max()
                .unwrap_or(0);
            for idx in 0..max_len {
                insert(
                    format!("TRACK_{idx}"),
                    s.annotation_scales.get(idx).copied().flatten(),
                );
            }
        } else {
            for (idx, name) in s.annotation_names.iter().enumerate() {
                insert(
                    name.clone(),
                    s.annotation_scales.get(idx).copied().flatten(),
                );
            }
        }
    }
    (map.keys().cloned().collect(), map.into_values().collect())
}

type PooledResult = (Vec<(VariantKey, MetaVariant, f64)>, Vec<CohortVariantMap>);

/// Pools variants by normalized `(chrom, pos, ref, alt)` with REF/ALT swap harmonization,
/// per-cohort duplicate rejection, header-name annotation alignment, and monomorphic cohort `AN`
/// inclusion (`#35 BLOCKER 7, B-H3, B-H6, M8`).
#[allow(clippy::too_many_lines)]
pub(super) fn pool_and_validate_variants(
    summaries: &[&GeneSummary],
    cohort_ans: &[u64],
    track_union: &[String],
    max_af: f64,
) -> Result<PooledResult, CoreError> {
    let n_cohorts = summaries.len();
    let track_idx: BTreeMap<&str, usize> = track_union
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    let mut pooled: BTreeMap<VariantKey, MetaVariant> = BTreeMap::new();
    let mut cohort_maps: Vec<CohortVariantMap> = Vec::with_capacity(n_cohorts);

    // Collect observed non-empty SV spans per `(plain_chrom, pos, ref, alt)` across all cohorts
    // so legacy v0.6.1 (`SvSpanKey::None`) summaries match a unique v0.6.2 span cleanly and fail
    // with a clear error when ambiguous (`#86` M4).
    let mut known_spans: BTreeMap<(String, u32, String, String), BTreeSet<SvSpanKey>> =
        BTreeMap::new();
    for summary in summaries {
        for v in &summary.variants {
            let key = VariantKey::from_summary(v);
            if key.span != SvSpanKey::None {
                let (chrom, pos, ref_a, alt_a) = key.base_key();
                known_spans
                    .entry((chrom.to_owned(), pos, ref_a.to_owned(), alt_a.to_owned()))
                    .or_default()
                    .insert(key.span);
            }
        }
    }
    let resolve_legacy_span =
        |mut key: VariantKey, vid: &str, gene: &str| -> Result<VariantKey, CoreError> {
            if key.span != SvSpanKey::None {
                return Ok(key);
            }
            let base = (
                key.chrom.clone(),
                key.pos_1based,
                key.ref_allele.clone(),
                key.alt_allele.clone(),
            );
            if let Some(spans) = known_spans.get(&base) {
                if spans.len() == 1
                    && let Some(&only_span) = spans.iter().next()
                {
                    key.span = only_span;
                } else if spans.len() > 1 {
                    return Err(CoreError::Codec(format!(
                        "legacy variant_id {vid} in gene {gene} is ambiguous across {} distinct \
                         SV spans at {}:{}; re-export with v0.6.2+ or use --mode gene-burden",
                        spans.len(),
                        key.chrom,
                        key.pos_1based
                    )));
                }
            }
            Ok(key)
        };

    for (c_idx, summary) in summaries.iter().enumerate() {
        let mut seen_in_cohort: BTreeSet<VariantKey> = BTreeSet::new();
        let mut vmap: CohortVariantMap = BTreeMap::new();
        for v in &summary.variants {
            if !v.score.is_finite()
                || !v.variance.is_finite()
                || v.variance <= 0.0
                || !v.excess_4.is_finite()
                || v.ac > v.an
            {
                return Err(CoreError::Codec(format!(
                    "invalid variant summary {} in cohort {} (ac={}, an={}, var={})",
                    v.variant_id, c_idx, v.ac, v.an, v.variance
                )));
            }
            let raw_key =
                resolve_legacy_span(VariantKey::from_summary(v), &v.variant_id, &summary.gene)?;
            let (canon_key, sign) = raw_key.canonicalize();
            if !seen_in_cohort.insert(canon_key.clone()) {
                return Err(CoreError::Codec(format!(
                    "duplicate variant {} in cohort {} for gene {} ({})",
                    v.variant_id, c_idx, summary.gene, summary.gene_id
                )));
            }
            if vmap
                .insert(v.variant_id.clone(), (canon_key.clone(), sign))
                .is_some()
            {
                return Err(CoreError::Codec(format!(
                    "duplicate variant_id {} in cohort {} for gene {} ({})",
                    v.variant_id, c_idx, summary.gene, summary.gene_id
                )));
            }
            let entry = pooled.entry(canon_key).or_insert_with(|| MetaVariant {
                chrom_display: v.chrom.clone(),
                pos_1based: v.pos_1based,
                ac: 0,
                an: 0,
                seen_cohorts: vec![false; n_cohorts],
                score: 0.0,
                variance: 0.0,
                excess_4: 0.0,
                annotations: vec![None; track_union.len()],
            });
            let aligned_ac = if sign < 0.0 {
                v.an.saturating_sub(v.ac)
            } else {
                v.ac
            };
            entry.ac = entry.ac.saturating_add(aligned_ac);
            entry.an = entry.an.saturating_add(v.an);
            if let Some(slot) = entry.seen_cohorts.get_mut(c_idx) {
                *slot = true;
            }
            entry.score += sign * v.score;
            entry.variance += v.variance;
            entry.excess_4 += v.excess_4;
            for (a_idx, &val) in v.annotations.iter().enumerate() {
                let Some(score_val) = val else {
                    continue;
                };
                let t_name = summary
                    .annotation_names
                    .get(a_idx)
                    .map_or("", String::as_str);
                let fallback = format!("TRACK_{a_idx}");
                let lookup = if t_name.is_empty() {
                    fallback.as_str()
                } else {
                    t_name
                };
                if let Some(&u_idx) = track_idx.get(lookup)
                    && let Some(dst) = entry.annotations.get_mut(u_idx)
                    && dst.is_none()
                {
                    *dst = Some(score_val);
                }
            }
        }
        cohort_maps.push(vmap);
    }

    // Parse per-cohort QC-dropped variant keys so they are NOT treated as monomorphic (`#51 B-H3`).
    let dropped_by_cohort: Vec<BTreeSet<VariantKey>> = summaries
        .iter()
        .map(|s| {
            s.qc_dropped_variants
                .iter()
                .filter_map(|vid| {
                    let parsed = VariantKey::parse_variant_id(vid)?;
                    let resolved = resolve_legacy_span(parsed, vid, &s.gene).ok()?;
                    Some(resolved.canonicalize().0)
                })
                .collect()
        })
        .collect();

    // Orient all non-collapsed variants (SNVs & ALT-major indels, preserving indel keys) to
    // observed pooled minor allele BEFORE adding monomorphic cohort ANs (`#51 B-H2 & #65 H2`).
    let mut flipped: BTreeSet<VariantKey> = BTreeSet::new();
    for (key, mv) in &mut pooled {
        if key.ref_allele == "COLLAPSED" {
            continue;
        }
        if mv.ac.saturating_mul(2) > mv.an {
            mv.ac = mv.an.saturating_sub(mv.ac);
            mv.score = -mv.score;
            flipped.insert(key.clone());
        }
        for (c_idx, &seen) in mv.seen_cohorts.iter().enumerate() {
            if !seen
                && !dropped_by_cohort
                    .get(c_idx)
                    .is_some_and(|s| s.contains(key))
                && let Some(&c_an) = cohort_ans.get(c_idx)
            {
                mv.an = mv.an.saturating_add(c_an);
            }
        }
    }
    if !flipped.is_empty() {
        for (ck, s) in cohort_maps.iter_mut().flat_map(BTreeMap::values_mut) {
            if flipped.contains(ck) {
                *s = -*s;
            }
        }
    }

    let mut kept: Vec<(VariantKey, MetaVariant, f64)> = pooled
        .into_iter()
        .filter_map(|(key, mv)| {
            if mv.ac == 0 || mv.an == 0 || !mv.variance.is_finite() || mv.variance <= 0.0 {
                return None;
            }
            let is_collapsed = key.ref_allele == "COLLAPSED";
            let af = u64_to_f64(mv.ac) / u64_to_f64(mv.an);
            let maf = af.min(1.0 - af);
            if is_collapsed {
                Some((key, mv, maf.clamp(1e-8, 0.5)))
            } else {
                (maf > 0.0 && maf <= max_af).then_some((key, mv, maf))
            }
        })
        .collect();
    kept.sort_unstable_by(|a, b| {
        a.1.pos_1based
            .cmp(&b.1.pos_1based)
            .then_with(|| a.0.cmp(&b.0))
    });
    Ok((kept, cohort_maps))
}

/// Assembles lower-triangular `Phi_meta = sum_k Phi_k`, rejecting unmatched IDs, duplicate pairs
/// (including symmetric `(a,b)` + `(b,a)` double-counting), and out-of-bound correlations
/// (`#35 B-H4 & Part B M8`).
pub(super) fn assemble_meta_covariance(
    summaries: &[&GeneSummary],
    kept: &[(VariantKey, MetaVariant, f64)],
    cohort_maps: &[CohortVariantMap],
) -> Result<Vec<Vec<f64>>, CoreError> {
    let m = kept.len();
    let idx_of: BTreeMap<&VariantKey, usize> = kept
        .iter()
        .enumerate()
        .map(|(i, (key, _, _))| (key, i))
        .collect();
    let mut cov: Vec<Vec<f64>> = (0..m)
        .map(|i| {
            let mut row = vec![0.0_f64; i.saturating_add(1)];
            if let (Some(diag), Some((_, mv, _))) = (row.last_mut(), kept.get(i)) {
                *diag = mv.variance;
            }
            row
        })
        .collect();

    for (c_idx, (summary, vmap)) in summaries.iter().zip(cohort_maps).enumerate() {
        let mut seen_pairs: BTreeSet<(VariantKey, VariantKey)> = BTreeSet::new();
        let var_by_id: BTreeMap<&str, f64> = summary
            .variants
            .iter()
            .map(|v| (v.variant_id.as_str(), v.variance))
            .collect();
        for entry in &summary.covariance {
            if !entry.cov.is_finite() {
                return Err(CoreError::Codec(format!(
                    "non-finite covariance for ({}, {}) in cohort {c_idx}",
                    entry.var1, entry.var2
                )));
            }
            let (Some((k1, s1)), Some((k2, s2))) =
                (vmap.get(entry.var1.as_str()), vmap.get(entry.var2.as_str()))
            else {
                return Err(CoreError::Codec(format!(
                    "covariance entry ({}, {}) references unknown variant in cohort {c_idx}",
                    entry.var1, entry.var2
                )));
            };
            if k1 == k2 {
                continue;
            }
            let ordered = if k1 < k2 {
                (k1.clone(), k2.clone())
            } else {
                (k2.clone(), k1.clone())
            };
            if !seen_pairs.insert(ordered) {
                return Err(CoreError::Codec(format!(
                    "duplicate/symmetric covariance entry ({}, {}) in cohort {c_idx}",
                    entry.var1, entry.var2
                )));
            }
            if let (Some(&v1), Some(&v2)) = (
                var_by_id.get(entry.var1.as_str()),
                var_by_id.get(entry.var2.as_str()),
            ) {
                let bound = (1.0 + 1e-5) * (v1 * v2).sqrt();
                if entry.cov.abs() > bound {
                    return Err(CoreError::Codec(format!(
                        "covariance {} exceeds Cauchy-Schwarz bound {bound:.4} for ({}, {})",
                        entry.cov, entry.var1, entry.var2
                    )));
                }
            }
            if let (Some(&i), Some(&j)) = (idx_of.get(k1), idx_of.get(k2)) {
                let (r, c) = (i.max(j), i.min(j));
                if let Some(slot) = cov.get_mut(r).and_then(|row| row.get_mut(c)) {
                    *slot += s1 * s2 * entry.cov;
                }
            }
        }
    }
    Ok(cov)
}
