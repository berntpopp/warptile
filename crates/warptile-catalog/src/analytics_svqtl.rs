//! Dark-gene pangenome SV-QTL association engine (`LocusAnchor::GraphSnarl` / multi-allelic
//! structural-variant dosage tests) and optional phased-haplotype compression graph for fast
//! multi-trait `G^T Y` matrix products (#33 / #6).

use std::collections::BTreeMap;

use serde::{Deserialize, Deserializer, Serialize};
use warptile_core::{AlleleUid, CoreError, LocusAnchor};

/// Deserializes a JSON array of numbers or `null` into `Vec<f64>` (`null` -> `f64::NAN`).
fn deserialize_nullable_f64_vec<'de, D>(deserializer: D) -> Result<Vec<f64>, D::Error>
where
    D: Deserializer<'de>,
{
    let raw: Vec<Option<f64>> = Vec::deserialize(deserializer)?;
    Ok(raw.into_iter().map(|opt| opt.unwrap_or(f64::NAN)).collect())
}

/// Deserializes a JSON matrix of covariate columns where `null` marks missing values (`f64::NAN`).
fn deserialize_nullable_f64_matrix<'de, D>(deserializer: D) -> Result<Vec<Vec<f64>>, D::Error>
where
    D: Deserializer<'de>,
{
    let raw: Vec<Vec<Option<f64>>> = Vec::deserialize(deserializer)?;
    Ok(raw
        .into_iter()
        .map(|col| col.into_iter().map(|opt| opt.unwrap_or(f64::NAN)).collect())
        .collect())
}

/// One pangenome snarl bubble or dark-gene SV allele with per-subject allelic dosages (`0..=2`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SvQtlAlleleInput {
    /// Human-readable dark gene or locus symbol (e.g. `"SMN1"`, `"CYP2D6"`, `"LPA"`, `"C4A"`).
    pub gene: String,
    /// Canonical pangenome bubble or linear SV anchor.
    pub anchor: LocusAnchor,
    /// Universal Warptile/VRS allele identifier.
    pub allele_uid: AlleleUid,
    /// Optional allele label (e.g. `"SV_DEL_2.4kb"`, `">1>3>4"`).
    pub label: String,
    /// Per-subject dosages aligned with the phenotype vector (`0.0..=2.0`; `f64::NAN` or JSON
    /// `null` marks missing/masked).
    #[serde(deserialize_with = "deserialize_nullable_f64_vec")]
    pub dosages: Vec<f64>,
}

/// Quantitative molecular trait (expression, splicing, protein level) with optional covariates.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SvQtlTrait {
    /// Molecular phenotype name (e.g. `"CYP2D6_TPM"`).
    pub trait_name: String,
    /// Quantitative trait values per subject (`f64::NAN` or JSON `null` marks missing).
    #[serde(deserialize_with = "deserialize_nullable_f64_vec")]
    pub values: Vec<f64>,
    /// Optional covariate columns (each of length `values.len()`), e.g. age, sex, PCs, PEER factors.
    #[serde(default, deserialize_with = "deserialize_nullable_f64_matrix")]
    pub covariates: Vec<Vec<f64>>,
}

/// Association test statistics for one dark-gene SV / pangenome snarl allele.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SvQtlHit {
    /// Dark gene symbol.
    pub gene: String,
    /// Trait name.
    pub trait_name: String,
    /// Allele label.
    pub label: String,
    /// Allele UID hex string.
    pub allele_uid_hex: String,
    /// Number of non-missing subjects analyzed.
    pub n_samples: u64,
    /// Alternate allele frequency among analyzed subjects.
    pub af: f64,
    /// OLS effect size (`beta`) of one additional SV/bubble copy on covariate-adjusted trait.
    pub beta: f64,
    /// Standard error of `beta`.
    pub se: f64,
    /// Student's `t`-statistic (`beta / se`).
    pub t_stat: f64,
    /// Two-sided `p`-value (normal/t-tail approximation).
    pub p_value: f64,
    /// Benjamini-Hochberg FDR `q`-value across all tested alleles in the batch.
    pub q_value: f64,
    /// Partial variance explained (`r^2`).
    pub r_squared: f64,
}

/// Multi-allelic omnibus summary across all alleles belonging to one pangenome snarl bubble.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BubbleOmnibusSummary {
    /// Gene symbol.
    pub gene: String,
    /// Number of alleles tested within the bubble.
    pub allele_count: u32,
    /// Minimum single-allele `p`-value in the bubble.
    pub lead_p_value: f64,
    /// Lead allele label.
    pub lead_label: String,
    /// Cauchy combination omnibus `p`-value across all alleles in the bubble.
    pub omnibus_p_value: f64,
}

/// Complete dark-gene SV-QTL association report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SvQtlReport {
    /// Per-allele association hits sorted by ascending `p_value`.
    pub hits: Vec<SvQtlHit>,
    /// Per-bubble omnibus summaries sorted by ascending `omnibus_p_value`.
    pub bubbles: Vec<BubbleOmnibusSummary>,
}

/// Runs covariate-adjusted OLS dark-gene SV-QTL tests across `alleles` against `trait_data`,
/// applying Benjamini-Hochberg FDR and per-bubble Cauchy omnibus combination.
///
/// # Errors
/// Returns [`CoreError::Codec`] if covariate or dosage vector lengths mismatch `trait_data.values`.
#[expect(
    clippy::too_many_lines,
    reason = "complete-case OLS + BH FDR + omnibus aggregation"
)]
pub fn run_dark_gene_svqtl(
    alleles: &[SvQtlAlleleInput],
    trait_data: &SvQtlTrait,
    min_maf: f64,
) -> Result<SvQtlReport, CoreError> {
    let n = trait_data.values.len();
    if n < 4 {
        return Err(CoreError::Codec(
            "SV-QTL requires at least 4 samples".to_owned(),
        ));
    }
    for cov in &trait_data.covariates {
        if cov.len() != n {
            return Err(CoreError::Codec(format!(
                "covariate length {} does not match trait length {n}",
                cov.len()
            )));
        }
    }

    let mut hits = Vec::new();
    let mut by_bubble: BTreeMap<(String, String), Vec<(String, f64)>> = BTreeMap::new();

    for allele in alleles {
        if allele.dosages.len() != n {
            return Err(CoreError::Codec(format!(
                "dosage vector length {} does not match trait length {n}",
                allele.dosages.len()
            )));
        }
        for (i, &d) in allele.dosages.iter().enumerate() {
            if d.is_finite() && !(0.0..=2.0).contains(&d) {
                return Err(CoreError::Codec(format!(
                    "allele {:?} sample {i}: dosage {d} out of diploid range 0.0..=2.0",
                    allele.label
                )));
            }
        }
        // Collect complete cases (non-NaN trait, dosage, and covariates).
        let mut idx_keep = Vec::with_capacity(n);
        for i in 0..n {
            let y_ok = trait_data.values.get(i).is_some_and(|v| v.is_finite());
            let g_ok = allele.dosages.get(i).is_some_and(|v| v.is_finite());
            let cov_ok = trait_data
                .covariates
                .iter()
                .all(|c| c.get(i).is_some_and(|v| v.is_finite()));
            if y_ok && g_ok && cov_ok {
                idx_keep.push(i);
            }
        }
        let m = idx_keep.len();
        let p_cov = trait_data.covariates.len();
        if m <= p_cov.saturating_add(3) {
            continue;
        }
        let y_sub: Vec<f64> = idx_keep
            .iter()
            .filter_map(|&i| trait_data.values.get(i).copied())
            .collect();
        let g_sub: Vec<f64> = idx_keep
            .iter()
            .filter_map(|&i| allele.dosages.get(i).copied())
            .collect();
        let cov_sub: Vec<Vec<f64>> = trait_data
            .covariates
            .iter()
            .map(|c| idx_keep.iter().filter_map(|&i| c.get(i).copied()).collect())
            .collect();

        #[allow(clippy::cast_precision_loss)]
        let m_f64 = m as f64;
        let af = (g_sub.iter().sum::<f64>() / (2.0 * m_f64)).clamp(0.0, 1.0);
        let maf = af.min(1.0 - af);
        if maf < min_maf {
            continue;
        }

        // Residualize both y and g against [1, covariates] via Gram-Schmidt QR (Frisch-Waugh-Lovell).
        let basis = orthonormal_covariate_basis(m, &cov_sub);
        let y_res = project_residuals(&y_sub, &basis);
        let g_res = project_residuals(&g_sub, &basis);

        let sum_gg: f64 = g_res.iter().map(|v| v * v).sum();
        let total_ss: f64 = y_res.iter().map(|v| v * v).sum();
        if sum_gg <= 1e-12 || total_ss <= 1e-12 {
            continue;
        }
        let cross_gy: f64 = g_res.iter().zip(y_res.iter()).map(|(g, y)| g * y).sum();
        let beta = cross_gy / sum_gg;
        let rss: f64 = g_res
            .iter()
            .zip(y_res.iter())
            .map(|(g, y)| {
                let e = y - beta * g;
                e * e
            })
            .sum();
        let df_usize = m.saturating_sub(basis.len().saturating_add(1));
        if df_usize == 0 {
            continue;
        }
        #[allow(clippy::cast_precision_loss)]
        let df = df_usize as f64;
        let sigma2 = (rss / df).max(1e-30);
        let se = (sigma2 / sum_gg).sqrt();
        let t_stat = beta / se;
        let p_value = crate::analytics_stats::StudentT::new(df)
            .two_sided_p(t_stat)
            .clamp(1e-300, 1.0);
        let r_squared = (1.0 - (rss / total_ss)).clamp(0.0, 1.0);

        let bubble_key = format!("{:?}", allele.anchor);
        by_bubble
            .entry((allele.gene.clone(), bubble_key))
            .or_default()
            .push((allele.label.clone(), p_value));

        hits.push(SvQtlHit {
            gene: allele.gene.clone(),
            trait_name: trait_data.trait_name.clone(),
            label: allele.label.clone(),
            allele_uid_hex: encode_uid_hex(&allele.allele_uid),
            n_samples: u64::try_from(m).unwrap_or(u64::MAX),
            af,
            beta,
            se,
            t_stat,
            p_value,
            q_value: p_value,
            r_squared,
        });
    }

    apply_bh_fdr(&mut hits);
    hits.sort_by(|a, b| a.p_value.total_cmp(&b.p_value));

    let mut bubbles = Vec::with_capacity(by_bubble.len());
    for ((gene, _), entries) in by_bubble {
        let pvals: Vec<f64> = entries.iter().map(|(_, p)| *p).collect();
        let (lead_label, lead_p) = entries
            .iter()
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .cloned()
            .unwrap_or_else(|| (String::new(), 1.0));
        let omnibus = crate::analytics_genes::cauchy_combination(pvals.iter().map(|&p| (p, 1.0)))
            .unwrap_or(1.0);
        bubbles.push(BubbleOmnibusSummary {
            gene,
            allele_count: u32::try_from(entries.len()).unwrap_or(u32::MAX),
            lead_p_value: lead_p,
            lead_label,
            omnibus_p_value: omnibus,
        });
    }
    bubbles.sort_by(|a, b| a.omnibus_p_value.total_cmp(&b.omnibus_p_value));

    Ok(SvQtlReport { hits, bubbles })
}

/// Optional kodama-style phased haplotype graph (disposable accelerator derived from phased
/// hard-call tiles, #6) for fast multi-trait `G^T Y` matrix products on large phased cohorts.
///
/// Groups identical haplotype carrier patterns across variants into shared internal nodes so
/// multiplying against `T` traits computes each shared clade sum once instead of scanning every
/// variant independently. Exact parity with dense tile multiplication is preserved.
#[derive(Debug, Clone)]
pub struct PhasedHaplotypeGraph {
    n_samples: usize,
    /// Shared haplotype clades: each node stores either raw sample indices or child node sums.
    clades: Vec<Vec<u32>>,
    /// Per-variant mapping to `(clade_indices, extra_singletons)` forming its alt allele carriers.
    variant_postings: Vec<Vec<(usize, f64)>>,
}

impl PhasedHaplotypeGraph {
    /// Builds a compressed phased-haplotype graph from `variant_genotypes` (each variant is a
    /// slice of `(sample_idx, dosage)` with `sample_idx < n_samples` and finite dosage in
    /// `{0.0, 1.0, 2.0}`). Duplicate entries for the same sample are summed rather than dropped.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any sample index is out of bounds (`>= n_samples`), if any
    /// dosage is non-finite or not in `{0.0, 1.0, 2.0}`, or if a sample's summed dosage exceeds
    /// `2.0`.
    pub fn build(
        n_samples: usize,
        variant_genotypes: &[Vec<(u32, f64)>],
    ) -> Result<Self, CoreError> {
        let mut clade_index: BTreeMap<Vec<u32>, usize> = BTreeMap::new();
        let mut clades: Vec<Vec<u32>> = Vec::new();
        let mut variant_postings = Vec::with_capacity(variant_genotypes.len());

        for (v_idx, entries) in variant_genotypes.iter().enumerate() {
            let mut per_sample: BTreeMap<u32, u8> = BTreeMap::new();
            for &(sample, dos) in entries {
                let s_usize = usize::try_from(sample).map_err(|_| {
                    CoreError::Codec(format!("sample index {sample} overflows usize"))
                })?;
                if s_usize >= n_samples {
                    return Err(CoreError::Codec(format!(
                        "variant {v_idx}: sample index {sample} out of bounds (n_samples={n_samples})"
                    )));
                }
                if !dos.is_finite() {
                    return Err(CoreError::Codec(format!(
                        "variant {v_idx}: non-finite dosage for sample {sample}"
                    )));
                }
                let add_w = if dos.abs() < 1e-9 {
                    0_u8
                } else if (dos - 1.0).abs() < 1e-9 {
                    1_u8
                } else if (dos - 2.0).abs() < 1e-9 {
                    2_u8
                } else {
                    return Err(CoreError::Codec(format!(
                        "variant {v_idx}: unsupported non-integer dosage {dos} for sample {sample} (expected 0, 1, or 2)"
                    )));
                };
                if add_w > 0 {
                    let slot = per_sample.entry(sample).or_insert(0);
                    *slot = slot.saturating_add(add_w);
                    if *slot > 2 {
                        return Err(CoreError::Codec(format!(
                            "variant {v_idx}: summed dosage {} for sample {sample} exceeds diploid max 2",
                            *slot
                        )));
                    }
                }
            }

            let mut by_weight: BTreeMap<u8, Vec<u32>> = BTreeMap::new();
            for (sample, w) in per_sample {
                if w > 0 {
                    by_weight.entry(w).or_default().push(sample);
                }
            }
            let mut refs = Vec::new();
            for (w, members) in by_weight {
                if members.is_empty() {
                    continue;
                }
                let cid = if let Some(&existing) = clade_index.get(&members) {
                    existing
                } else {
                    let id = clades.len();
                    clade_index.insert(members.clone(), id);
                    clades.push(members);
                    id
                };
                refs.push((cid, f64::from(w)));
            }
            variant_postings.push(refs);
        }
        Ok(Self {
            n_samples,
            clades,
            variant_postings,
        })
    }

    /// Number of unique deduplicated haplotype clades stored in the graph.
    #[must_use]
    pub fn clade_count(&self) -> usize {
        self.clades.len()
    }

    /// Multiplies `G^T * Y` for `traits` (each trait has length `n_samples`), returning a
    /// `[variant][trait]` matrix identical to dense genotype-trait multiplication.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any trait vector length differs from `n_samples`.
    pub fn multiply_traits(&self, traits: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, CoreError> {
        for t in traits {
            if t.len() != self.n_samples {
                return Err(CoreError::Codec(format!(
                    "trait length {} does not match graph sample count {}",
                    t.len(),
                    self.n_samples
                )));
            }
        }
        let n_traits = traits.len();
        // Phase 1: compute each shared clade's trait sums once.
        let mut clade_sums: Vec<Vec<f64>> = Vec::with_capacity(self.clades.len());
        for members in &self.clades {
            let mut sums = vec![0.0_f64; n_traits];
            for &sample in members {
                let idx = usize::try_from(sample).unwrap_or(usize::MAX);
                for (t_idx, trait_vec) in traits.iter().enumerate() {
                    if let (Some(&val), Some(acc)) = (trait_vec.get(idx), sums.get_mut(t_idx)) {
                        *acc += val;
                    }
                }
            }
            clade_sums.push(sums);
        }
        // Phase 2: aggregate variant products from precomputed clade sums.
        let mut out = Vec::with_capacity(self.variant_postings.len());
        for postings in &self.variant_postings {
            let mut row = vec![0.0_f64; n_traits];
            for &(cid, weight) in postings {
                if let Some(cs) = clade_sums.get(cid) {
                    for (acc, &val) in row.iter_mut().zip(cs.iter()) {
                        *acc += weight * val;
                    }
                }
            }
            out.push(row);
        }
        Ok(out)
    }
}

/// Modified Gram-Schmidt QR with 2-pass re-orthogonalization and relative scale tolerance.
fn orthonormal_covariate_basis(n: usize, covariates: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut cols: Vec<Vec<f64>> = Vec::with_capacity(1 + covariates.len());
    cols.push(vec![1.0_f64; n]);
    for c in covariates {
        cols.push(c.clone());
    }
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(cols.len());
    for mut v in cols {
        let orig_norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if orig_norm <= 1e-15 {
            continue;
        }
        // Two passes of modified Gram-Schmidt eliminate catastrophic cancellation on collinear
        // or large-magnitude covariates (e.g. timestamps, PCs, PEER factors).
        for _ in 0..2 {
            for q in &basis {
                let dot: f64 = v.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
                for (vi, &qi) in v.iter_mut().zip(q.iter()) {
                    *vi -= dot * qi;
                }
            }
        }
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm > 1e-8 * orig_norm {
            for vi in &mut v {
                *vi /= norm;
            }
            basis.push(v);
        }
    }
    basis
}

fn project_residuals(vec: &[f64], basis: &[Vec<f64>]) -> Vec<f64> {
    let mut out = vec.to_vec();
    for q in basis {
        let dot: f64 = out.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
        for (oi, &qi) in out.iter_mut().zip(q.iter()) {
            *oi -= dot * qi;
        }
    }
    out
}

fn apply_bh_fdr(hits: &mut [SvQtlHit]) {
    let m = hits.len();
    if m == 0 {
        return;
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| {
        let pa = hits.get(a).map_or(1.0, |h| h.p_value);
        let pb = hits.get(b).map_or(1.0, |h| h.p_value);
        pa.total_cmp(&pb)
    });
    #[allow(clippy::cast_precision_loss)]
    let m_f64 = m as f64;
    let mut min_q = 1.0_f64;
    for rank_rev in (0..m).rev() {
        let Some(&idx) = order.get(rank_rev) else {
            continue;
        };
        #[allow(clippy::cast_precision_loss)]
        let rank = (rank_rev + 1) as f64;
        if let Some(hit) = hits.get_mut(idx) {
            let raw_q = (hit.p_value * m_f64 / rank).min(1.0);
            min_q = min_q.min(raw_q);
            hit.q_value = min_q;
        }
    }
}

fn encode_uid_hex(uid: &AlleleUid) -> String {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(48);
    for b in uid.vrs_digest {
        let _ = write!(out, "{b:02x}");
    }
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_core::{
        AllelePayload, AlleleUid, CoordSystemDigest, LocusAnchor, OrientedNodeStep,
    };

    use super::{PhasedHaplotypeGraph, SvQtlAlleleInput, SvQtlTrait, run_dark_gene_svqtl};

    #[test]
    fn dark_gene_svqtl_detects_strong_graph_bubble_eqtl() {
        let cs = CoordSystemDigest::from_descriptor("HPRC-v1.1");
        let anchor = LocusAnchor::GraphSnarl {
            start_node_id: 10,
            start_orient_rev: false,
            end_node_id: 20,
            end_orient_rev: false,
        };
        let payload = AllelePayload::GraphWalk {
            steps: vec![
                OrientedNodeStep {
                    node_id: 10,
                    reverse: false,
                },
                OrientedNodeStep {
                    node_id: 15,
                    reverse: false,
                },
                OrientedNodeStep {
                    node_id: 20,
                    reverse: false,
                },
            ],
        };
        let uid = AlleleUid::compute(cs, &anchor, &payload);

        let dosages: Vec<f64> = (0..60).map(|i| f64::from(i % 3)).collect();
        let cov: Vec<f64> = (0..60).map(|i| f64::from(i % 2)).collect();
        let values: Vec<f64> = dosages
            .iter()
            .zip(cov.iter())
            .enumerate()
            .map(|(i, (g, c))| {
                10.0 + 2.5 * g + 0.5 * c + (f64::from(u32::try_from(i % 5).unwrap()) - 2.0) * 0.05
            })
            .collect();

        let report = run_dark_gene_svqtl(
            &[SvQtlAlleleInput {
                gene: "CYP2D6".to_owned(),
                anchor,
                allele_uid: uid,
                label: "CYP2D6*5_DEL".to_owned(),
                dosages,
            }],
            &SvQtlTrait {
                trait_name: "CYP2D6_TPM".to_owned(),
                values,
                covariates: vec![cov],
            },
            0.01,
        )
        .unwrap();

        assert_eq!(report.hits.len(), 1);
        assert!((report.hits[0].beta - 2.5).abs() < 0.05);
        assert!(report.hits[0].p_value < 1e-10);
        assert_eq!(report.bubbles.len(), 1);
    }

    #[test]
    fn phased_haplotype_graph_matches_dense_trait_products_exactly() {
        let variants = vec![
            vec![(0, 1.0), (2, 1.0), (5, 2.0)],
            vec![(0, 1.0), (2, 1.0)], // shares clade [0, 2] with variant 0!
            vec![(1, 2.0), (5, 2.0)],
        ];
        let graph = PhasedHaplotypeGraph::build(8, &variants).unwrap();
        assert!(graph.clade_count() <= 3);

        // Duplicate entries for the same sample sum cleanly (1.0 + 1.0 == 2.0) and out-of-bounds fails.
        let dup = PhasedHaplotypeGraph::build(8, &[vec![(3, 1.0), (3, 1.0)]]).unwrap();
        let sum_dup = dup
            .multiply_traits(&[vec![0.0, 0.0, 0.0, 7.0, 0.0, 0.0, 0.0, 0.0]])
            .unwrap();
        assert!((sum_dup[0][0] - 14.0).abs() < 1e-12);
        assert!(PhasedHaplotypeGraph::build(4, &[vec![(9, 1.0)]]).is_err());
        assert!(PhasedHaplotypeGraph::build(4, &[vec![(1, 0.5)]]).is_err());

        let traits = vec![
            vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0],
            vec![-0.5, 1.5, 0.25, -2.0, 3.0, 0.75, -1.0, 2.5],
        ];
        let prod = graph.multiply_traits(&traits).unwrap();
        for (v_idx, postings) in variants.iter().enumerate() {
            for (t_idx, trait_vec) in traits.iter().enumerate() {
                let expected: f64 = postings
                    .iter()
                    .map(|&(s, d)| d * trait_vec[usize::try_from(s).unwrap()])
                    .sum();
                assert!((prod[v_idx][t_idx] - expected).abs() < 1e-12);
            }
        }
    }
}
