//! Cross-gene export cache for [`GenePlan::export_set_summary_cached`] (`#86.2`).
//!
//! When a multi-Mb CNV overlaps dozens or hundreds of genes, exporting `(gene, mask, trait)`
//! summaries naively repeats `Fitted::new` (null model refit on chrY), per-allele Firth/SPA
//! marker projection, and `O(V^2)` covariance computation for every gene and mask. This cache
//! memoizes those exact values across genes/masks so work scales with unique alleles and pairs.

use std::collections::HashMap;
use std::sync::Arc;

use warptile_catalog::facts::allele_linear_locus;
use warptile_core::AlleleUid;

use super::super::{Fitted, GeneAllele, GeneTestOptions, Marker};
use crate::analytics_case_control::Trait;
use crate::analytics_linalg::dot;
use crate::analytics_null::Null;

/// Maximum cached single-allele export entries before resetting to bound peak RSS.
const MAX_CACHED_ALLELES: usize = 50_000;
/// Maximum cached pairwise covariances before resetting to bound peak RSS.
const MAX_CACHED_PAIRS: usize = 200_000;

/// Formats a canonical `VARIANT_ID` shared across `.sumstats.tsv`, `.cov.tsv`, and `#QC_DROPPED`
/// (`#86.1`).
///
/// - Symbolic alleles (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, etc.) with `symbolic_span > 1` are
///   formatted as `chrom:pos-end:ref:alt` (`end = pos_0based + span`).
/// - Symbolic insertions (`<INS>`, `<INS:...>`) with known `svlen > 0` are formatted as
///   `chrom:pos+svlen:ref:alt`.
/// - All other alleles use `chrom:pos:ref:alt`.
#[must_use]
pub fn format_export_variant_id(
    chrom: &str,
    pos_0based: u32,
    ref_allele: &str,
    alt_allele: &str,
    allele_uid: &AlleleUid,
    svlen: Option<i32>,
) -> String {
    let pos_1based = pos_0based.saturating_add(1);
    if alt_allele.starts_with('<') && alt_allele.ends_with('>') {
        let is_ins = alt_allele.eq_ignore_ascii_case("<INS>")
            || alt_allele
                .get(..5)
                .is_some_and(|p| p.eq_ignore_ascii_case("<INS:"));
        if is_ins {
            if let Some(len) = svlen.filter(|&l| l > 0) {
                return format!("{chrom}:{pos_1based}+{len}:{ref_allele}:{alt_allele}");
            }
        } else if let Some((_, _, span)) = allele_linear_locus(allele_uid)
            && span > 1
        {
            let end_1based = pos_0based.saturating_add(span);
            return format!("{chrom}:{pos_1based}-{end_1based}:{ref_allele}:{alt_allele}");
        }
    }
    format!("{chrom}:{pos_1based}:{ref_allele}:{alt_allele}")
}

/// Disambiguates `base_id` within a gene block when two distinct [`AlleleUid`]s share identical
/// `(chrom, pos, end, ref, alt)` (e.g. `SVCLAIM=D` vs `J`, `#86` M5).
pub(super) fn disambiguate_variant_id(
    base_id: String,
    uid: &AlleleUid,
    seen: &mut std::collections::BTreeSet<String>,
) -> String {
    if seen.insert(base_id.clone()) {
        return base_id;
    }
    let d = uid.vrs_digest;
    let candidate = format!("{base_id}#{:02x}{:02x}{:02x}{:02x}", d[0], d[1], d[2], d[3]);
    seen.insert(candidate.clone());
    candidate
}

/// Clears inferred `Fact::Star` masks on structural variants (`span >= 50 bp` or `|svlen| >= 50`)
/// during `gene-test` so overlapping giant `<DEL>` calls do not erase non-carriers of other SVs
/// to missing (`#86.2`, M5), while preserving `1/*` hemizygosity for SNVs and small indels.
pub(crate) fn clear_sv_stars(site: &mut crate::analytics_sites::SiteGenotypes, svlen: Option<i32>) {
    if !site.star.is_empty()
        && (svlen.is_some_and(|l| l.unsigned_abs() >= 50)
            || site
                .uid
                .as_ref()
                .and_then(allele_linear_locus)
                .is_some_and(|(_, _, span)| span >= 50))
    {
        site.star.clear();
    }
}

/// Cached `Fitted` null-model metadata for one `(trait_idx, excluded)` key.
pub(super) struct CachedFitted {
    refitted: Option<Arc<Null>>,
    excluded: Vec<u32>,
    groups: [u64; 2],
    dispersion: f64,
    kurtosis: f64,
    sum_kappa4_all: f64,
}

impl CachedFitted {
    fn from_fitted(f: &Fitted<'_>) -> Self {
        Self {
            refitted: f.refitted.clone(),
            excluded: f.excluded.clone(),
            groups: f.groups,
            dispersion: f.dispersion,
            kurtosis: f.kurtosis,
            sum_kappa4_all: f.sum_kappa4_all,
        }
    }

    pub(super) fn to_fitted<'a>(&self, of: &'a Trait) -> Fitted<'a> {
        Fitted {
            of,
            refitted: self.refitted.clone(),
            excluded: self.excluded.clone(),
            groups: self.groups,
            dispersion: self.dispersion,
            kurtosis: self.kurtosis,
            sum_kappa4_all: self.sum_kappa4_all,
        }
    }
}

/// Cached per-allele export marker statistics for one `(trait_idx, excluded_id, allele_uid)`.
pub(super) enum CachedExportAllele {
    /// Failed QC (`true` = low call rate, `false` = monomorphic / constant).
    Dropped(bool),
    /// Passing marker with precomputed dispersion-standardized score, variance, and 4th cumulant.
    Ready {
        marker: Arc<Marker>,
        called: u64,
        haploid: u64,
        ac: u64,
        an: u64,
        score: f64,
        variance: f64,
        excess_4: f64,
    },
}

/// Cross-gene cache shared across [`crate::GenePlan::export_set_summary_cached`] calls (`#86.2`).
#[derive(Default)]
pub struct GeneExportCache {
    fitted_ids: HashMap<(usize, Vec<u32>), u64>,
    fitted: Vec<CachedFitted>,
    alleles: HashMap<(u64, AlleleUid), CachedExportAllele>,
    pair_cov: HashMap<(u64, AlleleUid, AlleleUid), f64>,
}

impl GeneExportCache {
    /// Creates a new empty export cache.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Returns `(fitted_id, Fitted)` for `(trait_idx, alleles)`, caching `Fitted::new` per
    /// `(trait_idx, excluded)` so chrY null-model refits and O(N) kurtosis scans run once.
    pub(super) fn get_or_fit<'a>(
        &mut self,
        trait_idx: usize,
        of: &'a Trait,
        alleles: &[&GeneAllele],
    ) -> Option<(u64, Fitted<'a>)> {
        let mut excluded: Vec<u32> = Vec::new();
        for allele in alleles {
            excluded.extend(allele.absent.iter().filter(|s| of.y(**s).is_some()));
        }
        excluded.sort_unstable();
        excluded.dedup();
        let key = (trait_idx, excluded);
        if let Some(&id) = self.fitted_ids.get(&key) {
            let slot = usize::try_from(id).ok()?;
            return Some((id, self.fitted.get(slot)?.to_fitted(of)));
        }
        let fitted = Fitted::new(of, alleles)?;
        let id = u64::try_from(self.fitted.len()).ok()?;
        self.fitted.push(CachedFitted::from_fitted(&fitted));
        self.fitted_ids.insert(key, id);
        Some((id, fitted))
    }

    /// Returns the cached per-allele export marker, computing and storing it on a cache miss.
    pub(super) fn get_or_compute_allele(
        &mut self,
        fitted_id: u64,
        fitted: &Fitted<'_>,
        allele: &GeneAllele,
        options: &GeneTestOptions,
    ) -> &CachedExportAllele {
        let key = (fitted_id, allele.allele_uid);
        if !self.alleles.contains_key(&key) {
            if self.alleles.len() >= MAX_CACHED_ALLELES {
                self.alleles.clear();
            }
            let computed = compute_export_allele(fitted, allele, options);
            self.alleles.insert(key, computed);
        }
        // Key was just confirmed present or inserted above.
        self.alleles
            .get(&key)
            .unwrap_or(&CachedExportAllele::Dropped(false))
    }

    /// Computes the lower-triangular dispersion-standardized score covariance matrix for
    /// `(uids, markers)`, reusing cached pairwise covariances across overlapping genes (`#86.2`).
    pub(super) fn covariance_matrix(
        &mut self,
        fitted_id: u64,
        fitted: &Fitted<'_>,
        uids: &[AlleleUid],
        markers: &[Arc<Marker>],
    ) -> Option<Vec<Vec<f64>>> {
        let m = markers.len();
        let inv_disp = fitted.dispersion.recip();
        let has_relatives = fitted.null().relatives.is_some();

        // Fast path when no relatives matrix is attached: compute only uncached off-diagonal pairs
        // in O(k_a + k_b) sparse two-pointer time and memoize by `(fitted_id, min_uid, max_uid)`.
        if !has_relatives {
            let mut mat: Vec<Vec<f64>> = Vec::with_capacity(m);
            let null = fitted.null();
            for i in 0..m {
                let mi = markers.get(i)?;
                let ui = *uids.get(i)?;
                let mut row = Vec::with_capacity(i.saturating_add(1));
                for j in 0..i {
                    let mj = markers.get(j)?;
                    let uj = *uids.get(j)?;
                    let pair_key = if ui <= uj {
                        (fitted_id, ui, uj)
                    } else {
                        (fitted_id, uj, ui)
                    };
                    let val = if let Some(&cached) = self.pair_cov.get(&pair_key) {
                        cached
                    } else {
                        let computed = sparse_pair_cov(null, mi, mj) * inv_disp;
                        if self.pair_cov.len() >= MAX_CACHED_PAIRS {
                            self.pair_cov.clear();
                        }
                        self.pair_cov.insert(pair_key, computed);
                        computed
                    };
                    row.push(val);
                }
                row.push(mi.variance * mi.correction * inv_disp);
                mat.push(row);
            }
            return Some(mat);
        }

        // With relatives: check if every off-diagonal pair is already cached; otherwise run
        // `fitted.kernel` once and populate the pairwise cache.
        let mut all_cached = true;
        let mut mat: Vec<Vec<f64>> = Vec::with_capacity(m);
        'outer: for i in 0..m {
            let mi = markers.get(i)?;
            let ui = *uids.get(i)?;
            let mut row = Vec::with_capacity(i.saturating_add(1));
            for j in 0..i {
                let uj = *uids.get(j)?;
                let pair_key = if ui <= uj {
                    (fitted_id, ui, uj)
                } else {
                    (fitted_id, uj, ui)
                };
                if let Some(&cached) = self.pair_cov.get(&pair_key) {
                    row.push(cached);
                } else {
                    all_cached = false;
                    break 'outer;
                }
            }
            row.push(mi.variance * mi.correction * inv_disp);
            mat.push(row);
        }
        if all_cached {
            return Some(mat);
        }

        let refs: Vec<&Marker> = markers.iter().map(Arc::as_ref).collect();
        let ones = vec![1.0_f64; refs.len()];
        let kernel = fitted.kernel(&refs, &ones, false)?;
        let cov_mat: Vec<Vec<f64>> = kernel
            .covariance
            .into_iter()
            .map(|row| row.into_iter().map(|v| v * inv_disp).collect())
            .collect();
        for (i, row) in cov_mat.iter().enumerate() {
            let Some(&ui) = uids.get(i) else { continue };
            for (j, &val) in row.iter().enumerate().take(i) {
                let Some(&uj) = uids.get(j) else { continue };
                let pair_key = if ui <= uj {
                    (fitted_id, ui, uj)
                } else {
                    (fitted_id, uj, ui)
                };
                if self.pair_cov.len() >= MAX_CACHED_PAIRS {
                    self.pair_cov.clear();
                }
                self.pair_cov.insert(pair_key, val);
            }
        }
        Some(cov_mat)
    }
}

fn compute_export_allele(
    fitted: &Fitted<'_>,
    allele: &GeneAllele,
    options: &GeneTestOptions,
) -> CachedExportAllele {
    let use_spa = fitted.uses_spa(options);
    let [cases, controls] = fitted.groups;
    let cohort_n = cases.saturating_add(controls);
    let inv_disp = fitted.dispersion.recip();

    let u = match fitted.usable(allele, options) {
        Ok(u) => u,
        Err(low_cr) => return CachedExportAllele::Dropped(low_cr),
    };
    let Some(m) = fitted.marker(
        super::super::kernel::combine(fitted, &[&u]),
        u.frequency,
        options.calibrate,
        use_spa,
    ) else {
        return CachedExportAllele::Dropped(false);
    };
    let missing_in = allele
        .missing
        .iter()
        .filter(|x| fitted.group(x.0).is_some())
        .count();
    let called = cohort_n.saturating_sub(u64::try_from(missing_in).unwrap_or(0));
    let haploid = u64::try_from(
        allele
            .haploid
            .iter()
            .filter(|s| fitted.group(**s).is_some())
            .count(),
    )
    .unwrap_or(0);
    let an = called.saturating_mul(2).saturating_sub(haploid);
    let excess_4 = fitted.marker_excess_4(&m);
    let adj_var = m.variance * m.correction * inv_disp;
    let score = m.score * inv_disp;
    CachedExportAllele::Ready {
        marker: Arc::new(m),
        called,
        haploid,
        ac: u.copies,
        an,
        score,
        variance: adj_var,
        excess_4,
    }
}

/// Exact pairwise unscaled score covariance between two markers `a` and `b` (no relatives):
/// `scale_a * scale_b * (sum_{s in a ∩ b} precision[s] * d_a[s] * d_b[s] - dot(a.explained, b.explained))`.
fn sparse_pair_cov(null: &Null, a: &Marker, b: &Marker) -> f64 {
    let scale = (a.correction * b.correction).sqrt();
    let mut inner = 0.0_f64;
    let (mut ia, mut ib) = (0_usize, 0_usize);
    while let (Some(&(sa, da)), Some(&(sb, db))) = (a.entries.get(ia), b.entries.get(ib)) {
        match sa.cmp(&sb) {
            std::cmp::Ordering::Less => ia = ia.saturating_add(1),
            std::cmp::Ordering::Greater => ib = ib.saturating_add(1),
            std::cmp::Ordering::Equal => {
                if let Some(p) = null.precision(sa) {
                    inner += p * da * db;
                }
                ia = ia.saturating_add(1);
                ib = ib.saturating_add(1);
            }
        }
    }
    scale * (inner - dot(&a.explained, &b.explained))
}
