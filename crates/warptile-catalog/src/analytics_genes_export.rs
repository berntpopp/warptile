//! Federated rare-variant summary export (`GenePlan::export_set_summary`) and ultra-rare
//! pre-collapsing (`--export-min-mac`) for `warptile gene-test`.

use super::{Fitted, GeneAllele, GenePlan, GeneTestOptions, Marker};
use crate::analytics::u64_to_f64;
use crate::analytics_meta::{CovEntry, GeneSummary, VariantSummary};

/// Variant metadata `(chrom, ref_allele, alt_allele)` used when exporting federated summaries.
pub type VariantLabel<'a> = (&'a str, &'a str, &'a str);

impl GenePlan {
    /// Exports dispersion-standardized variant scores and the sparse upper-triangular regional
    /// score covariance matrix for one `(gene, mask, trait)` set (no sample identifiers; use
    /// `export_min_mac > 0` to pre-collapse singletons/ultra-rare variants in `(U, Phi)`).
    ///
    /// Compatible with [`crate::meta_analyze_gene`], `MetaSTAARlite`, and `BRaVa`.
    #[must_use]
    #[allow(clippy::too_many_arguments, clippy::too_many_lines)]
    pub fn export_set_summary(
        &self,
        of: usize,
        alleles: &[&GeneAllele],
        set: &[usize],
        labels: &[VariantLabel<'_>],
        gene_info: (&str, &str, &str, &str),
        tracks: &[Vec<Option<f64>>],
        track_names: &[String],
        export_min_mac: u64,
        options: &GeneTestOptions,
    ) -> Option<GeneSummary> {
        let fitted = self.traits.get(of).and_then(|t| Fitted::new(t, alleles))?;
        let use_spa = fitted.uses_spa(options);
        let [cases, controls] = fitted.groups;
        let cohort_n = cases.saturating_add(controls);
        let total_an = cohort_n.saturating_mul(2);
        let inv_disp = fitted.dispersion.recip();

        let mut markers: Vec<Marker> = Vec::new();
        let mut variants: Vec<VariantSummary> = Vec::new();
        for &idx in set {
            let allele = *alleles.get(idx)?;
            let Ok(u) = fitted.usable(allele, options) else {
                continue;
            };
            let Some(m) = fitted.marker(
                super::kernel::combine(&fitted, &[&u]),
                u.frequency,
                options.calibrate,
                use_spa,
            ) else {
                continue;
            };
            let &(chrom, ref_a, alt_a) = labels.get(idx)?;
            let pos_1based = allele.pos_0based.saturating_add(1);
            let variant_id = format!("{chrom}:{pos_1based}:{ref_a}:{alt_a}");
            let missing_in = allele
                .missing
                .iter()
                .filter(|x| fitted.group(x.0).is_some())
                .count();
            let called = cohort_n.saturating_sub(u64::try_from(missing_in).unwrap_or(0));
            let haploid = allele
                .haploid
                .iter()
                .filter(|s| fitted.group(**s).is_some())
                .count();
            let an = called
                .saturating_mul(2)
                .saturating_sub(u64::try_from(haploid).unwrap_or(0));
            let annotations: Vec<Option<f64>> = tracks
                .iter()
                .map(|track| track.get(idx).copied().flatten())
                .collect();
            let excess_4 = fitted.marker_excess_4(&m);
            let adj_var = m.variance * m.correction * inv_disp;
            variants.push(VariantSummary {
                variant_id,
                chrom: chrom.to_owned(),
                pos_1based,
                ref_allele: ref_a.to_owned(),
                alt_allele: alt_a.to_owned(),
                n: called,
                n_cases: cases,
                n_controls: controls,
                ac: u.copies,
                an,
                score: m.score * inv_disp,
                variance: adj_var,
                excess_4,
                annotations,
            });
            markers.push(m);
        }
        if variants.is_empty() {
            return None;
        }
        let refs: Vec<&Marker> = markers.iter().collect();
        let ones = vec![1.0_f64; refs.len()];
        let kernel = fitted.kernel(&refs, &ones, false)?;
        let mut cov_mat: Vec<Vec<f64>> = kernel
            .covariance
            .into_iter()
            .map(|row| row.into_iter().map(|v| v * inv_disp).collect())
            .collect();
        if export_min_mac > 0 {
            collapse_exported_rare(&mut variants, &mut cov_mat, export_min_mac);
        }
        let mut covariance = Vec::new();
        for (i, row) in cov_mat.iter().enumerate() {
            let row_var = variants.get(i).map_or(0.0, |v| v.variance);
            for (j, &scaled) in row.iter().enumerate().take(i) {
                let col_var = variants.get(j).map_or(0.0, |v| v.variance);
                let tol = 1e-12 * (row_var * col_var).max(0.0).sqrt();
                if scaled.abs() > tol
                    && let (Some(vj), Some(vi)) = (variants.get(j), variants.get(i))
                {
                    covariance.push(CovEntry {
                        var1: vj.variant_id.clone(),
                        var2: vi.variant_id.clone(),
                        cov: scaled,
                    });
                }
            }
        }
        let (gene, gene_id, mask, trait_name) = gene_info;
        Some(GeneSummary {
            gene: gene.to_owned(),
            gene_id: gene_id.to_owned(),
            mask: mask.to_owned(),
            trait_name: trait_name.to_owned(),
            trait_kind: fitted.of.kind,
            cohort_n,
            cohort_cases: cases,
            cohort_controls: controls,
            cohort_an: total_an,
            dispersion: fitted.dispersion,
            annotation_names: track_names.to_vec(),
            variants,
            covariance,
        })
    }
}

/// Pre-collapses variants with `ac < min_mac` into one synthetic super-marker in `(U, Phi)`.
fn collapse_exported_rare(
    variants: &mut Vec<VariantSummary>,
    cov: &mut Vec<Vec<f64>>,
    min_mac: u64,
) {
    let (keep_idx, rare_idx): (Vec<usize>, Vec<usize>) =
        (0..variants.len()).partition(|&i| variants.get(i).is_some_and(|v| v.ac >= min_mac));
    if rare_idx.is_empty() {
        return;
    }
    let entry = |a: usize, b: usize| -> f64 {
        let (r, c) = (a.max(b), a.min(b));
        cov.get(r)
            .and_then(|row| row.get(c))
            .copied()
            .unwrap_or(0.0)
    };
    let mut new_vars = Vec::with_capacity(keep_idx.len().saturating_add(1));
    for &i in &keep_idx {
        if let Some(v) = variants.get(i) {
            new_vars.push(v.clone());
        }
    }
    let mut new_cov: Vec<Vec<f64>> = Vec::with_capacity(keep_idx.len().saturating_add(1));
    for (row_pos, &i) in keep_idx.iter().enumerate() {
        let mut row = Vec::with_capacity(row_pos.saturating_add(1));
        for &j in keep_idx.iter().take(row_pos.saturating_add(1)) {
            row.push(entry(i, j));
        }
        new_cov.push(row);
    }
    if let Some(first_rare) = rare_idx.first().and_then(|&i| variants.get(i)) {
        let (mut r_score, mut r_e4) = (0.0_f64, 0.0_f64);
        let (mut r_ac, mut r_n, mut r_alleles) = (0_u64, 0_u64, 0_u64);
        for &i in &rare_idx {
            if let Some(v) = variants.get(i) {
                r_score += v.score;
                r_e4 += v.excess_4;
                r_ac = r_ac.saturating_add(v.ac);
                r_n = r_n.max(v.n);
                r_alleles = r_alleles.max(v.an);
            }
        }
        let mut r_row = Vec::with_capacity(keep_idx.len().saturating_add(1));
        for &j in &keep_idx {
            r_row.push(rare_idx.iter().map(|&r| entry(r, j)).sum());
        }
        let mut r_var = 0.0_f64;
        for (pos, &a) in rare_idx.iter().enumerate() {
            r_var += entry(a, a);
            for &b in rare_idx.iter().skip(pos.saturating_add(1)) {
                r_var += 2.0 * entry(a, b);
            }
        }
        r_row.push(r_var.max(0.0));
        let n_anno = first_rare.annotations.len();
        let mut r_annos = Vec::with_capacity(n_anno);
        for t in 0..n_anno {
            let (mut s, mut c) = (0.0_f64, 0_u64);
            for &i in &rare_idx {
                if let Some(val) = variants
                    .get(i)
                    .and_then(|v| v.annotations.get(t).copied().flatten())
                {
                    s += val;
                    c = c.saturating_add(1);
                }
            }
            r_annos.push((c > 0).then(|| s / u64_to_f64(c)));
        }
        new_vars.push(VariantSummary {
            variant_id: format!(
                "{}:{}:COLLAPSED:MAC{min_mac}",
                first_rare.chrom, first_rare.pos_1based
            ),
            chrom: first_rare.chrom.clone(),
            pos_1based: first_rare.pos_1based,
            ref_allele: "COLLAPSED".to_owned(),
            alt_allele: format!("MAC{min_mac}"),
            n: r_n,
            n_cases: first_rare.n_cases,
            n_controls: first_rare.n_controls,
            ac: r_ac,
            an: r_alleles,
            score: r_score,
            variance: r_var.max(0.0),
            excess_4: r_e4,
            annotations: r_annos,
        });
        new_cov.push(r_row);
    }
    *variants = new_vars;
    *cov = new_cov;
}
