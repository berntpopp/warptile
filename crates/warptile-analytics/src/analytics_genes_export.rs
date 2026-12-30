//! Federated rare-variant summary export (`GenePlan::export_set_summary`) and ultra-rare
//! pre-collapsing (`--export-min-mac`) for `warptile gene-test`.

use std::sync::Arc;

use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, CoreError, SexKaryotype, expected_ploidy,
};

use super::{GeneAllele, GenePlan, GeneTestOptions, Marker};
use crate::analytics::u64_to_f64;
use crate::analytics_case_control::TraitKind;
use crate::analytics_meta::{CovEntry, GeneSummary, VariantSummary};
use crate::analytics_staar::AnnotationScale;
use warptile_catalog::engine::WarptileEngine;

#[path = "analytics_genes_export_cache.rs"]
mod cache;
pub(super) use self::cache::clear_sv_stars;
use self::cache::{CachedExportAllele, disambiguate_variant_id};
pub use self::cache::{GeneExportCache, format_export_variant_id};

/// Variant metadata `(chrom, ref_allele, alt_allele)` used when exporting federated summaries.
pub type VariantLabel<'a> = (&'a str, &'a str, &'a str);

/// Locus-aware cohort trait summary `(kind, n, cases, controls, an)`.
pub type CohortTraitCounts = (TraitKind, u64, u64, u64, u64);

impl GenePlan {
    /// Returns locus-aware `(trait_kind, cohort_n, cohort_cases, cohort_controls, cohort_an)` for
    /// trait `of` on `contig` (`None` = autosomal diploid), respecting `chrX`/`chrY`/`chrM` ploidy
    /// and excluding subjects absent on `chrY` (`#51 B-H3 & #65 M2`).
    ///
    /// # Errors
    /// Returns storage errors if karyotype pages cannot be read.
    pub fn trait_cohort_meta_on_contig(
        &self,
        engine: &WarptileEngine,
        of: usize,
        contig: Option<ContigId>,
    ) -> Result<Option<CohortTraitCounts>, CoreError> {
        let Some(t) = self.traits.get(of) else {
            return Ok(None);
        };
        let ctx = engine.query_context();
        let kind = contig.map_or(ContigPloidyKind::Autosome, |c| ctx.manifest.contig_kind(c));
        // Representative non-PAR coordinate (PAR1 ends ~2.8 Mb; PAR2 starts ~155 Mb).
        let repr_pos = 50_000_000_u32;
        let (mut cases, mut controls, mut an) = (0_u64, 0_u64, 0_u64);
        for (idx, &y) in t.y.iter().enumerate() {
            if y.is_nan() {
                continue;
            }
            let copies = if kind == ContigPloidyKind::Autosome {
                2_u8
            } else {
                let karyo = self
                    .index
                    .subjects
                    .get(idx)
                    .map(|&gid| ctx.partitions.karyotype(gid))
                    .transpose()?
                    .unwrap_or(SexKaryotype::Unknown);
                expected_ploidy(karyo, kind, repr_pos, &ctx.manifest.par)
            };
            if copies == 0 {
                continue;
            }
            an = an.saturating_add(u64::from(copies));
            if t.kind == TraitKind::CaseControl && y < 0.5 {
                controls = controls.saturating_add(1);
            } else {
                cases = cases.saturating_add(1);
            }
        }
        let n = cases.saturating_add(controls);
        Ok(Some((t.kind, n, cases, controls, an)))
    }

    /// Exports dispersion-standardized variant scores and the sparse upper-triangular regional
    /// score covariance matrix for one `(gene, mask, trait)` set (no sample identifiers; use
    /// `export_min_mac > 0` to pre-collapse singletons/ultra-rare variants in `(U, Phi)`).
    ///
    /// Compatible with [`crate::meta_analyze_gene`], `MetaSTAARlite`, and `BRaVa`.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn export_set_summary(
        &self,
        of: usize,
        alleles: &[&GeneAllele],
        set: &[usize],
        labels: &[VariantLabel<'_>],
        gene_info: (&str, &str, &str, &str),
        tracks: &[Vec<Option<f64>>],
        track_names: &[String],
        track_scales: &[AnnotationScale],
        export_min_mac: u64,
        options: &GeneTestOptions,
    ) -> Option<GeneSummary> {
        let mut cache = GeneExportCache::new();
        self.export_set_summary_cached(
            of,
            alleles,
            set,
            labels,
            &[],
            gene_info,
            tracks,
            track_names,
            track_scales,
            export_min_mac,
            options,
            &mut cache,
        )
    }

    /// Like [`Self::export_set_summary`], accepting optional per-allele `svlens` (for `<INS>`
    /// `VARIANT_ID` disambiguation) and a reusable [`GeneExportCache`] across genes/masks (`#86.2`).
    #[must_use]
    #[allow(clippy::too_many_arguments, clippy::too_many_lines)]
    pub fn export_set_summary_cached(
        &self,
        of: usize,
        alleles: &[&GeneAllele],
        set: &[usize],
        labels: &[VariantLabel<'_>],
        svlens: &[Option<i32>],
        gene_info: (&str, &str, &str, &str),
        tracks: &[Vec<Option<f64>>],
        track_names: &[String],
        track_scales: &[AnnotationScale],
        export_min_mac: u64,
        options: &GeneTestOptions,
        cache: &mut GeneExportCache,
    ) -> Option<GeneSummary> {
        let trait_ref = self.traits.get(of)?;
        let (fitted_id, fitted) = cache.get_or_fit(of, trait_ref, alleles)?;
        let [cases, controls] = fitted.groups;
        let cohort_n = cases.saturating_add(controls);

        let mut markers: Vec<Arc<Marker>> = Vec::new();
        let mut uids: Vec<AlleleUid> = Vec::new();
        let mut variants: Vec<VariantSummary> = Vec::new();
        let mut qc_dropped_variants: Vec<String> = Vec::new();
        let mut seen_ids = std::collections::BTreeSet::new();
        let mut max_haploid = 0_u64;
        for &idx in set {
            let allele = *alleles.get(idx)?;
            let &(chrom, ref_a, alt_a) = labels.get(idx)?;
            let svlen = svlens.get(idx).copied().flatten();
            let pos_1based = allele.pos_0based.saturating_add(1);
            let base_id = format_export_variant_id(
                chrom,
                allele.pos_0based,
                ref_a,
                alt_a,
                &allele.allele_uid,
                svlen,
            );
            let variant_id = disambiguate_variant_id(base_id, &allele.allele_uid, &mut seen_ids);
            let entry = cache.get_or_compute_allele(fitted_id, &fitted, allele, options);
            let CachedExportAllele::Ready {
                marker,
                called,
                haploid,
                ac,
                an,
                score,
                variance,
                excess_4,
            } = entry
            else {
                if matches!(entry, CachedExportAllele::Dropped(true)) && export_min_mac == 0 {
                    // Never leak individual QC-dropped variant IDs when `--export-min-mac > 0` (`#65 H4`).
                    qc_dropped_variants.push(variant_id);
                }
                continue;
            };
            max_haploid = max_haploid.max(*haploid);
            let annotations: Vec<Option<f64>> = tracks
                .iter()
                .map(|track| track.get(idx).copied().flatten())
                .collect();
            variants.push(VariantSummary {
                variant_id,
                chrom: chrom.to_owned(),
                pos_1based,
                ref_allele: ref_a.to_owned(),
                alt_allele: alt_a.to_owned(),
                n: *called,
                n_cases: cases,
                n_controls: controls,
                ac: *ac,
                an: *an,
                score: *score,
                variance: *variance,
                excess_4: *excess_4,
                annotations,
            });
            uids.push(allele.allele_uid);
            markers.push(Arc::clone(marker));
        }
        let total_an = cohort_n.saturating_mul(2).saturating_sub(max_haploid);
        if variants.is_empty() && qc_dropped_variants.is_empty() {
            return None;
        }
        let mut covariance = Vec::new();
        if !variants.is_empty() {
            let mut cov_mat = cache.covariance_matrix(fitted_id, &fitted, &uids, &markers)?;
            if export_min_mac > 0 {
                collapse_exported_rare(&mut variants, &mut cov_mat, export_min_mac);
            }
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
        }
        if variants.is_empty() && qc_dropped_variants.is_empty() {
            return None;
        }
        let (gene, gene_id, mask, trait_name) = gene_info;
        Some(GeneSummary {
            gene: gene.to_owned(),
            gene_id: gene_id.to_owned(),
            mask: mask.to_owned(),
            is_control: false,
            trait_name: trait_name.to_owned(),
            trait_kind: fitted.of.kind,
            cohort_n,
            cohort_cases: cases,
            cohort_controls: controls,
            cohort_an: total_an,
            dispersion: fitted.dispersion,
            annotation_names: track_names.to_vec(),
            annotation_scales: track_scales.iter().copied().map(Some).collect(),
            qc_dropped_variants,
            variants,
            covariance,
        })
    }
}

/// Pre-collapses variants with minor allele count `mac = min(ac, an - ac) < min_mac` into one
/// synthetic super-marker in `(U, Phi)`. If the combined super-marker still has `mac < min_mac`,
/// it is suppressed rather than leaking a singleton/sub-threshold variant (`#51 B-H4`).
fn collapse_exported_rare(
    variants: &mut Vec<VariantSummary>,
    cov: &mut Vec<Vec<f64>>,
    min_mac: u64,
) {
    let mac_of = |v: &VariantSummary| v.ac.min(v.an.saturating_sub(v.ac));
    let (keep_idx, rare_idx): (Vec<usize>, Vec<usize>) =
        (0..variants.len()).partition(|&i| variants.get(i).is_some_and(|v| mac_of(v) >= min_mac));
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
    let sign_of = |idx: usize| -> f64 {
        variants.get(idx).map_or(1.0, |v| {
            if v.ac.saturating_mul(2) > v.an {
                -1.0
            } else {
                1.0
            }
        })
    };
    if let Some(first_rare) = rare_idx.first().and_then(|&i| variants.get(i)) {
        let (mut r_score, mut r_e4) = (0.0_f64, 0.0_f64);
        let (mut r_minor, mut r_n, mut r_alleles) = (0_u64, 0_u64, 0_u64);
        for &i in &rare_idx {
            if let Some(v) = variants.get(i) {
                // Orient each collapsed variant to its minor allele before summing (`#65 H3`).
                r_score += sign_of(i) * v.score;
                r_e4 += v.excess_4;
                r_minor = r_minor.saturating_add(mac_of(v));
                r_n = r_n.max(v.n);
                r_alleles = r_alleles.max(v.an);
            }
        }
        if r_minor >= min_mac {
            let mut r_row = Vec::with_capacity(keep_idx.len().saturating_add(1));
            for &j in &keep_idx {
                r_row.push(rare_idx.iter().map(|&r| sign_of(r) * entry(r, j)).sum());
            }
            let mut r_var = 0.0_f64;
            for (pos, &a) in rare_idx.iter().enumerate() {
                let sa = sign_of(a);
                r_var += entry(a, a);
                for &b in rare_idx.iter().skip(pos.saturating_add(1)) {
                    r_var += 2.0 * sa * sign_of(b) * entry(a, b);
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
            // Sentinel position 0 avoids leaking an individual singleton's coordinate (`#51 B-H4`).
            new_vars.push(VariantSummary {
                variant_id: format!("{}:0:COLLAPSED:MAC{min_mac}", first_rare.chrom),
                chrom: first_rare.chrom.clone(),
                pos_1based: 0,
                ref_allele: "COLLAPSED".to_owned(),
                alt_allele: format!("MAC{min_mac}"),
                n: r_n,
                n_cases: first_rare.n_cases,
                n_controls: first_rare.n_controls,
                ac: r_minor.min(r_alleles),
                an: r_alleles,
                score: r_score,
                variance: r_var.max(0.0),
                excess_4: r_e4,
                annotations: r_annos,
            });
            new_cov.push(r_row);
        }
    }
    *variants = new_vars;
    *cov = new_cov;
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation
)]
mod tests {
    use super::*;
    use crate::analytics_case_control::fit_traits;
    use crate::analytics_meta::{MetaGeneOptions, meta_analyze_gene_checked};
    use crate::analytics_sites::{SiteGenotypes, SubjectIndex};
    use warptile_core::{AlleleUid, GlobalSubjectId};

    #[test]
    #[allow(clippy::too_many_lines)]
    fn export_excess4_is_flip_invariant_and_calibrated_unbalanced_binary_meta_matches() {
        // 500 subjects, 2% prevalence (10 cases / 490 controls): verify ALT-major (`AF = 0.99`)
        // gives identical `excess_4` to minor-coded (`AF = 0.01`), calibrated unbalanced binary
        // meta-SKAT stays well calibrated, and `--export-min-mac` suppresses sub-threshold markers.
        let n = 500_usize;
        let subjs: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
        let y: Vec<Option<f64>> = (0..n).map(|i| Some(f64::from(u8::from(i < 10)))).collect();
        let (traits, _) = fit_traits(TraitKind::CaseControl, &[y], None, &[], n).unwrap();
        let plan = GenePlan::for_test(SubjectIndex::new(subjs).unwrap(), traits);

        // Realistic non-separated variant: 4/10 cases + 6/490 controls carry ALT (AC = 10, AF = 0.01).
        let is_het = |s: u32| s < 4 || (10..16).contains(&s);
        let minor_carriers: Vec<(u32, u8)> = (0..n as u32)
            .filter(|&s| is_het(s))
            .map(|s| (s, 1))
            .collect();
        // Exact REF/ALT complement: het stays 1, 0/0 becomes 1/1 (AC = 990, AF = 0.99).
        let major_carriers: Vec<(u32, u8)> = (0..n as u32)
            .map(|s| (s, if is_het(s) { 1 } else { 2 }))
            .collect();

        let mk = |pos: u32, b: u8, c: Vec<(u32, u8)>| {
            let site = SiteGenotypes {
                pos,
                uid: Some(AlleleUid::from_bytes([b; 64]).unwrap()),
                carriers: c,
                ..SiteGenotypes::default()
            };
            GeneAllele::new(&site, |s| Some((s, 2))).unwrap()
        };
        let a_minor = mk(100, 1, minor_carriers);
        let a_major = mk(100, 2, major_carriers);
        // 1) Exact machine-precision flip invariance of uncalibrated `excess_4`, `score`, `variance`.
        let raw_opts = GeneTestOptions {
            collapse_copies: 0,
            calibrate: false,
            ..GeneTestOptions::default()
        };
        let r_min = plan
            .export_set_summary(
                0,
                &[&a_minor],
                &[0],
                &[("chr1", "A", "G")],
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                0,
                &raw_opts,
            )
            .unwrap();
        let r_maj = plan
            .export_set_summary(
                0,
                &[&a_major],
                &[0],
                &[("chr1", "G", "A")],
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                0,
                &raw_opts,
            )
            .unwrap();
        assert!((r_min.variants[0].excess_4 - r_maj.variants[0].excess_4).abs() < 1e-12);
        assert!((r_min.variants[0].score + r_maj.variants[0].score).abs() < 1e-8);

        // 2) Calibrated (`calibrate: true, spa: true`) unbalanced binary meta parity + flip invariance.
        let opts = GeneTestOptions {
            collapse_copies: 0,
            calibrate: true,
            spa: true,
            skat_o: true,
            ..GeneTestOptions::default()
        };
        let s_min = plan
            .export_set_summary(
                0,
                &[&a_minor],
                &[0],
                &[("chr1", "A", "G")],
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                0,
                &opts,
            )
            .unwrap();
        let s_maj = plan
            .export_set_summary(
                0,
                &[&a_major],
                &[0],
                &[("chr1", "G", "A")],
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                0,
                &opts,
            )
            .unwrap();
        let e_min = s_min.variants[0].excess_4;
        let e_maj = s_maj.variants[0].excess_4;
        assert!(
            (e_min - e_maj).abs() <= 0.05 * e_min.abs().max(1.0),
            "calibrated excess_4 mismatch: minor={e_min} major={e_maj}"
        );
        assert!(e_maj < 10.0, "ALT-major excess_4 exploded: {e_maj}");

        // Calibrated 2-marker unbalanced binary meta-SKAT with disjoint carriers (so off-diagonal
        // 4th cross-cumulant = 0) matches direct calibrated gene-test tightly.
        let a_other = mk(
            150,
            4,
            (4..8_u32).chain(20..26_u32).map(|s| (s, 1)).collect(),
        );
        let s_two = plan
            .export_set_summary(
                0,
                &[&a_minor, &a_other],
                &[0, 1],
                &[("chr1", "A", "G"), ("chr1", "C", "T")],
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                0,
                &opts,
            )
            .unwrap();
        let m_res = meta_analyze_gene_checked(
            &[&s_two],
            &MetaGeneOptions {
                collapse_copies: 0,
                max_af: 0.5,
                skat_o: true,
                ..MetaGeneOptions::default()
            },
        )
        .unwrap()
        .unwrap();
        let g_res = plan
            .test_sets(0, &[&a_minor, &a_other], &[vec![0, 1]], &opts)
            .0[0];
        let (pm, pg) = (m_res.p_skat.unwrap(), g_res.p_skat.unwrap());
        assert!(
            pm < 1e-2 && pg < 1e-2 && (pm.ln() - pg.ln()).abs() < 0.35,
            "calibrated 2-marker binary SKAT mismatch: meta={pm:e} direct={pg:e}"
        );

        // Sub-threshold singleton (`AC = 1 < min_mac = 5`) MUST be suppressed, not leaked (#51 B-H4).
        let a_sing = mk(200, 3, vec![(42, 1)]);
        assert!(
            plan.export_set_summary(
                0,
                &[&a_sing],
                &[0],
                &[("chr1", "C", "T")],
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                5,
                &opts,
            )
            .is_none()
        );

        // `#65 H3 & H2 & M1`: ALT-major rare variant + minor rare variant collapse with aligned
        // minor-allele signs, ALT-major indel orients to minor allele, and sentinel pos 0 is
        // ignored when computing gene `start_1based`/`end_1based`.
        let is_minor2 = |s: u32| s == 5 || s == 6 || s == 30;
        let minor_c: Vec<(u32, u8)> = (0..n as u32)
            .filter(|&s| is_minor2(s))
            .map(|s| (s, 1))
            .collect();
        let major_c: Vec<(u32, u8)> = (0..n as u32)
            .map(|s| (s, if is_minor2(s) { 1 } else { 2 }))
            .collect();
        let a_r1 = mk(300, 5, vec![(0, 1), (1, 1), (20, 1)]);
        let a_r2_min = mk(350, 6, minor_c);
        let a_r2_maj = mk(350, 7, major_c);
        let exp3 = |a2: &GeneAllele, lbl2: VariantLabel<'_>, o: &GeneTestOptions| {
            plan.export_set_summary(
                0,
                &[&a_minor, &a_r1, a2],
                &[0, 1, 2],
                &[("chr1", "A", "G"), ("chr1", "C", "T"), lbl2],
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                5,
                o,
            )
            .unwrap()
        };
        let s_col_min = exp3(&a_r2_min, ("chr1", "AT", "A"), &opts);
        let s_col_maj = exp3(&a_r2_maj, ("chr1", "A", "AT"), &opts);
        let raw_c_min = exp3(&a_r2_min, ("chr1", "AT", "A"), &raw_opts);
        let raw_c_maj = exp3(&a_r2_maj, ("chr1", "A", "AT"), &raw_opts);
        let find_col = |s: &GeneSummary| {
            s.variants
                .iter()
                .find(|v| v.ref_allele == "COLLAPSED")
                .unwrap()
                .clone()
        };
        let (c_min, c_maj) = (find_col(&s_col_min), find_col(&s_col_maj));
        let (uncal_a, uncal_b) = (find_col(&raw_c_min), find_col(&raw_c_maj));
        assert_eq!(uncal_a.ac, uncal_b.ac);
        assert!((uncal_a.score - uncal_b.score).abs() < 1e-10);
        assert!((uncal_a.variance - uncal_b.variance).abs() < 1e-10);
        assert_eq!(c_min.ac, c_maj.ac);
        assert!((c_min.score - c_maj.score).abs() < 1e-10);
        assert!((c_min.variance - c_maj.variance).abs() <= 0.05 * c_min.variance.max(1e-6));
        // Meta-analysis ignores sentinel pos=0 for start/end and flips ALT-major indels (#65 H2/M1).
        let meta_col = meta_analyze_gene_checked(
            &[&s_col_maj],
            &MetaGeneOptions {
                collapse_copies: 0,
                max_af: 0.05,
                ..MetaGeneOptions::default()
            },
        )
        .unwrap()
        .unwrap();
        assert_eq!(meta_col.start_1based, 101);
        assert_eq!(meta_col.end_1based, 101);
        // `#65 H4`: QC-dropped singletons are never emitted when `export_min_mac > 0`.
        let mut a_low_cr = mk(400, 8, vec![(0, 1)]);
        a_low_cr.missing = (1..200_u32).map(|s| (s, 2)).collect();
        let s_priv = plan
            .export_set_summary(
                0,
                &[&a_minor, &a_low_cr],
                &[0, 1],
                &[("chr1", "A", "G"), ("chr1", "G", "T")],
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                5,
                &opts,
            )
            .unwrap();
        assert_eq!(s_priv.qc_dropped_variants.len(), 0);
    }
}
