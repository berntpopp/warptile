//! Rapid single-proband clinical diagnostic evaluation (`warptile diagnose`).

#[path = "analytics_diagnose_scan.rs"]
mod scan;
#[path = "analytics_diagnose_types.rs"]
mod types;

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, PrecedenceOrder, VariantClass, WindowId,
};
use warptile_stripe::annotation::ClinVarSignificance;

use crate::analytics::{RohRequest, u64_to_f64};
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SubjectIndex, for_each_site};
use crate::analytics_trios::{Trio, TrioPlan};
use crate::analytics_upd::UpdKind;
use crate::engine::WarptileEngine;
use crate::ordered::map_in_order;
use crate::query_window::RegionRequest;

use scan::{
    FamilySlots, MendelianTally, RawHit, resolve_compound_hets, scan_diagnose_window, subject_call,
    verify_de_novo_whole_parents,
};
pub use types::{
    DiagnoseAlleleAnnotation, DiagnoseCandidate, DiagnoseParams, DiagnoseReport, DiagnoseRequest,
    InheritanceClass, PedigreeSanity, ProbandPhaseMap, score_candidate,
};

impl WarptileEngine {
    /// Returns the windows in `region` where `proband` carries at least one non-reference allele,
    /// enabling lazy annotation loading on WGS cohorts.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub fn proband_carried_windows(
        &self,
        proband: GlobalSubjectId,
        region: GwasRegion,
    ) -> Result<Vec<WindowId>, CoreError> {
        let mut index = SubjectIndex::new(vec![proband])?;
        index.accept_planes();
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let windows = self.gwas_windows(region);
        let mut carried = Vec::new();
        map_in_order(
            &windows,
            |&window| {
                self.leaving_tile_cache(window, || {
                    let req = RegionRequest {
                        contig: window.contig,
                        range: region.range(),
                        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
                        only: None,
                        alleles: None,
                    };
                    let mut any = false;
                    for_each_site(ctx, &index, window, &req, |site| {
                        if !any && subject_call(site, 0).is_some_and(|c| c.copies > 0) {
                            any = true;
                        }
                        Ok(())
                    })?;
                    Ok(any.then_some(window))
                })
            },
            |opt| {
                if let Some(w) = opt {
                    carried.push(w);
                }
                Ok::<(), CoreError>(())
            },
        )?;
        Ok(carried)
    }

    /// Evaluates a single proband (singleton or trio) across `.wtl` Super-Tiles using Axis-3
    /// internal cohort AF/AN filtering, clinical annotations (`AlleleAnnotationTable` / `.wann` /
    /// TSV), phase-set-aware compound-het, whole-parent `de novo`, `ROH`, `UPD`, and HPO ranking.
    ///
    /// # Errors
    /// Returns [`CoreError`] on invalid parameters or storage/decoding errors.
    #[expect(clippy::too_many_lines, reason = "single-proband diagnostic pipeline")]
    pub fn diagnose_proband(
        &self,
        request: &DiagnoseRequest<'_>,
        params: &DiagnoseParams,
    ) -> Result<DiagnoseReport, CoreError> {
        let mut people = vec![request.proband];
        if let Some(f) = request.father {
            people.push(f);
        }
        if let Some(m) = request.mother {
            people.push(m);
        }
        let mut index = SubjectIndex::new(people)?;
        index.accept_planes();
        let pos_of = |s: GlobalSubjectId| -> Option<u32> {
            index
                .subjects
                .binary_search(&s)
                .ok()
                .and_then(|i| u32::try_from(i).ok())
        };
        let p_idx = pos_of(request.proband).ok_or(CoreError::IntegerOverflow {
            context: "proband subject index",
        })?;
        let f_idx = request.father.and_then(pos_of);
        let m_idx = request.mother.and_then(pos_of);
        let p_karyo = self.subject_karyotype(request.proband)?;
        let f_karyo = request
            .father
            .map(|f| self.subject_karyotype(f))
            .transpose()?;
        let m_karyo = request
            .mother
            .map(|m| self.subject_karyotype(m))
            .transpose()?;

        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let windows = self.gwas_windows(request.region);
        let mut scanned = 0_u64;
        let mut filtered_internal = 0_u64;
        let mut raw_hits: Vec<RawHit> = Vec::new();
        let mut mendelian_by_contig: BTreeMap<ContigId, MendelianTally> = BTreeMap::new();
        let max_af = params.max_internal_af.max(params.max_dominant_af);

        map_in_order(
            &windows,
            |&window| {
                self.leaving_tile_cache(window, || {
                    let res = scan_diagnose_window(
                        ctx,
                        &index,
                        window,
                        request.region,
                        request.annotations,
                        FamilySlots {
                            p_idx,
                            f_idx,
                            m_idx,
                            p_karyo,
                            f_karyo,
                            m_karyo,
                        },
                        max_af,
                        params.min_bg_ac_to_filter,
                        params.min_internal_an,
                    )?;
                    Ok((window.contig, res))
                })
            },
            |(contig, (w_scanned, w_filtered, w_mend, hits))| {
                scanned = scanned.saturating_add(w_scanned);
                filtered_internal = filtered_internal.saturating_add(w_filtered);
                let entry = mendelian_by_contig.entry(contig).or_default();
                entry.sites = entry.sites.saturating_add(w_mend.sites);
                entry.errors = entry.errors.saturating_add(w_mend.errors);
                raw_hits.extend(hits);
                Ok::<(), CoreError>(())
            },
        )?;
        let mendelian = mendelian_by_contig
            .values()
            .fold(MendelianTally::default(), |acc, t| MendelianTally {
                sites: acc.sites.saturating_add(t.sites),
                errors: acc.errors.saturating_add(t.errors),
            });

        let (roh_segments, f_roh) = if params.evaluate_roh {
            let roh_req = RohRequest {
                subjects: vec![request.proband],
                region: request.region,
                ..RohRequest::default()
            };
            let roh_report = self.call_roh_with_summary(&roh_req, &params.roh_params)?;
            let auto_len: u64 = roh_report
                .calls
                .iter()
                .flat_map(|(_, s)| s.iter())
                .filter(|s| ctx.manifest.contig_kind(s.contig) == ContigPloidyKind::Autosome)
                .map(|s| u64::from(s.length_bp))
                .sum();
            let froh = roh_report.f_roh(auto_len, None)?;
            let segs: Vec<_> = roh_report.calls.into_iter().flat_map(|(_, s)| s).collect();
            (segs, froh)
        } else {
            (Vec::new(), None)
        };

        let (mut upd_segments, pedigree_sanity) =
            if let (Some(father), Some(mother)) = (request.father, request.mother) {
                if params.evaluate_upd {
                    let trio = Trio {
                        child: request.proband,
                        father,
                        mother,
                    };
                    let plan = TrioPlan::new(self, vec![trio])?;
                    let upd = self.uniparental_disomy_in_region(
                        &plan,
                        None,
                        request.region,
                        &params.upd_params,
                    )?;
                    let upd_contigs: BTreeSet<ContigId> =
                        upd.segments.iter().map(|s| s.contig).collect();
                    let sanity = upd.trios.first().map(|t| {
                        let real_focal_upd = !upd_contigs.is_empty() && t.contigs <= 2;
                        let (chk_sites, chk_errors) = if real_focal_upd {
                            // Exclude true focal (1-2 contig) UPD chromosomes from non-paternity check.
                            mendelian_by_contig
                                .iter()
                                .filter(|(c, _)| !upd_contigs.contains(c))
                                .fold((0_u64, 0_u64), |(s, e), (_, m)| {
                                    (s.saturating_add(m.sites), e.saturating_add(m.errors))
                                })
                        } else {
                            let sites = t.sites.max(mendelian.sites);
                            let errors = if t.sites > 0 {
                                t.impossible
                            } else {
                                mendelian.errors
                            };
                            (sites, errors)
                        };
                        let rate = if chk_sites > 0 {
                            u64_to_f64(chk_errors) / u64_to_f64(chk_sites)
                        } else {
                            0.0
                        };
                        PedigreeSanity {
                            sites_checked: chk_sites,
                            mendelian_errors: chk_errors,
                            mendelian_error_rate: rate,
                            doubtful_parents: t.contigs > 2
                                || (chk_errors >= 3
                                    && chk_sites >= 10
                                    && chk_errors.saturating_mul(20) > chk_sites),
                        }
                    });
                    (upd.segments, sanity)
                } else {
                    let rate = if mendelian.sites > 0 {
                        u64_to_f64(mendelian.errors) / u64_to_f64(mendelian.sites)
                    } else {
                        0.0
                    };
                    (
                        Vec::new(),
                        Some(PedigreeSanity {
                            sites_checked: mendelian.sites,
                            mendelian_errors: mendelian.errors,
                            mendelian_error_rate: rate,
                            doubtful_parents: mendelian.errors >= 3
                                && mendelian.sites >= 10
                                && mendelian.errors.saturating_mul(20) > mendelian.sites,
                        }),
                    )
                }
            } else {
                (Vec::new(), None)
            };

        let trust_parents = !pedigree_sanity.is_some_and(|s| s.doubtful_parents);
        if !trust_parents {
            upd_segments.clear();
        }

        let qualifying: Vec<usize> = raw_hits
            .iter()
            .enumerate()
            .filter_map(|(idx, hit)| {
                let ann = request.annotations.get(&hit.uid);
                let rescue = ann.is_some_and(DiagnoseAlleleAnnotation::is_clinvar_plp_rescue);
                if !rescue {
                    if ann.is_some_and(|a| {
                        a.scores
                            .gnomad_af
                            .is_some_and(|af| af > params.max_gnomad_af)
                    }) {
                        return None;
                    }
                    if params.exclude_benign
                        && ann.is_some_and(|a| {
                            a.scores
                                .clinvar_clnsig
                                .is_some_and(ClinVarSignificance::is_benign_or_likely)
                        })
                    {
                        return None;
                    }
                }
                Some(idx)
            })
            .collect();

        let verified_de_novo = if trust_parents {
            verify_de_novo_whole_parents(self, request, &raw_hits, &qualifying)?
        } else {
            BTreeSet::new()
        };

        let comp_het_info =
            resolve_compound_hets(request, params, &raw_hits, &qualifying, trust_parents);

        let mut candidates = Vec::new();
        for idx in qualifying {
            let Some(hit) = raw_hits.get(idx) else {
                continue;
            };
            let ann = request.annotations.get(&hit.uid);
            let scores = ann.map(|a| a.scores.clone()).unwrap_or_default();
            let consequences = ann.map_or_else(Default::default, |a| a.consequences);
            let rescue = ann.is_some_and(DiagnoseAlleleAnnotation::is_clinvar_plp_rescue);
            let exceeds_gnomad = scores.gnomad_af.is_some_and(|af| af > params.max_gnomad_af);

            let in_roh = roh_segments.iter().any(|r| {
                r.contig == hit.contig && hit.pos >= r.start_0based && hit.pos < r.end_0based_excl
            });
            let in_upd_seg = upd_segments.iter().find(|u| {
                u.contig == hit.contig && hit.pos >= u.start_0based && hit.pos < u.end_0based_excl
            });
            let in_upd = in_upd_seg.map(|u| {
                let side = if u.is_paternal { "pat" } else { "mat" };
                let kind = match u.kind {
                    UpdKind::Isodisomy => "isodisomy",
                    UpdKind::Heterodisomy => "heterodisomy",
                    UpdKind::Unclear => "unclear",
                };
                format!("{side}_{kind}")
            });

            let exceeds_bg_af =
                |limit: f64| hit.bg_ac >= params.min_bg_ac_to_filter && hit.bg_af > limit;
            let is_de_novo = verified_de_novo.contains(&idx);
            let is_biallelic = hit.proband_copies >= 2
                || (hit.proband_copies == 1
                    && hit.proband_has_star
                    && hit.proband_expected_ploidy >= 2);
            let mut clinvar_rescued = rescue && exceeds_gnomad;

            let dom_fail = exceeds_bg_af(params.max_dominant_af) || hit.bg_hom > 0;
            let (inheritance, partner_pos) = if is_de_novo && (!dom_fail || rescue) {
                clinvar_rescued |= dom_fail;
                (InheritanceClass::DeNovo, None)
            } else if hit.contig_kind == ContigPloidyKind::Mitochondrial {
                let fail = exceeds_bg_af(params.max_internal_af);
                if fail && !rescue {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                clinvar_rescued |= fail;
                (InheritanceClass::Mitochondrial, None)
            } else if hit.contig_kind == ContigPloidyKind::ChrY {
                let fail = exceeds_bg_af(params.max_internal_af);
                if fail && !rescue {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                clinvar_rescued |= fail;
                (InheritanceClass::YLinked, None)
            } else if hit.on_x_non_par && hit.proband_expected_ploidy == 1 {
                let fail = exceeds_bg_af(params.max_internal_af);
                if fail && !rescue {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                clinvar_rescued |= fail;
                (InheritanceClass::HemizygousXL, None)
            } else if is_biallelic {
                let fail =
                    hit.bg_hom > params.max_internal_hom || exceeds_bg_af(params.max_internal_af);
                if fail && !rescue {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                clinvar_rescued |= fail;
                if in_upd_seg.is_some_and(|u| u.kind == UpdKind::Isodisomy) {
                    (InheritanceClass::HomozygousInUpd, None)
                } else if in_roh {
                    (InheritanceClass::HomozygousInRoh, None)
                } else {
                    (InheritanceClass::HomozygousRecessive, None)
                }
            } else if let Some(&(ch_class, partner)) = comp_het_info.get(&idx)
                && (ch_class != InheritanceClass::CompoundHetCis || params.include_cis)
            {
                let fail =
                    hit.bg_hom > params.max_internal_hom || exceeds_bg_af(params.max_internal_af);
                if fail && !rescue {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                clinvar_rescued |= fail;
                (ch_class, Some(partner))
            } else {
                let fail = exceeds_bg_af(params.max_dominant_af) || hit.bg_hom > 0;
                if fail && !rescue {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                clinvar_rescued |= fail;
                (InheritanceClass::AutosomalDominant, None)
            };

            let all_genes = ann
                .map(DiagnoseAlleleAnnotation::all_genes)
                .unwrap_or_default();
            let gene_symbol = if all_genes.is_empty() {
                ".".to_owned()
            } else {
                all_genes.join(",")
            };
            let (hpo_score, matched_hpo) =
                if let (Some(prio), Some(pheno)) = (request.hpo, request.phenotype) {
                    let mut best = (0.0_f64, Vec::new());
                    for g in &all_genes {
                        let m = prio.score_gene(g, pheno);
                        if m.score > best.0 {
                            best = (m.score, m.matched_terms);
                        }
                    }
                    best
                } else {
                    (0.0, Vec::new())
                };

            let diagnostic_score = score_candidate(
                inheritance,
                &scores,
                consequences,
                hit.bg_ac,
                hit.bg_an,
                hit.bg_af,
                hpo_score,
            );

            candidates.push(DiagnoseCandidate {
                rank: 0,
                contig: hit.contig,
                pos_0based: hit.pos,
                allele_uid: hit.uid,
                gene_symbol,
                inheritance,
                proband_copies: if is_biallelic { 2 } else { hit.proband_copies },
                father_copies: hit.father_copies,
                mother_copies: hit.mother_copies,
                internal_ac: hit.internal_ac,
                internal_an: hit.internal_an,
                internal_af: hit.internal_af,
                internal_hom_count: hit.internal_hom,
                scores,
                consequences,
                in_roh,
                in_upd,
                clinvar_rescued,
                hpo_score,
                matched_hpo,
                partner_pos_0based: partner_pos,
                diagnostic_score,
            });
        }

        candidates.sort_by(|a, b| {
            b.diagnostic_score
                .total_cmp(&a.diagnostic_score)
                .then_with(|| a.inheritance.cmp(&b.inheritance))
                .then_with(|| a.contig.cmp(&b.contig))
                .then_with(|| a.pos_0based.cmp(&b.pos_0based))
        });
        if params.max_candidates > 0 && candidates.len() > params.max_candidates {
            candidates.truncate(params.max_candidates);
        }
        for (i, c) in candidates.iter_mut().enumerate() {
            c.rank = u32::try_from(i.saturating_add(1)).unwrap_or(u32::MAX);
        }

        Ok(DiagnoseReport {
            candidates,
            roh_segments,
            f_roh,
            upd_segments,
            pedigree_sanity,
            variants_scanned: scanned,
            filtered_by_internal_cohort: filtered_internal,
        })
    }
}
