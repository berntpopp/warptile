//! Rapid single-proband clinical diagnostic evaluation (`warptile diagnose`).

#[path = "analytics_diagnose_types.rs"]
mod types;

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::bits::numbers;
use warptile_core::{
    AlleleUid, AlleleUidHashMap, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId,
    PrecedenceOrder, SexKaryotype, VariantClass, WindowId,
};

use crate::analytics::{RohRequest, u64_to_f64};
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use crate::analytics_trios::{Trio, TrioPlan};
use crate::analytics_upd::UpdKind;
use crate::engine::WarptileEngine;
use crate::ordered::map_in_order;
use crate::query_carriers::{CarriedCopies, CarrierRequest};
use crate::query_window::RegionRequest;

pub use types::{
    DiagnoseAlleleAnnotation, DiagnoseCandidate, DiagnoseParams, DiagnoseReport, DiagnoseRequest,
    InheritanceClass, PedigreeSanity, score_candidate,
};

#[derive(Debug, Clone)]
struct RawHit {
    window: WindowId,
    contig: ContigId,
    pos: u32,
    uid: AlleleUid,
    proband_copies: u8,
    father_copies: Option<u8>,
    mother_copies: Option<u8>,
    internal_ac: u64,
    internal_an: u64,
    internal_af: f64,
    internal_hom: u64,
    bg_af: f64,
    bg_hom: u64,
    on_x_non_par: bool,
}

impl WarptileEngine {
    /// Evaluates a single proband (singleton or trio) across `.wtl` Super-Tiles using Axis-3
    /// internal cohort AF/AN filtering, clinical annotations (`AlleleAnnotationTable` / VEP),
    /// phased compound-het / de novo / ROH / UPD evaluation, and Phenopacket/HPO gene ranking.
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
        let proband_karyotype = self.subject_karyotype(request.proband)?;
        let is_male = matches!(proband_karyotype, SexKaryotype::XY | SexKaryotype::XYY);

        let ctx = self.query_context();
        let windows = self.gwas_windows(request.region);
        let mut scanned = 0_u64;
        let mut filtered_internal = 0_u64;
        let mut raw_hits: Vec<RawHit> = Vec::new();
        let max_af = params.max_internal_af.max(params.max_dominant_af);

        map_in_order(
            &windows,
            |&window| {
                self.leaving_tile_cache(window, || {
                    scan_diagnose_window(
                        ctx,
                        &index,
                        window,
                        request.region,
                        p_idx,
                        f_idx,
                        m_idx,
                        max_af,
                        params.min_internal_an,
                    )
                })
            },
            |(w_scanned, w_filtered, hits)| {
                scanned = scanned.saturating_add(w_scanned);
                filtered_internal = filtered_internal.saturating_add(w_filtered);
                raw_hits.extend(hits);
                Ok::<(), CoreError>(())
            },
        )?;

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
            let froh = roh_report.f_roh(auto_len, None);
            let segs: Vec<_> = roh_report.calls.into_iter().flat_map(|(_, s)| s).collect();
            (segs, froh)
        } else {
            (Vec::new(), 0.0)
        };

        let (upd_segments, pedigree_sanity) = if let (Some(father), Some(mother)) =
            (request.father, request.mother)
            && params.evaluate_upd
        {
            let trio = Trio {
                child: request.proband,
                father,
                mother,
            };
            let plan = TrioPlan::new(self, vec![trio])?;
            let upd = self.uniparental_disomy(&plan, None, &params.upd_params)?;
            let sanity = upd.trios.first().map(|t| {
                let rate = if t.sites > 0 {
                    u64_to_f64(t.impossible) / u64_to_f64(t.sites)
                } else {
                    0.0
                };
                PedigreeSanity {
                    sites_checked: t.sites,
                    mendelian_errors: t.impossible,
                    mendelian_error_rate: rate,
                    doubtful_parents: t.contigs > 2 || t.impossible.saturating_mul(20) > t.sites,
                }
            });
            (upd.segments, sanity)
        } else {
            (Vec::new(), None)
        };

        let comp_het_info = resolve_compound_hets(self, request, params, &raw_hits)?;

        let mut candidates = Vec::new();
        for (idx, hit) in raw_hits.iter().enumerate() {
            let ann = request.annotations.get(&hit.uid);
            let scores = ann.map(|a| a.scores.clone()).unwrap_or_default();
            let consequences = ann.map_or_else(Default::default, |a| a.consequences);
            if scores.gnomad_af.is_some_and(|af| af > params.max_gnomad_af) {
                continue;
            }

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

            let is_de_novo = is_de_novo_hit(hit, is_male);
            let (inheritance, partner_pos) = if is_de_novo {
                if hit.bg_af > params.max_dominant_af || hit.bg_hom > 0 {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                (InheritanceClass::DeNovo, None)
            } else if hit.proband_copies >= 2 {
                if hit.bg_hom > params.max_internal_hom || hit.bg_af > params.max_internal_af {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                if in_upd_seg.is_some_and(|u| u.kind == UpdKind::Isodisomy) {
                    (InheritanceClass::HomozygousInUpd, None)
                } else if in_roh {
                    (InheritanceClass::HomozygousInRoh, None)
                } else {
                    (InheritanceClass::HomozygousRecessive, None)
                }
            } else if hit.on_x_non_par && is_male {
                if hit.bg_af > params.max_internal_af {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                (InheritanceClass::HemizygousXL, None)
            } else if let Some(&(ch_class, partner)) = comp_het_info.get(&idx) {
                if ch_class == InheritanceClass::CompoundHetCis && !params.include_cis {
                    continue;
                }
                if hit.bg_hom > params.max_internal_hom {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                (ch_class, Some(partner))
            } else {
                if hit.bg_af > params.max_dominant_af || hit.bg_hom > 0 {
                    filtered_internal = filtered_internal.saturating_add(1);
                    continue;
                }
                (InheritanceClass::AutosomalDominant, None)
            };

            let gene_symbol = scores
                .gene_symbol
                .clone()
                .filter(|g| !g.is_empty())
                .unwrap_or_else(|| ".".to_owned());
            let (hpo_score, matched_hpo) =
                if let (Some(prio), Some(pheno)) = (request.hpo, request.phenotype) {
                    let m = prio.score_gene(&gene_symbol, pheno);
                    (m.score, m.matched_terms)
                } else {
                    (0.0, Vec::new())
                };

            let diagnostic_score = score_candidate(
                inheritance,
                &scores,
                consequences,
                hit.internal_ac,
                hit.internal_af,
                hpo_score,
            );

            candidates.push(DiagnoseCandidate {
                rank: 0,
                contig: hit.contig,
                pos_0based: hit.pos,
                allele_uid: hit.uid,
                gene_symbol,
                inheritance,
                proband_copies: hit.proband_copies,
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

fn resolve_compound_hets(
    engine: &WarptileEngine,
    request: &DiagnoseRequest<'_>,
    params: &DiagnoseParams,
    raw_hits: &[RawHit],
) -> Result<BTreeMap<usize, (InheritanceClass, u32)>, CoreError> {
    let mut by_gene: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (idx, hit) in raw_hits.iter().enumerate() {
        if hit.proband_copies != 1 || hit.bg_af > params.max_internal_af {
            continue;
        }
        if let Some(ann) = request.annotations.get(&hit.uid)
            && let Some(gene) = ann
                .scores
                .gene_symbol
                .as_deref()
                .filter(|g| !g.is_empty() && *g != ".")
        {
            by_gene.entry(gene.to_owned()).or_default().push(idx);
        }
    }

    let mut phase_by_uid: AlleleUidHashMap<Option<bool>> = AlleleUidHashMap::default();
    let mut phase_windows: BTreeMap<WindowId, BTreeSet<AlleleUid>> = BTreeMap::new();
    for indices in by_gene.values().filter(|v| v.len() >= 2) {
        for &idx in indices {
            if let Some(hit) = raw_hits.get(idx) {
                phase_windows.entry(hit.window).or_default().insert(hit.uid);
            }
        }
    }
    if !phase_windows.is_empty() {
        let mut persons = BTreeSet::new();
        persons.insert(request.proband);
        let req = CarrierRequest {
            persons: Some(persons),
            parents: BTreeSet::new(),
            min_gq: 0,
        };
        for (window, alleles) in &phase_windows {
            for entry in engine.allele_carriers(*window, alleles, &req)? {
                if let Some(c) = entry
                    .carriers
                    .iter()
                    .find(|c| c.subject == request.proband && c.copies == CarriedCopies::One)
                {
                    phase_by_uid.insert(entry.allele_uid, c.first);
                }
            }
        }
    }

    let mut info: BTreeMap<usize, (InheritanceClass, u32)> = BTreeMap::new();
    for indices in by_gene.values().filter(|v| v.len() >= 2) {
        for &i in indices {
            let Some(a) = raw_hits.get(i) else { continue };
            let mut best: Option<(InheritanceClass, u32)> = None;
            for &j in indices {
                if i == j {
                    continue;
                }
                let Some(b) = raw_hits.get(j) else { continue };
                let pair_class = classify_compound_pair(
                    a,
                    b,
                    phase_by_uid.get(&a.uid).copied().flatten(),
                    phase_by_uid.get(&b.uid).copied().flatten(),
                );
                if best.is_none_or(|(prev, _)| pair_class < prev) {
                    best = Some((pair_class, b.pos));
                }
            }
            if let Some(pair) = best {
                info.insert(i, pair);
            }
        }
    }
    Ok(info)
}

#[expect(
    clippy::too_many_arguments,
    reason = "window scan carries index slots and thresholds"
)]
fn scan_diagnose_window(
    ctx: crate::query::QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    region: GwasRegion,
    p_idx: u32,
    f_idx: Option<u32>,
    m_idx: Option<u32>,
    max_af: f64,
    min_an: u64,
) -> Result<(u64, u64, Vec<RawHit>), CoreError> {
    let req = RegionRequest {
        contig: window.contig,
        range: region.range(),
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: None,
        alleles: None,
    };
    let is_x = ctx.manifest.contig_kind(window.contig) == ContigPloidyKind::ChrX;
    let mut scanned = 0_u64;
    let mut filtered = 0_u64;
    let mut hits = Vec::new();
    for_each_site(ctx, index, window, &req, |site| {
        let Some(uid) = site.uid else {
            return Ok(());
        };
        let Some(p_copies) = subject_copies(site, p_idx) else {
            return Ok(());
        };
        if p_copies == 0 {
            return Ok(());
        }
        scanned = scanned.saturating_add(1);
        let father_copies = f_idx.and_then(|idx| subject_copies(site, idx));
        let mother_copies = m_idx.and_then(|idx| subject_copies(site, idx));
        let called_an = site.an.saturating_sub(site.star_ac);
        let internal_af = if called_an > 0 {
            u64_to_f64(site.ac) / u64_to_f64(called_an)
        } else {
            0.0
        };
        let fam_ac = u64::from(p_copies)
            .saturating_add(u64::from(father_copies.unwrap_or(0)))
            .saturating_add(u64::from(mother_copies.unwrap_or(0)));
        let fam_called = 1_u64
            .saturating_add(u64::from(father_copies.is_some()))
            .saturating_add(u64::from(mother_copies.is_some()));
        let other_alt = site.ac.saturating_sub(fam_ac);
        let other_called = called_an.saturating_sub(fam_called.saturating_mul(2));
        let bg_af = if other_called > 0 {
            u64_to_f64(other_alt) / u64_to_f64(other_called)
        } else {
            0.0
        };
        if called_an < min_an || bg_af > max_af {
            filtered = filtered.saturating_add(1);
            return Ok(());
        }
        let internal_hom = site.ac.saturating_sub(site.with_copies);
        let fam_hom = u64::from(p_copies >= 2)
            .saturating_add(u64::from(father_copies == Some(2)))
            .saturating_add(u64::from(mother_copies == Some(2)));
        let bg_hom = internal_hom.saturating_sub(fam_hom);
        hits.push(RawHit {
            window,
            contig: window.contig,
            pos: site.pos,
            uid,
            proband_copies: p_copies,
            father_copies,
            mother_copies,
            internal_ac: site.ac,
            internal_an: called_an,
            internal_af,
            internal_hom,
            bg_af,
            bg_hom,
            on_x_non_par: is_x && !ctx.in_par(window.contig, site.pos),
        });
        Ok(())
    })?;
    Ok((scanned, filtered, hits))
}

fn subject_copies(site: &SiteGenotypes, target: u32) -> Option<u8> {
    if site.missing.binary_search(&target).is_ok()
        || site.absent.binary_search(&target).is_ok()
        || site.star.binary_search(&target).is_ok()
    {
        return None;
    }
    if let Some(&(_, copies)) = site.carriers.iter().find(|(s, _)| *s == target) {
        return Some(copies);
    }
    for (plane, copies) in site.planes.iter().zip([1_u8, 2_u8]) {
        if numbers(plane).any(|s| s == target) {
            return Some(copies);
        }
    }
    Some(0)
}

const fn is_de_novo_hit(hit: &RawHit, is_male: bool) -> bool {
    if hit.on_x_non_par && is_male {
        matches!(hit.mother_copies, Some(0))
    } else {
        matches!((hit.father_copies, hit.mother_copies), (Some(0), Some(0)))
    }
}

fn classify_compound_pair(
    a: &RawHit,
    b: &RawHit,
    phase_a: Option<bool>,
    phase_b: Option<bool>,
) -> InheritanceClass {
    let origin = |h: &RawHit| -> Option<bool> {
        match (h.father_copies, h.mother_copies) {
            (Some(f), Some(0)) if f > 0 => Some(true),
            (Some(0), Some(m)) if m > 0 => Some(false),
            _ => None,
        }
    };
    if let (Some(oa), Some(ob)) = (origin(a), origin(b)) {
        return if oa == ob {
            InheritanceClass::CompoundHetCis
        } else {
            InheritanceClass::CompoundHetTrans
        };
    }
    if a.contig == b.contig
        && let (Some(pa), Some(pb)) = (phase_a, phase_b)
    {
        return if pa == pb {
            InheritanceClass::CompoundHetCis
        } else {
            InheritanceClass::CompoundHetTrans
        };
    }
    InheritanceClass::CompoundHetPossible
}
