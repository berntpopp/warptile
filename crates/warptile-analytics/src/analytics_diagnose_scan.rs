//! Window scanning, spanning-deletion/ploidy call extraction, whole-parent `de novo` verification,
//! and phase-set-aware compound-het resolution for [`crate::AnalyticsEngine::diagnose_proband`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::bits::numbers;
use warptile_core::{
    AlleleUid, AlleleUidHashMap, AlleleUidHashSet, ConsequenceClass, ContigId, ContigPloidyKind,
    CoreError, GlobalSubjectId, PrecedenceOrder, SexKaryotype, VariantClass, WindowId,
    expected_ploidy,
};

use super::{DiagnoseAlleleAnnotation, DiagnoseParams, DiagnoseRequest, InheritanceClass};
use crate::analytics::u64_to_f64;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::query_people::{Wanted, calls_of_people};
use warptile_catalog::query_window::RegionRequest;

#[derive(Debug, Clone)]
pub(super) struct RawHit {
    pub window: WindowId,
    pub contig: ContigId,
    pub contig_kind: ContigPloidyKind,
    pub pos: u32,
    pub uid: AlleleUid,
    pub proband_copies: u8,
    pub proband_has_star: bool,
    pub proband_expected_ploidy: u8,
    pub father_copies: Option<u8>,
    pub mother_copies: Option<u8>,
    pub internal_ac: u64,
    pub internal_an: u64,
    pub internal_af: f64,
    pub internal_hom: u64,
    pub bg_ac: u64,
    pub bg_an: u64,
    pub bg_af: f64,
    pub bg_hom: u64,
    pub on_x_non_par: bool,
}

#[derive(Debug, Clone, Copy, Default)]
pub(super) struct MendelianTally {
    pub sites: u64,
    pub errors: u64,
}

#[derive(Clone, Copy)]
pub(super) struct FamilySlots {
    pub p_idx: u32,
    pub f_idx: Option<u32>,
    pub m_idx: Option<u32>,
    pub p_karyo: SexKaryotype,
    pub f_karyo: Option<SexKaryotype>,
    pub m_karyo: Option<SexKaryotype>,
}

#[derive(Clone, Copy)]
pub(super) struct SubjectCall {
    pub copies: u8,
    pub has_star: bool,
}

/// Extracts `(copies, has_star)` for `target`. Uses `.contains()` on potentially unsorted
/// cross-stripe `missing`/`absent`/`star` vectors and checks carriers BEFORE `star` so `ALT/*` is
/// preserved as biallelic and `0/*` parents report `0` copies.
pub(super) fn subject_call(site: &SiteGenotypes, target: u32) -> Option<SubjectCall> {
    if site.missing.contains(&target) || site.absent.contains(&target) {
        return None;
    }
    let has_star = site.star.contains(&target);
    if let Some(&(_, copies)) = site.carriers.iter().find(|(s, _)| *s == target) {
        return Some(SubjectCall { copies, has_star });
    }
    for (plane, copies) in site.planes.iter().zip([1_u8, 2_u8]) {
        if numbers(plane).any(|s| s == target) {
            return Some(SubjectCall { copies, has_star });
        }
    }
    Some(SubjectCall {
        copies: 0,
        has_star,
    })
}

/// Returns `true` when `uid` should be evaluated under `VariantClass::StructuralVariant`
/// precedence (explicit SV set, `ConsequenceClass::Structural` annotation, or linear `ref_len >= 50`).
fn is_structural_allele(
    uid: AlleleUid,
    annotations: &AlleleUidHashMap<DiagnoseAlleleAnnotation>,
    structural_alleles: Option<&AlleleUidHashSet>,
) -> bool {
    if structural_alleles.is_some_and(|s| s.contains(&uid)) {
        return true;
    }
    if annotations
        .get(&uid)
        .is_some_and(|a| a.consequences.contains(ConsequenceClass::Structural))
    {
        return true;
    }
    // Linear anchor sort key encodes tag=1 at [0] and big-endian ref_len at [8..12].
    if uid.anchor_sort_key.first() == Some(&1)
        && let Some(bytes) = uid.anchor_sort_key.get(8..12)
        && let Ok(arr) = <[u8; 4]>::try_from(bytes)
    {
        return u32::from_be_bytes(arr) >= 50;
    }
    false
}

#[expect(
    clippy::too_many_arguments,
    clippy::too_many_lines,
    reason = "window scan carries index slots, annotations for rescue, SV precedence, and thresholds"
)]
pub(super) fn scan_diagnose_window(
    ctx: warptile_catalog::query::QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    region: GwasRegion,
    annotations: &AlleleUidHashMap<DiagnoseAlleleAnnotation>,
    structural_alleles: Option<&AlleleUidHashSet>,
    fam: FamilySlots,
    max_af: f64,
    min_bg_ac: u64,
    min_an: u64,
) -> Result<(u64, u64, MendelianTally, Vec<RawHit>), CoreError> {
    let contig_kind = ctx.manifest.contig_kind(window.contig);
    let mut scanned = 0_u64;
    let mut filtered = 0_u64;
    let mut mend = MendelianTally::default();
    let mut hits = Vec::new();
    let mut sv_uids: BTreeSet<AlleleUid> = BTreeSet::new();

    let process_site = |site: &SiteGenotypes,
                        record_mendelian: bool,
                        scanned: &mut u64,
                        filtered: &mut u64,
                        mend: &mut MendelianTally,
                        hits: &mut Vec<RawHit>| {
        let Some(uid) = site.uid else {
            return;
        };
        let Some(p_call) = subject_call(site, fam.p_idx) else {
            return;
        };
        let f_call = fam.f_idx.and_then(|idx| subject_call(site, idx));
        let m_call = fam.m_idx.and_then(|idx| subject_call(site, idx));

        if record_mendelian
            && contig_kind == ContigPloidyKind::Autosome
            && let (Some(fc), Some(mc)) = (f_call, m_call)
            && !p_call.has_star
            && !fc.has_star
            && !mc.has_star
            && !(p_call.copies == fc.copies && fc.copies == mc.copies && p_call.copies != 1)
        {
            mend.sites = mend.sites.saturating_add(1);
            let possible = match p_call.copies {
                0 => fc.copies < 2 && mc.copies < 2,
                1 => (fc.copies, mc.copies) != (0, 0) && (fc.copies, mc.copies) != (2, 2),
                _ => fc.copies > 0 && mc.copies > 0,
            };
            if !possible {
                mend.errors = mend.errors.saturating_add(1);
            }
        }

        if p_call.copies == 0 {
            return;
        }
        let in_par = ctx.in_par(window.contig, site.pos);
        let p_exp = expected_ploidy(fam.p_karyo, contig_kind, site.pos, &ctx.manifest.par);
        if p_exp == 0 {
            return;
        }

        *scanned = scanned.saturating_add(1);
        let called_an = site.an.saturating_sub(site.star_ac);
        let internal_af = if called_an > 0 {
            u64_to_f64(site.ac) / u64_to_f64(called_an)
        } else {
            0.0
        };
        let p_eff_ac = u64::from(p_call.copies.min(p_exp));
        let f_exp = fam.f_karyo.filter(|_| f_call.is_some()).map_or(0, |k| {
            expected_ploidy(k, contig_kind, site.pos, &ctx.manifest.par)
        });
        let m_exp = fam.m_karyo.filter(|_| m_call.is_some()).map_or(0, |k| {
            expected_ploidy(k, contig_kind, site.pos, &ctx.manifest.par)
        });
        let f_eff_ac = f_call.map_or(0, |c| u64::from(c.copies.min(f_exp)));
        let m_eff_ac = m_call.map_or(0, |c| u64::from(c.copies.min(m_exp)));
        let fam_alt = p_eff_ac.saturating_add(f_eff_ac).saturating_add(m_eff_ac);
        let fam_called = u64::from(p_exp)
            .saturating_add(u64::from(f_exp))
            .saturating_add(u64::from(m_exp));
        let other_alt = site.ac.saturating_sub(fam_alt);
        let other_called = called_an.saturating_sub(fam_called);
        let other_freq = if other_called > 0 {
            u64_to_f64(other_alt) / u64_to_f64(other_called)
        } else {
            0.0
        };
        let is_rescue = annotations
            .get(&uid)
            .is_some_and(DiagnoseAlleleAnnotation::is_clinvar_plp_rescue);
        if !is_rescue && (called_an < min_an || (other_alt >= min_bg_ac && other_freq > max_af)) {
            *filtered = filtered.saturating_add(1);
            return;
        }
        let internal_hom = site.ac.saturating_sub(site.with_copies);
        let fam_hom = u64::from(p_call.copies >= 2 && p_exp >= 2)
            .saturating_add(u64::from(
                f_call.is_some_and(|c| c.copies >= 2) && f_exp >= 2,
            ))
            .saturating_add(u64::from(
                m_call.is_some_and(|c| c.copies >= 2) && m_exp >= 2,
            ));
        let bg_hom = internal_hom.saturating_sub(fam_hom);
        hits.push(RawHit {
            window,
            contig: window.contig,
            contig_kind,
            pos: site.pos,
            uid,
            proband_copies: p_call.copies,
            proband_has_star: p_call.has_star,
            proband_expected_ploidy: p_exp,
            father_copies: f_call.map(|c| c.copies),
            mother_copies: m_call.map(|c| c.copies),
            internal_ac: site.ac,
            internal_an: called_an,
            internal_af,
            internal_hom,
            bg_ac: other_alt,
            bg_an: other_called,
            bg_af: other_freq,
            bg_hom,
            on_x_non_par: contig_kind == ContigPloidyKind::ChrX && !in_par,
        });
    };

    let linear_req = RegionRequest {
        contig: window.contig,
        range: region.range(),
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: None,
        alleles: None,
    };
    for_each_site(ctx, index, window, &linear_req, |site| {
        if let Some(uid) = site.uid
            && is_structural_allele(uid, annotations, structural_alleles)
        {
            sv_uids.insert(uid);
            return Ok(());
        }
        process_site(
            site,
            true,
            &mut scanned,
            &mut filtered,
            &mut mend,
            &mut hits,
        );
        Ok(())
    })?;

    if !sv_uids.is_empty() {
        let structural_req = RegionRequest {
            contig: window.contig,
            range: region.range(),
            order: PrecedenceOrder::default_for_class(VariantClass::StructuralVariant),
            only: None,
            alleles: Some(&sv_uids),
        };
        for_each_site(ctx, index, window, &structural_req, |site| {
            process_site(
                site,
                false,
                &mut scanned,
                &mut filtered,
                &mut mend,
                &mut hits,
            );
            Ok(())
        })?;
    }
    Ok((scanned, filtered, mend, hits))
}

/// Verifies putative de novo hits using `calls_of_people` so half-called parents (`0/.`) are
/// never treated as `0/0`.
pub(super) fn verify_de_novo_whole_parents(
    engine: &WarptileEngine,
    request: &DiagnoseRequest<'_>,
    raw_hits: &[RawHit],
    qualifying: &[usize],
) -> Result<BTreeSet<usize>, CoreError> {
    let mut by_window: BTreeMap<WindowId, Vec<(usize, Vec<GlobalSubjectId>)>> = BTreeMap::new();
    for &idx in qualifying {
        let Some(hit) = raw_hits.get(idx) else {
            continue;
        };
        let req_parents = required_de_novo_parents(hit, request.father, request.mother);
        if !req_parents.is_empty() {
            by_window
                .entry(hit.window)
                .or_default()
                .push((idx, req_parents));
        }
    }
    let mut verified = BTreeSet::new();
    if by_window.is_empty() {
        return Ok(verified);
    }
    let ctx = engine.query_context();
    for (window, entries) in by_window {
        let wanted: Vec<Wanted> = entries
            .iter()
            .filter_map(|(idx, parents)| {
                let hit = raw_hits.get(*idx)?;
                Some(Wanted {
                    pos: hit.pos,
                    uid: hit.uid,
                    persons: parents.clone(),
                })
            })
            .collect();
        let calls_per_allele = calls_of_people(ctx, window, &wanted)?;
        for ((idx, _), calls) in entries.iter().zip(calls_per_allele) {
            if calls.iter().all(|c| c.is_whole && c.copies.is_none()) {
                verified.insert(*idx);
            }
        }
    }
    Ok(verified)
}

fn required_de_novo_parents(
    hit: &RawHit,
    father: Option<GlobalSubjectId>,
    mother: Option<GlobalSubjectId>,
) -> Vec<GlobalSubjectId> {
    match hit.contig_kind {
        ContigPloidyKind::Mitochondrial => match (mother, hit.mother_copies) {
            (Some(m), Some(0)) => vec![m],
            _ => Vec::new(),
        },
        ContigPloidyKind::ChrY => match (father, hit.father_copies) {
            (Some(f), Some(0)) => vec![f],
            _ => Vec::new(),
        },
        ContigPloidyKind::ChrX if hit.on_x_non_par && hit.proband_expected_ploidy == 1 => {
            match (mother, hit.mother_copies) {
                (Some(m), Some(0)) => vec![m],
                _ => Vec::new(),
            }
        }
        _ => match (father, mother, hit.father_copies, hit.mother_copies) {
            (Some(f), Some(m), Some(0), Some(0)) => vec![f, m],
            _ => Vec::new(),
        },
    }
}

pub(super) fn resolve_compound_hets(
    request: &DiagnoseRequest<'_>,
    params: &DiagnoseParams,
    raw_hits: &[RawHit],
    qualifying: &[usize],
    trust_parents: bool,
) -> BTreeMap<usize, (InheritanceClass, u32)> {
    let mut by_gene: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for &idx in qualifying {
        let Some(hit) = raw_hits.get(idx) else {
            continue;
        };
        let is_diploid_het =
            hit.proband_copies == 1 && !hit.proband_has_star && hit.proband_expected_ploidy >= 2;
        if !is_diploid_het {
            continue;
        }
        let ann = request.annotations.get(&hit.uid);
        let rescue = ann.is_some_and(DiagnoseAlleleAnnotation::is_clinvar_plp_rescue);
        let fail_ar = (hit.bg_ac >= params.min_bg_ac_to_filter
            && hit.bg_af > params.max_internal_af)
            || hit.bg_hom > params.max_internal_hom;
        if fail_ar && !rescue {
            continue;
        }
        if let Some(ann) = ann {
            if is_low_impact_only(ann) {
                continue;
            }
            for gene in ann.all_genes() {
                by_gene.entry(gene).or_default().push(idx);
            }
        }
    }

    let mut info: BTreeMap<usize, (InheritanceClass, u32)> = BTreeMap::new();
    for indices in by_gene.values().filter(|v| v.len() >= 2) {
        for &i in indices {
            let Some(a) = raw_hits.get(i) else { continue };
            let mut best = info.get(&i).copied();
            for &j in indices {
                if i == j {
                    continue;
                }
                let Some(b) = raw_hits.get(j) else { continue };
                let pair_class = classify_compound_pair(
                    a,
                    b,
                    request.proband_phase.and_then(|m| m.get(&a.uid).copied()),
                    request.proband_phase.and_then(|m| m.get(&b.uid).copied()),
                    trust_parents,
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
    info
}

fn is_low_impact_only(ann: &DiagnoseAlleleAnnotation) -> bool {
    if ann.is_clinvar_plp_rescue()
        || ann.scores.spliceai_ds_max.is_some_and(|s| s >= 0.2)
        || ann.consequences.is_empty()
    {
        return false;
    }
    ann.consequences
        .iter()
        .all(|c| matches!(c, ConsequenceClass::Synonymous | ConsequenceClass::Intronic))
}

fn classify_compound_pair(
    a: &RawHit,
    b: &RawHit,
    phase_a: Option<((u8, Option<u32>), bool)>,
    phase_b: Option<((u8, Option<u32>), bool)>,
    trust_parents: bool,
) -> InheritanceClass {
    if trust_parents {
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
    }
    if a.contig == b.contig
        && let (Some((ps_a, first_a)), Some((ps_b, first_b))) = (phase_a, phase_b)
        && ps_a == ps_b
    {
        return if first_a == first_b {
            InheritanceClass::CompoundHetCis
        } else {
            InheritanceClass::CompoundHetTrans
        };
    }
    // M2: Only treat same-position distinct ALTs as inherently trans when parental/phase checks
    // did not prove cis (an SNV and indel sharing a normalized coordinate can reside in cis).
    if a.contig == b.contig && a.pos == b.pos && a.uid != b.uid {
        return InheritanceClass::CompoundHetTrans;
    }
    InheritanceClass::CompoundHetPossible
}
