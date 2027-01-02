//! Annotation loading (`.wtl.ann`, `.wann` `AnnotationLayer`, `--scores-tsv`), capsule phase-set
//! resolution (`PhaseSource`), and TSV formatting for `warptile diagnose`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use warptile_analytics::{DiagnoseAlleleAnnotation, ProbandPhaseMap};
use warptile_catalog::{CarriedCopies, CarrierRequest, WarptileEngine};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, ConsequenceClass, ConsequenceSet, ContigId, CoreError,
    GlobalSubjectId, WindowId,
};
use warptile_stripe::annotation::{ClinVarSignificance, ClinicalScores};

use crate::annotation_layer::{AnnotationLayer, Impact, LayerHeader, LayerWindow};
use crate::cmd_tr::open_buf_reader;
use crate::compound_phase::PhaseSource;
use crate::store_meta::StoreMeta;

pub(super) fn read_all_stream(path: &Path) -> Result<String, CoreError> {
    let mut reader = open_buf_reader(path)?;
    let mut out = String::new();
    reader
        .read_to_string(&mut out)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    Ok(out)
}

pub(super) fn load_wtl_annotations(
    meta: &StoreMeta,
    windows: &[WindowId],
) -> Result<AlleleUidHashMap<DiagnoseAlleleAnnotation>, CoreError> {
    let mut out = AlleleUidHashMap::default();
    for &window in windows {
        let table = meta.load_annotation_table(window)?;
        if table.is_empty() {
            continue;
        }
        for row_idx in 0..table.len() {
            let Ok(row) = u32::try_from(row_idx) else {
                break;
            };
            let Some(uid) = table.allele_uid(row) else {
                continue;
            };
            let consequences = table.consequences(row).unwrap_or_default();
            let scores = table.clinical_scores(row);
            let gene_symbols = scores
                .gene_symbol
                .as_deref()
                .map(|g| {
                    g.split([',', ';'])
                        .map(str::trim)
                        .filter(|s| !s.is_empty() && *s != ".")
                        .map(ToOwned::to_owned)
                        .collect()
                })
                .unwrap_or_default();
            out.insert(
                uid,
                DiagnoseAlleleAnnotation {
                    consequences,
                    scores,
                    gene_symbols,
                },
            );
        }
    }
    Ok(out)
}

pub(super) fn merge_wann_annotations(
    layer: &mut AnnotationLayer,
    windows: &[WindowId],
    out: &mut AlleleUidHashMap<DiagnoseAlleleAnnotation>,
) -> Result<(), CoreError> {
    let wanted: BTreeSet<WindowId> = windows.iter().copied().collect();
    if wanted.is_empty() {
        return Ok(());
    }
    let loaded = layer.load_where(|w| wanted.contains(&w))?;
    let header = &layer.header;
    if find_gnomad_af_indices(header.variant_fields()).is_empty() {
        tracing::warn!(
            "warptile diagnose: the annotation has no known gnomAD frequency (such as gnomADe_AF or \
             AF_grpmax_joint), so --max-gnomad-af does not apply to it"
        );
    }
    for (_, win) in &loaded {
        merge_wann_window(header, win, out)?;
    }
    Ok(())
}

#[expect(
    clippy::too_many_lines,
    reason = "merges genes, impacts, numeric scores, and ClinVar stars from one .wann window"
)]
fn merge_wann_window(
    header: &LayerHeader,
    win: &LayerWindow,
    out: &mut AlleleUidHashMap<DiagnoseAlleleAnnotation>,
) -> Result<(), CoreError> {
    let alleles = win.sites.alleles()?;
    let var_fields = header.variant_fields();
    let var_texts = header.variant_text_fields();
    let am_idx = find_alphamissense_idx(var_fields);
    let sai_indices = find_spliceai_ds_indices(var_fields);
    let cadd_idx = find_cadd_idx(var_fields);
    let gnomad_indices = find_gnomad_af_indices(var_fields);
    let clnsig_idx = var_texts.iter().position(|f| {
        let low = f.name.to_ascii_lowercase();
        !low.contains("conf")
            && (low == "clnsig"
                || low == "clin_sig"
                || low == "clinvar"
                || low == "clinvar_clnsig"
                || low.ends_with("_clnsig")
                || low.ends_with("_clin_sig"))
    });
    let revstat_text_idx = var_texts.iter().position(|f| {
        let low = f.name.to_ascii_lowercase();
        low.contains("clnrevstat") || low.contains("clinvar_review") || low == "clinvar_stars"
    });
    let revstat_num_idx = var_fields.iter().position(|f| {
        let low = f.to_ascii_lowercase();
        low == "clinvar_stars" || low == "clinvar_review_stars"
    });

    for (row_idx, &allele_uid) in alleles.iter().enumerate() {
        let mut genes = Vec::new();
        let mut classes = Vec::new();
        let mut n_genes = 0_usize;
        if let Some(Some(entries)) = win.rows.get(row_idx) {
            n_genes = entries.len();
            for ge in entries {
                if let Some(g) = header
                    .genes
                    .get(usize::try_from(ge.gene).unwrap_or(usize::MAX))
                    && !g.symbol.is_empty()
                    && !genes
                        .iter()
                        .any(|x: &String| x.eq_ignore_ascii_case(&g.symbol))
                {
                    genes.push(g.symbol.clone());
                }
                if let Some(eff) = header
                    .effects
                    .get(usize::try_from(ge.effect).unwrap_or(usize::MAX))
                {
                    let parsed = parse_consequence_list(&eff.terms);
                    classes.extend(parsed.iter());
                    let is_amplification = eff
                        .terms
                        .split([',', '&', '|'])
                        .any(|t| t.trim().eq_ignore_ascii_case("transcript_amplification"));
                    // H4: Never map generic LOW/MODIFIER impacts to Synonymous/Intronic so
                    // splice_donor_5th_base/polypyrimidine/UTR variants stay eligible for comp-het.
                    // Whole-gene `<DUP>` (`transcript_amplification`, VEP IMPACT=HIGH) is NOT LoF.
                    match eff.impact {
                        Impact::High if is_amplification => {
                            classes.push(ConsequenceClass::Structural);
                        }
                        Impact::High => classes.push(ConsequenceClass::LossOfFunction),
                        Impact::Moderate => classes.push(ConsequenceClass::Missense),
                        Impact::Low | Impact::Modifier | Impact::Unknown => {}
                    }
                }
            }
        }
        let num = |col_idx: Option<usize>| -> Option<f32> {
            let ci = col_idx?;
            let v = win.numbers.get(ci)?.get(row_idx, None);
            v.is_finite().then_some(v)
        };
        let spliceai_ds_max = sai_indices
            .iter()
            .filter_map(|&ci| num(Some(ci)))
            .reduce(f32::max);
        let gnomad_af = gnomad_indices
            .iter()
            .filter_map(|&ci| num(Some(ci)).map(f64::from))
            .reduce(f64::max);
        let clnsig = clnsig_idx.and_then(|ci| {
            let cell = win.text.cell(&header.text_fields, ci, row_idx, 0..n_genes);
            parse_clnsig_cell(&cell)
        });
        let clinvar_review_stars = revstat_num_idx
            .and_then(|ci| num(Some(ci)))
            .and_then(|v| {
                let r = v.round();
                #[expect(
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss,
                    reason = "clamped within 0..=4"
                )]
                (0.0..=4.0).contains(&r).then_some(r as u8)
            })
            .or_else(|| {
                revstat_text_idx.and_then(|ci| {
                    let cell = win.text.cell(&header.text_fields, ci, row_idx, 0..n_genes);
                    parse_clnrevstat_cell(&cell)
                })
            });
        let scores = ClinicalScores {
            gene_symbol: (!genes.is_empty()).then(|| genes.join(",")),
            alpha_missense: num(am_idx),
            spliceai_ds_max,
            cadd_v17_phred: num(cadd_idx),
            clinvar_clnsig: clnsig,
            clinvar_review_stars,
            gnomad_af,
        };
        let ann = DiagnoseAlleleAnnotation {
            consequences: ConsequenceSet::of(&classes),
            scores,
            gene_symbols: genes,
        };
        merge_annotation_entry(out, allele_uid, ann);
    }
    Ok(())
}

fn find_alphamissense_idx(fields: &[String]) -> Option<usize> {
    fields.iter().position(|f| {
        let low = f.to_ascii_lowercase();
        (low == "alphamissense"
            || low == "am_pathogenicity"
            || low.ends_with("_am_pathogenicity")
            || (low.contains("alphamissense")
                && !low.contains("class")
                && !low.contains("rank")
                && !low.contains("pred")))
            && !low.ends_with("_class")
    })
}

/// Matches `SpliceAI` delta-score (`DS`) columns across AG/AL/DG/DL, excluding delta-position (`DP`).
fn find_spliceai_ds_indices(fields: &[String]) -> Vec<usize> {
    fields
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            let low = f.to_ascii_lowercase();
            let is_ds = low == "spliceai"
                || low == "spliceai_ds_max"
                || low == "spliceai_max_ds"
                || (low.contains("spliceai")
                    && !low.contains("_dp_")
                    && !low.ends_with("_dp")
                    && (low.contains("_ds_") || low.ends_with("_ds") || low.contains("ds_max")));
            is_ds.then_some(i)
        })
        .collect()
}

fn find_cadd_idx(fields: &[String]) -> Option<usize> {
    fields.iter().position(|f| {
        let low = f.to_ascii_lowercase();
        low == "cadd"
            || low == "cadd_phred"
            || low == "cadd_v17"
            || low == "cadd_v17_phred"
            || low.ends_with("_cadd_phred")
    })
}

/// Matches ALL global `gnomAD*_AF` / `AF_grpmax` columns (excluding `_AC`/`_AN`/`nhomalt`/`_hom`),
/// also by their names in the `INFO` of the joint `gnomAD` 4.1 files, such as `AF_grpmax_joint`.
fn find_gnomad_af_indices(fields: &[String]) -> Vec<usize> {
    fields
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            let low = f.to_ascii_lowercase();
            let ok = !low.contains("_ac")
                && !low.contains("_an")
                && !low.contains("nhomalt")
                && !low.contains("_hom")
                && (low.starts_with("af_grpmax")
                    || matches!(low.as_str(), "af_exomes" | "af_genomes" | "af_joint")
                    || low.ends_with("_af_grpmax")
                    || (low.contains("gnomad")
                        && (low.ends_with("_af")
                            || low.contains("_af_popmax")
                            || low.contains("_af_grpmax")
                            || low.ends_with("_af_joint"))));
            ok.then_some(i)
        })
        .collect()
}

fn parse_clnsig_cell(cell: &str) -> Option<ClinVarSignificance> {
    let mut best: Option<ClinVarSignificance> = None;
    let (mut has_plp, mut has_blb) = (false, false);
    for part in cell.split([';', ',']) {
        let tok = part.trim();
        if tok.is_empty() || tok == "NA" || tok == "." {
            continue;
        }
        let Some(sig) = ClinVarSignificance::from_clnsig_str(tok) else {
            continue;
        };
        has_plp |= sig.is_pathogenic_or_likely();
        has_blb |= sig.is_benign_or_likely();
        best = Some(match (best, sig) {
            (Some(ClinVarSignificance::Conflicting), _) | (_, ClinVarSignificance::Conflicting) => {
                ClinVarSignificance::Conflicting
            }
            (Some(ClinVarSignificance::Pathogenic), _) | (_, ClinVarSignificance::Pathogenic) => {
                ClinVarSignificance::Pathogenic
            }
            (Some(ClinVarSignificance::LikelyPathogenic), _)
            | (_, ClinVarSignificance::LikelyPathogenic) => ClinVarSignificance::LikelyPathogenic,
            (Some(ClinVarSignificance::Uncertain), _) | (_, ClinVarSignificance::Uncertain) => {
                ClinVarSignificance::Uncertain
            }
            (Some(ClinVarSignificance::LikelyBenign), _)
            | (_, ClinVarSignificance::LikelyBenign) => ClinVarSignificance::LikelyBenign,
            (Some(ClinVarSignificance::Benign), _) | (_, ClinVarSignificance::Benign) => {
                ClinVarSignificance::Benign
            }
            (_, other) => other,
        });
    }
    if has_plp && has_blb {
        Some(ClinVarSignificance::Conflicting)
    } else {
        best
    }
}

fn parse_clnrevstat_cell(cell: &str) -> Option<u8> {
    cell.split(';')
        .filter(|s| !matches!(s.trim(), "" | "NA" | "."))
        .filter_map(parse_clnrevstat_stars)
        .max()
}

fn parse_clnrevstat_stars(raw: &str) -> Option<u8> {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "." {
        return None;
    }
    if let Ok(n) = trimmed.parse::<u8>() {
        return Some(n.min(4));
    }
    let low = trimmed.to_ascii_lowercase().replace('_', " ");
    if low.contains("no assertion") || low.contains("no classification") {
        Some(0)
    } else if low.contains("practice guideline") {
        Some(4)
    } else if low.contains("reviewed by expert panel") {
        Some(3)
    } else if low.contains("multiple submitters") && low.contains("no conflicts") {
        Some(2)
    } else if low.contains("criteria provided") {
        Some(1)
    } else {
        None
    }
}

pub(super) fn merge_annotation_entry(
    out: &mut AlleleUidHashMap<DiagnoseAlleleAnnotation>,
    uid: AlleleUid,
    incoming: DiagnoseAlleleAnnotation,
) {
    if let Some(existing) = out.get_mut(&uid) {
        existing.consequences = existing.consequences.union(incoming.consequences);
        for g in incoming.all_genes() {
            if !existing
                .gene_symbols
                .iter()
                .any(|x| x.eq_ignore_ascii_case(&g))
            {
                existing.gene_symbols.push(g);
            }
        }
        if !existing.gene_symbols.is_empty() {
            existing.scores.gene_symbol = Some(existing.gene_symbols.join(","));
        }
        if incoming.scores.alpha_missense.is_some() {
            existing.scores.alpha_missense = incoming.scores.alpha_missense;
        }
        if incoming.scores.spliceai_ds_max.is_some() {
            existing.scores.spliceai_ds_max = incoming.scores.spliceai_ds_max;
        }
        if incoming.scores.cadd_v17_phred.is_some() {
            existing.scores.cadd_v17_phred = incoming.scores.cadd_v17_phred;
        }
        if incoming.scores.clinvar_clnsig.is_some() {
            // M3: Replace (clinvar_clnsig, clinvar_review_stars) atomically as a pair.
            existing.scores.clinvar_clnsig = incoming.scores.clinvar_clnsig;
            existing.scores.clinvar_review_stars = incoming.scores.clinvar_review_stars;
        } else if incoming.scores.clinvar_review_stars.is_some() {
            existing.scores.clinvar_review_stars = incoming.scores.clinvar_review_stars;
        }
        if incoming.scores.gnomad_af.is_some() {
            existing.scores.gnomad_af = incoming.scores.gnomad_af;
        }
    } else {
        out.insert(uid, incoming);
    }
}

/// Resolves capsule-verified phase sets (`PhaseSource`) for proband heterozygous alleles in
/// annotated genes so different phase sets (`PS=100` vs `PS=9000`) are never falsely compared.
pub(super) fn resolve_proband_phase_sets(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    proband: GlobalSubjectId,
    windows: &[WindowId],
    annotations: &AlleleUidHashMap<DiagnoseAlleleAnnotation>,
) -> Result<ProbandPhaseMap, CoreError> {
    let wanted_windows: BTreeSet<WindowId> = windows.iter().copied().collect();
    let mut by_window: BTreeMap<WindowId, BTreeSet<AlleleUid>> = BTreeMap::new();
    for (uid, ann) in annotations {
        let has_gene = !ann.gene_symbols.is_empty()
            || ann
                .scores
                .gene_symbol
                .as_deref()
                .is_some_and(|g| !g.trim().is_empty() && g.trim() != ".");
        if !has_gene {
            continue;
        }
        if let Some(win) = warptile_analytics::allele_window(uid)
            && wanted_windows.contains(&win)
        {
            by_window.entry(win).or_default().insert(*uid);
        }
    }
    let mut by_contig: BTreeMap<ContigId, Vec<(WindowId, BTreeSet<AlleleUid>)>> = BTreeMap::new();
    for (win, alleles) in by_window {
        by_contig
            .entry(win.contig)
            .or_default()
            .push((win, alleles));
    }
    let mut phase_map = ProbandPhaseMap::default();
    if by_contig.is_empty() {
        return Ok(phase_map);
    }
    let mut persons = BTreeSet::new();
    persons.insert(proband);
    let mut source = PhaseSource::new(engine, meta, Some(&persons));
    let req = CarrierRequest {
        persons: Some(persons),
        parents: BTreeSet::new(),
        min_gq: 0,
    };

    let contigs: Vec<ContigId> = by_contig.keys().copied().collect();
    for (ci, &contig) in contigs.iter().enumerate() {
        source.enter(
            contig,
            contigs.get(ci..).unwrap_or_default().iter().flat_map(|c| {
                by_contig
                    .get(c)
                    .into_iter()
                    .flatten()
                    .map(|(_, set)| (*c, set.iter()))
            }),
        );
        let Some(win_sets) = by_contig.get(&contig) else {
            continue;
        };
        let mut het_carriers = Vec::new();
        let mut min_pos = u32::MAX;
        let mut max_pos = 0_u32;
        for (win, alleles) in win_sets {
            for entry in engine.allele_carriers(*win, alleles, &req)? {
                if let Some(c) = entry
                    .carriers
                    .iter()
                    .find(|c| c.subject == proband && c.copies == CarriedCopies::One)
                    .copied()
                {
                    if let Some((_, pos, _)) =
                        warptile_catalog::allele_linear_locus(&entry.allele_uid)
                    {
                        min_pos = min_pos.min(pos);
                        max_pos = max_pos.max(pos);
                    }
                    het_carriers.push((entry.allele_uid, c));
                }
            }
        }
        if het_carriers.len() < 2 {
            continue;
        }
        let span = (min_pos, max_pos);
        let mut missing_caps = BTreeSet::new();
        for (_, carrier) in &het_carriers {
            if let Some(cs) = source.missing_for_phase(carrier, span) {
                missing_caps.insert(cs);
            }
        }
        if !missing_caps.is_empty() {
            source.read(&missing_caps, span)?;
        }
        for (uid, carrier) in &het_carriers {
            if let Some(ps) = source.phase(carrier, uid) {
                phase_map.insert(*uid, ps);
            }
        }
    }
    Ok(phase_map)
}

#[expect(
    clippy::too_many_lines,
    reason = "parses TSV scores, resolves allele UIDs, and optionally persists .wtl.ann tables"
)]
#[path = "cmd_diagnose_scores.rs"]
mod scores;
pub(super) use scores::load_scores_tsv;
use scores::parse_consequence_list;

#[cfg(test)]
mod tests {
    use super::find_gnomad_af_indices;

    #[test]
    fn frequencies_of_gnomad_files_and_vep_are_found() {
        let found = |name: &str| !find_gnomad_af_indices(&[name.to_owned()]).is_empty();
        for name in [
            "AF_grpmax",
            "AF_grpmax_joint",
            "AF_grpmax_exomes",
            "AF_joint",
            "AF_genomes",
            "gnomADe_AF",
            "gnomADj_AF_grpmax_joint",
        ] {
            assert!(found(name), "{name}");
        }
        for name in [
            "AF",
            "AC_grpmax_joint",
            "AN_joint",
            "nhomalt_grpmax_joint",
            "CADD_PHRED",
        ] {
            assert!(!found(name), "{name}");
        }
    }
}
