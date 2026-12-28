//! Annotation loading (`.wtl.ann`, `.wann` `AnnotationLayer`, `--scores-tsv`), capsule phase-set
//! resolution (`PhaseSource`), and TSV formatting for `warptile diagnose`.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::BufRead as _;
use std::path::Path;

use warptile_catalog::{
    CarriedCopies, CarrierRequest, DiagnoseAlleleAnnotation, DiagnoseCandidate, ProbandPhaseMap,
    WarptileEngine,
};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, ConsequenceClass, ConsequenceSet, ContigId, CoreError,
    GlobalSubjectId, WindowId,
};
use warptile_stripe::annotation::{ClinVarSignificance, ClinicalScores};

use crate::analytics_input::find_named;
use crate::annotation_layer::{AnnotationLayer, Impact, LayerHeader, LayerWindow};
use crate::cmd_ld::for_each_name;
use crate::cmd_tr::open_buf_reader;
use crate::compound_phase::PhaseSource;
use crate::pca_loadings::by_window;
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
    for (_, win) in &loaded {
        merge_wann_window(header, win, out)?;
    }
    Ok(())
}

fn merge_wann_window(
    header: &LayerHeader,
    win: &LayerWindow,
    out: &mut AlleleUidHashMap<DiagnoseAlleleAnnotation>,
) -> Result<(), CoreError> {
    let alleles = win.sites.alleles()?;
    let am_idx = find_field_idx(&header.fields, &["alphamissense", "am_pathogenicity"]);
    let sai_idx = find_field_idx(&header.fields, &["spliceai", "spliceai_ds_max"]);
    let cadd_idx = find_field_idx(&header.fields, &["cadd", "cadd_phred"]);
    let gnomad_idx = find_field_idx(&header.fields, &["gnomad", "gnomad_af", "gnomade_af"]);
    let clnsig_idx = header.text_fields.iter().position(|f| {
        f.name.to_ascii_lowercase().contains("clnsig") || f.name.eq_ignore_ascii_case("clinvar")
    });

    for (row_idx, &allele_uid) in alleles.iter().enumerate() {
        let mut genes = Vec::new();
        let mut classes = Vec::new();
        if let Some(Some(entries)) = win.rows.get(row_idx) {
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
                    match eff.impact {
                        Impact::High => classes.push(ConsequenceClass::LossOfFunction),
                        Impact::Moderate => classes.push(ConsequenceClass::Missense),
                        Impact::Low => classes.push(ConsequenceClass::Synonymous),
                        Impact::Modifier => classes.push(ConsequenceClass::Intronic),
                        Impact::Unknown => {}
                    }
                    classes.extend(parse_consequence_list(&eff.terms).iter());
                }
            }
        }
        let num = |col_idx: Option<usize>| -> Option<f32> {
            let ci = col_idx?;
            let v = win.numbers.get(ci)?.get(row_idx, None);
            v.is_finite().then_some(v)
        };
        let clnsig = clnsig_idx.and_then(|ci| {
            let cell = win
                .text
                .cell(&header.text_fields, ci, row_idx, std::iter::empty());
            (cell != "NA")
                .then_some(cell)
                .and_then(|s| ClinVarSignificance::from_clnsig_str(&s))
        });
        let scores = ClinicalScores {
            gene_symbol: (!genes.is_empty()).then(|| genes.join(",")),
            alpha_missense: num(am_idx),
            spliceai_ds_max: num(sai_idx),
            cadd_v17_phred: num(cadd_idx),
            clinvar_clnsig: clnsig,
            clinvar_review_stars: clnsig.map(|_| 1),
            gnomad_af: num(gnomad_idx).map(f64::from),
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

fn find_field_idx(fields: &[String], needles: &[&str]) -> Option<usize> {
    fields.iter().position(|f| {
        let low = f.to_ascii_lowercase();
        needles.iter().any(|n| low == *n || low.contains(n))
    })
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
            existing.scores.clinvar_clnsig = incoming.scores.clinvar_clnsig;
        }
        if incoming.scores.clinvar_review_stars.is_some() {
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
    let mut by_contig: BTreeMap<ContigId, Vec<(WindowId, BTreeSet<AlleleUid>)>> = BTreeMap::new();
    for &win in windows {
        let alleles: BTreeSet<AlleleUid> = annotations
            .iter()
            .filter(|(uid, ann)| {
                !ann.all_genes().is_empty() && warptile_catalog::allele_window(uid) == Some(win)
            })
            .map(|(uid, _)| *uid)
            .collect();
        if !alleles.is_empty() {
            by_contig
                .entry(win.contig)
                .or_default()
                .push((win, alleles));
        }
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

pub(super) fn load_scores_tsv(
    path: &Path,
    meta: &mut StoreMeta,
    persist_wtl_ann: bool,
) -> Result<AlleleUidHashMap<DiagnoseAlleleAnnotation>, CoreError> {
    let mut reader = open_buf_reader(path)?;
    let mut buf = String::new();
    let mut named: Vec<[String; 4]> = Vec::new();
    let mut payloads: Vec<DiagnoseAlleleAnnotation> = Vec::new();
    loop {
        buf.clear();
        if reader
            .read_line(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?
            == 0
        {
            break;
        }
        let trimmed = buf.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols
            .first()
            .is_some_and(|c| c.eq_ignore_ascii_case("CHROM"))
            || cols.len() < 5
        {
            continue;
        }
        let get = |i: usize| {
            cols.get(i)
                .copied()
                .map(str::trim)
                .filter(|s| !s.is_empty() && *s != ".")
        };
        let chrom = cols.first().copied().unwrap_or_default().to_owned();
        let pos = cols.get(1).copied().unwrap_or_default().to_owned();
        let ref_b = cols.get(2).copied().unwrap_or_default().to_owned();
        let alt_b = cols.get(3).copied().unwrap_or_default().to_owned();
        let consequences = parse_consequence_list(get(5).unwrap_or_default());
        let gene_symbols: Vec<String> = get(4)
            .map(|g| {
                g.split([',', ';'])
                    .map(str::trim)
                    .filter(|s| !s.is_empty() && *s != ".")
                    .map(ToOwned::to_owned)
                    .collect()
            })
            .unwrap_or_default();
        let scores = ClinicalScores {
            gene_symbol: (!gene_symbols.is_empty()).then(|| gene_symbols.join(",")),
            alpha_missense: get(6)
                .and_then(|s| s.parse::<f32>().ok())
                .filter(|v| v.is_finite()),
            spliceai_ds_max: get(7)
                .and_then(|s| s.parse::<f32>().ok())
                .filter(|v| v.is_finite()),
            cadd_v17_phred: get(8)
                .and_then(|s| s.parse::<f32>().ok())
                .filter(|v| v.is_finite()),
            clinvar_clnsig: get(9).and_then(ClinVarSignificance::from_clnsig_str),
            clinvar_review_stars: get(10).and_then(|s| s.parse::<u8>().ok()),
            gnomad_af: get(11)
                .and_then(|s| s.parse::<f64>().ok())
                .filter(|v| v.is_finite()),
        };
        named.push([chrom, pos, ref_b, alt_b]);
        payloads.push(DiagnoseAlleleAnnotation {
            consequences,
            scores,
            gene_symbols,
        });
    }
    let refs: Vec<[&str; 4]> = named
        .iter()
        .map(|[c, p, r, a]| [c.as_str(), p.as_str(), r.as_str(), a.as_str()])
        .collect();
    let found = find_named(&refs, meta)?;
    let mut out = AlleleUidHashMap::default();
    for ((uid_opt, _), ann) in found.into_iter().zip(payloads) {
        if let Some(uid) = uid_opt {
            merge_annotation_entry(&mut out, uid, ann);
        }
    }
    if persist_wtl_ann {
        let mut by_win: BTreeMap<WindowId, Vec<(AlleleUid, DiagnoseAlleleAnnotation)>> =
            BTreeMap::new();
        for (&uid, ann) in &out {
            if let Some(win) = warptile_catalog::allele_window(&uid) {
                by_win.entry(win).or_default().push((uid, ann.clone()));
            }
        }
        for (window, entries) in by_win {
            let mut table = meta.load_annotation_table(window)?;
            for (uid, ann) in entries {
                let classes: Vec<ConsequenceClass> = ann.consequences.iter().collect();
                let row = table.insert_allele(uid, &classes)?;
                table.replace_consequences(row, &classes)?;
                table.set_clinical_scores(row, &ann.scores)?;
            }
            meta.save_annotation_table(&table)?;
        }
    }
    Ok(out)
}

fn parse_consequence_list(raw: &str) -> ConsequenceSet {
    let mut classes = Vec::new();
    for token in raw.split([',', '&', '|']) {
        let low = token.trim().to_ascii_lowercase();
        let class = match low.as_str() {
            "lof"
            | "loss_of_function"
            | "stop_gained"
            | "frameshift"
            | "frameshift_variant"
            | "splice_acceptor"
            | "splice_acceptor_variant"
            | "splice_donor"
            | "splice_donor_variant" => Some(ConsequenceClass::LossOfFunction),
            "missense" | "missense_variant" => Some(ConsequenceClass::Missense),
            "splice" | "splice_region" | "splice_region_variant" => Some(ConsequenceClass::Splice),
            "synonymous" | "synonymous_variant" => Some(ConsequenceClass::Synonymous),
            "intronic" | "intron_variant" => Some(ConsequenceClass::Intronic),
            "regulatory" => Some(ConsequenceClass::Regulatory),
            "structural" => Some(ConsequenceClass::Structural),
            "repeat_expansion" => Some(ConsequenceClass::RepeatExpansion),
            _ => None,
        };
        if let Some(c) = class {
            classes.push(c);
        }
    }
    ConsequenceSet::of(&classes)
}

pub(super) fn resolve_candidate_names(
    candidates: &[DiagnoseCandidate],
    meta: &mut StoreMeta,
) -> Result<AlleleUidHashMap<(String, String)>, CoreError> {
    let uids: Vec<AlleleUid> = candidates.iter().map(|c| c.allele_uid).collect();
    let grouped = by_window(&uids);
    let mut out = AlleleUidHashMap::default();
    for_each_name(&grouped, meta, |uid, line| {
        let cols: Vec<&str> = line.split('\t').collect();
        let ref_b = cols.get(2).copied().unwrap_or(".").to_owned();
        let alt_b = cols.get(3).copied().unwrap_or(".").to_owned();
        out.insert(*uid, (ref_b, alt_b));
    })?;
    Ok(out)
}

pub(super) fn format_candidates_tsv(
    candidates: &[DiagnoseCandidate],
    names: &AlleleUidHashMap<(String, String)>,
    meta: &StoreMeta,
) -> String {
    let mut out = String::from(
        "RANK\tGENE\tCHROM\tPOS\tREF\tALT\tINHERITANCE\tPROBAND_COPIES\tFATHER_COPIES\t\
         MOTHER_COPIES\tINTERNAL_AC\tINTERNAL_AN\tINTERNAL_AF\tCLINVAR\tCLINVAR_RESCUED\t\
         ALPHAMISSENSE\tSPLICEAI\tCADD\tIN_ROH\tIN_UPD\tHPO_SCORE\tMATCHED_HPO\tPARTNER_POS\t\
         DIAGNOSTIC_SCORE\n",
    );
    for c in candidates {
        let (ref_b, alt_b) = names
            .get(&c.allele_uid)
            .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
        let fmt_u8 = |v: Option<u8>| v.map_or_else(|| ".".to_owned(), |x| x.to_string());
        let fmt_f32 = |v: Option<f32>| v.map_or_else(|| ".".to_owned(), |x| format!("{x:.3}"));
        let clinvar = c
            .scores
            .clinvar_clnsig
            .map_or(".", ClinVarSignificance::as_str);
        let hpo_list = if c.matched_hpo.is_empty() {
            ".".to_owned()
        } else {
            c.matched_hpo.join(",")
        };
        let partner = c
            .partner_pos_0based
            .map_or_else(|| ".".to_owned(), |p| p.saturating_add(1).to_string());
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{ref_b}\t{alt_b}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{clinvar}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{hpo_list}\t{partner}\t{:.2}",
            c.rank,
            c.gene_symbol,
            meta.contigs.name_or_fallback(c.contig),
            c.pos_0based.saturating_add(1),
            c.inheritance.as_str(),
            c.proband_copies,
            fmt_u8(c.father_copies),
            fmt_u8(c.mother_copies),
            c.internal_ac,
            c.internal_an,
            c.internal_af,
            if c.clinvar_rescued { "yes" } else { "no" },
            fmt_f32(c.scores.alpha_missense),
            fmt_f32(c.scores.spliceai_ds_max),
            fmt_f32(c.scores.cadd_v17_phred),
            if c.in_roh { "yes" } else { "no" },
            c.in_upd.as_deref().unwrap_or("."),
            c.hpo_score,
            c.diagnostic_score,
        );
    }
    out
}
