//! Scores TSV parser and consequence list parsing for `warptile diagnose`.

use std::collections::BTreeMap;
use std::io::BufRead as _;
use std::path::Path;

use warptile_analytics::DiagnoseAlleleAnnotation;
use warptile_core::{
    AlleleUid, AlleleUidHashMap, ConsequenceClass, ConsequenceSet, CoreError, WindowId,
};
use warptile_stripe::annotation::{ClinVarSignificance, ClinicalScores};

use super::merge_annotation_entry;
use crate::analytics_input::find_named;
use crate::cmd_tr::open_buf_reader;
use crate::store_meta::StoreMeta;

pub(in crate::cmd_diagnose) fn load_scores_tsv(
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
            if let Some(win) = warptile_analytics::allele_window(&uid) {
                by_win.entry(win).or_default().push((uid, ann.clone()));
            }
        }
        for (window, entries) in by_win {
            let mut table = meta.load_annotation_table(window)?;
            for (uid, ann) in entries {
                let classes: Vec<ConsequenceClass> = ann.consequences.iter().collect();
                let row = table.insert_allele(uid, &classes)?;
                if !classes.is_empty() {
                    table.replace_consequences(row, &classes)?;
                }
                table.set_clinical_scores(row, &ann.scores)?;
            }
            meta.save_annotation_table(&table)?;
        }
    }
    Ok(out)
}

pub(super) fn parse_consequence_list(raw: &str) -> ConsequenceSet {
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
            "intronic" | "intron_variant" | "intergenic_variant" => {
                Some(ConsequenceClass::Intronic)
            }
            "regulatory"
            | "regulatory_region_variant"
            | "tf_binding_site_variant"
            | "5_prime_utr_variant"
            | "3_prime_utr_variant" => Some(ConsequenceClass::Regulatory),
            "structural" => Some(ConsequenceClass::Structural),
            "repeat_expansion" => Some(ConsequenceClass::RepeatExpansion),
            other if other.starts_with("splice_") => Some(ConsequenceClass::Splice),
            _ => None,
        };
        if let Some(c) = class {
            classes.push(c);
        }
    }
    ConsequenceSet::of(&classes)
}
