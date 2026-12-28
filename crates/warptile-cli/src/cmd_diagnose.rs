//! `warptile diagnose`: sub-200 ms clinical rare-disease proband prioritization combining
//! GA4GH Phenopacket/HPO IC scoring, pre-indexed `AlleleAnnotationTable` (`AlphaMissense`,
//! `SpliceAI`, `CADD` v1.7, `ClinVar`), Axis-3 internal cohort AF/AN artifact filtering,
//! phased compound-het, `de novo`, `UPD`, and `ROH`.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::Args;
use serde_json::{Value, json};
use warptile_catalog::{
    DiagnoseAlleleAnnotation, DiagnoseCandidate, DiagnoseParams, DiagnoseRequest, GwasRegion,
    HpoPrioritizer, PhenopacketQuery, RohParams, RohPreset, UpdParams, WarptileEngine,
};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, ConsequenceClass, ConsequenceSet, CoreError, GlobalSubjectId,
    WindowId,
};
use warptile_stripe::annotation::{ClinVarSignificance, ClinicalScores};

use crate::analytics_input::find_named;
use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_ld::for_each_name;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, read, write_file};
use crate::cmd_roh::RohPresetArg;
use crate::cmd_tr::{parse_region_spec, read_text_maybe_gz};
use crate::families::Families;
use crate::pca_loadings::by_window;
use crate::sample_lookup::SampleLookup;
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;

/// Arguments for `warptile diagnose` (clinical proband variant prioritization).
#[derive(Debug, Args)]
#[expect(clippy::struct_excessive_bools, reason = "independent CLI switches")]
pub struct DiagnoseArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Proband sample name (or taken from `--phenopacket` `subject.id` when omitted).
    #[arg(long)]
    pub proband: Option<String>,
    /// Optional father sample name (overrides `--pedigree`).
    #[arg(long)]
    pub father: Option<String>,
    /// Optional mother sample name (overrides `--pedigree`).
    #[arg(long)]
    pub mother: Option<String>,
    /// Optional `PED` / `FAM` pedigree file for resolving proband parents.
    #[arg(long, value_name = "FILE")]
    pub pedigree: Option<PathBuf>,
    /// Optional GA4GH Phenopacket v2 JSON file.
    #[arg(long, value_name = "JSON")]
    pub phenopacket: Option<PathBuf>,
    /// Optional comma-separated HPO term IDs (e.g., `HP:0001250,HP:0002376`).
    #[arg(long, value_delimiter = ',')]
    pub hpo: Vec<String>,
    /// Optional gene-to-HPO TSV (`genes_to_phenotype.txt` or `GENE\tHP:xxxxxxx`).
    #[arg(long, value_name = "TSV")]
    pub hpo_genes: Option<PathBuf>,
    /// Optional TSV of pre-indexed clinical variant scores (`CHROM\tPOS\tREF\tALT\tGENE\tCONSEQUENCE\tALPHAMISSENSE\tSPLICEAI\tCADD\tCLINVAR\tCLINVAR_STARS\tGNOMAD_AF`).
    #[arg(long, value_name = "TSV")]
    pub scores_tsv: Option<PathBuf>,
    /// Persist `--scores-tsv` into per-window `.wtl.ann` [`warptile_stripe::AlleleAnnotationTable`]s.
    #[arg(long, default_value_t = false)]
    pub index_scores: bool,
    /// Optional genomic interval (`chr1:100000-200000` or `chr1`).
    #[arg(long)]
    pub region: Option<String>,
    /// Maximum Axis-3 internal cohort `AF` for recessive / compound-het candidates.
    #[arg(long, default_value_t = 0.01)]
    pub max_internal_af: f64,
    /// Maximum Axis-3 internal cohort `AF` for dominant / de novo candidates.
    #[arg(long, default_value_t = 0.002)]
    pub max_dominant_af: f64,
    /// Maximum Axis-3 internal cohort homozygous-alt count.
    #[arg(long, default_value_t = 2)]
    pub max_internal_hom: u64,
    /// Minimum Axis-3 internal cohort `AN`.
    #[arg(long, default_value_t = 0)]
    pub min_internal_an: u64,
    /// Maximum external `gnomAD` AF (when annotated).
    #[arg(long, default_value_t = 0.01)]
    pub max_gnomad_af: f64,
    /// Include `compound_het_cis` pairs in ranked output.
    #[arg(long, default_value_t = false)]
    pub include_cis: bool,
    /// Skip proband ROH evaluation.
    #[arg(long, default_value_t = false)]
    pub no_roh: bool,
    /// Skip trio UPD evaluation.
    #[arg(long, default_value_t = false)]
    pub no_upd: bool,
    /// ROH parameter preset (`wgs`, `exome`, `short-run`).
    #[arg(long, value_enum, default_value_t = RohPresetArg::Wgs)]
    pub roh_preset: RohPresetArg,
    /// Minimum `GQ` (`0`, `20`, or `30`) for hom-ref calls.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Maximum ranked candidates to output (`0` = all).
    #[arg(long, default_value_t = 200)]
    pub max_candidates: usize,
    /// Ranked TSV output path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Executes `warptile diagnose`.
///
/// # Errors
/// Returns [`CoreError`] on unknown proband/parents, malformed Phenopacket/TSV, or query failures.
#[expect(
    clippy::too_many_lines,
    reason = "CLI orchestration for proband diagnosis"
)]
pub async fn run_diagnose(args: &DiagnoseArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    meta.ensure_samples_loaded()?;

    let mut pheno = match &args.phenopacket {
        Some(path) => PhenopacketQuery::from_phenopacket_json(&read(path)?)?,
        None => PhenopacketQuery::default(),
    };
    pheno.add_terms(&args.hpo);
    let hpo = match &args.hpo_genes {
        Some(path) => Some(HpoPrioritizer::from_tsv(&read_text_maybe_gz(path)?)?),
        None => None,
    };

    let proband_name = args
        .proband
        .clone()
        .or_else(|| pheno.subject_id.clone())
        .ok_or_else(|| {
            CoreError::Codec("missing --proband (or `subject.id` in --phenopacket)".to_owned())
        })?;

    let live = engine.live_subjects(None)?;
    let lookup = SampleLookup::new(&meta, &live);
    let resolve_live = |label: &str, name: &str| -> Result<GlobalSubjectId, CoreError> {
        lookup
            .resolve(name)
            .map_err(CoreError::Codec)?
            .filter(|s| live.binary_search(s).is_ok())
            .ok_or_else(|| CoreError::NotFound(format!("{label} sample '{name}' not in store")))
    };
    let proband = resolve_live("proband", &proband_name)?;
    let (mut father, mut mother) = (None, None);
    if args.pedigree.is_some() || (args.father.is_none() && args.mother.is_none()) {
        let families = Families::read(args.pedigree.as_deref(), &engine, &meta)?;
        if let Some([f, m]) = families.parents.get(&proband).copied() {
            father = f;
            mother = m;
        }
    }
    if let Some(name) = &args.father {
        father = Some(resolve_live("father", name)?);
    }
    if let Some(name) = &args.mother {
        mother = Some(resolve_live("mother", name)?);
    }

    let region = parse_gwas_region(args.region.as_deref(), &meta)?;
    let mut annotations = load_wtl_annotations(&engine, &meta, region)?;
    if let Some(tsv_path) = &args.scores_tsv {
        let loaded = load_scores_tsv(tsv_path, &mut meta, args.index_scores)?;
        annotations.extend(loaded);
    }

    let diag_started = Instant::now();
    let roh_params = RohParams::for_preset(RohPreset::from(args.roh_preset));
    let params = DiagnoseParams {
        max_internal_af: args.max_internal_af,
        max_dominant_af: args.max_dominant_af,
        max_internal_hom: args.max_internal_hom,
        min_internal_an: args.min_internal_an,
        max_gnomad_af: args.max_gnomad_af,
        include_cis: args.include_cis,
        evaluate_roh: !args.no_roh,
        evaluate_upd: !args.no_upd,
        roh_params,
        upd_params: UpdParams::default(),
        max_candidates: args.max_candidates,
    };
    let req = DiagnoseRequest {
        proband,
        father,
        mother,
        region,
        annotations: &annotations,
        phenotype: (!pheno.observed_hpo.is_empty()).then_some(&pheno),
        hpo: hpo.as_ref(),
    };
    let report = engine.diagnose_proband(&req, &params)?;
    let diagnose_ms = diag_started.elapsed().as_secs_f64() * 1000.0;

    let allele_names = resolve_candidate_names(&report.candidates, &mut meta)?;
    write_file(
        &args.out,
        &format_candidates_tsv(&report.candidates, &allele_names, &meta),
    )?;

    let top: Vec<Value> = report
        .candidates
        .iter()
        .take(5)
        .map(|c| {
            json!({
                "rank": c.rank,
                "gene": c.gene_symbol,
                "chrom": meta.contigs.name_or_fallback(c.contig),
                "pos": c.pos_0based.saturating_add(1),
                "inheritance": c.inheritance.as_str(),
                "diagnostic_score": (c.diagnostic_score * 100.0).round() / 100.0,
                "hpo_score": (c.hpo_score * 1000.0).round() / 1000.0,
                "in_roh": c.in_roh,
                "in_upd": c.in_upd,
            })
        })
        .collect();

    Ok(finish(
        json!({
            "proband": name_of(&meta, proband),
            "father": father.map(|s| name_of(&meta, s)),
            "mother": mother.map(|s| name_of(&meta, s)),
            "phenopacket_hpo_terms": pheno.observed_hpo.len(),
            "variants_scanned": report.variants_scanned,
            "filtered_by_internal_cohort": report.filtered_by_internal_cohort,
            "candidates": report.candidates.len(),
            "roh_segments": report.roh_segments.len(),
            "f_roh": (report.f_roh * 10_000.0).round() / 10_000.0,
            "upd_segments": report.upd_segments.len(),
            "pedigree_sanity": report.pedigree_sanity,
            "diagnose_ms": (diagnose_ms * 100.0).round() / 100.0,
            "top_candidates": top,
            "out": args.out.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}

fn parse_gwas_region(spec: Option<&str>, meta: &StoreMeta) -> Result<GwasRegion, CoreError> {
    let Some(spec) = spec else {
        return Ok(GwasRegion::default());
    };
    let (chrom, start_0based, end_0based_excl) = parse_region_spec(spec)?;
    let contig = meta
        .contigs
        .id_of(&chrom)
        .ok_or_else(|| CoreError::NotFound(format!("contig '{chrom}' not in store")))?;
    Ok(GwasRegion {
        contig: Some(contig),
        start_0based,
        end_0based_excl,
    })
}

fn load_wtl_annotations(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    region: GwasRegion,
) -> Result<AlleleUidHashMap<DiagnoseAlleleAnnotation>, CoreError> {
    let mut out = AlleleUidHashMap::default();
    for window in engine.gwas_windows(region) {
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
            out.insert(
                uid,
                DiagnoseAlleleAnnotation {
                    consequences,
                    scores,
                },
            );
        }
    }
    Ok(out)
}

fn load_scores_tsv(
    path: &Path,
    meta: &mut StoreMeta,
    persist_wtl_ann: bool,
) -> Result<AlleleUidHashMap<DiagnoseAlleleAnnotation>, CoreError> {
    let text = read_text_maybe_gz(path)?;
    let mut named: Vec<[String; 4]> = Vec::new();
    let mut payloads: Vec<DiagnoseAlleleAnnotation> = Vec::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols
            .first()
            .is_some_and(|c| c.eq_ignore_ascii_case("CHROM"))
        {
            continue;
        }
        if cols.len() < 5 {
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
        let scores = ClinicalScores {
            gene_symbol: get(4).map(ToOwned::to_owned),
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
        });
    }
    let refs: Vec<[&str; 4]> = named
        .iter()
        .map(|[c, p, r, a]| [c.as_str(), p.as_str(), r.as_str(), a.as_str()])
        .collect();
    let found = find_named(&refs, meta)?;
    let mut out = AlleleUidHashMap::default();
    let mut by_win: BTreeMap<WindowId, Vec<(AlleleUid, DiagnoseAlleleAnnotation)>> =
        BTreeMap::new();
    for ((uid_opt, _), ann) in found.into_iter().zip(payloads) {
        if let Some(uid) = uid_opt {
            if persist_wtl_ann && let Some(win) = warptile_catalog::allele_window(&uid) {
                by_win.entry(win).or_default().push((uid, ann.clone()));
            }
            out.insert(uid, ann);
        }
    }
    if persist_wtl_ann {
        for (window, entries) in by_win {
            let mut table = meta.load_annotation_table(window)?;
            for (uid, ann) in entries {
                let classes: Vec<ConsequenceClass> = ann.consequences.iter().collect();
                let row = table.insert_allele(uid, &classes)?;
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
            "lof" | "loss_of_function" | "stop_gained" | "frameshift" | "frameshift_variant"
            | "splice_acceptor" | "splice_donor" => Some(ConsequenceClass::LossOfFunction),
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

fn resolve_candidate_names(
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

fn format_candidates_tsv(
    candidates: &[DiagnoseCandidate],
    names: &AlleleUidHashMap<(String, String)>,
    meta: &StoreMeta,
) -> String {
    let mut out = String::from(
        "RANK\tGENE\tCHROM\tPOS\tREF\tALT\tINHERITANCE\tPROBAND_COPIES\tFATHER_COPIES\t\
         MOTHER_COPIES\tINTERNAL_AC\tINTERNAL_AN\tINTERNAL_AF\tCLINVAR\tALPHAMISSENSE\t\
         SPLICEAI\tCADD\tIN_ROH\tIN_UPD\tHPO_SCORE\tMATCHED_HPO\tPARTNER_POS\tDIAGNOSTIC_SCORE\n",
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
            "{}\t{}\t{}\t{}\t{ref_b}\t{alt_b}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{clinvar}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{hpo_list}\t{partner}\t{:.2}",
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
