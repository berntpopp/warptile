//! `warptile diagnose`: sub-200 ms clinical rare-disease proband prioritization combining
//! GA4GH Phenopacket/HPO scoring, pre-indexed `AlleleAnnotationTable` / `.wann` VEP annotations,
//! Axis-3 internal cohort AF/AN artifact filtering, phase-set-verified compound-het, whole-parent
//! `de novo`, `UPD`, and `ROH`.

#[path = "cmd_diagnose_ann.rs"]
mod ann;

use std::path::PathBuf;
use std::time::Instant;

use clap::Args;
use serde_json::{Value, json};
use tracing::warn;
use warptile_catalog::{
    DiagnoseParams, DiagnoseRequest, GwasRegion, HpoPrioritizer, PhenopacketQuery, RohParams,
    RohPreset, UpdParams,
};
use warptile_core::{CoreError, GlobalSubjectId};

use crate::annotation_layer::AnnotationLayer;
use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, read, write_file};
use crate::cmd_roh::RohPresetArg;
use crate::cmd_tr::parse_region_1based;
use crate::families::Families;
use crate::sample_lookup::SampleLookup;
use crate::shared_state::changing;
use crate::store_meta::StoreMeta;
use crate::store_open::{open_store_for_read, open_store_for_write};

use ann::{
    format_candidates_tsv, load_scores_tsv, load_wtl_annotations, merge_annotation_entry,
    merge_wann_annotations, read_all_stream, resolve_candidate_names, resolve_proband_phase_sets,
};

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
    /// Optional HPO ontology DAG (`hp.obo` or `child\tparent` TSV) for Resnik MICA propagation.
    #[arg(long, value_name = "OBO")]
    pub hpo_obo: Option<PathBuf>,
    /// Optional `.wann` annotation layer added by `warptile annotate` (e.g., VEP/SnpEff).
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// Optional TSV of pre-indexed clinical variant scores (`CHROM\tPOS\tREF\tALT\tGENE\tCONSEQUENCE\tALPHAMISSENSE\tSPLICEAI\tCADD\tCLINVAR\tCLINVAR_STARS\tGNOMAD_AF`).
    #[arg(long, value_name = "TSV")]
    pub scores_tsv: Option<PathBuf>,
    /// Persist `--scores-tsv` into per-window `.wtl.ann` [`warptile_stripe::AlleleAnnotationTable`]s.
    #[arg(long, default_value_t = false)]
    pub index_scores: bool,
    /// Optional genomic interval (`chr1:100000-200000` or `chr1`, 1-based inclusive).
    #[arg(long)]
    pub region: Option<String>,
    /// Maximum Axis-3 background cohort `AF` for recessive / compound-het candidates.
    #[arg(long, default_value_t = 0.01)]
    pub max_internal_af: f64,
    /// Maximum Axis-3 background cohort `AF` for dominant / de novo candidates.
    #[arg(long, default_value_t = 0.002)]
    pub max_dominant_af: f64,
    /// Maximum Axis-3 background cohort homozygous-alt count.
    #[arg(long, default_value_t = 2)]
    pub max_internal_hom: u64,
    /// Minimum Axis-3 internal cohort `AN`.
    #[arg(long, default_value_t = 0)]
    pub min_internal_an: u64,
    /// Maximum external `gnomAD` AF (when annotated; bypassed for `ClinVar` P/LP `>=1` star).
    #[arg(long, default_value_t = 0.01)]
    pub max_gnomad_af: f64,
    /// Include `compound_het_cis` label on cis-only gene pairs.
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
pub async fn run_diagnose(args: &DiagnoseArgs) -> Result<Value, CoreError> {
    if args.index_scores && args.scores_tsv.is_some() {
        Box::pin(changing(&args.access, async {
            let (_engine, mut meta, _keyring) = open_store_for_write(&args.access).await?;
            if let Some(tsv_path) = &args.scores_tsv {
                let _ = load_scores_tsv(tsv_path, &mut meta, true)?;
            }
            Ok(())
        }))
        .await?;
    }
    run_diagnose_query(args).await
}

#[expect(
    clippy::too_many_lines,
    reason = "CLI orchestration for proband diagnosis"
)]
async fn run_diagnose_query(args: &DiagnoseArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    meta.ensure_samples_loaded()?;
    meta.ensure_headers_loaded()?;

    let mut pheno = match &args.phenopacket {
        Some(path) => PhenopacketQuery::from_phenopacket_json(&read(path)?)?,
        None => PhenopacketQuery::default(),
    };
    pheno.add_terms(&args.hpo);
    let mut hpo = match &args.hpo_genes {
        Some(path) => Some(HpoPrioritizer::from_tsv(&read_all_stream(path)?)?),
        None => None,
    };
    if let (Some(prio), Some(obo_path)) = (hpo.as_mut(), args.hpo_obo.as_deref()) {
        prio.with_obo_parents(&read_all_stream(obo_path)?);
    }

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
    let active_windows = engine.proband_carried_windows(proband, region)?;
    let mut annotations = load_wtl_annotations(&meta, &active_windows)?;
    if let Some(layer_name) = &args.annotation {
        let mut layer = AnnotationLayer::require(&meta.annotations_dir(), layer_name)?;
        merge_wann_annotations(&mut layer, &active_windows, &mut annotations)?;
    }
    if let Some(tsv_path) = &args.scores_tsv {
        let loaded = load_scores_tsv(tsv_path, &mut meta, false)?;
        for (uid, ann) in loaded {
            merge_annotation_entry(&mut annotations, uid, ann);
        }
    }
    let annotated_genes = annotations
        .values()
        .filter(|a| !a.all_genes().is_empty())
        .count();
    if annotated_genes == 0 {
        warn!(
            "warptile diagnose: zero gene symbols loaded; pass --annotation <NAME> or --scores-tsv \
             for compound-het and HPO prioritization"
        );
    }

    let proband_phase =
        resolve_proband_phase_sets(&engine, &meta, proband, &active_windows, &annotations)?;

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
        ..DiagnoseParams::default()
    };
    let req = DiagnoseRequest {
        proband,
        father,
        mother,
        region,
        annotations: &annotations,
        proband_phase: Some(&proband_phase),
        phenotype: (!pheno.observed_hpo.is_empty()).then_some(&pheno),
        hpo: hpo.as_ref(),
    };
    let report = engine.diagnose_proband(&req, &params)?;
    let diagnose_ms = diag_started.elapsed().as_secs_f64() * 1000.0;
    let total_ms = started.elapsed().as_secs_f64() * 1000.0;

    if report.pedigree_sanity.is_some_and(|s| s.doubtful_parents) {
        warn!(
            "warptile diagnose: high Mendelian error rate detected for proband {}; ignoring \
             parental genotypes for de novo and compound-het phasing",
            name_of(&meta, proband)
        );
    }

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
                "clinvar_rescued": c.clinvar_rescued,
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
            "f_roh": report.f_roh.map(|v| (v * 10_000.0).round() / 10_000.0),
            "upd_segments": report.upd_segments.len(),
            "pedigree_sanity": report.pedigree_sanity,
            "diagnose_ms": (diagnose_ms * 100.0).round() / 100.0,
            "total_ms": (total_ms * 100.0).round() / 100.0,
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
    let (contig, _, start, end) = parse_region_1based(spec, &meta.contigs)?;
    Ok(GwasRegion {
        contig: Some(contig),
        start_0based: (start > 0 || end < u32::MAX).then_some(start),
        end_0based_excl: (end < u32::MAX).then_some(end),
    })
}
