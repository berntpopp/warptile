//! `warptile diagnose`: sub-200 ms clinical rare-disease proband prioritization combining
//! GA4GH Phenopacket/HPO scoring, pre-indexed `AlleleAnnotationTable` / `.wann` VEP annotations,
//! Axis-3 internal cohort AF/AN artifact filtering, phase-set-verified compound-het, whole-parent
//! `de novo`, `UPD`, and `ROH`.

#[path = "cmd_diagnose_ann.rs"]
mod ann;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use clap::Args;
use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::{
    DiagnoseCandidate, DiagnoseParams, DiagnoseRequest, GwasRegion, HpoPrioritizer, MethCatalog,
    MethModKind, MethSampleTrack, MethSite, PhenopacketQuery, RohParams, RohPreset, TrCatalog,
    UpdKind, UpdParams,
};
use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{
    AlleleUid, AlleleUidHashMap, AlleleUidHashSet, ContigId, CoreError, EnvelopeCryptor,
    GlobalSubjectId,
};
use warptile_stripe::annotation::ClinVarSignificance;

use crate::annotation_layer::AnnotationLayer;
use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_ld::for_each_name;
use crate::cmd_meth::METH_DIR;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, read, write_file};
use crate::cmd_roh::RohPresetArg;
use crate::cmd_tr::{TR_DIR, meta_root, open_sidecar, parse_region_1based};
use crate::families::Families;
use crate::pca_loadings::by_window;
use crate::sample_lookup::SampleLookup;
use crate::shared_state::changing;
use crate::store_meta::StoreMeta;
use crate::store_open::{open_store_for_read, open_store_for_write};
use crate::summary_tsv::frequency_text;
use warptile_analytics::HaplotypeTrack;
use warptile_io::meth_v2::{
    MethFileKind, MethV2Haplotype, MethV2ModKind, MethV2Reader, decode_legacy_v1_payload,
    list_meth_files,
};

use ann::{
    load_scores_tsv, load_wtl_annotations, merge_annotation_entry, merge_wann_annotations,
    read_all_stream, resolve_proband_phase_sets,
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
    /// Optional ROH LD weighting window in bp (`0` disables LD weighting; overrides `--roh-preset`).
    #[arg(long)]
    pub ld_window_bp: Option<u32>,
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
    let (mut engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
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
    let structural_alleles = collect_structural_alleles(&mut meta, &active_windows)?;
    let tr_catalog = load_optional_tr_catalog(&meta, keyring.as_deref())?;
    let live_set: BTreeSet<GlobalSubjectId> = live.iter().copied().collect();
    let meth_catalog = load_optional_icr_meth_catalog(&meta, &live_set, keyring.as_deref())?;
    let contig_names: BTreeMap<ContigId, String> = meta
        .contigs
        .iter()
        .map(|(cid, name)| (cid, name.to_owned()))
        .collect();

    let diag_started = Instant::now();
    let mut roh_params = RohParams::for_preset(RohPreset::from(args.roh_preset));
    if let Some(win) = args.ld_window_bp {
        roh_params.ld_window_bp = (win > 0).then_some(win);
    } else if !args.no_roh
        && roh_params.ld_window_bp.is_some_and(|w| w > 0)
        && live.len() < roh_params.ld_min_cohort
    {
        warn!(
            "warptile diagnose: store has {} live subjects (< {}); falling back to unweighted ROH \
             for --roh-preset {:?}",
            live.len(),
            roh_params.ld_min_cohort,
            args.roh_preset
        );
        roh_params.ld_window_bp = None;
    }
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
        structural_alleles: (!structural_alleles.is_empty()).then_some(&structural_alleles),
        tr_catalog: tr_catalog.as_ref(),
        meth_catalog: meth_catalog.as_ref(),
        contig_names: Some(&contig_names),
    };
    let report = engine.diagnose_proband(&req, &params)?;
    let diagnose_ms = diag_started.elapsed().as_secs_f64() * 1000.0;
    let total_ms = started.elapsed().as_secs_f64() * 1000.0;

    if let Some(reason) = report.findings.icr_skipped_reason.as_deref() {
        warn!("warptile diagnose: {reason}");
    }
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

    let upd_details: Vec<Value> = report
        .upd_segments
        .iter()
        .map(|u| {
            let parent = if u.is_paternal {
                "paternal"
            } else {
                "maternal"
            };
            let kind = match u.kind {
                UpdKind::Isodisomy => "isodisomy",
                UpdKind::Heterodisomy => "heterodisomy",
                UpdKind::Unclear => "unclear",
            };
            json!({
                "contig": meta.contigs.name_or_fallback(u.contig),
                "start": u.start_0based.saturating_add(1),
                "end": u.end_0based_excl,
                "length_bp": u.end_0based_excl.saturating_sub(u.start_0based),
                "parent": parent,
                "kind": kind,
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
            "upd": upd_details,
            "findings": report.findings,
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

fn collect_structural_alleles(
    meta: &mut StoreMeta,
    active_windows: &[warptile_core::WindowId],
) -> Result<AlleleUidHashSet, CoreError> {
    let mut svs = AlleleUidHashSet::default();
    if active_windows.is_empty() {
        return Ok(svs);
    }
    let wanted: std::collections::BTreeSet<_> = active_windows.iter().copied().collect();
    let mut sites = meta.region_sites()?;
    let batch = sites.read_where(|w| wanted.contains(&w))?;
    for &win in active_windows {
        for site in batch.window(win)?.sites()? {
            let is_sv = site.ref_bases.len() >= 50
                || site.alt_bases.len() >= 50
                || site.alt_bases.starts_with(b"<")
                || site.alt_bases.contains(&b'[')
                || site.alt_bases.contains(&b']');
            if is_sv {
                svs.insert(site.allele_uid);
            }
        }
    }
    Ok(svs)
}

fn load_optional_tr_catalog(
    meta: &StoreMeta,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<Option<TrCatalog>, CoreError> {
    let dir = meta_root(meta).join(TR_DIR);
    if !dir.exists() {
        return Ok(None);
    }
    let mut paths: Vec<PathBuf> = fs::read_dir(&dir)
        .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", dir.display())))?
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| p.extension().and_then(|e| e.to_str()) == Some("wtr"))
        .collect();
    if paths.is_empty() {
        return Ok(None);
    }
    paths.sort();
    let cryptor: Option<&dyn EnvelopeCryptor> = keyring.map(|k| k as &dyn EnvelopeCryptor);
    let mut combined = TrCatalog::new();
    for path in paths {
        let stored = fs::read(&path)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default();
        let aad = format!("{TR_DIR}/{name}").into_bytes();
        combined.merge(TrCatalog::decode_with_cryptor(&stored, &aad, cryptor)?);
    }
    Ok(Some(combined))
}

/// Loads `5mC` methylation over the 15 curated `GRCh38` germline ICR intervals (`WMTH\x02` + v1).
#[expect(
    clippy::too_many_lines,
    reason = "loads v2 and legacy v1 ICR methylation"
)]
fn load_optional_icr_meth_catalog(
    meta: &StoreMeta,
    live: &BTreeSet<GlobalSubjectId>,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<Option<MethCatalog>, CoreError> {
    #[rustfmt::skip]
    const ICR_INTERVALS: &[(&str, u32, u32)] = &[
        ("chr1", 68_049_000, 68_052_000), ("chr6", 144_007_549, 144_009_098), ("chr7", 50_782_238, 50_784_139),
        ("chr7", 130_491_000, 130_494_500), ("chr11", 1_997_800, 2_003_500), ("chr11", 2_698_700, 2_701_200),
        ("chr13", 48_318_000, 48_320_000), ("chr14", 100_809_000, 100_811_500), ("chr14", 100_824_100, 100_827_600),
        ("chr15", 23_645_000, 23_648_000), ("chr15", 24_954_800, 24_957_000), ("chr19", 56_837_500, 56_841_500),
        ("chr20", 58_839_000, 58_843_000), ("chr20", 58_850_500, 58_856_500), ("chr20", 58_888_500, 58_891_500),
    ];
    let dir = meta_root(meta).join(METH_DIR);
    if !dir.exists() {
        return Ok(None);
    }
    let cryptor: Option<&dyn EnvelopeCryptor> = keyring.map(|k| k as &dyn EnvelopeCryptor);
    let mut combined = MethCatalog::new();
    let push_sites = |combined: &mut MethCatalog,
                      subject_id: GlobalSubjectId,
                      hap: MethV2Haplotype,
                      cname: String,
                      v2_sites: Vec<warptile_io::meth_v2::MethV2Site>| {
        let sites: Vec<MethSite> = v2_sites
            .into_iter()
            .filter(|s| s.valid_cov > 0)
            .map(|s| {
                let n = u64::from(s.valid_cov);
                let bps = u64::from(s.mod_count)
                    .saturating_mul(10_000)
                    .saturating_add(n / 2)
                    / n;
                MethSite {
                    pos_0based: s.pos_0based,
                    valid_cov: s.valid_cov,
                    mod_bps: u16::try_from(bps.min(10_000)).unwrap_or(10_000),
                }
            })
            .collect();
        if sites.is_empty() {
            return;
        }
        let haplotype = match hap {
            MethV2Haplotype::Combined => HaplotypeTrack::Unphased,
            MethV2Haplotype::Hap1 => HaplotypeTrack::Hap1,
            MethV2Haplotype::Hap2 => HaplotypeTrack::Hap2,
            MethV2Haplotype::Unassigned => HaplotypeTrack::Unassigned,
        };
        combined.upsert_track(MethSampleTrack {
            subject_id,
            sample_name: String::new(),
            mod_kind: MethModKind::M5mC,
            haplotype,
            contigs: BTreeMap::from([(cname, sites)]),
        });
    };

    for (path, kind) in list_meth_files(&dir)? {
        match kind {
            MethFileKind::V2Subject(subject_id) if live.contains(&subject_id) => {
                let mut reader = MethV2Reader::open(&path)?;
                for &(contig, start, end) in ICR_INTERVALS {
                    let cname = meta.contigs.id_of(contig).map_or_else(
                        || contig.to_owned(),
                        |cid| meta.contigs.name_or_fallback(cid),
                    );
                    let blocks = reader.read_region(
                        &cname,
                        start,
                        end,
                        Some(MethV2ModKind::M5mC),
                        None,
                        cryptor,
                    )?;
                    for ((_, hap), v2_sites) in blocks {
                        push_sites(&mut combined, subject_id, hap, cname.clone(), v2_sites);
                    }
                }
            }
            MethFileKind::LegacyContigSubject(fcid, sid) if live.contains(&sid) => {
                let stored = fs::read(&path)
                    .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
                let name = path
                    .file_name()
                    .and_then(|n| n.to_str())
                    .unwrap_or_default();
                let plain =
                    open_sidecar(&stored, format!("{METH_DIR}/{name}").as_bytes(), keyring)?;
                for (subject_id, tracks) in decode_legacy_v1_payload(&plain)? {
                    for ((cname, mod_k, hap), v2_sites) in tracks {
                        if live.contains(&subject_id)
                            && mod_k == MethV2ModKind::M5mC
                            && ICR_INTERVALS.iter().any(|&(ic, _, _)| {
                                meta.contigs.id_of(ic) == Some(fcid)
                                    || ic.eq_ignore_ascii_case(&cname)
                            })
                        {
                            push_sites(&mut combined, subject_id, hap, cname, v2_sites);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    Ok((!combined.is_empty()).then_some(combined))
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
            "{}\t{}\t{}\t{}\t{ref_b}\t{alt_b}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{clinvar}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{hpo_list}\t{partner}\t{:.2}",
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
            frequency_text(c.internal_af),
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
