//! CLI handler for single-pass `warptile qc` (Issue #28): sample call rate, missingness,
//! `Ti/Tv`, `Het/Hom`, autosomal inbreeding `F`, sex-check summary, inline `F_ROH`, kinship
//! summary, optional OADP ancestry summary, per-site `GENO` & HWE, and optional trio Mendelian QC.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use serde_json::{Value, json};
use warptile_analytics::{
    AnalyticsEngine as _, AncestryModel, AncestryReference, QcAlleleBases, QcOptions, QcReport,
    QcTrio, SitePlan,
};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, SexKaryotype};

use crate::args_qc::{QcArgs, QcFormatArg};
use crate::cmd_analytics::{finish, set};
use crate::cmd_pca::place_with_oadp;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, read, write_file};
use crate::cmd_stats_io::{
    RegionFilter, build_filtered_alleles_by_window, primary_autosome_contigs,
};
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::pca_loadings::{read_loadings, read_reference};
use crate::pedigree::Pedigree;
use crate::sample_lookup::SampleLookup;
use crate::selection::{SelectedAlleles, chosen_samples};
use crate::store_meta::StoreMeta;

/// Executes single-pass `warptile qc`.
///
/// # Errors
/// Returns [`CoreError`] on invalid options, malformed pedigree/reference, or store read/write
/// errors.
#[expect(
    clippy::too_many_lines,
    reason = "single-pass QC driver with optional ancestry, site, and trio outputs"
)]
pub async fn run_qc(args: &QcArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, args.min_gq.is_some());
    meta.ensure_samples_loaded()?;

    let modality = args.modality.map(ModalitySlot::from);
    let live = engine.live_subjects(modality)?;
    let chosen = chosen_samples(&args.samples, &args.filter.group, &engine, &mut meta)?;
    let subjects = chosen.unwrap_or(live);
    if subjects.is_empty() {
        return Err(CoreError::Codec("no live samples found for qc".to_owned()));
    }

    let region_filter = RegionFilter::parse(&args.regions, args.bed.as_deref(), &meta)?;
    let selected = SelectedAlleles::find(
        &args.filter,
        None,
        warptile_analytics::GwasRegion::default(),
        None,
        &engine,
        &mut meta,
    )?;
    let allowed_alleles = build_filtered_alleles_by_window(
        selected.as_ref().map(SelectedAlleles::by_window),
        &region_filter,
        None,
        &mut meta,
    )?;
    let primary_autosomes = (!args.all_contigs && !region_filter.active)
        .then(|| primary_autosome_contigs(&meta.contigs));

    // Load allele REF/ALT bases from the store site index for exact Ti/Tv & site-QC labeling.
    let (allele_bases, site_labels) = load_allele_bases(&mut meta)?;

    // Parse optional pedigree for inline trio Mendelian error checking.
    let trios = match &args.pedigree {
        Some(path) => load_qc_trios(path, &subjects, &meta)?,
        None => Vec::new(),
    };

    let options = QcOptions {
        subjects: subjects.clone(),
        modality,
        trios,
        roh_min_bp: args.roh_min_kb.saturating_mul(1_000),
        roh_min_sites: args.roh_min_sites,
        roh_max_gap_bp: args.roh_max_gap_kb.saturating_mul(1_000),
        compute_kinship: args.kinship,
        kinship_threshold: args.kinship_threshold,
        collect_sites: args.site_out.is_some() || args.format == QcFormatArg::Json,
        allowed_alleles,
        primary_autosomes,
    };

    let report = engine.single_pass_qc(&options, &allele_bases)?;

    // Optional OADP ancestry reference projection summary.
    let ancestry_map: BTreeMap<GlobalSubjectId, (String, f64)> =
        if let Some(ref_path) = &args.ancestry_reference {
            project_qc_ancestry(ref_path, &subjects, modality, &engine, &mut meta)?
        } else {
            BTreeMap::new()
        };

    // Write optional site QC and trio Mendelian QC tables.
    if let Some(site_path) = &args.site_out {
        write_file(site_path, &format_site_qc_tsv(&report, &site_labels, &meta))?;
    }
    if let Some(trio_path) = &args.trio_out {
        write_file(trio_path, &format_trio_qc_tsv(&report, &meta))?;
    }

    let stated_sex: Vec<String> = report
        .samples
        .iter()
        .map(|s| {
            let k = engine
                .subject_karyotype(s.subject)
                .unwrap_or(SexKaryotype::Unknown);
            match k {
                SexKaryotype::XX => "XX",
                SexKaryotype::XY => "XY",
                SexKaryotype::XO => "XO",
                SexKaryotype::XXY => "XXY",
                SexKaryotype::XYY => "XYY",
                SexKaryotype::Unknown => "unknown",
            }
            .to_owned()
        })
        .collect();

    match args.format {
        QcFormatArg::Tsv => {
            let tsv = format_sample_qc_tsv(&report, &stated_sex, &ancestry_map, &meta);
            if let Some(path) = &args.out {
                write_file(path, &tsv)?;
                let mut status = json!({
                    "status": "ok",
                    "format": "tsv",
                    "out": path.display().to_string(),
                    "samples": report.samples.len(),
                    "total_sites": report.total_sites,
                    "autosomal_sites": report.autosomal_sites,
                    "x_sites": report.x_sites,
                    "y_sites": report.y_sites,
                    "trios": report.trios.len(),
                    "kinship_pairs_above_threshold": report.kinship_pairs_above_threshold,
                });
                if let Some(sp) = &args.site_out {
                    set(&mut status, "site_out", json!(sp.display().to_string()));
                }
                if let Some(tp) = &args.trio_out {
                    set(&mut status, "trio_out", json!(tp.display().to_string()));
                }
                state_basis(&engine, &mut status);
                Ok(finish(status, started, engine.range_fetch_stats()))
            } else {
                Ok(Value::String(tsv))
            }
        }
        QcFormatArg::Json => {
            let mut payload =
                build_qc_json(&report, &stated_sex, &ancestry_map, &site_labels, &meta);
            state_basis(&engine, &mut payload);
            let payload = finish(payload, started, engine.range_fetch_stats());
            if let Some(path) = &args.out {
                let text = serde_json::to_string_pretty(&payload)
                    .map_err(|e| CoreError::Codec(format!("serialize qc JSON: {e}")))?;
                write_file(path, &format!("{text}\n"))?;
            }
            Ok(payload)
        }
    }
}

type SiteLabelMap = HashMap<AlleleUid, (String, String)>;

fn load_allele_bases(
    meta: &mut StoreMeta,
) -> Result<(BTreeMap<AlleleUid, QcAlleleBases>, SiteLabelMap), CoreError> {
    let contigs = meta.contigs.clone();
    let mut region_sites = meta.region_sites()?;
    let mut windows = Vec::new();
    for (cid, _) in contigs.iter() {
        windows.extend(region_sites.windows(cid, &(0..u32::MAX)));
    }
    let blocks = region_sites.read_where(|_| true)?;
    let mut bases = BTreeMap::new();
    let mut labels = HashMap::new();
    for w in windows {
        let block = blocks.window(w)?;
        for site in block.sites()? {
            let ref_str = String::from_utf8_lossy(&site.ref_bases).into_owned();
            let alt_str = String::from_utf8_lossy(&site.alt_bases).into_owned();
            bases.insert(
                site.allele_uid,
                QcAlleleBases {
                    allele_uid: site.allele_uid,
                    ref_bases: site.ref_bases,
                    alt_bases: site.alt_bases,
                },
            );
            labels.insert(site.allele_uid, (ref_str, alt_str));
        }
    }
    Ok((bases, labels))
}

fn load_qc_trios(
    path: &Path,
    subjects: &[GlobalSubjectId],
    meta: &StoreMeta,
) -> Result<Vec<QcTrio>, CoreError> {
    let text = read(path)?;
    let ped = Pedigree::read(&text)?;
    let lookup = SampleLookup::new(meta, subjects);
    let subject_to_idx: HashMap<GlobalSubjectId, u32> = subjects
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| Some((s, u32::try_from(i).ok()?)))
        .collect();
    let mut trios = Vec::new();
    for (child_name, parents) in ped.children() {
        let [Some(father_name), Some(mother_name)] = parents else {
            continue;
        };
        let (Some(c_sub), Some(f_sub), Some(m_sub)) = (
            lookup.resolve(child_name).ok().flatten(),
            lookup.resolve(father_name).ok().flatten(),
            lookup.resolve(mother_name).ok().flatten(),
        ) else {
            continue;
        };
        if let (Some(&c_idx), Some(&f_idx), Some(&m_idx)) = (
            subject_to_idx.get(&c_sub),
            subject_to_idx.get(&f_sub),
            subject_to_idx.get(&m_sub),
        ) {
            trios.push(QcTrio {
                family_id: format!("{child_name}_trio"),
                child_idx: c_idx,
                father_idx: f_idx,
                mother_idx: m_idx,
            });
        }
    }
    Ok(trios)
}

fn project_qc_ancestry(
    ref_path: &Path,
    subjects: &[GlobalSubjectId],
    modality: Option<ModalitySlot>,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<BTreeMap<GlobalSubjectId, (String, f64)>, CoreError> {
    let reference = read_reference(ref_path)?;
    let width = reference.people.first().map_or(0, |p| p.scores.len());
    let mut known = Vec::with_capacity(reference.people.len());
    for person in &reference.people {
        let Some((group, pop)) = person.groups.first().zip(person.groups.last()) else {
            continue;
        };
        known.push(AncestryReference {
            group,
            population: pop,
            scores: &person.scores,
        });
    }
    let model = AncestryModel::new(&known, width.max(1))?;
    let fitted = read_loadings(ref_path, engine, meta)?;
    let plan = SitePlan::new(subjects.to_vec(), modality)?;
    let mut dummy = json!({});
    let (placed_subjects, proj) =
        place_with_oadp(plan, &fitted, true, true, engine, meta, &mut dummy)?;
    let cols = proj.factors.len().max(1);
    let mut out = BTreeMap::new();
    for (idx, &subject) in placed_subjects.iter().enumerate() {
        let scores = proj
            .scores
            .get(idx * cols..(idx + 1) * cols)
            .unwrap_or_default();
        let vars = proj
            .variances
            .get(idx * cols..(idx + 1) * cols)
            .unwrap_or_default();
        if let Some(place) = model.place_hierarchical(scores, vars) {
            let (best_idx, best_prob) = place
                .flat
                .groups
                .iter()
                .copied()
                .enumerate()
                .fold((0, f64::NEG_INFINITY), |b, n| if n.1 > b.1 { n } else { b });
            let group = model
                .groups
                .get(best_idx)
                .cloned()
                .unwrap_or_else(|| "unassigned".to_owned());
            out.insert(subject, (group, best_prob));
        }
    }
    Ok(out)
}

fn format_sample_qc_tsv(
    report: &QcReport,
    stated_sex: &[String],
    ancestry: &BTreeMap<GlobalSubjectId, (String, f64)>,
    meta: &StoreMeta,
) -> String {
    let mut out = String::from(
        "SAMPLE\tN_SITES\tN_CALLED\tN_MISSING\tCALL_RATE\tF_MISS\tN_HOM_REF\tN_HET\tN_HOM_ALT\tN_TS\tN_TV\tTI_TV\tHET_HOM\tN_SINGLETONS\tINBREEDING_F\tX_F\tSEX_STATED\tSEX_INFERRED\tSEX_CONCORDANT\tROH_SEGMENTS\tROH_KB\tF_ROH\tMAX_KINSHIP\tN_RELATIVES\tANCESTRY\tANCESTRY_PROB\n",
    );
    for (s, stated) in report.samples.iter().zip(stated_sex) {
        let sample = name_of(meta, s.subject);
        let concordant = sex_concordant(stated, &s.inferred_sex);
        let (anc_lbl, anc_prob) = ancestry
            .get(&s.subject)
            .map_or(("NA".to_owned(), "NA".to_owned()), |(g, p)| {
                (g.clone(), format!("{p:.4}"))
            });
        let _ = writeln!(
            out,
            "{sample}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{stated}\t{}\t{concordant}\t{}\t{:.2}\t{:.6}\t{}\t{}\t{anc_lbl}\t{anc_prob}",
            s.n_sites,
            s.n_called,
            s.n_missing,
            s.call_rate,
            s.f_miss,
            s.n_hom_ref,
            s.n_het,
            s.n_hom_alt,
            s.n_ts,
            s.n_tv,
            fmt_opt(s.ti_tv),
            fmt_opt(s.het_hom_ratio),
            s.n_singletons,
            fmt_opt(s.inbreeding_f),
            fmt_opt(s.x_f),
            s.inferred_sex,
            s.roh_segments,
            f64_u64(s.roh_total_bp) / 1_000.0,
            s.f_roh,
            fmt_opt(s.max_kinship),
            s.n_relatives,
        );
    }
    out
}

fn format_site_qc_tsv(report: &QcReport, site_labels: &SiteLabelMap, meta: &StoreMeta) -> String {
    let mut out = String::from(
        "CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tN_CALLED\tN_MISSING\tCALL_RATE\tGENO\tN_HOM_REF\tN_HET\tN_HOM_ALT\tHWE_MID_P\tINBREEDING_F\n",
    );
    for site in &report.sites {
        let chrom = meta.contigs.name_or_fallback(site.contig);
        let (ref_s, alt_s) = site_labels
            .get(&site.allele_uid)
            .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
        let _ = writeln!(
            out,
            "{chrom}\t{}\t{ref_s}\t{alt_s}\t{}\t{}\t{:.6}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{:.6e}\t{}",
            u64::from(site.pos_0based) + 1,
            site.ac,
            site.an,
            site.af,
            site.n_called,
            site.n_missing,
            site.call_rate,
            site.geno_miss,
            site.n_hom_ref,
            site.n_het,
            site.n_hom_alt,
            site.hwe_mid_p,
            fmt_opt(site.inbreeding_f),
        );
    }
    out
}

fn format_trio_qc_tsv(report: &QcReport, meta: &StoreMeta) -> String {
    let mut out = String::from(
        "FAMILY\tCHILD\tFATHER\tMOTHER\tTESTED_SITES\tMENDEL_ERRORS\tMENDEL_ERROR_RATE\n",
    );
    for t in &report.trios {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.6}",
            t.family_id,
            name_of(meta, t.child),
            name_of(meta, t.father),
            name_of(meta, t.mother),
            t.tested_sites,
            t.mendel_errors,
            t.mendel_error_rate,
        );
    }
    out
}

fn build_qc_json(
    report: &QcReport,
    stated_sex: &[String],
    ancestry: &BTreeMap<GlobalSubjectId, (String, f64)>,
    site_labels: &SiteLabelMap,
    meta: &StoreMeta,
) -> Value {
    let samples: Vec<Value> = report
        .samples
        .iter()
        .zip(stated_sex)
        .map(|(s, stated)| {
            let anc = ancestry.get(&s.subject);
            json!({
                "sample": name_of(meta, s.subject),
                "subject_id": s.subject.0,
                "n_sites": s.n_sites,
                "n_called": s.n_called,
                "n_missing": s.n_missing,
                "call_rate": s.call_rate,
                "f_miss": s.f_miss,
                "n_hom_ref": s.n_hom_ref,
                "n_het": s.n_het,
                "n_hom_alt": s.n_hom_alt,
                "n_ts": s.n_ts,
                "n_tv": s.n_tv,
                "ti_tv": s.ti_tv,
                "het_hom_ratio": s.het_hom_ratio,
                "n_singletons": s.n_singletons,
                "inbreeding_f": s.inbreeding_f,
                "x_called": s.x_called,
                "x_het": s.x_het,
                "x_f": s.x_f,
                "y_called": s.y_called,
                "sex_stated": stated,
                "sex_inferred": s.inferred_sex,
                "sex_concordant": sex_concordant(stated, &s.inferred_sex),
                "roh_segments": s.roh_segments,
                "roh_total_bp": s.roh_total_bp,
                "f_roh": s.f_roh,
                "max_kinship": s.max_kinship,
                "n_relatives": s.n_relatives,
                "ancestry": anc.map(|(g, _)| g.as_str()),
                "ancestry_prob": anc.map(|(_, p)| *p),
            })
        })
        .collect();
    let sites: Vec<Value> = report
        .sites
        .iter()
        .map(|site| {
            let (r, a) = site_labels
                .get(&site.allele_uid)
                .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
            json!({
                "chrom": meta.contigs.name_or_fallback(site.contig),
                "pos": u64::from(site.pos_0based) + 1,
                "ref": r,
                "alt": a,
                "ac": site.ac,
                "an": site.an,
                "af": site.af,
                "n_called": site.n_called,
                "n_missing": site.n_missing,
                "call_rate": site.call_rate,
                "geno_miss": site.geno_miss,
                "n_hom_ref": site.n_hom_ref,
                "n_het": site.n_het,
                "n_hom_alt": site.n_hom_alt,
                "hwe_mid_p": site.hwe_mid_p,
                "inbreeding_f": site.inbreeding_f,
            })
        })
        .collect();
    let trios: Vec<Value> = report
        .trios
        .iter()
        .map(|t| {
            json!({
                "family": t.family_id,
                "child": name_of(meta, t.child),
                "father": name_of(meta, t.father),
                "mother": name_of(meta, t.mother),
                "tested_sites": t.tested_sites,
                "mendel_errors": t.mendel_errors,
                "mendel_error_rate": t.mendel_error_rate,
            })
        })
        .collect();
    json!({
        "summary": {
            "samples": report.samples.len(),
            "total_sites": report.total_sites,
            "autosomal_sites": report.autosomal_sites,
            "autosomal_covered_bp": report.autosomal_covered_bp,
            "x_sites": report.x_sites,
            "y_sites": report.y_sites,
            "trios": report.trios.len(),
            "kinship_pairs_above_threshold": report.kinship_pairs_above_threshold,
        },
        "samples": samples,
        "sites": sites,
        "trios": trios,
    })
}

fn sex_concordant(stated: &str, inferred: &str) -> &'static str {
    if stated == "unknown" || inferred == "unclear" {
        "NA"
    } else if stated == inferred {
        "yes"
    } else {
        "no"
    }
}

fn fmt_opt(v: Option<f64>) -> String {
    v.map_or_else(|| "NA".to_owned(), |x| format!("{x:.6}"))
}

fn f64_u64(v: u64) -> f64 {
    let hi = u32::try_from(v >> 32).unwrap_or(u32::MAX);
    let lo = u32::try_from(v & u64::from(u32::MAX)).unwrap_or(u32::MAX);
    f64::from(hi) * 4_294_967_296.0 + f64::from(lo)
}
