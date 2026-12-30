//! CLI handler for single-pass `warptile qc` (Issue #28): sample call rate, missingness,
//! `Ti/Tv`, `Het/Hom`, autosomal inbreeding `F`, sex-check summary, inline `F_ROH`, kinship
//! summary, optional OADP ancestry summary, per-site `GENO` & HWE, and optional trio Mendelian QC.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::{
    AnalyticsEngine as _, MAX_INLINE_KINSHIP_SAMPLES, QcOptions, QcReport, QcTrio, classify_ts_tv,
};
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, SexKaryotype, WindowId};

use crate::args_qc::{QcArgs, QcFormatArg};
use crate::cmd_analytics::{finish, set};
use crate::cmd_ancestry::{QcAncestryCall, project_qc_ancestry_oadp};
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, read, write_file};
use crate::cmd_stats_io::{
    RegionFilter, build_filtered_alleles_by_window, primary_autosome_contigs, site_span,
};
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::pedigree::Pedigree;
use crate::sample_lookup::SampleLookup;
use crate::selection::{SelectedAlleles, Tested, chosen_samples};
use crate::store_meta::StoreMeta;
use crate::subject_table::is_missing;

/// Executes single-pass `warptile qc`.
///
/// # Errors
/// Returns [`CoreError`] on invalid options, malformed pedigree/reference, or store read/write
/// errors.
#[expect(
    clippy::too_many_lines,
    reason = "single-pass QC driver with per-window base loading, ancestry, site, and trio outputs"
)]
pub async fn run_qc(args: &QcArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, args.min_gq.is_some());
    meta.ensure_samples_loaded()?;

    let modality = args.modality.map(ModalitySlot::from);
    let live = engine.live_subjects(modality)?;
    let live_count = live.len();
    let chosen = chosen_samples(&args.samples, &args.filter.group, &engine, &mut meta)?;
    let subjects = match chosen {
        Some(mut list) => {
            list.retain(|s| live.binary_search(s).is_ok());
            list
        }
        None => live,
    };
    if subjects.is_empty() {
        return Err(CoreError::Codec("no live samples found for qc".to_owned()));
    }
    let is_subset = subjects.len() < live_count;

    let region_filter = RegionFilter::parse_with_exclude(
        &args.regions,
        args.bed.as_deref(),
        args.exclude_bed.as_deref(),
        &meta,
    )?;
    let tested_ctx = args.min_depth.map(|d| Tested {
        everyone: subjects.clone(),
        by_status: None,
        min_depth: Some(d),
        technology: modality,
    });
    let selected = SelectedAlleles::find(
        &args.filter,
        None,
        warptile_analytics::GwasRegion::default(),
        tested_ctx.as_ref(),
        &engine,
        &mut meta,
    )?;
    let (allowed_alleles, region_scope) = if selected.is_some() {
        (
            build_filtered_alleles_by_window(
                selected.as_ref().map(SelectedAlleles::by_window),
                &region_filter,
                None,
                &mut meta,
            )?,
            None,
        )
    } else if region_filter.active {
        let contigs = meta.contigs.clone();
        let windows = region_filter.admitted_windows(&meta.region_sites()?, &contigs);
        (None, Some((region_filter.to_assume_hom_ref(), windows)))
    } else {
        (None, None)
    };
    let (region_intervals, region_windows) = region_scope.unzip();
    let exclude_intervals = if allowed_alleles.is_none() {
        region_filter.to_exclude_assume_hom_ref()
    } else {
        None
    };
    let primary_autosomes = (!args.all_contigs && !region_filter.active)
        .then(|| primary_autosome_contigs(&meta.contigs));
    let depth = args
        .min_depth
        .map(|d| depth_filter(&meta, d, subjects.iter().copied()))
        .transpose()?;
    let (subject_groups, group_names) = match args.group_by.as_deref() {
        Some(col) => {
            let (g, names) = resolve_qc_groups(col, &subjects, &meta)?;
            (Some(g), names)
        }
        None => (None, Vec::new()),
    };

    // Parse optional pedigree for inline trio Mendelian error checking (real FID + skipped count).
    let (trios, skipped_trios) = match &args.pedigree {
        Some(path) => load_qc_trios(path, &subjects, &meta)?,
        None => (Vec::new(), 0_u64),
    };

    if args.kinship && subjects.len() > MAX_INLINE_KINSHIP_SAMPLES {
        warn!(
            samples = subjects.len(),
            limit = MAX_INLINE_KINSHIP_SAMPLES,
            "skipping inline pairwise KING kinship in `warptile qc` above {MAX_INLINE_KINSHIP_SAMPLES} samples (reporting NA); use `warptile relatedness` for cohort-scale kinship"
        );
    }

    let need_site_labels =
        args.site_out.is_some() || args.format == QcFormatArg::Json || args.group_by.is_some();
    let options = QcOptions {
        subjects: subjects.clone(),
        modality,
        trios,
        roh_min_bp: args.roh_min_kb.saturating_mul(1_000),
        roh_min_sites: args.roh_min_sites,
        roh_max_gap_bp: args.roh_max_gap_kb.saturating_mul(1_000),
        compute_kinship: args.kinship,
        kinship_threshold: args.kinship_threshold,
        collect_sites: need_site_labels,
        allowed_alleles,
        region_intervals,
        exclude_intervals,
        region_windows: region_windows.map(|w| w.into_iter().collect()),
        primary_autosomes,
        depth_filter: depth,
        subject_groups,
        group_names: group_names.clone(),
        skip_zero_carrier_sites: is_subset,
    };

    // Stream REF/ALT bases per window on demand (never materializing the whole site index in RAM).
    let mut site_labels: SiteLabelMap = HashMap::new();
    let report = {
        let mut region_sites = meta.region_sites()?;
        let mut load_window_bases =
            |window: WindowId| -> Result<HashMap<AlleleUid, Option<bool>>, CoreError> {
                let blocks = region_sites.read_where(|w| w == window)?;
                let mut ts_tv_map = HashMap::new();
                if let Ok(block) = blocks.window(window) {
                    for site in block.sites()? {
                        if !region_filter.matches(window.contig, site.pos_0based, site_span(&site))
                        {
                            continue;
                        }
                        let cls = classify_ts_tv(&site.ref_bases, &site.alt_bases);
                        ts_tv_map.insert(site.allele_uid, cls);
                        if need_site_labels {
                            site_labels.insert(
                                site.allele_uid,
                                (
                                    String::from_utf8_lossy(&site.ref_bases).into_owned(),
                                    String::from_utf8_lossy(&site.alt_bases).into_owned(),
                                ),
                            );
                        }
                    }
                }
                Ok(ts_tv_map)
            };
        engine.single_pass_qc(&options, &mut load_window_bases)?
    };

    // Optional OADP ancestry reference projection summary (sharing `warptile ancestry` safeguards).
    let ancestry_map: BTreeMap<GlobalSubjectId, QcAncestryCall> =
        if let Some(ref_path) = &args.ancestry_reference {
            project_qc_ancestry_oadp(ref_path, &subjects, modality, &engine, &mut meta)?
        } else {
            BTreeMap::new()
        };

    // Write optional site QC and trio Mendelian QC tables.
    if let Some(site_path) = &args.site_out {
        write_file(
            site_path,
            &format_site_qc_tsv(&report, &group_names, &site_labels, &meta),
        )?;
    }
    if let Some(trio_path) = &args.trio_out {
        write_file(trio_path, &format_trio_qc_tsv(&report, &meta))?;
    }

    let stated_sex: Vec<String> = report
        .samples
        .iter()
        .map(|s| {
            match engine
                .subject_karyotype(s.subject)
                .unwrap_or(SexKaryotype::Unknown)
            {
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
                    "skipped_trios": skipped_trios,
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
            let mut payload = build_qc_json(
                &report,
                skipped_trios,
                &stated_sex,
                &ancestry_map,
                &site_labels,
                &meta,
            );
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

fn load_qc_trios(
    path: &Path,
    subjects: &[GlobalSubjectId],
    meta: &StoreMeta,
) -> Result<(Vec<QcTrio>, u64), CoreError> {
    let text = read(path)?;
    let ped = Pedigree::read(&text)?;
    // Parse real FID column (column 0) per IID (column 1).
    let mut fid_by_iid: HashMap<&str, &str> = HashMap::new();
    for raw in text.lines() {
        let trimmed = raw.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut fields = trimmed.split_ascii_whitespace();
        if let (Some(fid), Some(iid)) = (fields.next(), fields.next()) {
            fid_by_iid.insert(iid, fid);
        }
    }
    let lookup = SampleLookup::new(meta, subjects);
    let subject_to_idx: HashMap<GlobalSubjectId, u32> = subjects
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| Some((s, u32::try_from(i).ok()?)))
        .collect();
    let mut trios = Vec::new();
    let mut skipped = 0_u64;
    for (child_name, parents) in ped.children() {
        let [Some(father_name), Some(mother_name)] = parents else {
            skipped = skipped.saturating_add(1);
            continue;
        };
        // Propagate SampleLookup errors (e.g. ambiguous IDs) rather than swallowing them.
        let c_sub = lookup.resolve(child_name).map_err(CoreError::Codec)?;
        let f_sub = lookup.resolve(father_name).map_err(CoreError::Codec)?;
        let m_sub = lookup.resolve(mother_name).map_err(CoreError::Codec)?;
        let (Some(c_sub), Some(f_sub), Some(m_sub)) = (c_sub, f_sub, m_sub) else {
            skipped = skipped.saturating_add(1);
            continue;
        };
        if let (Some(&c_idx), Some(&f_idx), Some(&m_idx)) = (
            subject_to_idx.get(&c_sub),
            subject_to_idx.get(&f_sub),
            subject_to_idx.get(&m_sub),
        ) {
            let fid = fid_by_iid.get(child_name).copied().unwrap_or(child_name);
            trios.push(QcTrio {
                family_id: fid.to_owned(),
                child_idx: c_idx,
                father_idx: f_idx,
                mother_idx: m_idx,
            });
        } else {
            skipped = skipped.saturating_add(1);
        }
    }
    Ok((trios, skipped))
}

fn format_sample_qc_tsv(
    report: &QcReport,
    stated_sex: &[String],
    ancestry: &BTreeMap<GlobalSubjectId, QcAncestryCall>,
    meta: &StoreMeta,
) -> String {
    let mut out = String::from(
        "SAMPLE\tN_SITES\tN_CALLED\tN_MISSING\tCALL_RATE\tF_MISS\tN_HOM_REF\tN_HET\tN_HOM_ALT\tN_TS\tN_TV\tTI_TV\tHET_HOM\tN_SINGLETONS\tINBREEDING_F\tX_F\tSEX_STATED\tSEX_INFERRED\tSEX_CONCORDANT\tROH_SEGMENTS\tROH_KB\tF_ROH\tMAX_KINSHIP\tN_RELATIVES\tANCESTRY\tANCESTRY_PROB\tANCESTRY_BASIS\n",
    );
    for (s, stated) in report.samples.iter().zip(stated_sex) {
        let sample = name_of(meta, s.subject);
        let concordant = sex_concordant(stated, &s.inferred_sex);
        let (anc_lbl, anc_prob, anc_basis) =
            ancestry
                .get(&s.subject)
                .map_or(("NA".to_owned(), "NA".to_owned(), "NA"), |call| {
                    let prob_s = call
                        .probability
                        .map_or_else(|| "NA".to_owned(), |p| format!("{p:.4}"));
                    (call.group.clone(), prob_s, call.basis)
                });
        let n_rel_s = s
            .n_relatives
            .map_or_else(|| "NA".to_owned(), |r| r.to_string());
        let _ = writeln!(
            out,
            "{sample}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{stated}\t{}\t{concordant}\t{}\t{:.2}\t{:.6}\t{}\t{n_rel_s}\t{anc_lbl}\t{anc_prob}\t{anc_basis}",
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
        );
    }
    out
}

fn format_site_qc_tsv(
    report: &QcReport,
    group_names: &[String],
    site_labels: &SiteLabelMap,
    meta: &StoreMeta,
) -> String {
    let mut out = String::from(
        "CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tN_CALLED\tN_MISSING\tCALL_RATE\tGENO\tN_HOM_REF\tN_HET\tN_HOM_ALT\tHWE_MID_P\tINBREEDING_F",
    );
    if !group_names.is_empty() {
        for name in group_names {
            let _ = write!(out, "\tCR_{name}");
        }
        out.push_str("\tMAX_CR_DIFF\tDIFF_MISS_P");
    }
    out.push('\n');
    for site in &report.sites {
        let chrom = meta.contigs.name_or_fallback(site.contig);
        let (ref_s, alt_s) = site_labels
            .get(&site.allele_uid)
            .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
        let hwe_s = site
            .hwe_mid_p
            .map_or_else(|| "NA".to_owned(), |p| format!("{p:.6e}"));
        let _ = write!(
            out,
            "{chrom}\t{}\t{ref_s}\t{alt_s}\t{}\t{}\t{:.6}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{hwe_s}\t{}",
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
            fmt_opt(site.inbreeding_f),
        );
        if !group_names.is_empty() {
            for &cr in &site.group_call_rates {
                if cr.is_finite() {
                    let _ = write!(out, "\t{cr:.6}");
                } else {
                    out.push_str("\tNA");
                }
            }
            let p_s = site
                .diff_miss_p
                .map_or_else(|| "NA".to_owned(), |p| format!("{p:.6e}"));
            let _ = write!(out, "\t{}\t{p_s}", fmt_opt(site.max_call_rate_diff));
        }
        out.push('\n');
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
    skipped_trios: u64,
    stated_sex: &[String],
    ancestry: &BTreeMap<GlobalSubjectId, QcAncestryCall>,
    site_labels: &SiteLabelMap,
    meta: &StoreMeta,
) -> Value {
    let samples: Vec<Value> = report
        .samples
        .iter()
        .zip(stated_sex)
        .map(|(s, stated)| {
            let anc = ancestry.get(&s.subject);
            let mut m = serde_json::to_value(s).unwrap_or_else(|_| json!({}));
            if let Some(obj) = m.as_object_mut() {
                obj.insert("sample".to_owned(), json!(name_of(meta, s.subject)));
                obj.insert("subject_id".to_owned(), json!(s.subject.0));
                obj.insert("sex_stated".to_owned(), json!(stated));
                obj.insert("sex_inferred".to_owned(), json!(s.inferred_sex));
                obj.insert(
                    "sex_concordant".to_owned(),
                    json!(sex_concordant(stated, &s.inferred_sex)),
                );
                obj.insert("ancestry".to_owned(), json!(anc.map(|c| c.group.as_str())));
                obj.insert(
                    "ancestry_prob".to_owned(),
                    json!(anc.and_then(|c| c.probability)),
                );
                obj.insert("ancestry_basis".to_owned(), json!(anc.map(|c| c.basis)));
            }
            m
        })
        .collect();
    let sites: Vec<Value> = report
        .sites
        .iter()
        .map(|site| {
            let (r, a) = site_labels
                .get(&site.allele_uid)
                .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
            let mut row = json!({
                "chrom": meta.contigs.name_or_fallback(site.contig),
                "pos": u64::from(site.pos_0based) + 1, "ref": r, "alt": a,
                "ac": site.ac, "an": site.an, "af": site.af,
                "n_called": site.n_called, "n_missing": site.n_missing,
                "call_rate": site.call_rate, "geno_miss": site.geno_miss,
                "n_hom_ref": site.n_hom_ref, "n_het": site.n_het, "n_hom_alt": site.n_hom_alt,
                "hwe_mid_p": site.hwe_mid_p, "inbreeding_f": site.inbreeding_f,
            });
            if !site.group_call_rates.is_empty()
                && let Some(obj) = row.as_object_mut()
            {
                obj.insert("group_call_rates".to_owned(), json!(site.group_call_rates));
                obj.insert(
                    "max_call_rate_diff".to_owned(),
                    json!(site.max_call_rate_diff),
                );
                obj.insert("diff_miss_p".to_owned(), json!(site.diff_miss_p));
            }
            row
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
    let mut payload = json!({
        "summary": {
            "samples": report.samples.len(),
            "total_sites": report.total_sites,
            "autosomal_sites": report.autosomal_sites,
            "autosomal_covered_bp": report.autosomal_covered_bp,
            "x_sites": report.x_sites,
            "y_sites": report.y_sites,
            "trios": report.trios.len(),
            "skipped_trios": skipped_trios,
            "kinship_pairs_above_threshold": report.kinship_pairs_above_threshold,
        },
        "samples": samples,
        "sites": sites,
        "trios": trios,
    });
    if !report.groups.is_empty()
        && let Some(obj) = payload.as_object_mut()
    {
        obj.insert("groups".to_owned(), json!(report.groups));
    }
    payload
}

fn resolve_qc_groups(
    col: &str,
    subjects: &[GlobalSubjectId],
    meta: &StoreMeta,
) -> Result<(Vec<Option<u32>>, Vec<String>), CoreError> {
    let mut name_to_id: BTreeMap<String, u32> = BTreeMap::new();
    let raw_labels: Vec<Option<String>> = subjects
        .iter()
        .map(|&s| {
            let val = meta
                .samples
                .get(s.0)
                .and_then(|sample| sample.attribute(col))
                .filter(|v| !is_missing(v))
                .map(str::to_owned);
            if let Some(ref v) = val {
                name_to_id.entry(v.clone()).or_insert(0);
            }
            val
        })
        .collect();
    if name_to_id.is_empty() {
        return Err(CoreError::Codec(format!(
            "no sample has a value for --group-by column {col:?}"
        )));
    }
    let mut names = Vec::with_capacity(name_to_id.len());
    for (idx, (name, slot)) in name_to_id.iter_mut().enumerate() {
        *slot = u32::try_from(idx).unwrap_or(u32::MAX);
        names.push(name.clone());
    }
    let ids = raw_labels
        .into_iter()
        .map(|l| l.and_then(|v| name_to_id.get(&v).copied()))
        .collect();
    Ok((ids, names))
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
