//! `warptile export`: single-callset `VCF`/`BCF`/Arrow and cohort `VCF`/`BCF`/`PGEN`/Arrow/`VCZ`.

use std::fs::File;
use std::io::{self, Seek as _, Write as _};
use std::path::Path;

use rayon::prelude::*;
use serde_json::json;
use tracing::warn;
use warptile_capsule::WarpCapsuleReader;
use warptile_catalog::{
    CallsetStatus, GenotypeCell, GenotypePlanes, GwasRegion, LocusQueryResult, WarptileEngine,
};
use warptile_core::{CallsetId, ConsequenceClass, CoreError, EnvelopeCryptor, SexKaryotype};
use warptile_io::{
    ArrowColumn, ArrowProjectionConfig, CallsetExport, CohortSample, CohortVariantSite,
    CohortVcfFormat, CohortVcfOptions, CohortVcfWriter, PgenGenotype, PgenIndex, PgenSample,
    PgenSiteMeta, SiteList, VcfExportOptions, call_width, encode_pgen_planes,
    project_capsule_to_record_batch, project_locus_results_to_record_batch,
    record_batch_to_json_string, write_psam, write_pvar_header, write_pvar_row,
};

use crate::args_export::{ExportArgs, ExportFormatArg};
use crate::cmd_export_vcz::run_export_vcz;
use crate::cmd_export_vrs::export_vrs;
use crate::cmd_write::open_store_for_read;
use crate::cohort_names::load_wanted;
use crate::cohort_scan::{CohortScope, count_every_call, select_sites, site_query};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::output::{OutputFile, is_bgzf_name, is_stdout, with_suffix};
use crate::selection::SelectedAlleles;
use crate::slot_view;
use crate::store_meta::StoreMeta;

/// Stated in every cohort genotype export.
pub const PHASE_NOTE: &str =
    "as in the source; data compacted before tiles kept phase is unphased; no phase sets";

/// Stated for callsets of bulk loads made before site lists existed.
const RUNS_NOTE: &str = "the sites inside hom-ref runs are not listed, because the store was \
    bulk-loaded by an older version; load the source file again for a complete export";

/// Stated when a store without capsules exports a single callset.
const TILES_NOTE: &str = "tiles: one record per allele, only fields kept by the storage profile";

/// Executes `warptile export`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for option combinations a format cannot honour, and propagates
/// capsule, scan, encoding and write errors. A failed export leaves an existing output unchanged.
pub async fn run_export(args: &ExportArgs) -> Result<serde_json::Value, CoreError> {
    check_options(args)?;
    let (mut engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    // Before the policy changes, so that the expression means the same as in `query`.
    let annotation = args.annotation.as_deref();
    let region = GwasRegion::default();
    let selected =
        SelectedAlleles::find(&args.filter, annotation, region, None, &engine, &mut meta)?;
    let chosen = selected.as_ref();
    count_every_call(&mut engine);
    warn_about_basis(&engine, false);
    if args.callset_id.is_none() {
        warn_if_unused(&meta, "cohort exports have")?;
    }
    let cryptor: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    if args.callset_id.is_some() && !engine.storage_profile().is_locus_only() {
        meta.ensure_headers_loaded()?;
    } else {
        meta.ensure_alleles_loaded()?;
        if args.filter.group.is_empty() {
            let groups = meta.saved_groups().read()?.into_iter();
            let groups = groups.map(|group| group.name).collect();
            let live = engine.live_subjects(None)?;
            load_wanted(&mut meta.samples, &args.samples, &live, &groups)?;
        } else {
            meta.ensure_samples_loaded()?;
        }
    }
    let mut status = match (args.format, args.callset_id) {
        (ExportFormatArg::Vcf | ExportFormatArg::Bcf, Some(cid)) => {
            export_callset(&engine, &meta, cryptor, args, CallsetId(cid)).await
        }
        (ExportFormatArg::Vcf | ExportFormatArg::Bcf, None) => {
            export_cohort(&engine, &meta, args, chosen)
        }
        (ExportFormatArg::ArrowJson, _) => {
            export_arrow_json(&engine, &meta, cryptor, args, chosen).await
        }
        (ExportFormatArg::Pgen, _) => export_pgen(&engine, &meta, args, chosen),
        (ExportFormatArg::Vrs, _) => export_vrs(&meta, args, chosen),
        (ExportFormatArg::Vcz, _) => run_export_vcz(&engine, &meta, args, chosen),
    }?;
    if let Some(selected) = chosen {
        let sites = select_sites(&meta, &args.regions, None)?;
        selected.describe(&mut status, sites.iter().map(|s| &s.allele_uid));
    }
    state_basis(&engine, &mut status);
    Ok(status)
}

/// Rejects options that the chosen format would otherwise ignore.
fn check_options(args: &ExportArgs) -> Result<(), CoreError> {
    let format = args.format;
    let vcf = matches!(format, ExportFormatArg::Vcf | ExportFormatArg::Bcf);
    let arrow = format == ExportFormatArg::ArrowJson;
    let vcz = format == ExportFormatArg::Vcz;
    let vrs = format == ExportFormatArg::Vrs;
    if args.callset_id.is_some() && args.filter.expression.is_some() {
        return Err(CoreError::Codec(
            "--where selects alleles of a cohort export; use --samples instead of --callset-id for \
             one sample"
                .to_owned(),
        ));
    }
    let ignored = [
        ("--callset-id", args.callset_id.is_some(), vcf || arrow),
        ("--sites-only", args.sites_only, vcf),
        ("--no-index", args.no_index, vcf),
        ("--samples", !args.samples.is_empty(), !arrow && !vrs),
        ("--reference", args.reference.is_some(), vrs),
        ("--consequence", !args.consequence.is_empty(), arrow),
        ("--fields", !args.fields.is_empty(), arrow),
        ("--bitround", args.bitround.is_some(), vcz),
        ("--output -", is_stdout(&args.output), vcf || arrow || vrs),
    ];
    for (option, given, supported) in ignored {
        if given && !supported {
            return Err(CoreError::Codec(format!(
                "{option} is not supported by --format {}",
                match format {
                    ExportFormatArg::Vcf => "vcf",
                    ExportFormatArg::Bcf => "bcf",
                    ExportFormatArg::ArrowJson => "arrow-json",
                    ExportFormatArg::Pgen => "pgen",
                    ExportFormatArg::Vcz => "vcz",
                    ExportFormatArg::Vrs => "vrs",
                }
            )));
        }
    }
    Ok(())
}

fn vcf_format(args: &ExportArgs) -> CohortVcfFormat {
    let compressed = is_bgzf_name(&args.output);
    match args.format {
        ExportFormatArg::Bcf => CohortVcfFormat::Bcf,
        _ if compressed => CohortVcfFormat::VcfGz,
        _ => CohortVcfFormat::Vcf,
    }
}

const fn format_label(format: CohortVcfFormat) -> &'static str {
    match format {
        CohortVcfFormat::Vcf | CohortVcfFormat::VcfGz => "vcf",
        CohortVcfFormat::Bcf => "bcf",
    }
}

/// Whether an index goes beside the output, which must be a compressed file for that.
fn wants_index(args: &ExportArgs, format: CohortVcfFormat, out: &OutputFile) -> bool {
    !args.no_index && format != CohortVcfFormat::Vcf && out.is_regular()
}

fn state_index(status: &mut serde_json::Map<String, serde_json::Value>, index: Option<&Path>) {
    if index.is_none() {
        warn!("no index was written, because the records are not sorted by position");
    }
    let index = index.map(|path| path.display().to_string());
    status.insert("index".to_owned(), json!(index));
}

async fn export_callset(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &ExportArgs,
    callset: CallsetId,
) -> Result<serde_json::Value, CoreError> {
    if engine.storage_profile().is_locus_only() {
        let stored = engine.callset(callset);
        // Of an erased callset, nothing is left to look for.
        if !stored.is_some_and(|c| c.status.is_set_aside()) {
            return export_callset_from_tiles(engine, meta, args, callset);
        }
        let (view, meta) = slot_view::alone(engine, meta, callset).await?;
        return export_callset_from_tiles(&view, &meta, args, callset);
    }
    let bytes = engine.read_callset_capsule(callset).await?;
    let data = WarpCapsuleReader::open(&bytes, cryptor)?.read_all()?;
    let template = meta
        .headers
        .get(&data.header_template_sha256)
        .ok_or_else(|| CoreError::NotFound("header template for callset".to_owned()))?;
    let format = vcf_format(args);
    let list = data
        .site_calls
        .as_ref()
        .map(|calls| meta.site_lists().read(calls.list_id()))
        .transpose()?;
    let sites = list.as_deref().map(SiteList::open).transpose()?;
    let lacks_sites = sites.is_none() && data.ref_blocks.iter().any(|b| b.attrs.sites_only);
    if lacks_sites {
        warn!("callset {}: {RUNS_NOTE}", callset.0);
    }
    let mut out = OutputFile::create(&args.output)?;
    let export = CallsetExport {
        data: &data,
        template,
        contigs: &meta.contigs,
        options: VcfExportOptions::default(),
        sites: sites.as_ref(),
    };
    let with_index = wants_index(args, format, &out);
    let index = if with_index {
        export.write_with_index(&mut out, format)?
    } else {
        export.write(&mut out, format)?;
        None
    };
    let index = out.commit_indexed(&args.output, index.as_ref())?;
    let mut status = json!({
        "status": "exported",
        "format": format_label(format),
        "scope": "callset",
        "callset_id": callset.0,
        "records": data.records.len(),
        "ref_blocks": data.ref_blocks.len(),
        "output": args.output.display().to_string(),
    });
    if let Some(map) = status.as_object_mut() {
        if let Some(sites) = &sites {
            map.insert("sites".to_owned(), json!(sites.lines()));
        }
        if with_index {
            state_index(map, index.as_deref());
        }
        if lacks_sites {
            map.insert("warning".to_owned(), json!(RUNS_NOTE));
        }
    }
    Ok(status)
}

/// Exports the subject of `callset` from the tiles, for stores without capsules.
fn export_callset_from_tiles(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &ExportArgs,
    callset: CallsetId,
) -> Result<serde_json::Value, CoreError> {
    let subject = engine
        .callset(callset)
        .filter(|c| c.status == CallsetStatus::Active)
        .ok_or_else(|| CoreError::NotFound(format!("active callset {}", callset.0)))?
        .subject;
    let others = engine.callsets_for_subject(subject).into_iter();
    let others = others.filter_map(|id| engine.callset(id));
    let others = others.filter(|c| c.status == CallsetStatus::Active);
    if others.count() > 1 {
        return Err(CoreError::Codec(format!(
            "subject {} has several callsets, which a store without capsules cannot tell apart; \
             export the subject with --samples instead of --callset-id",
            subject.0
        )));
    }
    let mut scope = CohortScope::resolve(engine, meta, args, None)?;
    scope.samples.retain(|s| s.subject == subject);
    if scope.samples.is_empty() {
        return Err(CoreError::NotFound(format!(
            "germline genotypes of callset {}",
            callset.0
        )));
    }
    let mut status = write_cohort(engine, meta, args, &scope)?;
    if let Some(map) = status.as_object_mut() {
        map.insert("callset_id".to_owned(), json!(callset.0));
        map.insert("source".to_owned(), json!(TILES_NOTE));
    }
    Ok(status)
}

fn export_cohort(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &ExportArgs,
    selected: Option<&SelectedAlleles>,
) -> Result<serde_json::Value, CoreError> {
    write_cohort(
        engine,
        meta,
        args,
        &CohortScope::resolve(engine, meta, args, selected)?,
    )
}

fn write_cohort(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &ExportArgs,
    scope: &CohortScope<'_>,
) -> Result<serde_json::Value, CoreError> {
    let options = CohortVcfOptions {
        format: vcf_format(args),
        genotypes: !args.sites_only,
        // GT-only stores hold a constant placeholder instead of a genotype quality.
        quality: !engine.storage_profile().is_gt_only(),
    };
    let columns = scope
        .samples
        .iter()
        .map(|s| CohortSample {
            name: s.name.clone(),
            karyotype: s.karyotype,
        })
        .collect();
    let out = OutputFile::create(&args.output)?;
    let with_index = wants_index(args, options.format, &out);
    let mut writer = CohortVcfWriter::create(
        out,
        &meta.contigs,
        &scope.sites,
        columns,
        options,
        engine.par_intervals().clone(),
    )?;
    if with_index {
        writer = writer.with_index(&scope.sites);
    }
    scope.write_to(engine, &mut writer)?;
    let (out, records, index) = writer.finish_with_index()?;
    let index = out.commit_indexed(&args.output, index.as_ref())?;
    let mut status = json!({
        "status": "exported",
        "format": format_label(options.format),
        "scope": "cohort",
        "sites": scope.sites.len(),
        "records": records,
        "samples": scope.samples.len(),
        "genotypes": options.genotypes,
        "output": args.output.display().to_string(),
    });
    if let Some(map) = status.as_object_mut() {
        if with_index {
            state_index(map, index.as_deref());
        }
        if options.genotypes {
            map.insert("phase".to_owned(), json!(PHASE_NOTE));
        }
    }
    Ok(status)
}

async fn export_arrow_json(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &ExportArgs,
    selected: Option<&SelectedAlleles>,
) -> Result<serde_json::Value, CoreError> {
    let ann_table = meta.load_merged_annotations()?;
    let ann_opt = (!ann_table.is_empty()).then_some(&ann_table);
    let mut config = if !args.fields.is_empty() {
        ArrowProjectionConfig {
            columns: parse_arrow_columns(&args.fields)?,
            consequence_filter: None,
            require_all_consequences: false,
        }
    } else if args.callset_id.is_some() {
        ArrowProjectionConfig::default_callset()
    } else {
        ArrowProjectionConfig::cohort_summary()
    };
    if !args.consequence.is_empty() {
        let classes = args
            .consequence
            .iter()
            .copied()
            .map(ConsequenceClass::from)
            .collect();
        config = config.with_consequences(classes);
    }
    let batch = if let Some(cid) = args.callset_id {
        if engine.storage_profile().is_locus_only() {
            return Err(CoreError::Codec(format!(
                "a store with profile {} cannot export a callset as arrow-json, because it does not \
                 have the lines of the file; use --format vcf or bcf",
                engine.storage_profile().as_str()
            )));
        }
        let bytes = engine.read_callset_capsule(CallsetId(cid)).await?;
        let data = WarpCapsuleReader::open(&bytes, cryptor)?.read_all()?;
        project_capsule_to_record_batch(&data, &meta.contigs, ann_opt, &config)?
    } else {
        let rows: Vec<(CohortVariantSite, LocusQueryResult)> =
            select_sites(meta, &args.regions, selected)?
                .par_iter()
                .map(|site| Ok((site.clone(), engine.query_locus_an(&site_query(site))?)))
                .collect::<Result<_, CoreError>>()?;
        project_locus_results_to_record_batch(&rows, &meta.contigs, ann_opt, &config)?
    };
    let mut out = OutputFile::create(&args.output)?;
    out.write_all(record_batch_to_json_string(&batch)?.as_bytes())
        .map_err(|e| write_error(&args.output, &e))?;
    out.commit()?;
    Ok(json!({
        "status": "exported",
        "format": "arrow-json",
        "rows": batch.num_rows(),
        "columns": batch.num_columns(),
        "output": args.output.display().to_string(),
    }))
}

fn write_error(path: &Path, e: &io::Error) -> CoreError {
    CoreError::Storage(format!("write {}: {e}", path.display()))
}

/// Writes one biallelic hardcall row per allele. Records are spooled to an unnamed temporary file
/// because the `.pgen` header in front of them needs every record length.
fn export_pgen(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &ExportArgs,
    selected: Option<&SelectedAlleles>,
) -> Result<serde_json::Value, CoreError> {
    let scope = CohortScope::resolve(engine, meta, args, selected)?;
    let sample_ct = u32::try_from(scope.samples.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample count (u32)",
    })?;
    let mut index = PgenIndex::new(sample_ct)?;
    let mut pgen = OutputFile::create(&with_suffix(&args.output, ".pgen"))?;
    let mut pvar = OutputFile::create(&with_suffix(&args.output, ".pvar"))?;
    let mut psam = OutputFile::create(&with_suffix(&args.output, ".psam"))?;
    let spool_dir = args
        .output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let mut spool: File =
        tempfile::tempfile_in(spool_dir).map_err(|e| write_error(spool_dir, &e))?;

    let samples: Vec<PgenSample> = scope
        .samples
        .iter()
        .map(|s| PgenSample::new(s.name.clone(), s.karyotype))
        .collect();
    write_psam(&mut psam, &samples)?;
    write_pvar_header(&mut pvar)?;
    let pseudoautosomal = engine.par_intervals().clone();
    let encode = |site: &CohortVariantSite, planes: &mut GenotypePlanes| {
        let kind = meta.contigs.ploidy_kind(site.contig);
        for (column, cell) in std::mem::take(&mut planes.one_copy) {
            let sample = usize::try_from(column)
                .ok()
                .and_then(|c| scope.samples.get(c));
            let width = call_width(
                (sample.map_or(SexKaryotype::Unknown, |s| s.karyotype), kind),
                site.pos_0based,
                (cell.ploidy, cell.phase.one_copy()),
                &pseudoautosomal,
            );
            match pgen_code(cell, width) {
                PgenGenotype::HomRef => planes.set_haploid(column, false),
                PgenGenotype::HomAlt => planes.set_haploid(column, true),
                PgenGenotype::Het | PgenGenotype::Missing => {}
            }
        }
        encode_pgen_planes(sample_ct, planes)
    };
    scope.for_each_made_batch(engine, encode, |sites, records| {
        for (site, (vrtype, payload)) in sites.iter().zip(records) {
            index.push(vrtype, payload.len())?;
            spool
                .write_all(&payload)
                .map_err(|e| write_error(&args.output, &e))?;
            write_pvar_row(
                &mut pvar,
                &PgenSiteMeta::new(
                    meta.contigs.name_or_fallback(site.contig),
                    site.pos_0based.saturating_add(1),
                    site.record_id.as_deref().unwrap_or("."),
                    String::from_utf8_lossy(&site.ref_bases),
                    String::from_utf8_lossy(&site.alt_bases),
                ),
            )?;
        }
        Ok(())
    })?;
    pgen.write_all(&index.header()?)
        .and_then(|()| spool.rewind())
        .and_then(|()| io::copy(&mut spool, &mut pgen))
        .map_err(|e| write_error(&args.output, &e))?;
    psam.commit()?;
    pvar.commit()?;
    pgen.commit()?;
    Ok(json!({
        "status": "exported",
        "format": "pgen",
        "samples": scope.samples.len(),
        "variants": scope.sites.len(),
        "phase": PHASE_NOTE,
        "half_calls": "missing",
        "output_prefix": args.output.display().to_string(),
    }))
}

/// Hardcall for one allele. A hardcall cannot hold part of a genotype, so half-calls and mixed
/// calls above two copies are missing. Other `ALT` alleles count as zero copies of this one.
fn pgen_code(cell: GenotypeCell, width: u8) -> PgenGenotype {
    match (cell.ploidy, cell.dosage) {
        (0, _) => PgenGenotype::Missing,
        (ploidy, _) if ploidy < width || cell.star >= ploidy => PgenGenotype::Missing,
        (_, 0) => PgenGenotype::HomRef,
        (ploidy, dosage) if dosage >= ploidy => PgenGenotype::HomAlt,
        (2, _) => PgenGenotype::Het,
        _ => PgenGenotype::Missing,
    }
}

fn parse_arrow_columns(fields: &[String]) -> Result<Vec<ArrowColumn>, CoreError> {
    let mut cols = Vec::with_capacity(fields.len());
    for raw in fields {
        let col = match raw.trim().to_ascii_lowercase().as_str() {
            "contig" => ArrowColumn::Contig,
            "pos" | "pos_0based" => ArrowColumn::Pos0Based,
            "allele_uid" | "uid" => ArrowColumn::AlleleUidHex,
            "subject" | "subject_id" => ArrowColumn::SubjectId,
            "dosage" => ArrowColumn::Dosage,
            "gt" => ArrowColumn::Gt,
            "filter" => ArrowColumn::Filter,
            "pass" => ArrowColumn::Pass,
            "gq" => ArrowColumn::Gq,
            "dp" => ArrowColumn::Dp,
            "vaf" => ArrowColumn::Vaf,
            "ps" => ArrowColumn::PhaseSet,
            "m5mc" => ArrowColumn::M5mc,
            "m5hmc" => ArrowColumn::M5hmc,
            "ac" => ArrowColumn::Ac,
            "an_non_star" => ArrowColumn::AnNonStar,
            "star_ac" => ArrowColumn::StarAc,
            "hom_alt" => ArrowColumn::HomAlt,
            "consequence" => ArrowColumn::Consequence,
            other => {
                return Err(CoreError::Codec(format!(
                    "unknown Arrow export field {other:?}"
                )));
            }
        };
        if !cols.contains(&col) {
            cols.push(col);
        }
    }
    Ok(cols)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hardcalls_hold_whole_genotypes_only() {
        use PgenGenotype::{Het, HomAlt, HomRef, Missing};
        // (called copies, `*` copies, copies of this ALT, expected copies) -> hardcall
        for (ploidy, star, dosage, width, expected) in [
            (0, 0, 0, 2, Missing),
            (2, 0, 0, 2, HomRef),
            (2, 0, 1, 2, Het),
            (2, 0, 2, 2, HomAlt),
            (1, 0, 1, 2, Missing), // ./1
            (1, 0, 0, 2, Missing), // ./0
            (1, 0, 1, 1, HomAlt),
            (1, 0, 0, 1, HomRef),
            (2, 2, 0, 2, Missing), // */*
            (2, 1, 1, 2, Het),     // */1
            (3, 0, 1, 3, Missing),
            (3, 0, 3, 3, HomAlt),
        ] {
            let cell = GenotypeCell {
                ploidy,
                star,
                dosage,
                ..GenotypeCell::default()
            };
            assert_eq!(pgen_code(cell, width), expected, "{cell:?} of {width}");
        }
    }
}
