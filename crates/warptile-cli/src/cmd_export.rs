//! `warptile export`: single-callset `VCF`/`BCF`/Arrow and cohort `VCF`/`BCF`/`PGEN`/Arrow/`VCZ`.

use std::io::{self, BufReader, BufWriter, Seek as _, Write as _};
use std::path::Path;

use serde_json::json;
use tracing::warn;
use warptile_analytics::GwasRegion;
use warptile_capsule::{VcfHeaderTemplate, WarpCapsuleReader};
use warptile_catalog::{CallsetStatus, GenotypeCell, GenotypePlanes, WarptileEngine};
use warptile_core::{CallsetId, ContigId, CoreError, EnvelopeCryptor, SexKaryotype};
use warptile_io::{
    CallsetExport, CohortSample, CohortVariantSite, CohortVcfFormat, CohortVcfOptions,
    CohortVcfWriter, IndexFormat, PgenGenotype, PgenIndex, PgenSample, PgenSiteMeta, SiteList,
    VcfExportOptions, call_width, canonical_human_contig_id, encode_pgen_planes, write_psam,
    write_pvar_header, write_pvar_row,
};

use crate::args_export::{ExportArgs, ExportFormatArg, WriteIndexArg};
use crate::cmd_coverage::depth_filter;
use crate::cmd_export_arrow::export_arrow;
use crate::cmd_export_vcz::run_export_vcz;
use crate::cmd_export_vrs::export_vrs;
use crate::cmd_migrate_export::try_run_v9_lazy_region_export;
use crate::cmd_write::open_store_for_read;
use crate::cohort_scan::{CohortScope, count_every_call, select_sites};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::output::{OutputFile, is_bgzf_name, is_stdout, with_suffix};
use crate::selection::{SelectedAlleles, Tested};
use crate::slot_view;
use crate::store_meta::StoreMeta;
use crate::store_open::DEFAULT_COORD_SYSTEM;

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
    if let Some(status) = Box::pin(try_run_v9_lazy_region_export(args)).await? {
        return Ok(status);
    }
    let (mut engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    // Before the policy changes, so that the expression means the same as in `query`.
    let annotation = args.annotation.as_deref();
    let region = GwasRegion::default();
    let tested_ctx = match args.min_depth {
        Some(d) => {
            let live = engine.live_subjects(None)?;
            let _ = depth_filter(&meta, d, live.iter().copied())?;
            Some(Tested {
                everyone: live,
                by_status: None,
                min_depth: Some(d),
                technology: None,
            })
        }
        None => None,
    };
    let selected = SelectedAlleles::find(
        &args.filter,
        annotation,
        region,
        tested_ctx.as_ref(),
        &engine,
        &mut meta,
    )?;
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
        meta.ensure_samples_loaded()?;
        // They only confirm the assembly, so that an export without names does not need them.
        let _ = meta.ensure_headers_loaded();
    }
    let mut status = match (args.format, args.callset_id) {
        (ExportFormatArg::Vcf | ExportFormatArg::Bcf, Some(cid)) => {
            export_callset(&engine, &meta, cryptor, args, CallsetId(cid)).await
        }
        (ExportFormatArg::Vcf | ExportFormatArg::Bcf, None) => {
            export_cohort(&engine, &meta, args, chosen)
        }
        (ExportFormatArg::ArrowJson | ExportFormatArg::Parquet | ExportFormatArg::ArrowIpc, _) => {
            export_arrow(&engine, &meta, cryptor, args, chosen).await
        }
        (ExportFormatArg::Pgen, _) => export_pgen(&engine, &meta, args, chosen),
        (ExportFormatArg::Vrs | ExportFormatArg::VrsJsonl, _) => export_vrs(&meta, args, chosen),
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
    let arrow = matches!(
        format,
        ExportFormatArg::ArrowJson | ExportFormatArg::Parquet | ExportFormatArg::ArrowIpc
    );
    let vcz = format == ExportFormatArg::Vcz;
    let vrs = matches!(format, ExportFormatArg::Vrs | ExportFormatArg::VrsJsonl);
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
        ("--split-alleles", args.split_alleles, vcf),
        ("--no-index", args.no_index, vcf),
        ("--write-index", args.write_index.is_some(), vcf),
        ("--samples", !args.samples.is_empty(), !arrow && !vrs),
        ("--reference", args.reference.is_some(), vrs),
        ("--precise-symbolic", args.precise_symbolic, vrs),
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
                    ExportFormatArg::Parquet => "parquet",
                    ExportFormatArg::ArrowIpc => "arrow-ipc",
                    ExportFormatArg::Pgen => "pgen",
                    ExportFormatArg::Vcz => "vcz",
                    ExportFormatArg::Vrs => "vrs",
                    ExportFormatArg::VrsJsonl => "vrs-jsonl",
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

/// Resolves the requested sibling index format (`None` when disabled or default plain text / stdout).
///
/// Fails closed if the user explicitly passed `--write-index auto|tbi|csi` on an uncompressed
/// `.vcf` or non-regular output (stdout/FIFO) that cannot be indexed.
fn requested_index(
    args: &ExportArgs,
    format: CohortVcfFormat,
    out: &OutputFile,
) -> Result<Option<IndexFormat>, CoreError> {
    if args.no_index || matches!(args.write_index, Some(WriteIndexArg::None)) {
        return Ok(None);
    }
    if format == CohortVcfFormat::Vcf || !out.is_regular() {
        if args.write_index.is_some() {
            return Err(CoreError::Codec(
                "--write-index requires a BGZF-compressed output file (.vcf.gz or .bcf) written \
                 to a regular file path (not plain uncompressed .vcf or stdout)"
                    .to_owned(),
            ));
        }
        return Ok(None);
    }
    Ok(Some(
        match args.write_index.unwrap_or(WriteIndexArg::Auto) {
            WriteIndexArg::Auto => IndexFormat::Auto,
            WriteIndexArg::Tbi => IndexFormat::Tbi,
            WriteIndexArg::Csi => IndexFormat::Csi,
            WriteIndexArg::None => return Ok(None),
        },
    ))
}

fn state_index(
    status: &mut serde_json::Map<String, serde_json::Value>,
    index: Option<&Path>,
    explicit_requested: bool,
) -> Result<(), CoreError> {
    if index.is_none() {
        if explicit_requested {
            return Err(CoreError::Codec(
                "explicit --write-index failed because exported records are not sorted by position"
                    .to_owned(),
            ));
        }
        warn!("no index was written, because the records are not sorted by position");
    }
    let index = index.map(|path| path.display().to_string());
    status.insert("index".to_owned(), json!(index));
    Ok(())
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
    let index_fmt = requested_index(args, format, &out)?;
    let index = if let Some(fmt) = index_fmt {
        export.write_with_index_format(&mut out, format, fmt)?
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
        if index_fmt.is_some() {
            state_index(
                map,
                index.as_deref(),
                args.write_index.is_some()
                    && !matches!(args.write_index, Some(WriteIndexArg::None)),
            )?;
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

pub(crate) fn write_cohort_scope(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &ExportArgs,
    scope: &CohortScope<'_>,
) -> Result<serde_json::Value, CoreError> {
    write_cohort(engine, meta, args, scope)
}

/// Tells whether the data are of the assembly that the store names: the default can be an assumption,
/// which the contig lengths in the headers of the input have to confirm.
fn is_assembly_known(engine: &WarptileEngine, meta: &StoreMeta) -> bool {
    let named = engine.coord_system();
    let mut known = named.is_some_and(|name| name != DEFAULT_COORD_SYSTEM);
    let lines = meta
        .headers
        .templates()
        .flat_map(VcfHeaderTemplate::meta_lines);
    for fields in lines.filter_map(|line| line.strip_prefix("##contig=<")) {
        let fields = || fields.trim_end_matches('>').split(',');
        let id = fields().find_map(|f| canonical_human_contig_id(f.strip_prefix("ID=")?));
        let length = fields().find_map(|f| f.strip_prefix("length=")?.parse::<u32>().ok());
        let expected = id.and_then(|id| engine.par_intervals().contig_length(id));
        if let (Some(id), Some(length), Some(expected)) = (id, length, expected) {
            if length != expected {
                return false;
            }
            // `chrM` is the same in several assemblies.
            known |= id != ContigId(25);
        }
    }
    known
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
        split_alleles: args.split_alleles,
        // GT-only stores hold a constant placeholder instead of a genotype quality.
        quality: !engine.storage_profile().is_gt_only(),
        contig_lengths: is_assembly_known(engine, meta),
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
    let index_fmt = requested_index(args, options.format, &out)?;
    let mut writer = CohortVcfWriter::create(
        out,
        &meta.contigs,
        &scope.sites,
        columns,
        options,
        engine.par_intervals().clone(),
    )?;
    if let Some(fmt) = index_fmt {
        writer = writer.with_index_format(&scope.sites, fmt)?;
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
        if index_fmt.is_some() {
            state_index(
                map,
                index.as_deref(),
                args.write_index.is_some()
                    && !matches!(args.write_index, Some(WriteIndexArg::None)),
            )?;
        }
        if options.genotypes {
            map.insert("phase".to_owned(), json!(PHASE_NOTE));
        }
    }
    Ok(status)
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
    write_pgen_scope(engine, meta, args, &scope)
}

pub(crate) fn write_pgen_scope(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &ExportArgs,
    scope: &CohortScope<'_>,
) -> Result<serde_json::Value, CoreError> {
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
    let mut spool = BufWriter::with_capacity(
        1 << 20,
        tempfile::tempfile_in(spool_dir).map_err(|e| write_error(spool_dir, &e))?,
    );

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
    let mut spool = spool
        .into_inner()
        .map_err(|e| write_error(&args.output, &e.into_error()))?;
    spool.rewind().map_err(|e| write_error(&args.output, &e))?;
    let mut spool = BufReader::with_capacity(1 << 20, spool);
    pgen.write_all(&index.header()?)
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
