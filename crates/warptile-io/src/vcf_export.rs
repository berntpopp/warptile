//! Lossless single-callset `VCFv4.2`–`v4.5` & `BCFv2.2` export and cohort summary `VCFv4.5`
//! export from `.warp` capsules and [`WarptileEngine`].

mod alleles;
mod blocks;
mod record;
mod sample;

use std::io::Write;

use noodles::vcf::header::FileFormat;
use noodles::vcf::header::record::value::Map;
use noodles::vcf::header::record::value::map::info::{Number as InfoNumber, Type as InfoType};
use noodles::vcf::header::record::value::map::{Contig, Info as HeaderInfo};
use noodles::vcf::variant::io::Write as _;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::{AlternateBases, Filters, Ids, Info, RecordBuf};
use noodles::{bcf, vcf};
use serde::{Deserialize, Serialize};
use warptile_capsule::{VcfHeaderTemplate, WarpCapsuleData, reconstruct_header};
use warptile_catalog::{LocusQuery, LocusQueryResult, WarptileEngine};
use warptile_core::{AlleleUid, ContigId, CoreError, VariantClass};

use self::record::{build_capsule_record_bufs, ensure_bcf_header_definitions, to_noodles_pos};
use crate::contig::ContigRegistry;
use crate::vcf_tags::f64_to_f32;

/// Controls whether single-callset export emits global `AD`/`PL`, `VCFv4.5` `LAA`/`LAD`/`LPL`,
/// or automatically matches the source header.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum AdPlMode {
    /// Emit `LAA`/`LAD`/`LPL` when declared in the header and `AD`/`PL` when declared (or by
    /// default when neither is declared).
    #[default]
    Auto,
    /// Always reconstruct and emit global `AD` and `PL`.
    GlobalAdPl,
    /// Always emit `VCFv4.5` local `LAA`, `LAD`, and `LPL`.
    LocalVcf45,
}

/// Options controlling lossless single-callset `VCF`/`BCF` export.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct VcfExportOptions {
    /// Strategy for `AD`/`PL` vs `LAA`/`LAD`/`LPL` emission.
    pub ad_pl_mode: AdPlMode,
}

/// Site descriptor used by the cohort summary `VCFv4.5` exporter.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CohortVariantSite {
    /// Contig identifier.
    pub contig: ContigId,
    /// Zero-based genomic start coordinate.
    pub pos_0based: u32,
    /// Reference bases (uppercase ASCII).
    pub ref_bases: Vec<u8>,
    /// Alternate bases (uppercase ASCII or symbolic allele).
    pub alt_bases: Vec<u8>,
    /// Universal 64-byte allele identifier.
    pub allele_uid: AlleleUid,
    /// Variant class governing modality precedence.
    pub variant_class: VariantClass,
    /// Optional site `ID` label (e.g., `rs123`).
    pub record_id: Option<String>,
}

/// Losslessly reconstructs a single-callset `VCFv4.2`–`v4.5` text stream from a `.warp` capsule
/// and its deduplicated [`VcfHeaderTemplate`].
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on header, record, or I/O failures.
pub fn export_capsule_vcf<W: Write>(
    mut writer: W,
    data: &WarpCapsuleData,
    template: &VcfHeaderTemplate,
    contigs: &ContigRegistry,
    options: &VcfExportOptions,
) -> Result<(), CoreError> {
    let header_text = reconstruct_header(template, &data.provenance);
    let parsed_header: vcf::Header = header_text
        .parse()
        .map_err(|e| CoreError::Codec(format!("reconstructed VCF header parse: {e}")))?;
    writer
        .write_all(header_text.as_bytes())
        .map_err(|e| CoreError::Storage(format!("write VCF header: {e}")))?;

    let records = build_capsule_record_bufs(data, &parsed_header, contigs, *options)?;
    let mut vcf_writer = vcf::io::Writer::new(writer);
    for rec in &records {
        vcf_writer
            .write_variant_record(&parsed_header, rec)
            .map_err(|e| CoreError::Storage(format!("write VCF record: {e}")))?;
    }
    Ok(())
}

/// Convenience wrapper exporting a single-callset capsule into a `VCF` [`String`].
///
/// # Errors
/// Propagates [`export_capsule_vcf`] errors.
pub fn export_capsule_vcf_to_string(
    data: &WarpCapsuleData,
    template: &VcfHeaderTemplate,
    contigs: &ContigRegistry,
    options: &VcfExportOptions,
) -> Result<String, CoreError> {
    let mut buf = Vec::new();
    export_capsule_vcf(&mut buf, data, template, contigs, options)?;
    String::from_utf8(buf).map_err(|e| CoreError::Codec(format!("VCF UTF-8 output: {e}")))
}

/// Exports a single-callset `.warp` capsule as `BCFv2.2` via `noodles::bcf::io::Writer`.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on header/record encoding or I/O errors.
pub fn export_capsule_bcf<W: Write>(
    writer: W,
    data: &WarpCapsuleData,
    template: &VcfHeaderTemplate,
    contigs: &ContigRegistry,
    options: &VcfExportOptions,
) -> Result<(), CoreError> {
    let header_text = reconstruct_header(template, &data.provenance);
    let mut header: vcf::Header = header_text
        .parse()
        .map_err(|e| CoreError::Codec(format!("reconstructed BCF header parse: {e}")))?;
    let records = build_capsule_record_bufs(data, &header, contigs, *options)?;
    ensure_bcf_header_definitions(&mut header, &records);

    let mut bcf_writer = bcf::io::Writer::new(writer);
    bcf_writer
        .write_header(&header)
        .map_err(|e| CoreError::Storage(format!("write BCF header: {e}")))?;
    for rec in &records {
        bcf_writer
            .write_variant_record(&header, rec)
            .map_err(|e| CoreError::Storage(format!("write BCF record: {e}")))?;
    }
    bcf_writer
        .try_finish()
        .map_err(|e| CoreError::Storage(format!("finish BCF stream: {e}")))?;
    Ok(())
}

/// Exports a cohort summary `VCFv4.5` with `AC`, `AN`, `AN_NON_STAR`, `STAR_AC`, `HOM_ALT`, and
/// `AF` `INFO` fields queried directly from [`WarptileEngine::query_locus_an`].
///
/// # Errors
/// Propagates [`WarptileEngine::query_locus_an`] or I/O/encoding errors.
pub fn export_cohort_summary_vcf<W: Write>(
    writer: W,
    engine: &WarptileEngine,
    sites: &[CohortVariantSite],
    contigs: &ContigRegistry,
) -> Result<(), CoreError> {
    let pairs = query_cohort_sites(engine, sites)?;
    export_cohort_summary_from_results(writer, &pairs, contigs)
}

/// Convenience wrapper exporting a cohort summary `VCFv4.5` into a [`String`].
///
/// # Errors
/// Propagates [`export_cohort_summary_vcf`] errors.
pub fn export_cohort_summary_vcf_to_string(
    engine: &WarptileEngine,
    sites: &[CohortVariantSite],
    contigs: &ContigRegistry,
) -> Result<String, CoreError> {
    let mut buf = Vec::new();
    export_cohort_summary_vcf(&mut buf, engine, sites, contigs)?;
    String::from_utf8(buf).map_err(|e| CoreError::Codec(format!("cohort VCF UTF-8: {e}")))
}

/// Exports pre-computed `(CohortVariantSite, LocusQueryResult)` rows as a cohort summary `VCFv4.5`.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on formatting or write errors.
pub fn export_cohort_summary_from_results<W: Write>(
    writer: W,
    rows: &[(CohortVariantSite, LocusQueryResult)],
    contigs: &ContigRegistry,
) -> Result<(), CoreError> {
    let (header, records) = build_cohort_summary_records(rows, contigs)?;
    let mut vcf_writer = vcf::io::Writer::new(writer);
    vcf_writer
        .write_header(&header)
        .map_err(|e| CoreError::Storage(format!("write cohort VCF header: {e}")))?;
    for rec in &records {
        vcf_writer
            .write_variant_record(&header, rec)
            .map_err(|e| CoreError::Storage(format!("write cohort VCF record: {e}")))?;
    }
    Ok(())
}

/// Exports a cohort summary `BCFv2.2` directly from [`WarptileEngine::query_locus_an`].
///
/// # Errors
/// Propagates [`WarptileEngine::query_locus_an`] or `BCF` encoding/write errors.
pub fn export_cohort_summary_bcf<W: Write>(
    writer: W,
    engine: &WarptileEngine,
    sites: &[CohortVariantSite],
    contigs: &ContigRegistry,
) -> Result<(), CoreError> {
    let pairs = query_cohort_sites(engine, sites)?;
    let (mut header, records) = build_cohort_summary_records(&pairs, contigs)?;
    ensure_bcf_header_definitions(&mut header, &records);

    let mut bcf_writer = bcf::io::Writer::new(writer);
    bcf_writer
        .write_header(&header)
        .map_err(|e| CoreError::Storage(format!("write cohort BCF header: {e}")))?;
    for rec in &records {
        bcf_writer
            .write_variant_record(&header, rec)
            .map_err(|e| CoreError::Storage(format!("write cohort BCF record: {e}")))?;
    }
    bcf_writer
        .try_finish()
        .map_err(|e| CoreError::Storage(format!("finish cohort BCF stream: {e}")))?;
    Ok(())
}

fn query_cohort_sites(
    engine: &WarptileEngine,
    sites: &[CohortVariantSite],
) -> Result<Vec<(CohortVariantSite, LocusQueryResult)>, CoreError> {
    let mut pairs = Vec::with_capacity(sites.len());
    for site in sites {
        let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        let res = engine.query_locus_an(&q)?;
        pairs.push((site.clone(), res));
    }
    Ok(pairs)
}

fn build_cohort_summary_records(
    rows: &[(CohortVariantSite, LocusQueryResult)],
    contigs: &ContigRegistry,
) -> Result<(vcf::Header, Vec<RecordBuf>), CoreError> {
    let mut header_builder = cohort_summary_header_builder();
    let mut seen_contigs = Vec::new();
    let mut records = Vec::with_capacity(rows.len());
    for (site, res) in rows {
        let chrom = contigs.name_or_fallback(site.contig);
        if !seen_contigs.contains(&chrom) {
            seen_contigs.push(chrom.clone());
        }
        records.push(cohort_row_to_record_buf(site, res, chrom)?);
    }
    for chrom in seen_contigs {
        header_builder = header_builder.add_contig(chrom, Map::<Contig>::new());
    }
    Ok((header_builder.build(), records))
}

fn cohort_summary_header_builder() -> vcf::header::Builder {
    vcf::Header::builder()
        .set_file_format(FileFormat::new(4, 5))
        .add_info(
            "AC",
            Map::<HeaderInfo>::new(
                InfoNumber::AlternateBases,
                InfoType::Integer,
                "Germline alternate allele count",
            ),
        )
        .add_info(
            "AN",
            Map::<HeaderInfo>::new(
                InfoNumber::Count(1),
                InfoType::Integer,
                "Total callable allele number including spanning deletions",
            ),
        )
        .add_info(
            "AN_NON_STAR",
            Map::<HeaderInfo>::new(
                InfoNumber::Count(1),
                InfoType::Integer,
                "Callable non-star allele number excluding spanning deletions",
            ),
        )
        .add_info(
            "STAR_AC",
            Map::<HeaderInfo>::new(
                InfoNumber::Count(1),
                InfoType::Integer,
                "Spanning deletion (*) allele count overlapping the locus",
            ),
        )
        .add_info(
            "HOM_ALT",
            Map::<HeaderInfo>::new(
                InfoNumber::AlternateBases,
                InfoType::Integer,
                "Homozygous alternate carrier count",
            ),
        )
        .add_info(
            "AF",
            Map::<HeaderInfo>::new(
                InfoNumber::AlternateBases,
                InfoType::Float,
                "Germline allele frequency (AC / AN_NON_STAR)",
            ),
        )
}

fn cohort_row_to_record_buf(
    site: &CohortVariantSite,
    res: &LocusQueryResult,
    chrom: String,
) -> Result<RecordBuf, CoreError> {
    let pos = to_noodles_pos(site.pos_0based)?;
    let ref_str = String::from_utf8(site.ref_bases.clone())
        .map_err(|e| CoreError::Codec(format!("cohort REF UTF-8: {e}")))?;
    let alt_str = String::from_utf8(site.alt_bases.clone())
        .map_err(|e| CoreError::Codec(format!("cohort ALT UTF-8: {e}")))?;

    let allele_count = i32::try_from(res.ac).unwrap_or(i32::MAX);
    let total_allele_number = i32::try_from(res.an.an_total_with_star).unwrap_or(i32::MAX);
    let non_star_allele_number = i32::try_from(res.an.an_non_star).unwrap_or(i32::MAX);
    let star_allele_count = i32::try_from(res.an.star_ac).unwrap_or(i32::MAX);
    let hom_alt_count = i32::try_from(res.hom_alt_subjects).unwrap_or(i32::MAX);
    let allele_freq = if res.an.an_non_star > 0 {
        let alt_f64 = u32::try_from(res.ac).map_or(f64::MAX, f64::from);
        let denom_f64 = u32::try_from(res.an.an_non_star).map_or(f64::MAX, f64::from);
        f64_to_f32(alt_f64 / denom_f64)
    } else {
        0.0
    };

    let mut info = Info::default();
    info.insert(
        "AC".to_owned(),
        Some(InfoValue::Array(InfoArray::Integer(vec![Some(
            allele_count,
        )]))),
    );
    info.insert(
        "AN".to_owned(),
        Some(InfoValue::Integer(total_allele_number)),
    );
    info.insert(
        "AN_NON_STAR".to_owned(),
        Some(InfoValue::Integer(non_star_allele_number)),
    );
    info.insert(
        "STAR_AC".to_owned(),
        Some(InfoValue::Integer(star_allele_count)),
    );
    info.insert(
        "HOM_ALT".to_owned(),
        Some(InfoValue::Array(InfoArray::Integer(vec![Some(
            hom_alt_count,
        )]))),
    );
    info.insert(
        "AF".to_owned(),
        Some(InfoValue::Array(InfoArray::Float(vec![Some(allele_freq)]))),
    );

    let mut builder = RecordBuf::builder()
        .set_reference_sequence_name(chrom)
        .set_variant_start(pos)
        .set_reference_bases(ref_str)
        .set_alternate_bases(AlternateBases::from(vec![Some(alt_str)]))
        .set_filters(Filters::pass())
        .set_info(info);
    if let Some(id_str) = &site.record_id
        && !id_str.is_empty()
    {
        let ids: Ids = id_str.split(';').map(str::to_owned).collect();
        builder = builder.set_ids(ids);
    }
    Ok(builder.build())
}
