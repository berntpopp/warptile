//! Lossless single-callset `VCFv4.2`–`v4.5` & `BCFv2.2` export and cohort summary `VCFv4.5`
//! export from `.warp` capsules and [`WarptileEngine`].

mod alleles;
mod blocks;
mod cohort;
mod cohort_encode;
mod cohort_planes;
mod listed;
mod parallel_bgzf;

pub use parallel_bgzf::ParallelBgzf;
mod record;
mod sample;
mod source_form;

use std::io::Write;

use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::io::Write as _;
use noodles::{bcf, vcf};
use serde::{Deserialize, Serialize};
use warptile_capsule::{VcfHeaderTemplate, WarpCapsuleData, reconstruct_header};
use warptile_catalog::{LocusQuery, WarptileEngine};
use warptile_core::{AlleleUid, ContigId, CoreError, VariantClass};

pub use self::cohort::{
    CohortSample, CohortVcfFormat, CohortVcfOptions, CohortVcfWriter, call_width, site_batches,
};
use self::listed::for_each_listed_record;
use self::record::{build_capsule_record_bufs, ensure_header_definitions};
use crate::contig::ContigRegistry;
use crate::site_list::SiteList;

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

/// Source and layout of a single-callset export.
#[derive(Debug, Clone, Copy)]
pub struct CallsetExport<'a> {
    /// Capsule content.
    pub data: &'a WarpCapsuleData,
    /// Header of the source file.
    pub template: &'a VcfHeaderTemplate,
    /// Contig names.
    pub contigs: &'a ContigRegistry,
    /// `FORMAT` layout.
    pub options: VcfExportOptions,
    /// Source lines of a bulk load, which [`WarpCapsuleData::site_calls`] refers to. Without them,
    /// the export of such a capsule lacks the lines inside hom-ref runs.
    pub sites: Option<&'a SiteList<'a>>,
}

impl CallsetExport<'_> {
    /// Writes the callset in `format`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the site list does not belong to the capsule and for header
    /// or record failures, and [`CoreError::Storage`] on I/O errors.
    pub fn write<W: Write>(&self, writer: W, format: CohortVcfFormat) -> Result<(), CoreError> {
        match format {
            CohortVcfFormat::Vcf => self.write_vcf(writer),
            CohortVcfFormat::VcfGz => {
                let mut bgzf = noodles::bgzf::io::Writer::new(writer);
                self.write_vcf(&mut bgzf)?;
                bgzf.finish()
                    .map(|_| ())
                    .map_err(|e| CoreError::Storage(format!("finish BGZF stream: {e}")))
            }
            CohortVcfFormat::Bcf => self.write_bcf(writer),
        }
    }

    fn header(&self) -> Result<(String, vcf::Header), CoreError> {
        let text = reconstruct_header(self.template, &self.data.provenance);
        let parsed = text
            .parse()
            .map_err(|e| CoreError::Codec(format!("reconstructed header parse: {e}")))?;
        Ok((text, parsed))
    }

    /// Header of the source, completed with the definitions that the records use, and the records.
    fn records(&self) -> Result<(String, vcf::Header, Records<'_>), CoreError> {
        let (text, source) = self.header()?;
        let built = match self.sites {
            Some(_) => None,
            None => Some(build_capsule_record_bufs(
                self.data,
                &source,
                self.contigs,
                self.options,
            )?),
        };
        let records = Records {
            export: self,
            source,
            built,
        };
        let mut header = records.source.clone();
        records.for_each_batch(&mut |batch| {
            ensure_header_definitions(&mut header, batch);
            Ok(())
        })?;
        Ok((text, header, records))
    }

    fn write_vcf<W: Write>(&self, mut writer: W) -> Result<(), CoreError> {
        let (text, header, records) = self.records()?;
        let text = with_added_definitions(text, &records.source, &header)?;
        writer
            .write_all(text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write VCF header: {e}")))?;
        let mut out = vcf::io::Writer::new(writer);
        records.for_each_batch(&mut |batch| {
            for rec in batch {
                out.write_variant_record(&header, rec)
                    .map_err(|e| CoreError::Storage(format!("write VCF record: {e}")))?;
            }
            Ok(())
        })
    }

    fn write_bcf<W: Write>(&self, writer: W) -> Result<(), CoreError> {
        let (_, header, records) = self.records()?;
        let mut out = bcf::io::Writer::new(writer);
        out.write_header(&header)
            .map_err(|e| CoreError::Storage(format!("write BCF header: {e}")))?;
        records.for_each_batch(&mut |batch| {
            for rec in batch {
                out.write_variant_record(&header, rec)
                    .map_err(|e| CoreError::Storage(format!("write BCF record: {e}")))?;
            }
            Ok(())
        })?;
        out.try_finish()
            .map_err(|e| CoreError::Storage(format!("finish BCF stream: {e}")))
    }
}

/// Records of one export. Those of a site list are built block by block, each time they are read.
struct Records<'a> {
    export: &'a CallsetExport<'a>,
    /// Header as in the source file, which decides about the fields that are written.
    source: vcf::Header,
    built: Option<Vec<RecordBuf>>,
}

impl Records<'_> {
    /// Passes all records to `sink` in order, in batches.
    fn for_each_batch(
        &self,
        sink: &mut dyn FnMut(&[RecordBuf]) -> Result<(), CoreError>,
    ) -> Result<(), CoreError> {
        let CallsetExport {
            data,
            contigs,
            options,
            sites,
            ..
        } = *self.export;
        if let Some(list) = sites {
            return for_each_listed_record(data, list, &self.source, contigs, options, sink);
        }
        sink(self.built.as_deref().unwrap_or_default())
    }
}

/// `text`, the form of `source`, with the lines that only `complete` has before `#CHROM`.
fn with_added_definitions(
    text: String,
    source: &vcf::Header,
    complete: &vcf::Header,
) -> Result<String, CoreError> {
    let mut added = complete.clone();
    added
        .infos_mut()
        .retain(|k, _| !source.infos().contains_key(k));
    added
        .formats_mut()
        .retain(|k, _| !source.formats().contains_key(k));
    added
        .filters_mut()
        .retain(|k, _| !source.filters().contains_key(k));
    added
        .contigs_mut()
        .retain(|k, _| !source.contigs().contains_key(k));
    added.alternative_alleles_mut().clear();
    added.other_records_mut().clear();
    let mut lines = Vec::new();
    vcf::io::Writer::new(&mut lines)
        .write_header(&added)
        .map_err(|e| CoreError::Storage(format!("write VCF header: {e}")))?;
    let lines =
        String::from_utf8(lines).map_err(|e| CoreError::Codec(format!("VCF header: {e}")))?;
    let added = lines
        .lines()
        .filter(|l| l.starts_with("##") && !l.starts_with("##fileformat="));
    let added: String = added.flat_map(|l| [l, "\n"]).collect();
    let Some(at) = text.find("#CHROM\t").filter(|_| !added.is_empty()) else {
        return Ok(text);
    };
    let (meta, columns) = text.split_at(at);
    Ok(format!("{meta}{added}{columns}"))
}

/// Losslessly reconstructs a single-callset `VCFv4.2`–`v4.5` text stream from a `.warp` capsule
/// and its deduplicated [`VcfHeaderTemplate`]. See [`CallsetExport`] for bulk-loaded capsules.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on header, record, or I/O failures.
pub fn export_capsule_vcf<W: Write>(
    writer: W,
    data: &WarpCapsuleData,
    template: &VcfHeaderTemplate,
    contigs: &ContigRegistry,
    options: &VcfExportOptions,
) -> Result<(), CoreError> {
    unlisted(data, template, contigs, *options).write(writer, CohortVcfFormat::Vcf)
}

const fn unlisted<'a>(
    data: &'a WarpCapsuleData,
    template: &'a VcfHeaderTemplate,
    contigs: &'a ContigRegistry,
    options: VcfExportOptions,
) -> CallsetExport<'a> {
    CallsetExport {
        data,
        template,
        contigs,
        options,
        sites: None,
    }
}

/// `BGZF`-compressed form of [`export_capsule_vcf`].
///
/// # Errors
/// Propagates [`export_capsule_vcf`] and compression errors.
pub fn export_capsule_vcf_bgzf<W: Write>(
    writer: W,
    data: &WarpCapsuleData,
    template: &VcfHeaderTemplate,
    contigs: &ContigRegistry,
    options: &VcfExportOptions,
) -> Result<(), CoreError> {
    unlisted(data, template, contigs, *options).write(writer, CohortVcfFormat::VcfGz)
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
    unlisted(data, template, contigs, *options).write(writer, CohortVcfFormat::Bcf)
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
    export_cohort_summary(writer, engine, sites, contigs, CohortVcfFormat::Vcf)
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
    export_cohort_summary(writer, engine, sites, contigs, CohortVcfFormat::Bcf)
}

fn export_cohort_summary<W: Write>(
    writer: W,
    engine: &WarptileEngine,
    sites: &[CohortVariantSite],
    contigs: &ContigRegistry,
    format: CohortVcfFormat,
) -> Result<(), CoreError> {
    let options = CohortVcfOptions {
        format,
        genotypes: false,
        quality: false,
    };
    let par = engine.par_intervals().clone();
    let mut out = CohortVcfWriter::create(writer, contigs, sites, Vec::new(), options, par)?;
    for site in sites {
        let query = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        out.write_summary(site, &engine.query_locus_an(&query)?)?;
    }
    out.finish().map(|_| ())
}
