//! Lossless single-callset `VCFv4.2`–`v4.5` & `BCFv2.2` export and cohort summary `VCFv4.5`
//! export from `.warp` capsules and [`WarptileEngine`].

mod alleles;
mod blocks;
mod cohort;
mod cohort_encode;
mod cohort_planes;
mod listed;
mod output;
mod parallel_bgzf;
mod record;
mod sample;
mod source_form;

use std::io::Write;

use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::{bcf, vcf};
use serde::{Deserialize, Serialize};
use warptile_capsule::{VcfHeaderTemplate, WarpCapsuleData, reconstruct_header};
use warptile_catalog::{LocusQuery, WarptileEngine, allele_linear_locus};
use warptile_core::{AlleleUid, ContigId, CoreError, VariantClass};

pub use self::cohort::{
    CohortSample, CohortVcfFormat, CohortVcfOptions, CohortVcfWriter, call_width, site_batches,
};
use self::listed::for_each_listed_record;
use self::output::Output;
pub use self::output::{FileIndex, IndexFormat};
pub use self::parallel_bgzf::ParallelBgzf;
use self::record::{build_capsule_record_bufs, ensure_header_definitions};
use crate::contig::ContigRegistry;
use crate::site_list::SiteList;
use crate::vcf_header::parse_header;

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
    /// Optional signed structural-variant length (`INFO/SVLEN`), preserved for symbolic alleles
    /// such as `<INS>` whose reference span is 1 bp (`#86.3`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svlen: Option<i32>,
}

impl CohortVariantSite {
    /// Position after the last reference base that the allele spans. `REF` of `<DEL>` and the like is
    /// one base; the identifier knows the whole span.
    #[must_use]
    pub fn end_0based_excl(&self) -> u32 {
        let span = allele_linear_locus(&self.allele_uid).map_or(1, |(_, _, span)| span.max(1));
        let ref_len = u32::try_from(self.ref_bases.len()).unwrap_or(u32::MAX);
        self.pos_0based.saturating_add(ref_len.max(span))
    }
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
        self.write_records(writer, format, None).map(|_| ())
    }

    /// As [`Self::write`], and returns an index of a compressed file. There is none if the records
    /// are not sorted.
    ///
    /// # Errors
    /// As [`Self::write`].
    pub fn write_with_index<W: Write>(
        &self,
        writer: W,
        format: CohortVcfFormat,
    ) -> Result<Option<FileIndex>, CoreError> {
        self.write_records(writer, format, Some(IndexFormat::Auto))
    }

    /// As [`Self::write_with_index`], requesting an explicit [`IndexFormat`] (`Auto`, `Tbi`, `Csi`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] when `Tbi` is requested for `BCF` or `> 512 Mb` coordinates.
    pub fn write_with_index_format<W: Write>(
        &self,
        writer: W,
        format: CohortVcfFormat,
        index_format: IndexFormat,
    ) -> Result<Option<FileIndex>, CoreError> {
        self.write_records(writer, format, Some(index_format))
    }

    fn write_records<W: Write>(
        &self,
        writer: W,
        format: CohortVcfFormat,
        with_index: Option<IndexFormat>,
    ) -> Result<Option<FileIndex>, CoreError> {
        let (text, header, records) = self.records()?;
        let mut out = Output::new(writer, format);
        if let Some(index_format) = with_index {
            out.start_index_with_format(records.end, index_format)?;
        }
        let mut out = if format == CohortVcfFormat::Bcf {
            let mut out = bcf::io::Writer::from(out);
            out.write_header(&header)
                .map_err(|e| CoreError::Storage(format!("write BCF header: {e}")))?;
            records.write_to(&mut out, bcf::io::Writer::get_mut, &header)?;
            out.into_inner()
        } else {
            let text = with_added_definitions(text, &records.source, &header)?;
            out.put(text.as_bytes())?;
            let mut out = vcf::io::Writer::new(out);
            records.write_to(&mut out, vcf::io::Writer::get_mut, &header)?;
            out.into_inner()
        };
        out.flush()
            .map_err(|e| CoreError::Storage(format!("write export: {e}")))?;
        let (_, index) = out.finish(header.contigs().keys().map(String::as_str))?;
        Ok(index)
    }

    fn header(&self) -> Result<(String, vcf::Header), CoreError> {
        let text = reconstruct_header(self.template, &self.data.provenance);
        let parsed = parse_header(&text)?;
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
        let mut records = Records {
            export: self,
            source,
            built,
            end: 0,
        };
        let mut header = records.source.clone();
        let mut end = 0;
        records.for_each_batch(&mut |batch| {
            ensure_header_definitions(&mut header, batch);
            end = batch
                .iter()
                .map(|rec| record_span(rec).1)
                .fold(end, u32::max);
            Ok(())
        })?;
        records.end = end;
        Ok((text, header, records))
    }
}

/// Records of one export. Those of a site list are built block by block, each time they are read.
struct Records<'a> {
    export: &'a CallsetExport<'a>,
    /// Header as in the source file, which decides about the fields that are written.
    source: vcf::Header,
    built: Option<Vec<RecordBuf>>,
    /// End of the last position that a record spans.
    end: u32,
}

impl Records<'_> {
    /// Writes all records to `out`, whose destination is `inner`.
    fn write_to<W: Write, O: vcf::variant::io::Write>(
        &self,
        out: &mut O,
        inner: fn(&mut O) -> &mut Output<W>,
        header: &vcf::Header,
    ) -> Result<(), CoreError> {
        self.for_each_batch(&mut |batch| {
            for rec in batch {
                let from = inner(out).position();
                out.write_variant_record(header, rec)
                    .map_err(|e| CoreError::Storage(format!("write record: {e}")))?;
                let contig = rec.reference_sequence_name();
                inner(out).index_records(contig, record_span(rec), 1, from);
            }
            Ok(())
        })
    }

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

/// Zero-based start and exclusive end of `rec`. Readers do not agree on which of `END`, `SVLEN` and
/// `LEN` count, so the end is that of the longest.
fn record_span(rec: &RecordBuf) -> (u32, u32) {
    let whole = |n: i32| usize::try_from(n.unsigned_abs()).unwrap_or(usize::MAX);
    let start = rec.variant_start().map_or(0, |p| usize::from(p) - 1);
    let mut end = start.saturating_add(rec.reference_bases().len());
    if let Some(Some(InfoValue::Integer(n))) = rec.info().get("END") {
        end = end.max(whole(*n.max(&0)));
    }
    let longest = match rec.info().get("SVLEN") {
        Some(Some(InfoValue::Integer(n))) => whole(*n),
        Some(Some(InfoValue::Array(InfoArray::Integer(all)))) => {
            all.iter().flatten().map(|n| whole(*n)).max().unwrap_or(0)
        }
        _ => 0,
    };
    // The base before a structural variant is not part of its length.
    end = end.max(start.saturating_add(longest).saturating_add(1));
    let samples = rec.samples().select("LEN");
    for sample in samples.iter().flat_map(|s| (0..).map_while(|i| s.get(i))) {
        if let Some(SampleValue::Integer(n)) = sample {
            end = end.max(start.saturating_add(whole(*n)));
        }
    }
    let position = |p| u32::try_from(p).unwrap_or(u32::MAX);
    (position(start), position(end))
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
        split_alleles: false,
        quality: false,
        contig_lengths: false,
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
