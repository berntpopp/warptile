//! Columnar chunked streaming Arrow [`RecordBatch`] builders and [`RecordBatchReader`] adapters
//! (zero `AoS` `ProjectedRow` string allocations; default chunk size `8,192` rows).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use arrow_array::builder::{
    BooleanBuilder, Float32Builder, Float64Builder, StringBuilder, UInt8Builder, UInt32Builder,
    UInt64Builder,
};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{Field, Schema, SchemaRef};
use warptile_capsule::WarpCapsuleData;
use warptile_catalog::{CarrierCall, LocusQueryResult};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, ContigId, CoreError, LocusAnchor,
    PloidyException,
};
use warptile_stripe::AlleleAnnotationTable;

use super::binary::{ArrowRecordBatchReader, allele_af};

use super::{
    ArrowColumn, ArrowProjectionConfig, DEFAULT_ARROW_BATCH_ROWS, encode_uid_hex,
    evaluate_consequence_pushdown, format_capsule_record_gt, format_carrier_gt,
    lookup_consequence_label,
};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_tags::f64_to_f32;

pub(super) enum ColumnAcc {
    Contig(StringBuilder),
    Pos0Based(UInt32Builder),
    AlleleUidHex(StringBuilder),
    SubjectId(UInt64Builder),
    Dosage(UInt8Builder),
    Gt(StringBuilder),
    Filter(StringBuilder),
    Pass(BooleanBuilder),
    Gq(UInt8Builder),
    Dp(UInt32Builder),
    Vaf(Float32Builder),
    PhaseSet(UInt32Builder),
    M5mc(UInt8Builder),
    M5hmc(UInt8Builder),
    Ref(StringBuilder),
    Alt(StringBuilder),
    Ac(UInt64Builder),
    AnNonStar(UInt64Builder),
    Af(Float64Builder),
    StarAc(UInt64Builder),
    HomAlt(UInt64Builder),
    Consequence(StringBuilder),
}

impl ColumnAcc {
    pub(super) fn with_capacity(col: ArrowColumn, rows: usize) -> Self {
        match col {
            ArrowColumn::Contig => Self::Contig(StringBuilder::with_capacity(rows, rows * 6)),
            ArrowColumn::Pos0Based => Self::Pos0Based(UInt32Builder::with_capacity(rows)),
            ArrowColumn::AlleleUidHex => {
                Self::AlleleUidHex(StringBuilder::with_capacity(rows, rows * 128))
            }
            ArrowColumn::SubjectId => Self::SubjectId(UInt64Builder::with_capacity(rows)),
            ArrowColumn::Dosage => Self::Dosage(UInt8Builder::with_capacity(rows)),
            ArrowColumn::Gt => Self::Gt(StringBuilder::with_capacity(rows, rows * 3)),
            ArrowColumn::Filter => Self::Filter(StringBuilder::with_capacity(rows, rows * 4)),
            ArrowColumn::Pass => Self::Pass(BooleanBuilder::with_capacity(rows)),
            ArrowColumn::Gq => Self::Gq(UInt8Builder::with_capacity(rows)),
            ArrowColumn::Dp => Self::Dp(UInt32Builder::with_capacity(rows)),
            ArrowColumn::Vaf => Self::Vaf(Float32Builder::with_capacity(rows)),
            ArrowColumn::PhaseSet => Self::PhaseSet(UInt32Builder::with_capacity(rows)),
            ArrowColumn::M5mc => Self::M5mc(UInt8Builder::with_capacity(rows)),
            ArrowColumn::M5hmc => Self::M5hmc(UInt8Builder::with_capacity(rows)),
            ArrowColumn::Ref => Self::Ref(StringBuilder::with_capacity(rows, rows * 2)),
            ArrowColumn::Alt => Self::Alt(StringBuilder::with_capacity(rows, rows * 2)),
            ArrowColumn::Ac => Self::Ac(UInt64Builder::with_capacity(rows)),
            ArrowColumn::AnNonStar => Self::AnNonStar(UInt64Builder::with_capacity(rows)),
            ArrowColumn::Af => Self::Af(Float64Builder::with_capacity(rows)),
            ArrowColumn::StarAc => Self::StarAc(UInt64Builder::with_capacity(rows)),
            ArrowColumn::HomAlt => Self::HomAlt(UInt64Builder::with_capacity(rows)),
            ArrowColumn::Consequence => {
                Self::Consequence(StringBuilder::with_capacity(rows, rows * 12))
            }
        }
    }

    pub(super) fn finish(self) -> ArrayRef {
        match self {
            Self::Contig(mut b)
            | Self::AlleleUidHex(mut b)
            | Self::Gt(mut b)
            | Self::Filter(mut b)
            | Self::Ref(mut b)
            | Self::Alt(mut b)
            | Self::Consequence(mut b) => Arc::new(b.finish()),
            Self::Pos0Based(mut b) | Self::Dp(mut b) | Self::PhaseSet(mut b) => {
                Arc::new(b.finish())
            }
            Self::SubjectId(mut b)
            | Self::Ac(mut b)
            | Self::AnNonStar(mut b)
            | Self::StarAc(mut b)
            | Self::HomAlt(mut b) => Arc::new(b.finish()),
            Self::Dosage(mut b) | Self::Gq(mut b) | Self::M5mc(mut b) | Self::M5hmc(mut b) => {
                Arc::new(b.finish())
            }
            Self::Vaf(mut b) => Arc::new(b.finish()),
            Self::Af(mut b) => Arc::new(b.finish()),
            Self::Pass(mut b) => Arc::new(b.finish()),
        }
    }
}

/// Builds the Arrow [`SchemaRef`] for the ordered `columns` projection.
#[must_use]
pub fn build_projection_schema(columns: &[ArrowColumn]) -> SchemaRef {
    let fields: Vec<Field> = columns.iter().map(|c| c.field()).collect();
    Arc::new(Schema::new(fields))
}

pub(super) fn finish_batch(
    schema: SchemaRef,
    accs: Vec<ColumnAcc>,
) -> Result<RecordBatch, CoreError> {
    if schema.fields().is_empty() {
        return Ok(RecordBatch::new_empty(schema));
    }
    let arrays: Vec<ArrayRef> = accs.into_iter().map(ColumnAcc::finish).collect();
    RecordBatch::try_new(schema, arrays)
        .map_err(|e| CoreError::Codec(format!("Arrow RecordBatch build: {e}")))
}

pub(super) fn collect_capsule_star_map(data: &WarpCapsuleData) -> BTreeMap<(ContigId, u32), u16> {
    let mut map = BTreeMap::new();
    for rec in &data.records {
        let is_star = rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
            || matches!(
                &rec.payload,
                AllelePayload::LinearAlt { alt_bases, .. } if alt_bases == b"*"
            );
        if is_star
            && let LocusAnchor::Linear {
                contig, pos_0based, ..
            } = rec.anchor
        {
            map.insert((contig, pos_0based), rec.source_alt_index.max(1));
        }
    }
    map
}

pub(super) fn append_capsule_record_to_accs(
    accs: &mut [ColumnAcc],
    data: &WarpCapsuleData,
    rec: &CapsuleVariantRecord,
    star_map: &BTreeMap<(ContigId, u32), u16>,
    contigs: &ContigRegistry,
    annotations: Option<&AlleleAnnotationTable>,
) {
    let (contig_opt, pos_0based) = match rec.anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => (Some(contig), pos_0based),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => (Some(contig), start_0based),
        LocusAnchor::GraphSnarl { start_node_id, .. } => {
            (None, u32::try_from(start_node_id).unwrap_or(u32::MAX))
        }
    };
    let star_idx = contig_opt.and_then(|c| star_map.get(&(c, pos_0based)).copied());
    let alt_idx = rec.source_alt_index.max(1);
    let overlaps_hom_span = contig_opt.is_some_and(|c| {
        data.spanning_deletions.iter().any(|s| {
            s.is_hom
                && s.contig == c
                && s.start_0based <= pos_0based
                && pos_0based < s.end_0based_excl
        })
    });

    for acc in accs {
        match acc {
            ColumnAcc::Contig(b) => {
                if let Some(cid) = contig_opt {
                    if let Some(name) = contigs.name_of(cid) {
                        b.append_value(name);
                    } else {
                        b.append_value(contigs.name_or_fallback(cid));
                    }
                } else {
                    b.append_value("GRAPH");
                }
            }
            ColumnAcc::Pos0Based(b) => b.append_value(pos_0based),
            ColumnAcc::AlleleUidHex(b) => b.append_value(encode_uid_hex(&rec.allele_uid)),
            ColumnAcc::SubjectId(b) => b.append_value(data.subject.0),
            ColumnAcc::Dosage(b) => {
                if rec.ploidy_override == Some(PloidyException::ZeroCopy) {
                    b.append_null();
                } else {
                    b.append_value(rec.gt.alt_dosage_for(alt_idx));
                }
            }
            ColumnAcc::Gt(b) => {
                let gt_str = if overlaps_hom_span && rec.gt.called_ploidy() == 0 {
                    if rec.gt.alleles.len() == 1 {
                        "*".to_owned()
                    } else {
                        "*/*".to_owned()
                    }
                } else {
                    format_capsule_record_gt(rec, star_idx)
                };
                b.append_value(gt_str);
            }
            ColumnAcc::Filter(b) => {
                if rec.filter.is_empty() {
                    b.append_value(".");
                } else {
                    b.append_value(rec.filter.join(";"));
                }
            }
            ColumnAcc::Pass(b) => {
                let pass = rec.filter.is_empty() || rec.filter.iter().all(|f| f == "PASS");
                b.append_value(pass);
            }
            ColumnAcc::Gq(b) => b.append_option(rec.gq_opt()),
            ColumnAcc::Dp(b) => b.append_option(rec.dp_opt()),
            ColumnAcc::Vaf(b) => {
                let vaf = rec
                    .somatic_vaf
                    .map(|v| f64_to_f32(v.to_fraction()))
                    .or_else(|| {
                        let ad = rec.alt_depth?;
                        (rec.dp > 0).then(|| f64_to_f32(f64::from(ad) / f64::from(rec.dp)))
                    });
                b.append_option(vaf);
            }
            ColumnAcc::PhaseSet(b) => b.append_option(rec.phase.phase_set),
            ColumnAcc::M5mc(b) => b.append_option(rec.m5mc),
            ColumnAcc::M5hmc(b) => b.append_option(rec.m5hmc),
            ColumnAcc::Ref(b) => match &rec.payload {
                AllelePayload::LinearAlt { ref_bases, .. } => {
                    b.append_value(String::from_utf8_lossy(ref_bases));
                }
                _ => b.append_null(),
            },
            ColumnAcc::Alt(b) => match &rec.payload {
                AllelePayload::LinearAlt { alt_bases, .. } => {
                    b.append_value(String::from_utf8_lossy(alt_bases));
                }
                _ => b.append_null(),
            },
            ColumnAcc::Ac(b)
            | ColumnAcc::AnNonStar(b)
            | ColumnAcc::StarAc(b)
            | ColumnAcc::HomAlt(b) => b.append_null(),
            ColumnAcc::Af(b) => b.append_null(),
            ColumnAcc::Consequence(b) => {
                b.append_option(lookup_consequence_label(annotations, &rec.allele_uid));
            }
        }
    }
}

pub(super) fn append_locus_row_to_accs(
    accs: &mut [ColumnAcc],
    site: &CohortVariantSite,
    res: &LocusQueryResult,
    contigs: &ContigRegistry,
    annotations: Option<&AlleleAnnotationTable>,
) {
    for acc in accs {
        match acc {
            ColumnAcc::Contig(b) => b.append_value(contigs.name_or_fallback(site.contig)),
            ColumnAcc::Pos0Based(b) => b.append_value(site.pos_0based),
            ColumnAcc::AlleleUidHex(b) => b.append_value(encode_uid_hex(&site.allele_uid)),
            ColumnAcc::SubjectId(b) => b.append_null(),
            ColumnAcc::Dosage(b) | ColumnAcc::Gq(b) | ColumnAcc::M5mc(b) | ColumnAcc::M5hmc(b) => {
                b.append_null();
            }
            ColumnAcc::Gt(b) => b.append_null(),
            ColumnAcc::Filter(b) => b.append_value("PASS"),
            ColumnAcc::Pass(b) => b.append_value(true),
            ColumnAcc::Dp(b) | ColumnAcc::PhaseSet(b) => b.append_null(),
            ColumnAcc::Vaf(b) => b.append_null(),
            ColumnAcc::Ref(b) => {
                if site.ref_bases.is_empty() {
                    b.append_null();
                } else {
                    b.append_value(String::from_utf8_lossy(&site.ref_bases));
                }
            }
            ColumnAcc::Alt(b) => {
                if site.alt_bases.is_empty() {
                    b.append_null();
                } else {
                    b.append_value(String::from_utf8_lossy(&site.alt_bases));
                }
            }
            ColumnAcc::Ac(b) => b.append_value(res.ac),
            ColumnAcc::AnNonStar(b) => b.append_value(res.an.an_non_star),
            ColumnAcc::Af(b) => b.append_option(allele_af(res.ac, res.an.an_non_star)),
            ColumnAcc::StarAc(b) => b.append_value(res.an.star_ac),
            ColumnAcc::HomAlt(b) => b.append_value(res.hom_alt_subjects),
            ColumnAcc::Consequence(b) => {
                b.append_option(lookup_consequence_label(annotations, &site.allele_uid));
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn append_carrier_row_to_accs(
    accs: &mut [ColumnAcc],
    contig_name: &str,
    pos_0based: u32,
    uid_hex: &str,
    consequence: Option<&str>,
    result: &LocusQueryResult,
    call: &CarrierCall,
) {
    for acc in accs {
        match acc {
            ColumnAcc::Contig(b) => b.append_value(contig_name),
            ColumnAcc::Pos0Based(b) => b.append_value(pos_0based),
            ColumnAcc::AlleleUidHex(b) => b.append_value(uid_hex),
            ColumnAcc::SubjectId(b) => b.append_value(call.subject.0),
            ColumnAcc::Dosage(b) => {
                if call.ploidy == 0 {
                    b.append_null();
                } else {
                    b.append_value(call.dosage);
                }
            }
            ColumnAcc::Gt(b) => b.append_value(format_carrier_gt(call)),
            ColumnAcc::Filter(b) => b.append_value(if call.pass { "PASS" } else { "FAIL" }),
            ColumnAcc::Pass(b) => b.append_value(call.pass),
            ColumnAcc::Gq(b) => b.append_value(call.gq),
            ColumnAcc::Dp(b) | ColumnAcc::PhaseSet(b) => b.append_null(),
            ColumnAcc::Vaf(b) => b.append_null(),
            ColumnAcc::M5mc(b) | ColumnAcc::M5hmc(b) => b.append_null(),
            ColumnAcc::Ref(b) | ColumnAcc::Alt(b) => b.append_null(),
            ColumnAcc::Ac(b) => b.append_value(result.ac),
            ColumnAcc::AnNonStar(b) => b.append_value(result.an.an_non_star),
            ColumnAcc::Af(b) => b.append_option(allele_af(result.ac, result.an.an_non_star)),
            ColumnAcc::StarAc(b) => b.append_value(result.an.star_ac),
            ColumnAcc::HomAlt(b) => b.append_value(result.hom_alt_subjects),
            ColumnAcc::Consequence(b) => b.append_option(consequence),
        }
    }
}

/// Lazy chunked iterator streaming Arrow [`RecordBatch`]es of at most `batch_size` rows from a
/// [`WarpCapsuleData`].
pub struct CapsuleArrowBatchIter<'a> {
    data: &'a WarpCapsuleData,
    contigs: &'a ContigRegistry,
    annotations: Option<&'a AlleleAnnotationTable>,
    columns: Vec<ArrowColumn>,
    schema: SchemaRef,
    allowed: Option<BTreeSet<AlleleUid>>,
    star_map: BTreeMap<(ContigId, u32), u16>,
    cursor: usize,
    batch_size: usize,
}

impl<'a> CapsuleArrowBatchIter<'a> {
    pub(super) fn new(
        data: &'a WarpCapsuleData,
        contigs: &'a ContigRegistry,
        annotations: Option<&'a AlleleAnnotationTable>,
        config: &ArrowProjectionConfig,
        batch_size: usize,
    ) -> Self {
        let chunk = if batch_size == 0 {
            DEFAULT_ARROW_BATCH_ROWS
        } else {
            batch_size
        };
        Self {
            data,
            contigs,
            annotations,
            columns: config.columns.clone(),
            schema: build_projection_schema(&config.columns),
            allowed: evaluate_consequence_pushdown(annotations, config),
            star_map: collect_capsule_star_map(data),
            cursor: 0,
            batch_size: chunk,
        }
    }

    /// Returns the Arrow [`SchemaRef`] shared by all yielded batches.
    #[must_use]
    pub fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }

    /// Adapts this iterator into an Apache Arrow [`arrow_array::RecordBatchReader`].
    #[must_use]
    pub fn into_record_batch_reader(self) -> ArrowRecordBatchReader<Self> {
        let schema = self.schema();
        ArrowRecordBatchReader::new(schema, self)
    }
}

impl Iterator for CapsuleArrowBatchIter<'_> {
    type Item = Result<RecordBatch, CoreError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.cursor >= self.data.records.len() {
            return None;
        }
        let cap = self
            .batch_size
            .min(self.data.records.len().saturating_sub(self.cursor));
        let mut accs: Vec<ColumnAcc> = self
            .columns
            .iter()
            .map(|&col| ColumnAcc::with_capacity(col, cap))
            .collect();
        let mut emitted = 0_usize;

        while self.cursor < self.data.records.len() && emitted < self.batch_size {
            let Some(rec) = self.data.records.get(self.cursor) else {
                break;
            };
            self.cursor = self.cursor.saturating_add(1);
            if rec.is_reference_site() {
                continue;
            }
            if let Some(set) = &self.allowed
                && !set.contains(&rec.allele_uid)
            {
                continue;
            }
            append_capsule_record_to_accs(
                &mut accs,
                self.data,
                rec,
                &self.star_map,
                self.contigs,
                self.annotations,
            );
            emitted = emitted.saturating_add(1);
        }

        if emitted == 0 {
            return None;
        }
        Some(finish_batch(Arc::clone(&self.schema), accs))
    }
}

/// Lazy chunked iterator streaming Arrow [`RecordBatch`]es from cohort locus query summaries.
pub struct LocusArrowBatchIter<'a> {
    entries: &'a [(CohortVariantSite, LocusQueryResult)],
    contigs: &'a ContigRegistry,
    annotations: Option<&'a AlleleAnnotationTable>,
    columns: Vec<ArrowColumn>,
    schema: SchemaRef,
    allowed: Option<BTreeSet<AlleleUid>>,
    cursor: usize,
    batch_size: usize,
}

impl<'a> LocusArrowBatchIter<'a> {
    pub(super) fn new(
        entries: &'a [(CohortVariantSite, LocusQueryResult)],
        contigs: &'a ContigRegistry,
        annotations: Option<&'a AlleleAnnotationTable>,
        config: &ArrowProjectionConfig,
        batch_size: usize,
    ) -> Self {
        let chunk = if batch_size == 0 {
            DEFAULT_ARROW_BATCH_ROWS
        } else {
            batch_size
        };
        Self {
            entries,
            contigs,
            annotations,
            columns: config.columns.clone(),
            schema: build_projection_schema(&config.columns),
            allowed: evaluate_consequence_pushdown(annotations, config),
            cursor: 0,
            batch_size: chunk,
        }
    }

    /// Returns the Arrow [`SchemaRef`] shared by all yielded batches.
    #[must_use]
    pub fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }

    /// Adapts this iterator into an Apache Arrow [`arrow_array::RecordBatchReader`].
    #[must_use]
    pub fn into_record_batch_reader(self) -> ArrowRecordBatchReader<Self> {
        let schema = self.schema();
        ArrowRecordBatchReader::new(schema, self)
    }
}

impl Iterator for LocusArrowBatchIter<'_> {
    type Item = Result<RecordBatch, CoreError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.cursor >= self.entries.len() {
            return None;
        }
        let cap = self
            .batch_size
            .min(self.entries.len().saturating_sub(self.cursor));
        let mut accs: Vec<ColumnAcc> = self
            .columns
            .iter()
            .map(|&col| ColumnAcc::with_capacity(col, cap))
            .collect();
        let mut emitted = 0_usize;

        while self.cursor < self.entries.len() && emitted < self.batch_size {
            let Some((site, res)) = self.entries.get(self.cursor) else {
                break;
            };
            self.cursor = self.cursor.saturating_add(1);
            if let Some(set) = &self.allowed
                && !set.contains(&site.allele_uid)
            {
                continue;
            }
            append_locus_row_to_accs(&mut accs, site, res, self.contigs, self.annotations);
            emitted = emitted.saturating_add(1);
        }

        if emitted == 0 {
            return None;
        }
        Some(finish_batch(Arc::clone(&self.schema), accs))
    }
}

/// Lazy chunked iterator streaming Arrow [`RecordBatch`]es from per-carrier calls at one locus.
pub struct CarrierArrowBatchIter<'a> {
    site: &'a CohortVariantSite,
    result: &'a LocusQueryResult,
    carriers: &'a [CarrierCall],
    columns: Vec<ArrowColumn>,
    schema: SchemaRef,
    contig_name: String,
    uid_hex: String,
    consequence: Option<String>,
    cursor: usize,
    batch_size: usize,
}

impl<'a> CarrierArrowBatchIter<'a> {
    pub(super) fn new(
        site: &'a CohortVariantSite,
        result: &'a LocusQueryResult,
        carriers: &'a [CarrierCall],
        contigs: &'a ContigRegistry,
        annotations: Option<&'a AlleleAnnotationTable>,
        config: &ArrowProjectionConfig,
        batch_size: usize,
    ) -> Self {
        let chunk = if batch_size == 0 {
            DEFAULT_ARROW_BATCH_ROWS
        } else {
            batch_size
        };
        let allowed = evaluate_consequence_pushdown(annotations, config);
        let excluded = allowed
            .as_ref()
            .is_some_and(|set| !set.contains(&site.allele_uid));
        let start_cursor = if excluded { carriers.len() } else { 0 };
        Self {
            site,
            result,
            carriers,
            columns: config.columns.clone(),
            schema: build_projection_schema(&config.columns),
            contig_name: contigs.name_or_fallback(site.contig),
            uid_hex: encode_uid_hex(&site.allele_uid),
            consequence: lookup_consequence_label(annotations, &site.allele_uid),
            cursor: start_cursor,
            batch_size: chunk,
        }
    }

    /// Returns the Arrow [`SchemaRef`] shared by all yielded batches.
    #[must_use]
    pub fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }

    /// Adapts this iterator into an Apache Arrow [`arrow_array::RecordBatchReader`].
    #[must_use]
    pub fn into_record_batch_reader(self) -> ArrowRecordBatchReader<Self> {
        let schema = self.schema();
        ArrowRecordBatchReader::new(schema, self)
    }
}

impl Iterator for CarrierArrowBatchIter<'_> {
    type Item = Result<RecordBatch, CoreError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.cursor >= self.carriers.len() {
            return None;
        }
        let end = self
            .cursor
            .saturating_add(self.batch_size)
            .min(self.carriers.len());
        let slice = self.carriers.get(self.cursor..end)?;
        self.cursor = end;
        if slice.is_empty() {
            return None;
        }

        let mut accs: Vec<ColumnAcc> = self
            .columns
            .iter()
            .map(|&col| ColumnAcc::with_capacity(col, slice.len()))
            .collect();
        for call in slice {
            append_carrier_row_to_accs(
                &mut accs,
                &self.contig_name,
                self.site.pos_0based,
                &self.uid_hex,
                self.consequence.as_deref(),
                self.result,
                call,
            );
        }
        Some(finish_batch(Arc::clone(&self.schema), accs))
    }
}
