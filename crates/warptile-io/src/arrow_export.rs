//! Apache Arrow v60 `RecordBatch` projection and `8,192`-row streaming export with `FieldId`
//! column selection, [`AlleleAnnotationTable`] consequence-bitmap predicate pushdown, haploid &
//! spanning-deletion (`*`) `GT` formatting, and `JSON` export.

mod binary;
mod stream;

use std::collections::BTreeSet;

use arrow_array::{
    Array, BooleanArray, Float32Array, RecordBatch, StringArray, UInt8Array, UInt32Array,
    UInt64Array,
};
use arrow_schema::{DataType, Field};
use serde_json::{Map, Number, Value};
use warptile_capsule::WarpCapsuleData;
use warptile_catalog::{CarrierCall, LocusQueryResult};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, CoreError, FieldId,
    PloidyException,
};
use warptile_stripe::{AlleleAnnotationTable, ConsequenceClass};

pub use self::binary::{
    ParquetCompression, ParquetExportOptions, write_arrow_ipc_batches, write_parquet_batches,
};
pub use self::stream::{
    ArrowRecordBatchReader, CapsuleArrowBatchIter, CarrierArrowBatchIter, LocusArrowBatchIter,
};
use self::stream::{
    ColumnAcc, append_capsule_record_to_accs, append_carrier_row_to_accs, append_locus_row_to_accs,
    build_projection_schema, collect_capsule_star_map, finish_batch,
};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_tags::format_gt_string_with_star;

/// Default row count per streamed Arrow [`RecordBatch`] (`8,192` rows).
pub const DEFAULT_ARROW_BATCH_ROWS: usize = 8_192;

/// Synthetic [`FieldId`] projecting cohort germline `AC`.
pub const FIELD_AC: FieldId = FieldId(200);
/// Synthetic [`FieldId`] projecting cohort `AN_NON_STAR`.
pub const FIELD_AN_NON_STAR: FieldId = FieldId(201);
/// Synthetic [`FieldId`] projecting cohort `STAR_AC`.
pub const FIELD_STAR_AC: FieldId = FieldId(202);
/// Synthetic [`FieldId`] projecting cohort `HOM_ALT`.
pub const FIELD_HOM_ALT: FieldId = FieldId(203);
/// Synthetic [`FieldId`] projecting functional consequence labels.
pub const FIELD_CONSEQUENCE: FieldId = FieldId::ANNOTATION_BASE;

/// Selectable columns in an exported Arrow [`RecordBatch`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ArrowColumn {
    /// Contig name (`Utf8`).
    Contig,
    /// Zero-based genomic start coordinate (`UInt32`).
    Pos0Based,
    /// Hex-encoded 64-byte [`AlleleUid`] (`Utf8`).
    AlleleUidHex,
    /// Subject identifier (`UInt64`, nullable).
    SubjectId,
    /// Alternate allele dosage `0..=2` (`UInt8`, nullable, maps to `FieldId::GT`).
    Dosage,
    /// Formatted `VCF` genotype string (`Utf8`, nullable, maps to `FieldId::GT`).
    Gt,
    /// `FILTER` string (`Utf8`, nullable, maps to `FieldId::FILTER`).
    Filter,
    /// Boolean `FILTER == PASS` (`Boolean`, nullable).
    Pass,
    /// Genotype quality (`UInt8`, nullable, maps to `FieldId::GQ`).
    Gq,
    /// Read depth (`UInt32`, nullable, maps to `FieldId::DP`).
    Dp,
    /// Variant allele fraction (`Float32`, nullable, maps to `FieldId::VAF`).
    Vaf,
    /// Phase set (`UInt32`, nullable, maps to `FieldId::PS`).
    PhaseSet,
    /// 5-methylcytosine score (`UInt8`, nullable, maps to `FieldId::M5MC`).
    M5mc,
    /// 5-hydroxymethylcytosine score (`UInt8`, nullable, maps to `FieldId::M5HMC`).
    M5hmc,
    /// Cohort germline allele count (`UInt64`, nullable).
    Ac,
    /// Cohort non-star allele number (`UInt64`, nullable).
    AnNonStar,
    /// Cohort spanning-deletion (`*`) allele count (`UInt64`, nullable).
    StarAc,
    /// Cohort homozygous-alternate carrier count (`UInt64`, nullable).
    HomAlt,
    /// Comma-separated [`ConsequenceClass`] names (`Utf8`, nullable).
    Consequence,
}

impl ArrowColumn {
    /// Returns the Arrow column name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Contig => "contig",
            Self::Pos0Based => "pos_0based",
            Self::AlleleUidHex => "allele_uid",
            Self::SubjectId => "subject_id",
            Self::Dosage => "dosage",
            Self::Gt => "gt",
            Self::Filter => "filter",
            Self::Pass => "pass",
            Self::Gq => "gq",
            Self::Dp => "dp",
            Self::Vaf => "vaf",
            Self::PhaseSet => "ps",
            Self::M5mc => "m5mc",
            Self::M5hmc => "m5hmc",
            Self::Ac => "ac",
            Self::AnNonStar => "an_non_star",
            Self::StarAc => "star_ac",
            Self::HomAlt => "hom_alt",
            Self::Consequence => "consequence",
        }
    }

    /// Returns the Arrow [`Field`] definition for this column.
    #[must_use]
    pub fn field(self) -> Field {
        match self {
            Self::Contig | Self::AlleleUidHex => Field::new(self.name(), DataType::Utf8, false),
            Self::Pos0Based => Field::new(self.name(), DataType::UInt32, false),
            Self::SubjectId | Self::Ac | Self::AnNonStar | Self::StarAc | Self::HomAlt => {
                Field::new(self.name(), DataType::UInt64, true)
            }
            Self::Dosage | Self::Gq | Self::M5mc | Self::M5hmc => {
                Field::new(self.name(), DataType::UInt8, true)
            }
            Self::Dp | Self::PhaseSet => Field::new(self.name(), DataType::UInt32, true),
            Self::Vaf => Field::new(self.name(), DataType::Float32, true),
            Self::Pass => Field::new(self.name(), DataType::Boolean, true),
            Self::Gt | Self::Filter | Self::Consequence => {
                Field::new(self.name(), DataType::Utf8, true)
            }
        }
    }

    /// Maps a Warptile [`FieldId`] to its projected Arrow column(s).
    #[must_use]
    pub fn from_field_id(field: FieldId) -> Vec<Self> {
        match field {
            FieldId::GT => vec![Self::Dosage, Self::Gt],
            FieldId::FILTER => vec![Self::Filter, Self::Pass],
            FieldId::GQ => vec![Self::Gq],
            FieldId::DP => vec![Self::Dp],
            FieldId::VAF => vec![Self::Vaf],
            FieldId::PS => vec![Self::PhaseSet],
            FieldId::M5MC => vec![Self::M5mc],
            FieldId::M5HMC => vec![Self::M5hmc],
            FIELD_AC => vec![Self::Ac],
            FIELD_AN_NON_STAR => vec![Self::AnNonStar],
            FIELD_STAR_AC => vec![Self::StarAc],
            FIELD_HOM_ALT => vec![Self::HomAlt],
            FIELD_CONSEQUENCE => vec![Self::Consequence],
            _ => Vec::new(),
        }
    }
}

/// Column projection and [`AlleleAnnotationTable`] predicate pushdown configuration.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ArrowProjectionConfig {
    /// Ordered columns to project into the [`RecordBatch`].
    pub columns: Vec<ArrowColumn>,
    /// Optional consequence-class predicate pushed down onto [`AlleleAnnotationTable`] bitmaps.
    pub consequence_filter: Option<Vec<ConsequenceClass>>,
    /// If `true`, rows must match ALL classes in `consequence_filter`; otherwise ANY.
    pub require_all_consequences: bool,
}

impl ArrowProjectionConfig {
    /// Default projection for per-callset capsule rows.
    #[must_use]
    pub fn default_callset() -> Self {
        Self {
            columns: vec![
                ArrowColumn::Contig,
                ArrowColumn::Pos0Based,
                ArrowColumn::AlleleUidHex,
                ArrowColumn::SubjectId,
                ArrowColumn::Dosage,
                ArrowColumn::Gt,
                ArrowColumn::Filter,
                ArrowColumn::Gq,
                ArrowColumn::Dp,
                ArrowColumn::Vaf,
                ArrowColumn::Consequence,
            ],
            consequence_filter: None,
            require_all_consequences: false,
        }
    }

    /// Default projection for cohort locus-summary rows.
    #[must_use]
    pub fn cohort_summary() -> Self {
        Self {
            columns: vec![
                ArrowColumn::Contig,
                ArrowColumn::Pos0Based,
                ArrowColumn::AlleleUidHex,
                ArrowColumn::Ac,
                ArrowColumn::AnNonStar,
                ArrowColumn::StarAc,
                ArrowColumn::HomAlt,
                ArrowColumn::Consequence,
            ],
            consequence_filter: None,
            require_all_consequences: false,
        }
    }

    /// Builds a projection starting with `(contig, pos_0based, allele_uid)` followed by the
    /// Arrow columns mapped from `fields`.
    #[must_use]
    pub fn from_field_ids(fields: &[FieldId]) -> Self {
        let mut columns = vec![
            ArrowColumn::Contig,
            ArrowColumn::Pos0Based,
            ArrowColumn::AlleleUidHex,
        ];
        for &field in fields {
            for col in ArrowColumn::from_field_id(field) {
                if !columns.contains(&col) {
                    columns.push(col);
                }
            }
        }
        Self {
            columns,
            consequence_filter: None,
            require_all_consequences: false,
        }
    }

    /// Adds an `OR` consequence predicate pushed down to [`AlleleAnnotationTable`] bitmaps.
    #[must_use]
    pub fn with_consequences(mut self, classes: Vec<ConsequenceClass>) -> Self {
        self.consequence_filter = Some(classes);
        self.require_all_consequences = false;
        self
    }

    /// Adds an `AND` consequence predicate pushed down to [`AlleleAnnotationTable`] bitmaps.
    #[must_use]
    pub fn with_all_consequences(mut self, classes: Vec<ConsequenceClass>) -> Self {
        self.consequence_filter = Some(classes);
        self.require_all_consequences = true;
        self
    }
}

/// Formats a [`CarrierCall`] as a `VCF`-compliant genotype string, preserving 0-ploidy `"."`,
/// haploid `"0"` / `"1"` / `"*"`, and diploid spanning-deletion `"0/*"` / `"1/*"` / `"*/*"`
/// (or phased `"0|*"` / `"1|*"` / `"*|*"`).
#[must_use]
pub const fn format_carrier_gt(call: &CarrierCall) -> &'static str {
    match call.ploidy {
        0 => ".",
        1 => {
            if call.dosage >= 1 {
                "1"
            } else if call.star_dosage >= 1 {
                "*"
            } else {
                "0"
            }
        }
        _ => match (call.star_dosage, call.dosage, call.hom, call.phased) {
            (2.., _, _, true) => "*|*",
            (2.., _, _, false) => "*/*",
            (1, 1.., _, true) => "1|*",
            (1, 1.., _, false) => "1/*",
            (1, 0, _, true) => "0|*",
            (1, 0, _, false) => "0/*",
            (0, _, true, true) | (0, 2.., _, true) => "1|1",
            (0, _, true, false) | (0, 2.., _, false) => "1/1",
            (0, 1, false, true) => "0|1",
            (0, 1, false, false) => "0/1",
            (0, 0, false, true) => "0|0",
            (0, 0, false, false) => "0/0",
        },
    }
}

/// Formats a [`CapsuleVariantRecord`]'s genotype for Arrow export, preserving haploid `"0"`,
/// `"1"`, `"."`, 0-ploidy overrides, and spanning-deletion `"*"` alleles.
#[must_use]
pub fn format_capsule_record_gt(
    rec: &CapsuleVariantRecord,
    star_allele_1based: Option<u16>,
) -> String {
    if rec.ploidy_override == Some(PloidyException::ZeroCopy) || rec.gt.alleles.is_empty() {
        return ".".to_owned();
    }
    let rec_is_star = rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
        || matches!(
            &rec.payload,
            AllelePayload::LinearAlt { alt_bases, .. } if alt_bases == b"*"
        );
    let star_idx = star_allele_1based.or_else(|| rec_is_star.then(|| rec.source_alt_index.max(1)));

    if rec.ploidy_override == Some(PloidyException::Haploid) && rec.gt.alleles.len() > 1 {
        let called = rec
            .gt
            .alleles
            .iter()
            .copied()
            .flatten()
            .find(|&a| a > 0)
            .or_else(|| rec.gt.alleles.first().copied().flatten());
        return match called {
            None => ".".to_owned(),
            Some(a) if Some(a) == star_idx => "*".to_owned(),
            Some(a) => a.to_string(),
        };
    }
    format_gt_string_with_star(&rec.gt, star_idx)
}

/// Projects a single `.warp` capsule into an Apache Arrow [`RecordBatch`], pushing down any
/// consequence filter onto `annotations` before building columnar Arrow arrays.
///
/// # Errors
/// Returns [`CoreError::Codec`] if Arrow schema/batch construction fails.
pub fn project_capsule_to_record_batch(
    data: &WarpCapsuleData,
    contigs: &ContigRegistry,
    annotations: Option<&AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
) -> Result<RecordBatch, CoreError> {
    let schema = build_projection_schema(&config.columns);
    if config.columns.is_empty() {
        return Ok(RecordBatch::new_empty(schema));
    }
    let allowed = evaluate_consequence_pushdown(annotations, config);
    let star_map = collect_capsule_star_map(data);
    let mut accs: Vec<ColumnAcc> = config
        .columns
        .iter()
        .map(|&col| ColumnAcc::with_capacity(col, data.records.len()))
        .collect();
    for rec in data.records.iter().filter(|r| !r.is_reference_site()) {
        if let Some(set) = &allowed
            && !set.contains(&rec.allele_uid)
        {
            continue;
        }
        append_capsule_record_to_accs(&mut accs, data, rec, &star_map, contigs, annotations);
    }
    finish_batch(schema, accs)
}

/// Single-batch capsule Arrow export alias alongside chunked [`export_arrow_batches`].
///
/// # Errors
/// Propagates [`project_capsule_to_record_batch`] errors.
pub fn export_arrow_batch(
    data: &WarpCapsuleData,
    contigs: &ContigRegistry,
    annotations: Option<&AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
) -> Result<RecordBatch, CoreError> {
    project_capsule_to_record_batch(data, contigs, annotations, config)
}

/// Streams chunked Apache Arrow [`RecordBatch`]es of at most `batch_size` rows (defaulting to
/// [`DEFAULT_ARROW_BATCH_ROWS`] = `8,192` when `batch_size == 0`) from a `.warp` capsule without
/// materializing intermediate row structs.
#[must_use]
pub fn export_arrow_batches<'a>(
    data: &'a WarpCapsuleData,
    contigs: &'a ContigRegistry,
    annotations: Option<&'a AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
    batch_size: usize,
) -> CapsuleArrowBatchIter<'a> {
    CapsuleArrowBatchIter::new(data, contigs, annotations, config, batch_size)
}

/// Streams chunked Apache Arrow [`RecordBatch`]es of at most `batch_size` rows from cohort locus
/// query summaries.
#[must_use]
pub fn export_locus_arrow_batches<'a>(
    entries: &'a [(CohortVariantSite, LocusQueryResult)],
    contigs: &'a ContigRegistry,
    annotations: Option<&'a AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
    batch_size: usize,
) -> LocusArrowBatchIter<'a> {
    LocusArrowBatchIter::new(entries, contigs, annotations, config, batch_size)
}

/// Streams chunked Apache Arrow [`RecordBatch`]es of at most `batch_size` rows from per-carrier
/// calls at a locus.
#[must_use]
pub fn export_carrier_arrow_batches<'a>(
    site: &'a CohortVariantSite,
    result: &'a LocusQueryResult,
    carriers: &'a [CarrierCall],
    contigs: &'a ContigRegistry,
    annotations: Option<&'a AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
    batch_size: usize,
) -> CarrierArrowBatchIter<'a> {
    CarrierArrowBatchIter::new(
        site,
        result,
        carriers,
        contigs,
        annotations,
        config,
        batch_size,
    )
}

/// Projects cohort locus query summaries into an Apache Arrow [`RecordBatch`] with consequence
/// bitmap predicate pushdown.
///
/// # Errors
/// Returns [`CoreError::Codec`] if Arrow schema/batch construction fails.
pub fn project_locus_results_to_record_batch(
    entries: &[(CohortVariantSite, LocusQueryResult)],
    contigs: &ContigRegistry,
    annotations: Option<&AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
) -> Result<RecordBatch, CoreError> {
    let schema = build_projection_schema(&config.columns);
    if config.columns.is_empty() {
        return Ok(RecordBatch::new_empty(schema));
    }
    let allowed = evaluate_consequence_pushdown(annotations, config);
    let mut accs: Vec<ColumnAcc> = config
        .columns
        .iter()
        .map(|&col| ColumnAcc::with_capacity(col, entries.len()))
        .collect();
    for (site, res) in entries {
        if let Some(set) = &allowed
            && !set.contains(&site.allele_uid)
        {
            continue;
        }
        append_locus_row_to_accs(&mut accs, site, res, contigs, annotations);
    }
    finish_batch(schema, accs)
}

/// Projects per-carrier calls at one variant site into an Apache Arrow [`RecordBatch`].
///
/// # Errors
/// Returns [`CoreError::Codec`] if Arrow schema/batch construction fails.
pub fn project_carriers_to_record_batch(
    site: &CohortVariantSite,
    result: &LocusQueryResult,
    carriers: &[CarrierCall],
    contigs: &ContigRegistry,
    annotations: Option<&AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
) -> Result<RecordBatch, CoreError> {
    let schema = build_projection_schema(&config.columns);
    if config.columns.is_empty() {
        return Ok(RecordBatch::new_empty(schema));
    }
    let allowed = evaluate_consequence_pushdown(annotations, config);
    if let Some(set) = &allowed
        && !set.contains(&site.allele_uid)
    {
        let empty_accs: Vec<ColumnAcc> = config
            .columns
            .iter()
            .map(|&col| ColumnAcc::with_capacity(col, 0))
            .collect();
        return finish_batch(schema, empty_accs);
    }
    let contig_name = contigs.name_or_fallback(site.contig);
    let uid_hex = encode_uid_hex(&site.allele_uid);
    let consequence = lookup_consequence_label(annotations, &site.allele_uid);
    let mut accs: Vec<ColumnAcc> = config
        .columns
        .iter()
        .map(|&col| ColumnAcc::with_capacity(col, carriers.len()))
        .collect();
    for call in carriers {
        append_carrier_row_to_accs(
            &mut accs,
            &contig_name,
            site.pos_0based,
            &uid_hex,
            consequence.as_deref(),
            result,
            call,
        );
    }
    finish_batch(schema, accs)
}

/// Converts an Arrow [`RecordBatch`] to a JSON array of row objects for CLI inspection/export.
///
/// # Errors
/// Returns [`CoreError::Codec`] if an unsupported Arrow column data type is encountered.
pub fn record_batch_to_json(batch: &RecordBatch) -> Result<Value, CoreError> {
    let schema = batch.schema();
    let mut rows = Vec::with_capacity(batch.num_rows());
    for row_idx in 0..batch.num_rows() {
        let mut obj = Map::with_capacity(batch.num_columns());
        for (col_idx, field) in schema.fields().iter().enumerate() {
            let col = batch.column(col_idx);
            let cell = arrow_cell_to_json(col.as_ref(), row_idx)?;
            obj.insert(field.name().clone(), cell);
        }
        rows.push(Value::Object(obj));
    }
    Ok(Value::Array(rows))
}

/// Formats an Arrow [`RecordBatch`] as pretty-printed `JSON`.
///
/// # Errors
/// Propagates [`record_batch_to_json`] or serialization errors.
pub fn record_batch_to_json_string(batch: &RecordBatch) -> Result<String, CoreError> {
    let val = record_batch_to_json(batch)?;
    serde_json::to_string_pretty(&val)
        .map_err(|e| CoreError::Codec(format!("Arrow JSON serialize: {e}")))
}

/// Returns the canonical lowercase string label of a [`ConsequenceClass`].
#[must_use]
pub const fn consequence_class_name(class: ConsequenceClass) -> &'static str {
    match class {
        ConsequenceClass::Missense => "missense",
        ConsequenceClass::LossOfFunction => "loss_of_function",
        ConsequenceClass::Synonymous => "synonymous",
        ConsequenceClass::Splice => "splice",
        ConsequenceClass::Intronic => "intronic",
        ConsequenceClass::Intergenic => "intergenic",
        ConsequenceClass::Regulatory => "regulatory",
        ConsequenceClass::Structural => "structural",
        ConsequenceClass::RepeatExpansion => "repeat_expansion",
    }
}

/// Encodes a 64-byte [`AlleleUid`] as lowercase hexadecimal (128 ASCII characters).
#[must_use]
pub fn encode_uid_hex(uid: &AlleleUid) -> String {
    let bytes = uid.to_bytes();
    let mut out = String::with_capacity(bytes.len().saturating_mul(2));
    for b in bytes {
        for nibble in [b >> 4, b & 15] {
            out.push(char::from_digit(u32::from(nibble), 16).unwrap_or('0'));
        }
    }
    out
}

/// Parses a 128-character hexadecimal [`AlleleUid`].
///
/// # Errors
/// Returns [`CoreError::InvalidAllele`] if the input length or hex characters are invalid.
pub fn decode_uid_hex(hex: &str) -> Result<AlleleUid, CoreError> {
    if hex.len() != AlleleUid::WIRE_LEN.saturating_mul(2) {
        return Err(CoreError::InvalidAllele(format!(
            "expected 128 hex chars for AlleleUid, got {}",
            hex.len()
        )));
    }
    let mut bytes = [0_u8; AlleleUid::WIRE_LEN];
    for (idx, dst) in bytes.iter_mut().enumerate() {
        let start = idx.saturating_mul(2);
        let pair = hex
            .get(start..start.saturating_add(2))
            .ok_or_else(|| CoreError::InvalidAllele("hex slice bounds".to_owned()))?;
        *dst = u8::from_str_radix(pair, 16)
            .map_err(|e| CoreError::InvalidAllele(format!("invalid AlleleUid hex: {e}")))?;
    }
    AlleleUid::from_bytes(bytes)
}

pub(super) fn evaluate_consequence_pushdown(
    annotations: Option<&AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
) -> Option<BTreeSet<AlleleUid>> {
    let classes = config.consequence_filter.as_ref()?;
    let Some(table) = annotations else {
        return Some(BTreeSet::new());
    };
    let matched = if config.require_all_consequences {
        table.query_by_consequences_and(classes)
    } else {
        table.query_by_consequences_or(classes)
    };
    Some(matched.into_iter().collect())
}

pub(super) fn lookup_consequence_label(
    annotations: Option<&AlleleAnnotationTable>,
    uid: &AlleleUid,
) -> Option<String> {
    let table = annotations?;
    let row = table.row_id(uid)?;
    let set = table.consequences(row)?;
    let names: Vec<&'static str> = set.iter().map(consequence_class_name).collect();
    (!names.is_empty()).then(|| names.join(","))
}

fn arrow_cell_to_json(array: &dyn Array, row: usize) -> Result<Value, CoreError> {
    if array.is_null(row) {
        return Ok(Value::Null);
    }
    if let Some(a) = array.as_any().downcast_ref::<StringArray>() {
        return Ok(Value::String(a.value(row).to_owned()));
    }
    if let Some(a) = array.as_any().downcast_ref::<UInt8Array>() {
        return Ok(Value::Number(Number::from(a.value(row))));
    }
    if let Some(a) = array.as_any().downcast_ref::<UInt32Array>() {
        return Ok(Value::Number(Number::from(a.value(row))));
    }
    if let Some(a) = array.as_any().downcast_ref::<UInt64Array>() {
        return Ok(Value::Number(Number::from(a.value(row))));
    }
    if let Some(a) = array.as_any().downcast_ref::<BooleanArray>() {
        return Ok(Value::Bool(a.value(row)));
    }
    if let Some(a) = array.as_any().downcast_ref::<Float32Array>() {
        let f = f64::from(a.value(row));
        return Ok(Number::from_f64(f).map_or(Value::Null, Value::Number));
    }
    Err(CoreError::Codec(format!(
        "unsupported Arrow DataType for JSON export: {:?}",
        array.data_type()
    )))
}
