//! Apache Arrow v60 `RecordBatch` projection with `FieldId` column selection,
//! [`AlleleAnnotationTable`] consequence-bitmap predicate pushdown, and `JSON` export.

use std::collections::BTreeSet;
use std::sync::Arc;

use arrow_array::{
    Array, ArrayRef, BooleanArray, Float32Array, RecordBatch, StringArray, UInt8Array, UInt32Array,
    UInt64Array,
};
use arrow_schema::{DataType, Field, Schema};
use serde_json::{Map, Number, Value};
use warptile_capsule::WarpCapsuleData;
use warptile_catalog::{CarrierCall, LocusQueryResult};
use warptile_core::{AlleleUid, CoreError, FieldId, LocusAnchor};
use warptile_stripe::{AlleleAnnotationTable, ConsequenceClass};

use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_tags::{f64_to_f32, format_gt_string};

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

struct ProjectedRow {
    contig: String,
    pos_0based: u32,
    allele_uid_hex: String,
    subject_id: Option<u64>,
    dosage: Option<u8>,
    gt: Option<String>,
    filter: Option<String>,
    pass: Option<bool>,
    gq: Option<u8>,
    dp: Option<u32>,
    vaf: Option<f32>,
    ps: Option<u32>,
    m5mc: Option<u8>,
    m5hmc: Option<u8>,
    ac: Option<u64>,
    an_non_star: Option<u64>,
    star_ac: Option<u64>,
    hom_alt: Option<u64>,
    consequence: Option<String>,
}

/// Projects a single `.warp` capsule into an Apache Arrow [`RecordBatch`], pushing down any
/// consequence filter onto `annotations` before materializing arrays.
///
/// # Errors
/// Returns [`CoreError::Codec`] if Arrow schema/batch construction fails.
pub fn project_capsule_to_record_batch(
    data: &WarpCapsuleData,
    contigs: &ContigRegistry,
    annotations: Option<&AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
) -> Result<RecordBatch, CoreError> {
    let allowed = evaluate_consequence_pushdown(annotations, config);
    let mut rows = Vec::new();
    for rec in &data.records {
        if let Some(set) = &allowed
            && !set.contains(&rec.allele_uid)
        {
            continue;
        }
        let (contig_name, pos_0based) = match rec.anchor {
            LocusAnchor::Linear {
                contig, pos_0based, ..
            } => (contigs.name_or_fallback(contig), pos_0based),
            LocusAnchor::RegionRepeat {
                contig,
                start_0based,
                ..
            } => (contigs.name_or_fallback(contig), start_0based),
            LocusAnchor::GraphSnarl { start_node_id, .. } => (
                "GRAPH".to_owned(),
                u32::try_from(start_node_id).unwrap_or(u32::MAX),
            ),
        };
        let alt_idx = rec.source_alt_index.max(1);
        let dosage = rec.gt.alt_dosage_for(alt_idx);
        let pass = rec.filter.is_empty() || rec.filter.iter().all(|f| f == "PASS");
        let filter_str = if rec.filter.is_empty() {
            ".".to_owned()
        } else {
            rec.filter.join(";")
        };
        let vaf = rec
            .somatic_vaf
            .map(|v| f64_to_f32(v.to_fraction()))
            .or_else(|| {
                let ad = rec.alt_depth?;
                (rec.dp > 0).then(|| f64_to_f32(f64::from(ad) / f64::from(rec.dp)))
            });
        rows.push(ProjectedRow {
            contig: contig_name,
            pos_0based,
            allele_uid_hex: encode_uid_hex(&rec.allele_uid),
            subject_id: Some(data.subject.0),
            dosage: Some(dosage),
            gt: Some(format_gt_string(&rec.gt)),
            filter: Some(filter_str),
            pass: Some(pass),
            gq: Some(rec.gq),
            dp: Some(rec.dp),
            vaf,
            ps: rec.phase.phase_set,
            m5mc: rec.m5mc,
            m5hmc: rec.m5hmc,
            ac: None,
            an_non_star: None,
            star_ac: None,
            hom_alt: None,
            consequence: lookup_consequence_label(annotations, &rec.allele_uid),
        });
    }
    build_record_batch(&rows, &config.columns)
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
    let allowed = evaluate_consequence_pushdown(annotations, config);
    let mut rows = Vec::new();
    for (site, res) in entries {
        if let Some(set) = &allowed
            && !set.contains(&site.allele_uid)
        {
            continue;
        }
        rows.push(ProjectedRow {
            contig: contigs.name_or_fallback(site.contig),
            pos_0based: site.pos_0based,
            allele_uid_hex: encode_uid_hex(&site.allele_uid),
            subject_id: None,
            dosage: None,
            gt: None,
            filter: Some("PASS".to_owned()),
            pass: Some(true),
            gq: None,
            dp: None,
            vaf: None,
            ps: None,
            m5mc: None,
            m5hmc: None,
            ac: Some(res.ac),
            an_non_star: Some(res.an.an_non_star),
            star_ac: Some(res.an.star_ac),
            hom_alt: Some(res.hom_alt_subjects),
            consequence: lookup_consequence_label(annotations, &site.allele_uid),
        });
    }
    build_record_batch(&rows, &config.columns)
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
    let allowed = evaluate_consequence_pushdown(annotations, config);
    if let Some(set) = &allowed
        && !set.contains(&site.allele_uid)
    {
        return build_record_batch(&[], &config.columns);
    }
    let contig_name = contigs.name_or_fallback(site.contig);
    let uid_hex = encode_uid_hex(&site.allele_uid);
    let consequence = lookup_consequence_label(annotations, &site.allele_uid);
    let rows: Vec<ProjectedRow> = carriers
        .iter()
        .map(|c| {
            let gt_str = match (c.dosage, c.phased) {
                (0, true) => "0|0",
                (0, false) => "0/0",
                (1, true) => "0|1",
                (1, false) => "0/1",
                (_, true) => "1|1",
                (_, false) => "1/1",
            };
            ProjectedRow {
                contig: contig_name.clone(),
                pos_0based: site.pos_0based,
                allele_uid_hex: uid_hex.clone(),
                subject_id: Some(c.subject.0),
                dosage: Some(c.dosage),
                gt: Some(gt_str.to_owned()),
                filter: Some(if c.pass { "PASS" } else { "FAIL" }.to_owned()),
                pass: Some(c.pass),
                gq: Some(c.gq),
                dp: None,
                vaf: None,
                ps: None,
                m5mc: None,
                m5hmc: None,
                ac: Some(result.ac),
                an_non_star: Some(result.an.an_non_star),
                star_ac: Some(result.an.star_ac),
                hom_alt: Some(result.hom_alt_subjects),
                consequence: consequence.clone(),
            }
        })
        .collect();
    build_record_batch(&rows, &config.columns)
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
    use std::fmt::Write as _;
    let bytes = uid.to_bytes();
    let mut out = String::with_capacity(bytes.len().saturating_mul(2));
    for b in bytes {
        let _ = write!(&mut out, "{b:02x}");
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

fn evaluate_consequence_pushdown(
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

fn lookup_consequence_label(
    annotations: Option<&AlleleAnnotationTable>,
    uid: &AlleleUid,
) -> Option<String> {
    let table = annotations?;
    let row = table.row_id(uid)?;
    let set = table.consequences(row)?;
    let names: Vec<&'static str> = set.iter().map(consequence_class_name).collect();
    (!names.is_empty()).then(|| names.join(","))
}

fn build_record_batch(
    rows: &[ProjectedRow],
    columns: &[ArrowColumn],
) -> Result<RecordBatch, CoreError> {
    let fields: Vec<Field> = columns.iter().map(|c| c.field()).collect();
    let schema = Arc::new(Schema::new(fields));
    if columns.is_empty() {
        return Ok(RecordBatch::new_empty(schema));
    }
    let arrays: Vec<ArrayRef> = columns
        .iter()
        .map(|&col| build_column_array(rows, col))
        .collect();
    RecordBatch::try_new(schema, arrays)
        .map_err(|e| CoreError::Codec(format!("Arrow RecordBatch build: {e}")))
}

fn build_column_array(rows: &[ProjectedRow], col: ArrowColumn) -> ArrayRef {
    match col {
        ArrowColumn::Contig => Arc::new(StringArray::from_iter_values(
            rows.iter().map(|r| r.contig.as_str()),
        )),
        ArrowColumn::Pos0Based => Arc::new(UInt32Array::from_iter_values(
            rows.iter().map(|r| r.pos_0based),
        )),
        ArrowColumn::AlleleUidHex => Arc::new(StringArray::from_iter_values(
            rows.iter().map(|r| r.allele_uid_hex.as_str()),
        )),
        ArrowColumn::SubjectId => {
            Arc::new(UInt64Array::from_iter(rows.iter().map(|r| r.subject_id)))
        }
        ArrowColumn::Dosage => Arc::new(UInt8Array::from_iter(rows.iter().map(|r| r.dosage))),
        ArrowColumn::Gt => Arc::new(StringArray::from_iter(rows.iter().map(|r| r.gt.as_deref()))),
        ArrowColumn::Filter => Arc::new(StringArray::from_iter(
            rows.iter().map(|r| r.filter.as_deref()),
        )),
        ArrowColumn::Pass => Arc::new(BooleanArray::from_iter(rows.iter().map(|r| r.pass))),
        ArrowColumn::Gq => Arc::new(UInt8Array::from_iter(rows.iter().map(|r| r.gq))),
        ArrowColumn::Dp => Arc::new(UInt32Array::from_iter(rows.iter().map(|r| r.dp))),
        ArrowColumn::Vaf => Arc::new(Float32Array::from_iter(rows.iter().map(|r| r.vaf))),
        ArrowColumn::PhaseSet => Arc::new(UInt32Array::from_iter(rows.iter().map(|r| r.ps))),
        ArrowColumn::M5mc => Arc::new(UInt8Array::from_iter(rows.iter().map(|r| r.m5mc))),
        ArrowColumn::M5hmc => Arc::new(UInt8Array::from_iter(rows.iter().map(|r| r.m5hmc))),
        ArrowColumn::Ac => Arc::new(UInt64Array::from_iter(rows.iter().map(|r| r.ac))),
        ArrowColumn::AnNonStar => {
            Arc::new(UInt64Array::from_iter(rows.iter().map(|r| r.an_non_star)))
        }
        ArrowColumn::StarAc => Arc::new(UInt64Array::from_iter(rows.iter().map(|r| r.star_ac))),
        ArrowColumn::HomAlt => Arc::new(UInt64Array::from_iter(rows.iter().map(|r| r.hom_alt))),
        ArrowColumn::Consequence => Arc::new(StringArray::from_iter(
            rows.iter().map(|r| r.consequence.as_deref()),
        )),
    }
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
