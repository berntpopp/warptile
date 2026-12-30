//! Streaming binary Apache Parquet (Zstd) and Arrow IPC (Feather v2) writers for projected
//! Arrow [`RecordBatch`] streams.

use std::io::Write;
use std::sync::Arc;

use arrow_array::{
    Array, BooleanArray, Float32Array, Float64Array, RecordBatch, RecordBatchReader, StringArray,
    UInt8Array, UInt32Array, UInt64Array,
};
use arrow_ipc::writer::FileWriter as ArrowIpcFileWriter;
use arrow_schema::{ArrowError, SchemaRef};
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::properties::WriterProperties;
use serde_json::{Map, Number, Value};
use warptile_core::CoreError;

/// Compression codec for binary Parquet exports.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ParquetCompression {
    /// Zstandard level 3 (compact, fast, widely supported across Polars/DuckDB/PyArrow).
    #[default]
    Zstd,
    /// Uncompressed Parquet pages.
    Uncompressed,
}

/// Configuration for streaming binary Parquet export.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ParquetExportOptions {
    /// Compression codec applied to Parquet data pages.
    pub compression: ParquetCompression,
    /// Target maximum number of rows per Parquet row group.
    pub max_row_group_rows: usize,
}

impl Default for ParquetExportOptions {
    fn default() -> Self {
        Self {
            compression: ParquetCompression::Zstd,
            max_row_group_rows: super::DEFAULT_ARROW_BATCH_ROWS.saturating_mul(8),
        }
    }
}

/// Streams Arrow [`RecordBatch`]es into a binary Apache Parquet file using `options`.
///
/// Always emits a valid Parquet file with schema footer even when `batches` yields zero rows.
/// Returns the total number of rows written.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on batch, encoding, or write failure.
pub fn write_parquet_batches<W, I>(
    writer: W,
    schema: SchemaRef,
    batches: I,
    options: ParquetExportOptions,
) -> Result<u64, CoreError>
where
    W: Write + Send,
    I: IntoIterator<Item = Result<RecordBatch, CoreError>>,
{
    let compression = match options.compression {
        ParquetCompression::Zstd => Compression::ZSTD(ZstdLevel::default()),
        ParquetCompression::Uncompressed => Compression::UNCOMPRESSED,
    };
    let props = WriterProperties::builder()
        .set_compression(compression)
        .set_max_row_group_row_count(Some(options.max_row_group_rows.max(1)))
        .build();
    let mut pw = ArrowWriter::try_new(writer, schema, Some(props))
        .map_err(|e| CoreError::Codec(format!("Parquet writer init: {e}")))?;
    let mut rows = 0_u64;
    for batch in batches {
        let batch = batch?;
        let n = u64::try_from(batch.num_rows()).unwrap_or(u64::MAX);
        pw.write(&batch)
            .map_err(|e| CoreError::Storage(format!("Parquet write batch: {e}")))?;
        rows = rows.saturating_add(n);
    }
    pw.close()
        .map_err(|e| CoreError::Storage(format!("Parquet close: {e}")))?;
    Ok(rows)
}

/// Streams Arrow [`RecordBatch`]es into a binary Apache Arrow IPC (Feather v2) file.
///
/// Always emits a valid Arrow IPC file readable by `arrow_ipc::reader::FileReader`, `PyArrow`,
/// Polars, and `DuckDB`, even when `batches` yields zero rows. Returns the total number of rows
/// written.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on batch, encoding, or write failure.
pub fn write_arrow_ipc_batches<W, I>(
    writer: W,
    schema: &SchemaRef,
    batches: I,
) -> Result<u64, CoreError>
where
    W: Write,
    I: IntoIterator<Item = Result<RecordBatch, CoreError>>,
{
    let mut iw = ArrowIpcFileWriter::try_new(writer, schema.as_ref())
        .map_err(|e| CoreError::Codec(format!("Arrow IPC writer init: {e}")))?;
    let mut rows = 0_u64;
    for batch in batches {
        let batch = batch?;
        let n = u64::try_from(batch.num_rows()).unwrap_or(u64::MAX);
        iw.write(&batch)
            .map_err(|e| CoreError::Storage(format!("Arrow IPC write batch: {e}")))?;
        rows = rows.saturating_add(n);
    }
    iw.finish()
        .map_err(|e| CoreError::Storage(format!("Arrow IPC finish: {e}")))?;
    Ok(rows)
}

/// Converts an Arrow [`RecordBatch`] into a `JSON` array of row objects.
///
/// # Errors
/// Returns [`CoreError::Codec`] if an unsupported column type is encountered.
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
    if let Some(a) = array.as_any().downcast_ref::<Float64Array>() {
        return Ok(Number::from_f64(a.value(row)).map_or(Value::Null, Value::Number));
    }
    Err(CoreError::Codec(format!(
        "unsupported Arrow DataType for JSON export: {:?}",
        array.data_type()
    )))
}

/// Adapter implementing Apache Arrow's [`RecordBatchReader`] trait over any Warptile chunked
/// Arrow batch iterator.
pub struct ArrowRecordBatchReader<I> {
    schema: SchemaRef,
    inner: I,
}

impl<I> ArrowRecordBatchReader<I> {
    pub(super) const fn new(schema: SchemaRef, inner: I) -> Self {
        Self { schema, inner }
    }
}

impl<I> Iterator for ArrowRecordBatchReader<I>
where
    I: Iterator<Item = Result<RecordBatch, CoreError>>,
{
    type Item = Result<RecordBatch, ArrowError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.inner
            .next()
            .map(|res| res.map_err(|e| ArrowError::ExternalError(Box::new(e))))
    }
}

impl<I> RecordBatchReader for ArrowRecordBatchReader<I>
where
    I: Iterator<Item = Result<RecordBatch, CoreError>>,
{
    fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }
}

#[allow(clippy::cast_precision_loss)]
pub(super) fn allele_af(ac: u64, an_non_star: u64) -> Option<f64> {
    (an_non_star > 0).then(|| (ac as f64) / (an_non_star as f64))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::io::Cursor;

    use arrow_array::{StringArray, UInt32Array, UInt64Array};
    use arrow_ipc::reader::FileReader as ArrowIpcFileReader;
    use bytes::Bytes;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
    use warptile_catalog::{LocusQueryResult, PairwiseConcordance};
    use warptile_core::{AlleleUid, ContigId, LocusAnSummary, VariantClass};

    use super::*;
    use crate::arrow_export::{ArrowProjectionConfig, export_locus_arrow_batches};
    use crate::contig::ContigRegistry;
    use crate::vcf_export::CohortVariantSite;

    fn sample_entries(n: usize) -> (ContigRegistry, Vec<(CohortVariantSite, LocusQueryResult)>) {
        let contigs = ContigRegistry::grch38_default();
        let mut entries = Vec::with_capacity(n);
        for i in 0..n {
            let pos = 100 + u32::try_from(i).unwrap() * 10;
            let uid = AlleleUid::compute_linear(
                warptile_core::CoordSystemDigest::from_descriptor("GRCh38"),
                ContigId(1),
                pos,
                b"A",
                b"G",
            );
            let site = CohortVariantSite {
                contig: ContigId(1),
                pos_0based: pos,
                record_id: Some(format!("rs{i}")),
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
                allele_uid: uid,
                variant_class: VariantClass::Snv,
                svlen: None,
            };
            let ac = u64::try_from(i + 1).unwrap();
            let res = LocusQueryResult {
                contig: ContigId(1),
                pos_0based: pos,
                allele: Some(uid),
                an: LocusAnSummary {
                    an_non_star: 100,
                    star_ac: 2,
                    an_total_with_star: 102,
                    callable_subjects: 51,
                },
                ac,
                ac_pass: ac,
                hom_alt_subjects: u64::try_from(i / 2).unwrap(),
                carrier_subjects: ac,
                zero_ploidy_subjects: 0,
                resolved_by_modality: [0; 8],
                somatic: Vec::new(),
                concordance: PairwiseConcordance::default(),
            };
            entries.push((site, res));
        }
        (contigs, entries)
    }

    #[test]
    fn parquet_and_arrow_ipc_roundtrip_multi_batch_and_empty() {
        let (contigs, entries) = sample_entries(7);
        let cfg = ArrowProjectionConfig::cohort_summary();

        for count in [0_usize, 7] {
            let slice = &entries[..count];
            let iter_pq = export_locus_arrow_batches(slice, &contigs, None, &cfg, 3);
            let schema = iter_pq.schema();
            let mut pq_bytes = Vec::new();
            let written_pq = write_parquet_batches(
                &mut pq_bytes,
                schema.clone(),
                iter_pq,
                ParquetExportOptions::default(),
            )
            .unwrap();
            assert_eq!(written_pq, u64::try_from(count).unwrap());

            let reader = ParquetRecordBatchReaderBuilder::try_new(Bytes::from(pq_bytes))
                .unwrap()
                .build()
                .unwrap();
            let pq_batches: Vec<RecordBatch> = reader.map(Result::unwrap).collect();
            let pq_rows: usize = pq_batches.iter().map(RecordBatch::num_rows).sum();
            assert_eq!(pq_rows, count);

            let iter_ipc = export_locus_arrow_batches(slice, &contigs, None, &cfg, 3);
            let mut ipc_bytes = Vec::new();
            let written_ipc = write_arrow_ipc_batches(&mut ipc_bytes, &schema, iter_ipc).unwrap();
            assert_eq!(written_ipc, u64::try_from(count).unwrap());

            let ipc_reader = ArrowIpcFileReader::try_new(Cursor::new(ipc_bytes), None).unwrap();
            assert_eq!(ipc_reader.schema(), schema);
            let ipc_batches: Vec<RecordBatch> = ipc_reader.map(Result::unwrap).collect();
            let ipc_rows: usize = ipc_batches.iter().map(RecordBatch::num_rows).sum();
            assert_eq!(ipc_rows, count);

            if count > 0 {
                let first_pq = &pq_batches[0];
                let first_ipc = &ipc_batches[0];
                let contigs_pq = first_pq
                    .column_by_name("contig")
                    .unwrap()
                    .as_any()
                    .downcast_ref::<StringArray>()
                    .unwrap();
                let pos_ipc = first_ipc
                    .column_by_name("pos_0based")
                    .unwrap()
                    .as_any()
                    .downcast_ref::<UInt32Array>()
                    .unwrap();
                let ac_ipc = first_ipc
                    .column_by_name("ac")
                    .unwrap()
                    .as_any()
                    .downcast_ref::<UInt64Array>()
                    .unwrap();
                assert_eq!(contigs_pq.value(0), "chr1");
                assert_eq!(pos_ipc.value(0), 100);
                assert_eq!(ac_ipc.value(0), 1);
            }
        }
    }
}
