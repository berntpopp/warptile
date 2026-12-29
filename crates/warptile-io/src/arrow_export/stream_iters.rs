//! Streaming Arrow `RecordBatch` iterators for locus and carrier queries.

use std::collections::BTreeSet;
use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;
use warptile_catalog::{CarrierCall, LocusQueryResult};
use warptile_core::{AlleleUid, CoreError};
use warptile_stripe::AlleleAnnotationTable;

use super::super::binary::ArrowRecordBatchReader;
use super::super::{
    ArrowColumn, ArrowProjectionConfig, DEFAULT_ARROW_BATCH_ROWS, encode_uid_hex,
    evaluate_consequence_pushdown, lookup_consequence_label,
};
use super::{
    ColumnAcc, append_carrier_row_to_accs, append_locus_row_to_accs, build_projection_schema,
    finish_batch,
};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;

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
    pub(in crate::arrow_export) fn new(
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
    pub(in crate::arrow_export) fn new(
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
