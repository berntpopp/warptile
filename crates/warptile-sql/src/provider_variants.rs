//! Streaming `DataFusion` `TableProvider` for the `variants` logical SQL table with window/region
//! and `.wtl.ann` consequence-bitmap pushdown (`#31`, `H9`, `M10`, `M12`).

use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::Ordering;

use arrow_array::{ArrayRef, Float64Array, StringArray, UInt32Array, UInt64Array};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use async_trait::async_trait;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::Result as DfResult;
use datafusion::logical_expr::{Expr, TableProviderFilterPushDown, TableType};
use datafusion::physical_plan::ExecutionPlan;
use warptile_catalog::{SiteCounts, WalRecord, allele_list_digest, allele_scan_locus};
use warptile_core::{
    AlleleUid, CapsuleDeltaEvent, ConsequenceSet, CoreError, PrecedenceOrder, VariantClass,
    WindowId,
};
use warptile_io::{CohortVariantSite, encode_uid_hex};

use crate::pushdown::{ExtractedPredicates, classify_filters, consequence_sql_name};
use crate::store_ctx::{LegacyWindowSites, SqlStoreContext, fallback_site};
use crate::stream_exec::project_schema;
use crate::window_table::{WindowTable, scan_windows};

/// `DataFusion` `TableProvider` exposing live cohort variant summaries (`variants`).
///
/// - Zero I/O during `TableProvider::scan()` (`EXPLAIN` touches 0 windows/tiles, `H9`).
/// - Streams bounded Arrow batches (`DEFAULT_ARROW_BATCH_ROWS`) with column projection.
/// - Pushes `(contig, pos_0based, pos_1based)` down to `64 kb` `WindowId`s and `consequence`
///   down to `.wtl.ann` consequence bitmaps **before** decoding any `.wtl` genotype tile.
/// - Takes the counts from the stored window summaries where they apply, as `stats` does, and
///   evaluates all alleles of a window in one pass over its tiles otherwise.
/// - Excludes deactivated-only (`ac == 0`) alleles so retracted/erased subjects' private variants
///   are never leaked (`M10`).
#[derive(Debug)]
pub struct VariantsTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl VariantsTableProvider {
    /// Creates a new `variants` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        Self {
            store,
            schema: variants_schema(),
        }
    }
}

/// Arrow schema for the `variants` logical SQL table.
#[must_use]
pub fn variants_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("contig", DataType::Utf8, false),
        Field::new("pos_0based", DataType::UInt32, false),
        Field::new("pos_1based", DataType::UInt32, false),
        Field::new("ref", DataType::Utf8, false),
        Field::new("alt", DataType::Utf8, false),
        Field::new("allele_uid", DataType::Utf8, false),
        Field::new("ac", DataType::UInt64, false),
        Field::new("an_non_star", DataType::UInt64, false),
        Field::new("an_total", DataType::UInt64, false),
        Field::new("star_ac", DataType::UInt64, false),
        Field::new("af", DataType::Float64, true),
        Field::new("carrier_subjects", DataType::UInt64, false),
        Field::new("hom_alt_subjects", DataType::UInt64, false),
        Field::new("callable_subjects", DataType::UInt64, false),
        Field::new("consequence", DataType::Utf8, false),
        // Last, so that the positions of the other columns stay. `end` would be an SQL keyword.
        Field::new("end_1based", DataType::UInt32, false),
    ]))
}

#[async_trait]
impl TableProvider for VariantsTableProvider {
    fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }

    fn table_type(&self) -> TableType {
        TableType::Base
    }

    fn supports_filters_pushdown(
        &self,
        filters: &[&Expr],
    ) -> DfResult<Vec<TableProviderFilterPushDown>> {
        Ok(classify_filters(filters))
    }

    async fn scan(
        &self,
        _state: &dyn Session,
        projection: Option<&[usize]>,
        filters: &[Expr],
        limit: Option<usize>,
    ) -> DfResult<Arc<dyn ExecutionPlan>> {
        let schema = project_schema(&self.schema, projection)?;
        Ok(scan_windows(
            "variants",
            schema,
            limit,
            VariantWindows {
                store: Arc::clone(&self.store),
                preds: ExtractedPredicates::from_filters(filters),
            },
        ))
    }
}

/// Reads the rows of `variants`.
struct VariantWindows {
    store: Arc<SqlStoreContext>,
    preds: ExtractedPredicates,
}

struct VariantRow {
    /// Where the data has the allele.
    pos: u32,
    uid: AlleleUid,
    counts: SiteCounts,
    consequence: Option<ConsequenceSet>,
}

/// Rows of one window with the metadata that text columns need.
struct VariantRows {
    window: WindowId,
    sites: Arc<LegacyWindowSites>,
    rows: Vec<VariantRow>,
}

impl WindowTable for VariantWindows {
    type Rows = VariantRows;

    fn store(&self) -> &SqlStoreContext {
        &self.store
    }

    fn predicates(&self) -> &ExtractedPredicates {
        &self.preds
    }

    /// Consequence-bitmap pushdown: checks `.wtl.ann` BEFORE touching metadata or any `.wtl` tile!
    fn can_match(&self, window: WindowId) -> Result<bool, CoreError> {
        if self.preds.consequences.is_none() {
            return Ok(true);
        }
        let engine = &self.store.engine;
        let annotations = engine.query_catalog_annotations_in_window(window)?;
        let found = annotations.values().any(|set| self.accepts(*set));
        if !found {
            let pruned = &self.store.metrics.windows_pruned_consequence;
            pruned.fetch_add(1, Ordering::Relaxed);
        }
        Ok(found)
    }

    fn read(
        &self,
        window: WindowId,
        sites: Arc<LegacyWindowSites>,
        schema: &SchemaRef,
    ) -> Result<VariantRows, CoreError> {
        let mut out = VariantRows {
            window,
            sites,
            rows: Vec::new(),
        };
        let classes = self.preds.consequences.as_ref();
        let annotations = if classes.is_some() || schema.column_with_name("consequence").is_some() {
            let engine = &self.store.engine;
            engine.query_catalog_annotations_in_window(window)?
        } else {
            BTreeMap::new()
        };
        let has_class = |uid: &AlleleUid| {
            classes.is_none_or(|_| annotations.get(uid).is_some_and(|set| self.accepts(*set)))
        };
        let nothing = BTreeMap::new();
        let listed = out.sites.get(&window).unwrap_or(&nothing);
        let counted = self.counts(window, listed, has_class)?;
        out.rows = counted
            .into_iter()
            .map(|(pos, uid, counts)| VariantRow {
                pos,
                uid,
                counts,
                consequence: annotations.get(&uid).copied(),
            })
            .collect();
        let shown = |row: &VariantRow| listed.get(&row.uid).map_or(row.pos, |s| s.pos_0based);
        out.rows.sort_unstable_by_key(|row| (shown(row), row.uid));
        Ok(out)
    }

    fn len(rows: &VariantRows) -> usize {
        rows.rows.len()
    }

    fn column(&self, name: &str, found: &VariantRows, range: Range<usize>) -> Option<ArrayRef> {
        let rows = found.rows.get(range)?;
        let listed = found.sites.get(&found.window);
        let site = |row: &VariantRow| listed.and_then(|sites| sites.get(&row.uid));
        let pos = |row: &VariantRow| site(row).map_or(row.pos, |s| s.pos_0based);
        let text = |of: &dyn Fn(&VariantRow) -> String| -> ArrayRef {
            Arc::new(StringArray::from_iter_values(rows.iter().map(of)))
        };
        let bases = |bases: Option<&Vec<u8>>| {
            let bases = bases.filter(|b| !b.is_empty());
            let bases = bases.and_then(|b| std::str::from_utf8(b).ok());
            bases.unwrap_or(".").to_owned()
        };
        let position = |of: &dyn Fn(&VariantRow) -> u32| -> ArrayRef {
            Arc::new(UInt32Array::from_iter_values(rows.iter().map(of)))
        };
        let count = |of: fn(&SiteCounts) -> u64| -> ArrayRef {
            let counts = rows.iter().map(|row| of(&row.counts));
            Arc::new(UInt64Array::from_iter_values(counts))
        };
        Some(match name {
            "contig" => {
                let chrom = self.store.contigs.name_or_fallback(found.window.contig);
                text(&|_| chrom.clone())
            }
            "pos_0based" => position(&pos),
            "pos_1based" => position(&|row| pos(row).saturating_add(1)),
            "ref" => text(&|row| bases(site(row).map(|s| &s.ref_bases))),
            "alt" => text(&|row| bases(site(row).map(|s| &s.alt_bases))),
            "allele_uid" => text(&|row| encode_uid_hex(&row.uid)),
            "ac" => count(|c| c.ac),
            "an_non_star" => count(|c| c.an_non_star),
            "an_total" => count(SiteCounts::an),
            "star_ac" => count(|c| c.star_ac),
            "af" => Arc::new(rows.iter().map(frequency).collect::<Float64Array>()),
            "carrier_subjects" => count(|c| c.carrier_subjects),
            "hom_alt_subjects" => count(|c| c.hom_alt_subjects),
            "callable_subjects" => count(|c| c.callable_subjects),
            "consequence" => text(&|row| format_consequences(row.consequence)),
            "end_1based" => position(&|row| {
                let unlisted = || fallback_site(found.window.contig, row.pos, row.uid);
                site(row).map_or_else(
                    || unlisted().end_0based_excl(),
                    CohortVariantSite::end_0based_excl,
                )
            }),
            _ => return None,
        })
    }
}

#[allow(
    clippy::cast_precision_loss,
    reason = "allele frequency ratio is IEEE 754 f64"
)]
fn frequency(row: &VariantRow) -> Option<f64> {
    let an = row.counts.an_non_star;
    (an > 0).then(|| row.counts.ac as f64 / an as f64)
}

impl VariantWindows {
    /// Whether the filters accept an allele with these consequences.
    fn accepts(&self, set: ConsequenceSet) -> bool {
        let classes = self.preds.consequences.as_ref();
        classes.is_none_or(|classes| classes.iter().any(|class| set.contains(*class)))
    }

    /// The alleles of `window` that the filters and `wanted` accept and somebody carries, with their
    /// counts. Without the last condition, private variants of retracted or erased subjects would be
    /// leaked (`M10`).
    fn counts(
        &self,
        window: WindowId,
        listed: &BTreeMap<AlleleUid, CohortVariantSite>,
        wanted: impl Fn(&AlleleUid) -> bool,
    ) -> Result<Vec<(u32, AlleleUid, SiteCounts)>, CoreError> {
        let engine = &self.store.engine;
        let range = self.preds.pos_range();
        let order_of = |uid: &AlleleUid| {
            let class = listed
                .get(uid)
                .map_or(VariantClass::Snv, |s| s.variant_class);
            PrecedenceOrder::default_for_class(class)
        };

        // Everything that a summary can be asked for: known alleles, and those of uncompacted data.
        let stripes = engine.known_stripes();
        let wal = engine.memwal().view();
        let uncompacted = stripes.iter().flat_map(|&s| wal.entries(window, s));
        let uncompacted = uncompacted.filter_map(|entry| match &entry.record {
            WalRecord::CapsuleDelta {
                event: CapsuleDeltaEvent::AlleleCountDelta { allele_uid, .. },
                ..
            } => Some(allele_uid),
            _ => None,
        });
        let located = listed.keys().chain(uncompacted).filter_map(|uid| {
            let (contig, pos) = allele_scan_locus(uid)?;
            (WindowId::from_linear_pos(contig, pos).0 == window).then_some((pos, *uid))
        });
        let mut alleles: Vec<(u32, AlleleUid)> = located.collect();
        alleles.sort_unstable();
        alleles.dedup();
        let digest = allele_list_digest(alleles.iter().map(|(_, uid)| uid));

        // Alleles that only the tiles know count as SNVs. Technologies rank alike for most classes.
        let mut classes = vec![VariantClass::Snv];
        for class in listed.values().map(|site| site.variant_class) {
            let order = PrecedenceOrder::default_for_class(class);
            let mut known = classes.iter().copied();
            if !known.any(|c| PrecedenceOrder::default_for_class(c) == order) {
                classes.push(class);
            }
        }
        let mut out = Vec::new();
        for class in classes {
            let order = PrecedenceOrder::default_for_class(class);
            let mut add = |pos: u32, uid: AlleleUid, counts: SiteCounts| {
                if counts.ac > 0 && range.contains(&pos) && order_of(&uid) == order && wanted(&uid)
                {
                    out.push((pos, uid, counts));
                }
            };
            let uids = || Ok(alleles.iter().map(|(_, uid)| *uid).collect());
            // An unreadable summary is no reason to fail, since the genotypes tell the same.
            if let Ok(Some(summary)) = engine.window_summary_of(window, class, &digest, uids) {
                for (&(pos, uid), &row) in alleles.iter().zip(summary.rows()) {
                    let row = usize::try_from(row).ok();
                    if let Some(counts) = row.and_then(|row| summary.distinct().get(row)) {
                        add(pos, uid, *counts);
                    }
                }
                continue;
            }
            self.store.count_tiles(window, &stripes);
            let end = range.end().saturating_add(1);
            for row in engine.query_window_summary(window, &(*range.start()..end), class, &[])? {
                add(row.pos_0based, row.allele_uid, row.site_counts());
            }
            engine.query_context().ensure_karyotypes_read()?;
        }
        Ok(out)
    }
}

pub(crate) fn format_consequences(set: Option<ConsequenceSet>) -> String {
    let Some(set) = set else {
        return String::new();
    };
    let mut out = String::new();
    for cls in set.iter() {
        if !out.is_empty() {
            out.push(',');
        }
        out.push_str(consequence_sql_name(cls));
    }
    out
}
