//! Streaming `DataFusion` `TableProvider` for the `genotypes` logical SQL table with window and
//! stripe pushdown (`#31`, `H9`, `M11`).

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::Ordering;

use arrow_array::{ArrayRef, BooleanArray, StringArray, UInt8Array, UInt32Array, UInt64Array};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use async_trait::async_trait;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::Result as DfResult;
use datafusion::logical_expr::{Expr, TableProviderFilterPushDown, TableType};
use datafusion::physical_plan::ExecutionPlan;
use warptile_catalog::query_stripe::StripeScan;
use warptile_catalog::query_window::{RegionRequest, Visit, WindowScan};
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, SubjectStripeId,
    VariantClass, WindowId,
};
use warptile_io::encode_uid_hex;

use crate::pushdown::{ExtractedPredicates, classify_filters};
use crate::store_ctx::{LegacyWindowSites, SqlStoreContext};
use crate::stream_exec::project_schema;
use crate::window_table::{WindowTable, scan_windows};

/// `DataFusion` `TableProvider` exposing per-carrier genotype calls (`genotypes`).
///
/// Prunes untouched `64 kb` windows AND untouched `SubjectStripeId`s **before** decoding `.wtl`
/// Super-Tiles (`M11`).
#[derive(Debug)]
pub struct GenotypesTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl GenotypesTableProvider {
    /// Creates a new `genotypes` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        Self {
            store,
            schema: genotypes_schema(),
        }
    }
}

/// Arrow schema for the `genotypes` logical SQL table.
#[must_use]
pub fn genotypes_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("contig", DataType::Utf8, false),
        Field::new("pos_0based", DataType::UInt32, false),
        Field::new("pos_1based", DataType::UInt32, false),
        Field::new("allele_uid", DataType::Utf8, false),
        Field::new("subject_id", DataType::UInt64, false),
        Field::new("stripe_id", DataType::UInt32, false),
        Field::new("dosage", DataType::UInt8, false),
        Field::new("hom_alt", DataType::Boolean, false),
        Field::new("modality", DataType::Utf8, false),
    ]))
}

#[async_trait]
impl TableProvider for GenotypesTableProvider {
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
            "genotypes",
            schema,
            limit,
            GenotypeWindows {
                store: Arc::clone(&self.store),
                preds: ExtractedPredicates::from_filters(filters),
            },
        ))
    }
}

/// Reads the rows of `genotypes`.
struct GenotypeWindows {
    store: Arc<SqlStoreContext>,
    preds: ExtractedPredicates,
}

#[derive(Clone, Copy)]
struct Call {
    /// Index into [`GenotypeRows::alleles`].
    allele: usize,
    subject: GlobalSubjectId,
    dosage: u8,
    modality: ModalitySlot,
}

/// Carriers in one window, by allele, then subject.
struct GenotypeRows {
    window: WindowId,
    alleles: Vec<(u32, AlleleUid)>,
    calls: Vec<Call>,
}

impl WindowTable for GenotypeWindows {
    type Rows = GenotypeRows;

    fn store(&self) -> &SqlStoreContext {
        &self.store
    }

    fn predicates(&self) -> &ExtractedPredicates {
        &self.preds
    }

    fn read(
        &self,
        window: WindowId,
        sites: Arc<LegacyWindowSites>,
        _schema: &SchemaRef,
    ) -> Result<GenotypeRows, CoreError> {
        let engine = &self.store.engine;
        let allowed = self.preds.allowed_stripes();
        let is_allowed = |s: SubjectStripeId| allowed.as_ref().is_none_or(|a| a.contains(&s.0));
        let (stripes, pruned): (Vec<_>, Vec<_>) = engine
            .known_stripes()
            .into_iter()
            .partition(|&s| is_allowed(s));
        let pruned = u64::try_from(pruned.len()).unwrap_or(u64::MAX);
        let metrics = &self.store.metrics;
        metrics.stripes_pruned.fetch_add(pruned, Ordering::Relaxed);
        self.store.count_tiles(window, &stripes);

        // M-7: The `VariantClass` decides which technology counts, as in `variants.ac`.
        let snv = PrecedenceOrder::default_for_class(VariantClass::Snv);
        let mut others: Vec<(PrecedenceOrder, BTreeSet<AlleleUid>)> = Vec::new();
        for site in sites.get(&window).into_iter().flat_map(BTreeMap::values) {
            let order = PrecedenceOrder::default_for_class(site.variant_class);
            match others.iter_mut().find(|(other, _)| *other == order) {
                _ if order == snv => {}
                Some((_, alleles)) => {
                    alleles.insert(site.allele_uid);
                }
                None => others.push((order, BTreeSet::from([site.allele_uid]))),
            }
        }
        let ctx = engine.query_context();
        let range = self.preds.pos_range();
        let range = *range.start()..range.end().saturating_add(1);
        let mut found: Vec<((u32, AlleleUid), Vec<Call>)> = Vec::new();
        let mut scan = |order, alleles: Option<&BTreeSet<AlleleUid>>| {
            let request = RegionRequest {
                contig: window.contig,
                range: range.clone(),
                order,
                only: None,
                alleles,
            };
            let mut scan = WindowScan::load_stripes(ctx, window, &request, is_allowed)?;
            let first = found.len();
            found.extend(scan.sites.iter().map(|&site| (site, Vec::new())));
            scan.visit(|event| {
                if let Visit::Stripe { site, scan, .. } = event
                    && let Some(((_, uid), calls)) = found.get_mut(first.saturating_add(site))
                    && (alleles.is_some() || !others.iter().any(|(_, a)| a.contains(uid)))
                {
                    self.add_calls(scan, calls);
                }
                Ok(())
            })
        };
        engine.leaving_tile_cache(window, || {
            scan(snv, None)?;
            others
                .iter()
                .try_for_each(|(order, alleles)| scan(*order, Some(alleles)))?;
            ctx.ensure_karyotypes_read()
        })?;
        found.retain(|(_, calls)| !calls.is_empty());
        found.sort_unstable_by_key(|(site, _)| *site);
        let mut out = GenotypeRows {
            window,
            alleles: Vec::with_capacity(found.len()),
            calls: Vec::with_capacity(found.iter().map(|(_, calls)| calls.len()).sum()),
        };
        for (allele, (site, mut calls)) in found.into_iter().enumerate() {
            calls.sort_unstable_by_key(|call| call.subject);
            out.alleles.push(site);
            out.calls
                .extend(calls.into_iter().map(|call| Call { allele, ..call }));
        }
        Ok(out)
    }

    fn len(rows: &GenotypeRows) -> usize {
        rows.calls.len()
    }

    fn column(&self, name: &str, found: &GenotypeRows, range: Range<usize>) -> Option<ArrayRef> {
        let calls = found.calls.get(range)?;
        let pos = |call: &Call| found.alleles.get(call.allele).map_or(0, |(pos, _)| *pos);
        let number = |of: &dyn Fn(&Call) -> u32| -> ArrayRef {
            Arc::new(UInt32Array::from_iter_values(calls.iter().map(of)))
        };
        Some(match name {
            "contig" => {
                let chrom = self.store.contigs.name_or_fallback(found.window.contig);
                let chrom = std::iter::repeat_n(chrom, calls.len());
                Arc::new(StringArray::from_iter_values(chrom))
            }
            "pos_0based" => number(&pos),
            "pos_1based" => number(&|call| pos(call).saturating_add(1)),
            "allele_uid" => {
                let same = calls.chunk_by(|a, b| a.allele == b.allele);
                let names = same.flat_map(|calls| {
                    let allele = calls.first().and_then(|c| found.alleles.get(c.allele));
                    let name = allele.map_or_else(String::new, |(_, uid)| encode_uid_hex(uid));
                    std::iter::repeat_n(name, calls.len())
                });
                Arc::new(StringArray::from_iter_values(names))
            }
            "subject_id" => {
                let subjects = calls.iter().map(|call| call.subject.0);
                Arc::new(UInt64Array::from_iter_values(subjects))
            }
            "stripe_id" => number(&|call| call.subject.stripe_id().map_or(0, |s| s.0)),
            "dosage" => {
                let dosages = calls.iter().map(|call| call.dosage);
                Arc::new(UInt8Array::from_iter_values(dosages))
            }
            "hom_alt" => {
                let hom = calls.iter().map(|call| Some(call.dosage >= 2));
                Arc::new(hom.collect::<BooleanArray>())
            }
            "modality" => {
                let labels = calls.iter().map(|call| modality_label(call.modality));
                Arc::new(StringArray::from_iter_values(labels))
            }
            _ => return None,
        })
    }
}

impl GenotypeWindows {
    /// Adds the carriers of the current allele of `scan` that the filters accept.
    fn add_calls(&self, scan: &StripeScan<'_>, calls: &mut Vec<Call>) {
        for local in scan.dose.one.iter().chain(scan.dose.two.iter()) {
            let subject = GlobalSubjectId::from_stripe_and_local(scan.stripe, local);
            let mut claimed = scan.state.claimed.iter().zip(&scan.evidence);
            if self.preds.matches_subject(subject.0, scan.stripe.0)
                && let Some((_, by)) = claimed.find(|(claimed, _)| claimed.contains(local.0))
            {
                calls.push(Call {
                    allele: 0,
                    subject,
                    dosage: scan.dose.dosage_of(local.0),
                    modality: by.modality,
                });
            }
        }
    }
}

const fn modality_label(m: ModalitySlot) -> &'static str {
    match m {
        ModalitySlot::HiFiWgs => "hifi-wgs",
        ModalitySlot::OntWgs => "ont-wgs",
        ModalitySlot::SrsWgs => "srs-wgs",
        ModalitySlot::SrsWes => "srs-wes",
        ModalitySlot::TargetedAmplicon => "targeted-amplicon",
        ModalitySlot::SnpArray => "snp-array",
        ModalitySlot::DeNovoAssembly => "de-novo-assembly",
        ModalitySlot::GraphGiraffe => "graph-giraffe",
    }
}
