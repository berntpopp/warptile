//! VCF Zarr v2 (`vcz`) cohort exporter (`warptile export --format vcz`) and shared cohort sample
//! resolution helper for matrix exports (`pgen` and `vcz`).

use std::collections::BTreeMap;

use serde_json::json;
use warptile_catalog::{CallsetStatus, CarrierCall, LocusQuery, WarptileEngine};
use warptile_core::{ContigId, CoreError, GlobalSubjectId};
use warptile_io::{VczExportOptions, VczExportReport, VczVariantRecord, write_vcz_store};

use crate::args::ExportArgs;
use crate::store_meta::{SampleEntry, StoreMeta};

/// Resolves the ordered `(GlobalSubjectId, SampleEntry)` cohort sample list from `meta`, falling
/// back to active callset subjects in `engine` when `samples.json` is empty.
#[must_use]
pub(crate) fn resolve_export_samples(
    engine: &WarptileEngine,
    meta: &StoreMeta,
) -> Vec<(GlobalSubjectId, SampleEntry)> {
    let mut sample_entries = meta.sorted_samples();
    if sample_entries.is_empty() {
        let mut ids: Vec<GlobalSubjectId> = engine
            .callsets()
            .filter_map(|(_, c)| (c.status == CallsetStatus::Active).then_some(c.subject))
            .collect();
        ids.sort_unstable();
        ids.dedup();
        for sid in ids {
            let karyotype = engine.subject_karyotype(sid);
            sample_entries.push((
                sid,
                SampleEntry {
                    subject_id: sid.0,
                    sample_name: format!("S{}", sid.0),
                    karyotype,
                },
            ));
        }
    }
    sample_entries
}

/// Executes `warptile export --format vcz`, writing a spec-compliant VCF Zarr v2 directory store
/// under `args.output` with optional IEEE-754 `BitRound` precision reduction on `call_DS`.
///
/// # Errors
/// Propagates metadata load, locus carrier query, integer conversion, or Zarr store write errors.
pub fn run_export_vcz(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    args: &ExportArgs,
) -> Result<serde_json::Value, CoreError> {
    meta.ensure_alleles_loaded()?;
    meta.ensure_samples_loaded()?;

    let sample_entries = resolve_export_samples(engine, meta);
    let mut subject_to_idx: BTreeMap<GlobalSubjectId, usize> = BTreeMap::new();
    let mut sample_ids: Vec<String> = Vec::with_capacity(sample_entries.len());
    for (idx, (sid, entry)) in sample_entries.into_iter().enumerate() {
        subject_to_idx.insert(sid, idx);
        sample_ids.push(entry.sample_name);
    }

    let sites = meta.sorted_sites();
    let mut contig_to_idx: BTreeMap<ContigId, i32> = BTreeMap::new();
    let mut contig_ids: Vec<String> = Vec::new();
    for site in sites {
        if let std::collections::btree_map::Entry::Vacant(entry) = contig_to_idx.entry(site.contig)
        {
            let idx = i32::try_from(contig_ids.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "VCZ contig index (i32)",
            })?;
            entry.insert(idx);
            contig_ids.push(meta.contigs.name_or_fallback(site.contig));
        }
    }

    let n_samples = sample_ids.len();
    let mut variants: Vec<VczVariantRecord> = Vec::with_capacity(sites.len());
    for site in sites {
        let contig_index = contig_to_idx.get(&site.contig).copied().unwrap_or(0);
        let position_1based = i32::try_from(site.pos_0based.saturating_add(1)).map_err(|_| {
            CoreError::IntegerOverflow {
                context: "VCZ variant_position (i32)",
            }
        })?;
        let query = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        let carriers = engine.query_carriers(&query)?;
        let (genotypes, phased, dosages) = encode_vcz_calls(n_samples, &carriers, &subject_to_idx);
        let alleles = vec![
            String::from_utf8_lossy(&site.ref_bases).into_owned(),
            String::from_utf8_lossy(&site.alt_bases).into_owned(),
        ];
        variants.push(VczVariantRecord {
            contig_index,
            position_1based,
            alleles,
            genotypes,
            phased,
            dosages: Some(dosages),
        });
    }

    let options = VczExportOptions {
        dosage_bitround_bits: args.bitround,
        ..VczExportOptions::default()
    };
    let report = write_vcz_store(&args.output, &contig_ids, &sample_ids, &variants, &options)?;
    let chunks_written = count_vcz_chunks(&report, &options);

    Ok(json!({
        "status": "exported",
        "format": "vcz",
        "output": args.output.display().to_string(),
        "variants": report.variant_count,
        "samples": report.sample_count,
        "contigs": report.contig_count,
        "has_dosages": report.has_dosages,
        "dosage_bitround_bits": args.bitround,
        "chunks_written": chunks_written,
        "total_bytes": report.total_chunk_bytes,
    }))
}

fn encode_vcz_calls(
    n_samples: usize,
    carriers: &[CarrierCall],
    subject_to_idx: &BTreeMap<GlobalSubjectId, usize>,
) -> (Vec<Vec<i8>>, Vec<bool>, Vec<f32>) {
    let mut genotypes: Vec<Vec<i8>> = vec![vec![0_i8, 0_i8]; n_samples];
    let mut phased: Vec<bool> = vec![false; n_samples];
    let mut dosages: Vec<f32> = vec![0.0_f32; n_samples];

    for call in carriers {
        let Some(&idx) = subject_to_idx.get(&call.subject) else {
            continue;
        };
        if let Some(ph) = phased.get_mut(idx) {
            *ph = call.phased;
        }
        let (gt_pair, ds_val) = if call.ploidy == 0 || call.star_dosage >= call.ploidy {
            ([-1_i8, -1_i8], f32::NAN)
        } else if call.ploidy == 1 {
            if call.dosage >= 1 {
                ([1_i8, -2_i8], 1.0_f32)
            } else {
                ([0_i8, -2_i8], 0.0_f32)
            }
        } else if call.hom || call.dosage >= 2 {
            ([1_i8, 1_i8], f32::from(call.dosage.max(2)))
        } else if call.dosage == 1 {
            ([0_i8, 1_i8], 1.0_f32)
        } else {
            ([0_i8, 0_i8], 0.0_f32)
        };
        if let Some(slot) = genotypes.get_mut(idx) {
            slot.clear();
            slot.extend_from_slice(&gt_pair);
        }
        if let Some(ds) = dosages.get_mut(idx) {
            *ds = ds_val;
        }
    }
    (genotypes, phased, dosages)
}

fn count_vcz_chunks(report: &VczExportReport, options: &VczExportOptions) -> u64 {
    let s_chunks = report.sample_count.div_ceil(options.chunk_samples);
    let v_chunks = report.variant_count.div_ceil(options.chunk_variants);
    let mut total = s_chunks.saturating_add(v_chunks.saturating_mul(2));
    if report.variant_count > 0 && report.max_alleles > 0 {
        total = total.saturating_add(v_chunks);
    }
    if report.variant_count > 0 && report.sample_count > 0 {
        let grid = v_chunks.saturating_mul(s_chunks);
        let call_arrays = if report.has_dosages { 3 } else { 2 };
        total = total.saturating_add(grid.saturating_mul(call_arrays));
    }
    u64::try_from(total).unwrap_or(u64::MAX)
}
