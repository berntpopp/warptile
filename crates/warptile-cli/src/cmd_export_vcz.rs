//! Streaming VCF Zarr v2 (`vcz`) cohort exporter (`warptile export --format vcz`).

use std::collections::BTreeMap;

use serde_json::json;
use warptile_catalog::{GenotypeCell, WarptileEngine};
use warptile_core::{ContigId, CoreError};
use warptile_io::{VczExportOptions, VczExportReport, VczSite, VczStreamingWriter, call_width};

use crate::args_export::ExportArgs;
use crate::cmd_export::PHASE_NOTE;
use crate::cohort_scan::CohortScope;
use crate::output::OutputDir;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;

/// VCF Zarr sentinel of an uncalled allele.
const MISSING: i8 = -1;
/// VCF Zarr padding of calls with lower ploidy than the array.
const PAD: i8 = -2;

/// Writes a VCF Zarr v2 directory store with one biallelic variant per allele and optional
/// `BitRound` precision reduction on `call_DS`.
///
/// # Errors
/// Propagates scan, integer conversion, or Zarr store write errors, and returns
/// [`CoreError::Codec`] for a call with more than two copies, which the diploid array cannot hold.
pub fn run_export_vcz(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &ExportArgs,
    selected: Option<&SelectedAlleles>,
) -> Result<serde_json::Value, CoreError> {
    let scope = CohortScope::resolve(engine, meta, args, selected)?;
    let mut contig_to_idx: BTreeMap<ContigId, i32> = BTreeMap::new();
    let mut contig_ids: Vec<String> = Vec::new();
    for site in scope.sites.iter() {
        if let std::collections::btree_map::Entry::Vacant(entry) = contig_to_idx.entry(site.contig)
        {
            let idx = i32::try_from(contig_ids.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "VCZ contig index (i32)",
            })?;
            entry.insert(idx);
            contig_ids.push(meta.contigs.name_or_fallback(site.contig));
        }
    }
    let sample_ids: Vec<String> = scope.samples.iter().map(|s| s.name.clone()).collect();
    let options = VczExportOptions {
        dosage_bitround_bits: args.bitround,
        ..VczExportOptions::default()
    };
    let output = OutputDir::create(&args.output, ".zgroup")?;
    let mut writer = VczStreamingWriter::create(
        &output.staged(),
        &contig_ids,
        &sample_ids,
        !scope.sites.is_empty(),
        options,
    )?;

    let pseudoautosomal = engine.par_intervals().clone();
    scope.for_each_batch(engine, |sites, rows| {
        let names: Vec<_> = sites
            .iter()
            .map(|s| (&s.ref_bases, &s.alt_bases))
            .map(|(r, a)| (String::from_utf8_lossy(r), String::from_utf8_lossy(a)))
            .collect();
        let places = sites.iter().zip(&names).map(|(site, (reference, alt))| {
            let position = i32::try_from(site.pos_0based.saturating_add(1)).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "VCZ variant_position (i32)",
                }
            })?;
            Ok(VczSite {
                contig_index: contig_to_idx.get(&site.contig).copied().unwrap_or(0),
                position_1based: position,
                ref_allele: reference,
                alt_allele: alt,
            })
        });
        let places: Vec<VczSite<'_>> = places.collect::<Result<_, CoreError>>()?;
        writer.push_rows(&places, |index, out| {
            let (Some(site), Some(row)) = (sites.get(index), rows.get(index)) else {
                return Err(CoreError::Codec("VCZ export: row without a site".to_owned()));
            };
            let kind = meta.contigs.ploidy_kind(site.contig);
            let (pairs, _) = out.genotypes.as_chunks_mut::<2>();
            let slots = pairs.iter_mut().zip(out.phased);
            let slots = slots.zip(out.dosages.into_iter().flatten());
            for ((cell, sample), ((pair, phased), dosage)) in
                row.iter().zip(&scope.samples).zip(slots)
            {
                let width = call_width(
                    (sample.karyotype, kind),
                    site.pos_0based,
                    (cell.ploidy, cell.phase.one_copy()),
                    &pseudoautosomal,
                );
                (*pair, *dosage) = vcz_call(*cell, width).ok_or_else(|| {
                    CoreError::Codec(format!(
                        "sample {} has {width} copies at contig {} position {}; VCZ export holds at most 2",
                        sample.name,
                        site.contig.0,
                        site.pos_0based.saturating_add(1)
                    ))
                })?;
                *phased = cell.phase.is_phased();
            }
            Ok(())
        })
    })?;
    let report = writer.finish()?;
    output.commit()?;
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
        "phase": PHASE_NOTE,
        "chunks_written": chunks_written,
        "total_bytes": report.total_chunk_bytes,
    }))
}

/// Diploid allele slots and `DS` of one call written with `width` copies (`None` above two).
/// `DS` is missing unless the whole genotype is called.
fn vcz_call(cell: GenotypeCell, width: u8) -> Option<([i8; 2], f32)> {
    let whole = cell.ploidy == width && cell.star < cell.ploidy;
    let dosage = if whole {
        f32::from(cell.dosage)
    } else {
        f32::NAN
    };
    let missing = cell.ploidy == 0 || cell.star >= cell.ploidy;
    let pair = match width {
        1 if missing => [MISSING, PAD],
        1 => [i8::from(cell.dosage > 0), PAD],
        2 if missing => [MISSING, MISSING],
        2 => {
            let carried = i8::from(cell.dosage > 0);
            let other = match cell.ploidy {
                1 => MISSING,
                _ => i8::from(cell.dosage > 1),
            };
            let called_first = cell.dosage == 0 && cell.phase.is_called_first();
            if cell.phase.is_allele_first() || called_first {
                [carried, other]
            } else {
                [other, carried]
            }
        }
        _ => return None,
    };
    Some((pair, dosage))
}

fn count_vcz_chunks(report: &VczExportReport, options: &VczExportOptions) -> u64 {
    let s_chunks = report.sample_count.div_ceil(options.chunk_samples);
    let v_chunks = report.variant_count.div_ceil(options.chunk_variants);
    let names = s_chunks.saturating_add(report.contig_count.min(1));
    let mut total = names.saturating_add(v_chunks.saturating_mul(2));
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slots_keep_half_calls_and_haploid_calls() {
        // (called copies, `*` copies, copies of this ALT, expected copies) -> slots, DS
        for (ploidy, star, dosage, width, expected) in [
            (0, 0, 0, 2, Some(([-1, -1], None))),
            (2, 0, 1, 2, Some(([0, 1], Some(1.0)))),
            (2, 0, 2, 2, Some(([1, 1], Some(2.0)))),
            (1, 0, 1, 2, Some(([-1, 1], None))),
            (1, 0, 0, 2, Some(([-1, 0], None))),
            (1, 0, 1, 1, Some(([1, -2], Some(1.0)))),
            (0, 0, 0, 1, Some(([-1, -2], None))),
            (2, 2, 0, 2, Some(([-1, -1], None))),
            (3, 0, 1, 3, None),
        ] {
            let cell = GenotypeCell {
                ploidy,
                star,
                dosage,
                ..GenotypeCell::default()
            };
            let got = vcz_call(cell, width).map(|(p, ds)| (p, (!ds.is_nan()).then_some(ds)));
            assert_eq!(got, expected, "{cell:?} of {width}");
        }
    }
}
