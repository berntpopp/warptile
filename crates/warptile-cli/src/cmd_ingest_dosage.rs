//! Imputed `BGEN v1.2` (`zlib`/`zstd`/uncompressed) and PLINK 2 `.pgen` (`0x02`/`0x03`/`0x10`)
//! ingestion into Warptile callsets, tiles, and sparse-residual `WDOS` dosages with `MaCH` `INFO`
//! (`R^2`) propagation into `gwas` and `prs`.

use std::collections::BTreeSet;

use serde_json::{Value, json};
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, EnvelopeCryptor, SexKaryotype};
use warptile_io::{
    DosageField, ImputedIngestOutput, ingest_bgen_file, ingest_pgen_fileset,
    into_callset_submission,
};

use crate::args::{IngestArgs, IngestFormatArg};
use crate::cmd_ingest::{ResolvedIngestParams, build_vcf_options, commit_scope_first};
use crate::cmd_write::{
    apply_scope_and_sync, finish_sites_after_commit, has_callset_of, prepare_sites_for_commit,
    refresh_summaries_after_adding, stripes_of, sync_contig_ploidy_kinds,
};
use crate::dosage_layer::{Dosages, Person};
use crate::import_log::ImportedFile;
use crate::ingest_plan::{PlannedCallset, SampleMap, check_new_callsets, register_samples};
use crate::sample_values::ImportValues;
use crate::store_meta::StoreMeta;

/// Executes `warptile ingest` for UK Biobank `BGEN v1.2` (`zlib`/`zstd`/uncompressed) or PLINK 2
/// `.pgen` (`0x02`/`0x03`/`0x10`) datasets, persisting best-guess hardcalls into Warptile tiles /
/// capsules and sparse-residual imputed dosages into `WDOS` for `gwas` / `prs` `MaCH` `INFO` (`R^2`).
///
/// # Errors
/// Returns parse, validation, catalog, or storage errors.
pub(crate) async fn ingest_imputed_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    format: IngestFormatArg,
) -> Result<Value, CoreError> {
    let input_path = args.input_path()?;
    for (flag, given) in [
        ("--region", !args.regions.is_empty()),
        ("--reference", args.reference.is_some()),
        ("--keep-current", args.keep_current),
        ("--make-current", args.make_current),
    ] {
        if given {
            return Err(CoreError::Codec(format!(
                "{flag} is not supported with --format bgen or --format pgen"
            )));
        }
    }
    let input = ImportedFile::new(input_path, args.label.as_deref());
    let values = ImportValues::read(&args.values, meta)?;
    let sample_map = args.samples.as_deref().map(SampleMap::read).transpose()?;
    let sex_overrides = sample_map.as_ref().map(SampleMap::karyotypes);
    let options = build_vcf_options(engine, args, params, sample_map.as_ref(), None)?;
    let cap_cryptor = cryptor.filter(|_| !params.storage_profile.is_locus_only());

    let (output, format_label, dosage_field) = match format {
        IngestFormatArg::Bgen => (
            ingest_bgen_file(
                input_path,
                args.sample_file.as_deref(),
                &options,
                &mut meta.headers,
                &mut meta.contigs,
                cap_cryptor,
            )?,
            "bgen",
            DosageField::Gp,
        ),
        IngestFormatArg::Pgen => (
            ingest_pgen_fileset(
                input_path,
                &options,
                sex_overrides.as_ref(),
                params.karyotype,
                &mut meta.headers,
                &mut meta.contigs,
                cap_cryptor,
            )?,
            "pgen",
            DosageField::Ds,
        ),
        other => {
            return Err(CoreError::Codec(format!(
                "unexpected format {other:?} in imputed dosage ingest"
            )));
        }
    };

    apply_scope_and_sync(engine, meta, args, params.modality)?;
    commit_imputed_output(
        engine,
        meta,
        args,
        params,
        sample_map.as_ref(),
        values.as_ref(),
        input,
        output,
        format_label,
        dosage_field,
    )
    .await
}

#[allow(clippy::too_many_arguments)]
async fn commit_imputed_output(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    sample_map: Option<&SampleMap>,
    values: Option<&ImportValues>,
    input: ImportedFile,
    output: ImputedIngestOutput,
    format_label: &str,
    dosage_field: DosageField,
) -> Result<Value, CoreError> {
    let planned: Vec<PlannedCallset> = output
        .callsets
        .iter()
        .map(|item| PlannedCallset {
            sample: item.sample_name.clone(),
            callset: item.data.callset_id,
            subject: item.data.subject,
        })
        .collect();
    check_new_callsets(
        engine,
        sample_map,
        &planned,
        params.modality,
        params.partition,
    )?;
    if let Some(vals) = values {
        vals.plan(&meta.samples, &planned)?.save(meta)?;
    }

    let is_known = has_callset_of(engine, planned.iter().map(|p| p.subject));
    let touched = stripes_of(planned.iter().map(|p| p.subject));
    let variant_count = output.sites.len();
    let sample_count = planned.len();
    let (mean_r2, min_r2, residuals) = summarize_variant_info(&output.variant_info);

    // Persist sparse-residual dosages into WDOS before committing callsets.
    let people: Vec<Person> = planned.iter().map(PlannedCallset::person).collect();
    let written: BTreeSet<_> = planned.iter().map(|p| p.callset).collect();
    let mut dosages_store = Dosages::open(&meta.dosages_dir())?;
    let mut writer = dosages_store.writer(&people);
    let mut ordered_dosages = output.allele_dosages;
    ordered_dosages.sort_by_key(|a| (a.window, a.pos, a.allele));
    writer.add(&ordered_dosages)?;
    let differences = writer.differences;
    dosages_store.forget(&written)?;
    let dosage_bytes = writer.finish(dosage_field)?;

    meta.index_sites(output.sites);
    register_samples(engine, meta, sample_map, params.karyotype, &planned)?;
    // Apply per-sample karyotypes inferred from Oxford `.sample` / PLINK `.psam` when `--samples`
    // did not override them.
    if sample_map.is_none() && params.karyotype == SexKaryotype::Unknown {
        for (p, &sex) in planned.iter().zip(&output.sample_karyotypes) {
            if sex != SexKaryotype::Unknown {
                engine.register_subject_karyotype(p.subject, sex)?;
                meta.register_sample(p.subject.0, &p.sample, sex)?;
            }
        }
    }
    meta.import_log()
        .add(engine, input.finish()?, planned.iter().map(|p| p.callset))?;
    meta.save_without_sites()?;
    commit_scope_first(engine, args).await?;
    prepare_sites_for_commit(&args.access, engine, meta)?;

    let skip_caps = params.storage_profile.is_locus_only();
    let mut per_callset = Vec::with_capacity(output.callsets.len());
    for item in output.callsets {
        let mut sub = into_callset_submission(item);
        if skip_caps {
            sub.capsule_bytes.clear();
        }
        let cid = sub.callset_id.0;
        let sid = sub.subject.0;
        let receipt = engine.ingest_callset(sub).await?;
        per_callset.push(json!({
            "callset_id": cid,
            "subject_id": sid,
            "added_events": receipt.added_events,
        }));
    }
    let committed_seq = engine.flush().await?.seq.0;
    finish_sites_after_commit(&args.access, meta)?;
    refresh_summaries_after_adding(engine, meta, is_known, Some(&touched)).await;
    sync_contig_ploidy_kinds(engine, meta);

    Ok(json!({
        "status": "ingested",
        "format": format_label,
        "storage_profile": params.storage_profile.as_str(),
        "variants": variant_count,
        "samples": sample_count,
        "committed_seq": committed_seq,
        "callsets": per_callset,
        "dosages": {
            "field": dosage_field.name(),
            "dosages_other_than_genotype": differences,
            "residuals_ge_0p01": residuals,
            "mean_mach_r2": mean_r2,
            "min_mach_r2": min_r2,
            "bytes": dosage_bytes,
        },
    }))
}

fn summarize_variant_info(
    info: &[warptile_io::VariantInfoSummary],
) -> (Option<f64>, Option<f64>, u64) {
    let mut sum_r2 = 0.0_f64;
    let mut count_r2 = 0_u64;
    let mut min_r2: Option<f64> = None;
    let mut residuals = 0_u64;
    for v in info {
        residuals = residuals.saturating_add(v.residual_count);
        if let Some(r2) = v.mach_r2 {
            sum_r2 += r2;
            count_r2 = count_r2.saturating_add(1);
            min_r2 = Some(min_r2.map_or(r2, |m| m.min(r2)));
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let mean_r2 = (count_r2 > 0).then(|| sum_r2 / (count_r2 as f64));
    (mean_r2, min_r2, residuals)
}
