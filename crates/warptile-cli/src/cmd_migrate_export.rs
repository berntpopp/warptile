//! V9 region-scoped lazy export helper for `warptile export --region` (`#29`).
//!
//! Hydrates ONLY the `WMDR` directory shards overlapping `--regions` and reads allele/sample
//! metadata from `WALP`/`WCSP` without loading flat partitions or untouched windows.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::ops::RangeInclusive;
use std::sync::Arc;

use serde_json::json;
use warptile_catalog::{EngineConfig, StoreUri, WarptileEngine};
use warptile_core::{ContigId, CoreError, EnvelopeCryptor, WindowId};
use warptile_io::{CohortVariantSite, ContigRegistry};

use crate::args_export::{ExportArgs, ExportFormatArg};
use crate::cmd_export::{write_cohort_scope, write_pgen_scope};
use crate::cmd_export_arrow::export_arrow;
use crate::cohort_scan::{CohortScope, ScopeSample, count_every_call};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::store_meta::StoreMeta;

/// Attempts to execute a region-scoped cohort export via V9 `WMDR` + `WALP`/`WCSP` lazy hydration.
///
/// Returns `Ok(None)` when the export requires full-store state (legacy store, active WAL,
/// `--callset-id`, `--where`, `--samples`, `vcz`, or `vrs`), so the caller falls back seamlessly
/// to standard `open_store_for_read`.
pub(crate) async fn try_run_v9_lazy_region_export(
    args: &ExportArgs,
) -> Result<Option<serde_json::Value>, CoreError> {
    if args.regions.is_empty()
        || args.callset_id.is_some()
        || args.filter.expression.is_some()
        || !args.samples.is_empty()
        || matches!(args.format, ExportFormatArg::Vcz | ExportFormatArg::Vrs)
    {
        return Ok(None);
    }
    let uri = StoreUri::parse(&args.access.store)?;
    if matches!(&uri, StoreUri::Local(p) if !p.is_dir()) {
        return Ok(None);
    }
    let state_root = args.access.local_state_root()?;
    if state_root
        .join("warptile_meta/pending_erasure.bin")
        .exists()
    {
        return Ok(None);
    }
    let Ok(mut meta) = StoreMeta::load_minimal(&state_root) else {
        return Ok(None);
    };
    let parsed_regions: Vec<(ContigId, u32, u32)> = args
        .regions
        .iter()
        .map(|r| parse_export_region(r.trim(), &meta.contigs))
        .collect::<Result<_, _>>()?;
    let window_ranges: Vec<RangeInclusive<WindowId>> = parsed_regions
        .iter()
        .map(|&(contig, start, end)| {
            let last = end.saturating_sub(1).max(start);
            WindowId::from_linear_pos(contig, start).0..=WindowId::from_linear_pos(contig, last).0
        })
        .collect();
    let cfg = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let Ok((mut engine, open_stats)) =
        WarptileEngine::open_lazy_windows(&uri, cfg, window_ranges).await
    else {
        return Ok(None);
    };
    if !open_stats.used_v9_directory {
        return Ok(None);
    }
    let is_arrow = matches!(
        args.format,
        ExportFormatArg::ArrowJson | ExportFormatArg::Parquet | ExportFormatArg::ArrowIpc
    );
    if !is_arrow && !engine.has_catalog_metadata() {
        return Ok(None);
    }
    let keyring = crate::store_lock::open_keyring_for_read(&args.access)?;
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> =
            Arc::<warptile_capsule::FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    count_every_call(&mut engine);
    warn_about_basis(&engine, false);
    warn_if_unused(&meta, "cohort exports have")?;

    let mut status = if is_arrow {
        meta.ensure_alleles_loaded()?;
        let cryptor: Option<&dyn EnvelopeCryptor> =
            keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
        export_arrow(&engine, &meta, cryptor, args, None).await?
    } else {
        let scope = build_v9_region_scope(&engine, &parsed_regions).await?;
        match args.format {
            ExportFormatArg::Vcf | ExportFormatArg::Bcf => {
                write_cohort_scope(&engine, &meta, args, &scope)?
            }
            ExportFormatArg::Pgen => write_pgen_scope(&engine, &meta, args, &scope)?,
            _ => return Ok(None),
        }
    };
    if let Some(map) = status.as_object_mut() {
        map.insert("v9_lazy_directory".to_owned(), json!(true));
    }
    state_basis(&engine, &mut status);
    Ok(Some(status))
}

async fn build_v9_region_scope(
    engine: &WarptileEngine,
    regions: &[(ContigId, u32, u32)],
) -> Result<CohortScope<'static>, CoreError> {
    let mut sites: Vec<CohortVariantSite> = Vec::new();
    for &(contig, start, end) in regions {
        for rec in engine
            .query_catalog_alleles_in_region(contig, start, end)
            .await?
        {
            sites.push(CohortVariantSite {
                contig: rec.contig,
                pos_0based: rec.pos_0based,
                record_id: rec.record_id,
                ref_bases: rec.ref_bases,
                alt_bases: rec.alt_bases,
                allele_uid: rec.allele_uid,
                variant_class: rec.variant_class,
            });
        }
    }
    sites.sort_unstable_by_key(|s| (s.contig, s.pos_0based, s.allele_uid));
    sites.dedup_by_key(|s| s.allele_uid);

    let live = engine.live_subjects(None)?;
    let mut samples = Vec::with_capacity(live.len());
    let mut by_stripe: BTreeMap<_, _> = BTreeMap::new();
    for stripe in engine.known_stripes() {
        by_stripe.insert(
            stripe,
            engine.query_catalog_samples_in_stripe(stripe).await?,
        );
    }
    for subject in live {
        let rec = subject
            .stripe_id()
            .ok()
            .and_then(|st| by_stripe.get(&st))
            .and_then(|page| page.entries.get(&subject.local_id()));
        let (name, karyotype) = match rec {
            Some(r) => (r.sample_name.clone(), r.karyotype),
            None => (
                format!("S{}", subject.0),
                engine.subject_karyotype(subject)?,
            ),
        };
        samples.push(ScopeSample {
            subject,
            name,
            karyotype,
        });
    }
    if samples.is_empty() {
        return Err(CoreError::NotFound(
            "the store has no active germline samples to export".to_owned(),
        ));
    }
    Ok(CohortScope {
        samples,
        sites: Cow::Owned(sites),
    })
}

fn parse_export_region(
    text: &str,
    contigs: &ContigRegistry,
) -> Result<(ContigId, u32, u32), CoreError> {
    if let Some(contig) = contigs.id_of(text) {
        return Ok((contig, 0, u32::MAX));
    }
    let bad = || CoreError::Codec(format!("--regions: expected chr:start-end, got {text:?}"));
    let (name, span) = text
        .rsplit_once(':')
        .ok_or_else(|| CoreError::NotFound(format!("--regions: contig {text:?}")))?;
    let contig = contigs
        .id_of(name)
        .ok_or_else(|| CoreError::NotFound(format!("--regions: contig {name:?}")))?;
    let (start, end) = span.split_once('-').unwrap_or((span, span));
    let start: u32 = start.parse().map_err(|_| bad())?;
    let end: u32 = if end.is_empty() {
        u32::MAX
    } else {
        end.parse().map_err(|_| bad())?
    };
    if start == 0 || end < start {
        return Err(bad());
    }
    Ok((contig, start - 1, end))
}
