//! V9 region-scoped lazy read guards (`B2`) and region-scoped lazy export (`B1`, `#29`).
//!
//! Hydrates ONLY the `WMDR` directory shards overlapping requested regions (including anchor
//! windows of deletions/MNVs overlapping region starts) while holding the CLI reader guard,
//! shared-file consistency check, and pending GDPR erasure guard.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::RangeInclusive;
use std::sync::Arc;

use serde_json::json;
use warptile_capsule::FileEnvelopeKeyring;
use warptile_catalog::{EngineConfig, LazyOpenStats, StoreUri, WarptileEngine};
use warptile_core::{ContigId, CoreError, EnvelopeCryptor, WindowId};
use warptile_io::{CohortVariantSite, ContigRegistry};

use crate::args::StoreAccessArgs;
use crate::args_export::{ExportArgs, ExportFormatArg};
use crate::cleanup::announce_reader;
use crate::cmd_export::{write_cohort_scope, write_pgen_scope};
use crate::cmd_export_arrow::export_arrow;
use crate::cohort_scan::{CohortScope, ScopeSample, count_every_call, select_sites};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::erasure;
use crate::sample_values;
use crate::shared_read::{before_reading, busy};
use crate::store_lock::open_keyring_for_read;
use crate::store_meta::StoreMeta;

/// Retry budget matching `store_open::OPEN_ATTEMPTS` for concurrent remote updates.
const LAZY_GUARDED_ATTEMPTS: u32 = 10;

/// Opened guarded V9 lazy store bundle.
pub(crate) type LazyOpenedStore = (
    WarptileEngine,
    StoreMeta,
    Option<Arc<FileEnvelopeKeyring>>,
    LazyOpenStats,
);

/// Opens a V9 store through `before_reading` + `announce_reader` + `ensure_none_pending` +
/// `overlay_pending_sites` + `show_pending` + `shared.covers` (`B2`), hydrating ONLY the windows
/// in `windows_fn(&meta)`.
///
/// # Errors
/// Propagates storage, erasure, lock, keyring, or busy errors.
pub(crate) async fn open_v9_lazy_windows_guarded(
    access: &StoreAccessArgs,
    windows_fn: impl Fn(&StoreMeta) -> Result<Vec<RangeInclusive<WindowId>>, CoreError>,
) -> Result<Option<LazyOpenedStore>, CoreError> {
    let uri = StoreUri::parse(&access.store)?;
    if matches!(&uri, StoreUri::Local(p) if !p.is_dir()) {
        return Ok(None);
    }
    for _ in 0..LAZY_GUARDED_ATTEMPTS {
        let shared = before_reading(access).await?;
        let reader = announce_reader(access)?;
        let state_root = access.local_state_root()?;
        let mut meta = StoreMeta::load_minimal(&state_root)?;
        let windows = windows_fn(&meta)?;
        let keyring = open_keyring_for_read(access)?;
        let cfg = EngineConfig {
            contig_kinds: meta.contigs.ploidy_kind_map(),
            ..EngineConfig::default()
        };
        let (mut engine, stats) = WarptileEngine::open_lazy_windows(&uri, cfg, windows).await?;
        engine.hold(Box::new(reader));
        erasure::ensure_none_pending(&state_root, &engine)?;
        meta.overlay_pending_sites(&state_root, &engine)?;
        sample_values::show_pending(&engine, &mut meta)?;
        if let Some(ref kr) = keyring {
            let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
            engine.set_cryptor(Some(dyn_cryptor));
        }
        if shared.covers(&engine).await? {
            meta.set_names_missing(shared.names_missing());
            if !stats.used_v9_directory {
                return Ok(None);
            }
            return Ok(Some((engine, meta, keyring, stats)));
        }
    }
    Err(busy())
}

/// Opens a `lazy_directory: true` V9 root handle (0 L1 shard reads) through `before_reading` +
/// `announce_reader` + `ensure_none_pending` + `shared.covers` (`B2`).
///
/// # Errors
/// Propagates storage, erasure, lock, keyring, or busy errors.
pub(crate) async fn open_v9_lazy_root_guarded(
    access: &StoreAccessArgs,
) -> Result<Option<(WarptileEngine, StoreMeta, Option<Arc<FileEnvelopeKeyring>>)>, CoreError> {
    let uri = StoreUri::parse(&access.store)?;
    if matches!(&uri, StoreUri::Local(p) if !p.is_dir()) {
        return Ok(None);
    }
    for _ in 0..LAZY_GUARDED_ATTEMPTS {
        let shared = before_reading(access).await?;
        let reader = announce_reader(access)?;
        let state_root = access.local_state_root()?;
        let mut meta = StoreMeta::load_minimal(&state_root)?;
        let keyring = open_keyring_for_read(access)?;
        let cfg = EngineConfig {
            contig_kinds: meta.contigs.ploidy_kind_map(),
            lazy_directory: true,
            ..EngineConfig::default()
        };
        let mut engine = WarptileEngine::open_readonly_uri(&uri, cfg).await?;
        engine.hold(Box::new(reader));
        erasure::ensure_none_pending(&state_root, &engine)?;
        meta.overlay_pending_sites(&state_root, &engine)?;
        sample_values::show_pending(&engine, &mut meta)?;
        if let Some(ref kr) = keyring {
            let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
            engine.set_cryptor(Some(dyn_cryptor));
        }
        if shared.covers(&engine).await? {
            meta.set_names_missing(shared.names_missing());
            if !engine.is_lazy_readonly() {
                return Ok(None);
            }
            return Ok(Some((engine, meta, keyring)));
        }
    }
    Err(busy())
}

/// Attempts to execute a region-scoped cohort export via V9 `WMDR` + `WALP`/`WCSP` lazy hydration.
///
/// Uses exact `select_sites` overlap semantics (`pos_0based < hi && end_0based_excl > lo`)
/// and hydrates every window holding a selected site's anchor (`B1`), while enforcing reader
/// guards, shared-file consistency, and pending GDPR erasure checks (`B2`).
pub(crate) async fn try_run_v9_lazy_region_export(
    args: &ExportArgs,
) -> Result<Option<serde_json::Value>, CoreError> {
    if args.regions.is_empty()
        || args.callset_id.is_some()
        || args.filter.expression.is_some()
        || !args.samples.is_empty()
        || matches!(
            args.format,
            ExportFormatArg::Vcz | ExportFormatArg::Vrs | ExportFormatArg::VrsJsonl
        )
    {
        return Ok(None);
    }
    let is_arrow = matches!(
        args.format,
        ExportFormatArg::ArrowJson | ExportFormatArg::Parquet | ExportFormatArg::ArrowIpc
    );

    // M-2: Retry if a concurrent commit/erasure advances the manifest sequence between resolving
    // sites on the lazy root and opening the window-scoped engine (prevents split-snapshot export).
    let (mut engine, mut meta, keyring, selected_sites) = {
        let mut attempt = 0_u32;
        loop {
            attempt = attempt.saturating_add(1);
            let Some((root_engine, mut root_meta, _root_kr)) =
                open_v9_lazy_root_guarded(&args.access).await?
            else {
                return Ok(None);
            };
            if !is_arrow && !root_engine.has_catalog_metadata() {
                return Ok(None);
            }
            let root_seq = root_engine.current_snapshot().seq;

            let parsed_regions: Vec<(ContigId, u32, u32)> = args
                .regions
                .iter()
                .map(|r| parse_region_spec(r.trim(), &root_meta.contigs))
                .collect::<Result<_, _>>()?;

            let mut needed_windows: BTreeSet<WindowId> = BTreeSet::new();
            for &(contig, start, end) in &parsed_regions {
                let last = end.saturating_sub(1).max(start);
                let first_w = WindowId::from_linear_pos(contig, start).0;
                let last_w = WindowId::from_linear_pos(contig, last).0;
                for window_idx in first_w.window_idx..=last_w.window_idx {
                    needed_windows.insert(WindowId { contig, window_idx });
                }
            }

            let window =
                |s: &CohortVariantSite| WindowId::from_linear_pos(s.contig, s.pos_0based).0;
            let selected_sites: Option<Vec<CohortVariantSite>> = if is_arrow {
                root_meta.ensure_alleles_loaded()?;
                let sites = select_sites(&root_meta, &args.regions, None)?;
                needed_windows.extend(sites.iter().map(window));
                None
            } else {
                let sites = collect_overlapping_walp_sites(&root_engine, &parsed_regions).await?;
                // Only the site index has the lengths of insertions.
                if sites.iter().any(|s| s.alt_bases.starts_with(b"<INS")) {
                    return Ok(None);
                }
                needed_windows.extend(sites.iter().map(window));
                Some(sites)
            };
            drop(root_engine);

            let window_ranges = coalesce_windows(&needed_windows);
            let Some((engine, meta, keyring, _stats)) =
                open_v9_lazy_windows_guarded(&args.access, |_| Ok(window_ranges.clone())).await?
            else {
                return Ok(None);
            };
            if engine.current_snapshot().seq == root_seq {
                break (engine, meta, keyring, selected_sites);
            }
            if attempt >= LAZY_GUARDED_ATTEMPTS {
                return Err(busy());
            }
        }
    };

    count_every_call(&mut engine);
    warn_about_basis(&engine, false);
    warn_if_unused(&meta, "cohort exports have")?;

    let mut status = if is_arrow {
        meta.ensure_alleles_loaded()?;
        let cryptor: Option<&dyn EnvelopeCryptor> =
            keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
        export_arrow(&engine, &meta, cryptor, args, None).await?
    } else {
        let sites = selected_sites.unwrap_or_default();
        let scope = build_v9_region_scope(&engine, sites).await?;
        match args.format {
            ExportFormatArg::Vcf | ExportFormatArg::Bcf => {
                // They only confirm the assembly.
                let _ = meta.ensure_headers_loaded();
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

/// Queries V9 `WALP` pages on each requested contig up to region end and filters using the exact
/// `select_sites` overlap rule (`pos_0based < hi && end_0based_excl > lo`) so deletions/MNVs
/// starting before region start or in a preceding 64 kb window are never dropped (`B1`).
async fn collect_overlapping_walp_sites(
    engine: &WarptileEngine,
    regions: &[(ContigId, u32, u32)],
) -> Result<Vec<CohortVariantSite>, CoreError> {
    let mut max_end_by_contig: BTreeMap<ContigId, u32> = BTreeMap::new();
    for &(contig, _, end) in regions {
        max_end_by_contig
            .entry(contig)
            .and_modify(|cur| *cur = (*cur).max(end))
            .or_insert(end);
    }
    let mut sites: Vec<CohortVariantSite> = Vec::new();
    for (contig, max_end) in max_end_by_contig {
        for rec in engine
            .query_catalog_alleles_in_region(contig, 0, max_end)
            .await?
        {
            let site = CohortVariantSite {
                contig: rec.contig,
                pos_0based: rec.pos_0based,
                record_id: rec.record_id,
                ref_bases: rec.ref_bases,
                alt_bases: rec.alt_bases,
                allele_uid: rec.allele_uid,
                variant_class: rec.variant_class,
                svlen: None,
            };
            let (start, site_end) = (site.pos_0based, site.end_0based_excl());
            let is_here = |&(c, lo, hi): &_| c == site.contig && start < hi && site_end > lo;
            if regions.iter().any(is_here) {
                sites.push(site);
            }
        }
    }
    sites.sort_unstable_by_key(|s| (s.contig, s.pos_0based, s.allele_uid));
    sites.dedup_by_key(|s| s.allele_uid);
    Ok(sites)
}

fn coalesce_windows(windows: &BTreeSet<WindowId>) -> Vec<RangeInclusive<WindowId>> {
    let mut out: Vec<RangeInclusive<WindowId>> = Vec::new();
    for &w in windows {
        if let Some(last) = out.last_mut()
            && last.end().contig == w.contig
            && last.end().window_idx.saturating_add(1) >= w.window_idx
        {
            let start = *last.start();
            *last = start..=w;
            continue;
        }
        out.push(w..=w);
    }
    out
}

async fn build_v9_region_scope(
    engine: &WarptileEngine,
    sites: Vec<CohortVariantSite>,
) -> Result<CohortScope<'static>, CoreError> {
    let live = engine.live_subjects(None)?;
    if live.is_empty() {
        return Err(CoreError::NotFound(
            "the store has no active germline samples to export".to_owned(),
        ));
    }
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
    // M-3: Match `cohort_names::make_names_unique` so duplicate sample names get `.S<id>` suffixes.
    make_names_unique_v9(&mut samples);
    Ok(CohortScope {
        sites: Cow::Owned(sites),
        samples,
    })
}

fn make_names_unique_v9(samples: &mut [ScopeSample]) {
    let mut uses: BTreeMap<String, usize> = BTreeMap::new();
    for sample in samples.iter() {
        *uses.entry(sample.name.clone()).or_default() += 1;
    }
    for sample in samples {
        if uses.get(&sample.name).is_some_and(|&n| n > 1) {
            sample.name = format!("{}.S{}", sample.name, sample.subject.0);
        }
    }
}

/// Parses `chr`, `chr:pos`, or `chr:start-end` (1-based inclusive) into a 0-based half-open range,
/// matching `cohort_scan::parse_region`.
pub(crate) fn parse_region_spec(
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
