//! Runs of homozygosity (ROH) of many persons in one pass, with store-wide pairwise LD weighting
//! (`1 - max r^2_adj`), exome/short-run presets, and gap-excluded `F_ROH` autosomal span reporting.

#[path = "analytics_roh_ld.rs"]
mod ld;

use crate::AnalyticsEngine;
use std::collections::VecDeque;

use warptile_core::bits::numbers;
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, PrecedenceOrder, SexKaryotype,
    VariantClass, WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use crate::hmm::Chain;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::ordered::map_in_order;
use warptile_catalog::query::QueryContext;
use warptile_catalog::query_window::RegionRequest;

use ld::{LD_LOOKBACK, LD_PANEL_MAX, apply_ld_weights, extend, segment};

const PERSONS_AT_ONCE: usize = 1 << 14;

#[path = "analytics_roh_types.rs"]
mod types;
use types::validate_roh_params;
pub use types::{RohParams, RohPreset, RohReport, RohRequest, RohSegment};

type Class = u8;
const UNUSABLE: Class = Class::MAX;
const HETEROZYGOUS: Class = 1;

struct Position {
    pos: u32,
    logs: Vec<[f64; 2]>,
    /// Genotype classes for the requested subjects only.
    classes: Vec<Class>,
    /// Genotype classes for the fixed store-wide LD panel (empty when LD is disabled).
    ld_classes: Vec<Class>,
}

struct Collector<'a> {
    params: &'a RohParams,
    persons: usize,
    copies_in_store: u64,
    without_two_x: &'a [u32],
    req_slots: &'a [usize],
    ld_slots: &'a [usize],
    pos: u32,
    alleles: Vec<(u64, u64)>,
    pos_called: u64,
    sum_with_copies: u64,
    pos_has_one_x: bool,
    has_carriers_only: bool,
    classes: Vec<Class>,
    out: Vec<Position>,
}

impl Collector<'_> {
    fn set(&mut self, persons: &[u32], class: Class) {
        for &person in persons {
            if let Some(slot) = usize::try_from(person)
                .ok()
                .and_then(|p| self.classes.get_mut(p))
            {
                *slot = class;
            }
        }
    }

    fn carry(&mut self, person: u32, hom: Option<Class>) {
        if let Some(slot) = usize::try_from(person)
            .ok()
            .and_then(|p| self.classes.get_mut(p))
            .filter(|slot| **slot != UNUSABLE)
        {
            *slot = match (*slot, hom) {
                (0, Some(class)) => class,
                (existing, Some(class)) if existing == class => class,
                _ => HETEROZYGOUS,
            };
        }
    }

    fn add(&mut self, site: &SiteGenotypes, has_one_x: bool) {
        if site.pos != self.pos || self.alleles.is_empty() {
            self.finish();
            self.pos = site.pos;
            self.pos_has_one_x = has_one_x;
            self.pos_called = 0;
            self.sum_with_copies = 0;
            self.classes.clear();
            self.classes.resize(self.persons, 0);
            if has_one_x {
                self.set(self.without_two_x, UNUSABLE);
            }
        }
        let called = site.an.saturating_sub(site.star_ac);
        self.pos_called = self.pos_called.max(called);
        self.sum_with_copies = self.sum_with_copies.saturating_add(site.with_copies);
        self.alleles.push((site.ac, called));
        for list in [&site.missing, &site.absent, &site.haploid, &site.star] {
            self.set(list, UNUSABLE);
        }
        let hom = Class::try_from(self.alleles.len().saturating_add(1)).unwrap_or(UNUSABLE);
        for &(person, copies) in &site.carriers {
            self.carry(person, (copies == 2).then_some(hom));
        }
        for (plane, hom) in site.planes.iter().zip([None, Some(hom)]) {
            for person in numbers(plane) {
                self.carry(person, hom);
            }
        }
    }

    fn finish(&mut self) {
        let alleles = std::mem::take(&mut self.alleles);
        let pos_called = std::mem::take(&mut self.pos_called);
        let sum_with_copies = std::mem::take(&mut self.sum_with_copies);
        let has_one_x = std::mem::take(&mut self.pos_has_one_x);
        if alleles.is_empty() {
            return;
        }
        // B-B1: never enable carriers-only mode on non-PAR chrX (haploid males lower AN).
        self.has_carriers_only = alleles.len() == 1
            && !has_one_x
            && pos_called < self.copies_in_store
            && pos_called <= sum_with_copies.saturating_mul(2);
        let mut frequencies: Vec<f64> = alleles
            .into_iter()
            .map(|(ac, called)| {
                let p = if called == 0 {
                    0.0
                } else {
                    u64_to_f64(ac) / u64_to_f64(called)
                };
                if self.has_carriers_only && self.params.fixed_af.is_none() {
                    if p > 0.0 {
                        (2.0 - p.recip()).max(0.0)
                    } else {
                        0.0
                    }
                } else {
                    p
                }
            })
            .collect();
        let above = frequencies.iter().sum::<f64>().max(1.0);
        for p in &mut frequencies {
            *p /= above;
        }
        let sum: f64 = frequencies.iter().sum();
        let largest = frequencies.iter().fold(1.0 - sum, |a, b| a.max(*b));
        let is_rare = self.params.fixed_af.is_none() && 1.0 - largest < self.params.min_af;
        if sum <= 0.0 || is_rare || frequencies.len() >= usize::from(UNUSABLE - 2) {
            return;
        }
        if let Some(fixed) = self.params.fixed_af {
            for p in &mut frequencies {
                *p *= fixed / sum;
            }
        }
        let reference = (1.0 - frequencies.iter().sum::<f64>()).max(0.0);
        let same = |p: f64| [p * p, p];
        let all = frequencies
            .iter()
            .fold(reference * reference, |s, p| p.mul_add(*p, s));
        let probs = [same(reference), [1.0 - all, 0.0]]
            .into_iter()
            .chain(frequencies.iter().map(|p| same(*p)));
        let err = self.params.default_error_rate;
        let with_err = |p: f64| (1.0 - err).mul_add(p, err / 2.0 * (1.0 - p));
        let seen = if self.has_carriers_only {
            same(reference).map(|p| 1.0 - with_err(p))
        } else {
            [1.0; 2]
        };
        let logs = probs.map(|[o, i]| [(with_err(o) / seen[0]).ln(), (with_err(i) / seen[1]).ln()]);
        let raw_classes = std::mem::take(&mut self.classes);
        let (classes, ld_classes) = if self.ld_slots.is_empty() {
            (raw_classes, Vec::new())
        } else {
            let req = self
                .req_slots
                .iter()
                .map(|&i| raw_classes.get(i).copied().unwrap_or(UNUSABLE))
                .collect();
            let ld = self
                .ld_slots
                .iter()
                .map(|&i| raw_classes.get(i).copied().unwrap_or(UNUSABLE))
                .collect();
            (req, ld)
        };
        self.out.push(Position {
            pos: self.pos,
            logs: logs.collect(),
            classes,
            ld_classes,
        });
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "reads one window for requested + LD panel slots"
)]
fn read_window(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    request: &RohRequest<'_>,
    params: &RohParams,
    without_two_x: &[u32],
    req_slots: &[usize],
    ld_slots: &[usize],
    copies_in_store: u64,
) -> Result<Vec<Position>, CoreError> {
    let alleles = request.alleles.map(|all| all.get(&window));
    if alleles == Some(None) {
        return Ok(Vec::new());
    }
    let region = RegionRequest {
        contig: window.contig,
        range: request.region.range(),
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: None,
        alleles: alleles.flatten(),
    };
    let mut collector = Collector {
        params,
        persons: index.subjects.len(),
        copies_in_store,
        without_two_x,
        req_slots,
        ld_slots,
        pos: 0,
        alleles: Vec::new(),
        pos_called: 0,
        sum_with_copies: 0,
        pos_has_one_x: false,
        has_carriers_only: false,
        classes: Vec::new(),
        out: Vec::new(),
    };
    let is_x = ctx.manifest.contig_kind(window.contig) == ContigPloidyKind::ChrX;
    for_each_site(ctx, index, window, &region, |site| {
        if site.uid.is_some() {
            collector.add(site, is_x && !ctx.in_par(window.contig, site.pos));
        }
        Ok(())
    })?;
    collector.finish();
    Ok(collector.out)
}

/// Runs of homozygosity of one person in a region, see [`crate::AnalyticsEngine::call_roh`].
///
/// # Errors
/// As [`crate::AnalyticsEngine::call_roh`].
pub(crate) fn call_roh_subject(
    engine: &WarptileEngine,
    subject: GlobalSubjectId,
    contig: ContigId,
    start_0based: u32,
    end_0based_excl: u32,
    params: &RohParams,
) -> Result<Vec<RohSegment>, CoreError> {
    let request = RohRequest {
        subjects: vec![subject],
        region: GwasRegion {
            contig: Some(contig),
            start_0based: Some(start_0based),
            end_0based_excl: Some(end_0based_excl),
        },
        ..RohRequest::default()
    };
    Ok(engine
        .call_roh(&request, params)?
        .into_iter()
        .flat_map(|(_, segs)| segs)
        .collect())
}

/// Runs of homozygosity of each person on autosomes and `chrX`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for invalid [`RohParams`], or storage/decoding errors.
pub(crate) fn call_roh(
    engine: &WarptileEngine,
    request: &RohRequest<'_>,
    params: &RohParams,
) -> Result<Vec<(GlobalSubjectId, Vec<RohSegment>)>, CoreError> {
    Ok(engine.call_roh_with_summary(request, params)?.calls)
}

/// Runs of homozygosity with gap-excluded autosomal covered span (`F_ROH`) and store-wide
/// cohort LD weighting telemetry.
///
/// # Errors
/// Returns [`CoreError::Codec`] on invalid [`RohParams`] or when LD weighting is requested on
/// a store with fewer than `ld_min_cohort` live subjects.
pub(crate) fn call_roh_with_summary(
    engine: &WarptileEngine,
    request: &RohRequest<'_>,
    params: &RohParams,
) -> Result<RohReport, CoreError> {
    validate_roh_params(params)?;
    let all_live = engine.live_subjects(None)?;
    let use_ld = params.ld_window_bp.is_some_and(|w| w > 0);
    if use_ld && all_live.len() < params.ld_min_cohort {
        return Err(CoreError::Codec(format!(
            "ROH LD weighting requires at least {} live subjects in the store (found {}); \
             pass --ld-window-bp 0 to disable",
            params.ld_min_cohort,
            all_live.len()
        )));
    }
    let ld_panel: Vec<GlobalSubjectId> = if !use_ld {
        Vec::new()
    } else if all_live.len() <= LD_PANEL_MAX {
        all_live.clone()
    } else {
        // Deterministically stride-sample across all live subjects so LD estimates reflect
        // the whole cohort rather than only the lowest 4,096 subject IDs.
        let total = all_live.len();
        (0..LD_PANEL_MAX)
            .filter_map(|i| {
                let idx = usize::try_from(
                    u128::try_from(i)
                        .unwrap_or(0)
                        .saturating_mul(u128::try_from(total).unwrap_or(0))
                        / u128::try_from(LD_PANEL_MAX).unwrap_or(1),
                )
                .ok()?;
                all_live.get(idx).copied()
            })
            .collect()
    };
    let copies_in_store = u64::try_from(all_live.len())
        .unwrap_or(u64::MAX)
        .saturating_mul(2);

    let mut subjects = request.subjects.clone();
    subjects.sort_unstable();
    subjects.dedup();
    let (mut calls, mut covered, mut sites, mut w_sum, mut skipped_ld) =
        (Vec::new(), 0_u64, 0_u64, 0.0_f64, 0_u64);
    for (chunk_idx, chunk) in subjects.chunks(PERSONS_AT_ONCE).enumerate() {
        let (segs, span, n_sites, ws, sk) =
            roh_of(engine, chunk, &ld_panel, copies_in_store, request, params)?;
        if chunk_idx == 0 {
            (covered, sites, w_sum, skipped_ld) = (span, n_sites, ws, sk);
        }
        calls.extend(chunk.iter().copied().zip(segs));
    }
    let mean_ld_weight = if sites > 0 {
        w_sum / u64_to_f64(sites)
    } else {
        1.0
    };
    Ok(RohReport {
        calls,
        autosomal_covered_bp: covered,
        sites_used: sites,
        mean_ld_weight,
        ld_pairs_skipped_low_n: skipped_ld,
    })
}

fn roh_of(
    engine: &WarptileEngine,
    subjects: &[GlobalSubjectId],
    ld_panel: &[GlobalSubjectId],
    copies_in_store: u64,
    request: &RohRequest<'_>,
    params: &RohParams,
) -> Result<RohChunkResult, CoreError> {
    let mut combined = subjects.to_vec();
    combined.extend_from_slice(ld_panel);
    let mut index = SubjectIndex::new(combined)?;
    index.accept_planes();
    if let Some(depth) = &request.depth {
        index.require_depth(depth.clone());
    }
    let req_slots: Vec<usize> = subjects
        .iter()
        .filter_map(|s| index.subjects.binary_search(s).ok())
        .collect();
    let ld_slots: Vec<usize> = ld_panel
        .iter()
        .filter_map(|s| index.subjects.binary_search(s).ok())
        .collect();
    let mut without_two_x = Vec::new();
    for (subject, nth) in index.subjects.iter().zip(0_u32..) {
        if !matches!(
            engine.subject_karyotype(*subject)?,
            SexKaryotype::XX | SexKaryotype::XXY
        ) {
            without_two_x.push(nth);
        }
    }
    let ctx = engine.query_context();
    ctx.ensure_hydrated()?;
    let (mut out, mut covered, mut sites, mut w_sum, mut skipped_ld) = (
        vec![Vec::new(); subjects.len()],
        0_u64,
        0_u64,
        0.0_f64,
        0_u64,
    );
    let windows = engine.gwas_windows(request.region);
    for windows in windows.chunk_by(|a, b| a.contig == b.contig) {
        let Some(contig) = windows.first().map(|w| w.contig) else {
            continue;
        };
        let kind = ctx.manifest.contig_kind(contig);
        if !matches!(kind, ContigPloidyKind::Autosome | ContigPloidyKind::ChrX) {
            continue;
        }
        let mut chains = vec![Chain::new(); subjects.len()];
        let mut ld_hist: VecDeque<(u32, Vec<Class>)> = VecDeque::with_capacity(LD_LOOKBACK);
        // B-M2: accumulate autosomal covered span excluding gaps wider than `max_gap_bp`.
        let mut prev_auto_pos: Option<u32> = None;
        map_in_order(
            windows,
            |&w| {
                engine.leaving_tile_cache(w, || {
                    read_window(
                        ctx,
                        &index,
                        w,
                        request,
                        params,
                        &without_two_x,
                        &req_slots,
                        &ld_slots,
                        copies_in_store,
                    )
                })
            },
            |mut positions| {
                if kind == ContigPloidyKind::Autosome {
                    for p in &positions {
                        if let Some(prev) = prev_auto_pos {
                            let gap = p.pos.saturating_sub(prev);
                            if gap <= params.max_gap_bp {
                                covered = covered.saturating_add(u64::from(gap));
                            } else {
                                covered = covered.saturating_add(1);
                            }
                        } else {
                            covered = covered.saturating_add(1);
                        }
                        prev_auto_pos = Some(p.pos);
                    }
                }
                sites = sites.saturating_add(u64::try_from(positions.len()).unwrap_or(0));
                let (ws, sk) = apply_ld_weights(&mut positions, &mut ld_hist, params);
                w_sum += ws;
                skipped_ld = skipped_ld.saturating_add(sk);
                extend(&mut chains, &mut out, &positions, contig, params);
                Ok::<(), CoreError>(())
            },
        )?;
        for (chain, out) in chains.iter_mut().zip(&mut out) {
            chain.finish(|_, run| out.extend(segment(contig, run, params)));
        }
    }
    Ok((out, covered, sites, w_sum, skipped_ld))
}

type RohChunkResult = (Vec<Vec<RohSegment>>, u64, u64, f64, u64);

#[cfg(test)]
#[path = "analytics_roh_tests.rs"]
mod tests;
