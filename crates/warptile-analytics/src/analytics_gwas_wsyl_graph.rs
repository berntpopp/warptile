//! Window-scoped GDPR-safe [`PhasedHaplotypeGraph`] builder, comprehensive [`window_graph_digest`],
//! and validated `WHPG` v1 sidecar loader (#6).

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use sha2::{Digest, Sha256};
use warptile_codec::{WsylBlock, WsylSiteInput};
use warptile_core::{CoreError, ModalitySlot, WindowId};

use crate::analytics_gwas::wsyl::load_clean_wsyl_stripes;
use crate::analytics_sites::SubjectIndex;
use crate::analytics_svqtl::PhasedHaplotypeGraph;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::query::QueryContext;

/// Computes a deterministic 32-byte cohort, policy, WAL, site-QC, and tile-object digest for
/// [`PhasedHaplotypeGraph`] cache validation in `window`.
///
/// # Errors
/// Returns catalog or subject-index errors if the store cannot be inspected.
pub fn window_graph_digest(
    engine: &WarptileEngine,
    window: WindowId,
    modality: Option<ModalitySlot>,
) -> Result<[u8; 32], CoreError> {
    let ctx = engine.query_context();
    ctx.ensure_hydrated()?;
    let index = SubjectIndex::live(engine, modality)?;
    let mut hasher = Sha256::new();
    hasher.update(b"WHPG_DIGEST_V2");
    hasher.update(window.contig.0.to_le_bytes());
    hasher.update(window.window_idx.to_le_bytes());
    let contig_kind_tag = serde_json::to_vec(&ctx.manifest.contig_kind(window.contig))
        .map_err(|e| CoreError::Codec(format!("WHPG digest contig_kind: {e}")))?;
    hasher.update(
        u64::try_from(contig_kind_tag.len())
            .unwrap_or(0)
            .to_le_bytes(),
    );
    hasher.update(&contig_kind_tag);
    hasher.update([modality.map_or(0xFF, ModalitySlot::as_u8)]);
    hasher.update([ctx.policy.min_ref_band as u8]);
    hasher.update([u8::from(engine.call_filter().is_some())]);

    let wal_stripes = ctx.wal.stripes_in_window(window);
    hasher.update(u64::try_from(wal_stripes.len()).unwrap_or(0).to_le_bytes());
    for s in wal_stripes {
        hasher.update(s.0.to_le_bytes());
    }
    for m in ModalitySlot::ALL {
        let scope_bytes = serde_json::to_vec(ctx.manifest.assay_scope(m))
            .map_err(|e| CoreError::Codec(format!("WHPG digest assay_scope: {e}")))?;
        hasher.update([m.as_u8()]);
        hasher.update(u64::try_from(scope_bytes.len()).unwrap_or(0).to_le_bytes());
        hasher.update(&scope_bytes);
        if let Some(qc) = ctx.manifest.qc_states.get(&(window, m)) {
            hasher.update([1_u8, m.as_u8()]);
            let qc_bytes = serde_json::to_vec(qc)
                .map_err(|e| CoreError::Codec(format!("WHPG digest qc_state: {e}")))?;
            hasher.update(u64::try_from(qc_bytes.len()).unwrap_or(0).to_le_bytes());
            hasher.update(&qc_bytes);
        }
    }
    hasher.update(
        u64::try_from(index.subjects.len())
            .unwrap_or(0)
            .to_le_bytes(),
    );
    for s in &index.subjects {
        hasher.update(s.0.to_le_bytes());
    }
    for &stripe in index.by_stripe.keys() {
        hasher.update(stripe.0.to_le_bytes());
        hasher.update(ctx.partitions.generation(stripe).to_le_bytes());
        hasher.update(ctx.partitions.folded_lsn(stripe).to_le_bytes());
        if let Some(sref) = ctx.partitions.tile_stripe_ref(window, stripe) {
            hasher.update([1_u8]);
            hasher.update(
                u64::try_from(sref.object_key.len())
                    .unwrap_or(0)
                    .to_le_bytes(),
            );
            hasher.update(sref.object_key.as_bytes());
            hasher.update(sref.byte_len.to_le_bytes());
            if let Some(aux) = &sref.aux_column_key {
                hasher.update([1_u8]);
                hasher.update(u64::try_from(aux.len()).unwrap_or(0).to_le_bytes());
                hasher.update(aux.as_bytes());
            } else {
                hasher.update([0_u8]);
            }
            hasher.update(u64::try_from(sref.parts.len()).unwrap_or(0).to_le_bytes());
            for part in &sref.parts {
                hasher.update(
                    u64::try_from(part.object_key.len())
                        .unwrap_or(0)
                        .to_le_bytes(),
                );
                hasher.update(part.object_key.as_bytes());
                hasher.update(part.byte_len.to_le_bytes());
            }
        } else {
            hasher.update([0_u8]);
        }
    }
    Ok(hasher.finalize().into())
}

/// Loads a persisted `WHPG` v1 [`PhasedHaplotypeGraph`] from `path` and validates its CRC32,
/// window identity, and [`window_graph_digest`] against the current engine state.
///
/// Returns `Ok(None)` if the persisted graph is stale (cohort, erasure, modality, callability
/// band, WAL, site QC, or tile object mismatch).
///
/// # Errors
/// Returns storage or codec errors if `path` cannot be read or is corrupt.
pub fn load_validated_window_haplotype_graph(
    engine: &WarptileEngine,
    window: WindowId,
    modality: Option<ModalitySlot>,
    path: &Path,
) -> Result<Option<PhasedHaplotypeGraph>, CoreError> {
    let expected = window_graph_digest(engine, window, modality)?;
    let graph = PhasedHaplotypeGraph::load_from_path(path)?;
    if graph.window() == Some(window) && graph.is_valid_for_digest(expected) {
        Ok(Some(graph))
    } else {
        Ok(None)
    }
}

struct ExtraSitePlanes {
    key: u32,
    hap0: Vec<u64>,
    hap1: Vec<u64>,
    unphased: Vec<u16>,
    pass_fail: Vec<u16>,
}

fn extract_passing_wsyl_sites(
    compact: &WsylBlock,
    only: &crate::analytics_gwas::wsyl::CleanWsylStripe,
    ctx: QueryContext<'_>,
    window: WindowId,
    covered_keys: &mut BTreeSet<u32>,
    out: &mut Vec<ExtraSitePlanes>,
) -> Result<(), CoreError> {
    let n_live = only.locals.len();
    let words = n_live.max(1).div_ceil(64);
    for (bit_i, &key) in compact.site_keys().iter().enumerate() {
        let Some(ta) = only.tile.allele(key)? else {
            continue;
        };
        if !ctx
            .manifest
            .site_passes(window, only.modality, ta.pos_0based)
        {
            continue;
        }
        let bit = u8::try_from(bit_i).unwrap_or(0);
        let mut hap0 = vec![0_u64; words];
        let mut hap1 = vec![0_u64; words];
        for s in 0..n_live {
            if let Ok(s16) = u16::try_from(s) {
                let (a, b) = compact.haplotypes(bit, s16);
                let w = s >> 6;
                let m = 1_u64 << (s & 63);
                if a && let Some(slot) = hap0.get_mut(w) {
                    *slot |= m;
                }
                if b && let Some(slot) = hap1.get_mut(w) {
                    *slot |= m;
                }
            }
        }
        let unphased = compact
            .unphased()
            .iter()
            .filter(|&&(b, _)| b == bit)
            .map(|&(_, s)| s)
            .collect();
        let pass_fail = compact
            .pass_fail()
            .iter()
            .filter(|&&(b, _)| b == bit)
            .map(|&(_, s)| s)
            .collect();
        covered_keys.insert(key);
        out.push(ExtraSitePlanes {
            key,
            hap0,
            hap1,
            unphased,
            pass_fail,
        });
    }
    Ok(())
}

fn encode_extra_sites_as_wsyl(
    live_locals: &[u16],
    rare_entries: &[warptile_codec::RareSiteEntry],
    rare_phase: Option<&warptile_codec::PhasePlane>,
    extra_empty_keys: &[u32],
    extra_wsyl_sites: Vec<ExtraSitePlanes>,
) -> Result<Vec<WsylBlock>, CoreError> {
    let n_live = live_locals.len();
    let universe = u32::try_from(n_live.max(1)).unwrap_or(1);
    let words = usize::try_from(universe).unwrap_or(1).div_ceil(64);
    let local_to_new: BTreeMap<u16, usize> = live_locals
        .iter()
        .copied()
        .enumerate()
        .map(|(new_i, old_l)| (old_l, new_i))
        .collect();

    let mut records = extra_wsyl_sites;
    for rare in rare_entries {
        let mut hap0 = vec![0_u64; words];
        let mut hap1 = vec![0_u64; words];
        let mut unphased = Vec::new();
        let mut pass_fail = Vec::new();
        let first_bm = rare_phase.and_then(|p| p.first.get(&rare.site_key()));
        for (rank, &old_local) in rare.carriers().iter().enumerate() {
            let Some(&new_i) = local_to_new.get(&old_local) else {
                continue;
            };
            let w = new_i >> 6;
            let mask = 1_u64 << (new_i & 63);
            let is_hom = rare.is_hom_alt(rank);
            if is_hom {
                if let Some(slot) = hap0.get_mut(w) {
                    *slot |= mask;
                }
                if let Some(slot) = hap1.get_mut(w) {
                    *slot |= mask;
                }
            } else if first_bm.is_some_and(|bm| bm.contains(u32::from(old_local))) {
                if let Some(slot) = hap0.get_mut(w) {
                    *slot |= mask;
                }
            } else if let Some(slot) = hap1.get_mut(w) {
                *slot |= mask;
            }
            if let (Ok(new_u16), Some(call)) = (u16::try_from(new_i), rare.call_at(rank)) {
                if !call.phased || (!is_hom && rare_phase.is_none()) {
                    unphased.push(new_u16);
                }
                if !call.pass {
                    pass_fail.push(new_u16);
                }
            }
        }
        records.push(ExtraSitePlanes {
            key: rare.site_key(),
            hap0,
            hap1,
            unphased,
            pass_fail,
        });
    }
    for &key in extra_empty_keys {
        records.push(ExtraSitePlanes {
            key,
            hap0: vec![0_u64; words],
            hap1: vec![0_u64; words],
            unphased: Vec::new(),
            pass_fail: Vec::new(),
        });
    }
    if records.is_empty() {
        return Ok(Vec::new());
    }
    records.sort_unstable_by_key(|r| r.key);
    records.dedup_by_key(|r| r.key);
    let inputs: Vec<WsylSiteInput<'_>> = records
        .iter()
        .map(|r| WsylSiteInput {
            site_key: r.key,
            hap0: &r.hap0,
            hap1: &r.hap1,
            unphased: &r.unphased,
        })
        .collect();
    let pf_slices: Vec<&[u16]> = records.iter().map(|r| r.pass_fail.as_slice()).collect();
    WsylBlock::encode_adaptive_with_pass_fail(universe, &inputs, &pf_slices)
}

/// Builds a disposable, GDPR-safe, WSYL-backed [`PhasedHaplotypeGraph`] for a single-stripe clean
/// phased window, compacting strictly to live cohort subjects, enforcing `site_passes` QC,
/// preserving all passing window sites (WSYL + Rare + Empty) with exact
/// [`warptile_core::AlleleUid`]s, and stamping its [`window_graph_digest`] for safe on-disk
/// persistence (#6).
///
/// # Errors
/// Returns `.wtl` storage or decoding errors.
pub fn build_window_haplotype_graph(
    engine: &WarptileEngine,
    window: WindowId,
    modality: Option<ModalitySlot>,
) -> Result<Option<PhasedHaplotypeGraph>, CoreError> {
    if engine.call_filter().is_some() {
        return Ok(None);
    }
    let ctx = engine.query_context();
    ctx.ensure_hydrated()?;
    let index = SubjectIndex::live(engine, modality)?;
    let Some(mut stripes) = load_clean_wsyl_stripes(ctx, &index, window, 0..u32::MAX, modality)?
    else {
        return Ok(None);
    };
    if stripes.len() != 1 {
        return Ok(None);
    }
    let Some(only) = stripes.pop() else {
        return Ok(None);
    };
    let digest = window_graph_digest(engine, window, modality)?;
    let n_live = only.locals.len();

    let mut blocks: Vec<WsylBlock> = Vec::with_capacity(only.wire.wsyl_blocks.len() + 1);
    let mut covered_keys: BTreeSet<u32> = BTreeSet::new();
    let mut filtered_wsyl_sites: Vec<ExtraSitePlanes> = Vec::new();

    for block in &only.wire.wsyl_blocks {
        let mut all_pass = true;
        for &key in block.site_keys() {
            let Some(ta) = only.tile.allele(key)? else {
                all_pass = false;
                break;
            };
            if !ctx
                .manifest
                .site_passes(window, only.modality, ta.pos_0based)
            {
                all_pass = false;
                break;
            }
        }
        let compact = block.compact_subjects(&only.locals)?;
        if all_pass {
            covered_keys.extend(compact.site_keys().iter().copied());
            blocks.push(compact);
        } else {
            extract_passing_wsyl_sites(
                &compact,
                &only,
                ctx,
                window,
                &mut covered_keys,
                &mut filtered_wsyl_sites,
            )?;
        }
    }

    let mut passing_rare = Vec::new();
    for rare in &only.wire.rare_entries {
        if let Some(ta) = only.tile.allele(rare.site_key())?
            && ctx
                .manifest
                .site_passes(window, only.modality, ta.pos_0based)
        {
            covered_keys.insert(rare.site_key());
            passing_rare.push(rare.clone());
        }
    }
    let mut passing_empty = Vec::new();
    for (idx, ta) in only.tile.alleles_in_range(0, u32::MAX)? {
        if !covered_keys.contains(&idx)
            && ctx
                .manifest
                .site_passes(window, only.modality, ta.pos_0based)
        {
            covered_keys.insert(idx);
            passing_empty.push(idx);
        }
    }
    let rare_phase_section = if passing_rare.is_empty() {
        None
    } else {
        only.tile
            .decode_section_with_phase(only.stripe, only.modality)?
    };
    let rare_phase = match rare_phase_section.as_ref() {
        Some(sec) => sec.phase.plane()?,
        None => None,
    };
    blocks.extend(encode_extra_sites_as_wsyl(
        &only.locals,
        &passing_rare,
        rare_phase,
        &passing_empty,
        filtered_wsyl_sites,
    )?);

    let allele_uids = collect_block_allele_uids(&only.tile, &blocks)?;
    let graph = PhasedHaplotypeGraph::build_from_wsyl_blocks(n_live, blocks)?
        .with_allele_uids(allele_uids)?
        .with_metadata(digest, Some(window));
    Ok(Some(graph))
}

fn collect_block_allele_uids(
    tile: &warptile_stripe::TileView,
    blocks: &[WsylBlock],
) -> Result<Vec<warptile_core::AlleleUid>, CoreError> {
    let mut allele_uids = Vec::new();
    for block in blocks {
        for &key in block.site_keys() {
            let ta = tile
                .allele(key)?
                .ok_or_else(|| CoreError::Codec(format!("missing tile allele {key}")))?;
            allele_uids.push(ta.uid);
        }
    }
    Ok(allele_uids)
}
