//! Per-file `WMTH\x02` and legacy `WMTH\x01` readers for `methylation` / `methylation_sites`
//! SQL table providers.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use datafusion::common::{DataFusionError, Result as DfResult};
use warptile_core::{EnvelopeCryptor, GlobalSubjectId};
use warptile_io::meth_v2::{MethFileKind, MethV2Reader, decode_legacy_v1_payload, list_meth_files};

use super::{MethRow, MethScanCtx};
use crate::pushdown::ExtractedPredicates;

const LEGACY_ENC_MAGIC: [u8; 8] = *b"WTCE\x01\x00\x00\x00";
const NAMES_SUBJECT: GlobalSubjectId = GlobalSubjectId(u64::MAX);

pub(super) type PreparedScan = (
    Vec<(PathBuf, MethFileKind)>,
    BTreeSet<GlobalSubjectId>,
    BTreeSet<GlobalSubjectId>,
);

pub(super) fn prepare_meth_scan(ctx: &MethScanCtx) -> DfResult<Option<PreparedScan>> {
    let Some(dir) = ctx.meta_dir.as_deref().map(|d| d.join("meth")) else {
        return Ok(None);
    };
    let live: BTreeSet<GlobalSubjectId> = ctx
        .store
        .engine
        .live_subjects(None)
        .map_err(|e| DataFusionError::Execution(e.to_string()))?
        .into_iter()
        .collect();
    let files = list_meth_files(&dir).map_err(|e| DataFusionError::Execution(e.to_string()))?;
    let v2_subjects: BTreeSet<GlobalSubjectId> = files
        .iter()
        .filter_map(|(_, k)| match *k {
            MethFileKind::V2Subject(sid) => Some(sid),
            _ => None,
        })
        .collect();
    Ok(Some((files, live, v2_subjects)))
}

pub(super) fn read_one_file_rows(
    path: &Path,
    kind: MethFileKind,
    ctx: &MethScanCtx,
    live: &BTreeSet<GlobalSubjectId>,
    v2_subjects: &BTreeSet<GlobalSubjectId>,
    limit: Option<usize>,
) -> DfResult<Vec<MethRow>> {
    let pos_lo = ctx.preds.pos_0based_min.unwrap_or(0);
    let pos_hi_excl = ctx
        .preds
        .pos_0based_max
        .map_or(u32::MAX, |m| m.saturating_add(1));
    let cryptor: Option<&dyn EnvelopeCryptor> =
        ctx.keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    let mut rows = Vec::new();
    match kind {
        MethFileKind::V2Subject(sid) => {
            if !live.contains(&sid)
                || ctx
                    .preds
                    .subject_ids
                    .as_ref()
                    .is_some_and(|ids| !ids.contains(&sid.0))
            {
                return Ok(rows);
            }
            let mut reader =
                MethV2Reader::open(path).map_err(|e| DataFusionError::Execution(e.to_string()))?;
            let contigs: Vec<String> = reader
                .contigs
                .iter()
                .filter(|c| contig_matches_preds(c, &ctx.preds, &ctx.store.contigs))
                .cloned()
                .collect();
            for contig in contigs {
                let blocks = reader
                    .read_region(&contig, pos_lo, pos_hi_excl, None, None, cryptor)
                    .map_err(|e| DataFusionError::Execution(e.to_string()))?;
                for ((mod_kind, hap), sites) in blocks {
                    for site in sites {
                        rows.push(MethRow {
                            contig: contig.clone(),
                            pos_0based: site.pos_0based,
                            subject_id: sid,
                            mod_kind,
                            haplotype: hap,
                            site,
                        });
                        if limit.is_some_and(|l| rows.len() >= l) {
                            return Ok(rows);
                        }
                    }
                }
            }
        }
        MethFileKind::LegacyContigSubject(_, sid) => {
            if !live.contains(&sid)
                || v2_subjects.contains(&sid)
                || ctx
                    .preds
                    .subject_ids
                    .as_ref()
                    .is_some_and(|ids| !ids.contains(&sid.0))
            {
                return Ok(rows);
            }
            read_legacy_file_rows(path, live, v2_subjects, ctx, pos_lo, pos_hi_excl, &mut rows)?;
        }
        MethFileKind::LegacyContigOrSentinel(_) => {
            read_legacy_file_rows(path, live, v2_subjects, ctx, pos_lo, pos_hi_excl, &mut rows)?;
        }
    }
    if let Some(lim) = limit {
        rows.truncate(lim);
    }
    Ok(rows)
}

fn read_legacy_file_rows(
    path: &Path,
    live: &BTreeSet<GlobalSubjectId>,
    v2_subjects: &BTreeSet<GlobalSubjectId>,
    ctx: &MethScanCtx,
    pos_lo: u32,
    pos_hi_excl: u32,
    out: &mut Vec<MethRow>,
) -> DfResult<()> {
    let stored = fs::read(path)
        .map_err(|e| DataFusionError::Execution(format!("read {}: {e}", path.display())))?;
    let plain = if let Some(ct) = stored.strip_prefix(&LEGACY_ENC_MAGIC) {
        let kr = ctx.keyring.as_deref().ok_or_else(|| {
            DataFusionError::Execution(
                "encrypted methylation shard cannot be read without the store keyring".to_owned(),
            )
        })?;
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default();
        let aad = format!("meth/{name}").into_bytes();
        kr.decrypt_with_aad(NAMES_SUBJECT, ct, &aad)
            .map_err(|e| DataFusionError::Execution(e.to_string()))?
    } else {
        stored
    };
    let decoded =
        decode_legacy_v1_payload(&plain).map_err(|e| DataFusionError::Execution(e.to_string()))?;
    for (sid, tracks) in decoded {
        if !live.contains(&sid)
            || v2_subjects.contains(&sid)
            || ctx
                .preds
                .subject_ids
                .as_ref()
                .is_some_and(|ids| !ids.contains(&sid.0))
        {
            continue;
        }
        for ((contig, mod_kind, hap), sites) in tracks {
            if !contig_matches_preds(&contig, &ctx.preds, &ctx.store.contigs) {
                continue;
            }
            for site in sites {
                if site.pos_0based >= pos_lo && site.pos_0based < pos_hi_excl {
                    out.push(MethRow {
                        contig: contig.clone(),
                        pos_0based: site.pos_0based,
                        subject_id: sid,
                        mod_kind,
                        haplotype: hap,
                        site,
                    });
                }
            }
        }
    }
    Ok(())
}

fn contig_matches_preds(
    contig: &str,
    preds: &ExtractedPredicates,
    registry: &warptile_io::ContigRegistry,
) -> bool {
    let Some(allowed) = &preds.contigs else {
        return true;
    };
    let cid = registry.id_of(contig);
    allowed
        .iter()
        .any(|c| c == contig || (cid.is_some() && registry.id_of(c) == cid))
}
