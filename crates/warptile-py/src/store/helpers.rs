//! Pure-Rust metadata, region, column, and keyring helpers for [`super::WarptileStore`].

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{AlleleUid, ConsequenceClass, ContigId, CoreError};
use warptile_io::{ArrowColumn, ArrowProjectionConfig, CohortVariantSite, ContigRegistry};
use warptile_stripe::AlleleAnnotationTable;

use super::{RegionSpec, ScanRequest};

pub(super) fn ensure_no_pending_erasure(meta_dir: &Path) -> Result<(), CoreError> {
    if meta_dir.join("pending_erasure.bin").exists() {
        return Err(CoreError::Storage(
            "store has an incomplete GDPR erasure (`pending_erasure.bin`); finish it with \
             `warptile compact` before reading"
                .to_owned(),
        ));
    }
    Ok(())
}

pub(super) fn insert_site(
    map: &mut BTreeMap<(ContigId, u32, AlleleUid), (CohortVariantSite, bool)>,
    site: CohortVariantSite,
    wal_only: bool,
) {
    let key = (site.contig, site.pos_0based, site.allele_uid);
    map.entry(key)
        .and_modify(|(existing, is_wal)| {
            if !wal_only {
                *is_wal = false;
            }
            if existing.ref_bases.is_empty() && !site.ref_bases.is_empty() {
                existing.ref_bases.clone_from(&site.ref_bases);
                existing.alt_bases.clone_from(&site.alt_bases);
                existing.variant_class = site.variant_class;
                existing.record_id.clone_from(&site.record_id);
            }
        })
        .or_insert((site, wal_only));
}

pub(super) fn site_overlaps_region(site: &CohortVariantSite, region: RegionSpec) -> bool {
    if site.contig != region.contig {
        return false;
    }
    let ref_len = u32::try_from(site.ref_bases.len().max(1)).unwrap_or(u32::MAX);
    let end_excl = site.pos_0based.saturating_add(ref_len);
    site.pos_0based < region.end_0based_excl && end_excl > region.start_0based
}

pub(super) fn linear_pos_from_uid(uid: &AlleleUid) -> Option<u32> {
    if uid.anchor_sort_key.first().copied() != Some(1) {
        return None;
    }
    let bytes: [u8; 4] = uid.anchor_sort_key.get(4..8)?.try_into().ok()?;
    Some(u32::from_be_bytes(bytes))
}

pub(super) fn load_contigs(meta_dir: &Path) -> Result<ContigRegistry, CoreError> {
    let path = meta_dir.join("contigs.json");
    if !path.exists() {
        return Ok(ContigRegistry::grch38_default());
    }
    let text = std::fs::read_to_string(&path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    serde_json::from_str(&text)
        .map_err(|e| CoreError::Codec(format!("parse {}: {e}", path.display())))
}

pub(super) fn load_keyring(
    meta_dir: &Path,
    keyring_path: Option<&Path>,
    plaintext: bool,
) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
    if let Some(explicit) = keyring_path {
        if !explicit.exists() {
            return Err(CoreError::NotFound(format!(
                "keyring file {} does not exist",
                explicit.display()
            )));
        }
        let kr = FileEnvelopeKeyring::open_readonly(explicit)?;
        return Ok(Some(Arc::new(kr)));
    }
    if plaintext {
        return Ok(None);
    }
    let default_path = meta_dir.join("keyring.wkey");
    if !default_path.exists() {
        return Ok(None);
    }
    let kr = FileEnvelopeKeyring::open_readonly(&default_path)?;
    Ok(Some(Arc::new(kr)))
}

pub(super) fn merge_annotations(
    dst: &mut AlleleAnnotationTable,
    src: &AlleleAnnotationTable,
) -> Result<(), CoreError> {
    let row_count = u32::try_from(src.len()).unwrap_or(u32::MAX);
    for row in 0..row_count {
        let Some(uid) = src.allele_uid(row) else {
            continue;
        };
        let mut classes = Vec::new();
        if let Some(set) = src.consequences(row) {
            classes.extend(set.iter());
        }
        if !classes.is_empty() {
            let _ = dst.insert_allele(uid, &classes)?;
        }
    }
    Ok(())
}

pub(super) fn build_projection_config(
    request: &ScanRequest,
    is_callset: bool,
) -> Result<ArrowProjectionConfig, CoreError> {
    let mut config = if !request.fields.is_empty() {
        let mut cols = Vec::with_capacity(request.fields.len());
        for raw in &request.fields {
            let col = parse_arrow_column(raw)?;
            if !cols.contains(&col) {
                cols.push(col);
            }
        }
        ArrowProjectionConfig {
            columns: cols,
            consequence_filter: None,
            require_all_consequences: false,
        }
    } else if is_callset {
        ArrowProjectionConfig::default_callset()
    } else {
        ArrowProjectionConfig::cohort_summary()
    };
    if !request.consequences.is_empty() {
        let classes: Vec<ConsequenceClass> = request
            .consequences
            .iter()
            .map(|c| parse_consequence_class(c))
            .collect::<Result<_, _>>()?;
        config = config.with_consequences(classes);
    }
    Ok(config)
}

/// Parses `chr`, `chr:pos`, or `chr:start-end` (1-based inclusive) into a [`RegionSpec`].
///
/// # Errors
/// Returns [`CoreError::NotFound`] for unknown contigs or [`CoreError::Codec`] for malformed spans.
pub fn parse_region_spec(text: &str, contigs: &ContigRegistry) -> Result<RegionSpec, CoreError> {
    let trimmed = text.trim();
    if let Some(contig) = contigs.id_of(trimmed) {
        return Ok(RegionSpec {
            contig,
            start_0based: 0,
            end_0based_excl: u32::MAX,
        });
    }
    let bad = || {
        CoreError::Codec(format!(
            "invalid region {text:?} (expected chr[:start[-end]])"
        ))
    };
    let (name, span) = trimmed
        .rsplit_once(':')
        .ok_or_else(|| CoreError::NotFound(format!("unknown contig {trimmed:?}")))?;
    let contig = contigs
        .id_of(name)
        .ok_or_else(|| CoreError::NotFound(format!("unknown contig {name:?}")))?;
    let (start_s, end_s) = span.split_once('-').unwrap_or((span, span));
    let start: u32 = start_s.parse().map_err(|_| bad())?;
    let end: u32 = if end_s.is_empty() {
        u32::MAX
    } else {
        end_s.parse().map_err(|_| bad())?
    };
    if start == 0 || end < start {
        return Err(bad());
    }
    Ok(RegionSpec {
        contig,
        start_0based: start - 1,
        end_0based_excl: end,
    })
}

/// Maps a column name string to an [`ArrowColumn`].
///
/// # Errors
/// Returns [`CoreError::Codec`] for unknown field names.
pub fn parse_arrow_column(raw: &str) -> Result<ArrowColumn, CoreError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "contig" => Ok(ArrowColumn::Contig),
        "pos" | "pos_0based" => Ok(ArrowColumn::Pos0Based),
        "ref" => Ok(ArrowColumn::Ref),
        "alt" => Ok(ArrowColumn::Alt),
        "allele_uid" | "uid" => Ok(ArrowColumn::AlleleUidHex),
        "subject" | "subject_id" => Ok(ArrowColumn::SubjectId),
        "dosage" => Ok(ArrowColumn::Dosage),
        "gt" => Ok(ArrowColumn::Gt),
        "filter" => Ok(ArrowColumn::Filter),
        "pass" => Ok(ArrowColumn::Pass),
        "gq" => Ok(ArrowColumn::Gq),
        "dp" => Ok(ArrowColumn::Dp),
        "vaf" => Ok(ArrowColumn::Vaf),
        "ps" => Ok(ArrowColumn::PhaseSet),
        "m5mc" => Ok(ArrowColumn::M5mc),
        "m5hmc" => Ok(ArrowColumn::M5hmc),
        "ac" => Ok(ArrowColumn::Ac),
        "an_non_star" => Ok(ArrowColumn::AnNonStar),
        "af" => Ok(ArrowColumn::Af),
        "star_ac" => Ok(ArrowColumn::StarAc),
        "hom_alt" => Ok(ArrowColumn::HomAlt),
        "consequence" => Ok(ArrowColumn::Consequence),
        other => Err(CoreError::Codec(format!("unknown Arrow column {other:?}"))),
    }
}

/// Maps a consequence class string to a [`ConsequenceClass`].
///
/// # Errors
/// Returns [`CoreError::Codec`] for unknown consequence names.
pub fn parse_consequence_class(raw: &str) -> Result<ConsequenceClass, CoreError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "missense" => Ok(ConsequenceClass::Missense),
        "loss_of_function" | "lof" => Ok(ConsequenceClass::LossOfFunction),
        "synonymous" => Ok(ConsequenceClass::Synonymous),
        "splice" => Ok(ConsequenceClass::Splice),
        "intronic" => Ok(ConsequenceClass::Intronic),
        "intergenic" => Ok(ConsequenceClass::Intergenic),
        "regulatory" => Ok(ConsequenceClass::Regulatory),
        "structural" => Ok(ConsequenceClass::Structural),
        "repeat_expansion" => Ok(ConsequenceClass::RepeatExpansion),
        other => Err(CoreError::Codec(format!(
            "unknown consequence class {other:?}"
        ))),
    }
}
