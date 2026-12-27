//! Allele weights of `warptile prs`.

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use warptile_catalog::BatchPrsTraitSpec;
use warptile_core::{
    AllelePayload, AlleleUid, CoordSystemDigest, CoreError, LocusAnchor, normalize_linear_allele,
};
use warptile_io::decode_uid_hex;

use crate::store_meta::StoreMeta;

/// Rows quoted in a message about unmatched input.
const LISTED_ROWS: usize = 20;

/// Weights per trait, and the input loci the store does not know.
#[derive(Debug, Default)]
pub struct ParsedWeights {
    pub specs: Vec<BatchPrsTraitSpec>,
    /// Number of rows whose locus and alleles match no stored site.
    pub unknown_rows: usize,
    /// The first of those rows as `TRAIT CHROM:POS:REF:ALT`.
    pub unknown_examples: Vec<String>,
}

/// Reads `TRAIT CHROM POS_1BASED REF ALT WEIGHT` or `TRAIT ALLELE_UID_HEX WEIGHT` rows.
///
/// # Errors
/// Returns [`CoreError::Storage`] on an unreadable file and [`CoreError::Codec`] on a bad row.
pub fn parse_prs_weights_tsv(
    path: &Path,
    meta: &mut StoreMeta,
) -> Result<ParsedWeights, CoreError> {
    let text = fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read weights TSV {}: {e}", path.display())))?;
    let mut out = ParsedWeights::default();
    let mut trait_indices: HashMap<String, usize> = HashMap::new();
    let rows = text
        .lines()
        .enumerate()
        .map(|(i, line)| (i.saturating_add(1), line.trim()))
        .filter(|(_, line)| !line.is_empty() && !line.starts_with('#'));
    for (nth, (line_no, line)) in rows.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        if nth == 0 && is_weights_header(&cols) {
            continue;
        }
        let bad = |what: String| CoreError::Codec(format!("weights TSV line {line_no}: {what}"));
        match cols.as_slice() {
            [trait_name, uid_hex, weight] => {
                let uid = decode_uid_hex(uid_hex).map_err(|e| bad(format!("allele_uid: {e}")))?;
                let weight = parse_finite_f64(weight, "weights TSV", line_no)?;
                push_trait_weight(
                    &mut out.specs,
                    &mut trait_indices,
                    trait_name,
                    Some(uid),
                    weight,
                );
            }
            [trait_name, chrom, pos, ref_bases, alt_bases, weight] => {
                meta.ensure_alleles_loaded()?;
                let pos_0based = pos
                    .parse::<u32>()
                    .ok()
                    .and_then(|p| p.checked_sub(1))
                    .ok_or_else(|| bad(format!("invalid POS_1BASED {pos:?}")))?;
                let weight = parse_finite_f64(weight, "weights TSV", line_no)?;
                let (uid, known) =
                    resolve_locus_allele(meta, chrom, pos_0based, ref_bases, alt_bases)?;
                if !known {
                    out.unknown_rows = out.unknown_rows.saturating_add(1);
                    if out.unknown_examples.len() < LISTED_ROWS {
                        out.unknown_examples.push(format!(
                            "{trait_name} {chrom}:{pos}:{ref_bases}:{alt_bases}"
                        ));
                    }
                }
                push_trait_weight(&mut out.specs, &mut trait_indices, trait_name, uid, weight);
            }
            _ => {
                return Err(bad(format!(
                    "expected 3 (TRAIT, ALLELE_UID_HEX, WEIGHT) or 6 (TRAIT, CHROM, POS_1BASED, \
                     REF, ALT, WEIGHT) tab-separated columns, found {}",
                    cols.len()
                )));
            }
        }
    }
    Ok(out)
}

fn is_weights_header(cols: &[&str]) -> bool {
    match cols {
        [_, _, weight] => weight.parse::<f64>().is_err(),
        [_, _, pos, _, _, weight] => pos.parse::<u32>().is_err() && weight.parse::<f64>().is_err(),
        _ => false,
    }
}

fn push_trait_weight(
    specs: &mut Vec<BatchPrsTraitSpec>,
    trait_indices: &mut HashMap<String, usize>,
    trait_name: &str,
    uid: Option<AlleleUid>,
    weight: f64,
) {
    let idx = *trait_indices
        .entry(trait_name.to_owned())
        .or_insert_with(|| {
            specs.push(BatchPrsTraitSpec {
                name: trait_name.to_owned(),
                weights: Vec::new(),
            });
            specs.len().saturating_sub(1)
        });
    if let (Some(spec), Some(uid)) = (specs.get_mut(idx), uid) {
        spec.weights.push((uid, weight));
    }
}

/// Finds the stored allele for a VCF-style locus, as written or after trimming shared bases.
/// Returns its identifier (`None` on an unknown contig) and whether the store lists the site.
fn resolve_locus_allele(
    meta: &StoreMeta,
    chrom: &str,
    pos_0based: u32,
    ref_bases: &str,
    alt_bases: &str,
) -> Result<(Option<AlleleUid>, bool), CoreError> {
    let (pos, reference, alt) =
        normalize_linear_allele(pos_0based, ref_bases.as_bytes(), alt_bases.as_bytes());
    let Some(contig) = meta.contigs.id_of(chrom) else {
        return Ok((None, false));
    };
    let as_written = (pos_0based, ref_bases.as_bytes(), alt_bases.as_bytes());
    for (p, r, a) in [as_written, (pos, reference.as_slice(), alt.as_slice())] {
        let hit = meta
            .sites_at(contig, p)?
            .iter()
            .find(|s| s.ref_bases.eq_ignore_ascii_case(r) && s.alt_bases.eq_ignore_ascii_case(a));
        if let Some(site) = hit {
            return Ok((Some(site.allele_uid), true));
        }
    }
    let ref_len = u32::try_from(reference.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PRS REF allele length (u32)",
    })?;
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: pos,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: reference,
        alt_bases: alt,
    };
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    Ok((Some(AlleleUid::compute(coord, &anchor, &payload)), false))
}

fn parse_finite_f64(raw: &str, ctx: &str, line_no: usize) -> Result<f64, CoreError> {
    let val: f64 = raw.parse().map_err(|e| {
        CoreError::Codec(format!("{ctx} line {line_no} invalid float {raw:?}: {e}"))
    })?;
    if !val.is_finite() {
        return Err(CoreError::Codec(format!(
            "{ctx} line {line_no}: non-finite value {raw:?}"
        )));
    }
    Ok(val)
}
