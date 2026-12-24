//! Input tables of `warptile prs` and `warptile gwas`: allele weights and phenotypes.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use warptile_catalog::BatchPrsTraitSpec;
use warptile_core::{
    AllelePayload, AlleleUid, CoordSystemDigest, CoreError, GlobalSubjectId, LocusAnchor,
    normalize_linear_allele,
};
use warptile_io::decode_uid_hex;

use crate::store_meta::StoreMeta;

/// Rows quoted in a message about unmatched input.
const LISTED_ROWS: usize = 20;
/// Prefix that marks a numeric subject identifier, as opposed to a sample name.
const NUMERIC_ID_PREFIX: &str = "id:";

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
            .sites_at(contig, p)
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

/// Phenotype columns aligned to the subject order of the engine; `None` is a missing value.
#[derive(Debug)]
pub struct ParsedPhenotypes {
    pub trait_names: Vec<String>,
    pub phenotypes: Vec<Vec<Option<f64>>>,
    /// Rows that name a subject with genotypes in the tested modality.
    pub matched_subjects: usize,
    /// Rows that name a known sample without genotypes in the tested modality.
    pub without_genotypes: usize,
}

/// Reads a phenotype table: one row per sample, the sample first and then one column per trait.
///
/// Samples are looked up by name; `id:<number>` selects a subject by its numeric identifier. `NA`,
/// `nan`, `.` and empty cells are missing values. Subjects without a row have no phenotype.
///
/// # Errors
/// Returns [`CoreError::Storage`] on an unreadable file and [`CoreError::Codec`] on a bad row, on
/// a repeated sample, and (listing them) on samples the store does not know.
pub fn parse_phenotypes_tsv(
    path: &Path,
    live_subjects: &[GlobalSubjectId],
    meta: &StoreMeta,
) -> Result<ParsedPhenotypes, CoreError> {
    let text = fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read phenotypes TSV {}: {e}", path.display())))?;
    parse_phenotypes(
        &text,
        live_subjects,
        &SampleLookup::new(meta, live_subjects),
    )
}

fn parse_phenotypes(
    text: &str,
    live_subjects: &[GlobalSubjectId],
    samples: &SampleLookup<'_>,
) -> Result<ParsedPhenotypes, CoreError> {
    let positions: HashMap<GlobalSubjectId, usize> = live_subjects
        .iter()
        .enumerate()
        .map(|(i, &s)| (s, i))
        .collect();
    let mut out = ParsedPhenotypes {
        trait_names: Vec::new(),
        phenotypes: Vec::new(),
        matched_subjects: 0,
        without_genotypes: 0,
    };
    let mut seen: HashSet<GlobalSubjectId> = HashSet::new();
    let mut unknown: Vec<String> = Vec::new();
    for (i, raw_line) in text.lines().enumerate() {
        let line_no = i.saturating_add(1);
        let bad = |what: String| CoreError::Codec(format!("phenotypes TSV line {line_no}: {what}"));
        let line = raw_line.trim_end_matches('\r');
        let first_row = out.trait_names.is_empty();
        let plink_header = first_row && line.starts_with("#IID\t");
        if line.trim().is_empty() || (line.starts_with('#') && !plink_header) {
            continue;
        }
        let mut cols = line.split('\t').map(str::trim);
        let sample = cols.next().unwrap_or_default();
        let values: Vec<&str> = cols.collect();
        if values.is_empty() {
            return Err(bad("expected at least 2 tab-separated columns".to_owned()));
        }
        if first_row {
            let is_header = plink_header
                || values
                    .iter()
                    .any(|v| !is_missing(v) && v.parse::<f64>().is_err());
            out.phenotypes = vec![vec![None; live_subjects.len()]; values.len()];
            if is_header {
                out.trait_names = values.iter().map(|v| (*v).to_owned()).collect();
                continue;
            }
            out.trait_names = (0..values.len()).map(|t| format!("PHENO_{t}")).collect();
        }
        if values.len() != out.trait_names.len() {
            return Err(bad(format!(
                "expected {} phenotype columns, found {}",
                out.trait_names.len(),
                values.len()
            )));
        }
        let parsed: Vec<Option<f64>> = values
            .iter()
            .map(|v| {
                if is_missing(v) {
                    Ok(None)
                } else {
                    parse_finite_f64(v, "phenotypes TSV", line_no).map(Some)
                }
            })
            .collect::<Result<_, _>>()?;
        let Some(subject) = samples.resolve(sample).map_err(bad)? else {
            unknown.push(format!("{sample:?} (line {line_no})"));
            continue;
        };
        if !seen.insert(subject) {
            return Err(bad(format!("sample {sample:?} occurs more than once")));
        }
        let Some(&idx) = positions.get(&subject) else {
            out.without_genotypes = out.without_genotypes.saturating_add(1);
            continue;
        };
        out.matched_subjects = out.matched_subjects.saturating_add(1);
        for (column, value) in out.phenotypes.iter_mut().zip(parsed) {
            if let Some(slot) = column.get_mut(idx) {
                *slot = value;
            }
        }
    }
    if !unknown.is_empty() {
        let listed = unknown
            .iter()
            .take(LISTED_ROWS)
            .map(String::as_str)
            .collect::<Vec<_>>()
            .join(", ");
        let more = match unknown.len().saturating_sub(LISTED_ROWS) {
            0 => String::new(),
            n => format!(" and {n} more"),
        };
        return Err(CoreError::Codec(format!(
            "phenotypes TSV: {} rows match no sample name in this store: {listed}{more}. To select \
             a subject by number, write {NUMERIC_ID_PREFIX}<number>",
            unknown.len()
        )));
    }
    Ok(out)
}

fn is_missing(cell: &str) -> bool {
    matches!(cell, "" | ".") || cell.eq_ignore_ascii_case("na") || cell.eq_ignore_ascii_case("nan")
}

struct SampleLookup<'a> {
    /// `None` marks a name shared by several subjects.
    by_name: HashMap<&'a str, Option<GlobalSubjectId>>,
    ids: HashSet<GlobalSubjectId>,
}

impl<'a> SampleLookup<'a> {
    fn new(meta: &'a StoreMeta, live_subjects: &[GlobalSubjectId]) -> Self {
        let mut out = Self {
            by_name: HashMap::with_capacity(meta.samples.len()),
            ids: live_subjects.iter().copied().collect(),
        };
        for entry in meta.samples.values() {
            let subject = GlobalSubjectId(entry.subject_id);
            out.ids.insert(subject);
            out.by_name
                .entry(entry.sample_name.as_str())
                .and_modify(|s| *s = None)
                .or_insert(Some(subject));
        }
        out
    }

    /// Subject for a sample name or `id:<number>`; `None` when the store has no such subject.
    fn resolve(&self, token: &str) -> Result<Option<GlobalSubjectId>, String> {
        if let Some(hit) = self.by_name.get(token) {
            return hit.map(Some).ok_or_else(|| {
                format!("sample name {token:?} is shared by several subjects; use id:<number>")
            });
        }
        let numeric = token
            .strip_prefix(NUMERIC_ID_PREFIX)
            .and_then(|n| n.parse::<u64>().ok())
            .map(GlobalSubjectId);
        Ok(numeric.filter(|id| self.ids.contains(id)))
    }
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

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// Subjects 1 and 2 are named "2" and "BOB"; subject 3 has no name; "TWIN" is ambiguous.
    fn lookup() -> SampleLookup<'static> {
        SampleLookup {
            by_name: HashMap::from([
                ("2", Some(GlobalSubjectId(1))),
                ("BOB", Some(GlobalSubjectId(2))),
                ("TWIN", None),
            ]),
            ids: [1, 2, 3, 9].map(GlobalSubjectId).into(),
        }
    }

    const LIVE: [GlobalSubjectId; 3] = [GlobalSubjectId(1), GlobalSubjectId(2), GlobalSubjectId(3)];

    #[test]
    fn sample_names_win_over_numeric_ids_and_missing_values_stay_missing() {
        let text = "#IID\tY1\tY2\n2\t1.5\tNA\nid:3\t.\t-9\nid:9\t1\t1\n";
        let got = parse_phenotypes(text, &LIVE, &lookup()).unwrap();
        assert_eq!(got.trait_names, ["Y1", "Y2"]);
        assert_eq!(
            got.phenotypes,
            vec![vec![Some(1.5), None, None], vec![None, None, Some(-9.0)]]
        );
        assert_eq!((got.matched_subjects, got.without_genotypes), (2, 1));
    }

    #[test]
    fn a_missing_value_in_the_first_row_is_not_a_header() {
        let got = parse_phenotypes("BOB\tNA\n2\t3\n", &LIVE, &lookup()).unwrap();
        assert_eq!(got.phenotypes, vec![vec![Some(3.0), None, None]]);
    }

    #[test]
    fn unknown_ambiguous_and_repeated_samples_are_errors() {
        let err = |text: &str| {
            parse_phenotypes(text, &LIVE, &lookup())
                .unwrap_err()
                .to_string()
        };
        let unknown = err("ID\tY\n1\t1\nBOB\t2\nid:44\t3\n");
        assert!(unknown.contains("2 rows") && unknown.contains("\"1\" (line 2)"));
        assert!(unknown.contains("\"id:44\" (line 4)"));
        assert!(err("TWIN\t1\n").contains("several subjects"));
        assert!(err("BOB\t1\nid:2\t1\n").contains("more than once"));
    }
}
