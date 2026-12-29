//! GA4GH Sequence Collections (`seqcol`) Level-1 RFC-8785 digests and shared-contig verification.
//!
//! `seqcol` digests are stored strictly as reference metadata (e.g. when `--reference` is passed)
//! and NEVER alter [`crate::AlleleUid`] or [`crate::CoordSystemDigest`].

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::BufRead;

use base64::Engine as _;
use base64::engine::general_purpose::URL_SAFE_NO_PAD;
use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha512};

use crate::allele::sha512t24u_b64url;
use crate::error::CoreError;

/// One contig's `(name, length, SQ.*)` tuple in a GA4GH `seqcol` collection.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SeqColContig {
    /// Primary contig name as recorded in the FASTA header (e.g. `"chr1"`).
    pub name: String,
    /// Sequence length in base pairs.
    pub length: u64,
    /// Refget `SQ.<sha512t24u>` accession computed over uppercase ASCII bases.
    pub sequence_digest: String,
}

/// GA4GH `seqcol` v1.0 Level-1 canonical RFC-8785 digests.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SeqColLevel1 {
    /// Top-level `seqcol` digest of `{"lengths":...,"names":...,"sequences":...}`.
    pub digest: String,
    /// Digest of the RFC-8785 `names` JSON array.
    pub names: String,
    /// Digest of the RFC-8785 `lengths` JSON array.
    pub lengths: String,
    /// Digest of the RFC-8785 `sequences` JSON array.
    pub sequences: String,
    /// Digest of the lexicographically sorted per-contig `{"length":L,"name":"N"}` digests.
    pub sorted_name_length_pairs: String,
}

/// Full `seqcol` metadata payload derived from a reference FASTA.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SeqColMetadata {
    /// Level-1 RFC-8785 attribute and collection digests.
    pub level1: SeqColLevel1,
    /// Ordered contig entries in FASTA order.
    pub contigs: Vec<SeqColContig>,
}

/// One contig mismatch discovered when comparing two `seqcol` collections.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SeqColMismatch {
    /// Contig name from the first collection.
    pub name: String,
    /// Expected length (collection A).
    pub expected_length: u64,
    /// Observed length (collection B).
    pub actual_length: u64,
    /// Expected `SQ.*` digest (collection A).
    pub expected_sequence: String,
    /// Observed `SQ.*` digest (collection B).
    pub actual_sequence: String,
}

/// Result of comparing shared contigs between two `seqcol` collections by `(length, SQ.*)`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SeqColComparison {
    /// Number of contigs shared by exact name or human alias (`chr1 <-> 1`, `chrX <-> X`, etc.).
    pub shared_contigs: usize,
    /// Number of shared contigs matching in both length and `SQ.*` digest.
    pub matching_contigs: usize,
    /// Shared contigs whose lengths differ (hard assembly mismatch).
    pub length_mismatches: Vec<SeqColMismatch>,
    /// Shared contigs with equal length but differing `SQ.*` digest (excluding `chrY` PAR masking).
    pub sequence_mismatches: Vec<SeqColMismatch>,
    /// Human-readable warnings for expected NCBI `chrY` PAR-masking differences.
    pub par_masking_warnings: Vec<String>,
}

impl SeqColComparison {
    /// Returns `true` if any non-PAR-masking length or sequence mismatch was detected.
    #[must_use]
    pub fn has_hard_mismatch(&self) -> bool {
        !self.length_mismatches.is_empty() || !self.sequence_mismatches.is_empty()
    }
}

impl SeqColMetadata {
    /// Computes GA4GH `seqcol` Level-1 RFC-8785 digests from ordered [`SeqColContig`] entries.
    #[must_use]
    pub fn from_contigs(contigs: Vec<SeqColContig>) -> Self {
        let names_json = encode_jcs_string_array(contigs.iter().map(|c| c.name.as_str()));
        let lengths_json = encode_jcs_u64_array(contigs.iter().map(|c| c.length));
        let seqs_json = encode_jcs_string_array(contigs.iter().map(|c| c.sequence_digest.as_str()));

        let names = sha512t24u_b64url(names_json.as_bytes());
        let lengths = sha512t24u_b64url(lengths_json.as_bytes());
        let sequences = sha512t24u_b64url(seqs_json.as_bytes());

        let mut pair_digests: Vec<String> = contigs
            .iter()
            .map(|c| {
                let mut pair = String::with_capacity(c.name.len().saturating_add(32));
                pair.push_str(r#"{"length":"#);
                let _ = write!(pair, "{}", c.length);
                pair.push_str(r#","name":"#);
                push_jcs_string(&mut pair, &c.name);
                pair.push('}');
                sha512t24u_b64url(pair.as_bytes())
            })
            .collect();
        pair_digests.sort();
        let pairs_json = encode_jcs_string_array(pair_digests.iter().map(String::as_str));
        let sorted_name_length_pairs = sha512t24u_b64url(pairs_json.as_bytes());

        let level1_obj =
            format!(r#"{{"lengths":"{lengths}","names":"{names}","sequences":"{sequences}"}}"#);
        let digest = sha512t24u_b64url(level1_obj.as_bytes());

        Self {
            level1: SeqColLevel1 {
                digest,
                names,
                lengths,
                sequences,
                sorted_name_length_pairs,
            },
            contigs,
        }
    }

    /// Streams a FASTA reader in `O(1)` memory per contig and computes its [`SeqColMetadata`].
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O failure or [`CoreError::Codec`] if the FASTA has no
    /// non-empty contigs.
    pub fn from_fasta_reader<R: BufRead>(reader: R) -> Result<Self, CoreError> {
        let mut contigs: Vec<SeqColContig> = Vec::new();
        let mut current_name: Option<String> = None;
        let mut current_len: u64 = 0;
        let mut hasher = Sha512::new();
        let mut upper_buf: Vec<u8> = Vec::new();

        let flush = |name: String, len: u64, hasher: &mut Sha512, out: &mut Vec<SeqColContig>| {
            let digest = hasher.finalize_reset();
            if len == 0 {
                return;
            }
            let mut trunc = [0_u8; 24];
            if let Some(prefix) = digest.get(..24) {
                trunc.copy_from_slice(prefix);
            }
            let sq = format!("SQ.{}", URL_SAFE_NO_PAD.encode(trunc));
            out.push(SeqColContig {
                name,
                length: len,
                sequence_digest: sq,
            });
        };

        for line_res in reader.lines() {
            let line =
                line_res.map_err(|e| CoreError::Storage(format!("read FASTA for seqcol: {e}")))?;
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if let Some(header) = trimmed.strip_prefix('>') {
                if let Some(prev) = current_name.take() {
                    flush(prev, current_len, &mut hasher, &mut contigs);
                    current_len = 0;
                }
                let name = header.split_whitespace().next().unwrap_or_default();
                if !name.is_empty() {
                    current_name = Some(name.to_owned());
                }
            } else if current_name.is_some() {
                upper_buf.clear();
                upper_buf.extend(trimmed.bytes().map(|b| b.to_ascii_uppercase()));
                hasher.update(&upper_buf);
                current_len =
                    current_len.saturating_add(u64::try_from(upper_buf.len()).unwrap_or(u64::MAX));
            }
        }
        if let Some(prev) = current_name {
            flush(prev, current_len, &mut hasher, &mut contigs);
        }
        if contigs.is_empty() {
            return Err(CoreError::Codec(
                "reference FASTA contained zero non-empty contigs for seqcol".to_owned(),
            ));
        }
        Ok(Self::from_contigs(contigs))
    }
}

/// Compares shared contigs between `expected` and `actual` by `(length, SQ.*)` digest.
///
/// Matches contigs by exact name or canonical human chromosome alias (`chr1 <-> 1`, `chrX <-> X`,
/// `chrY <-> Y`, `chrM <-> MT`). When `chrY`/`Y` has the exact same length (e.g. `GRCh38`
/// `57,227,415` bp or `GRCh37` `59,373,566` bp) but a different `SQ.*` digest, emits a
/// [`SeqColComparison::par_masking_warnings`] entry rather than a hard mismatch, because NCBI
/// analysis-set FASTAs hard-mask `chrY` PAR1/PAR2 with `N`s whereas UCSC/Ensembl leave them
/// unmasked.
#[must_use]
pub fn compare_shared_contigs(
    expected: &[SeqColContig],
    actual: &[SeqColContig],
) -> SeqColComparison {
    let mut by_exact: BTreeMap<&str, &SeqColContig> = BTreeMap::new();
    let mut by_alias: BTreeMap<u8, &SeqColContig> = BTreeMap::new();
    for c in actual {
        by_exact.insert(c.name.as_str(), c);
        if let Some(a) = normalize_human_contig_alias(&c.name) {
            by_alias.entry(a).or_insert(c);
        }
    }

    let mut cmp = SeqColComparison::default();
    for exp in expected {
        let matched = by_exact.get(exp.name.as_str()).copied().or_else(|| {
            normalize_human_contig_alias(&exp.name).and_then(|a| by_alias.get(&a).copied())
        });
        let Some(act) = matched else {
            continue;
        };
        cmp.shared_contigs = cmp.shared_contigs.saturating_add(1);
        if exp.length != act.length {
            cmp.length_mismatches.push(SeqColMismatch {
                name: exp.name.clone(),
                expected_length: exp.length,
                actual_length: act.length,
                expected_sequence: exp.sequence_digest.clone(),
                actual_sequence: act.sequence_digest.clone(),
            });
            continue;
        }
        if exp.sequence_digest == act.sequence_digest {
            cmp.matching_contigs = cmp.matching_contigs.saturating_add(1);
            continue;
        }
        if normalize_human_contig_alias(&exp.name) == Some(24) {
            cmp.par_masking_warnings.push(format!(
                "contig {} matches length ({} bp) but differs in SQ.* digest ({} vs {}); \
                 likely NCBI PAR1/PAR2 N-masking on chrY vs unmasked reference",
                exp.name, exp.length, exp.sequence_digest, act.sequence_digest
            ));
        } else {
            cmp.sequence_mismatches.push(SeqColMismatch {
                name: exp.name.clone(),
                expected_length: exp.length,
                actual_length: act.length,
                expected_sequence: exp.sequence_digest.clone(),
                actual_sequence: act.sequence_digest.clone(),
            });
        }
    }
    cmp
}

fn normalize_human_contig_alias(name: &str) -> Option<u8> {
    let bare = name
        .strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name);
    if let Ok(n) = bare.parse::<u8>()
        && (1..=22).contains(&n)
    {
        return Some(n);
    }
    match bare.to_ascii_uppercase().as_str() {
        "X" => Some(23),
        "Y" => Some(24),
        "M" | "MT" => Some(25),
        _ => None,
    }
}

fn encode_jcs_string_array<'a>(items: impl Iterator<Item = &'a str>) -> String {
    let mut out = String::from("[");
    for (i, item) in items.enumerate() {
        if i > 0 {
            out.push(',');
        }
        push_jcs_string(&mut out, item);
    }
    out.push(']');
    out
}

fn encode_jcs_u64_array(items: impl Iterator<Item = u64>) -> String {
    let mut out = String::from("[");
    for (i, item) in items.enumerate() {
        if i > 0 {
            out.push(',');
        }
        let _ = write!(out, "{item}");
    }
    out.push(']');
    out
}

/// RFC 8785 (JCS) string escaping.
fn push_jcs_string(out: &mut String, s: &str) {
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str(r#"\""#),
            '\\' => out.push_str(r"\\"),
            '\u{08}' => out.push_str(r"\b"),
            '\u{0C}' => out.push_str(r"\f"),
            '\n' => out.push_str(r"\n"),
            '\r' => out.push_str(r"\r"),
            '\t' => out.push_str(r"\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::io::Cursor;

    use super::{SeqColMetadata, compare_shared_contigs};
    use crate::vrs::refget_accession;

    #[test]
    fn seqcol_level1_digests_are_deterministic_and_rfc8785_canonical() {
        let fasta = b">chr1 desc\nacgtACGT\n>chr2\nGGGGCCCC\n";
        let meta = SeqColMetadata::from_fasta_reader(Cursor::new(fasta)).unwrap();
        assert_eq!(meta.contigs.len(), 2);
        assert_eq!(meta.contigs[0].name, "chr1");
        assert_eq!(meta.contigs[0].length, 8);
        assert_eq!(
            meta.contigs[0].sequence_digest,
            refget_accession(b"ACGTACGT")
        );
        assert_eq!(
            meta.contigs[1].sequence_digest,
            refget_accession(b"GGGGCCCC")
        );
        assert_eq!(meta.level1.digest.len(), 32);
        assert_eq!(meta.level1.names.len(), 32);
        assert_eq!(meta.level1.lengths.len(), 32);
        assert_eq!(meta.level1.sequences.len(), 32);
        assert_eq!(meta.level1.sorted_name_length_pairs.len(), 32);

        // Recomputing from contigs yields identical digests.
        let again = SeqColMetadata::from_contigs(meta.contigs.clone());
        assert_eq!(meta.level1, again.level1);
    }

    #[test]
    fn compare_shared_contigs_warns_on_chry_par_masking_and_flags_length_mismatch() {
        let unmasked = b">chr1\nACGTACGT\n>chrY\nACGTACGTACGT\n";
        let par_masked = b">1\nACGTACGT\n>Y\nNNNNACGTNNNN\n";
        let a = SeqColMetadata::from_fasta_reader(Cursor::new(unmasked)).unwrap();
        let b = SeqColMetadata::from_fasta_reader(Cursor::new(par_masked)).unwrap();

        let cmp = compare_shared_contigs(&a.contigs, &b.contigs);
        assert_eq!(cmp.shared_contigs, 2);
        assert_eq!(cmp.matching_contigs, 1);
        assert!(!cmp.has_hard_mismatch());
        assert_eq!(cmp.par_masking_warnings.len(), 1);
        assert!(cmp.par_masking_warnings[0].contains("PAR1/PAR2"));

        // Different length on chr1 is a hard mismatch.
        let wrong_len = b">chr1\nACGT\n>chrY\nNNNNACGTNNNN\n";
        let c = SeqColMetadata::from_fasta_reader(Cursor::new(wrong_len)).unwrap();
        let cmp_bad = compare_shared_contigs(&a.contigs, &c.contigs);
        assert!(cmp_bad.has_hard_mismatch());
        assert_eq!(cmp_bad.length_mismatches.len(), 1);
    }
}
