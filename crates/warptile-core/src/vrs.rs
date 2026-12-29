//! Identifiers of alleles after the GA4GH Variation Representation Specification (`VRS`) 2.0.
//!
//! An allele is brought into fully justified form, so that every way to write an insertion or
//! deletion in a repeat gives the same identifier: <https://vrs.ga4gh.org/en/2.0/>.

use crate::allele::sha512t24u_b64url;

/// New sequence of a [`VrsAllele`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VrsState {
    /// `LiteralSequenceExpression`.
    Literal(Vec<u8>),
    /// `ReferenceLengthExpression`: a repeat of the first `unit` bases of the location.
    ReferenceLength {
        /// Bases after the change.
        length: usize,
        /// Bases in the repeated unit.
        unit: usize,
    },
}

/// An allele in fully justified form, with 0-based half-open coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VrsAllele {
    /// First replaced base.
    pub start: usize,
    /// End of the replaced bases.
    pub end: usize,
    /// What replaces them.
    pub state: VrsState,
}

/// Refget accession of a sequence, which must be in upper case.
#[must_use]
pub fn refget_accession(sequence: &[u8]) -> String {
    format!("SQ.{}", sha512t24u_b64url(sequence))
}

fn common(a: impl Iterator<Item = u8>, b: impl Iterator<Item = u8>) -> usize {
    a.zip(b).take_while(|(a, b)| a == b).count()
}

impl VrsAllele {
    /// Normalizes the replacement of `reference` at `start` of `sequence` by `alt`. All must be in
    /// upper case. `None` if `sequence` has other bases there or nothing changes.
    #[must_use]
    pub fn new(sequence: &[u8], start: usize, reference: &[u8], alt: &[u8]) -> Option<Self> {
        let here = sequence.get(start..start.checked_add(reference.len())?)?;
        if here != reference || reference == alt {
            return None;
        }
        let prefix = common(reference.iter().copied(), alt.iter().copied());
        let (reference, alt) = (reference.get(prefix..)?, alt.get(prefix..)?);
        let suffix = common(reference.iter().rev().copied(), alt.iter().rev().copied());
        let reference = reference.get(..reference.len().checked_sub(suffix)?)?;
        let alt = alt.get(..alt.len().checked_sub(suffix)?)?;
        let start = start.checked_add(prefix)?;
        let end = start.checked_add(reference.len())?;
        let changed = match (reference.is_empty(), alt.is_empty()) {
            (false, false) => {
                let state = VrsState::Literal(alt.to_vec());
                return Some(Self { start, end, state });
            }
            (true, _) => alt,
            (false, true) => reference,
        };
        // The inserted or deleted bases can be moved as long as the next ones continue the repeat.
        let before = sequence.get(..start)?;
        let after = sequence.get(end..)?;
        let left = common(
            before.iter().rev().copied(),
            changed.iter().rev().copied().cycle(),
        );
        let right = common(after.iter().copied(), changed.iter().copied().cycle());
        let (from, to) = (start.checked_sub(left)?, end.checked_add(right)?);
        let old = sequence.get(from..to)?;
        let new = [sequence.get(from..start)?, alt, after.get(..right)?].concat();
        let state = if old.is_empty() {
            VrsState::Literal(new)
        } else if new.len() < old.len() {
            VrsState::ReferenceLength {
                length: new.len(),
                unit: changed.len(),
            }
        } else if let Some(unit) = repeated_unit(old, &new, changed.len()) {
            VrsState::ReferenceLength {
                length: new.len(),
                unit,
            }
        } else {
            VrsState::Literal(new)
        };
        Some(Self {
            start: from,
            end: to,
            state,
        })
    }

    /// Computed identifier on the sequence with this [`refget_accession`].
    #[must_use]
    pub fn identifier(&self, accession: &str) -> String {
        let (start, end) = (self.start, self.end);
        let location = format!(
            r#"{{"end":{end},"sequenceReference":{{"refgetAccession":"{accession}","type":"SequenceReference"}},"start":{start},"type":"SequenceLocation"}}"#
        );
        let location = sha512t24u_b64url(location.as_bytes());
        let state = match &self.state {
            VrsState::Literal(bases) => format!(
                r#"{{"sequence":"{}","type":"LiteralSequenceExpression"}}"#,
                String::from_utf8_lossy(bases)
            ),
            VrsState::ReferenceLength { length, unit } => format!(
                r#"{{"length":{length},"repeatSubunitLength":{unit},"type":"ReferenceLengthExpression"}}"#
            ),
        };
        let allele = format!(r#"{{"location":"{location}","state":{state},"type":"Allele"}}"#);
        format!("ga4gh:VA.{}", sha512t24u_b64url(allele.as_bytes()))
    }

    /// Computes the GA4GH VRS 2.0 `SequenceLocation` digest (`ga4gh:SL.<sha512t24u>`).
    #[must_use]
    pub fn location_identifier(&self, accession: &str) -> String {
        let (start, end) = (self.start, self.end);
        let location = format!(
            r#"{{"end":{end},"sequenceReference":{{"refgetAccession":"{accession}","type":"SequenceReference"}},"start":{start},"type":"SequenceLocation"}}"#
        );
        format!("ga4gh:SL.{}", sha512t24u_b64url(location.as_bytes()))
    }

    /// Builds a structured GA4GH VRS 2.0 `Allele` JSON object (suitable for Beacon v2
    /// `/api/g_variants` responses).
    #[must_use]
    pub fn to_vrs2_json(&self, accession: &str) -> serde_json::Value {
        let id = self.identifier(accession);
        let loc_id = self.location_identifier(accession);
        let state = match &self.state {
            VrsState::Literal(bases) => serde_json::json!({
                "type": "LiteralSequenceExpression",
                "sequence": String::from_utf8_lossy(bases),
            }),
            VrsState::ReferenceLength { length, unit } => serde_json::json!({
                "type": "ReferenceLengthExpression",
                "length": length,
                "repeatSubunitLength": unit,
            }),
        };
        serde_json::json!({
            "id": id,
            "type": "Allele",
            "location": {
                "id": loc_id,
                "type": "SequenceLocation",
                "sequenceReference": {
                    "type": "SequenceReference",
                    "refgetAccession": accession,
                },
                "start": self.start,
                "end": self.end,
            },
            "state": state,
        })
    }
}

/// Builds a fallback VRS 2.0 `Allele` directly from linear coordinates `(start, ref, alt)` when
/// full reference sequence context is unavailable (e.g. stateless Beacon v2 without FASTA).
#[must_use]
pub fn vrs2_allele_from_linear(pos_0based: u32, ref_bases: &[u8], alt_bases: &[u8]) -> VrsAllele {
    let start = usize::try_from(pos_0based).unwrap_or(0);
    let prefix = common(ref_bases.iter().copied(), alt_bases.iter().copied());
    let r = ref_bases.get(prefix..).unwrap_or_default();
    let a = alt_bases.get(prefix..).unwrap_or_default();
    let suffix = common(r.iter().rev().copied(), a.iter().rev().copied());
    let r = r.get(..r.len().saturating_sub(suffix)).unwrap_or_default();
    let a = a.get(..a.len().saturating_sub(suffix)).unwrap_or_default();
    let norm_start = start.saturating_add(prefix);
    let norm_end = norm_start.saturating_add(r.len());
    VrsAllele {
        start: norm_start,
        end: norm_end,
        state: VrsState::Literal(a.to_ascii_uppercase()),
    }
}

/// The longest unit, of a length that divides that of the inserted bases, with which the end of `old`
/// goes on in `new`.
fn repeated_unit(old: &[u8], new: &[u8], inserted: usize) -> Option<usize> {
    let added = new.get(old.len()..)?;
    let units = (1..=inserted.min(old.len())).rev();
    units
        .filter(|unit| inserted.is_multiple_of(*unit))
        .find(|unit| {
            let last = old.get(old.len().saturating_sub(*unit)..).unwrap_or(old);
            added.iter().eq(last.iter().cycle().take(added.len()))
        })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn a_published_identifier_is_reproduced() {
        // NC_000019.10:g.44908822C>T, the example of the specification.
        let allele = VrsAllele {
            start: 44_908_821,
            end: 44_908_822,
            state: VrsState::Literal(b"T".to_vec()),
        };
        assert_eq!(
            allele.identifier("SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl"),
            "ga4gh:VA.0AePZIWZUNsUlQTamyLrjm2HWUw2opLt"
        );
    }

    #[test]
    fn repeats_are_fully_justified() {
        let sequence = b"GGCACACATTT";
        let allele = |start, reference: &str, alt: &str| {
            VrsAllele::new(sequence, start, reference.as_bytes(), alt.as_bytes())
        };
        let length = |start, end, length, unit| {
            let state = VrsState::ReferenceLength { length, unit };
            Some(VrsAllele { start, end, state })
        };
        // One CA less, written at three places.
        for start in [2, 4] {
            assert_eq!(allele(start, "CA", ""), length(2, 8, 4, 2));
        }
        assert_eq!(allele(3, "ACA", "A"), length(2, 8, 4, 2));
        assert_eq!(allele(2, "C", "CAC"), length(2, 8, 8, 2));
        // Two units more count as one unit of four.
        assert_eq!(allele(2, "C", "CACAC"), length(2, 8, 10, 4));
        let literal = |start, end, bases: &str| {
            let state = VrsState::Literal(bases.into());
            Some(VrsAllele { start, end, state })
        };
        assert_eq!(allele(1, "G", "GT"), literal(2, 2, "T"));
        assert_eq!(allele(1, "GCA", "GTT"), literal(2, 4, "TT"));
        assert_eq!(allele(0, "A", "T"), None);
        assert_eq!(allele(10, "TT", "T"), None);
    }
}
