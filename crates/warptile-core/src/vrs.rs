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

    /// Normalizes a precise symbolic `<DEL>` spanning `span` bases from `start` (including
    /// `anchor_ref`) using loaded FASTA `sequence`; `None` on mismatch or `span <= anchor_ref.len()`.
    #[must_use]
    pub fn from_precise_deletion(
        sequence: &[u8],
        start: usize,
        anchor_ref: &[u8],
        span: usize,
    ) -> Option<Self> {
        let full_ref = (span > anchor_ref.len() && !anchor_ref.is_empty())
            .then(|| sequence.get(start..start.checked_add(span)?))
            .flatten()
            .filter(|r| r.starts_with(anchor_ref))?;
        Self::new(sequence, start, full_ref, anchor_ref)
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

/// One half-open terminal `SequenceLocation` endpoint of a GA4GH VRS 2.0 `Adjacency`.
///
/// Exactly one of `start` or `end` is set: `end` marks a sequence terminating at the junction
/// (extending left), while `start` marks a sequence beginning at the junction (extending right).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VrsTerminalLocation {
    /// Refget accession (`SQ.*`).
    pub accession: String,
    /// 0-based start coordinate when extending right from the junction.
    pub start: Option<usize>,
    /// 0-based end coordinate when extending left into the junction.
    pub end: Option<usize>,
}

impl VrsTerminalLocation {
    /// Raw SHA-512/24u digest of this `SequenceLocation` (without `ga4gh:SL.` prefix).
    #[must_use]
    pub fn digest(&self) -> String {
        let sr = format!(
            r#""sequenceReference":{{"refgetAccession":"{}","type":"SequenceReference"}}"#,
            self.accession
        );
        let canonical = match (self.start, self.end) {
            (Some(s), Some(e)) => {
                format!(r#"{{"end":{e},{sr},"start":{s},"type":"SequenceLocation"}}"#)
            }
            (None, Some(e)) => format!(r#"{{"end":{e},{sr},"type":"SequenceLocation"}}"#),
            (Some(s), None) => format!(r#"{{{sr},"start":{s},"type":"SequenceLocation"}}"#),
            (None, None) => format!(r#"{{{sr},"type":"SequenceLocation"}}"#),
        };
        sha512t24u_b64url(canonical.as_bytes())
    }

    /// Computed `ga4gh:SL.*` identifier of this `SequenceLocation`.
    #[must_use]
    pub fn identifier(&self) -> String {
        format!("ga4gh:SL.{}", self.digest())
    }

    /// Structured GA4GH VRS 2.0 `SequenceLocation` JSON object.
    #[must_use]
    pub fn to_vrs2_json(&self) -> serde_json::Value {
        let mut obj = serde_json::Map::from_iter([
            ("id".to_owned(), self.identifier().into()),
            ("type".to_owned(), "SequenceLocation".into()),
            (
                "sequenceReference".to_owned(),
                serde_json::json!({"type": "SequenceReference", "refgetAccession": self.accession}),
            ),
        ]);
        if let Some(s) = self.start {
            obj.insert("start".to_owned(), s.into());
        }
        if let Some(e) = self.end {
            obj.insert("end".to_owned(), e.into());
        }
        serde_json::Value::Object(obj)
    }
}

/// GA4GH VRS 2.0 `Adjacency` (`ga4gh:AJ.*`) representing a paired breakend (`BND`) junction.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VrsAdjacency {
    /// Pair of terminal `SequenceLocation` endpoints adjoined at the junction.
    pub adjoined_sequences: [VrsTerminalLocation; 2],
    /// Optional untemplated inserted sequence (`LiteralSequenceExpression`) between endpoints.
    pub linker: Option<Vec<u8>>,
}

impl VrsAdjacency {
    /// Parses a `VCF` breakend (`BND`) `ALT` token (`t[chr:pos[`, `t]chr:pos]`, `]chr:pos]t`,
    /// `[chr:pos[t`) into a GA4GH VRS 2.0 [`VrsAdjacency`].
    ///
    /// Returns `None` if `alt_bases` is not a valid BND token or `resolve_mate_acc` returns `None`
    /// for the mate contig.
    #[must_use]
    pub fn from_vcf_bnd(
        local_acc: &str,
        local_pos_0based: u32,
        ref_bases: &[u8],
        alt_bases: &[u8],
        resolve_mate_acc: impl Fn(&str) -> Option<String>,
    ) -> Option<Self> {
        let alt = std::str::from_utf8(alt_bases).ok()?;
        let (b1, bracket) = alt
            .bytes()
            .enumerate()
            .find(|&(_, b)| b == b'[' || b == b']')?;
        let rel_b2 = alt.get(b1.saturating_add(1)..)?.find(char::from(bracket))?;
        let b2 = b1.saturating_add(1).saturating_add(rel_b2);
        let mate_str = alt.get(b1.saturating_add(1)..b2)?;
        let (mate_contig, mate_pos_str) = mate_str.rsplit_once(':')?;
        let mate_pos_1based: usize = mate_pos_str.parse().ok()?;
        if mate_pos_1based == 0 {
            return None;
        }
        let mate_acc = resolve_mate_acc(mate_contig)?;
        let local_pos_0 = usize::try_from(local_pos_0based).ok()?;
        let local_pos_1 = local_pos_0.checked_add(1)?;
        let prefix = alt.get(..b1)?;
        let suffix = alt.get(b2.saturating_add(1)..)?;
        if !prefix.is_empty() && !suffix.is_empty() {
            return None;
        }
        let loc = |acc: String, start, end| VrsTerminalLocation {
            accession: acc,
            start,
            end,
        };
        let mate_loc = |acc: String| {
            if bracket == b'[' {
                loc(acc, Some(mate_pos_1based.saturating_sub(1)), None)
            } else {
                loc(acc, None, Some(mate_pos_1based))
            }
        };
        let ref_len = ref_bases.len().max(1);
        let (mut adjoined_sequences, raw_linker) = if !prefix.is_empty() {
            // `t[mate[` or `t]mate]`: local ends at `local_pos_1`, joined to mate.
            let local = loc(local_acc.to_owned(), None, Some(local_pos_1));
            let linker = prefix.as_bytes().get(ref_len..).unwrap_or_default();
            ([local, mate_loc(mate_acc)], linker)
        } else if !suffix.is_empty() {
            // `]mate]t` or `[mate[t`: mate joined to local starting at `local_pos_0`.
            let local = loc(local_acc.to_owned(), Some(local_pos_0), None);
            let linker_len = suffix.len().saturating_sub(ref_len);
            let linker = suffix.as_bytes().get(..linker_len).unwrap_or_default();
            ([mate_loc(mate_acc), local], linker)
        } else {
            return None;
        };
        let mut linker = (!raw_linker.is_empty()).then(|| raw_linker.to_ascii_uppercase());
        // Canonicalize symmetric inversion junctions (`t]p]` = [end,end], `[p[t` = [start,start])
        // by digest order and reverse-complement the linker when swapping so reciprocal mates
        // produce identical `ga4gh:AJ.*` identifiers.
        if adjoined_sequences[0].start.is_some() == adjoined_sequences[1].start.is_some()
            && adjoined_sequences[0].digest() > adjoined_sequences[1].digest()
        {
            adjoined_sequences.swap(0, 1);
            if let Some(seq) = &mut linker {
                *seq = revcomp_ascii(seq);
            }
        }
        Some(Self {
            adjoined_sequences,
            linker,
        })
    }

    /// Computes the GA4GH VRS 2.0 `Adjacency` identifier (`ga4gh:AJ.<sha512t24u>`).
    #[must_use]
    pub fn identifier(&self) -> String {
        let [d0, d1] = [
            self.adjoined_sequences[0].digest(),
            self.adjoined_sequences[1].digest(),
        ];
        let canonical = match &self.linker {
            Some(seq) if !seq.is_empty() => format!(
                r#"{{"adjoinedSequences":["{d0}","{d1}"],"linker":{{"sequence":"{}","type":"LiteralSequenceExpression"}},"type":"Adjacency"}}"#,
                String::from_utf8_lossy(seq)
            ),
            _ => format!(r#"{{"adjoinedSequences":["{d0}","{d1}"],"type":"Adjacency"}}"#),
        };
        format!("ga4gh:AJ.{}", sha512t24u_b64url(canonical.as_bytes()))
    }

    /// Builds a structured GA4GH VRS 2.0 `Adjacency` JSON object.
    #[must_use]
    pub fn to_vrs2_json(&self) -> serde_json::Value {
        let mut obj = serde_json::Map::from_iter([
            ("id".to_owned(), self.identifier().into()),
            ("type".to_owned(), "Adjacency".into()),
            (
                "adjoinedSequences".to_owned(),
                serde_json::json!([
                    self.adjoined_sequences[0].to_vrs2_json(),
                    self.adjoined_sequences[1].to_vrs2_json(),
                ]),
            ),
        ]);
        if let Some(seq) = &self.linker
            && !seq.is_empty()
        {
            obj.insert(
                "linker".to_owned(),
                serde_json::json!({
                    "type": "LiteralSequenceExpression",
                    "sequence": String::from_utf8_lossy(seq),
                }),
            );
        }
        serde_json::Value::Object(obj)
    }
}

fn revcomp_ascii(seq: &[u8]) -> Vec<u8> {
    let comp = |&b: &u8| match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        x => x,
    };
    seq.iter().rev().map(comp).collect()
}

/// Returns `true` iff `descriptor` names a `GRCh38` human assembly (`GRCh38`, `GRCh38.p14`,
/// `hg38`, `hg38.p13`, `hs38`, `hs38DH`, etc.), matching [`crate::ParIntervals::of_assembly`].
#[must_use]
pub fn is_grch38_assembly(descriptor: &str) -> bool {
    let name = descriptor.trim().to_ascii_lowercase();
    ["grch38", "hg38", "hs38"].iter().any(|known| {
        name.strip_prefix(known)
            .is_some_and(|rest| !rest.starts_with(|c: char| c.is_ascii_digit()))
    })
}

/// Returns the official GA4GH Refget `SQ.*` accession for a `GRCh38` primary assembly contig
/// (verified against NCBI `RefSeq` `NC_*` GA4GH `SeqCol` `41Q6kDYWPOs4h-tpnmW0xyNosJFgX8tH`).
///
/// Accepts both UCSC (`chr1`..`chr22`, `chrX`, `chrY`, `chrM`) and Ensembl (`1`..`22`, `X`, `Y`,
/// `M`, `MT`) primary contig names. Returns `None` for non-GRCh38 or unmapped contigs.
#[must_use]
pub fn grch38_refget_accession(contig_name: &str) -> Option<&'static str> {
    match contig_name {
        "chr1" | "1" => Some("SQ.Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO"),
        "chr2" | "2" => Some("SQ.pnAqCRBrTsUoBghSD1yp_jXWSmlbdh4g"),
        "chr3" | "3" => Some("SQ.Zu7h9AggXxhTaGVsy7h_EZSChSZGcmgX"),
        "chr4" | "4" => Some("SQ.HxuclGHh0XCDuF8x6yQrpHUBL7ZntAHc"),
        "chr5" | "5" => Some("SQ.aUiQCzCPZ2d0csHbMSbh2NzInhonSXwI"),
        "chr6" | "6" => Some("SQ.0iKlIQk2oZLoeOG9P1riRU6hvL5Ux8TV"),
        "chr7" | "7" => Some("SQ.F-LrLMe1SRpfUZHkQmvkVKFEGaoDeHul"),
        "chr8" | "8" => Some("SQ.209Z7zJ-mFypBEWLk4rNC6S_OxY5p7bs"),
        "chr9" | "9" => Some("SQ.KEO-4XBcm1cxeo_DIQ8_ofqGUkp4iZhI"),
        "chr10" | "10" => Some("SQ.ss8r_wB0-b9r44TQTMmVTI92884QvBiB"),
        "chr11" | "11" => Some("SQ.2NkFm8HK88MqeNkCgj78KidCAXgnsfV1"),
        "chr12" | "12" => Some("SQ.6wlJpONE3oNb4D69ULmEXhqyDZ4vwNfl"),
        "chr13" | "13" => Some("SQ._0wi-qoDrvram155UmcSC-zA5ZK4fpLT"),
        "chr14" | "14" => Some("SQ.eK4D2MosgK_ivBkgi6FVPg5UXs1bYESm"),
        "chr15" | "15" => Some("SQ.AsXvWL1-2i5U_buw6_niVIxD6zTbAuS6"),
        "chr16" | "16" => Some("SQ.yC_0RBj3fgBlvgyAuycbzdubtLxq-rE0"),
        "chr17" | "17" => Some("SQ.dLZ15tNO1Ur0IcGjwc3Sdi_0A6Yf4zm7"),
        "chr18" | "18" => Some("SQ.vWwFhJ5lQDMhh-czg06YtlWqu0lvFAZV"),
        "chr19" | "19" => Some("SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl"),
        "chr20" | "20" => Some("SQ.-A1QmD_MatoqxvgVxBLZTONHz9-c7nQo"),
        "chr21" | "21" => Some("SQ.5ZUqxCmDDgN4xTRbaSjN8LwgZironmB8"),
        "chr22" | "22" => Some("SQ.7B7SHsmchAR0dFcDCuSFjJAo7tX87krQ"),
        "chrX" | "X" => Some("SQ.w0WZEvgJF0zf_P4yyTzjjv9oW1z61HHP"),
        "chrY" | "Y" => Some("SQ.8_liLu1aycC0tPQPFmUaGXJLDs5SbPZ5"),
        "chrM" | "M" | "MT" => Some("SQ.k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct"),
        _ => None,
    }
}

/// Builds a VRS 2.0 `Allele` directly from linear coordinates `(pos_0based, ref_bases, alt_bases)`
/// ONLY for non-indel substitutions (SNVs/MNVs where both trimmed alleles are non-empty).
///
/// Returns `None` for insertions and deletions when no reference FASTA sequence is supplied,
/// because GA4GH VRS 2.0 VOCA/repeat justification requires the full flanking reference sequence.
/// Callers with a reference FASTA should use [`VrsAllele::new`] directly.
#[must_use]
pub fn vrs2_substitution_from_linear(
    pos_0based: u32,
    ref_bases: &[u8],
    alt_bases: &[u8],
) -> Option<VrsAllele> {
    let start = usize::try_from(pos_0based).ok()?;
    let prefix = common(ref_bases.iter().copied(), alt_bases.iter().copied());
    let r = ref_bases.get(prefix..).unwrap_or_default();
    let a = alt_bases.get(prefix..).unwrap_or_default();
    let suffix = common(r.iter().rev().copied(), a.iter().rev().copied());
    let r = r.get(..r.len().saturating_sub(suffix)).unwrap_or_default();
    let a = a.get(..a.len().saturating_sub(suffix)).unwrap_or_default();
    if r.is_empty() || a.is_empty() {
        return None;
    }
    let norm_start = start.saturating_add(prefix);
    let norm_end = norm_start.saturating_add(r.len());
    Some(VrsAllele {
        start: norm_start,
        end: norm_end,
        state: VrsState::Literal(a.to_ascii_uppercase()),
    })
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
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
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

    #[test]
    fn grch38_refget_and_linear_substitution_only() {
        assert!(is_grch38_assembly("GRCh38"));
        assert!(is_grch38_assembly("GRCh38.p14"));
        assert!(is_grch38_assembly("hg38.p13"));
        assert!(is_grch38_assembly("hs38DH"));
        assert!(!is_grch38_assembly("GRCh37"));
        assert!(!is_grch38_assembly("hg380"));
        assert!(!is_grch38_assembly("T2T-CHM13v2.0"));

        assert_eq!(
            grch38_refget_accession("chr19"),
            Some("SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl")
        );
        assert_eq!(
            grch38_refget_accession("chr7"),
            Some("SQ.F-LrLMe1SRpfUZHkQmvkVKFEGaoDeHul")
        );
        assert_eq!(
            grch38_refget_accession("1"),
            Some("SQ.Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO")
        );
        assert_eq!(
            grch38_refget_accession("MT"),
            Some("SQ.k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct")
        );
        assert_eq!(grch38_refget_accession("chrUn_gl000220"), None);

        // Substitution (SNV) matches the VRS 2.0 spec identifier for chr19:44908822C>T.
        let snv = vrs2_substitution_from_linear(44_908_821, b"C", b"T").unwrap();
        assert_eq!(
            snv.identifier(grch38_refget_accession("chr19").unwrap()),
            "ga4gh:VA.0AePZIWZUNsUlQTamyLrjm2HWUw2opLt"
        );
        // Indels return None without reference FASTA (must never emit unjustified VRS IDs).
        assert!(vrs2_substitution_from_linear(100, b"A", b"AT").is_none());
        assert!(vrs2_substitution_from_linear(100, b"ATG", b"A").is_none());
    }

    #[test]
    fn precise_symbolic_deletion_matches_explicit_vrs_allele() {
        let seq = b"GGCACACATTT";
        // Explicit deletion at pos 3 (0-based): REF="ACA", ALT="A" (span=3)
        let explicit = VrsAllele::new(seq, 3, b"ACA", b"A").unwrap();
        let symbolic = VrsAllele::from_precise_deletion(seq, 3, b"A", 3).unwrap();
        let acc = refget_accession(seq);
        assert_eq!(symbolic, explicit);
        assert_eq!(symbolic.identifier(&acc), explicit.identifier(&acc));
        // Non-repeat deletion: pos 0 REF="G", span=4 ("GGCA" -> "G")
        let explicit2 = VrsAllele::new(seq, 0, b"GGCA", b"G").unwrap();
        let symbolic2 = VrsAllele::from_precise_deletion(seq, 0, b"G", 4).unwrap();
        assert_eq!(symbolic2.identifier(&acc), explicit2.identifier(&acc));
        // Mismatched anchor or span <= 1 returns None.
        assert!(VrsAllele::from_precise_deletion(seq, 3, b"T", 3).is_none());
        assert!(VrsAllele::from_precise_deletion(seq, 3, b"A", 1).is_none());
    }

    #[test]
    fn bnd_adjacency_digests_and_reciprocal_mates_match_vrs2() {
        let acc1 = "SQ.F-LrLMe1SRpfUZHkQmvkVKFEGaoDeHul"; // chr7
        let acc2 = "SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl"; // chr19
        let resolve = |c: &str| match c {
            "chr7" => Some(acc1.to_owned()),
            "chr19" => Some(acc2.to_owned()),
            _ => None,
        };
        // Mate 1 on chr7:100 (0-based 99): G[chr19:200[
        let adj1 = VrsAdjacency::from_vcf_bnd(acc1, 99, b"G", b"G[chr19:200[", resolve).unwrap();
        // Reciprocal mate 2 on chr19:200 (0-based 199): ]chr7:100]C
        let adj2 = VrsAdjacency::from_vcf_bnd(acc2, 199, b"C", b"]chr7:100]C", resolve).unwrap();
        assert_eq!(adj1, adj2);
        assert_eq!(adj1.identifier(), adj2.identifier());
        assert!(adj1.identifier().starts_with("ga4gh:AJ."));
        // Check canonical VRS 2.0 SHA-512/24u digest against manual serialization (with & without linker).
        let d0 = sha512t24u_b64url(format!(r#"{{"end":100,"sequenceReference":{{"refgetAccession":"{acc1}","type":"SequenceReference"}},"type":"SequenceLocation"}}"#).as_bytes());
        let d1 = sha512t24u_b64url(format!(r#"{{"sequenceReference":{{"refgetAccession":"{acc2}","type":"SequenceReference"}},"start":199,"type":"SequenceLocation"}}"#).as_bytes());
        let exp_aj = format!(
            "ga4gh:AJ.{}",
            sha512t24u_b64url(
                format!(r#"{{"adjoinedSequences":["{d0}","{d1}"],"type":"Adjacency"}}"#).as_bytes()
            )
        );
        assert_eq!(adj1.identifier(), exp_aj);
        let with_linker =
            VrsAdjacency::from_vcf_bnd(acc1, 99, b"G", b"GACT[chr19:200[", resolve).unwrap();
        assert_eq!(with_linker.linker.as_deref(), Some(b"ACT".as_slice()));
        let exp_lnk = format!("ga4gh:AJ.{}", sha512t24u_b64url(format!(r#"{{"adjoinedSequences":["{d0}","{d1}"],"linker":{{"sequence":"ACT","type":"LiteralSequenceExpression"}},"type":"Adjacency"}}"#).as_bytes()));
        assert_eq!(with_linker.identifier(), exp_lnk);
        let j = with_linker.to_vrs2_json();
        assert_eq!(
            (&j["id"], &j["type"], &j["linker"]["sequence"]),
            (
                &serde_json::json!(exp_lnk),
                &serde_json::json!("Adjacency"),
                &serde_json::json!("ACT")
            )
        );
        // Inversion BND reciprocal pairs (`t]p]` and `[p[t`) canonicalize order + revcomp linker.
        let inv_ee1 =
            VrsAdjacency::from_vcf_bnd(acc1, 99, b"G", b"GACT]chr7:500]", resolve).unwrap();
        let inv_ee2 =
            VrsAdjacency::from_vcf_bnd(acc1, 499, b"C", b"CAGT]chr7:100]", resolve).unwrap();
        assert_eq!(
            (&inv_ee1, inv_ee1.identifier()),
            (&inv_ee2, inv_ee2.identifier())
        );
        let inv_ss1 =
            VrsAdjacency::from_vcf_bnd(acc1, 99, b"G", b"[chr7:500[ACTG", resolve).unwrap();
        let inv_ss2 =
            VrsAdjacency::from_vcf_bnd(acc1, 499, b"C", b"[chr7:100[AGTC", resolve).unwrap();
        assert_eq!(
            (&inv_ss1, inv_ss1.identifier()),
            (&inv_ss2, inv_ss2.identifier())
        );
    }
}
