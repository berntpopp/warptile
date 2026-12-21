//! `PAF`/`GAF` alignment records with `cg:Z:` extended CIGAR strings.

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

/// One extended CIGAR operation from a `cg:Z:` tag.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum CigarOp {
    /// `M`: alignment match (sequence match or mismatch, resolved against the reference).
    Match(u32),
    /// `=`: sequence match.
    SeqMatch(u32),
    /// `X`: sequence mismatch.
    Mismatch(u32),
    /// `I`: insertion to the reference (consumes query only).
    Ins(u32),
    /// `D`: deletion from the reference (consumes target only).
    Del(u32),
    /// `S`: soft clip (consumes query only; unaligned bases retained in the query slice).
    SoftClip(u32),
    /// `H`: hard clip (consumes neither query nor target; clipped before stored sequence).
    HardClip(u32),
}

impl CigarOp {
    /// Returns the operation length.
    #[must_use]
    pub const fn len(self) -> u32 {
        match self {
            Self::Match(n)
            | Self::SeqMatch(n)
            | Self::Mismatch(n)
            | Self::Ins(n)
            | Self::Del(n)
            | Self::SoftClip(n)
            | Self::HardClip(n) => n,
        }
    }

    /// Returns `true` for zero-length operations.
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.len() == 0
    }

    /// Number of query bases consumed (`S` advances query; `H` and `D` consume 0).
    #[must_use]
    pub const fn query_len(self) -> u32 {
        match self {
            Self::Match(n)
            | Self::SeqMatch(n)
            | Self::Mismatch(n)
            | Self::Ins(n)
            | Self::SoftClip(n) => n,
            Self::Del(_) | Self::HardClip(_) => 0,
        }
    }

    /// Number of target (reference) bases consumed (`I`, `S`, and `H` consume 0).
    #[must_use]
    pub const fn target_len(self) -> u32 {
        match self {
            Self::Match(n) | Self::SeqMatch(n) | Self::Mismatch(n) | Self::Del(n) => n,
            Self::Ins(_) | Self::SoftClip(_) | Self::HardClip(_) => 0,
        }
    }
}

/// Parses a `cg:Z:` extended CIGAR (the `cg:Z:` prefix is optional).
///
/// # Errors
/// Returns [`CoreError::Codec`] for unsupported operations, missing lengths, zero-length
/// operations, or overflowing lengths.
pub fn parse_cg_cigar(text: &str) -> Result<Vec<CigarOp>, CoreError> {
    let body = text.strip_prefix("cg:Z:").unwrap_or(text);
    let mut ops = Vec::new();
    let mut len: u32 = 0;
    let mut have_digits = false;
    for ch in body.chars() {
        if let Some(digit) = ch.to_digit(10) {
            len = len
                .checked_mul(10)
                .and_then(|v| v.checked_add(digit))
                .ok_or_else(|| CoreError::Codec("CIGAR length overflow".to_owned()))?;
            have_digits = true;
            continue;
        }
        if !have_digits || len == 0 {
            return Err(CoreError::Codec(format!(
                "CIGAR op {ch:?} lacks a positive length"
            )));
        }
        ops.push(match ch {
            'M' => CigarOp::Match(len),
            '=' => CigarOp::SeqMatch(len),
            'X' => CigarOp::Mismatch(len),
            'I' => CigarOp::Ins(len),
            'D' => CigarOp::Del(len),
            'S' => CigarOp::SoftClip(len),
            'H' => CigarOp::HardClip(len),
            other => return Err(CoreError::Codec(format!("unsupported CIGAR op {other:?}"))),
        });
        len = 0;
        have_digits = false;
    }
    if have_digits {
        return Err(CoreError::Codec(
            "CIGAR ends with a dangling length".to_owned(),
        ));
    }
    Ok(ops)
}

/// Source format of an alignment record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum AlignmentFormat {
    /// Pairwise mApping Format (linear target).
    Paf,
    /// Graph Alignment Format restricted to a single linear reference segment path.
    Gaf,
}

/// One assembly-contig-to-reference alignment.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AssemblyAlignment {
    /// Source format.
    pub format: AlignmentFormat,
    /// Assembly (query) contig name.
    pub query_name: String,
    /// 0-based inclusive query start.
    pub query_start: u32,
    /// 0-based exclusive query end.
    pub query_end: u32,
    /// `true` if the query aligns on the reverse strand.
    pub reverse: bool,
    /// Reference (target) contig name.
    pub target_name: String,
    /// 0-based inclusive target start.
    pub target_start: u32,
    /// 0-based exclusive target end.
    pub target_end: u32,
    /// Extended CIGAR operations (query oriented to the target forward strand).
    pub cigar: Vec<CigarOp>,
}

impl AssemblyAlignment {
    /// Verifies that CIGAR query/target spans match the declared coordinates.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] or [`CoreError::Codec`] on inconsistencies.
    pub fn validate(&self) -> Result<(), CoreError> {
        if self.query_start > self.query_end {
            return Err(CoreError::InvalidInterval {
                start: self.query_start,
                end: self.query_end,
            });
        }
        if self.target_start > self.target_end {
            return Err(CoreError::InvalidInterval {
                start: self.target_start,
                end: self.target_end,
            });
        }
        let (mut q, mut t) = (0_u64, 0_u64);
        for op in &self.cigar {
            q += u64::from(op.query_len());
            t += u64::from(op.target_len());
        }
        let q_span = u64::from(self.query_end - self.query_start);
        let t_span = u64::from(self.target_end - self.target_start);
        if q != q_span || t != t_span {
            return Err(CoreError::Codec(format!(
                "CIGAR spans query {q}/target {t} but record declares {q_span}/{t_span}"
            )));
        }
        Ok(())
    }
}

fn column<'a>(cols: &[&'a str], idx: usize, name: &str) -> Result<&'a str, CoreError> {
    cols.get(idx)
        .copied()
        .ok_or_else(|| CoreError::Codec(format!("alignment line lacks column {name}")))
}

fn column_u32(cols: &[&str], idx: usize, name: &str) -> Result<u32, CoreError> {
    column(cols, idx, name)?
        .parse::<u32>()
        .map_err(|e| CoreError::Codec(format!("invalid {name}: {e}")))
}

/// Resolves a `GAF` path column to `(target_name, path_reverse)` for single-segment paths.
fn gaf_target(path: &str) -> Result<(String, bool), CoreError> {
    let (rev, name) = match path.as_bytes().first() {
        Some(b'>') => (false, path.get(1..).unwrap_or_default()),
        Some(b'<') => (true, path.get(1..).unwrap_or_default()),
        _ => (false, path),
    };
    if name.is_empty() || name.contains(['>', '<']) {
        return Err(CoreError::Codec(format!(
            "GAF path {path:?} is not a single linear reference segment"
        )));
    }
    Ok((name.to_owned(), rev))
}

/// Parses one tab-separated `PAF` or `GAF` line carrying a `cg:Z:` tag.
///
/// # Errors
/// Returns [`CoreError::Codec`] for missing columns, a missing `cg:Z:` tag, or malformed values.
pub fn parse_alignment_line(
    line: &str,
    format: AlignmentFormat,
) -> Result<AssemblyAlignment, CoreError> {
    let cols: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
    let strand = column(&cols, 4, "strand")?;
    let mut reverse = match strand {
        "+" => false,
        "-" => true,
        other => return Err(CoreError::Codec(format!("invalid strand {other:?}"))),
    };
    let target_col = column(&cols, 5, "target")?;
    let target_len = column_u32(&cols, 6, "target length")?;
    let mut target_start = column_u32(&cols, 7, "target start")?;
    let mut target_end = column_u32(&cols, 8, "target end")?;
    let cigar_tag = cols
        .iter()
        .skip(12)
        .find(|c| c.starts_with("cg:Z:"))
        .ok_or_else(|| CoreError::Codec("alignment line lacks cg:Z: tag".to_owned()))?;
    let mut cigar = parse_cg_cigar(cigar_tag)?;
    let target_name = match format {
        AlignmentFormat::Paf => target_col.to_owned(),
        AlignmentFormat::Gaf => {
            let (name, path_rev) = gaf_target(target_col)?;
            if path_rev {
                if target_end > target_len || target_start > target_end {
                    return Err(CoreError::InvalidInterval {
                        start: target_start,
                        end: target_end,
                    });
                }
                let fwd_start = target_len - target_end;
                let fwd_end = target_len - target_start;
                target_start = fwd_start;
                target_end = fwd_end;
                reverse = !reverse;
                cigar.reverse();
            }
            name
        }
    };
    let aln = AssemblyAlignment {
        format,
        query_name: column(&cols, 0, "query name")?.to_owned(),
        query_start: column_u32(&cols, 2, "query start")?,
        query_end: column_u32(&cols, 3, "query end")?,
        reverse,
        target_name,
        target_start,
        target_end,
        cigar,
    };
    aln.validate()?;
    Ok(aln)
}

#[cfg(test)]
mod tests {
    use super::{CigarOp, parse_cg_cigar};

    #[test]
    fn parses_extended_cigar() {
        let ops = parse_cg_cigar("cg:Z:5H3S10=1X2I3D4M2S6H").unwrap_or_default();
        assert_eq!(
            ops,
            vec![
                CigarOp::HardClip(5),
                CigarOp::SoftClip(3),
                CigarOp::SeqMatch(10),
                CigarOp::Mismatch(1),
                CigarOp::Ins(2),
                CigarOp::Del(3),
                CigarOp::Match(4),
                CigarOp::SoftClip(2),
                CigarOp::HardClip(6),
            ]
        );
        assert_eq!(CigarOp::SoftClip(3).query_len(), 3);
        assert_eq!(CigarOp::SoftClip(3).target_len(), 0);
        assert_eq!(CigarOp::HardClip(5).query_len(), 0);
        assert_eq!(CigarOp::HardClip(5).target_len(), 0);
        assert!(parse_cg_cigar("5Z").is_err());
        assert!(parse_cg_cigar("5").is_err());
    }
}
