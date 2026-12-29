//! Tan et al. (2015) Algorithm 1 FASTA-backed indel left-alignment & parsimony normalization (#34).
//!
//! Works directly with [`crate::vcf_ingest::ReferenceGenome`] (preserving #60's 2 MiB shared
//! `SharedContigCache`) and also exposes a standalone pure function [`normalize_indel_with_ref`]
//! for direct verification against `bcftools norm -f` and `AlleleUid` convergence tests.

use warptile_core::CoreError;

use super::reference::{MAX_SHIFT, ReferenceGenome};

/// Parsimonious, left-aligned variant representation produced by Tan et al. (2015) Algorithm 1.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NormalizedVariant {
    /// 0-based genomic start coordinate.
    pub pos_0based: u32,
    /// Uppercase parsimonious `REF` bases.
    pub ref_bases: Vec<u8>,
    /// Uppercase parsimonious `ALT` bases (one per input `ALT`, in order).
    pub alt_bases: Vec<Vec<u8>>,
    /// Number of bases shifted left from the input `POS`.
    pub shifted_left: u32,
}

/// Normalizes a VCF variant `(pos_0based, ref_bases, alt_bases)` against a reference slice
/// `ref_window` starting at `window_start_0based` using Tan et al. (2015) Algorithm 1:
///
/// 1. While all alleles end with the same base:
///    - If any allele has length 1 and `pos > 0` (and within `MAX_SHIFT` & `ref_window`), prepend
///      the preceding reference base to every allele and decrement `pos`.
///    - Truncate the rightmost base of every allele (while all alleles have length `>= 2`).
/// 2. While all alleles start with the same base AND every allele has length `>= 2`:
///    - Strip the leftmost base of every allele and increment `pos`.
///
/// Symbolic alleles (`<DEL>`, `*`, `<NON_REF>`, breakends) are returned unchanged.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `ref_bases` is empty or disagrees with `ref_window`.
pub fn normalize_indel_with_ref(
    pos_0based: u32,
    ref_bases: &[u8],
    alt_bases: &[&[u8]],
    window_start_0based: u32,
    ref_window: &[u8],
) -> Result<NormalizedVariant, CoreError> {
    if ref_bases.is_empty() || alt_bases.is_empty() {
        return Err(CoreError::Codec(
            "normalize_indel_with_ref requires non-empty REF and ALT".to_owned(),
        ));
    }
    let ref_upper: Vec<u8> = ref_bases.iter().map(u8::to_ascii_uppercase).collect();
    let alts_upper: Vec<Vec<u8>> = alt_bases
        .iter()
        .map(|a| a.iter().map(u8::to_ascii_uppercase).collect())
        .collect();

    let is_seq = |b: &[u8]| !b.is_empty() && b.iter().all(u8::is_ascii_alphabetic);
    if !is_seq(&ref_upper) || !alts_upper.iter().all(|a| is_seq(a)) {
        return Ok(NormalizedVariant {
            pos_0based,
            ref_bases: ref_upper,
            alt_bases: alts_upper,
            shifted_left: 0,
        });
    }

    let rel_start = pos_0based
        .checked_sub(window_start_0based)
        .and_then(|d| usize::try_from(d).ok())
        .ok_or_else(|| {
            CoreError::Codec("variant position precedes reference window start".to_owned())
        })?;
    let rel_end = rel_start.saturating_add(ref_upper.len());
    let expected_ref = ref_window.get(rel_start..rel_end).ok_or_else(|| {
        CoreError::Codec("variant REF extends past reference window end".to_owned())
    })?;
    if !ref_upper
        .iter()
        .zip(expected_ref)
        .all(|(a, b)| *a == b.to_ascii_uppercase())
    {
        return Err(CoreError::Codec(format!(
            "REF '{}' does not match reference window at 1-based pos {}",
            String::from_utf8_lossy(&ref_upper),
            pos_0based.saturating_add(1)
        )));
    }

    let mut alleles: Vec<Vec<u8>> = Vec::with_capacity(alts_upper.len().saturating_add(1));
    alleles.push(ref_upper);
    alleles.extend(alts_upper);
    let pos = trim_and_left_shift(&mut alleles, pos_0based, window_start_0based, ref_window);
    let shifted_left = pos_0based.saturating_sub(pos);
    let mut iter = alleles.into_iter();
    let norm_ref = iter.next().unwrap_or_default();
    let norm_alts: Vec<Vec<u8>> = iter.collect();
    Ok(NormalizedVariant {
        pos_0based: pos,
        ref_bases: norm_ref,
        alt_bases: norm_alts,
        shifted_left,
    })
}

fn trim_and_left_shift(
    alleles: &mut [Vec<u8>],
    pos_0based: u32,
    window_start_0based: u32,
    ref_window: &[u8],
) -> u32 {
    let mut pos = pos_0based;
    let mut shifts = 0_usize;

    // Step 1: Right-trim and left-extend while all alleles share the same rightmost base.
    loop {
        let same_last = alleles
            .first()
            .and_then(|a| a.last().copied())
            .filter(|last| alleles.iter().all(|a| a.last().copied() == Some(*last)));
        if same_last.is_none() {
            break;
        }
        if alleles.iter().any(|a| a.len() <= 1) {
            let Some(prev_pos) = pos.checked_sub(1) else {
                break;
            };
            if shifts >= MAX_SHIFT {
                break;
            }
            let Some(prev_idx) = prev_pos
                .checked_sub(window_start_0based)
                .and_then(|d| usize::try_from(d).ok())
            else {
                break;
            };
            let Some(&raw_base) = ref_window.get(prev_idx) else {
                break;
            };
            let prev_base = raw_base.to_ascii_uppercase();
            if !b"ACGT".contains(&prev_base) {
                break;
            }
            for allele in alleles.iter_mut() {
                allele.insert(0, prev_base);
            }
            pos = prev_pos;
            shifts = shifts.saturating_add(1);
        }
        for allele in alleles.iter_mut() {
            allele.pop();
        }
    }

    // Step 2: Left-trim redundant shared prefix while every allele keeps length >= 2.
    while alleles.iter().all(|a| a.len() >= 2)
        && alleles
            .first()
            .and_then(|a| a.first().copied())
            .is_some_and(|first| alleles.iter().all(|a| a.first().copied() == Some(first)))
    {
        for allele in alleles.iter_mut() {
            allele.remove(0);
        }
        pos = pos.saturating_add(1);
    }
    pos
}

/// Normalizes a single variant directly against a [`ReferenceGenome`] using its shared 2 MiB
/// block cache (#60).
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on missing contig, REF mismatch, or I/O.
pub fn normalize_variant_on_genome(
    genome: &ReferenceGenome,
    contig: &str,
    pos_0based: u32,
    ref_bases: &[u8],
    alt_bases: &[&[u8]],
) -> Result<NormalizedVariant, CoreError> {
    let pos_usize = usize::try_from(pos_0based).unwrap_or(usize::MAX);
    let start = pos_usize.saturating_sub(MAX_SHIFT.saturating_add(1));
    let end = pos_usize.saturating_add(ref_bases.len());
    let mut reader = genome.reader();
    let view = reader.bases_view(contig, start, end)?;
    let win_start = u32::try_from(view.start_pos()).unwrap_or(0);
    normalize_indel_with_ref(pos_0based, ref_bases, alt_bases, win_start, view.bases())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn tan2015_left_aligns_homopolymer_tandem_repeat_and_padded_indels() {
        // Genome: 0-based "GGCACACATTTTTTTG"
        let seq = b"GGCACACATTTTTTTG";
        // Right-shifted CA deletion at 1-based pos 6 (0-based 5): ACA -> A
        let norm = normalize_indel_with_ref(5, b"ACA", &[b"A"], 0, seq).unwrap();
        assert_eq!(norm.pos_0based, 1);
        assert_eq!(norm.ref_bases, b"GCA");
        assert_eq!(norm.alt_bases, vec![b"G".to_vec()]);

        // Padded right-shifted deletion at 1-based pos 5 (0-based 4): CACAT -> CAT
        let norm2 = normalize_indel_with_ref(4, b"CACAT", &[b"CAT"], 0, seq).unwrap();
        assert_eq!(norm2.pos_0based, 1);
        assert_eq!(norm2.ref_bases, b"GCA");
        assert_eq!(norm2.alt_bases, vec![b"G".to_vec()]);

        // Already-parsimonious SNV with redundant context: pos 1-based 10 (0-based 9): TTT -> TGT
        let norm3 = normalize_indel_with_ref(9, b"TTT", &[b"TGT"], 0, seq).unwrap();
        assert_eq!(norm3.pos_0based, 10);
        assert_eq!(norm3.ref_bases, b"T");
        assert_eq!(norm3.alt_bases, vec![b"G".to_vec()]);
    }
}
