//! Tan et al. (2015) Algorithm 1 FASTA-backed indel left-alignment & parsimony normalization (#34).
//!
//! Works directly with [`crate::vcf_ingest::ReferenceGenome`] (preserving #60's 2 MiB shared
//! `SharedContigCache`), shares IUPAC rules with `vcf_ingest/align.rs`, returns monomorphic
//! `REF == ALT` sites unchanged without shifting, and signals `MAX_SHIFT` overflow explicitly as
//! an error.

use warptile_core::CoreError;

use super::reference::{MAX_SHIFT, ReferenceGenome, plain, ref_base_agrees};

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
/// `ref_window` starting at `window_start_0based` using Tan et al. (2015) Algorithm 1.
///
/// - Symbolic alleles (`<DEL>`, `*`, `<NON_REF>`, breakends) and monomorphic sites where every
///   `ALT == REF` are returned unchanged (`shifted_left == 0`).
/// - Reference validation uses the same IUPAC ambiguity rules as `vcf_ingest::reference::Site::check`.
/// - Returns [`CoreError::Codec`] if shifting would exceed `MAX_SHIFT` instead of returning a
///   silently truncated partial shift.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `ref_bases`/`alt_bases` are empty, `REF` disagrees with
/// `ref_window`, or left-alignment exceeds `MAX_SHIFT`.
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
        .all(|(&given, &genome)| ref_base_agrees(given, genome))
    {
        return Err(CoreError::Codec(format!(
            "REF '{}' does not match reference window at 1-based pos {}",
            String::from_utf8_lossy(&ref_upper),
            pos_0based.saturating_add(1)
        )));
    }

    // Monomorphic / REF==ALT records have no indel to left-align; never walk left across the contig.
    if alts_upper.iter().all(|alt| alt == &ref_upper) {
        return Ok(NormalizedVariant {
            pos_0based,
            ref_bases: ref_upper,
            alt_bases: alts_upper,
            shifted_left: 0,
        });
    }

    let mut alleles: Vec<Vec<u8>> = Vec::with_capacity(alts_upper.len().saturating_add(1));
    alleles.push(ref_upper);
    alleles.extend(alts_upper);
    let pos = trim_and_left_shift(&mut alleles, pos_0based, window_start_0based, ref_window)?;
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
) -> Result<u32, CoreError> {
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
                return Err(CoreError::Codec(format!(
                    "indel normalization exceeded MAX_SHIFT ({MAX_SHIFT}) at 1-based pos {}",
                    pos_0based.saturating_add(1)
                )));
            }
            let Some(prev_idx) = prev_pos
                .checked_sub(window_start_0based)
                .and_then(|d| usize::try_from(d).ok())
            else {
                return Err(CoreError::Codec(format!(
                    "indel normalization reached reference window start before converging at 1-based pos {}",
                    pos_0based.saturating_add(1)
                )));
            };
            let Some(&raw_base) = ref_window.get(prev_idx) else {
                break;
            };
            let prev_base = plain(raw_base.to_ascii_uppercase());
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
    Ok(pos)
}

/// Normalizes a single variant directly against a [`ReferenceGenome`] using its shared 2 MiB
/// block cache (#60).
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on missing contig, REF mismatch,
/// `MAX_SHIFT` overflow, or I/O.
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
        let seq = b"GGCACACATTTTTTTG";
        let norm = normalize_indel_with_ref(5, b"ACA", &[b"A"], 0, seq).unwrap();
        assert_eq!(norm.pos_0based, 1);
        assert_eq!(norm.ref_bases, b"GCA");
        assert_eq!(norm.alt_bases, vec![b"G".to_vec()]);

        let norm2 = normalize_indel_with_ref(4, b"CACAT", &[b"CAT"], 0, seq).unwrap();
        assert_eq!(norm2.pos_0based, 1);
        assert_eq!(norm2.ref_bases, b"GCA");
        assert_eq!(norm2.alt_bases, vec![b"G".to_vec()]);

        let norm3 = normalize_indel_with_ref(9, b"TTT", &[b"TGT"], 0, seq).unwrap();
        assert_eq!(norm3.pos_0based, 10);
        assert_eq!(norm3.ref_bases, b"T");
        assert_eq!(norm3.alt_bases, vec![b"G".to_vec()]);
    }

    #[test]
    fn ref_eq_alt_stays_unchanged_and_max_shift_errors() {
        let seq = vec![b'A'; MAX_SHIFT + 64];
        // Monomorphic REF == ALT must NOT shift left.
        let mono = normalize_indel_with_ref(500, b"A", &[b"A"], 0, &seq).unwrap();
        assert_eq!(mono.pos_0based, 500);
        assert_eq!(mono.shifted_left, 0);

        // Homopolymer deletion exceeding MAX_SHIFT must return Err explicitly.
        let pos = u32::try_from(MAX_SHIFT + 10).unwrap();
        let err = normalize_indel_with_ref(pos, b"AA", &[b"A"], 0, &seq).unwrap_err();
        assert!(err.to_string().contains("MAX_SHIFT"), "{err}");

        // IUPAC ambiguity code 'R' (A/G) in reference agrees with VCF 'A' and 'N' like Site::check.
        let iupac = b"GRT";
        let ok = normalize_indel_with_ref(1, b"A", &[b"C"], 0, iupac).unwrap();
        assert_eq!(ok.pos_0based, 1);
    }
}
