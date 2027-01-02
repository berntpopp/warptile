//! Allele weights of `warptile prs`.

use std::collections::HashMap;
use std::fs;
use std::ops::Range;
use std::path::Path;

use rayon::prelude::*;
use warptile_analytics::{BatchPrsTraitSpec, ReferenceWeight};
use warptile_catalog::{allele_linear_locus, map_in_order};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, LocusAnchor, WindowId,
    normalize_linear_allele,
};
use warptile_io::{ContigRegistry, decode_uid_hex};

use crate::store_meta::{StoreMeta, WindowAlleles};
use crate::store_meta_v2::{PendingSite, materialize_site};

/// Rows quoted in a message about unmatched input.
const LISTED_ROWS: usize = 20;
/// Bytes of the file that a thread reads at once.
const PIECE: usize = 1 << 18;

/// Weights per trait, and the input loci the store does not know.
#[derive(Debug, Default)]
pub struct ParsedWeights {
    pub specs: Vec<BatchPrsTraitSpec>,
    /// Weights of single bases that the store has as `REF`.
    pub references: Vec<ReferenceWeight>,
    /// Number of rows whose locus and alleles match no stored site.
    pub unknown_rows: usize,
    /// Number of those that match one with `REF` and `ALT` exchanged.
    pub swapped_rows: usize,
    /// The first of those rows as `TRAIT CHROM:POS:REF:ALT`.
    pub unknown_examples: Vec<String>,
}

/// A row of the file.
struct Row<'a> {
    trait_name: &'a str,
    allele: Allele<'a>,
    weight: f64,
}

impl Row<'_> {
    /// The row with `REF` and `ALT` exchanged.
    const fn swapped(&self) -> Self {
        let mut allele = self.allele;
        if let Allele::Unknown { locus, .. } | Allele::Named { locus, .. } = &mut allele {
            std::mem::swap(&mut locus.ref_bases, &mut locus.alt_bases);
        }
        Self { allele, ..*self }
    }
}

#[derive(Clone, Copy)]
enum Allele<'a> {
    Uid(AlleleUid),
    /// On a contig that the store does not have.
    Unknown {
        chrom: &'a str,
        locus: Locus<'a>,
    },
    Named {
        contig: ContigId,
        chrom: &'a str,
        locus: Locus<'a>,
    },
}

#[derive(Clone, Copy, PartialEq)]
struct Locus<'a> {
    pos_0based: u32,
    ref_bases: &'a str,
    alt_bases: &'a str,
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
    let is_data = |line: &str| !line.is_empty() && !line.starts_with('#');
    let first = text.split_inclusive('\n').scan(0_usize, |end, line| {
        *end = end.saturating_add(line.len());
        Some((*end, line.trim()))
    });
    let header = { first }
        .find(|(_, line)| is_data(line))
        .filter(|(_, line)| {
            let cols: Vec<&str> = line.split('\t').collect();
            is_weights_header(&cols)
        });
    let pieces = line_pieces(&text, header.map_or(0, |(end, _)| end));
    let contigs = &meta.contigs;
    let mut rows: Vec<Row<'_>> = Vec::new();
    map_in_order(
        &pieces,
        |piece| {
            let lines = text.get(piece.clone()).unwrap_or_default().lines();
            let mut rows = Vec::new();
            for (nth, line) in lines.map(str::trim).enumerate().filter(|(_, l)| is_data(l)) {
                rows.push(parse_row(contigs, line).map_err(|what| {
                    let before = text.get(..piece.start).unwrap_or_default().lines().count();
                    let number = before.saturating_add(nth).saturating_add(1);
                    CoreError::Codec(format!("weights TSV line {number}: {what}"))
                })?);
            }
            Ok::<_, CoreError>(rows)
        },
        |part: Vec<Row<'_>>| {
            if rows.is_empty() {
                // Pieces have about the same size.
                rows.reserve(part.len().saturating_mul(pieces.len()));
            }
            rows.extend(part);
            Ok(())
        },
    )?;
    // Loads the index if its format cannot be read window by window.
    meta.region_sites()?;
    let sites = meta.window_alleles()?;
    let found = find_alleles(&rows, &sites)?;

    let unknown = rows.iter().zip(&found).filter(|(_, (_, known))| !known);
    let swapped: Vec<Row<'_>> = unknown.map(|(row, _)| row.swapped()).collect();
    let swapped = find_alleles(&swapped, &sites)?;
    let others = other_bases(&swapped, &sites)?;
    let mut swapped = swapped.into_iter().zip(others);
    let mut out = ParsedWeights::default();
    let mut trait_indices: HashMap<&str, usize> = HashMap::new();
    // The rows of a trait usually follow each other.
    let mut last: Option<(&str, usize)> = None;
    for (row, (uid, is_known)) in rows.iter().zip(found) {
        let ((_, is_swapped), others) = if is_known {
            Default::default()
        } else {
            swapped.next().unwrap_or_default()
        };
        let is_reference = !others.is_empty();
        if let (false, Allele::Unknown { chrom, locus } | Allele::Named { chrom, locus, .. }) =
            (is_known || is_reference, row.allele)
        {
            out.swapped_rows = out.swapped_rows.saturating_add(usize::from(is_swapped));
            out.unknown_rows = out.unknown_rows.saturating_add(1);
            if out.unknown_examples.len() < LISTED_ROWS {
                out.unknown_examples.push(format!(
                    "{} {chrom}:{}:{}:{}",
                    row.trait_name,
                    u64::from(locus.pos_0based).saturating_add(1),
                    locus.ref_bases,
                    locus.alt_bases
                ));
            }
        }
        let idx = match last {
            Some((name, idx)) if name == row.trait_name => idx,
            _ => *trait_indices.entry(row.trait_name).or_insert_with(|| {
                out.specs.push(BatchPrsTraitSpec {
                    name: row.trait_name.to_owned(),
                    weights: Vec::new(),
                });
                out.specs.len().saturating_sub(1)
            }),
        };
        last = Some((row.trait_name, idx));
        if is_reference {
            out.references.push(ReferenceWeight {
                trait_idx: idx,
                others,
                weight: row.weight,
            });
        } else if let (Some(spec), Some(uid)) = (out.specs.get_mut(idx), uid) {
            spec.weights.push((uid, row.weight));
        }
    }
    Ok(out)
}

/// Parts of the text behind `start` that end with a line.
fn line_pieces(text: &str, start: usize) -> Vec<Range<usize>> {
    let mut pieces = Vec::new();
    let mut start = start;
    while start < text.len() {
        let rest = text.as_bytes().get(start.saturating_add(PIECE)..);
        let rest = rest.unwrap_or_default();
        let end = rest.iter().position(|byte| *byte == b'\n');
        let end = end.map_or(text.len(), |at| {
            start
                .saturating_add(PIECE)
                .saturating_add(at)
                .saturating_add(1)
        });
        pieces.push(start..end);
        start = end;
    }
    pieces
}

/// The error says what is wrong with the line.
fn parse_row<'a>(contigs: &ContigRegistry, line: &'a str) -> Result<Row<'a>, String> {
    let cols: Vec<&'a str> = line.split('\t').collect();
    match *cols.as_slice() {
        [trait_name, uid_hex, weight] => Ok(Row {
            trait_name,
            allele: Allele::Uid(decode_uid_hex(uid_hex).map_err(|e| format!("allele_uid: {e}"))?),
            weight: parse_finite_f64(weight)?,
        }),
        [trait_name, chrom, pos, ref_bases, alt_bases, weight] => {
            let allele = named(contigs, [chrom, pos, ref_bases, alt_bases])?;
            Ok(Row {
                trait_name,
                allele,
                weight: parse_finite_f64(weight)?,
            })
        }
        _ => Err(format!(
            "expected 3 (TRAIT, ALLELE_UID_HEX, WEIGHT) or 6 (TRAIT, CHROM, POS_1BASED, \
             REF, ALT, WEIGHT) tab-separated columns, found {}",
            cols.len()
        )),
    }
}

fn named<'a>(
    contigs: &ContigRegistry,
    [chrom, pos, ref_bases, alt_bases]: [&'a str; 4],
) -> Result<Allele<'a>, String> {
    let pos_0based = pos
        .parse::<u32>()
        .ok()
        .and_then(|p| p.checked_sub(1))
        .ok_or_else(|| format!("invalid POS_1BASED {pos:?}"))?;
    let locus = Locus {
        pos_0based,
        ref_bases,
        alt_bases,
    };
    Ok(match contigs.id_of(chrom) {
        Some(contig) => Allele::Named {
            contig,
            chrom,
            locus,
        },
        None => Allele::Unknown { chrom, locus },
    })
}

/// Splits `chr:pos:ref:alt`, allowing colons in contig names (e.g. `HLA-A*01:01:100:A:G`) as well
/// as in symbolic (`<INS:ME:ALU>`) or breakend (`A[chr2:200[`) ALT alleles.
fn parse_allele_text<'a>(
    text: &'a str,
    contigs: &ContigRegistry,
) -> Result<[&'a str; 4], CoreError> {
    let colons: Vec<usize> = text.match_indices(':').map(|(idx, _)| idx).collect();
    if colons.len() < 3 {
        return Err(CoreError::Codec(format!("{text:?} is not chr:pos:ref:alt")));
    }
    let is_chrom =
        |s: &str| !s.is_empty() && !s.bytes().any(|b| matches!(b, b'<' | b'>' | b'[' | b']'));
    let is_pos = |s: &str| {
        !s.is_empty()
            && s.bytes().all(|b| b.is_ascii_digit())
            && s.parse::<u32>().is_ok_and(|pos| pos > 0)
    };
    let is_ref = |s: &str| {
        !s.is_empty()
            && s.bytes()
                .all(|b| b.is_ascii_alphabetic() || matches!(b, b'.' | b'*'))
    };
    let is_alt = |s: &str| {
        !s.is_empty() && (!s.contains(':') || s.bytes().any(|b| matches!(b, b'<' | b'[' | b']')))
    };
    let mut fallback: Option<[&'a str; 4]> = None;
    for window in colons.windows(3) {
        let &[first, second, third] = window else {
            continue;
        };
        let (Some(chrom), Some(pos), Some(reference), Some(alt)) = (
            text.get(..first),
            text.get(first.saturating_add(1)..second),
            text.get(second.saturating_add(1)..third),
            text.get(third.saturating_add(1)..),
        ) else {
            continue;
        };
        if is_chrom(chrom) && is_pos(pos) && is_ref(reference) && is_alt(alt) {
            let parts = [chrom, pos, reference, alt];
            if contigs.id_of(chrom).is_some() {
                return Ok(parts);
            }
            if fallback.is_none() {
                fallback = Some(parts);
            }
        }
    }
    fallback.ok_or_else(|| CoreError::Codec(format!("{text:?} is not chr:pos:ref:alt")))
}

/// Finds alleles given as `chr:pos:ref:alt`, with their windows. `None` for those that the store does
/// not have.
///
/// # Errors
/// Returns [`CoreError::Codec`] on other text.
pub fn listed_alleles(
    texts: &[&str],
    meta: &mut StoreMeta,
) -> Result<Vec<Option<(WindowId, AlleleUid)>>, CoreError> {
    let mut names = Vec::with_capacity(texts.len());
    for text in texts {
        names.push(parse_allele_text(text, &meta.contigs)?);
    }
    let found = find_named(&names, meta)?;
    let found = found.into_iter().map(|(uid, is_known)| {
        let uid = uid.filter(|_| is_known)?;
        let (contig, pos, _) = allele_linear_locus(&uid)?;
        Some((WindowId::from_linear_pos(contig, pos).0, uid))
    });
    Ok(found.collect())
}

/// Finds alleles that the store must have, given as `chr:pos:ref:alt`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on other text, and [`CoreError::NotFound`] if the store does not have
/// an allele.
pub fn named_alleles(texts: &[String], meta: &mut StoreMeta) -> Result<Vec<AlleleUid>, CoreError> {
    let ids: Vec<&str> = texts.iter().map(String::as_str).collect();
    let found = texts.iter().zip(listed_alleles(&ids, meta)?);
    let known = found.map(|(text, found)| {
        let (_, uid) = found.ok_or_else(|| CoreError::NotFound(format!("allele {text}")))?;
        Ok(uid)
    });
    known.collect()
}

/// Finds alleles given as contig, 1-based position, `REF` and `ALT`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on a malformed position, and errors of reading the site index.
pub fn find_named(alleles: &[[&str; 4]], meta: &mut StoreMeta) -> Result<Vec<Found>, CoreError> {
    // Loads the index if its format cannot be read window by window.
    meta.region_sites()?;
    let mut rows = Vec::with_capacity(alleles.len());
    for &parts in alleles {
        let allele = named(&meta.contigs, parts);
        rows.push(Row {
            trait_name: "",
            allele: allele
                .map_err(|what| CoreError::Codec(format!("{}: {what}", parts.join(":"))))?,
            weight: 0.0,
        });
    }
    find_alleles(&rows, &meta.window_alleles()?)
}

/// An identifier, unless the contig is unknown, and whether the store lists the allele.
pub type Found = (Option<AlleleUid>, bool);

/// Finds the alleles of all rows, one window of the store after the other.
fn find_alleles(rows: &[Row<'_>], sites: &WindowAlleles<'_>) -> Result<Vec<Found>, CoreError> {
    let mut out: Vec<Found> = Vec::with_capacity(rows.len());
    let mut named: Vec<(ContigId, u32, usize)> = Vec::new();
    for (nth, row) in rows.iter().enumerate() {
        out.push(match row.allele {
            Allele::Uid(uid) => (Some(uid), true),
            Allele::Unknown { .. } => (None, false),
            Allele::Named { contig, locus, .. } => {
                named.push((contig, locus.pos_0based, nth));
                (None, false)
            }
        });
    }
    named.par_sort_unstable();
    let window = |of: &(ContigId, u32, usize)| WindowId::from_linear_pos(of.0, of.1).0;
    let windows: Vec<_> = named.chunk_by(|a, b| window(a) == window(b)).collect();
    map_in_order(
        &windows,
        |here| find_in_window(rows, here, sites),
        |found| {
            for (nth, found) in found {
                if let Some(slot) = out.get_mut(nth) {
                    *slot = found;
                }
            }
            Ok(())
        },
    )?;
    Ok(out)
}

/// Finds the alleles of the rows `here`, which name one window.
fn find_in_window(
    rows: &[Row<'_>],
    here: &[(ContigId, u32, usize)],
    sites: &WindowAlleles<'_>,
) -> Result<Vec<(usize, Found)>, CoreError> {
    let Some(&(contig, pos, _)) = here.first() else {
        return Ok(Vec::new());
    };
    let window = WindowId::from_linear_pos(contig, pos).0;
    let block = sites.labels_of(window)?;
    let labels = block.labels()?;
    let mut out: Vec<(usize, Found)> = Vec::with_capacity(here.len());
    // Often there is one weight for each of several traits.
    let mut last: Option<(Locus<'_>, Found)> = None;
    for &(_, _, nth) in here {
        let Some(Allele::Named { locus, .. }) = rows.get(nth).map(|row| row.allele) else {
            continue;
        };
        let found = match last {
            Some((of, found)) if of == locus => found,
            _ => find_allele(contig, locus, (window, &labels), sites)?,
        };
        last = Some((locus, found));
        out.push((nth, found));
    }
    Ok(out)
}

/// For each allele that replaces a single base by another, all stored alleles that replace this base.
/// Nothing for others: whether `A>AT` is an exchanged deletion or an insertion that the store does not
/// have, only the reference genome could tell.
fn other_bases(
    found: &[Found],
    sites: &WindowAlleles<'_>,
) -> Result<Vec<Vec<AlleleUid>>, CoreError> {
    let mut out = vec![Vec::new(); found.len()];
    let loci = found.iter().enumerate().filter_map(|(nth, (uid, known))| {
        let (contig, pos, _) = allele_linear_locus(&uid.filter(|_| *known)?)?;
        Some((WindowId::from_linear_pos(contig, pos).0, pos, nth))
    });
    let mut loci: Vec<(WindowId, u32, usize)> = loci.collect();
    loci.par_sort_unstable();
    let windows: Vec<_> = loci.chunk_by(|a, b| a.0 == b.0).collect();
    map_in_order(
        &windows,
        |here| {
            let mut found_here = Vec::with_capacity(here.len());
            let Some(&(window, ..)) = here.first() else {
                return Ok(found_here);
            };
            let block = sites.labels_of(window)?;
            let labels = block.labels()?;
            for of_pos in here.chunk_by(|a, b| a.1 == b.1) {
                let Some(&(_, pos, _)) = of_pos.first() else {
                    continue;
                };
                let first = labels.partition_point(|site| site.pos_0based < pos);
                let labels = labels.iter().skip(first);
                let mut bases = Vec::new();
                let mut others = Vec::new();
                for site in labels.take_while(|site| site.pos_0based == pos) {
                    if let (Some(from), Some(to)) = (site.ref_bases.first(), site.alt_bases.first())
                        && to.is_ascii_alphabetic()
                        && !to.eq_ignore_ascii_case(from)
                    {
                        let uid = materialize_site(site)?.allele_uid;
                        others.push(uid);
                        if (site.ref_bases.len(), site.alt_bases.len()) == (1, 1) {
                            bases.push(uid);
                        }
                    }
                }
                for &(_, _, nth) in of_pos {
                    let uid = found.get(nth).and_then(|(uid, _)| *uid);
                    if uid.is_some_and(|uid| bases.contains(&uid)) {
                        found_here.push((nth, others.clone()));
                    }
                }
            }
            Ok::<_, CoreError>(found_here)
        },
        |part| {
            for (nth, others) in part {
                if let Some(slot) = out.get_mut(nth) {
                    *slot = others;
                }
            }
            Ok(())
        },
    )?;
    Ok(out)
}

fn is_weights_header(cols: &[&str]) -> bool {
    match cols {
        [_, _, weight] => weight.parse::<f64>().is_err(),
        [_, _, pos, _, _, weight] => pos.parse::<u32>().is_err() && weight.parse::<f64>().is_err(),
        _ => false,
    }
}

/// Finds the stored allele for a VCF-style locus, as written or after trimming shared bases.
/// `labels` are the sites of the window that it is in as written.
fn find_allele(
    contig: ContigId,
    locus: Locus<'_>,
    (window, labels): (WindowId, &[PendingSite<'_>]),
    sites: &WindowAlleles<'_>,
) -> Result<Found, CoreError> {
    let as_written = [locus.ref_bases, locus.alt_bases].map(str::as_bytes);
    if let Some(uid) = stored_allele(labels, locus.pos_0based, as_written)? {
        return Ok((Some(uid), true));
    }
    let [reference, alt] = as_written;
    let (pos, reference, alt) = normalize_linear_allele(locus.pos_0based, reference, alt);
    let trimmed = [reference.as_slice(), alt.as_slice()];
    let trimmed_window = WindowId::from_linear_pos(contig, pos).0;
    let hit = if trimmed_window == window {
        stored_allele(labels, pos, trimmed)?
    } else {
        stored_allele(&sites.labels_of(trimmed_window)?.labels()?, pos, trimmed)?
    };
    if let Some(uid) = hit {
        return Ok((Some(uid), true));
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

/// The first of `labels` at `pos` with these alleles.
fn stored_allele(
    labels: &[PendingSite<'_>],
    pos: u32,
    [reference, alt]: [&[u8]; 2],
) -> Result<Option<AlleleUid>, CoreError> {
    let first = labels.partition_point(|site| site.pos_0based < pos);
    let mut here = labels.iter().skip(first);
    let site = here
        .by_ref()
        .take_while(|site| site.pos_0based == pos)
        .find(|site| {
            site.ref_bases.eq_ignore_ascii_case(reference)
                && site.alt_bases.eq_ignore_ascii_case(alt)
        });
    site.map(|site| Ok(materialize_site(site)?.allele_uid))
        .transpose()
}

fn parse_finite_f64(raw: &str) -> Result<f64, String> {
    let value: Result<f64, _> = raw.parse();
    let value = value.map_err(|e| format!("invalid float {raw:?}: {e}"))?;
    if !value.is_finite() {
        return Err(format!("non-finite value {raw:?}"));
    }
    Ok(value)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn parse_allele_text_handles_symbolic_breakend_and_colon_contigs() {
        let mut contigs = ContigRegistry::grch38_default();
        contigs.register("HLA-A*01:01").unwrap();
        assert_eq!(
            parse_allele_text("21:33175125:C:<INS:ME:ALU>", &contigs).unwrap(),
            ["21", "33175125", "C", "<INS:ME:ALU>"]
        );
        assert_eq!(
            parse_allele_text("chr1:100:A:A[chr2:200[", &contigs).unwrap(),
            ["chr1", "100", "A", "A[chr2:200["]
        );
        assert_eq!(
            parse_allele_text("chr1:100:A:]chr2:200]A", &contigs).unwrap(),
            ["chr1", "100", "A", "]chr2:200]A"]
        );
        assert_eq!(
            parse_allele_text("HLA-A*01:01:100:A:G", &contigs).unwrap(),
            ["HLA-A*01:01", "100", "A", "G"]
        );
        assert_eq!(
            parse_allele_text("HLA-A*01:01:100:A:<INS:ME:ALU>", &contigs).unwrap(),
            ["HLA-A*01:01", "100", "A", "<INS:ME:ALU>"]
        );
        assert_eq!(
            parse_allele_text("HLA-A*01:01:100:A:A[chr2:200[", &contigs).unwrap(),
            ["HLA-A*01:01", "100", "A", "A[chr2:200["]
        );
        // Unknown contig containing a colon still parses via fallback.
        let empty = ContigRegistry::grch38_default();
        assert_eq!(
            parse_allele_text("HLA-A*01:01:100:A:G", &empty).unwrap(),
            ["HLA-A*01:01", "100", "A", "G"]
        );
        assert_eq!(
            parse_allele_text("chr1:100:.:G", &contigs).unwrap(),
            ["chr1", "100", ".", "G"]
        );
        assert_eq!(
            parse_allele_text("chr1:100:*:A", &contigs).unwrap(),
            ["chr1", "100", "*", "A"]
        );
        for bad in [
            "chr1:100:A",
            "chr1:0:A:G",
            "chr1:abc:A:G",
            "chr1:100:A:",
            "chr1:100:A:G:T",
        ] {
            assert!(parse_allele_text(bad, &contigs).is_err(), "{bad}");
        }
    }
}
