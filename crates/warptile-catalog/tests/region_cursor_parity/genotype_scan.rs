//! `scan_genotypes` and `alleles_with_live_calls` must agree with the per-locus queries.

use std::collections::HashSet;

use warptile_catalog::{CohortColumns, GenotypeCell, GenotypePlanes, LocusQuery, WarptileEngine};
use warptile_core::{AlleleUid, ContigId, VariantClass};

use super::{TestResult, snv_uid, subj};

/// Checks allele `alt` at every position for the subjects `0..n` of stripe 0, in reversed column order.
pub(super) fn assert_scan_parity(
    eng: &WarptileEngine,
    (contig, alt): (ContigId, &[u8]),
    positions: &[u32],
    n: u16,
) -> TestResult {
    let sites: Vec<(u32, AlleleUid)> = positions
        .iter()
        .map(|&pos| (pos, snv_uid(contig, pos, alt)))
        .collect();
    let subjects: Vec<_> = (0..n).rev().map(|local| subj(0, local)).collect();
    let columns = CohortColumns::new(&subjects)?;
    let loci: Vec<LocusQuery> = sites
        .iter()
        .map(|&(pos, uid)| LocusQuery::at(contig, pos, VariantClass::Snv).with_allele(uid))
        .collect();
    let rows = eng.scan_genotypes(&loci, &columns)?;
    assert_eq!(rows.len(), loci.len());
    assert_batches_and_planes(eng, &loci, n)?;
    let mut live = HashSet::new();
    let mut live_without_subject_0 = HashSet::new();
    for ((q, row), &(pos, uid)) in loci.iter().zip(&rows).zip(&sites) {
        assert_eq!(row.len(), subjects.len());
        let summary = eng.query_locus_an(q)?;
        let sum = |f: fn(&warptile_catalog::GenotypeCell) -> u8| {
            row.iter().map(|c| u64::from(f(c))).sum::<u64>()
        };
        assert_eq!(sum(|c| c.dosage), summary.ac, "AC at {pos}");
        assert_eq!(sum(|c| c.star), summary.an.star_ac, "STAR_AC at {pos}");
        assert_eq!(
            sum(|c| c.ploidy),
            summary.an.an_total_with_star,
            "AN at {pos}"
        );
        let mut expected = eng.query_carriers(q)?;
        expected.retain(|c| c.dosage > 0);
        expected.sort_by_key(|c| c.subject);
        let mut carriers: Vec<_> = subjects
            .iter()
            .zip(row)
            .filter(|(_, c)| c.dosage > 0)
            .map(|(&s, c)| (s, c.dosage, c.gq, c.pass, c.ploidy, c.star))
            .collect();
        carriers.sort_by_key(|c| c.0);
        let expected: Vec<_> = expected
            .iter()
            .map(|c| {
                (
                    c.subject,
                    c.dosage,
                    Some(c.gq),
                    c.pass,
                    c.ploidy,
                    c.star_dosage,
                )
            })
            .collect();
        assert_eq!(carriers, expected, "carriers at {pos}");
        if !expected.is_empty() {
            live.insert(uid);
        }
        if expected.iter().any(|c| c.0 != subj(0, 0)) {
            live_without_subject_0.insert(uid);
        }
    }
    let uids: Vec<AlleleUid> = sites.iter().map(|s| s.1).collect();
    let found = eng.alleles_with_live_calls(&uids, None)?;
    assert!(live.is_subset(&found), "a resolved carrier is a live call");
    let found = eng.alleles_with_live_calls(&uids, Some(subj(0, 0)))?;
    assert!(live_without_subject_0.is_subset(&found));
    let mut only_subject_0 = eng.alleles_carried_by(subj(0, 0))?;
    let shared = eng.alleles_with_live_calls(
        &only_subject_0.iter().copied().collect::<Vec<_>>(),
        Some(subj(0, 0)),
    )?;
    only_subject_0.retain(|uid| !shared.contains(uid));
    assert_eq!(eng.alleles_carried_only_by(subj(0, 0))?, only_subject_0);
    Ok(())
}

/// Batches of any size read by one scanner give the rows of a single scan, and the planes say the
/// same as the cells, whatever the order of the columns.
fn assert_batches_and_planes(eng: &WarptileEngine, loci: &[LocusQuery], n: u16) -> TestResult {
    let mut gaps: Vec<u16> = (0..n).filter(|l| l % 7 != 3).collect();
    gaps.rotate_left(usize::from(n / 3));
    for order in [(0..n).collect(), (0..n).rev().collect(), gaps] {
        let subjects: Vec<_> = order.iter().map(|&local| subj(0, local)).collect();
        let columns = CohortColumns::new(&subjects)?;
        let whole = eng.scan_genotypes(loci, &columns)?;
        for size in [1, 5, loci.len().max(1)] {
            let mut scanner = eng.genotype_scanner(&columns);
            for (batch, rows) in loci.chunks(size).zip(whole.chunks(size)) {
                let made =
                    scanner.planes(batch, |i, planes| Ok((i, seen(planes, columns.len()))))?;
                let expected: Vec<_> = rows.iter().map(|r| from_cells(r)).enumerate().collect();
                assert_eq!(made, expected);
                assert_eq!(scanner.cells(batch)?, rows);
            }
        }
    }
    Ok(())
}

/// Single copy, genotype of two copies, whether that or a no-call is phased, and whether `0/1` writes the allele first.
type Seen = (Option<GenotypeCell>, u8, bool, bool);

fn seen(planes: &GenotypePlanes, columns: usize) -> Vec<Seen> {
    let has = |plane: &[u64], i: usize| plane.get(i / 64).is_some_and(|w| w & (1 << (i % 64)) != 0);
    let mut out: Vec<Seen> = (0..columns)
        .map(|i| {
            let kinds = [&planes.hom_ref, &planes.het, &planes.hom_alt];
            let kinds: Vec<u8> = (1..)
                .zip(kinds)
                .filter(|(_, p)| has(p, i))
                .map(|k| k.0)
                .collect();
            assert!(kinds.len() < 2, "column {i} has several genotypes");
            let kind = kinds.first().copied().unwrap_or(0);
            (
                None,
                kind,
                has(&planes.phased, i),
                has(&planes.allele_first, i),
            )
        })
        .collect();
    for &(column, cell) in &planes.one_copy {
        let slot = usize::try_from(column).ok().and_then(|c| out.get_mut(c));
        assert_eq!(slot.as_deref(), Some(&(None, 0, false, false)));
        if let Some(slot) = slot {
            slot.0 = Some(cell);
        }
    }
    out
}

fn from_cells(row: &[GenotypeCell]) -> Vec<Seen> {
    row.iter()
        .map(|&cell| {
            let het = cell.ploidy == 2 && cell.dosage == 1;
            let kind = match cell.ploidy {
                2 if cell.star < 2 => cell.dosage + 1,
                _ => 0,
            };
            let single = GenotypeCell {
                gq: None,
                pass: false,
                ..cell
            };
            (
                (cell.ploidy == 1).then_some(single),
                kind,
                cell.ploidy != 1 && cell.phase.is_phased(),
                het && cell.phase.is_allele_first(),
            )
        })
        .collect()
}
