#![allow(clippy::unwrap_used)]

use warptile_core::{ContigId, CoordSystemDigest};

use super::*;

const WINDOW: WindowId = WindowId {
    contig: ContigId(0),
    window_idx: 0,
};

struct Fixed(Vec<(u32, f64)>);

impl DosageWindow for Fixed {
    fn differences(&self, _: &AlleleUid, out: &mut Vec<(u32, f64)>) -> Result<(), CoreError> {
        out.extend(&self.0);
        Ok(())
    }
}

/// Subjects 10, 20, ..., 100, of whom column 0 is the last.
fn index(ambiguous: &[u64], differences: &[(u32, f64)]) -> Result<IndexedDosages, CoreError> {
    let subjects: Vec<GlobalSubjectId> = (1..=10).map(|n| GlobalSubjectId(n * 10)).collect();
    let columns = (0_u32..).zip(subjects.iter().rev().copied());
    // One who is not analysed.
    let columns = columns.chain([(12, GlobalSubjectId(5))]).collect();
    let differences = differences.to_vec();
    let ambiguous = ambiguous.iter().map(|s| GlobalSubjectId(*s)).collect();
    let source = DosageSource::new(columns, ambiguous, move |_| {
        Ok(Box::new(Fixed(differences.clone())))
    });
    IndexedDosages::new(source, &subjects)
}

fn apply(differences: &[(u32, f64)]) -> Result<Vec<Difference>, CoreError> {
    let digest = CoordSystemDigest::from_descriptor("GRCh38");
    let mut site = SiteGenotypes {
        uid: Some(AlleleUid::compute_linear(
            digest,
            WINDOW.contig,
            5,
            b"A",
            b"C",
        )),
        carriers: vec![(1, 1), (0, 2)],
        planes: [vec![1 << 2], vec![1 << 3]],
        missing: vec![4],
        absent: vec![5],
        haploid: vec![1, 6],
        ..SiteGenotypes::default()
    };
    let index = index(&[], differences)?;
    index.window(WINDOW)?.apply(&mut site)?;
    Ok(site.differences)
}

#[test]
fn differences_belong_to_the_genotypes() {
    let all: Vec<(u32, f64)> = [0.0, -0.3, 0.5, -0.25, 1.0, 1.0, 1.0, 2.0, 0.0, 0.3]
        .into_iter()
        .zip(0_u32..)
        .filter(|(d, _)| *d != 0.0)
        .map(|(d, subject)| (9 - subject, d))
        .chain([(12, 0.5), (99, 0.5)])
        .collect();
    let found = apply(&all).unwrap();
    let found: Vec<_> = found
        .iter()
        .map(|d| (d.subject, d.copies, d.more))
        .collect();
    assert_eq!(
        found,
        [
            // 0.7 * 32768 = 22937.6, for a genotype with one allele.
            (1, 1.0, 22_938.0 / 32_768.0 - 1.0),
            (2, 1.0, 0.5),
            (3, 2.0, -0.25),
            (6, 0.0, 1.0),
            (7, 0.0, 2.0),
            // 0.3 * 16384 = 4915.2
            (9, 0.0, 4915.0 / 16_384.0)
        ]
    );
}

#[test]
fn impossible_dosages_are_refused() {
    // More than two copies, more than the only one, and less than none.
    for (subject, difference) in [(3, 1e-4), (1, 1e-4), (6, 1.001), (8, -1e-4), (2, -1.001)] {
        let error = apply(&[(9 - subject, difference)]).unwrap_err().to_string();
        assert!(error.contains("position 1 do not belong"), "{error}");
    }
}

#[test]
fn genotypes_of_several_callsets_are_refused() {
    assert!(index(&[5, 105], &[]).is_ok());
    let error = index(&[30], &[]).err().unwrap().to_string();
    assert!(error.contains("subject 30") && error.contains("--modality"));
}

#[test]
fn dosages_replace_the_copies() {
    let difference = |subject, copies, more| Difference {
        subject,
        copies,
        more,
    };
    let list = [
        difference(1, 0.0, 0.5),
        difference(3, 1.0, -1.0),
        difference(4, 1.0, 0.25),
        difference(5, 2.0, -1.0),
    ];
    let mut others = vec![(9, 1.0), (3, 1.0), (4, 1.0), (5, 2.0)];
    // Subject 1 is no longer 0, but 3 is.
    assert_eq!(merge(&mut others, list.into_iter(), 0.0), 0);
    assert_eq!(others, [(1, 0.5), (4, 1.25), (5, 1.0), (9, 1.0)]);
    // As differences to one copy.
    let mut others = vec![(1, -1.0), (5, 1.0), (7, -1.0)];
    assert_eq!(merge(&mut others, list.into_iter().take(1), 1.0), 1);
    assert_eq!(others, [(1, -0.5), (5, 1.0), (7, -1.0)]);
}

/// `plink2 --freq cols=+machr2` for the dosages 0.123, 1, 0.8, 1, 1.5, 1.2, 0.9, 0.1, 0, 0.00006,
/// which it rounds to 1/16384.
#[test]
fn the_summary_is_that_of_plink2() {
    let dosages = [0.123, 1.0, 0.8, 1.0, 1.5, 1.2, 0.9, 0.1, 0.0, 0.000_06];
    let dosages = dosages.map(|d: f64| (d * 16_384.0).round() / 16_384.0);
    let (x, xx) = (dosages.iter().sum(), dosages.iter().map(|d| d * d).sum());
    let summary = DosageSummary::new(10, 20, x, xx);
    assert!((summary.frequency.unwrap() - 0.331_152).abs() < 2e-6);
    assert!((summary.r2.unwrap() - 0.627_273).abs() < 2e-6);
    assert_eq!(DosageSummary::new(10, 19, x, xx).r2, None);
    assert_eq!(DosageSummary::new(10, 20, 0.0, 0.0).r2, None);
    assert_eq!(DosageSummary::new(0, 0, 0.0, 0.0).frequency, None);
}
