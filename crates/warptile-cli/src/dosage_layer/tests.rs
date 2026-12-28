#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_core::{AlleleUid, ContigId, CoordSystemDigest};

use super::*;

fn allele(pos: u32, differences: &[(u32, i32)]) -> AlleleDosages {
    let digest = CoordSystemDigest::from_descriptor("GRCh38");
    AlleleDosages {
        window: WindowId::from_linear_pos(ContigId(0), pos).0,
        pos,
        allele: AlleleUid::compute_linear(digest, ContigId(0), pos, b"A", b"C"),
        is_thousandths: false,
        differences: differences.to_vec(),
    }
}

fn person(subject: u64, callset: u64) -> Person {
    Person {
        subject: GlobalSubjectId(subject),
        callset: CallsetId(callset),
    }
}

fn write_import(dir: &Path, people: &[Person], alleles: &[AlleleDosages], max: usize) -> PathBuf {
    let dosages = Dosages::open(dir).unwrap();
    let path = dir.join(format!("{}.wdos", dosages.next));
    let mut writer = dosages.writer(people);
    writer.max_file_bytes = max;
    for allele in alleles {
        writer.add(std::slice::from_ref(allele)).unwrap();
    }
    writer.finish(DosageField::Ds).unwrap();
    path
}

/// Everyone's difference at `allele`, in the parts in which it was written.
fn read(dosages: &Dosages, allele: &AlleleDosages) -> Result<Vec<(u64, i32)>, CoreError> {
    let people: Vec<Person> = dosages.columns().map(|(_, person)| person).collect();
    let mut out = Vec::new();
    dosages
        .window(allele.window)?
        .append(&allele.allele, &mut out)?;
    let subject = |column: u32| people[usize::try_from(column).unwrap()].subject.0;
    let parts = |copies: f64| format!("{}", copies * 32_768.0).parse().unwrap();
    Ok(out.iter().map(|(c, d)| (subject(*c), parts(*d))).collect())
}

#[test]
fn imports_are_read_back() {
    let dir = tempfile::tempdir().unwrap();
    let alleles = [
        allele(10, &[(0, 5), (3, -16_384)]),
        allele(20, &[(1, 6)]),
        allele(70_000, &[(2, 7)]),
        allele(80_000, &[]),
    ];
    let first = [person(1, 1), person(2, 2), person(9, 3), person(4, 4)];
    // Three files, two of which share a window.
    write_import(dir.path(), &first, &alleles, 1);
    write_import(dir.path(), &[person(7, 5)], &[allele(20, &[(0, -8)])], 1);
    let dosages = Dosages::open(dir.path()).unwrap();
    assert_eq!(dosages.parts.len(), 4);
    assert_eq!(
        dosages.parts[0].header.people,
        [(1, 1, 2), (9, 3, 1), (4, 4, 1)]
    );
    assert_eq!(dosages.people().len(), 5);
    assert_eq!(read(&dosages, &alleles[0]).unwrap(), [(1, 5), (4, -16_384)]);
    assert_eq!(read(&dosages, &alleles[1]).unwrap(), [(2, 6), (7, -8)]);
    assert_eq!(read(&dosages, &alleles[2]).unwrap(), [(9, 7)]);
    assert_eq!(read(&dosages, &alleles[3]).unwrap(), []);
}

#[test]
fn callsets_are_erased_from_all_files() {
    let dir = tempfile::tempdir().unwrap();
    let alleles = [allele(10, &[(0, 5), (1, 6), (2, 7)]), allele(20, &[(1, 8)])];
    let people = [person(1, 1), person(2, 2), person(3, 3)];
    write_import(dir.path(), &people, &alleles, 1);
    let mut dosages = Dosages::open(dir.path()).unwrap();
    dosages.forget(&[CallsetId(2)].into()).unwrap();
    for dosages in [dosages, Dosages::open(dir.path()).unwrap()] {
        assert_eq!(read(&dosages, &alleles[0]).unwrap(), [(1, 5), (3, 7)]);
        assert_eq!(read(&dosages, &alleles[1]).unwrap(), []);
        assert_eq!(dosages.people(), [person(1, 1), person(3, 3)].into());
    }
    let mut dosages = Dosages::open(dir.path()).unwrap();
    dosages.retain(|_| false).unwrap();
    assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 0);
}

#[test]
fn unfinished_imports_do_not_count() {
    let dir = tempfile::tempdir().unwrap();
    let alleles = [allele(10, &[(0, 5)]), allele(20, &[(0, 6)])];
    write_import(dir.path(), &[person(1, 1)], &alleles, 1);
    let last = dir.path().join("2.wdos");
    let bytes = fs::read(&last).unwrap();
    fs::remove_file(&last).unwrap();
    let mut dosages = Dosages::open(dir.path()).unwrap();
    assert!(dosages.people().is_empty() && dosages.next == 2);
    // The first file is missing instead.
    fs::rename(dir.path().join("1.wdos"), dir.path().join("x")).unwrap();
    fs::write(&last, bytes).unwrap();
    assert!(Dosages::open(dir.path()).unwrap().people().is_empty());
    fs::rename(dir.path().join("x"), dir.path().join("1.wdos")).unwrap();
    assert_eq!(Dosages::open(dir.path()).unwrap().people().len(), 1);
    fs::remove_file(&last).unwrap();
    dosages.forget(&BTreeSet::new()).unwrap();
    assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 0);
    // A writer that is not finished removes its files.
    let mut writer = dosages.writer(&[person(1, 1)]);
    writer.max_file_bytes = 1;
    writer.add(&alleles).unwrap();
    assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    drop(writer);
    assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 0);
}

#[test]
fn an_allele_counts_once() {
    let dir = tempfile::tempdir().unwrap();
    let dosages = Dosages::open(dir.path()).unwrap();
    let mut writer = dosages.writer(&[person(1, 1)]);
    // Also if the first line has no difference to the genotypes.
    writer.add(&[allele(9, &[])]).unwrap();
    writer.add(&[allele(70_000, &[(0, 1)])]).unwrap();
    let error = writer.add(&[allele(9, &[(0, 5)])]).unwrap_err();
    assert!(error.to_string().contains("position 10 more than once"));
}

#[test]
fn damage_is_noticed() {
    let dir = tempfile::tempdir().unwrap();
    let alleles = [allele(10, &[(0, 5), (1, 6)]), allele(70_000, &[(1, 8)])];
    let people = [person(1, 1), person(2, 2)];
    let path = write_import(dir.path(), &people, &alleles, 1 << 20);
    let good = fs::read(&path).unwrap();
    let read_all = || {
        let dosages = Dosages::open(dir.path())?;
        let values = alleles.iter().map(|a| read(&dosages, a));
        Ok::<_, CoreError>((dosages.people(), values.collect::<Result<Vec<_>, _>>()?))
    };
    assert_eq!(read_all().unwrap().1, [vec![(1, 5), (2, 6)], vec![(2, 8)]]);
    for at in 0..good.len() {
        let mut bad = good.clone();
        bad[at] ^= 0x10;
        fs::write(&path, bad).unwrap();
        assert!(read_all().is_err(), "byte {at}");
        fs::write(&path, &good[..at]).unwrap();
        assert!(read_all().is_err(), "{at} bytes");
    }
    let mut newer = good;
    newer[4] = 2;
    fs::write(&path, newer).unwrap();
    let error = read_all().unwrap_err().to_string();
    assert!(
        error.contains("1.wdos") && error.contains("newer"),
        "{error}"
    );
}
