use std::fs;

use super::*;

/// The line `POS` (1-based), `REF`, `ALT` in a contig that is just `sequence`.
fn align(sequence: &str, (pos, reference, alts): (usize, &str, &str)) -> Aligned {
    let genome = Bases {
        start: 0,
        text: sequence.as_bytes().to_vec(),
        length: sequence.len(),
    };
    let site = Site {
        pos: pos - 1,
        reference,
        alts,
    };
    site.check(&genome).unwrap();
    site.align(&genome)
}

fn moved(pos: usize, reference: &str, alts: &str) -> Aligned {
    Aligned::Moved(pos - 1, reference.to_owned(), alts.to_owned())
}

/// The expected lines are those of `bcftools norm -f`, version 1.25.
#[test]
fn indels_move_to_the_start_of_their_repeat() {
    let genome = "GGCACACATTTTTTTGMACGTACGTAAAAAAAAAACCGT";
    for (line, expected) in [
        ((6, "ACA", "A"), moved(2, "GCA", "G")),
        ((6, "Aca", "a"), moved(2, "GCA", "G")),
        ((2, "G", "GG"), moved(1, "G", "GG")),
        // Nothing is left of the contig.
        ((1, "G", "CG"), Aligned::Same),
        ((38, "GT", "G"), Aligned::Same),
        ((7, "CA", "C"), Aligned::Same),
        // Substitutions stay as they are, also with more bases than needed.
        ((17, "A", "T"), Aligned::Same),
        ((18, "ACG", "ACT"), Aligned::Same),
        // Trimming finds the position without the genome.
        ((7, "CATT", "CAT"), Aligned::Same),
        ((19, "CGT", "CAT"), Aligned::Same),
    ] {
        assert_eq!(align(genome, line), expected, "{line:?}");
    }
}

#[test]
fn every_allele_of_a_line_is_aligned() {
    let genome = "GGCACACATTTTTTTG";
    // A deletion of `CA` and T>G at 9, which has to stay there.
    assert_eq!(
        align(genome, (6, "ACAT", "AT,ACAG")),
        moved(2, "GCACACAT", "GCACAT,GCACACAG")
    );
    for (alts, expected) in [
        ("A,*", Aligned::Kept),
        ("A,<NON_REF>", Aligned::Kept),
        ("ACACA,<DEL>", Aligned::Kept),
        ("*,CCA", Aligned::Same),
        ("<DEL>", Aligned::Same),
        ("A[chr2:5[", Aligned::Same),
        (".", Aligned::Same),
    ] {
        assert_eq!(align(genome, (6, "ACA", alts)), expected, "{alts}");
    }
}

#[test]
fn unknown_bases_and_very_long_repeats_end_a_move() {
    assert_eq!(align("ANNNNG", (4, "NN", "N")), Aligned::Same);
    assert_eq!(align("GNAAAG", (4, "AA", "A")), moved(2, "NA", "N"));
    for (repeat, expected) in [
        (MAX_SHIFT + 1, moved(1, "GA", "G")),
        (MAX_SHIFT + 2, Aligned::Kept),
    ] {
        let genome = format!("G{}C", "A".repeat(repeat));
        assert_eq!(align(&genome, (repeat, "AA", "A")), expected);
    }
}

/// Every way to write an indel in a random sequence leads to the same allele.
#[test]
fn all_spellings_of_an_indel_agree() {
    let mut state = 7_u64;
    let mut next = |below: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        usize::try_from(state >> 33).unwrap() % below
    };
    for _ in 0..3000 {
        let genome: String = (0..30).map(|_| ["A", "C"][next(2)]).collect();
        let (at, len) = (1 + next(24), 1 + next(4));
        let deletes = next(2) == 0;
        let (long, short) = (genome.get(at - 1..at + len).unwrap(), &genome[at - 1..at]);
        let inserted: String = (0..len).map(|_| ["A", "C"][next(2)]).collect();
        let inserted = format!("{short}{inserted}");
        let line = if deletes {
            (at, long, short)
        } else {
            (at, short, inserted.as_str())
        };
        let changed = |(at, old, new): (usize, &str, &str)| {
            assert_eq!(&genome[at - 1..at - 1 + old.len()], old);
            [&genome[..at - 1], new, &genome[at - 1 + old.len()..]].concat()
        };
        let sequence = changed(line);
        let (pos, reference, alt) = match align(&genome, line) {
            Aligned::Moved(pos, reference, alt) => (pos + 1, reference, alt),
            other => {
                assert_eq!(other, Aligned::Same);
                (line.0, line.1.to_owned(), line.2.to_owned())
            }
        };
        assert_eq!(changed((pos, &reference, &alt)), sequence);
        // The first place where the same change gives the same sequence.
        let leftmost = (1..=genome.len()).find(|&at| {
            if deletes {
                changed((at, &genome[at - 1..at + len], &genome[at - 1..at])) == sequence
            } else {
                changed((at, &genome[at - 1..at], &sequence[at - 1..at + len])) == sequence
            }
        });
        assert_eq!(Some(pos), leftmost, "{genome} {line:?}");
    }
}

#[test]
fn ref_must_agree_with_the_genome() {
    let genome = Bases {
        start: 2,
        text: b"ACGTNMR".to_vec(),
        length: 9,
    };
    let check = |pos: usize, reference, alts| {
        let site = Site {
            pos: pos - 1,
            reference,
            alts,
        };
        site.check(&genome).map_err(|e| e.to_string())
    };
    for (pos, reference, alts) in [
        (3, "ACGT", "A"),
        (3, "acgt", "."),
        (7, "N", "A"),
        (3, "N", "<DEL>"),
        // An ambiguous base, its first meaning, and `N`, which some callers write.
        (8, "M", "T"),
        (8, "A", "T"),
        (8, "N", "T"),
    ] {
        check(pos, reference, alts).unwrap();
    }
    for (pos, reference, alts, text) in [
        (3, "C", "T", "has 'A' at 3"),
        (3, "N", "T", "has 'A' at 3"),
        (7, "A", "T", "has 'N' at 7"),
        (8, "C", "T", "has 'M' at 8"),
        (9, "AT", "A", "behind the end of the contig"),
        (40, "A", "T", "behind the end of the contig"),
    ] {
        let error = check(pos, reference, alts).unwrap_err();
        assert!(error.contains(text), "{error}");
    }
}

#[test]
fn parts_of_a_genome_are_read_by_its_index() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("g.fa");
    fs::write(&path, ">1 first\nACGT\nacgt\nAC\n>chr2\nGGNG\nT\n").unwrap();
    let error = ReferenceGenome::open(&path).unwrap_err().to_string();
    assert!(error.contains("samtools faidx"), "{error}");
    let index = dir.path().join("g.fa.fai");
    fs::write(&index, "1\t10\t9\t4\t5\nchr2\t5\t28\t4\t5\n").unwrap();
    let genome = ReferenceGenome::open(&path).unwrap();
    let mut reader = genome.reader().unwrap();
    for (contig, start, end, expected) in [
        ("chr1", 2, 9, "GTACGTA"),
        ("1", 0, 99, "ACGTACGTAC"),
        ("2", 3, 5, "GT"),
        ("chr2", 8, 9, ""),
    ] {
        let bases = reader.bases(contig, start, end).unwrap();
        assert_eq!(bases.text, expected.as_bytes(), "{contig}:{start}-{end}");
    }
    let error = reader.bases("chr3", 0, 1).err().unwrap().to_string();
    assert!(error.contains("contig 'chr3' is not in"), "{error}");
    fs::write(&index, "1\t20\t9\t4\t5\n").unwrap();
    let genome = ReferenceGenome::open(&path).unwrap();
    let error = genome.reader().unwrap().bases("1", 0, 20).err().unwrap();
    assert!(error.to_string().contains("does not fit"), "{error}");
}
