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
    let mut reader = genome.reader();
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
    let error = genome.reader().bases("1", 0, 20).err().unwrap();
    assert!(error.to_string().contains("does not fit"), "{error}");
}

fn write_four_contig_fasta(dir: &std::path::Path) -> PathBuf {
    use std::fmt::Write as _;

    let path = dir.join("multi.fa");
    let seqs = [
        ("1", "GGCACACATTTTTTTGACGTACGT"),
        ("chr2", "ACGTAAAAAACGTACGTACGTACG"),
        ("chr3", "TTTTTTTTGGGGGGCCCCCCAAAA"),
        ("chr4", "CGTACGTACGTACGTACGTACGTA"),
    ];
    let mut fa = String::new();
    let mut fai = String::new();
    for (name, seq) in seqs {
        let _ = writeln!(fa, ">{name}");
        let offset = fa.len();
        fa.push_str(seq);
        fa.push('\n');
        let len = seq.len();
        let _ = writeln!(fai, "{name}\t{len}\t{offset}\t{len}\t{}", len + 1);
    }
    fs::write(&path, fa).unwrap();
    fs::write(dir.join("multi.fa.fai"), fai).unwrap();
    path
}

fn shared_arc(view: BasesView) -> Arc<Bases> {
    let shared = match view {
        BasesView::Shared(arc) => Some(arc),
        BasesView::Owned(_) => None,
    };
    shared.unwrap()
}

#[test]
fn concurrent_256_cursors_read_each_block_once_and_share_arc() {
    use rayon::prelude::*;

    let dir = tempfile::tempdir().unwrap();
    let path = write_four_contig_fasta(dir.path());
    let genome = ReferenceGenome::open(&path).unwrap();
    let second = ReferenceGenome::open(&path).unwrap();
    assert!(Arc::ptr_eq(&genome.cache, &second.cache));

    let results: Vec<Arc<Bases>> = (0..256_usize)
        .into_par_iter()
        .map(|idx| {
            let g = if idx % 2 == 0 { &genome } else { &second };
            let mut reader = g.reader();
            let name = if idx % 2 == 0 { "chr1" } else { "1" };
            shared_arc(reader.bases_view(name, 0, 24).unwrap())
        })
        .collect();

    assert_eq!(genome.block_reads(), 1, "256 cursors must read block once");
    assert_eq!(genome.cached_block_count(), 1);
    let first = &results[0];
    assert!(results.iter().all(|b| Arc::ptr_eq(first, b)));
    assert_eq!(first.text, b"GGCACACATTTTTTTGACGTACGT");
}

#[test]
fn shared_cache_evicts_past_byte_cap_and_drops_when_cursors_drop() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_four_contig_fasta(dir.path());
    let weak = {
        let genome = ReferenceGenome::open(&path).unwrap();
        // Each contig is 24 bytes; cap at 48 bytes (2 blocks) to test deterministic LRU eviction.
        genome.set_cache_max_bytes_for_test(48);
        let weak = genome.cache_weak();
        let mut reader = genome.reader();

        let c1 = shared_arc(reader.bases_view("1", 0, 24).unwrap());
        let c2 = shared_arc(reader.bases_view("chr2", 0, 24).unwrap());
        assert_eq!(genome.block_reads(), 2);
        assert_eq!(genome.cached_block_count(), 2);

        // Hitting chr1 promotes it to MRU, so loading chr3 evicts chr2 (LRU).
        let c1_again = shared_arc(reader.bases_view("chr1", 0, 24).unwrap());
        assert!(Arc::ptr_eq(&c1, &c1_again));
        assert_eq!(genome.block_reads(), 2);

        let _c3 = reader.bases_view("chr3", 0, 24).unwrap();
        assert_eq!(genome.block_reads(), 3);
        assert_eq!(genome.cached_block_count(), 2);

        // chr1 is still cached; chr4 evicts chr1 (leaving chr3 and chr4).
        let c1_hit = shared_arc(reader.bases_view("1", 0, 24).unwrap());
        assert!(Arc::ptr_eq(&c1, &c1_hit));
        assert_eq!(genome.block_reads(), 3);

        let _c4 = reader.bases_view("chr4", 0, 24).unwrap();
        assert_eq!(genome.block_reads(), 4);
        assert_eq!(genome.cached_block_count(), 2);

        // chr2 was evicted earlier, so reading it again reloads from disk.
        let c2_reloaded = reader.bases_view("chr2", 0, 24).unwrap();
        assert_eq!(c2_reloaded.text, c2.text);
        assert_eq!(genome.block_reads(), 5);
        assert_eq!(genome.cached_block_count(), 2);
        weak
    };

    assert!(
        weak.upgrade().is_none(),
        "shared block cache must drop 100% of cached memory when last ReferenceGenome drops"
    );
}

#[test]
fn sparse_multi_contig_panel_reads_only_touched_blocks_without_thrashing() {
    use std::fmt::Write as _;

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("sparse_panel.fa");
    // 3 contigs of 3 * BLOCK_BYTES each (6 MiB each = 18 MiB total).
    let contig_len = BLOCK_BYTES * 3;
    let seq = "A".repeat(contig_len);
    let mut fa = String::new();
    let mut fai = String::new();
    for name in ["chr1", "chr2", "chr3"] {
        let _ = writeln!(fa, ">{name}");
        let offset = fa.len();
        fa.push_str(&seq);
        fa.push('\n');
        let _ = writeln!(
            fai,
            "{name}\t{contig_len}\t{offset}\t{contig_len}\t{}",
            contig_len + 1
        );
    }
    fs::write(&path, fa).unwrap();
    fs::write(dir.path().join("sparse_panel.fa.fai"), fai).unwrap();

    let genome = ReferenceGenome::open(&path).unwrap();
    let mut reader = genome.reader();
    // Touch only block 0 and block 2 on chr1, block 1 on chr2, block 2 on chr3 (4 of 9 blocks).
    for (contig, pos) in [
        ("chr1", 100),
        ("chr1", BLOCK_BYTES * 2 + 500),
        ("chr2", BLOCK_BYTES + 100),
        ("chr3", BLOCK_BYTES * 2 + 100),
        // Re-touching all 4 must hit cache with zero thrashing.
        ("chr1", 100),
        ("chr2", BLOCK_BYTES + 100),
        ("chr3", BLOCK_BYTES * 2 + 100),
    ] {
        let view = reader.bases_view(contig, pos, pos + 10).unwrap();
        assert!(matches!(view, BasesView::Shared(_)));
    }
    assert_eq!(
        genome.block_reads(),
        4,
        "must read only the 4 touched blocks"
    );
    assert_eq!(genome.bytes_read(), 4 * BLOCK_BYTES);
    assert_eq!(genome.cached_block_count(), 4);
}

#[test]
fn aligner_256_cursors_sweep_same_contig_with_single_fasta_read() {
    use crate::vcf_ingest::align::Aligner;
    use crate::vcf_ingest::notes::IngestNotes;
    use crate::vcf_ingest::source::{LineBatch, VariantSource};
    use rayon::prelude::*;

    let dir = tempfile::tempdir().unwrap();
    let path = write_four_contig_fasta(dir.path());
    let genome = ReferenceGenome::open(&path).unwrap();
    let vcf = "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t6\t.\tACA\tA\t.\t.\t.
chr2\t9\t.\tAA\tA\t.\t.\t.
";

    let results: Vec<(Vec<usize>, u64)> = (0..256_usize)
        .into_par_iter()
        .map(|_| {
            let mut source = VariantSource::from_vcf(vcf.as_bytes()).unwrap();
            let notes = IngestNotes::default();
            let mut aligner = Aligner::new(&genome, &notes).unwrap();
            let mut batch = LineBatch::default();
            let mut positions = Vec::new();
            while aligner.next_batch(&mut source, &mut batch).unwrap() {
                batch
                    .with_lines(|lines| {
                        for line in lines {
                            let pos: usize = line.text.split('\t').nth(1).unwrap().parse().unwrap();
                            positions.push(pos);
                        }
                        Ok(())
                    })
                    .unwrap();
            }
            (positions, notes.aligned_lines())
        })
        .collect();

    assert_eq!(
        genome.block_reads(),
        2,
        "only 1 block read per contig across 256 Aligners"
    );
    for (positions, aligned) in results {
        assert_eq!(positions, [2, 4]);
        assert_eq!(aligned, 2);
    }
}

#[cfg(unix)]
#[test]
fn symlinked_fasta_preserves_link_path_for_sibling_index_and_extension() {
    use std::os::unix::fs::symlink;

    let dir = tempfile::tempdir().unwrap();
    // Content-addressed blob target without `.fa` extension or sibling `.fai`.
    let blob = dir.path().join("blob_deadbeef");
    fs::write(&blob, ">chr1\nGGCACACATTTTTTTG\n").unwrap();
    let link = dir.path().join("ref.fa");
    symlink(&blob, &link).unwrap();
    fs::write(dir.path().join("ref.fa.fai"), "chr1\t16\t6\t16\t17\n").unwrap();

    let g1 = ReferenceGenome::open(&link).unwrap();
    let g2 = ReferenceGenome::open(&link).unwrap();
    assert!(Arc::ptr_eq(&g1.cache, &g2.cache));
    let bases = g1.reader().bases("chr1", 0, 16).unwrap();
    assert_eq!(bases.text, b"GGCACACATTTTTTTG");
    assert_eq!(g1.block_reads(), 1);
}
