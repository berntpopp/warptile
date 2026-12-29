#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_capsule::CapsuleMode;
use warptile_core::{CallsetId, GlobalSubjectId, ModalitySlot, StorageProfile};

use super::super::bulk_runs::CallabilityRun;
use super::super::record::{EmitMode, SampleSink};
use super::process::{apply_plain_cell, process_full_sample};
use super::*;

const HEADER: &str = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\tg\th\n";

const LINES: [&str; 6] = [
    "chr1\t100\trs1\tA\tG\t99\tPASS\tDP=40;AC=3\tGT:AD:DP:GQ:PL\t0/0:30,0:30:40:0,90,900\t0/1:15,15:30:45:120,0,150\t1/0:14,16:30:48:130,0,140\t1/1:0,32:32:50:900,96,0\t0|1:12,18:30:44:140,0,110\t1|0:10,20:30:42:160,0,90\t1|1:0,28:28:55:800,84,0\t./.:0,0:0:0:0,0,0",
    "chr1\t101\trs2\tC\tT\t80\tPASS\tDP=25\tGT:AD:DP:GQ:PL\t0/1:10,12:22:40:100,0,120\t0/0:25,0:25:0:0,75,750\t1|1:0,25:25:40:700,75,0\t0/1:.:.:.:.\t1/0:10,10:20:35:100,0,100,50\t1/1:10:20:35:100,0,100\t0/1\t0/0:20,9:29:40:0,60,600",
    "chr1\t101\trs2b\tC\tA\t70\tPASS\t.\tGT:DP:GQ\t1/1:25:40\t0|1:30:50\t0/0:25:.\t./.:0:0\t1|0:18:30\t0/1:20:35\t1/0:22:38\t0/0:.:40",
    "chr1\t102\trs3\tG\tT\t85\tPASS\t.\tGT:AD:DP:GQ:PS\t0|1:15,15:30:45:100\t1|1:0,30:30:50:100\t0/0:30,0:30:40:.\t0/1:10,10:20:30:.\t0/0:30,0:30:40:.\t0/1:15,15:30:45:100\t0/0:30,0:30:40:.\t0/0:30,0:30:40:.",
    "chr1\t103\t.\tG\tT\t.\t.\t.\tGT\t0|1\t0|0\t.|.\t1|1\t0\t1\t0|0\t./1",
    "chrX\t50000000\t.\tG\tT\t.\t.\t.\tGT\t0|1\t0|0\t.|.\t1|1\t0\t1\t0|0\t.",
];

type Sample = (WarpCapsuleData, CallabilityRun);

fn run(
    profile: StorageProfile,
    strip_cohort_info: bool,
    bridge: bool,
    convert: impl Fn(&ParsedLine<'_>, usize, EmitMode<'_>, &mut SampleSink<'_>),
) -> Vec<Sample> {
    let options = VcfIngestOptions {
        storage_profile: profile,
        strip_cohort_info,
        ..VcfIngestOptions::default()
    };
    let header = HeaderInfo::new(&HEADER.parse().unwrap());
    let ctx = LineContext {
        options: &options,
        header: &header,
        unit: "VCF line",
        list_cells: false,
        list_sites: false,
        list_reads: false,
    };
    let lines: Vec<NumberedLine<'_>> = LINES
        .iter()
        .zip(3_u64..)
        .map(|(text, number)| NumberedLine {
            number,
            text: (*text).into(),
            columns: None,
        })
        .collect();
    let mut state = IngestStreamState::default();
    let mut contigs = ContigRegistry::new();
    let parsed = parse_batch(&lines, ctx, &mut state, &mut contigs).unwrap();
    let mode = EmitMode {
        options: &options,
        collapse_hom_ref: true,
        kept: &[],
    };
    let mut out = Vec::new();
    for sample in 0..8 {
        let mut capsule = WarpCapsuleData::new(
            CallsetId(1),
            GlobalSubjectId(1),
            ModalitySlot::HiFiWgs,
            CapsuleMode::LosslessClinical,
        );
        let mut state = if bridge {
            CallabilityRun::bridging(false)
        } else {
            CallabilityRun::default()
        };
        for line in &parsed {
            let mut sink = SampleSink {
                capsule: &mut capsule,
                run: &mut state,
            };
            convert(line, sample, mode, &mut sink);
        }
        out.push((capsule, state));
    }
    out
}

#[test]
fn plain_calls_match_the_full_parser() {
    for profile in [
        StorageProfile::ClinicalDual,
        StorageProfile::BiobankDual,
        StorageProfile::LocusBcf,
        StorageProfile::LocusGt,
    ] {
        for (strip, bridge) in [(false, false), (true, false), (false, true), (true, true)] {
            let fast = run(profile, strip, bridge, |line, sample, mode, sink| {
                let cell = line.samples.cell(sample).unwrap();
                if !(line.fast_eligible && apply_plain_cell(line, cell, mode, sink).unwrap()) {
                    process_full_sample(line, sample, mode, sink).unwrap();
                }
            });
            let full = run(profile, strip, bridge, |line, sample, mode, sink| {
                process_full_sample(line, sample, mode, sink).unwrap();
            });
            for (sample, ((a, _), (b, _))) in fast.iter().zip(&full).enumerate() {
                let context = format!("{profile:?} strip={strip} bridge={bridge} sample={sample}");
                assert_eq!(a.records, b.records, "{context}");
                assert_eq!(a.ref_blocks, b.ref_blocks, "{context}");
                assert_eq!(a.spanning_deletions, b.spanning_deletions, "{context}");
                assert_eq!(a.witnesses, b.witnesses, "{context}");
            }
        }
    }
}

/// Batches of at least `batch` lines that, as [`VariantSource`] promises, never split the lines whose
/// alleles can share a position. No `REF` is longer than three bases.
///
/// [`VariantSource`]: super::source::VariantSource
fn whole_positions<'l, 't>(
    lines: &'l [NumberedLine<'t>],
    batch: usize,
) -> Vec<&'l [NumberedLine<'t>]> {
    let place = |line: &NumberedLine<'_>| {
        let mut cols = line.text.split('\t');
        let contig = cols.next().unwrap().to_owned();
        (contig, cols.next().unwrap().parse::<u64>().unwrap())
    };
    let mut out = Vec::new();
    let mut start = 0;
    for at in 1..lines.len() {
        let (before, here) = (place(&lines[at - 1]), place(&lines[at]));
        if at - start >= batch && (before.0 != here.0 || here.1 > before.1 + 2) {
            out.push(&lines[start..at]);
            start = at;
        }
    }
    out.push(&lines[start..]);
    out
}

/// Pseudo-random genotype-only lines with every feature that may end or join a run.
fn sparse_text(seed: u64) -> Vec<String> {
    let mut state = seed;
    let mut next = |n: u64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % n
    };
    let mut pos = 65_000_u64;
    let mut lines = Vec::new();
    for contig in ["chr1", "chrX"] {
        for _ in 0..150 {
            pos += [0, 1, 1, 2, 30, 700][usize::try_from(next(6)).unwrap()];
            let alleles = [
                "A\tG",
                "AT\tGT",
                "CAG\tC",
                "TA\tTG",
                "A\tG,T",
                "A\t.",
                "A\t<NON_REF>",
            ];
            let allele = alleles[usize::try_from(next(12)).unwrap() % 7];
            let cells = [
                "0|0", "0|0", "0|0", "0|0", "0|0", "0/0", "0|1", "1|1", ".|.", "0|.",
            ];
            let mut line = format!("{contig}\t{pos}\t.\t{allele}\t.\t.\t.\tGT");
            let real = !allele.ends_with(['.', '>']);
            let haploid = next(9) == 0;
            for sample in 0..8 {
                let cell = cells[usize::try_from(next(10)).unwrap()];
                let cell = if real || !cell.contains('1') {
                    cell
                } else {
                    "0/0"
                };
                let cell = if haploid && sample == 3 { "0" } else { cell };
                line.push('\t');
                line.push_str(cell);
            }
            lines.push(line);
        }
    }
    lines
}

/// Hom-ref stretches applied as runs give the same capsules as one call per cell.
#[test]
fn sparse_lines_match_cell_by_cell_conversion() {
    let header = HeaderInfo::new(&HEADER.parse().unwrap());
    for seed in 0..60 {
        let lines: Vec<NumberedLine<'_>> = sparse_text(seed)
            .into_iter()
            .zip(3..)
            .map(|(text, number)| NumberedLine {
                number,
                text: text.into(),
                columns: None,
            })
            .collect();
        for bridge in [false, true] {
            let options = VcfIngestOptions::default();
            let ctx = LineContext {
                options: &options,
                header: &header,
                unit: "VCF line",
                list_cells: false,
                list_sites: false,
                list_reads: false,
            };
            let convert = |sparse: bool, batch: usize| {
                let mut state = IngestStreamState::default();
                let mut contigs = ContigRegistry::new();
                let mut capsules: Vec<(String, WarpCapsuleData)> = (0..8)
                    .map(|n| {
                        let data = WarpCapsuleData::new(
                            CallsetId(n),
                            GlobalSubjectId(n),
                            ModalitySlot::HiFiWgs,
                            CapsuleMode::LosslessClinical,
                        );
                        (n.to_string(), data)
                    })
                    .collect();
                let run = if bridge {
                    CallabilityRun::bridging(false)
                } else {
                    CallabilityRun::default()
                };
                let mut runs = vec![run; 8];
                let mut sparse_lines = 0;
                for part in whole_positions(&lines, batch) {
                    let mut parsed = parse_batch(part, ctx, &mut state, &mut contigs).unwrap();
                    sparse_lines += parsed.iter().filter(|l| l.usual.is_some()).count();
                    if !sparse {
                        for line in &mut parsed {
                            line.usual = None;
                        }
                    }
                    process_batch(&parsed, ctx, true, &mut capsules, &mut runs).unwrap();
                }
                assert!(sparse_lines > 100, "{sparse_lines}");
                capsules
            };
            let cells = convert(false, 1000);
            for batch in [1000, 7] {
                for (a, b) in convert(true, batch).iter().zip(&cells) {
                    assert_eq!(
                        a.1.ref_blocks, b.1.ref_blocks,
                        "seed={seed} bridge={bridge}"
                    );
                    assert_eq!(a.1.records, b.1.records, "seed={seed} bridge={bridge}");
                }
            }
        }
    }
}

#[test]
fn a_line_tells_which_genotypes_lack_reads() {
    let header = HeaderInfo::new(&HEADER.parse().unwrap());
    let options = VcfIngestOptions::default();
    let ctx = LineContext {
        options: &options,
        header: &header,
        unit: "VCF line",
        list_cells: false,
        list_sites: true,
        list_reads: true,
    };
    let reads = |info: &str, format: &str, cells: &str| {
        let line = format!("chr1 9 . A G,T . . {info} {format} {cells}").replace(' ', "\t");
        let lines = [NumberedLine {
            number: 3,
            text: line.into(),
            columns: None,
        }];
        let (mut state, mut contigs) = (IngestStreamState::default(), ContigRegistry::new());
        let mut parsed = parse_batch(&lines, ctx, &mut state, &mut contigs).unwrap();
        let reads = parsed.remove(0).reads;
        reads.map(|reads| (reads.without_depths, reads.without_total))
    };
    let full = "0/0:30:30,0,0";
    // A missing genotype does not count. An `AD` needs a number for each allele.
    let cells = format!("{full} ./.:.:. {full} 0/1:20:9,.,9 {full} 0/2:20 {full} {full}");
    let two_lack = Some((vec![3, 5], Some(vec![])));
    assert_eq!(reads(".", "GT:DP:AD", &cells), two_lack);
    let cells = cells.replacen(full, "0/0:0:0,0,0", 1);
    let cells = cells.replacen(full, "0/0:.:9,0,0", 1);
    let and_two_depths = Some((vec![3, 5], Some(vec![0, 2])));
    assert_eq!(reads(".", "GT:DP:AD", &cells), and_two_depths);
    // Three are too many for eight samples.
    let without_depths = cells.replacen(full, "0/0:0:0,0,0", 1);
    let not_recorded = Some((vec![3, 5], None));
    assert_eq!(reads(".", "GT:DP:AD", &without_depths), not_recorded);
    assert_eq!(
        reads(".", "GT:DP:AD", &cells.replacen(full, "0/0:9", 1)),
        None
    );
    assert_eq!(reads(".", "GT:DP", &["0/0:30"; 8].join(" ")), None);
    let short = ["0/0:9,0,0"; 8].join(" ");
    assert_eq!(reads(".", "GT:AD", &short), Some((vec![], None)));
}

#[test]
fn site_lists_have_the_usual_phase_of_a_line() {
    let header = HeaderInfo::new(&HEADER.parse().unwrap());
    let options = VcfIngestOptions::default();
    let ctx = LineContext {
        options: &options,
        header: &header,
        unit: "VCF line",
        list_cells: false,
        list_sites: true,
        list_reads: true,
    };
    let is_phased = |cells: &str| {
        let line = format!("chr1 9 . A G . . . GT {cells}").replace(' ', "\t");
        let lines = [NumberedLine {
            number: 3,
            text: line.into(),
            columns: None,
        }];
        let (mut state, mut contigs) = (IngestStreamState::default(), ContigRegistry::new());
        let parsed = parse_batch(&lines, ctx, &mut state, &mut contigs).unwrap();
        parsed.first().unwrap().usual_ref.is_phased()
    };
    // That of the first hom-ref genotype, if all have two alleles.
    assert!(is_phased("./. 0|0 0/0 0/0 0/1 0/0 0/0 0/0"));
    assert!(!is_phased("./. 0/0 0|0 0|0 0/1 0|0 0|0 0|0"));
    assert!(is_phased("0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1"));
    // The most frequent one otherwise.
    assert!(!is_phased("0 0|0 0/0 0/0 0/1 0/0 0/0 0/0"));
    assert!(is_phased("0 0/0 0|0 0|0 0/1 0|0 0|0 0|0"));
    assert!(!is_phased("0 0 0 1 0 1 ./. .|."));
}

#[test]
fn contradicting_calls_are_counted_in_every_form_of_a_line() {
    let header = HeaderInfo::new(&HEADER.parse().unwrap());
    let options = VcfIngestOptions {
        storage_profile: StorageProfile::LocusGt,
        ..VcfIngestOptions::default()
    };
    let lines = [
        "0|1 0|1 0|0 1|1 0|0 ./. 0|0 0|0",
        "0|1 1|0 0|1 0|1 0|0 1|1 0|0 ./.",
    ];
    let lines = [3, 4].into_iter().zip(lines).map(|(number, cells)| {
        let text = format!("chr1 9 . A G . PASS . GT {cells}").replace(' ', "\t");
        NumberedLine {
            number,
            text: text.into(),
            columns: None,
        }
    });
    let lines: Vec<_> = lines.collect();
    for list_cells in [false, true] {
        let ctx = LineContext {
            options: &options,
            header: &header,
            unit: "VCF line",
            list_cells,
            list_sites: false,
            list_reads: false,
        };
        let (mut state, mut contigs) = (IngestStreamState::default(), ContigRegistry::new());
        let parsed = parse_batch(&lines, ctx, &mut state, &mut contigs).unwrap();
        let has_planes = |line: &ParsedLine<'_>| line.samples.list().unwrap().planes.is_some();
        assert!(parsed.iter().all(|line| has_planes(line) == list_cells));
        let notes = super::super::notes::IngestNotes::default();
        super::super::notes::RepeatedAlleles::default().check(&parsed, 8, &notes);
        // Another phase, a further copy, and one less. Missing genotypes contradict nothing.
        assert_eq!(notes.conflicting_calls(), 3, "{list_cells}");
    }
}
