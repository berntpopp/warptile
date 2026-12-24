#![allow(clippy::unwrap_used)]

use warptile_capsule::CapsuleMode;
use warptile_core::{CallsetId, GlobalSubjectId, ModalitySlot, StorageProfile};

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
    convert: impl Fn(&ParsedLine<'_>, &str, EmitMode<'_>, &mut SampleSink<'_>),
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
    };
    let lines: Vec<NumberedLine> = LINES
        .iter()
        .zip(3_u64..)
        .map(|(text, number)| NumberedLine {
            number,
            text: (*text).to_owned(),
        })
        .collect();
    let mut state = IngestStreamState::default();
    let mut contigs = ContigRegistry::new();
    let parsed = parse_batch(&lines, ctx, &mut state, &mut contigs).unwrap();
    let mode = EmitMode {
        options: &options,
        collapse_hom_ref: true,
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
            CallabilityRun::bridging()
        } else {
            CallabilityRun::default()
        };
        for line in &parsed {
            let mut sink = SampleSink {
                capsule: &mut capsule,
                run: &mut state,
            };
            convert(line, line.samples.get(sample).unwrap(), mode, &mut sink);
        }
        out.push((capsule, state));
    }
    out
}

fn facts(data: &WarpCapsuleData) -> Vec<warptile_catalog::WindowFact> {
    let mut sub = warptile_catalog::CallsetSubmission::new(
        data.callset_id,
        data.subject,
        data.modality,
        PartitionKind::GermlineDiploid,
    );
    sub.records.clone_from(&data.records);
    sub.ref_blocks.clone_from(&data.ref_blocks);
    let facts = warptile_catalog::derive_callset_facts(&sub, 1).unwrap();
    facts.into_iter().collect()
}

#[test]
fn fast_paths_match_the_full_parser() {
    for profile in [
        StorageProfile::ClinicalDual,
        StorageProfile::BiobankDual,
        StorageProfile::LocusBcf,
        StorageProfile::LocusGt,
    ] {
        for (strip, bridge) in [(false, false), (true, false), (false, true), (true, true)] {
            let fast = run(profile, strip, bridge, |line, tok, mode, sink| {
                if !(line.fast_eligible && try_fast_sample(line, tok, mode, sink).unwrap()) {
                    process_full_sample(line, tok, mode, sink).unwrap();
                }
            });
            let full = run(profile, strip, bridge, |line, tok, mode, sink| {
                process_full_sample(line, tok, mode, sink).unwrap();
            });
            for (sample, ((a, _), (b, _))) in fast.iter().zip(&full).enumerate() {
                let context = format!("{profile:?} strip={strip} bridge={bridge} sample={sample}");
                if profile == StorageProfile::LocusGt {
                    // This profile keeps genotypes only, so annotations may differ.
                    assert_eq!(facts(a), facts(b), "{context}");
                    continue;
                }
                assert_eq!(a.records, b.records, "{context}");
                assert_eq!(a.ref_blocks, b.ref_blocks, "{context}");
                assert_eq!(a.spanning_deletions, b.spanning_deletions, "{context}");
                assert_eq!(a.witnesses, b.witnesses, "{context}");
            }
        }
    }
}
