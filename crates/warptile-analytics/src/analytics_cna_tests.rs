use warptile_core::ContigId;

use super::{CnaCallerConfig, CnaMarkerBin, CnaState, call_cna_segments};

#[test]
fn cna_caller_detects_diploid_cnloh_amplification_marker_free_and_subclonal_ccf() {
    let mut bins = Vec::new();
    let purity = 0.8_f64;
    for i in 0..10_u32 {
        bins.push(CnaMarkerBin {
            contig: ContigId(1),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 100,
            normal_dp: 100,
            tumor_baf: Some(0.50),
        });
    }
    for i in 10..20_u32 {
        bins.push(CnaMarkerBin {
            contig: ContigId(1),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 100,
            normal_dp: 100,
            tumor_baf: Some(0.90),
        });
    }
    for i in 20..30_u32 {
        bins.push(CnaMarkerBin {
            contig: ContigId(1),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 260,
            normal_dp: 100,
            tumor_baf: Some(0.81),
        });
    }

    let report = call_cna_segments(
        &bins,
        &CnaCallerConfig {
            purity,
            ploidy: 10.0 / 3.0,
            min_segment_bins: 3,
            split_threshold: 4.0,
            ..CnaCallerConfig::default()
        },
    )
    .unwrap();
    assert_eq!(report.segments.len(), 3);
    assert_eq!(report.segments[0].state, CnaState::DiploidBalanced);
    assert_eq!(report.segments[1].state, CnaState::CopyNeutralLoh);
    assert_eq!(report.segments[1].minor_cn, Some(0));
    assert_eq!(report.segments[2].state, CnaState::Amplification);
    assert!(report.segments[2].total_cn >= 5);

    // Marker-free bins MUST return minor_cn: None and major_cn: None!
    let mf_bins: Vec<CnaMarkerBin> = (0..10_u32)
        .map(|i| CnaMarkerBin {
            contig: ContigId(2),
            start_0based: i * 50_000,
            end_0based: (i + 1) * 50_000,
            tumor_dp: 100,
            normal_dp: 100,
            tumor_baf: None,
        })
        .collect();
    let mf_rep = call_cna_segments(&mf_bins, &CnaCallerConfig::default()).unwrap();
    assert_eq!(mf_rep.segments[0].mean_mbaf, None);
    assert_eq!(mf_rep.segments[0].minor_cn, None);
    assert_eq!(mf_rep.segments[0].major_cn, None);

    // Subclonal CN-LOH (CCF = 0.40, purity = 0.80 -> mBAF = 0.5 + 0.5*0.8*0.4 = 0.66).
    let sub_bins: Vec<CnaMarkerBin> = (0..12_u32)
        .map(|i| CnaMarkerBin {
            contig: ContigId(3),
            start_0based: i * 50_000,
            end_0based: (i + 1) * 50_000,
            tumor_dp: 120,
            normal_dp: 120,
            tumor_baf: Some(0.66),
        })
        .collect();
    let sub_rep = call_cna_segments(
        &sub_bins,
        &CnaCallerConfig {
            purity: 0.8,
            ploidy: 2.0,
            ..CnaCallerConfig::default()
        },
    )
    .unwrap();
    assert_eq!(sub_rep.segments[0].state, CnaState::CopyNeutralLoh);
    assert!((sub_rep.segments[0].ccf - 0.40).abs() <= 0.06);

    // Non-finite purity must fail cleanly.
    assert!(
        call_cna_segments(
            &mf_bins,
            &CnaCallerConfig {
                purity: f64::NAN,
                ..CnaCallerConfig::default()
            }
        )
        .is_err()
    );

    // 50-bin noisy diploid segment (+/-0.03 log2R bias) MUST remain DiploidBalanced (ccf=1.0).
    let mut noisy_diploid: Vec<CnaMarkerBin> = (0..50_u32)
        .map(|i| CnaMarkerBin {
            contig: ContigId(4),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 102,
            normal_dp: 100,
            tumor_baf: Some(0.51),
        })
        .collect();
    for i in 0..50_u32 {
        noisy_diploid.push(CnaMarkerBin {
            contig: ContigId(5),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 98,
            normal_dp: 100,
            tumor_baf: Some(0.50),
        });
    }
    let noisy_rep = call_cna_segments(&noisy_diploid, &CnaCallerConfig::default()).unwrap();
    assert_eq!(noisy_rep.segments.len(), 2);
    assert_eq!(noisy_rep.segments[0].state, CnaState::DiploidBalanced);
    assert!((noisy_rep.segments[0].ccf - 1.0).abs() < 1e-9);
    assert_eq!(noisy_rep.fraction_genome_altered, 0.0);

    // Male haploid chrX (normal_ploidy = 1.0) with log2R = 0.0 MUST be HaploidNeutral & FGA=0!
    let mut male_cfg = CnaCallerConfig::default();
    male_cfg.normal_ploidy_by_contig.insert(ContigId(23), 1.0);
    let male_bins: Vec<CnaMarkerBin> = (0..10_u32)
        .map(|i| CnaMarkerBin {
            contig: ContigId(23),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 50,
            normal_dp: 50,
            tumor_baf: None,
        })
        .collect();
    let male_rep = call_cna_segments(&male_bins, &male_cfg).unwrap();
    assert_eq!(male_rep.segments[0].total_cn, 1);
    assert_eq!(male_rep.segments[0].state, CnaState::HaploidNeutral);
    assert_eq!(male_rep.fraction_genome_altered, 0.0);

    // High-level 50-copy focal amplification (e.g. MYCN) MUST NOT be capped at 20!
    // 100 diploid bins + 4 focal 50-copy bins => genome-wide ploidy = (200 + 200) / 104 ~= 3.846.
    let mut amp50_bins: Vec<CnaMarkerBin> = (0..100_u32)
        .map(|i| CnaMarkerBin {
            contig: ContigId(6),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 100,
            normal_dp: 100,
            tumor_baf: Some(0.50),
        })
        .collect();
    for i in 100..104_u32 {
        amp50_bins.push(CnaMarkerBin {
            contig: ContigId(6),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 2020,
            normal_dp: 100,
            tumor_baf: None,
        });
    }
    let amp50_rep = call_cna_segments(
        &amp50_bins,
        &CnaCallerConfig {
            purity: 0.8,
            ploidy: 400.0 / 104.0,
            min_segment_bins: 3,
            ..CnaCallerConfig::default()
        },
    )
    .unwrap();
    let peak_cn = amp50_rep.segments.iter().map(|s| s.total_cn).max().unwrap();
    assert!(
        (45..=55).contains(&peak_cn),
        "expected ~50-copy focal amp, got {peak_cn}"
    );
}

/// Comparing both sides anew for every split would take half an hour here.
#[test]
fn a_long_contig_is_segmented_quickly() {
    let bins: Vec<CnaMarkerBin> = (0..500_000_u32)
        .map(|i| CnaMarkerBin {
            contig: ContigId(1),
            start_0based: i * 1_000,
            end_0based: (i + 1) * 1_000,
            tumor_dp: if (100_000..130_000).contains(&i) {
                90
            } else {
                60
            },
            normal_dp: 65,
            tumor_baf: None,
        })
        .collect();
    let report = call_cna_segments(&bins, &CnaCallerConfig::default()).unwrap();
    let starts: Vec<u32> = report.segments.iter().map(|s| s.start_0based).collect();
    assert_eq!(starts, [0, 100_000_000, 130_000_000]);
}
