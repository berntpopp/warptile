use std::collections::BTreeMap;

use warptile_core::{
    AlleleUid, ConsequenceClass, ConsequenceSet, ContigId, GlobalSubjectId, SexKaryotype,
};
use warptile_stripe::annotation::ClinicalScores;

use super::super::{DiagnoseCandidate, InheritanceClass};
use super::{CURATED_GERMLINE_ICRS, evaluate_diagnose_findings};
use crate::analytics_meth::{HaplotypeTrack, MethCatalog, MethModKind, MethSampleTrack, MethSite};
use crate::analytics_tr::{TrAlleleCall, TrCatalog, TrLocusRecord, TrSampleCall};
use crate::analytics_upd::{UpdCounts, UpdKind, UpdSegment};

#[test]
fn curated_icrs_contains_15_clinical_loci() {
    assert_eq!(CURATED_GERMLINE_ICRS.len(), 15);
}

#[test]
fn detects_fxn_second_hit_and_unphaseable_icr_isodisomy() {
    let proband = GlobalSubjectId(10);
    let mut tr = TrCatalog::new();
    let mk = |length_bp, units, span_reads, meth_bps| {
        Some(TrAlleleCall {
            length_bp,
            motif_counts: vec![units],
            span_reads: Some(span_reads),
            meth_bps: Some(meth_bps),
            repcn: None,
            ci_lo: None,
            ci_hi: None,
            ap_bps: None,
        })
    };
    let calls = vec![TrSampleCall {
        subject_id: proband,
        sample_name: "PROBAND".to_owned(),
        alleles: vec![mk(27, 9, 20, 1200), mk(270, 90, 18, 8500)],
        phased: true,
        gq: None,
        flags: crate::analytics_tr::TrCallFlags::PASS,
        tralala_meta: String::new(),
    }];
    tr.loci.insert(
        "FXN_GAA".to_owned(),
        TrLocusRecord {
            trid: "FXN_GAA".to_owned(),
            contig: "chr9".to_owned(),
            contig_id: ContigId(9),
            start_0based: 69_037_286,
            end_0based_excl: 69_037_304,
            motifs: vec!["GAA".to_owned()],
            pathogenic_units: Some(66),
            calls,
            vntr_muts: Vec::new(),
        },
    );

    let mut meth = MethCatalog::new();
    let mut contigs = BTreeMap::new();
    contigs.insert(
        "chr15".to_owned(),
        vec![
            MethSite {
                pos_0based: 24_955_000,
                valid_cov: 25,
                mod_bps: 9600,
            },
            MethSite {
                pos_0based: 24_955_100,
                valid_cov: 25,
                mod_bps: 9500,
            },
        ],
    );
    // The track of a haplotype has reads of the combined one again.
    for haplotype in [HaplotypeTrack::Unphased, HaplotypeTrack::Hap1] {
        meth.upsert_track(MethSampleTrack {
            subject_id: proband,
            sample_name: "PROBAND".to_owned(),
            mod_kind: MethModKind::M5mC,
            haplotype,
            contigs: contigs.clone(),
        });
    }

    let cons = ConsequenceSet::of(&[ConsequenceClass::LossOfFunction]);
    let cand = DiagnoseCandidate {
        rank: 1,
        contig: ContigId(9),
        pos_0based: 69_050_000,
        allele_uid: AlleleUid::from_bytes([0_u8; 64]).unwrap(),
        gene_symbol: "FXN".to_owned(),
        inheritance: InheritanceClass::AutosomalDominant,
        proband_copies: 1,
        father_copies: Some(1),
        mother_copies: Some(0),
        internal_ac: 1,
        internal_an: 100,
        internal_af: 0.01,
        internal_hom_count: 0,
        scores: ClinicalScores::default(),
        consequences: cons,
        in_roh: false,
        in_upd: None,
        clinvar_rescued: false,
        hpo_score: 0.0,
        matched_hpo: Vec::new(),
        partner_pos_0based: None,
        diagnostic_score: 50.0,
    };
    let upd = vec![UpdSegment {
        trio: 0,
        contig: ContigId(15),
        start_0based: 20_000_000,
        end_0based_excl: 30_000_000,
        is_paternal: false,
        kind: UpdKind::Isodisomy,
        counts: UpdCounts::default(),
        phred_quality: 100.0,
        part_of_contig: 0.5,
    }];

    let findings = evaluate_diagnose_findings(
        proband,
        SexKaryotype::XX,
        Some("GRCh38"),
        std::slice::from_ref(&cand),
        &upd,
        &|cid| format!("chr{}", cid.0),
        Some(&tr),
        Some(&meth),
    );

    assert_eq!(findings.repeat_expansions.len(), 1);
    assert!(findings.repeat_expansions[0].second_hit);
    assert_eq!(findings.repeat_expansions[0].hap2_meth_bps, Some(8500));
    assert_eq!(findings.second_hits.len(), 1);
    assert_eq!(findings.second_hits[0].gene, "FXN");

    let snrpn = findings
        .icr_imprinting
        .iter()
        .find(|i| i.icr == "SNURF/SNRPN-IC")
        .unwrap();
    assert_eq!(snrpn.upd_overlap.as_deref(), Some("maternal_isodisomy"));
    assert!(snrpn.isodisomy_meth_flag);
    assert_eq!(snrpn.proband_cov, 50);

    // M6: non-GRCh38 skips GRCh38 ICRs; M5: benign-scored missense is not a second_hit.
    let mut benign_missense = cand;
    benign_missense.consequences = ConsequenceSet::of(&[ConsequenceClass::Missense]);
    benign_missense.scores.alpha_missense = Some(0.05);
    let non_38 = evaluate_diagnose_findings(
        proband,
        SexKaryotype::XX,
        Some("GRCh37"),
        &[benign_missense],
        &upd,
        &|cid| format!("chr{}", cid.0),
        Some(&tr),
        Some(&meth),
    );
    assert_eq!(non_38.icr_imprinting.len(), 0);
    assert_eq!(non_38.second_hits.len(), 0);
    assert!(non_38.icr_skipped_reason.is_some());
}
