//! Unscored multi-omic clinical `findings` for `warptile diagnose`:
//! - Proband non-benign `.wtr` tandem-repeat calls (with caller's cis `AM`/`METH`).
//! - UPD × ~15 curated `GRCh38` germline Imprinting Control Regions (ICRs), also catching
//!   unphaseable isodisomy / imprinting defects via `|beta - 0.50| > 0.35 && |z| >= 3.0`.
//! - Cross-modality `second_hit` flag (`FXN` / `RFC1` recessive repeat expansion + rare
//!   damaging SNV/SV in the same gene).

use serde::{Deserialize, Serialize};
use warptile_core::{ConsequenceClass, ContigId, GlobalSubjectId, SexKaryotype};
use warptile_stripe::annotation::ClinVarSignificance;

use crate::analytics::u64_to_f64;
use crate::analytics_meth::{MethCatalog, MethModKind};
use crate::analytics_tr::{RepeatInheritance, TrCatalog, TrClinicalClass};
use crate::analytics_upd::{UpdKind, UpdSegment};

use super::DiagnoseCandidate;

/// One curated `GRCh38` human germline Imprinting Control Region (ICR).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GermlineIcr {
    /// Canonical ICR locus name.
    pub name: &'static str,
    /// Associated imprinting disorder(s).
    pub syndrome: &'static str,
    /// `GRCh38` chromosome name.
    pub contig: &'static str,
    /// 0-based inclusive start coordinate (`GRCh38`).
    pub start_0based: u32,
    /// 0-based exclusive end coordinate (`GRCh38`).
    pub end_0based_excl: u32,
    /// Normally methylated parental allele (`"maternal"` or `"paternal"`).
    pub methylated_parent: &'static str,
}

/// Curated set of 15 canonical clinical `GRCh38` germline Imprinting Control Regions.
pub const CURATED_GERMLINE_ICRS: &[GermlineIcr] = &[
    GermlineIcr {
        name: "DIRAS3",
        syndrome: "1p31_imprinting",
        contig: "chr1",
        start_0based: 68_049_000,
        end_0based_excl: 68_052_000,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "PLAGL1",
        syndrome: "TNDM1_upd6pat",
        contig: "chr6",
        start_0based: 144_007_549,
        end_0based_excl: 144_009_098,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "GRB10",
        syndrome: "SRS_upd7mat",
        contig: "chr7",
        start_0based: 50_782_238,
        end_0based_excl: 50_784_139,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "MEST",
        syndrome: "SRS_upd7mat",
        contig: "chr7",
        start_0based: 130_491_000,
        end_0based_excl: 130_494_500,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "H19/IGF2-IC1",
        syndrome: "BWS_SRS_11p15",
        contig: "chr11",
        start_0based: 1_997_800,
        end_0based_excl: 2_003_500,
        methylated_parent: "paternal",
    },
    GermlineIcr {
        name: "KCNQ1OT1-IC2",
        syndrome: "BWS_SRS_11p15",
        contig: "chr11",
        start_0based: 2_698_700,
        end_0based_excl: 2_701_200,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "RB1",
        syndrome: "13q14_imprinting",
        contig: "chr13",
        start_0based: 48_318_000,
        end_0based_excl: 48_320_000,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "MEG3/DLK1-IG-DMR",
        syndrome: "Temple_KagamiOgata_14q32",
        contig: "chr14",
        start_0based: 100_809_000,
        end_0based_excl: 100_811_500,
        methylated_parent: "paternal",
    },
    GermlineIcr {
        name: "MEG3-TSS-DMR",
        syndrome: "Temple_KagamiOgata_14q32",
        contig: "chr14",
        start_0based: 100_824_100,
        end_0based_excl: 100_827_600,
        methylated_parent: "paternal",
    },
    GermlineIcr {
        name: "MAGEL2",
        syndrome: "SchaafYang_PWS_15q11",
        contig: "chr15",
        start_0based: 23_645_000,
        end_0based_excl: 23_648_000,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "SNURF/SNRPN-IC",
        syndrome: "PWS_AS_15q11",
        contig: "chr15",
        start_0based: 24_954_800,
        end_0based_excl: 24_957_000,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "PEG3",
        syndrome: "19q13_imprinting",
        contig: "chr19",
        start_0based: 56_837_500,
        end_0based_excl: 56_841_500,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "GNAS-NESP55",
        syndrome: "PHP1B_upd20",
        contig: "chr20",
        start_0based: 58_839_000,
        end_0based_excl: 58_843_000,
        methylated_parent: "paternal",
    },
    GermlineIcr {
        name: "GNAS-XL",
        syndrome: "PHP1B_upd20",
        contig: "chr20",
        start_0based: 58_850_500,
        end_0based_excl: 58_856_500,
        methylated_parent: "maternal",
    },
    GermlineIcr {
        name: "GNAS-A/B",
        syndrome: "PHP1B_upd20",
        contig: "chr20",
        start_0based: 58_888_500,
        end_0based_excl: 58_891_500,
        methylated_parent: "maternal",
    },
];

/// Proband non-benign `.wtr` tandem-repeat finding (unscored).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrFinding {
    pub trid: String,
    pub gene: String,
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub motif: String,
    pub clinical_class: String,
    pub inheritance: String,
    pub max_units: u32,
    pub hap1_units: Option<u32>,
    pub hap2_units: Option<u32>,
    /// Caller's cis `AM`/`METH` methylation for haplotype 1 in basis points (`0..=10_000`).
    pub hap1_meth_bps: Option<u16>,
    /// Caller's cis `AM`/`METH` methylation for haplotype 2 in basis points (`0..=10_000`).
    pub hap2_meth_bps: Option<u16>,
    /// True if a rare damaging SNV/SV candidate in the same gene was found (cross-modality compound het).
    pub second_hit: bool,
}

/// Germline ICR finding from UPD overlap and/or unphaseable isodisomy methylation skew.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IcrFinding {
    pub icr: String,
    pub syndrome: String,
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub methylated_parent: String,
    pub upd_overlap: Option<String>,
    pub proband_beta: Option<f64>,
    pub meth_z_score: Option<f64>,
    pub proband_cov: u64,
    pub isodisomy_meth_flag: bool,
}

/// Cross-modality recessive second-hit finding (e.g. `FXN`/`RFC1` repeat expansion + rare damaging SNV/SV).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SecondHitFinding {
    pub gene: String,
    pub trid: String,
    pub tr_class: String,
    pub tr_max_units: u32,
    pub candidate_rank: u32,
    pub candidate_chrom: String,
    pub candidate_pos: u32,
    pub candidate_inheritance: String,
}

/// Unscored multi-omic clinical findings attached to `warptile diagnose` JSON output.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct DiagnoseFindings {
    pub repeat_expansions: Vec<TrFinding>,
    pub icr_imprinting: Vec<IcrFinding>,
    pub second_hits: Vec<SecondHitFinding>,
}

/// Evaluates unscored multi-omic findings for `proband` from optional `.wtr`, `.wmeth`, UPD
/// segments, and ranked SNV/SV candidates.
#[must_use]
#[expect(
    clippy::too_many_lines,
    reason = "evaluates TR, cross-modality second-hit, and ICR findings in one pass"
)]
pub fn evaluate_diagnose_findings(
    proband: GlobalSubjectId,
    proband_karyo: SexKaryotype,
    candidates: &[DiagnoseCandidate],
    upd_segments: &[UpdSegment],
    contig_name: &dyn Fn(ContigId) -> String,
    tr_catalog: Option<&TrCatalog>,
    meth_catalog: Option<&MethCatalog>,
) -> DiagnoseFindings {
    let mut findings = DiagnoseFindings::default();
    let is_one_x = match proband_karyo {
        SexKaryotype::XY | SexKaryotype::XYY | SexKaryotype::XO => Some(true),
        SexKaryotype::XX | SexKaryotype::XXY => Some(false),
        SexKaryotype::Unknown => None,
    };

    if let Some(tr) = tr_catalog {
        for locus in tr.loci.values() {
            let Some(call) = locus.calls.iter().find(|c| c.subject_id == proband) else {
                continue;
            };
            let class = locus.classify_call(call, is_one_x);
            if matches!(class, TrClinicalClass::Benign | TrClinicalClass::Unknown) {
                continue;
            }
            let Some((thresh, motif_idx)) = locus.clinical_threshold() else {
                continue;
            };
            let hap1_units = call.hap1().and_then(|a| a.units_for(motif_idx));
            let hap2_units = call.hap2().and_then(|a| a.units_for(motif_idx));
            let max_units = call.max_units_for(motif_idx);
            let hap1_meth_bps = call.hap1().and_then(|a| a.meth_bps);
            let hap2_meth_bps = call.hap2().and_then(|a| a.meth_bps);

            let mut has_second_hit = false;
            if thresh.inheritance == RepeatInheritance::Recessive
                || thresh.gene.eq_ignore_ascii_case("FXN")
                || thresh.gene.eq_ignore_ascii_case("RFC1")
            {
                for cand in candidates {
                    if candidate_in_gene(cand, thresh.gene) && is_damaging_second_hit(cand) {
                        has_second_hit = true;
                        findings.second_hits.push(SecondHitFinding {
                            gene: thresh.gene.to_owned(),
                            trid: locus.trid.clone(),
                            tr_class: class.as_str().to_owned(),
                            tr_max_units: max_units,
                            candidate_rank: cand.rank,
                            candidate_chrom: contig_name(cand.contig),
                            candidate_pos: cand.pos_0based.saturating_add(1),
                            candidate_inheritance: cand.inheritance.as_str().to_owned(),
                        });
                    }
                }
            }

            findings.repeat_expansions.push(TrFinding {
                trid: locus.trid.clone(),
                gene: thresh.gene.to_owned(),
                chrom: locus.contig.clone(),
                start: locus.start_0based.saturating_add(1),
                end: locus.end_0based_excl,
                motif: thresh.motif.to_owned(),
                clinical_class: class.as_str().to_owned(),
                inheritance: thresh.inheritance.as_str().to_owned(),
                max_units,
                hap1_units,
                hap2_units,
                hap1_meth_bps,
                hap2_meth_bps,
                second_hit: has_second_hit,
            });
        }
    }

    for icr in CURATED_GERMLINE_ICRS {
        let icr_alias = human_contig_alias(icr.contig);
        let upd_overlap = upd_segments.iter().find_map(|u| {
            let u_name = contig_name(u.contig);
            let same_chr = u_name.eq_ignore_ascii_case(icr.contig)
                || (icr_alias.is_some() && human_contig_alias(&u_name) == icr_alias);
            if same_chr
                && u.start_0based < icr.end_0based_excl
                && u.end_0based_excl > icr.start_0based
            {
                let side = if u.is_paternal {
                    "paternal"
                } else {
                    "maternal"
                };
                let kind = match u.kind {
                    UpdKind::Isodisomy => "isodisomy",
                    UpdKind::Heterodisomy => "heterodisomy",
                    UpdKind::Unclear => "unclear",
                };
                Some(format!("{side}_{kind}"))
            } else {
                None
            }
        });

        let (proband_beta, meth_z, proband_cov) = meth_catalog.map_or((None, None, 0), |mc| {
            evaluate_icr_methylation(mc, proband, icr)
        });

        let isodisomy_meth_flag = proband_beta.is_some_and(|b| (b - 0.50).abs() > 0.35)
            && meth_z.is_some_and(|z| z.abs() >= 3.0);

        if upd_overlap.is_some() || isodisomy_meth_flag {
            findings.icr_imprinting.push(IcrFinding {
                icr: icr.name.to_owned(),
                syndrome: icr.syndrome.to_owned(),
                chrom: icr.contig.to_owned(),
                start: icr.start_0based.saturating_add(1),
                end: icr.end_0based_excl,
                methylated_parent: icr.methylated_parent.to_owned(),
                upd_overlap,
                proband_beta: proband_beta.map(|b| (b * 10_000.0).round() / 10_000.0),
                meth_z_score: meth_z.map(|z| (z * 100.0).round() / 100.0),
                proband_cov,
                isodisomy_meth_flag,
            });
        }
    }

    findings
}

fn evaluate_icr_methylation(
    meth: &MethCatalog,
    proband: GlobalSubjectId,
    icr: &GermlineIcr,
) -> (Option<f64>, Option<f64>, u64) {
    let icr_alias = human_contig_alias(icr.contig);
    let mut proband_num = 0.0_f64;
    let mut proband_cov = 0_u64;
    let mut other_by_subject: std::collections::BTreeMap<GlobalSubjectId, (f64, u64)> =
        std::collections::BTreeMap::new();

    for track in meth.tracks.values() {
        if track.mod_kind != MethModKind::M5mC {
            continue;
        }
        for (cname, sites) in &track.contigs {
            let same_chr = cname.eq_ignore_ascii_case(icr.contig)
                || (icr_alias.is_some() && human_contig_alias(cname) == icr_alias);
            if !same_chr {
                continue;
            }
            let start_idx = sites.partition_point(|s| s.pos_0based < icr.start_0based);
            for site in sites.get(start_idx..).unwrap_or_default() {
                if site.pos_0based >= icr.end_0based_excl {
                    break;
                }
                let cov = u64::from(site.valid_cov);
                if cov == 0 {
                    continue;
                }
                let beta = f64::from(site.mod_bps) / 10_000.0;
                if track.subject_id == proband {
                    proband_num += beta * u64_to_f64(cov);
                    proband_cov = proband_cov.saturating_add(cov);
                } else {
                    let entry = other_by_subject.entry(track.subject_id).or_insert((0.0, 0));
                    entry.0 += beta * u64_to_f64(cov);
                    entry.1 = entry.1.saturating_add(cov);
                }
            }
        }
    }

    if proband_cov == 0 {
        return (None, None, 0);
    }
    let proband_beta = proband_num / u64_to_f64(proband_cov);

    let mut cohort_betas: Vec<f64> = other_by_subject
        .values()
        .filter(|(_, cov)| *cov > 0)
        .map(|(num, cov)| *num / u64_to_f64(*cov))
        .collect();

    let z = if cohort_betas.len() >= 3 {
        cohort_betas.sort_by(f64::total_cmp);
        let med = median_sorted(&cohort_betas);
        let mut abs_devs: Vec<f64> = cohort_betas.iter().map(|b| (b - med).abs()).collect();
        abs_devs.sort_by(f64::total_cmp);
        let mad = median_sorted(&abs_devs);
        let scale = 1.4826 * mad;
        if scale > 1e-6 {
            (proband_beta - med) / scale
        } else {
            let se = (0.25_f64 / u64_to_f64(proband_cov)).sqrt();
            (proband_beta - 0.50) / se
        }
    } else {
        let se = (0.25_f64 / u64_to_f64(proband_cov)).sqrt();
        (proband_beta - 0.50) / se
    };

    (Some(proband_beta), Some(z), proband_cov)
}

fn median_sorted(sorted: &[f64]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        sorted.get(n / 2).copied().unwrap_or(0.0)
    } else {
        let a = sorted.get(n / 2 - 1).copied().unwrap_or(0.0);
        let b = sorted.get(n / 2).copied().unwrap_or(0.0);
        f64::midpoint(a, b)
    }
}

fn candidate_in_gene(cand: &DiagnoseCandidate, target_gene: &str) -> bool {
    cand.gene_symbol
        .split([',', ';'])
        .any(|g| g.trim().eq_ignore_ascii_case(target_gene))
}

fn is_damaging_second_hit(cand: &DiagnoseCandidate) -> bool {
    if cand
        .scores
        .clinvar_clnsig
        .is_some_and(ClinVarSignificance::is_pathogenic_or_likely)
    {
        return true;
    }
    if cand.consequences.contains(ConsequenceClass::LossOfFunction)
        || cand.consequences.contains(ConsequenceClass::Splice)
        || cand.consequences.contains(ConsequenceClass::Structural)
    {
        return true;
    }
    if cand.scores.alpha_missense.is_some_and(|am| am >= 0.564)
        || cand.scores.spliceai_ds_max.is_some_and(|s| s >= 0.2)
        || cand.scores.cadd_v17_phred.is_some_and(|c| c >= 20.0)
    {
        return true;
    }
    cand.consequences.contains(ConsequenceClass::Missense)
}

fn human_contig_alias(name: &str) -> Option<u8> {
    let bare = name
        .strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name);
    if let Ok(n) = bare.parse::<u8>()
        && (1..=22).contains(&n)
    {
        return Some(n);
    }
    match bare.to_ascii_uppercase().as_str() {
        "X" => Some(23),
        "Y" => Some(24),
        "M" | "MT" => Some(25),
        _ => None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]
mod tests {
    use std::collections::BTreeMap;

    use warptile_core::{
        AlleleUid, ConsequenceClass, ConsequenceSet, ContigId, GlobalSubjectId, SexKaryotype,
    };
    use warptile_stripe::annotation::ClinicalScores;

    use super::super::{DiagnoseCandidate, InheritanceClass};
    use super::{CURATED_GERMLINE_ICRS, evaluate_diagnose_findings};
    use crate::analytics_meth::{
        HaplotypeTrack, MethCatalog, MethModKind, MethSampleTrack, MethSite,
    };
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
        meth.upsert_track(MethSampleTrack {
            subject_id: proband,
            sample_name: "PROBAND".to_owned(),
            mod_kind: MethModKind::M5mC,
            haplotype: HaplotypeTrack::Unphased,
            contigs,
        });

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
            &[cand],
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
    }
}
