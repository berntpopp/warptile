//! Unit tests for [`super`] (`AlleleAnnotationTable` clinical scores, overwrite, and `retain_rows`).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use warptile_core::ContigId;

#[test]
fn clinical_scores_roundtrip_overwrite_and_retain_rows() {
    let mut t = AlleleAnnotationTable::new(WindowId {
        contig: ContigId(0),
        window_idx: 1,
    });
    let cs = warptile_core::CoordSystemDigest::from_descriptor("GRCh38");
    let u1 = AlleleUid::compute_linear(cs, ContigId(0), 100, b"A", b"G");
    let u2 = AlleleUid::compute_linear(cs, ContigId(0), 200, b"C", b"T");
    let r1 = t.insert_allele(u1, &[ConsequenceClass::Missense]).unwrap();
    let r2 = t
        .insert_allele(u2, &[ConsequenceClass::Synonymous])
        .unwrap();
    t.set_clinical_scores(
        r1,
        &ClinicalScores {
            gene_symbol: Some("SCN1A".into()),
            alpha_missense: Some(0.942),
            cadd_v17_phred: Some(29.4),
            clinvar_clnsig: Some(ClinVarSignificance::Pathogenic),
            clinvar_review_stars: Some(3),
            ..ClinicalScores::default()
        },
    )
    .unwrap();
    t.set_clinical_scores(
        r2,
        &ClinicalScores {
            gene_symbol: Some("SCN1A".into()),
            alpha_missense: Some(0.08),
            clinvar_clnsig: Some(ClinVarSignificance::Benign),
            ..ClinicalScores::default()
        },
    )
    .unwrap();
    let dec = AlleleAnnotationTable::decode(&t.encode().unwrap()).unwrap();
    assert!(
        dec.rows_matching_clinical(Some(0.564), Some(0.5), Some(25.0), true)
            .contains(r1)
    );
    assert!(
        !dec.rows_matching_clinical(Some(0.564), Some(0.5), Some(25.0), true)
            .contains(r2)
    );
    let (mut kept, changed) = dec.retain_rows(|u| u != u2).unwrap();
    assert!(
        changed
            && kept.clinical_scores_by_uid(&u1).unwrap().clinvar_clnsig
                == Some(ClinVarSignificance::Pathogenic)
    );
    let row = kept.row_id(&u1).unwrap();
    kept.replace_consequences(row, &[ConsequenceClass::Synonymous])
        .unwrap();
    kept.set_clinical_scores(
        row,
        &ClinicalScores {
            gene_symbol: Some("SCN1A".into()),
            ..ClinicalScores::default()
        },
    )
    .unwrap();
    assert_eq!(kept.clinical_scores(row).clinvar_clnsig, None);
    assert!(
        !kept
            .consequence_bitmap(ConsequenceClass::Missense)
            .contains(row)
    );
}
