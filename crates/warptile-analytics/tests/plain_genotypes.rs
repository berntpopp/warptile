//! Association tests and scores take a shortcut where a compacted stripe calls every subject. Data
//! that is not compacted never takes it, so both must give the same answers.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_analytics::AnalyticsEngine;
use warptile_analytics::{BatchPrsOutput, BatchPrsTraitSpec, GwasRegion, GwasSite};
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, PloidyInterval, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    MissingQuality, ModalitySlot, PartitionKind, PhaseInfo, PloidyException, RefBlockAttrs,
    ReferenceBlockInterval, SpanningDeletionInterval, SubjectStripeId,
};

const CHR1: ContigId = ContigId(1);
/// More than one 64-bit word of subjects.
const SUBJECTS: u16 = 70;
const SITES: [u32; 6] = [100, 105, 110, 4_200, 9_000, 70_000];

/// What sets one cohort apart from genotypes that are all called with two copies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Oddity {
    None,
    /// Three subjects lack a genotype at one site.
    Missing,
    /// One subject has an explicit `*` at one site.
    Star,
    /// A deletion of one subject reaches over sites where it has genotypes.
    CoveredByDeletion,
    /// The same, but one of the genotypes is missing, so that `*` is inferred.
    InferredStar,
    /// One subject has a haploid genotype.
    Haploid,
    /// One subject has one copy of a region, stated apart from its genotypes.
    HaploidRegion,
    /// One callset was deleted.
    Deleted,
    /// One subject has calls of a second modality at one site only.
    SecondModality,
}

const ODDITIES: [Oddity; 9] = [
    Oddity::None,
    Oddity::Missing,
    Oddity::Star,
    Oddity::CoveredByDeletion,
    Oddity::InferredStar,
    Oddity::Haploid,
    Oddity::HaploidRegion,
    Oddity::Deleted,
    Oddity::SecondModality,
];

fn record(pos: u32, reference: &[u8], alt: &[u8], gt: GenotypeCall) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: pos,
        ref_len: u32::try_from(reference.len()).unwrap(),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: reference.to_vec(),
        alt_bases: alt.to_vec(),
    };
    let system = CoordSystemDigest::from_descriptor("GRCh38");
    CapsuleVariantRecord {
        allele_uid: AlleleUid::compute(system, &anchor, &payload),
        anchor,
        payload,
        flags: if alt == b"*" {
            AlleleFlags::IS_SPANNING_DEL_STAR
        } else {
            AlleleFlags::empty()
        },
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 50,
        dp: 30,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

/// Copies of the two `ALT` alleles of a subject at a site: common, rare and absent alleles.
fn copies(local: u16, site: usize) -> (u16, u16) {
    let site = u16::try_from(site).unwrap();
    match (local * 7 + site * 11) % 13 {
        0..=2 if site.is_multiple_of(2) => (1, 0),
        3 => (2, 0),
        4 if site == 1 => (1, 1),
        5 if site == 1 => (0, 1),
        6 if site == 1 => (0, 2),
        _ => (0, 0),
    }
}

fn diploid(copies: u16) -> GenotypeCall {
    GenotypeCall::diploid(Some(u16::from(copies == 2)), Some(copies.min(1)), false)
}

fn callset(local: u16, odd: Oddity) -> CallsetSubmission {
    let subject = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(local));
    let id = CallsetId(u64::from(local) + 1);
    let kind = PartitionKind::GermlineDiploid;
    let mut sub = CallsetSubmission::new(id, subject, ModalitySlot::SrsWgs, kind);
    for (i, &pos) in SITES.iter().enumerate() {
        let special = i == 1;
        if special && odd == Oddity::Missing && [3, 64, 69].contains(&local) {
            continue;
        }
        if special && odd == Oddity::InferredStar && local == 5 {
            continue;
        }
        // Real callsets cover the sites of their variants as well. The shortcut needs that.
        sub.ref_blocks.push(ReferenceBlockInterval {
            contig: CHR1,
            start_0based: pos,
            end_0based_excl: pos + 1,
            band: CallabilityBand::Band3HighPass,
            min_dp: 30,
            min_gq: 50,
            attrs: RefBlockAttrs::default(),
        });
        if special && odd == Oddity::Star && local == 8 {
            sub.records.push(record(pos, b"A", b"*", diploid(1)));
            continue;
        }
        if special && odd == Oddity::HaploidRegion && local == 10 {
            sub.ploidy_exceptions.push(PloidyInterval {
                contig: CHR1,
                start_0based: pos,
                end_0based_excl: pos + 1,
                exception: PloidyException::Haploid,
            });
        }
        if special && odd == Oddity::Haploid && local == 9 {
            let gt = GenotypeCall::haploid(Some(1));
            sub.records.push(record(pos, b"A", b"G", gt));
            continue;
        }
        let (first, second) = copies(local, i);
        for (alt, n) in [(b"G", first), (b"T", second)] {
            if n > 0 || (alt == b"G" && second == 0) {
                sub.records.push(record(pos, b"A", alt, diploid(n)));
            }
        }
    }
    if local == 5 && [Oddity::CoveredByDeletion, Oddity::InferredStar].contains(&odd) {
        let deletion = record(101, &[b'A'; 40], b"A", diploid(1));
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig: CHR1,
            start_0based: 102,
            end_0based_excl: 141,
            origin_allele: deletion.allele_uid,
            is_hom: false,
            called_ploidy: None,
        });
        sub.records.push(deletion);
    }
    sub
}

async fn store(dir: &std::path::Path, odd: Oddity, compacted: bool) -> WarptileEngine {
    let config = EngineConfig::default();
    let mut engine = WarptileEngine::open_local(dir, config).await.unwrap();
    for local in 0..SUBJECTS {
        engine.ingest_callset(callset(local, odd)).await.unwrap();
    }
    if odd == Oddity::SecondModality {
        let mut sub = callset(12, Oddity::None);
        sub.callset_id = CallsetId(1_000);
        sub.modality = ModalitySlot::HiFiWgs;
        sub.records.truncate(1);
        engine.ingest_callset(sub).await.unwrap();
    }
    if compacted {
        let stripes = engine.known_stripes();
        let force = CompactionOptions { force: true };
        engine.compact_stripes_batch(&stripes, force).await.unwrap();
    }
    if odd == Oddity::Deleted {
        engine.delete_callset(CallsetId(21)).unwrap();
    }
    engine.flush().await.unwrap();
    engine
}

fn answers(engine: &WarptileEngine) -> (Vec<GwasSite>, BatchPrsOutput) {
    let n = u16::try_from(engine.live_subjects(None).unwrap().len()).unwrap();
    // One complete trait, and one that every fifth subject lacks.
    let complete = (0..n).map(|i| Some((f64::from(i) * 1.3).sin())).collect();
    let partial = (0..n).map(|i| (i % 5 != 0).then(|| (f64::from(i) * 0.7).cos()));
    let traits = [complete, partial.collect()];
    let sites = engine
        .gwas_linear(&traits, GwasRegion::default(), None)
        .unwrap();
    let weights = sites.iter().zip(1_u32..);
    let weights = weights.map(|(s, i)| (s.allele_uid, f64::from(i) * 0.37));
    let score = BatchPrsTraitSpec {
        name: "score".to_owned(),
        weights: weights.collect(),
    };
    let scores = engine.score_prs_batch(&[score], None).unwrap();
    (sites, scores)
}

#[tokio::test]
async fn compacted_and_uncompacted_genotypes_give_equal_statistics() {
    for odd in ODDITIES {
        let dirs = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let hot = answers(&store(dirs[0].path(), odd, false).await);
        let cold = answers(&store(dirs[1].path(), odd, true).await);
        assert!(hot.0.len() >= SITES.len(), "{odd:?}");
        assert_eq!(hot, cold, "{odd:?}");
    }
}

#[tokio::test]
async fn statistics_of_a_fully_called_cohort_equal_direct_sums() {
    let dir = tempfile::tempdir().unwrap();
    let (sites, scores) = answers(&store(dir.path(), Oddity::None, true).await);
    let mut expected = vec![0.0; usize::from(SUBJECTS)];
    for (site, weight) in sites.iter().zip(1_u32..) {
        let index = SITES.iter().position(|&p| p == site.pos_0based).unwrap();
        let is_first =
            site.allele_uid == record(site.pos_0based, b"A", b"G", diploid(1)).allele_uid;
        let dosage = |local| {
            let (first, second) = copies(local, index);
            if is_first { first } else { second }
        };
        let (mut ac, mut xty) = (0, 0.0);
        for local in 0..SUBJECTS {
            ac += u64::from(dosage(local));
            xty += f64::from(dosage(local)) * (f64::from(local) * 1.3).sin();
            expected[usize::from(local)] += f64::from(weight) * 0.37 * f64::from(dosage(local));
        }
        let result = site.traits[0];
        let n = u64::from(SUBJECTS);
        assert_eq!((result.n, result.ac, result.an), (n, ac, 2 * n));
        assert!((result.xty - xty).abs() < 1e-9);
    }
    for (score, expected) in scores.scores.iter().zip(expected) {
        assert!((score[0] - expected).abs() < 1e-9);
    }
    assert!(scores.missing_genotypes.iter().all(|&n| n == 0));
}
