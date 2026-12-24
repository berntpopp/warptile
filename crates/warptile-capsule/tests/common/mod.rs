//! Shared fixtures for `warptile-capsule` integration tests.
#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::missing_panics_doc
)]

use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, ExtTagValue, GenotypeCall, GlobalSubjectId, LocalAlleleProjection,
    LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo, ReferenceBlockInterval,
    SpanningDeletionInterval, SubthresholdWitness,
};

pub fn coord() -> CoordSystemDigest {
    CoordSystemDigest::from_descriptor("seqcol:GRCh38")
}

pub fn basic_record(
    contig: u16,
    pos: u32,
    ref_bases: &[u8],
    alt_bases: &[u8],
    gt: GenotypeCall,
) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(contig),
        pos_0based: pos,
        ref_len: u32::try_from(ref_bases.len()).unwrap(),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: ref_bases.to_vec(),
        alt_bases: alt_bases.to_vec(),
    };
    let flags = if ref_bases.len() == 1 && alt_bases.len() == 1 {
        AlleleFlags::IS_SNV
    } else {
        AlleleFlags::empty()
    };
    CapsuleVariantRecord {
        allele_uid: AlleleUid::compute(coord(), &anchor, &payload),
        anchor,
        payload,
        flags,
        partition: PartitionKind::GermlineDiploid,
        phase: PhaseInfo {
            phased: gt.phased,
            ..PhaseInfo::default()
        },
        gt,
        filter: vec!["PASS".to_owned()],
        gq: 50,
        dp: 30,
        alt_depth: Some(14),
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

/// A record exercising every lossless clinical field.
pub fn rich_record(contig: u16, pos: u32, seed: u32) -> CapsuleVariantRecord {
    let gt = GenotypeCall::diploid(Some(0), Some(2), true);
    let mut rec = basic_record(contig, pos, b"ACGT", b"A", gt.clone());
    rec.source_alt_index = 2;
    rec.phase = PhaseInfo {
        phased: true,
        phase_set: Some(pos.saturating_sub(100)),
        psl: vec![pos, pos + 7],
        pso: vec![0, 1],
    };
    rec.filter = vec!["LowQual".to_owned(), "StrandBias".to_owned()];
    rec.gq = u8::try_from(seed % 99).unwrap();
    rec.dp = 40 + seed % 17;
    rec.local_alleles = Some(
        LocalAlleleProjection::derive_from_global(
            &gt,
            &[20, 0, 18, 2],
            &[90, 60, 70, 0, 10, 80, 55, 65, 75, 99],
        )
        .unwrap(),
    );
    rec.record_id = Some(format!("rs{}", 1000 + seed));
    rec.qual = Some(37.25 + f32::from(u16::try_from(seed % 100).unwrap()));
    rec.m5mc = Some(17);
    rec.m5hmc = Some(3);
    rec.somatic_vaf = Some(warptile_core::LogMicroVaf::from_fraction(0.12));
    rec.heteroplasmy = Some(warptile_core::LogHeteroplasmy(9));
    rec.ploidy_override = Some(warptile_core::PloidyException::Haploid);
    rec.ext_tags = vec![
        ("XI".to_owned(), ExtTagValue::Int(-42)),
        ("XF".to_owned(), ExtTagValue::Float(0.125)),
        ("XS".to_owned(), ExtTagValue::Str("vendor|tag".to_owned())),
        ("XB".to_owned(), ExtTagValue::Flag),
        ("XV".to_owned(), ExtTagValue::IntVec(vec![1, -2, 3])),
        ("XW".to_owned(), ExtTagValue::FloatVec(vec![0.5, 1.5])),
    ];
    rec
}

pub fn ref_block(
    contig: u16,
    start: u32,
    end: u32,
    band: CallabilityBand,
) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig: ContigId(contig),
        start_0based: start,
        end_0based_excl: end,
        band,
        min_dp: 12,
        min_gq: 35,
        attrs: warptile_core::RefBlockAttrs::default(),
    }
}

pub fn span(contig: u16, start: u32, end: u32, origin: AlleleUid) -> SpanningDeletionInterval {
    SpanningDeletionInterval {
        contig: ContigId(contig),
        start_0based: start,
        end_0based_excl: end,
        is_hom: false,
        origin_allele: origin,
        called_ploidy: None,
    }
}

pub fn witness(contig: u16, pos: u32, uid: AlleleUid) -> SubthresholdWitness {
    SubthresholdWitness {
        allele_uid: uid,
        contig: ContigId(contig),
        pos_0based: pos,
        ad_alt: 3,
        dp: 60,
        vaf_bps: 500,
    }
}

pub fn empty_capsule(mode: CapsuleMode) -> WarpCapsuleData {
    let mut data = WarpCapsuleData::new(
        CallsetId(0xC0FF_EE00),
        GlobalSubjectId(0x0001_0042),
        ModalitySlot::HiFiWgs,
        mode,
    );
    data.header_template_sha256 = [0xAB; 32];
    "NA12878".clone_into(&mut data.provenance.sample_name);
    "VCFv4.5".clone_into(&mut data.provenance.header_version);
    data
}

/// Deterministic pseudo-random `ACGT` sequence.
pub fn pseudo_random_bases(len: usize, mut state: u64) -> Vec<u8> {
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[usize::try_from(state >> 62).unwrap()]
        })
        .collect()
}
