//! Shared test universe, allele builders, and submodules for the differential oracle suite.

pub mod adversarial_core;
pub mod adversarial_safety;
pub mod adversarial_safety_records;
pub mod assert_analytics;
pub mod assertions;
pub mod batches;
pub mod ops;
pub mod ops_exec;
pub mod ops_versions;
pub mod oracle;
pub mod oracle_query;

use std::collections::BTreeMap;

use warptile_catalog::{ConsequenceClass, EngineConfig, QueryPolicy};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CONSEQUENCE_CLASS_COUNT, CallabilityBand,
    CapsuleVariantRecord, CatalogEpochId, ContigId, ContigPloidyKind, CoordSystemDigest, FieldId,
    GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor, LogMicroVaf, ModalitySlot,
    ParIntervals, PartitionKind, PhaseInfo, PloidyException, SubjectStripeId, SuperTileId,
    WindowId,
};

/// Autosomal test contig.
pub const CHR1: ContigId = ContigId(1);
/// X chromosome test contig (`PAR` + `non-PAR`).
pub const CHRX: ContigId = ContigId(23);
/// Y chromosome test contig (`PAR` + `non-PAR`).
pub const CHRY: ContigId = ContigId(24);
/// Mitochondrial test contig.
pub const CHRM: ContigId = ContigId(25);

/// All nine canonical functional consequence variants supported by `ConsequenceClass`.
pub const ALL_CONSEQUENCES: [ConsequenceClass; CONSEQUENCE_CLASS_COUNT] = ConsequenceClass::ALL;

/// Detached column fields exercised by the state machine.
pub const TRACKED_FIELDS: [FieldId; 4] = [
    FieldId::GQ,
    FieldId::DP,
    FieldId::VAF,
    FieldId::ANNOTATION_BASE,
];

/// One probe coordinate and its two canonical SNV alt alleles (`A->C`, `A->G`).
#[derive(Debug, Clone, Copy)]
pub struct ProbeLocus {
    pub contig: ContigId,
    pub pos_0based: u32,
    pub alt_c: AlleleUid,
    pub alt_g: AlleleUid,
}

impl ProbeLocus {
    /// Returns the `AlleleUid` for alt index `0` (`C`) or `1` (`G`).
    #[must_use]
    pub const fn allele(self, alt_idx: u8) -> AlleleUid {
        if alt_idx == 0 { self.alt_c } else { self.alt_g }
    }

    /// Returns the alt base slice for alt index `0` (`C`) or `1` (`G`).
    #[must_use]
    pub const fn alt_bases(alt_idx: u8) -> &'static [u8] {
        if alt_idx == 0 { b"C" } else { b"G" }
    }
}

/// Fixed multi-contig, multi-window, multi-stripe differential test universe.
#[derive(Debug, Clone)]
pub struct Universe {
    pub subjects: Vec<GlobalSubjectId>,
    pub stripes: Vec<SubjectStripeId>,
    pub loci: Vec<ProbeLocus>,
    pub windows: Vec<WindowId>,
    pub par: ParIntervals,
    pub contig_kinds: BTreeMap<ContigId, ContigPloidyKind>,
}

impl Universe {
    /// Every probed allele of `window`, carried or not, by position and allele.
    pub fn listed_alleles(&self, window: WindowId) -> Vec<AlleleUid> {
        let mut alleles: Vec<(u32, AlleleUid)> = self
            .loci
            .iter()
            .filter(|l| WindowId::from_linear_pos(l.contig, l.pos_0based).0 == window)
            .flat_map(|l| [(l.pos_0based, l.alt_c), (l.pos_0based, l.alt_g)])
            .collect();
        alleles.sort_unstable();
        alleles.into_iter().map(|(_, uid)| uid).collect()
    }

    /// Constructs the default state-machine universe spanning:
    /// - stripes `0` and `1` with `LocalSubjectId` edge cases `0` and `65_535`,
    /// - windows `0`, `1`, and `2` (`64 kb` boundaries at `65_536` and `131_072`),
    /// - `Autosome`, `ChrX` (`PAR` `[10_000, 70_000)` + `non-PAR`), and `ChrY`.
    #[must_use]
    pub fn standard() -> Self {
        let s0 = SubjectStripeId(0);
        let s1 = SubjectStripeId(1);
        let s256 = SubjectStripeId(256);
        let subjects = vec![
            subj(0, 0),
            subj(0, 1),
            subj(0, 2),
            subj(0, 3),
            subj(0, u16::MAX),
            subj(1, 0),
            subj(1, 42),
            subj(1, u16::MAX),
            subj(256, 0),
            subj(256, u16::MAX),
        ];
        let stripes = vec![s0, s1, s256];

        let coords: [(ContigId, u32); 12] = [
            (CHR1, 5_000),
            (CHR1, 65_530),
            (CHR1, 65_540),
            (CHR1, 131_070),
            (CHR1, 131_075),
            (CHRX, 5_000),
            (CHRX, 65_530),
            (CHRX, 65_540),
            (CHRX, 70_010),
            (CHRX, 131_075),
            (CHRY, 65_530),
            (CHRY, 70_010),
        ];
        let loci: Vec<ProbeLocus> = coords
            .into_iter()
            .map(|(contig, pos)| ProbeLocus {
                contig,
                pos_0based: pos,
                alt_c: make_snv_uid(contig, pos, b"C"),
                alt_g: make_snv_uid(contig, pos, b"G"),
            })
            .collect();

        let windows = vec![
            WindowId {
                contig: CHR1,
                window_idx: 0,
            },
            WindowId {
                contig: CHR1,
                window_idx: 1,
            },
            WindowId {
                contig: CHR1,
                window_idx: 2,
            },
            WindowId {
                contig: CHRX,
                window_idx: 0,
            },
            WindowId {
                contig: CHRX,
                window_idx: 1,
            },
            WindowId {
                contig: CHRX,
                window_idx: 2,
            },
            WindowId {
                contig: CHRY,
                window_idx: 0,
            },
            WindowId {
                contig: CHRY,
                window_idx: 1,
            },
        ];

        let par = ParIntervals {
            x_par: vec![(10_000, 70_000)],
            y_par: vec![(10_000, 70_000)],
        };
        let mut contig_kinds = BTreeMap::new();
        contig_kinds.insert(CHR1, ContigPloidyKind::Autosome);
        contig_kinds.insert(CHRX, ContigPloidyKind::ChrX);
        contig_kinds.insert(CHRY, ContigPloidyKind::ChrY);

        Self {
            subjects,
            stripes,
            loci,
            windows,
            par,
            contig_kinds,
        }
    }

    /// Builds an [`EngineConfig`] matching this universe.
    #[must_use]
    pub fn engine_config(&self) -> EngineConfig {
        EngineConfig {
            epoch: CatalogEpochId(0),
            par: self.par.clone(),
            contig_kinds: self.contig_kinds.clone(),
            policy: QueryPolicy {
                min_ref_band: CallabilityBand::Band2Medium,
                min_dp: 10,
            },
            commit_retries: 8,
            ..EngineConfig::default()
        }
    }

    /// Super-Tiles tracked for detached column swaps (covering stripe groups 0 and 1).
    #[must_use]
    pub fn tracked_super_tiles(&self) -> Vec<SuperTileId> {
        let s0 = SubjectStripeId(0);
        let s256 = SubjectStripeId(256);
        let mut tiles: Vec<SuperTileId> = self
            .windows
            .iter()
            .take(4)
            .map(|&w| SuperTileId::from_window_and_stripe(w, s0))
            .collect();
        tiles.push(SuperTileId::from_window_and_stripe(self.windows[0], s256));
        tiles.push(SuperTileId::from_window_and_stripe(self.windows[3], s256));
        tiles
    }
}

/// Canonical coordinate-system digest shared by all test alleles.
#[must_use]
pub fn test_coord_system() -> CoordSystemDigest {
    CoordSystemDigest::from_descriptor("GRCh38-warptile-oracle")
}

/// Constructs a [`GlobalSubjectId`] from `(stripe, local)`.
#[must_use]
pub const fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

/// Computes a canonical SNV [`AlleleUid`] with `REF = A` and `ALT = alt`.
#[must_use]
pub fn make_snv_uid(contig: ContigId, pos_0based: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(test_coord_system(), &anchor, &payload)
}

/// Computes a canonical deletion [`AlleleUid`] anchored at `(contig, pos_0based)` of length `ref_len`.
#[must_use]
pub fn make_del_uid(contig: ContigId, pos_0based: u32, ref_len: u32) -> AlleleUid {
    let len = ref_len.max(2);
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: vec![b'A'; usize::try_from(len).unwrap_or(2)],
        alt_bases: b"A".to_vec(),
    };
    AlleleUid::compute(test_coord_system(), &anchor, &payload)
}

/// Parameters for constructing a [`CapsuleVariantRecord`] for an SNV.
#[derive(Debug, Clone)]
pub struct SnvRecordSpec {
    pub contig: ContigId,
    pub pos_0based: u32,
    pub alt: &'static [u8],
    pub gt: GenotypeCall,
    pub partition: PartitionKind,
    pub pass: bool,
    pub gq: u8,
    pub dp: u32,
    pub alt_depth: Option<u32>,
    pub somatic_vaf: Option<LogMicroVaf>,
    pub ploidy_override: Option<PloidyException>,
}

/// Builds a [`CapsuleVariantRecord`] from `spec`.
#[must_use]
pub fn build_snv_record(spec: &SnvRecordSpec) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: spec.contig,
        pos_0based: spec.pos_0based,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: spec.alt.to_vec(),
    };
    let allele_uid = AlleleUid::compute(test_coord_system(), &anchor, &payload);
    let filter = if spec.pass {
        vec!["PASS".to_owned()]
    } else {
        vec!["LowQual".to_owned()]
    };
    CapsuleVariantRecord {
        allele_uid,
        anchor,
        payload,
        flags: AlleleFlags::IS_SNV,
        partition: spec.partition,
        gt: spec.gt.clone(),
        phase: PhaseInfo::default(),
        filter,
        gq: spec.gq,
        dp: spec.dp,
        alt_depth: spec.alt_depth,
        somatic_vaf: spec.somatic_vaf,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: Some(60.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: spec.ploidy_override,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

/// Maps an index `0..8` to a [`ModalitySlot`].
#[must_use]
pub const fn modality_from_idx(idx: usize) -> ModalitySlot {
    ModalitySlot::ALL[idx % 8]
}
