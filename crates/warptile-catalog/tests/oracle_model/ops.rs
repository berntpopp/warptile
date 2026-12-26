//! Randomized `proptest` state-machine operation types and strategies.
//!
//! Execution against `WarptileEngine` and `ReferenceOracle` lives in [`super::ops_exec`].

use proptest::prelude::*;
use warptile_core::{CallabilityBand, GenotypeCall, PloidyException, SexKaryotype};

/// Genotype pattern for a generated variant record.
#[derive(Debug, Clone, Copy)]
pub enum GtPattern {
    HetUnphased,
    HetPhased,
    HomAltUnphased,
    HomAltPhased,
    HaploidAlt,
    HomRefWithAltDepth {
        alt_depth: u8,
        dp: u16,
    },
    HaploidRef,
    /// `0/1/1`: two copies in a triploid genotype.
    TriploidTwoAlt,
    Missing,
}

impl GtPattern {
    /// Expands this pattern into `(GenotypeCall, dp, optional alt_depth)`.
    #[must_use]
    pub fn to_genotype_and_depth(self) -> (GenotypeCall, u32, Option<u32>) {
        match self {
            Self::HetUnphased => (GenotypeCall::diploid(Some(0), Some(1), false), 30, None),
            Self::HetPhased => (GenotypeCall::diploid(Some(0), Some(1), true), 30, None),
            Self::HomAltUnphased => (GenotypeCall::diploid(Some(1), Some(1), false), 30, None),
            Self::HomAltPhased => (GenotypeCall::diploid(Some(1), Some(1), true), 30, None),
            Self::HaploidAlt => (GenotypeCall::haploid(Some(1)), 25, None),
            Self::HomRefWithAltDepth { alt_depth, dp } => (
                GenotypeCall::hom_ref(false),
                u32::from(dp),
                Some(u32::from(alt_depth)),
            ),
            Self::HaploidRef => (GenotypeCall::haploid(Some(0)), 25, None),
            Self::TriploidTwoAlt => {
                let mut gt = GenotypeCall::diploid(Some(1), Some(1), false);
                gt.alleles.insert(0, Some(0));
                (gt, 30, None)
            }
            Self::Missing => (GenotypeCall::diploid(None, None, false), 0, None),
        }
    }
}

/// One generated record inside a germline callset.
#[derive(Debug, Clone)]
pub struct RecordGen {
    pub locus_idx: usize,
    /// `0` and `1` select an `ALT` base, `2` an explicit `*` allele.
    pub alt_idx: u8,
    pub gt: GtPattern,
    pub pass: bool,
    pub gq: u8,
    pub ploidy_override: Option<PloidyException>,
}

/// One generated reference block interval (may cross `64 kb` window boundaries).
#[derive(Debug, Clone)]
pub struct RefBlockGen {
    pub contig_idx: usize,
    pub span_kind: u8,
    pub band: CallabilityBand,
}

/// One generated spanning deletion interval (including multi-window `0 -> 1 -> 2` deletions).
#[derive(Debug, Clone)]
pub struct StarGen {
    pub contig_idx: usize,
    pub span_kind: u8,
    pub is_hom: bool,
}

/// One generated explicit sub-threshold witness.
#[derive(Debug, Clone)]
pub struct WitnessGen {
    pub locus_idx: usize,
    pub alt_idx: u8,
    pub ad_alt: u16,
    pub dp: u16,
    pub vaf_bps: u16,
}

/// One generated explicit ploidy exception interval.
#[derive(Debug, Clone)]
pub struct PloidyGen {
    pub contig_idx: usize,
    pub span_kind: u8,
    pub exception: PloidyException,
}

/// Full generated payload for a germline callset ingestion or `v1 -> v2` replacement.
#[derive(Debug, Clone)]
pub struct GermlinePayloadGen {
    pub records: Vec<RecordGen>,
    pub ref_blocks: Vec<RefBlockGen>,
    pub stars: Vec<StarGen>,
    pub witnesses: Vec<WitnessGen>,
    pub ploidy_exceptions: Vec<PloidyGen>,
}

/// One generated somatic call (`PartitionKind::SomaticDisjoint`).
#[derive(Debug, Clone)]
pub struct SomaticCallGen {
    pub locus_idx: usize,
    pub alt_idx: u8,
    pub vaf_byte: u8,
}

/// Generated `ModalityQcState` toggle for one `(window, modality)`.
#[derive(Debug, Clone)]
pub struct QcToggleGen {
    pub window_idx: usize,
    pub modality_idx: usize,
    pub mappability_fail_mask: u8,
    pub site_fail_mask: u8,
    pub resolution_pass_mask: u8,
}

/// State-machine operations applied simultaneously to `WarptileEngine` and `ReferenceOracle`.
#[derive(Debug, Clone)]
pub enum Op {
    SetKaryotype {
        subject_idx: usize,
        karyotype: SexKaryotype,
    },
    IngestOrReplaceGermline {
        subject_idx: usize,
        modality_idx: usize,
        payload: GermlinePayloadGen,
    },
    IngestOrReplaceSomatic {
        subject_idx: usize,
        modality_idx: usize,
        calls: Vec<SomaticCallGen>,
        attach_decoy_germline_fields: bool,
    },
    DeleteCallset {
        subject_idx: usize,
        modality_idx: usize,
        somatic: bool,
    },
    ShredSubject {
        subject_idx: usize,
    },
    SetAssayScope {
        modality_idx: usize,
        scope_kind: u8,
    },
    SetModalitySiteQc(QcToggleGen),
    SetQueryPolicy {
        min_ref_band: CallabilityBand,
        min_dp: u32,
    },
    SwapDetachedColumn {
        tile_idx: usize,
        field_idx: usize,
        payload: Vec<u8>,
    },
    SetAlleleConsequence {
        locus_idx: usize,
        alt_idx: u8,
        consequence_mask: u16,
    },
    CompactStripe {
        stripe_idx: usize,
        force: bool,
    },
    /// Compacts every stripe and stores window summaries, which later operations may outdate.
    WriteSummaries,
    Flush,
}

pub fn arb_karyotype() -> impl Strategy<Value = SexKaryotype> {
    prop_oneof![
        Just(SexKaryotype::XX),
        Just(SexKaryotype::XY),
        Just(SexKaryotype::XO),
        Just(SexKaryotype::XXY),
        Just(SexKaryotype::XYY),
        Just(SexKaryotype::Unknown),
    ]
}

fn arb_band() -> impl Strategy<Value = CallabilityBand> {
    prop_oneof![
        Just(CallabilityBand::Band0Uncallable),
        Just(CallabilityBand::Band1Low),
        Just(CallabilityBand::Band2Medium),
        Just(CallabilityBand::Band3HighPass),
    ]
}

fn arb_ploidy_exception() -> impl Strategy<Value = PloidyException> {
    prop_oneof![
        Just(PloidyException::ZeroCopy),
        Just(PloidyException::Haploid),
        Just(PloidyException::Diploid),
    ]
}

fn arb_gt_pattern() -> impl Strategy<Value = GtPattern> {
    prop_oneof![
        3 => Just(GtPattern::HetUnphased),
        2 => Just(GtPattern::HetPhased),
        3 => Just(GtPattern::HomAltUnphased),
        1 => Just(GtPattern::HomAltPhased),
        2 => Just(GtPattern::HaploidAlt),
        2 => (0_u8..=4, prop_oneof![Just(10_u16), Just(30), Just(100)])
            .prop_map(|(alt_depth, dp)| GtPattern::HomRefWithAltDepth { alt_depth, dp }),
        1 => Just(GtPattern::HaploidRef),
        1 => Just(GtPattern::TriploidTwoAlt),
        1 => Just(GtPattern::Missing),
    ]
}

fn arb_record_gen() -> impl Strategy<Value = RecordGen> {
    (
        0_usize..12,
        0_u8..3,
        arb_gt_pattern(),
        any::<bool>(),
        prop_oneof![Just(0_u8), Just(15), Just(25), Just(40)],
        prop::option::weighted(0.2, arb_ploidy_exception()),
    )
        .prop_map(
            |(locus_idx, alt_idx, gt, pass, gq, ploidy_override)| RecordGen {
                locus_idx,
                alt_idx,
                gt,
                pass,
                gq,
                ploidy_override,
            },
        )
}

pub fn arb_germline_payload() -> impl Strategy<Value = GermlinePayloadGen> {
    (
        prop::collection::vec(arb_record_gen(), 0..=4),
        prop::collection::vec(
            (0_usize..3, 0_u8..8, arb_band()).prop_map(|(contig_idx, span_kind, band)| {
                RefBlockGen {
                    contig_idx,
                    span_kind,
                    band,
                }
            }),
            0..=3,
        ),
        prop::collection::vec(
            (0_usize..3, 0_u8..8, any::<bool>()).prop_map(|(contig_idx, span_kind, is_hom)| {
                StarGen {
                    contig_idx,
                    span_kind,
                    is_hom,
                }
            }),
            0..=2,
        ),
        prop::collection::vec(
            (
                0_usize..12,
                0_u8..2,
                prop_oneof![Just(1_u16), Just(2), Just(4)],
                prop_oneof![Just(20_u16), Just(50), Just(100)],
                prop_oneof![Just(100_u16), Just(299), Just(300), Just(500)],
            )
                .prop_map(|(locus_idx, alt_idx, ad_alt, dp, vaf_bps)| WitnessGen {
                    locus_idx,
                    alt_idx,
                    ad_alt,
                    dp,
                    vaf_bps,
                }),
            0..=2,
        ),
        prop::collection::vec(
            (0_usize..3, 0_u8..8, arb_ploidy_exception()).prop_map(
                |(contig_idx, span_kind, exception)| PloidyGen {
                    contig_idx,
                    span_kind,
                    exception,
                },
            ),
            0..=2,
        ),
    )
        .prop_map(
            |(records, ref_blocks, stars, witnesses, ploidy_exceptions)| GermlinePayloadGen {
                records,
                ref_blocks,
                stars,
                witnesses,
                ploidy_exceptions,
            },
        )
}

/// Strategy producing an [`Op`] that adds, replaces or removes data of one of the `subjects`.
pub fn arb_people_op(subjects: Vec<usize>) -> impl Strategy<Value = Op> {
    let subject = prop::sample::select(subjects);
    prop_oneof![
        2 => (subject.clone(), arb_karyotype()).prop_map(|(subject_idx, karyotype)| Op::SetKaryotype {
            subject_idx,
            karyotype,
        }),
        8 => (subject.clone(), 0_usize..8, arb_germline_payload()).prop_map(
            |(subject_idx, modality_idx, payload)| Op::IngestOrReplaceGermline {
                subject_idx,
                modality_idx,
                payload,
            },
        ),
        3 => (
            subject.clone(),
            0_usize..8,
            prop::collection::vec(
                (0_usize..12, 0_u8..2, 1_u8..=255).prop_map(|(locus_idx, alt_idx, vaf_byte)| {
                    SomaticCallGen {
                        locus_idx,
                        alt_idx,
                        vaf_byte,
                    }
                }),
                1..=3,
            ),
            any::<bool>(),
        )
            .prop_map(
                |(subject_idx, modality_idx, calls, attach_decoy_germline_fields)| {
                    Op::IngestOrReplaceSomatic {
                        subject_idx,
                        modality_idx,
                        calls,
                        attach_decoy_germline_fields,
                    }
                },
            ),
        3 => (subject.clone(), 0_usize..8, any::<bool>()).prop_map(
            |(subject_idx, modality_idx, somatic)| Op::DeleteCallset {
                subject_idx,
                modality_idx,
                somatic,
            },
        ),
        1 => subject.prop_map(|subject_idx| Op::ShredSubject { subject_idx }),
    ]
}

/// Strategy producing one randomized state-machine [`Op`].
pub fn arb_op() -> impl Strategy<Value = Op> {
    prop_oneof![
        17 => arb_people_op((0..10).collect()),
        2 => (0_usize..8, 0_u8..5).prop_map(|(modality_idx, scope_kind)| Op::SetAssayScope {
            modality_idx,
            scope_kind,
        }),
        3 => (0_usize..8, 0_usize..8, 0_u8..8, 0_u8..8, 0_u8..8).prop_map(
            |(
                window_idx,
                modality_idx,
                mappability_fail_mask,
                site_fail_mask,
                resolution_pass_mask,
            )| {
                Op::SetModalitySiteQc(QcToggleGen {
                    window_idx,
                    modality_idx,
                    mappability_fail_mask,
                    site_fail_mask,
                    resolution_pass_mask,
                })
            },
        ),
        1 => (arb_band(), prop_oneof![Just(1_u32), Just(10), Just(25)]).prop_map(
            |(min_ref_band, min_dp)| Op::SetQueryPolicy {
                min_ref_band,
                min_dp,
            },
        ),
        2 => (
            0_usize..6,
            0_usize..4,
            prop::collection::vec(any::<u8>(), 0..=24),
        )
            .prop_map(|(tile_idx, field_idx, payload)| Op::SwapDetachedColumn {
                tile_idx,
                field_idx,
                payload,
            }),
        2 => (0_usize..12, 0_u8..2, 0_u16..1024).prop_map(
            |(locus_idx, alt_idx, consequence_mask)| Op::SetAlleleConsequence {
                locus_idx,
                alt_idx,
                consequence_mask,
            },
        ),
        3 => (0_usize..3, any::<bool>()).prop_map(|(stripe_idx, force)| Op::CompactStripe {
            stripe_idx,
            force,
        }),
        2 => Just(Op::WriteSummaries),
        2 => Just(Op::Flush),
    ]
}

/// Strategy producing a sequence of state-machine operations.
pub fn arb_op_sequence(min_len: usize, max_len: usize) -> impl Strategy<Value = Vec<Op>> {
    prop::collection::vec(arb_op(), min_len..=max_len)
}
