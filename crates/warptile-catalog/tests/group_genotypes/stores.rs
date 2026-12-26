//! Random stores for the counts of sample groups.

use std::collections::BTreeMap;

use fastrand::Rng;
use warptile_catalog::{CallsetSubmission, CompactionOptions, EngineConfig, WarptileEngine};
use warptile_core::{
    AlleleFlags, CallabilityBand, CallsetId, ContigId, ContigPloidyKind, GenotypeCall,
    GlobalSubjectId, MissingQuality, ModalitySlot, ParIntervals, PartitionKind, RefBlockAttrs,
    ReferenceBlockInterval, SexKaryotype, SpanningDeletionInterval, expected_ploidy,
};

use crate::oracle_model::{
    CHR1, CHRM, CHRX, CHRY, SnvRecordSpec, build_snv_record, make_del_uid, subj,
};

pub const SITES: [(ContigId, u32); 11] = [
    (CHR1, 100),
    (CHR1, 101),
    (CHR1, 5_000),
    (CHR1, 70_000),
    (CHRX, 500),
    (CHRX, 20_000),
    (CHRX, 71_000),
    (CHRY, 500),
    (CHRY, 20_000),
    (CHRM, 3),
    (CHRM, 900),
];
pub const ALTS: [&[u8]; 3] = [b"C", b"G", b"T"];
pub const TECHNOLOGIES: [ModalitySlot; 3] = [
    ModalitySlot::SrsWgs,
    ModalitySlot::SrsWes,
    ModalitySlot::HiFiWgs,
];

/// What a random store is made of.
#[derive(Debug, Clone, Copy)]
pub struct Shape {
    pub subjects: u16,
    /// Chance that a genotype is missing.
    pub missing: f64,
    pub technologies: usize,
    /// Haploid genotypes on the autosome, `*`, and deletions that reach over sites.
    pub oddities: bool,
    pub changes: bool,
}

pub fn karyotype(subject: GlobalSubjectId) -> SexKaryotype {
    match subject.0 % 7 {
        0 | 3 | 5 => SexKaryotype::XX,
        1 | 4 => SexKaryotype::XY,
        2 => SexKaryotype::XXY,
        _ => SexKaryotype::Unknown,
    }
}

pub fn config() -> EngineConfig {
    EngineConfig {
        par: ParIntervals {
            x_par: vec![(10_000, 70_000)],
            y_par: vec![(10_000, 70_000)],
        },
        contig_kinds: BTreeMap::from([
            (CHR1, ContigPloidyKind::Autosome),
            (CHRX, ContigPloidyKind::ChrX),
            (CHRY, ContigPloidyKind::ChrY),
            (CHRM, ContigPloidyKind::Mitochondrial),
        ]),
        ..EngineConfig::default()
    }
}

pub fn copies(subject: GlobalSubjectId, contig: ContigId, pos: u32) -> u8 {
    let of_store = config();
    let kind = of_store.contig_kinds[&contig];
    expected_ploidy(karyotype(subject), kind, pos, &of_store.par)
}

/// The genotypes of one callset.
pub fn callset(
    rng: &mut Rng,
    shape: Shape,
    id: u64,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
) -> CallsetSubmission {
    let kind = PartitionKind::GermlineDiploid;
    let mut sub = CallsetSubmission::new(CallsetId(id), subject, modality, kind);
    for (contig, pos) in SITES {
        let mut ploidy = copies(subject, contig, pos);
        if rng.f64() < shape.missing || ploidy == 0 {
            continue;
        }
        if shape.oddities && contig == CHR1 && rng.u8(..20) == 0 {
            ploidy = 1;
        }
        sub.ref_blocks.push(ReferenceBlockInterval {
            contig,
            start_0based: pos,
            end_0based_excl: pos + 1,
            band: CallabilityBand::Band3HighPass,
            min_dp: 30,
            min_gq: 50,
            attrs: RefBlockAttrs::default(),
        });
        // The first allele is common, the second one rare; the third is never seen.
        let mut draw = || match rng.u8(..20) {
            0..=4 => 1,
            5 => 2,
            6 if shape.oddities => 3,
            _ => 0,
        };
        let drawn: Vec<u16> = (0..ploidy).map(|_| draw()).collect();
        for allele in 1..=3_u16 {
            let n = drawn.iter().filter(|d| **d == allele).count();
            // Alleles that the subject does not have are listed at times, as in a cohort VCF.
            if n == 0 && rng.u8(..4) > 0 {
                continue;
            }
            let gt = if ploidy == 1 {
                GenotypeCall::haploid(Some(u16::from(n > 0)))
            } else {
                let (a, b) = (u16::from(n > 1), u16::from(n > 0));
                GenotypeCall::diploid(Some(a), Some(b), rng.bool())
            };
            let gq = [0, 1, 7, 19, 20, 21, 35, 60, 99][rng.usize(..9)];
            let mut record = build_snv_record(&SnvRecordSpec {
                contig,
                pos_0based: pos,
                alt: if allele == 3 {
                    b"*"
                } else {
                    ALTS[usize::from(allele) - 1]
                },
                gt,
                partition: kind,
                pass: rng.u8(..4) > 0,
                gq,
                dp: 30,
                alt_depth: None,
                somatic_vaf: None,
                ploidy_override: None,
            });
            if allele == 3 {
                record.flags = AlleleFlags::IS_SPANNING_DEL_STAR;
            }
            if rng.u8(..5) == 0 {
                record.gq = 0;
                record.missing = MissingQuality::GQ;
            }
            sub.records.push(record);
        }
    }
    if shape.oddities && rng.u8(..10) == 0 {
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig: CHR1,
            start_0based: 90,
            end_0based_excl: 101,
            origin_allele: make_del_uid(CHR1, 89, 12),
            is_hom: rng.bool(),
            called_ploidy: None,
        });
    }
    sub
}

/// The same history of callsets in a store with all technologies, and in one store for each.
pub struct Stores {
    pub all: WarptileEngine,
    pub single: Vec<(ModalitySlot, WarptileEngine)>,
}

impl Stores {
    pub async fn new(rng: &mut Rng, shape: Shape) -> Self {
        let new = || WarptileEngine::init_in_memory(config());
        let mut single = Vec::new();
        for technology in TECHNOLOGIES.into_iter().take(shape.technologies) {
            single.push((technology, new().await.unwrap()));
        }
        let mut out = Self {
            all: new().await.unwrap(),
            single,
        };
        let subjects = (0..shape.subjects).map(|local| match local % 5 {
            // Some words of the masks stay empty.
            4 => subj(1, 1_000 + local * 3),
            _ => subj(0, local),
        });
        let mut slots = Vec::new();
        for subject in subjects {
            for engine in out.engines() {
                engine
                    .register_subject_karyotype(subject, karyotype(subject))
                    .unwrap();
            }
            for nth in 0..shape.technologies {
                if shape.technologies == 1 || rng.u8(..3) > 0 {
                    slots.push((subject, nth));
                }
            }
        }
        rng.shuffle(&mut slots);
        let compact_at = [slots.len() / 2, slots.len() - 1];
        let mut id = 0;
        for (i, &(subject, nth)) in slots.iter().enumerate() {
            id += 1;
            let sub = callset(rng, shape, id, subject, TECHNOLOGIES[nth]);
            for engine in [&mut out.all, &mut out.single[nth].1] {
                engine.ingest_callset(sub.clone()).await.unwrap();
            }
            if compact_at.contains(&i) && (!shape.changes || rng.bool()) {
                out.compact().await;
            }
        }
        if shape.changes {
            for (i, &(subject, nth)) in slots.iter().enumerate() {
                let old = CallsetId(i as u64 + 1);
                match rng.u8(..10) {
                    0 => {
                        for engine in [&mut out.all, &mut out.single[nth].1] {
                            engine.delete_callset(old).unwrap();
                        }
                    }
                    1 => {
                        id += 1;
                        let sub = callset(rng, shape, id, subject, TECHNOLOGIES[nth]);
                        for engine in [&mut out.all, &mut out.single[nth].1] {
                            engine.replace_callset(old, sub.clone()).await.unwrap();
                        }
                    }
                    _ => {}
                }
            }
            if rng.u8(..4) == 0 {
                out.compact().await;
            }
        }
        out
    }

    fn engines(&mut self) -> impl Iterator<Item = &mut WarptileEngine> {
        let single = self.single.iter_mut().map(|(_, engine)| engine);
        std::iter::once(&mut self.all).chain(single)
    }

    async fn compact(&mut self) {
        for engine in self.engines() {
            let stripes = engine.known_stripes();
            let force = CompactionOptions { force: true };
            engine.compact_stripes_batch(&stripes, force).await.unwrap();
        }
    }
}
