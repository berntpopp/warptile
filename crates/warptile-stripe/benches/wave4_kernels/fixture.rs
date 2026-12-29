use super::{
    AllelePayload, AlleleUid, AssayScope, BandInterval, Bitmap, COMMON_SITE_COUNT, CallabilityBand,
    CallabilityPlane, ContigId, CoordSystemDigest, LocalSubjectId, LocusAnchor, ModalitySection,
    ModalitySlot, SITE_COUNT, SUBJECT_COUNT, SUBJECT_COUNT_U32, SitePlane, StarEntry,
    SubjectStripeId, SuperTile, SuperTileBuilder, SuperTileId, WindowId,
};

#[derive(Clone)]
pub(super) struct SplitMix64(pub(super) u64);

impl SplitMix64 {
    const fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_u32(&mut self, bound: u32) -> u32 {
        (self.next_u64() % u64::from(bound)) as u32
    }

    pub(super) fn next_unit_f64(&mut self) -> f64 {
        let bits = (self.next_u64() >> 48) as u16;
        f64::from(bits) / 65_536.0 - 0.5
    }
}

pub(super) struct Wave4Fixture {
    pub(super) stripe: SubjectStripeId,
    pub(super) modality: ModalitySlot,
    pub(super) tile: SuperTile,
    pub(super) wire: Vec<u8>,
    pub(super) dense_x: Vec<f64>,
    pub(super) common_uid: AlleleUid,
    pub(super) common_pos: u32,
    pub(super) rare_uid: AlleleUid,
    pub(super) rare_pos: u32,
}

fn build_callability(window: WindowId) -> CallabilityPlane {
    let win_start = window.start_pos_0based() as u32;
    let win_end = window.end_pos_0based() as u32;
    let mid = win_start + 32_768;
    let active: Bitmap = (0..SUBJECT_COUNT_U32).collect();
    let mut intervals = Vec::with_capacity(SUBJECT_COUNT + 256);
    for id in 0..SUBJECT_COUNT_U32 {
        let local = LocalSubjectId(id as u16);
        if id.is_multiple_of(50) {
            // Uncallable (~2%)
            continue;
        }
        if id.is_multiple_of(25) {
            intervals.push(BandInterval {
                local,
                start_0based: win_start,
                end_0based_excl: win_end,
                band: CallabilityBand::Band2Medium,
            });
        } else if id.is_multiple_of(16) {
            let dip_end = mid + ((id % 8) * 512 + 512);
            intervals.push(BandInterval {
                local,
                start_0based: win_start,
                end_0based_excl: mid,
                band: CallabilityBand::Band3HighPass,
            });
            intervals.push(BandInterval {
                local,
                start_0based: mid,
                end_0based_excl: dip_end,
                band: CallabilityBand::Band2Medium,
            });
            intervals.push(BandInterval {
                local,
                start_0based: dip_end,
                end_0based_excl: win_end,
                band: CallabilityBand::Band3HighPass,
            });
        } else {
            intervals.push(BandInterval {
                local,
                start_0based: win_start,
                end_0based_excl: win_end,
                band: CallabilityBand::Band3HighPass,
            });
        }
    }
    CallabilityPlane::build(window, &active, &intervals).unwrap()
}

fn build_common_sites(section: &mut ModalitySection, rng: &mut SplitMix64, dense_x: &mut [f64]) {
    // Two 32-site LD blocks (64 common sites, ~1,200 carriers/site) exercising LdDifflist.
    for block_idx in 0..2_usize {
        let mut anchor = Bitmap::new();
        for s in 0..SUBJECT_COUNT_U32 {
            if rng.next_u32(1000) < 295 {
                anchor.add(s);
            }
        }
        for offset in 0..32_usize {
            let site_idx = block_idx * 32 + offset;
            let mut carriers = anchor.clone();
            if offset > 0 {
                for _ in 0..24 {
                    let s = rng.next_u32(SUBJECT_COUNT_U32);
                    if carriers.contains(s) {
                        carriers.remove(s);
                    } else {
                        carriers.add(s);
                    }
                }
            }
            let mut hom_alt = Bitmap::new();
            let row_off = site_idx * SUBJECT_COUNT;
            for (rank, s) in carriers.iter().enumerate() {
                let is_hom = rank.is_multiple_of(8);
                if is_hom {
                    hom_alt.add(s);
                    dense_x[row_off + s as usize] = 2.0;
                } else {
                    dense_x[row_off + s as usize] = 1.0;
                }
            }
            let phased = carriers.clone();
            let pass = carriers.clone();
            section.sites.push(
                SitePlane::new(site_idx as u32, carriers, hom_alt, phased, pass, vec![]).unwrap(),
            );
        }
    }
}

fn build_rare_sites(section: &mut ModalitySection, rng: &mut SplitMix64, dense_x: &mut [f64]) {
    for site_idx in COMMON_SITE_COUNT..SITE_COUNT {
        let rare_ord = site_idx - COMMON_SITE_COUNT;
        let k_target = if rare_ord < 128 {
            1
        } else if rare_ord < 288 {
            8
        } else {
            48
        };
        let mut carriers = Bitmap::new();
        while (carriers.cardinality() as usize) < k_target {
            carriers.add(rng.next_u32(SUBJECT_COUNT_U32));
        }
        let mut hom_alt = Bitmap::new();
        let mut gq_bins = Vec::with_capacity(k_target);
        let row_off = site_idx * SUBJECT_COUNT;
        for (rank, s) in carriers.iter().enumerate() {
            let is_hom = k_target >= 8 && rank.is_multiple_of(16);
            if is_hom {
                hom_alt.add(s);
                dense_x[row_off + s as usize] = 2.0;
            } else {
                dense_x[row_off + s as usize] = 1.0;
            }
            gq_bins.push(10 + (rank % 5) as u8);
        }
        let phased = carriers.clone();
        let pass = carriers.clone();
        section.sites.push(
            SitePlane::new(site_idx as u32, carriers, hom_alt, phased, pass, gq_bins).unwrap(),
        );
    }
}

pub(super) fn build_wave4_fixture() -> Wave4Fixture {
    let mut rng = SplitMix64(0x0004_0960_0512);
    let window = WindowId {
        contig: ContigId(1),
        window_idx: 20,
    };
    let win_start = window.start_pos_0based() as u32;
    let stripe = SubjectStripeId(0);
    let modality = ModalitySlot::SrsWgs;
    let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
    let coord = CoordSystemDigest::from_descriptor("GRCh38.p14");

    let mut builder = SuperTileBuilder::with_allele_capacity(tile_id, SITE_COUNT);
    let common_target = 20_usize;
    let rare_target = 300_usize;
    let mut common_uid = None;
    let mut common_pos = 0_u32;
    let mut rare_uid = None;
    let mut rare_pos = 0_u32;

    for i in 0..SITE_COUNT {
        let pos = win_start + (i as u32) * 120;
        let alt: &[u8] = match i % 3 {
            0 => b"C",
            1 => b"G",
            _ => b"T",
        };
        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        };
        let uid = AlleleUid::compute(coord, &anchor, &payload);
        let idx = builder.add_allele(uid, pos).unwrap();
        assert_eq!(idx, i as u32);
        if i == common_target {
            common_uid = Some(uid);
            common_pos = pos;
        }
        if i == rare_target {
            rare_uid = Some(uid);
            rare_pos = pos;
        }
    }

    let callability = build_callability(window);
    let mut section = ModalitySection::new(stripe, modality, callability);
    let mut dense_x = vec![0.0_f64; SITE_COUNT * SUBJECT_COUNT];
    build_common_sites(&mut section, &mut rng, &mut dense_x);
    build_rare_sites(&mut section, &mut rng, &mut dense_x);
    section.stars.push(StarEntry {
        pos_0based: common_pos,
        star_het: (0..32_u32).collect(),
        star_hom: Bitmap::new(),
    });
    section.stars.push(StarEntry {
        pos_0based: rare_pos,
        star_het: (64..96_u32).collect(),
        star_hom: Bitmap::new(),
    });

    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();
    let tile = builder.build().unwrap();
    let wire = tile.encode_wire().unwrap();

    Wave4Fixture {
        stripe,
        modality,
        tile,
        wire,
        dense_x,
        common_uid: common_uid.unwrap(),
        common_pos,
        rare_uid: rare_uid.unwrap(),
        rare_pos,
    }
}
