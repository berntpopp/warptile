//! Unit tests for streaming BGEN & PGEN audit hardening (H5, M7):
//! - H5: `chrX` O(1) run-encoded `PloidyFact` per 64-kb window, PAR1 transition split, autosome
//!   haploid non-bleed across gaps, and dual-axis ref-block sealing budget accounting.
//! - M7: Streaming PGEN `vrtype 1` + `0x10` phase + `0x60` present dosage, LD `vrtype 2`/`3`,
//!   `0x20` sparse dosage, `0x40` dense dosage, `vrtype 5` parity vs `decode_pgen_variant_imputed_dosages`.
//! - M7: Streaming PGEN across the `65,536`-variant vblock boundary (`65,540` variants).
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::format_push_string
)]

use std::collections::BTreeMap;
use std::fs;

use tempfile::tempdir;
use warptile_capsule::HeaderTemplateStore;
use warptile_catalog::Fact;
use warptile_core::{SexKaryotype, StorageProfile};

use crate::bgen::{BgenGenotypeProb, BgenVariantRecord};
use crate::bgen_stream::stream_bgen_file;
use crate::bgen_write::{BgenCompression, write_bgen_v12_with_compression};
use crate::contig::ContigRegistry;
use crate::pgen::{
    PGEN_VRTYPE_DOSAGE_DENSE, PGEN_VRTYPE_DOSAGE_PRESENT, PGEN_VRTYPE_DOSAGE_SPARSE,
    PgenFileStreamer, PgenGenotype, PgenIndex, decode_pgen_variant_imputed_dosages,
    encode_difflist_record, encode_pgen_dosage_u16, encode_pgen_genotypes, parse_pgen_header,
    stream_pgen_fileset,
};
use crate::vcf_ingest::VcfIngestOptions;

#[test]
#[allow(clippy::too_many_lines)]
fn h5_chrx_run_encoded_ploidy_is_o1_per_window_and_splits_par_boundary() {
    let dir = tempdir().unwrap();
    let samples = vec![
        "M0".to_owned(),
        "M1".to_owned(),
        "F0".to_owned(),
        "F1".to_owned(),
    ];
    let mut records = Vec::new();
    // Window crossing GRCh38 chrX PAR1 boundary (end_0based_excl = 2_781_479 -> 1-based 2_781_480):
    // 5 variants inside PAR1 (males diploid) + 5 variants outside PAR1 (males haploid).
    for i in 0_u32..5 {
        let pos = 2_781_440 + i * 5;
        records.push(BgenVariantRecord {
            variant_id: format!("par{i}"),
            rsid: format!("rs_par{i}"),
            chrom: "chrX".to_owned(),
            pos_1based: pos,
            alleles: vec!["A".to_owned(), "G".to_owned()],
            calls: vec![
                BgenGenotypeProb::from_gp([0.99, 0.01, 0.0]),
                BgenGenotypeProb::from_gp([0.0, 0.99, 0.01]),
                BgenGenotypeProb::from_gp([0.99, 0.01, 0.0]),
                BgenGenotypeProb::from_gp([0.0, 0.01, 0.99]),
            ],
        });
    }
    for i in 0_u32..5 {
        let pos = 2_781_490 + i * 5;
        records.push(BgenVariantRecord {
            variant_id: format!("nonpar{i}"),
            rsid: format!("rs_nonpar{i}"),
            chrom: "chrX".to_owned(),
            pos_1based: pos,
            alleles: vec!["C".to_owned(), "T".to_owned()],
            calls: vec![
                BgenGenotypeProb::Haploid {
                    p_ref: 0.98,
                    p_alt: 0.02,
                },
                BgenGenotypeProb::Haploid {
                    p_ref: 0.02,
                    p_alt: 0.98,
                },
                BgenGenotypeProb::from_gp([0.99, 0.01, 0.0]),
                BgenGenotypeProb::from_gp([0.0, 0.99, 0.01]),
            ],
        });
    }
    // Second non-PAR window (3_000_000..3_000_390): 40 variants in one 64-kb window -> O(1) fact/sample!
    for i in 0_u32..40 {
        let pos = 3_000_000 + i * 10;
        records.push(BgenVariantRecord {
            variant_id: format!("dense{i}"),
            rsid: format!("rs_dense{i}"),
            chrom: "chrX".to_owned(),
            pos_1based: pos,
            alleles: vec!["G".to_owned(), "A".to_owned()],
            calls: vec![
                BgenGenotypeProb::Haploid {
                    p_ref: 0.99,
                    p_alt: 0.01,
                },
                BgenGenotypeProb::Haploid {
                    p_ref: 0.01,
                    p_alt: 0.99,
                },
                BgenGenotypeProb::from_gp([0.99, 0.01, 0.0]),
                BgenGenotypeProb::from_gp([0.0, 0.99, 0.01]),
            ],
        });
    }

    let bgen_path = dir.path().join("chrx.bgen");
    let mut buf = Vec::new();
    write_bgen_v12_with_compression(&mut buf, &samples, &records, BgenCompression::Zlib, true)
        .unwrap();
    fs::write(&bgen_path, &buf).unwrap();

    let mut header_store = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions {
        storage_profile: StorageProfile::LocusGt,
        ..VcfIngestOptions::default()
    };

    let mut chunks = Vec::new();
    stream_bgen_file(
        &bgen_path,
        None,
        false,
        &opts,
        &mut header_store,
        &mut contigs,
        None,
        None,
        |c| {
            chunks.push(c);
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(chunks.len(), 2, "expected 2 chrX windows");

    // Chunk 0 (PAR1 boundary): males split into 2 PloidyFacts (copies=2 then copies=1),
    // females coalesce into 1 PloidyFact (copies=2) -> 2*2 + 2*1 = 6 PloidyFacts total.
    let ploidy_c0: Vec<_> = chunks[0]
        .columns_by_stripe_window
        .values()
        .flat_map(|cw| cw.facts.iter())
        .filter_map(|f| match f {
            Fact::Ploidy(p) => Some(p),
            _ => None,
        })
        .collect();
    assert_eq!(
        ploidy_c0.len(),
        6,
        "PAR1 transition must emit 2 runs/male + 1 run/female = 6, got {}",
        ploidy_c0.len()
    );

    // Chunk 1 (40 non-PAR variants): must emit strictly 1 PloidyFact per sample (4, NOT 160!).
    let ploidy_c1: Vec<_> = chunks[1]
        .columns_by_stripe_window
        .values()
        .flat_map(|cw| cw.facts.iter())
        .filter_map(|f| match f {
            Fact::Ploidy(p) => Some(p),
            _ => None,
        })
        .collect();
    assert_eq!(
        ploidy_c1.len(),
        4,
        "40 chrX non-PAR variants must coalesce to O(1)=4 PloidyFacts, got {}",
        ploidy_c1.len()
    );
}

#[test]
fn h5_autosome_haploid_does_not_bleed_across_uncalled_gap() {
    let dir = tempdir().unwrap();
    let samples = vec!["S0".to_owned(), "S1".to_owned()];
    let records = vec![
        BgenVariantRecord {
            variant_id: "v0".to_owned(),
            rsid: "rs0".to_owned(),
            chrom: "chr1".to_owned(),
            pos_1based: 10_000,
            alleles: vec!["A".to_owned(), "G".to_owned()],
            calls: vec![
                BgenGenotypeProb::Haploid {
                    p_ref: 0.05,
                    p_alt: 0.95,
                },
                BgenGenotypeProb::from_gp([0.99, 0.01, 0.0]),
            ],
        },
        BgenVariantRecord {
            variant_id: "v1".to_owned(),
            rsid: "rs1".to_owned(),
            chrom: "chr1".to_owned(),
            pos_1based: 10_100,
            alleles: vec!["C".to_owned(), "T".to_owned()],
            calls: vec![
                BgenGenotypeProb::Haploid {
                    p_ref: 0.95,
                    p_alt: 0.05,
                },
                BgenGenotypeProb::from_gp([0.99, 0.01, 0.0]),
            ],
        },
    ];
    let bgen_path = dir.path().join("auto_hap.bgen");
    let mut buf = Vec::new();
    write_bgen_v12_with_compression(&mut buf, &samples, &records, BgenCompression::None, true)
        .unwrap();
    fs::write(&bgen_path, &buf).unwrap();

    let mut header_store = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions {
        storage_profile: StorageProfile::LocusGt,
        ..VcfIngestOptions::default()
    };
    let mut ploidy_spans = Vec::new();
    stream_bgen_file(
        &bgen_path,
        None,
        false,
        &opts,
        &mut header_store,
        &mut contigs,
        None,
        None,
        |c| {
            for cw in c.columns_by_stripe_window.values() {
                for f in &cw.facts {
                    if let Fact::Ploidy(p) = f {
                        ploidy_spans.push((p.copies, p.start_0based, p.end_0based_excl));
                    }
                }
            }
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(ploidy_spans, vec![(1, 9_999, 10_000), (1, 10_099, 10_100)]);
}

#[test]
#[allow(clippy::too_many_lines)]
fn m7_stream_pgen_vrtype_1_ld_2_3_phase_and_dosages_0x20_0x40_0x60_match_reference() {
    let dir = tempdir().unwrap();
    let n = 12_u32;

    // Variant 0: vrtype 1 (category 1 = HomRef/Het) + difflist + phase 0x10 + present dosage 0x60
    let mut v0_rec = vec![1_u8];
    let mut bits = [0_u8; 2];
    for idx in [1_usize, 2, 6] {
        bits[idx / 8] |= 1 << (idx % 8);
    }
    v0_rec.extend_from_slice(&bits);
    v0_rec.extend_from_slice(
        &encode_difflist_record(
            n,
            &[
                (3, PgenGenotype::Missing),
                (5, PgenGenotype::HomAlt),
                (9, PgenGenotype::HomAlt),
            ],
        )
        .unwrap(),
    );
    v0_rec.push(0b0000_1011);
    v0_rec.push(0b0000_0010);
    v0_rec.extend_from_slice(&[0b0000_0100, 0x00]); // present bitarray: sample 2
    v0_rec.extend_from_slice(&encode_pgen_dosage_u16(Some(1.25)).to_le_bytes());

    // Variant 1: vrtype 2 (LD delta from v0: sample 0 -> Het)
    let v1_rec = encode_difflist_record(n, &[(0, PgenGenotype::Het)]).unwrap();

    // Variant 2: vrtype 3 (LD inverted from v0: patch 4->HomAlt, 5->HomRef, 7->Missing, then invert)
    let v2_rec = encode_difflist_record(
        n,
        &[
            (4, PgenGenotype::HomAlt),
            (5, PgenGenotype::HomRef),
            (7, PgenGenotype::Missing),
        ],
    )
    .unwrap();

    // Variant 3: vrtype 0 | 0x20 (sparse dosage difflist: sample 1 -> 0.80)
    let mut v3_hc = vec![PgenGenotype::HomRef; n as usize];
    v3_hc[1] = PgenGenotype::Het;
    let (vt3_base, mut v3_rec) = encode_pgen_genotypes(&v3_hc).unwrap();
    // 1-sample sparse dosage difflist (sample_id=1, 1-byte id because n=12 <= 256)
    v3_rec.push(1); // L = 1 (varint)
    v3_rec.push(1); // sample_id = 1
    v3_rec.extend_from_slice(&encode_pgen_dosage_u16(Some(0.80)).to_le_bytes());

    // Variant 4: vrtype 0 | 0x40 (dense dosage track for all 12 samples)
    let v4_ds: Vec<Option<f64>> = (0..n)
        .map(|i| {
            if i == 10 {
                None
            } else {
                Some(0.15 * f64::from(i))
            }
        })
        .collect();
    let v4_hc: Vec<PgenGenotype> = v4_ds
        .iter()
        .map(|d| match d {
            None => PgenGenotype::Missing,
            Some(v) if *v < 0.5 => PgenGenotype::HomRef,
            Some(v) if *v < 1.5 => PgenGenotype::Het,
            Some(_) => PgenGenotype::HomAlt,
        })
        .collect();
    let (vt4_base, mut v4_rec) = encode_pgen_genotypes(&v4_hc).unwrap();
    for d in &v4_ds {
        v4_rec.extend_from_slice(&encode_pgen_dosage_u16(*d).to_le_bytes());
    }

    // Variant 5: vrtype 5 (valid 0-byte all-HomRef)
    let v5_rec: Vec<u8> = Vec::new();

    let mut index = PgenIndex::new(n).unwrap();
    index
        .push(1 | 0x10 | PGEN_VRTYPE_DOSAGE_PRESENT, v0_rec.len())
        .unwrap();
    index.push(2, v1_rec.len()).unwrap();
    index.push(3, v2_rec.len()).unwrap();
    index
        .push(vt3_base | PGEN_VRTYPE_DOSAGE_SPARSE, v3_rec.len())
        .unwrap();
    index
        .push(vt4_base | PGEN_VRTYPE_DOSAGE_DENSE, v4_rec.len())
        .unwrap();
    index.push(5, v5_rec.len()).unwrap();

    let mut bytes = index.header().unwrap();
    for rec in [&v0_rec, &v1_rec, &v2_rec, &v3_rec, &v4_rec, &v5_rec] {
        bytes.extend_from_slice(rec);
    }

    let pgen_path = dir.path().join("ld_all.pgen");
    fs::write(&pgen_path, &bytes).unwrap();
    let mut pvar = String::from("#CHROM\tPOS\tID\tREF\tALT\n");
    for i in 0_u32..6 {
        pvar.push_str(&format!("chr1\t{}\trs{i}\tA\tG\n", 1000 + i * 100));
    }
    fs::write(dir.path().join("ld_all.pvar"), &pvar).unwrap();
    let mut psam = String::from("#IID\tSEX\n");
    for i in 0..n {
        psam.push_str(&format!("S{i:02}\t2\n"));
    }
    fs::write(dir.path().join("ld_all.psam"), &psam).unwrap();

    let header = parse_pgen_header(&bytes).unwrap();
    let ref_dosages: Vec<Vec<Option<f64>>> = (0..6)
        .map(|i| decode_pgen_variant_imputed_dosages(&bytes, &header, i).unwrap())
        .collect();

    let mut header_store = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions {
        storage_profile: StorageProfile::LocusGt,
        ..VcfIngestOptions::default()
    };
    let mut chunks = Vec::new();
    stream_pgen_fileset(
        &pgen_path,
        &opts,
        None,
        SexKaryotype::XX,
        &mut header_store,
        &mut contigs,
        None,
        None,
        |c| {
            chunks.push(c);
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(chunks.len(), 1);
    let chunk = &chunks[0];
    assert_eq!(chunk.sites.len(), 6);
    assert_eq!(chunk.allele_dosages.len(), 6);

    let cw = chunk.columns_by_stripe_window.values().next().unwrap();
    let cols_by_uid: BTreeMap<_, _> = cw
        .columns
        .iter()
        .map(|c| (c.allele_uid, &c.carriers))
        .collect();

    for (v_idx, ref_ds) in ref_dosages.iter().enumerate() {
        let uid = chunk.sites[v_idx].allele_uid;
        let diff_map: BTreeMap<u32, i32> = chunk.allele_dosages[v_idx]
            .differences
            .iter()
            .copied()
            .collect();
        let mut carrier_dosage: BTreeMap<u32, u8> = BTreeMap::new();
        if let Some(warptile_catalog::Carriers::List(list)) = cols_by_uid.get(&uid) {
            for c in list {
                carrier_dosage.insert(u32::from(c.local().0), if c.is_hom() { 2 } else { 1 });
            }
        }
        let callsets_meta = chunk.callsets_meta.as_deref().unwrap();
        for (s_idx, want_opt) in ref_ds.iter().enumerate() {
            let s_u32 = u32::try_from(s_idx).unwrap();
            let local_u32 = u32::from(callsets_meta[s_idx].subject.local_id().0);
            let Some(want) = *want_opt else {
                assert!(
                    !carrier_dosage.contains_key(&local_u32),
                    "v{v_idx} s{s_idx} missing"
                );
                continue;
            };
            let hard = f64::from(*carrier_dosage.get(&local_u32).unwrap_or(&0));
            let residual = f64::from(*diff_map.get(&s_u32).unwrap_or(&0)) / 32_768.0;
            let got = hard + residual;
            assert!(
                (got - want).abs() <= 0.011,
                "v{v_idx} s{s_idx}: streamed {got} != reference {want}"
            );
        }
    }
}

#[test]
fn m7_stream_pgen_crosses_65536_variant_vblock_boundary() {
    let dir = tempdir().unwrap();
    let n = 2_u32;
    let total_variants = 65_540_usize;

    let mut index = PgenIndex::new(n).unwrap();
    let mut payloads = Vec::with_capacity(total_variants);
    for v in 0..total_variants {
        let rec = if v == 0 || v == 65_535 || v == 65_536 || v == 65_539 {
            // vrtype 0 (1 byte for 2 samples): sample 0 = Het (1), sample 1 = HomAlt (2) -> 0b0000_1001
            vec![0b0000_1001_u8]
        } else {
            // vrtype 5: 0-byte all-HomRef
            Vec::new()
        };
        let vt = if rec.is_empty() { 5_u8 } else { 0_u8 };
        index.push(vt, rec.len()).unwrap();
        payloads.push(rec);
    }

    let mut bytes = index.header().unwrap();
    for rec in &payloads {
        bytes.extend_from_slice(rec);
    }
    let pgen_path = dir.path().join("two_vblocks.pgen");
    fs::write(&pgen_path, &bytes).unwrap();

    let mut streamer = PgenFileStreamer::open(&pgen_path).unwrap();
    assert_eq!(streamer.variant_ct, u32::try_from(total_variants).unwrap());
    assert_eq!(streamer.sample_ct, n);

    for v in 0..total_variants {
        let (vt, rec) = streamer.next_record().unwrap();
        if v == 0 || v == 65_535 || v == 65_536 || v == 65_539 {
            assert_eq!(vt, 0, "v={v}");
            assert_eq!(rec, vec![0b0000_1001_u8], "v={v}");
        } else {
            assert_eq!(vt, 5, "v={v}");
            assert!(rec.is_empty(), "v={v}");
        }
    }
    assert!(streamer.next_record().is_err(), "must error past EOF");
}

#[test]
#[allow(clippy::too_many_lines)]
fn m1_dual_axis_frequent_spills_join_cleanly_in_plaintext_and_encrypted() {
    use warptile_capsule::{ChaCha20EnvelopeCryptor, WarpCapsuleReader};
    use warptile_core::{AllelePayload, AlleleUid, ContigId, LocusAnchor, VariantClass};

    use crate::bgen_ingest::ImputedAllele;
    use crate::bgen_stream::{ImputedWindowStream, ResolvedSampleCall};
    use crate::vcf_export::CohortVariantSite;

    let samples = vec!["S0".to_owned(), "S1".to_owned(), "S2".to_owned()];
    let karyos = vec![SexKaryotype::XX; samples.len()];
    let opts = VcfIngestOptions {
        storage_profile: StorageProfile::ClinicalDual,
        ..VcfIngestOptions::default()
    };

    for encrypted in [false, true] {
        let dir = tempdir().unwrap();
        let mut header_store = HeaderTemplateStore::new();
        let cryptor = encrypted.then(ChaCha20EnvelopeCryptor::new);
        let cryptor_ref = cryptor
            .as_ref()
            .map(|c| c as &dyn warptile_core::EnvelopeCryptor);
        let mut stream = ImputedWindowStream::new(
            &samples,
            karyos.clone(),
            &opts,
            &mut header_store,
            Some(dir.path().to_path_buf()),
            cryptor_ref,
        )
        .unwrap();
        // Force a spill on EVERY single variant (M-1)!
        stream.set_seal_limit(1);

        let n_variants = 40_u32;
        for i in 0..n_variants {
            let pos = 1_000 + i * 100;
            let anchor = LocusAnchor::Linear {
                contig: ContigId(0),
                pos_0based: pos,
                ref_len: 1,
            };
            let payload = AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
            };
            let uid = AlleleUid::compute(opts.coord_system, &anchor, &payload);
            let allele = ImputedAllele {
                uid,
                anchor,
                payload,
                record_id: Some(format!("rs{i}")),
            };
            let site = CohortVariantSite {
                contig: ContigId(0),
                pos_0based: pos,
                record_id: allele.record_id.clone(),
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
                allele_uid: uid,
                variant_class: VariantClass::Snv,
                svlen: None,
            };
            let calls = vec![
                ResolvedSampleCall {
                    called: true,
                    ploidy: 2,
                    hard_dosage: 0,
                    ploidy_override: None,
                },
                ResolvedSampleCall {
                    called: true,
                    ploidy: 2,
                    hard_dosage: u8::from(i % 4 == 0),
                    ploidy_override: None,
                },
                ResolvedSampleCall {
                    called: i % 5 != 0,
                    ploidy: 2,
                    hard_dosage: 0,
                    ploidy_override: None,
                },
            ];
            stream
                .push_variant(
                    (site, false),
                    &allele,
                    &calls,
                    Vec::new(),
                    0,
                    None,
                    cryptor_ref,
                    &mut |_| Ok(()),
                )
                .unwrap();
        }
        let (_out, mut held) = stream.finish(cryptor_ref, &mut |_| Ok(())).unwrap();
        let caps = held.next_capsules(cryptor_ref).unwrap();
        assert_eq!(caps.len(), 3);
        // Sample 0 had 40 non-adjacent hom-ref calls -> 40 ref_blocks joined into 1 contig chunk!
        let r0 = WarpCapsuleReader::open(&caps[0].capsule_bytes, cryptor_ref).unwrap();
        let c0 = r0.read_contig(ContigId(0)).unwrap();
        assert_eq!(c0.ref_blocks.len(), 40, "encrypted={encrypted}");
        assert_eq!(
            r0.directory().len(),
            1,
            "joined into 1 chunk (encrypted={encrypted})"
        );
        // Sample 1 had 10 ALT records + 30 hom-ref ref_blocks.
        let r1 = WarpCapsuleReader::open(&caps[1].capsule_bytes, cryptor_ref).unwrap();
        let c1 = r1.read_contig(ContigId(0)).unwrap();
        assert_eq!(c1.records.len(), 10, "encrypted={encrypted}");
        assert_eq!(c1.ref_blocks.len(), 30, "encrypted={encrypted}");
    }
}
