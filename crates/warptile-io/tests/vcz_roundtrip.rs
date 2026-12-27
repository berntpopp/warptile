//! Integration tests for zero-lock-in VCF Zarr v2 (`vcz`) directory store export and bounded
//! verification reading.

use std::fs;

use tempfile::TempDir;
use warptile_codec::filters::bitround_f32_slice;
use warptile_core::CoreError;
use warptile_io::{
    VCZ_FILTER_BYTE_SHUFFLE, VczExportOptions, VczSite, VczStreamingWriter, VczVariantRecord,
    read_vcz_store, write_vcz_store,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn build_rich_dataset() -> (Vec<String>, Vec<String>, Vec<VczVariantRecord>) {
    let contigs = vec!["chr1".to_owned(), "chrX".to_owned(), "chr22".to_owned()];
    let samples = vec![
        "HG001".to_owned(),
        "HG002".to_owned(),
        "HG003_LONGER_NAME".to_owned(),
        "HG004".to_owned(),
        "HG005".to_owned(),
        "HG006".to_owned(),
        "HG007".to_owned(),
    ];
    let variants = vec![
        // Biallelic SNV with diploid phased/unphased, missing (-1), and dosages
        VczVariantRecord {
            contig_index: 0,
            position_1based: 10_001,
            alleles: vec!["A".to_owned(), "G".to_owned()],
            genotypes: vec![
                vec![0, 0],
                vec![0, 1],
                vec![1, 0],
                vec![1, 1],
                vec![-1, -1],
                vec![0, -1],
                vec![1, 0],
            ],
            phased: vec![false, true, true, false, false, false, true],
            dosages: Some(vec![0.001, 0.987_654, 1.002_3, 1.999, f32::NAN, 0.5, 1.125]),
        },
        // Multi-allelic site (4 alleles: REF + 3 ALTs)
        VczVariantRecord {
            contig_index: 0,
            position_1based: 65_540,
            alleles: vec![
                "ACGT".to_owned(),
                "A".to_owned(),
                "ACGTACGT".to_owned(),
                "T".to_owned(),
            ],
            genotypes: vec![
                vec![0, 2],
                vec![1, 3],
                vec![2, 2],
                vec![0, 0],
                vec![3, 1],
                vec![-1, -1],
                vec![0, 1],
            ],
            phased: vec![true, true, false, false, true, false, false],
            dosages: Some(vec![1.0, 2.0, 2.0, 0.0, 2.0, f32::NAN, 0.753_1]),
        },
        // chrX non-PAR with haploid males padded via sentinel (-2)
        VczVariantRecord {
            contig_index: 1,
            position_1based: 3_000_000,
            alleles: vec!["C".to_owned(), "T".to_owned()],
            genotypes: vec![
                vec![1],      // haploid input -> auto-padded to [1, -2]
                vec![0, -2],  // explicit sentinel
                vec![-1, -2], // missing haploid
                vec![0, 1],   // diploid XX
                vec![1, 1],
                vec![0],
                vec![1, -2],
            ],
            phased: vec![false, false, false, true, true, false, false],
            dosages: Some(vec![1.0, 0.0, f32::NAN, 0.999_5, 2.0, 0.015_625, 1.0]),
        },
        // Multi-allelic spanning deletion '*'
        VczVariantRecord {
            contig_index: 1,
            position_1based: 3_000_010,
            alleles: vec!["G".to_owned(), "A".to_owned(), "*".to_owned()],
            genotypes: vec![
                vec![0, 2],
                vec![2, 2],
                vec![0, 1],
                vec![1, 2],
                vec![0, 0],
                vec![-1, -1],
                vec![0, 2],
            ],
            phased: vec![true, false, false, true, false, false, true],
            dosages: None, // mixed variant with missing dosage row -> NaN row
        },
        // chr22 variant in edge chunk
        VczVariantRecord {
            contig_index: 2,
            position_1based: 16_050_075,
            alleles: vec!["T".to_owned(), "C".to_owned()],
            genotypes: vec![
                vec![1, 1],
                vec![0, 1],
                vec![0, 0],
                vec![0, 0],
                vec![1, 0],
                vec![0, 1],
                vec![1, 1],
            ],
            phased: vec![true, true, false, false, true, false, true],
            dosages: Some(vec![1.984, 1.031_25, 0.0, 0.002, 0.968_75, 1.111_1, 2.0]),
        },
    ];
    (contigs, samples, variants)
}

fn verify_vcz_variants(
    got_vars: &[VczVariantRecord],
    exp_vars: &[VczVariantRecord],
    n_samples: usize,
    keep_bits: Option<u8>,
) -> TestResult {
    assert_eq!(got_vars.len(), exp_vars.len());
    for (got, exp) in got_vars.iter().zip(exp_vars) {
        assert_eq!(got.contig_index, exp.contig_index);
        assert_eq!(got.position_1based, exp.position_1based);
        assert_eq!(got.alleles, exp.alleles);
        assert_eq!(got.phased, exp.phased);

        let exp_gts: Vec<Vec<i8>> = exp
            .genotypes
            .iter()
            .map(|g| {
                let mut row = vec![-2_i8; 2];
                for (dst, &v) in row.iter_mut().zip(g.iter()) {
                    *dst = v;
                }
                row
            })
            .collect();
        assert_eq!(got.genotypes, exp_gts);

        let got_ds = got.dosages.as_ref().ok_or("call_DS missing")?;
        let exp_raw = exp
            .dosages
            .clone()
            .unwrap_or_else(|| vec![f32::NAN; n_samples]);
        let exp_ds = match keep_bits {
            Some(b) => bitround_f32_slice(&exp_raw, b),
            None => exp_raw,
        };
        assert_eq!(got_ds.len(), exp_ds.len());
        for (&g, &e) in got_ds.iter().zip(&exp_ds) {
            if e.is_nan() {
                assert!(g.is_nan(), "expected NaN, got {g}");
            } else {
                assert_eq!(g.to_bits(), e.to_bits(), "got {g}, exp {e}");
            }
        }
    }
    Ok(())
}

#[test]
fn vcz_multi_chunk_roundtrip_bitround_and_byte_shuffle() -> TestResult {
    let (contigs, samples, variants) = build_rich_dataset();
    let dir = TempDir::new()?;

    for (sub, byte_shuffle, keep_bits) in [
        ("shuffled_br5", true, Some(5_u8)),
        ("unshuffled_lossless", false, None),
    ] {
        let store = dir.path().join(sub);
        let opts = VczExportOptions {
            chunk_variants: 2,
            chunk_samples: 3,
            zstd_level: 3,
            byte_shuffle,
            dosage_bitround_bits: keep_bits,
        };
        let report = write_vcz_store(&store, &contigs, &samples, &variants, &opts)?;
        assert_eq!(report.contig_count, 3);
        assert_eq!(report.sample_count, 7);
        assert_eq!(report.variant_count, 5);
        assert_eq!(report.max_alleles, 4);
        assert_eq!(report.ploidy, 2);
        assert!(report.has_dosages);
        assert!(report.total_chunk_bytes > 0);

        let zgroup: serde_json::Value = serde_json::from_slice(&fs::read(store.join(".zgroup"))?)?;
        assert_eq!(zgroup.get("zarr_format"), Some(&serde_json::json!(2)));
        let zattrs: serde_json::Value = serde_json::from_slice(&fs::read(store.join(".zattrs"))?)?;
        assert_eq!(
            zattrs.get("vcf_zarr_version"),
            Some(&serde_json::json!("0.2"))
        );
        assert_eq!(zattrs.get("source"), Some(&serde_json::json!("warptile")));
        assert_eq!(
            zattrs
                .get("contig_id")
                .and_then(serde_json::Value::as_array)
                .map(Vec::len),
            Some(3)
        );

        let pos_meta: serde_json::Value =
            serde_json::from_slice(&fs::read(store.join("variant_position/.zarray"))?)?;
        if byte_shuffle {
            let flt = pos_meta
                .get("filters")
                .and_then(serde_json::Value::as_array)
                .and_then(|a| a.first())
                .ok_or("missing byte-shuffle filter")?;
            assert_eq!(
                flt.get("id"),
                Some(&serde_json::json!(VCZ_FILTER_BYTE_SHUFFLE))
            );
            assert_eq!(flt.get("elementsize"), Some(&serde_json::json!(4)));
        } else {
            assert!(
                pos_meta
                    .get("filters")
                    .is_some_and(serde_json::Value::is_null)
            );
        }

        assert!(store.join("call_genotype/2.2.0").is_file());
        assert!(store.join("call_DS/2.2").is_file());

        let ds = read_vcz_store(&store)?;
        assert_eq!(ds.contig_ids, contigs);
        assert_eq!(ds.sample_ids, samples);
        assert_eq!(ds.ploidy, 2);
        assert!(ds.has_dosages);
        verify_vcz_variants(&ds.variants, &variants, samples.len(), keep_bits)?;
    }
    Ok(())
}

#[test]
fn vcz_without_dosages_and_empty_store() -> Result<(), CoreError> {
    let dir = TempDir::new().map_err(|e| CoreError::Storage(e.to_string()))?;
    let no_ds = dir.path().join("no_ds");
    let contigs = vec!["chr1".to_owned()];
    let samples = vec!["S0".to_owned(), "S1".to_owned()];
    let variants = vec![VczVariantRecord {
        contig_index: 0,
        position_1based: 42,
        alleles: vec!["A".to_owned(), "C".to_owned()],
        genotypes: vec![vec![0, 1], vec![0, 0]],
        phased: vec![true, false],
        dosages: None,
    }];
    let report = write_vcz_store(
        &no_ds,
        &contigs,
        &samples,
        &variants,
        &VczExportOptions::default(),
    )?;
    assert!(!report.has_dosages);
    assert!(!no_ds.join("call_DS").exists());
    let ds = read_vcz_store(&no_ds)?;
    assert!(!ds.has_dosages);
    assert_eq!(ds.variants, variants);

    let empty = dir.path().join("empty");
    let empty_report = write_vcz_store(&empty, &[], &[], &[], &VczExportOptions::default())?;
    assert_eq!(empty_report.variant_count, 0);
    assert_eq!(empty_report.sample_count, 0);
    let empty_ds = read_vcz_store(&empty)?;
    assert_eq!(empty_ds.variants.len(), 0);
    assert_eq!(empty_ds.sample_ids.len(), 0);
    Ok(())
}

#[test]
fn vcz_reader_enforces_oom_and_integrity_bounds() -> TestResult {
    let (contigs, samples, variants) = build_rich_dataset();
    let dir = TempDir::new()?;
    let store = dir.path().join("tampered");
    let _ = write_vcz_store(
        &store,
        &contigs,
        &samples,
        &variants,
        &VczExportOptions::default(),
    )?;

    // Tamper .zarray filter to unknown filter id -> must fail cleanly
    let pos_meta_path = store.join("variant_position/.zarray");
    let orig_meta = fs::read(&pos_meta_path)?;
    let mut json: serde_json::Value = serde_json::from_slice(&orig_meta)?;
    if let Some(obj) = json.as_object_mut() {
        obj.insert(
            "filters".to_owned(),
            serde_json::json!([{"id": "unknown-filter"}]),
        );
    }
    fs::write(&pos_meta_path, serde_json::to_vec(&json)?)?;
    assert!(read_vcz_store(&store).is_err());

    // Restore valid filter, then tamper shape beyond VCZ_MAX_VARIANTS -> must reject before OOM
    let mut bad_shape: serde_json::Value = serde_json::from_slice(&orig_meta)?;
    if let Some(obj) = bad_shape.as_object_mut() {
        obj.insert("shape".to_owned(), serde_json::json!([999_999_999_u64]));
    }
    fs::write(&pos_meta_path, serde_json::to_vec(&bad_shape)?)?;
    assert!(read_vcz_store(&store).is_err());

    // Restore valid metadata, then corrupt chunk file with truncated Zstd bytes -> must reject
    fs::write(&pos_meta_path, &orig_meta)?;
    fs::write(store.join("variant_position/0"), b"not-a-valid-zstd-frame")?;
    assert!(read_vcz_store(&store).is_err());
    Ok(())
}

fn assert_datasets_bit_exact(lhs: &warptile_io::VczDataset, rhs: &warptile_io::VczDataset) {
    assert_eq!(lhs.contig_ids, rhs.contig_ids);
    assert_eq!(lhs.sample_ids, rhs.sample_ids);
    assert_eq!(lhs.ploidy, rhs.ploidy);
    assert_eq!(lhs.has_dosages, rhs.has_dosages);
    assert_eq!(lhs.variants.len(), rhs.variants.len());
    for (a, b) in lhs.variants.iter().zip(&rhs.variants) {
        assert_eq!(a.contig_index, b.contig_index);
        assert_eq!(a.position_1based, b.position_1based);
        assert_eq!(a.alleles, b.alleles);
        assert_eq!(a.genotypes, b.genotypes);
        assert_eq!(a.phased, b.phased);
        match (&a.dosages, &b.dosages) {
            (Some(da), Some(db)) => {
                assert_eq!(da.len(), db.len());
                for (&x, &y) in da.iter().zip(db) {
                    if x.is_nan() || y.is_nan() {
                        assert!(x.is_nan() && y.is_nan(), "NaN mismatch: {x} vs {y}");
                    } else {
                        assert_eq!(x.to_bits(), y.to_bits(), "dosage bit mismatch: {x} vs {y}");
                    }
                }
            }
            (None, None) => {}
            _ => assert_eq!(a.dosages.is_some(), b.dosages.is_some()),
        }
    }
}

#[test]
fn vcz_streaming_push_record_matches_write_vcz_store_exact() -> TestResult {
    let (contigs, samples, variants) = build_rich_dataset();
    let dir = TempDir::new()?;

    for (tag, byte_shuffle, keep_bits) in [
        ("shuffled_br5", true, Some(5_u8)),
        ("unshuffled_lossless", false, None),
    ] {
        let opts = VczExportOptions {
            chunk_variants: 2,
            chunk_samples: 3,
            zstd_level: 3,
            byte_shuffle,
            dosage_bitround_bits: keep_bits,
        };
        let batch_dir = dir.path().join(format!("batch_{tag}"));
        let stream_dir = dir.path().join(format!("stream_{tag}"));

        let batch_rep = write_vcz_store(&batch_dir, &contigs, &samples, &variants, &opts)?;
        let mut sw = VczStreamingWriter::create(&stream_dir, &contigs, &samples, true, opts)?;
        for rec in &variants {
            sw.push_record(rec)?;
        }
        let stream_rep = sw.finish()?;
        assert_eq!(stream_rep, batch_rep);

        let ds_batch = read_vcz_store(&batch_dir)?;
        let ds_stream = read_vcz_store(&stream_dir)?;
        assert_datasets_bit_exact(&ds_stream, &ds_batch);
    }
    Ok(())
}

#[test]
fn vcz_streaming_push_flat_variant_matches_write_vcz_store_exact() -> TestResult {
    let (contigs, samples, variants) = build_rich_dataset();
    let dir = TempDir::new()?;

    // Exercise push_flat_variant across multi-chunk slabs (both with and without call_DS).
    let flat_vars: Vec<VczVariantRecord> = variants
        .iter()
        .filter(|v| v.alleles.len() == 2)
        .map(|v| VczVariantRecord {
            contig_index: v.contig_index,
            position_1based: v.position_1based,
            alleles: v.alleles.clone(),
            genotypes: v
                .genotypes
                .iter()
                .map(|g| {
                    if let [only] = g.as_slice() {
                        vec![*only, -2_i8]
                    } else {
                        g.clone()
                    }
                })
                .collect(),
            phased: v.phased.clone(),
            dosages: v.dosages.clone(),
        })
        .collect();
    for has_dosages in [true, false] {
        let opts = VczExportOptions {
            chunk_variants: 2,
            chunk_samples: 3,
            zstd_level: 3,
            byte_shuffle: true,
            dosage_bitround_bits: has_dosages.then_some(5_u8),
        };
        let ref_vars: Vec<VczVariantRecord> = flat_vars
            .iter()
            .map(|v| VczVariantRecord {
                dosages: if has_dosages { v.dosages.clone() } else { None },
                ..v.clone()
            })
            .collect();
        let batch_dir = dir.path().join(format!("flat_batch_{has_dosages}"));
        let stream_dir = dir.path().join(format!("flat_stream_{has_dosages}"));
        let batch_rep = write_vcz_store(&batch_dir, &contigs, &samples, &ref_vars, &opts)?;

        let mut sw =
            VczStreamingWriter::create(&stream_dir, &contigs, &samples, has_dosages, opts)?;
        for rec in &ref_vars {
            let gt_flat: Vec<i8> = rec
                .genotypes
                .iter()
                .flat_map(|g| g.iter().copied())
                .collect();
            let ref_a = rec.alleles.first().map_or("", String::as_str);
            let alt_a = rec.alleles.get(1).map_or("", String::as_str);
            sw.push_flat_variant(
                rec.contig_index,
                rec.position_1based,
                ref_a,
                alt_a,
                &gt_flat,
                &rec.phased,
                rec.dosages.as_deref(),
            )?;
        }
        let stream_rep = sw.finish()?;
        assert_eq!(stream_rep, batch_rep);
        assert_datasets_bit_exact(&read_vcz_store(&stream_dir)?, &read_vcz_store(&batch_dir)?);
    }

    // Empty streaming store matches empty write_vcz_store.
    let empty_batch = dir.path().join("empty_batch");
    let empty_stream = dir.path().join("empty_stream");
    let opts = VczExportOptions::default();
    let rep_b = write_vcz_store(&empty_batch, &[], &[], &[], &opts)?;
    let rep_s = VczStreamingWriter::create(&empty_stream, &[], &[], false, opts)?.finish()?;
    assert_eq!(rep_s, rep_b);
    assert_datasets_bit_exact(
        &read_vcz_store(&empty_stream)?,
        &read_vcz_store(&empty_batch)?,
    );
    Ok(())
}

/// Rows filled together over several slabs give the files of rows appended one by one, with any
/// number of threads. Exports with the former name of the shuffle filter stay readable.
#[test]
fn vcz_rows_filled_together_match_single_rows() -> TestResult {
    let dir = TempDir::new()?;
    let samples: Vec<String> = (0..5).map(|i| format!("s{i}")).collect();
    let contigs = ["1".to_owned()];
    let opts = VczExportOptions {
        chunk_variants: 3,
        chunk_samples: 2,
        ..VczExportOptions::default()
    };
    let value =
        |row: usize, sample: usize| i8::try_from((row * 7 + sample * 3) % 4).map_or(0, |v| v - 1);
    let sites: Vec<VczSite<'_>> = (1..=200)
        .map(|position_1based| VczSite {
            contig_index: 0,
            position_1based,
            ref_allele: "A",
            alt_allele: if position_1based == 77 { "CGT" } else { "C" },
        })
        .collect();
    let single = dir.path().join("single");
    let mut writer = VczStreamingWriter::create(&single, &contigs, &samples, true, opts)?;
    for (row, site) in sites.iter().enumerate() {
        let genotypes: Vec<i8> = (0..10).map(|s| value(row, s)).collect();
        let phased: Vec<bool> = (0..5).map(|s| value(row, s) > 0).collect();
        let dosages: Vec<f32> = (0..5).map(|s| f32::from(value(row, s))).collect();
        let (reference, alt) = (site.ref_allele, site.alt_allele);
        let (contig, pos) = (site.contig_index, site.position_1based);
        let values = (&genotypes, &phased, Some(dosages.as_slice()));
        writer.push_flat_variant(contig, pos, reference, alt, values.0, values.1, values.2)?;
    }
    let expected = writer.finish()?;
    for threads in [1, 7] {
        let together = dir.path().join(format!("together{threads}"));
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        let report = pool.install(|| {
            let mut writer = VczStreamingWriter::create(&together, &contigs, &samples, true, opts)?;
            for (part, sites) in sites.chunks(83).enumerate() {
                writer.push_rows(sites, |index, out| {
                    let row = part * 83 + index;
                    for (s, slot) in out.genotypes.iter_mut().enumerate() {
                        *slot = value(row, s);
                    }
                    for (s, slot) in out.phased.iter_mut().enumerate() {
                        *slot = value(row, s) > 0;
                    }
                    for (s, slot) in out.dosages.into_iter().flatten().enumerate() {
                        *slot = f32::from(value(row, s));
                    }
                    Ok(())
                })?;
            }
            writer.finish()
        })?;
        assert_eq!(report, expected);
        for array in fs::read_dir(&single)?.collect::<Result<Vec<_>, _>>()? {
            if array.file_type()?.is_dir() {
                for file in fs::read_dir(array.path())?.collect::<Result<Vec<_>, _>>()? {
                    let other = together.join(array.file_name()).join(file.file_name());
                    assert_eq!(fs::read(file.path())?, fs::read(other)?, "{file:?}");
                }
            }
        }
    }

    let before = read_vcz_store(&single)?;
    let meta = single.join("variant_position/.zarray");
    let text = fs::read_to_string(&meta)?;
    assert!(text.contains("\"shuffle\""));
    fs::write(
        &meta,
        text.replace("\"shuffle\"", "\"warptile-byte-shuffle\""),
    )?;
    assert_datasets_bit_exact(&read_vcz_store(&single)?, &before);
    Ok(())
}
