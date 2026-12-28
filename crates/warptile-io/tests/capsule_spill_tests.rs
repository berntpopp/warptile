//! End-to-end tests and microbenchmark verification for issue #64:
//! eliminating double-encryption and triple-compression on encrypted capsule spill & assembly.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use tempfile::TempDir;
use warptile_capsule::format::WARP_HEADER_LEN;
use warptile_capsule::{
    CapsuleDiffer, CapsuleHeader, CapsuleMode, ChaCha20EnvelopeCryptor, HeaderTemplateStore,
    WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter,
};
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId, ReferenceBlockInterval};
use warptile_io::{
    ContigRegistry, StreamingBulkConfig, VcfIngestOptions, ingest_vcf_or_bcf_path_collapsing,
    inspect_vcf_headers, stream_vcf_bulk, stream_vcf_bulk_collapsing, stream_vcf_wave_bulk,
};

struct CountingCryptor {
    inner: ChaCha20EnvelopeCryptor,
    encrypt_calls: AtomicUsize,
    decrypt_calls: AtomicUsize,
}

impl CountingCryptor {
    fn new() -> Self {
        Self {
            inner: ChaCha20EnvelopeCryptor::new(),
            encrypt_calls: AtomicUsize::new(0),
            decrypt_calls: AtomicUsize::new(0),
        }
    }

    fn counts(&self) -> (usize, usize) {
        (
            self.encrypt_calls.load(Ordering::Relaxed),
            self.decrypt_calls.load(Ordering::Relaxed),
        )
    }
}

impl EnvelopeCryptor for CountingCryptor {
    fn encrypt(&self, subject: GlobalSubjectId, plaintext: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.encrypt_calls.fetch_add(1, Ordering::Relaxed);
        self.inner.encrypt(subject, plaintext)
    }

    fn decrypt(&self, subject: GlobalSubjectId, envelope: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.decrypt_calls.fetch_add(1, Ordering::Relaxed);
        self.inner.decrypt(subject, envelope)
    }

    fn encrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        plaintext: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.encrypt_calls.fetch_add(1, Ordering::Relaxed);
        self.inner.encrypt_with_aad(subject, plaintext, aad)
    }

    fn decrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        envelope: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.decrypt_calls.fetch_add(1, Ordering::Relaxed);
        self.inner.decrypt_with_aad(subject, envelope, aad)
    }

    fn shred_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        self.inner.shred_subject(subject)
    }

    fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.inner.is_shredded(subject)
    }

    fn provision_subjects_batch(&self, subjects: &[GlobalSubjectId]) -> Result<usize, CoreError> {
        self.inner.provision_subjects_batch(subjects)
    }
}

/// Builds a synthetic multi-contig, multi-window VCF (zero real patient data).
fn build_synthetic_vcf(
    samples: usize,
    windows_per_contig: usize,
    sites_per_window: usize,
) -> String {
    let mut vcf = String::with_capacity(samples * windows_per_contig * sites_per_window * 24);
    vcf.push_str(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=5000000>\n\
         ##contig=<ID=chr2,length=5000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..samples {
        let _ = write!(vcf, "\tSYN_{s:03}");
    }
    vcf.push('\n');
    let alleles = [("A", "G"), ("C", "T"), ("G", "A"), ("T", "C")];
    for contig in ["chr1", "chr2"] {
        for w in 0..windows_per_contig {
            let base = w * 65_536 + 100;
            for i in 0..sites_per_window {
                let pos = base + i * 200;
                let (r, a) = alleles[(w + i) % alleles.len()];
                let _ = write!(
                    vcf,
                    "{contig}\t{pos}\tsyn_{contig}_{w}_{i}\t{r}\t{a}\t90\tPASS\t.\tGT:DP:GQ:AD"
                );
                for s in 0..samples {
                    let call = match (s + w + i) % 5 {
                        0 => "0/1:30:45:15,15",
                        1 => "1/1:32:50:0,32",
                        2 => "./.:0:0:0,0",
                        _ => "0/0:30:40:30,0",
                    };
                    let _ = write!(vcf, "\t{call}");
                }
                vcf.push('\n');
            }
        }
    }
    vcf
}

fn assert_blocks_cover(streamed: &[ReferenceBlockInterval], exact: &[ReferenceBlockInterval]) {
    assert!(streamed.len() <= exact.len());
    for want in exact {
        assert!(
            streamed.iter().any(|b| {
                b.contig == want.contig
                    && b.start_0based <= want.start_0based
                    && b.end_0based_excl >= want.end_0based_excl
                    && b.band == want.band
                    && b.attrs.missing == want.attrs.missing
                    && b.attrs.ploidy == want.attrs.ploidy
            }),
            "missing ref block {want:?}"
        );
    }
}

fn assert_capsule_matches(
    streamed_bytes: &[u8],
    expected: &WarpCapsuleData,
    cryptor: Option<&dyn EnvelopeCryptor>,
) {
    let rd = WarpCapsuleReader::open(streamed_bytes, cryptor).unwrap();
    assert_eq!(rd.header().is_encrypted(), cryptor.is_some());
    if cryptor.is_some() {
        assert_eq!(
            CapsuleHeader::decode(&streamed_bytes[..WARP_HEADER_LEN])
                .unwrap()
                .contig_count,
            0
        );
        assert!(!rd.header().is_raw_sections());
    }
    let mut got = rd.read_all().unwrap();
    assert_blocks_cover(&got.ref_blocks, &expected.ref_blocks);
    got.ref_blocks.clone_from(&expected.ref_blocks);
    assert_eq!(got, *expected);
}

fn run_encrypted_bulk_spill_mode(
    vcf_path: &Path,
    spill_dir: &Path,
    samples: usize,
    windows: usize,
    mode: CapsuleMode,
) {
    let opts = VcfIngestOptions {
        mode,
        ..VcfIngestOptions::default()
    };
    let (mut mh, mut mc) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let mono = ingest_vcf_or_bcf_path_collapsing(vcf_path, &opts, &mut mh, &mut mc, None).unwrap();
    let expected: Vec<WarpCapsuleData> = mono
        .into_iter()
        .map(|c| {
            WarpCapsuleReader::open(&c.capsule_bytes, None)
                .unwrap()
                .read_all()
                .unwrap()
        })
        .collect();

    // Force spill after every single window (`max_held_bytes = 0`).
    let cryptor = CountingCryptor::new();
    let (mut sh, mut sc) = (HeaderTemplateStore::new(), ContigRegistry::new());
    std::fs::create_dir_all(spill_dir).unwrap();
    let cfg = StreamingBulkConfig {
        chunk_windows: 1,
        max_held_bytes: 0,
        ..StreamingBulkConfig::default()
    };
    let (out, mut held) = stream_vcf_bulk(
        vcf_path,
        &opts,
        &mut sh,
        &mut sc,
        Some(&cryptor),
        cfg,
        spill_dir,
        |_| Ok(()),
    )
    .unwrap();
    assert!(out.chunks_emitted >= windows * 2);
    // CRITICAL: Zero store-key encryption or decryption during window draining or spilling!
    assert_eq!(
        cryptor.counts(),
        (0, 0),
        "store cryptor must not be called during drain or spill"
    );
    assert!(
        held.spill_bytes() > 0,
        "forced max_held_bytes=0 must have spilled to disk"
    );

    let mut capsules = Vec::new();
    loop {
        let batch = held.next_capsules(Some(&cryptor)).unwrap();
        if batch.is_empty() {
            break;
        }
        capsules.extend(batch);
    }
    assert_eq!(capsules.len(), samples);

    // CRITICAL: Zero decryptions! Exactly 4 encryptions per sample (chr1 + chr2 + meta + dir).
    let (enc_calls, dec_calls) = cryptor.counts();
    assert_eq!(
        dec_calls, 0,
        "must never decrypt+re-encrypt during assembly"
    );
    assert_eq!(
        enc_calls,
        samples * 4,
        "expected exactly 1 encryption per joined contig + metadata + directory"
    );

    // Verify roundtrip parity against monolithic and against in-memory encrypted ingest.
    let in_mem_cryptor = CountingCryptor::new();
    let (mut ih, mut ic) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let in_mem = stream_vcf_bulk_collapsing(
        vcf_path,
        &opts,
        &mut ih,
        &mut ic,
        Some(&in_mem_cryptor),
        StreamingBulkConfig {
            chunk_windows: 1,
            max_held_bytes: usize::MAX,
            ..StreamingBulkConfig::default()
        },
        |_| Ok(()),
    )
    .unwrap();
    assert_eq!(in_mem_cryptor.counts(), (samples * 4, 0));

    for ((spilled_cap, in_mem_cap), exp) in capsules.iter().zip(&in_mem.capsules).zip(&expected) {
        assert_capsule_matches(&spilled_cap.capsule_bytes, exp, Some(&cryptor));
        let rd_spill = WarpCapsuleReader::open(&spilled_cap.capsule_bytes, Some(&cryptor)).unwrap();
        let rd_mem =
            WarpCapsuleReader::open(&in_mem_cap.capsule_bytes, Some(&in_mem_cryptor)).unwrap();
        assert_eq!(rd_spill.read_all().unwrap(), rd_mem.read_all().unwrap());
        assert_eq!(CapsuleDiffer::diff_readers(&rd_spill, &rd_mem).unwrap(), []);
        assert!(WarpCapsuleReader::open(&spilled_cap.capsule_bytes, None).is_err());
    }
}

#[test]
fn encrypted_bulk_spill_does_zero_double_encryption_and_matches_monolithic() {
    let dir = TempDir::new().unwrap();
    let vcf_path = dir.path().join("cohort.vcf");
    let samples = 8;
    let windows_per_contig = 6;
    std::fs::write(
        &vcf_path,
        build_synthetic_vcf(samples, windows_per_contig, 6),
    )
    .unwrap();

    for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
        let spill_dir = dir.path().join(format!("spill_{mode:?}"));
        run_encrypted_bulk_spill_mode(&vcf_path, &spill_dir, samples, windows_per_contig, mode);
    }
}

#[test]
fn encrypted_ingest_fails_closed_without_losing_batch_and_rejects_reverse_mismatch() {
    let dir = TempDir::new().unwrap();
    let vcf_path = dir.path().join("fail_closed.vcf");
    std::fs::write(&vcf_path, build_synthetic_vcf(2, 3, 4)).unwrap();

    // Forward mismatch: encrypted ingest called with `next_capsules(None)` must fail closed
    // WITHOUT mutating `HeldCapsules` state, so retrying with `Some(&cryptor)` recovers all
    // capsules intact.
    let cryptor = CountingCryptor::new();
    let (mut h, mut c) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let (_, mut held) = stream_vcf_bulk(
        &vcf_path,
        &VcfIngestOptions::default(),
        &mut h,
        &mut c,
        Some(&cryptor),
        StreamingBulkConfig {
            chunk_windows: 1,
            max_held_bytes: 0,
            ..StreamingBulkConfig::default()
        },
        dir.path(),
        |_| Ok(()),
    )
    .unwrap();
    let err = held.next_capsules(None);
    assert!(
        matches!(err, Err(CoreError::DecryptionFailed(_))),
        "expected DecryptionFailed when omitting cryptor, got {err:?}"
    );
    let recovered = held.next_capsules(Some(&cryptor)).unwrap();
    assert_eq!(recovered.len(), 2);
    assert_eq!(held.next_capsules(Some(&cryptor)).unwrap().len(), 0);
    for cap in &recovered {
        let rd = WarpCapsuleReader::open(&cap.capsule_bytes, Some(&cryptor)).unwrap();
        assert!(rd.header().is_encrypted());
        assert_ne!(rd.read_all().unwrap().records, []);
    }

    // Reverse mismatch: unencrypted Zstd ingest (`raw_sections_for_pack = false`) called with
    // `next_capsules(Some(&cryptor))` must fail closed without losing the batch on retry.
    let (mut hp, mut cp) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let (_, mut held_plain) = stream_vcf_bulk(
        &vcf_path,
        &VcfIngestOptions::default(),
        &mut hp,
        &mut cp,
        None,
        StreamingBulkConfig {
            chunk_windows: 1,
            max_held_bytes: 0,
            raw_sections_for_pack: false,
            ..StreamingBulkConfig::default()
        },
        dir.path(),
        |_| Ok(()),
    )
    .unwrap();
    let rev_err = held_plain.next_capsules(Some(&cryptor));
    assert!(
        matches!(rev_err, Err(CoreError::DecryptionFailed(_))),
        "expected DecryptionFailed on reverse mismatch, got {rev_err:?}"
    );
    let plain_recovered = held_plain.next_capsules(None).unwrap();
    assert_eq!(plain_recovered.len(), 2);
    for cap in &plain_recovered {
        let rd = WarpCapsuleReader::open(&cap.capsule_bytes, None).unwrap();
        assert!(!rd.header().is_encrypted());
        assert_ne!(rd.read_all().unwrap().records, []);
    }
}

#[test]
fn encrypted_multi_batch_next_capsules_reads_across_group_boundaries() {
    // 2,112 samples = 33 groups of 64 > MAX_GROUPS (32) * GROUP (64) = 2,048,
    // forcing `next_capsules` to emit 2 batches (2,048 then 64 with `first = 32 > 0`).
    let dir = TempDir::new().unwrap();
    let vcf_path = dir.path().join("wide.vcf");
    let samples = 2_112_usize;
    std::fs::write(&vcf_path, build_synthetic_vcf(samples, 2, 1)).unwrap();

    let cryptor = CountingCryptor::new();
    let (mut h, mut c) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let (_, mut held) = stream_vcf_bulk(
        &vcf_path,
        &VcfIngestOptions::default(),
        &mut h,
        &mut c,
        Some(&cryptor),
        StreamingBulkConfig {
            chunk_windows: 1,
            max_held_bytes: 0,
            ..StreamingBulkConfig::default()
        },
        dir.path(),
        |_| Ok(()),
    )
    .unwrap();
    assert_eq!(cryptor.counts(), (0, 0));
    assert!(held.spill_bytes() > 0);

    let batch1 = held.next_capsules(Some(&cryptor)).unwrap();
    let batch2 = held.next_capsules(Some(&cryptor)).unwrap();
    let batch3 = held.next_capsules(Some(&cryptor)).unwrap();
    assert_eq!(batch1.len(), 2_048);
    assert_eq!(batch2.len(), 64);
    assert_eq!(batch3.len(), 0);
    assert_eq!(cryptor.counts(), (samples * 4, 0));

    // Spot-check samples from both batches (including the final batch2 with `first > 0`).
    for cap in [batch1.first(), batch1.last(), batch2.first(), batch2.last()]
        .into_iter()
        .flatten()
    {
        let rd = WarpCapsuleReader::open(&cap.capsule_bytes, Some(&cryptor)).unwrap();
        assert!(rd.header().is_encrypted());
        assert_eq!(rd.directory().len(), 2);
        let data = rd.read_all().unwrap();
        assert_eq!(data.provenance.sample_name, cap.sample_name);
    }
}

#[test]
fn multi_file_wave_encrypted_spill_avoids_double_encryption_and_matches_plaintext() {
    let dir = TempDir::new().unwrap();
    let mut paths = Vec::new();
    for file_idx in 0..4_usize {
        let p = dir.path().join(format!("sample_{file_idx}.vcf"));
        let mut vcf = build_synthetic_vcf(1, 5, 5);
        vcf = vcf.replace("SYN_000", &format!("WAVE_S{file_idx}"));
        std::fs::write(&p, vcf).unwrap();
        paths.push(p);
    }

    let opts = VcfIngestOptions::default();
    let (mut h_enc, mut c_enc) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let planned_enc = inspect_vcf_headers(&paths, &opts, &mut h_enc, &mut c_enc).unwrap();
    let cryptor = CountingCryptor::new();
    let cfg = StreamingBulkConfig {
        chunk_windows: 1,
        max_held_bytes: 0,
        ..StreamingBulkConfig::default()
    };
    let (_, mut held_enc) = stream_vcf_wave_bulk(
        &planned_enc,
        &opts,
        true,
        &mut c_enc,
        Some(&cryptor),
        cfg,
        dir.path(),
        |_| Ok(()),
    )
    .unwrap();
    assert_eq!(cryptor.counts(), (0, 0));
    assert!(held_enc.spill_bytes() > 0);
    let enc_caps = held_enc.next_capsules(Some(&cryptor)).unwrap();
    assert_eq!(enc_caps.len(), 4);
    assert_eq!(cryptor.counts(), (4 * 4, 0));

    // Compare against unencrypted multi-file wave ingest.
    let (mut h_plain, mut c_plain) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let planned_plain = inspect_vcf_headers(&paths, &opts, &mut h_plain, &mut c_plain).unwrap();
    let (_, mut held_plain) = stream_vcf_wave_bulk(
        &planned_plain,
        &opts,
        true,
        &mut c_plain,
        None,
        cfg,
        dir.path(),
        |_| Ok(()),
    )
    .unwrap();
    let plain_caps = held_plain.next_capsules(None).unwrap();
    assert_eq!(plain_caps.len(), 4);

    for (ec, pc) in enc_caps.iter().zip(&plain_caps) {
        let rd_e = WarpCapsuleReader::open(&ec.capsule_bytes, Some(&cryptor)).unwrap();
        let rd_p = WarpCapsuleReader::open(&pc.capsule_bytes, None).unwrap();
        assert_eq!(rd_e.read_all().unwrap(), rd_p.read_all().unwrap());
        assert_eq!(CapsuleDiffer::diff_readers(&rd_e, &rd_p).unwrap(), []);
    }
}

fn split_window_batches(vcf_path: &Path) -> Vec<(WarpCapsuleData, Vec<WarpCapsuleData>)> {
    let opts = VcfIngestOptions::default();
    let (mut h, mut c) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let ingested =
        ingest_vcf_or_bcf_path_collapsing(vcf_path, &opts, &mut h, &mut c, None).unwrap();
    ingested
        .into_iter()
        .map(|ic| {
            let mut template = WarpCapsuleData::new(
                ic.data.callset_id,
                ic.data.subject,
                ic.data.modality,
                ic.data.mode,
            );
            template.header_template_sha256 = ic.data.header_template_sha256;
            template.provenance = ic.data.provenance.clone();
            let mut by_win: BTreeMap<(u16, u32), WarpCapsuleData> = BTreeMap::new();
            for rec in ic.data.records {
                let (ctg, pos) = match rec.anchor {
                    warptile_core::LocusAnchor::Linear {
                        contig, pos_0based, ..
                    } => (contig.0, pos_0based),
                    _ => (0, 0),
                };
                let entry = by_win
                    .entry((ctg, pos / 65_536))
                    .or_insert_with(|| template.clone());
                entry.records.push(rec);
            }
            (template, by_win.into_values().collect())
        })
        .collect()
}

fn run_bench_pipeline(
    chunk_batches: &[(WarpCapsuleData, Vec<WarpCapsuleData>)],
    cryptor: &CountingCryptor,
    deferred_raw: bool,
) -> (usize, Vec<Vec<u8>>) {
    let ephemeral = deferred_raw.then(|| {
        let c = ChaCha20EnvelopeCryptor::new();
        c.keyring().provision_subject(GlobalSubjectId(0)).unwrap();
        c
    });
    let mut spill_bytes = 0_usize;
    let mut capsules = Vec::with_capacity(chunk_batches.len());
    for (template, batches) in chunk_batches {
        let mut next_ord = BTreeMap::new();
        let (mut chunks, mut raw_spill) = (Vec::new(), Vec::new());
        for b in batches {
            let sealed = if deferred_raw {
                WarpCapsuleWriter::seal_chunks_from_data(b, None, true, &mut next_ord).unwrap()
            } else {
                WarpCapsuleWriter::seal_chunks_from_data(b, Some(cryptor), false, &mut next_ord)
                    .unwrap()
            };
            for s in &sealed {
                raw_spill.extend_from_slice(&s.stored);
            }
            chunks.extend(sealed);
        }
        let compressed = zstd::bulk::compress(&raw_spill, 1).unwrap();
        if let Some(eph) = &ephemeral {
            let enc = eph
                .encrypt_with_aad(GlobalSubjectId(0), &compressed, b"bench-spill")
                .unwrap();
            spill_bytes += enc.len();
            let dec = eph
                .decrypt_with_aad(GlobalSubjectId(0), &enc, b"bench-spill")
                .unwrap();
            let _ = zstd::bulk::decompress(&dec, raw_spill.len()).unwrap();
            capsules.push(
                WarpCapsuleWriter::join_raw_chunks(template, chunks, Some(cryptor), false).unwrap(),
            );
        } else {
            spill_bytes += compressed.len();
            let _ = zstd::bulk::decompress(&compressed, raw_spill.len()).unwrap();
            capsules.push(
                WarpCapsuleWriter::join_chunks(template, chunks, Some(cryptor), false).unwrap(),
            );
        }
    }
    (spill_bytes, capsules)
}

/// Simulates the pre-#64 encrypted spill + `join_chunks` pipeline (encrypt every window chunk ->
/// Zstd-compress incompressible ciphertext on spill -> decrypt+decompress+recompress+re-encrypt)
/// and compares spill size, store crypto counts, and wall time against the fixed #64 pipeline.
#[test]
fn microbench_new_pipeline_cuts_spill_bytes_and_eliminates_double_crypto() {
    let dir = TempDir::new().unwrap();
    let vcf_path = dir.path().join("bench.vcf");
    let (samples, windows) = (16, 20);
    std::fs::write(&vcf_path, build_synthetic_vcf(samples, windows, 16)).unwrap();

    let chunk_batches = split_window_batches(&vcf_path);
    let subjects: Vec<_> = chunk_batches.iter().map(|(t, _)| t.subject).collect();

    let old_cryptor = CountingCryptor::new();
    let _ = old_cryptor.provision_subjects_batch(&subjects).unwrap();
    let t_old = Instant::now();
    let (old_spill_bytes, old_capsules) = run_bench_pipeline(&chunk_batches, &old_cryptor, false);
    let old_elapsed = t_old.elapsed();
    let (old_enc, old_dec) = old_cryptor.counts();

    let new_cryptor = CountingCryptor::new();
    let _ = new_cryptor.provision_subjects_batch(&subjects).unwrap();
    let t_new = Instant::now();
    let (new_spill_bytes, new_capsules) = run_bench_pipeline(&chunk_batches, &new_cryptor, true);
    let new_elapsed = t_new.elapsed();
    let (new_enc, new_dec) = new_cryptor.counts();

    eprintln!(
        "#64 microbench ({samples} samples x {} windows): \
         spill {old_spill_bytes}B -> {new_spill_bytes}B ({:.2}x smaller), \
         store crypto ({old_enc} enc / {old_dec} dec) -> ({new_enc} enc / {new_dec} dec), \
         wall {:.1}ms -> {:.1}ms ({:.2}x faster)",
        windows * 2,
        old_spill_bytes as f64 / new_spill_bytes.max(1) as f64,
        old_elapsed.as_secs_f64() * 1_000.0,
        new_elapsed.as_secs_f64() * 1_000.0,
        old_elapsed.as_secs_f64() / new_elapsed.as_secs_f64().max(1e-9),
    );

    assert_eq!(new_dec, 0);
    assert!(old_dec >= samples * windows * 2);
    assert!(new_enc * 5 < old_enc);
    assert!(new_spill_bytes * 3 < old_spill_bytes);

    for (o, n) in old_capsules.iter().zip(&new_capsules) {
        let rdo = WarpCapsuleReader::open(o, Some(&old_cryptor)).unwrap();
        let rdn = WarpCapsuleReader::open(n, Some(&new_cryptor)).unwrap();
        assert_eq!(rdo.read_all().unwrap(), rdn.read_all().unwrap());
        assert_eq!(CapsuleDiffer::diff_readers(&rdo, &rdn).unwrap(), []);
    }
}
