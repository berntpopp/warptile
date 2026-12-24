//! Ingest semantics of `.planning/CORRECTNESS_CONTRACT.md`, checked through queries.
//!
//! Every case runs through default, collapsed, and streaming bulk ingest in every storage profile.
//! Expected counts are worked out by hand from the genotypes.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_possible_truncation
)]

use std::fmt::Write as _;
use std::io::Cursor;

use warptile_capsule::HeaderTemplateStore;
use warptile_catalog::{CompactionOptions, EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    AlleleUid, CallsetId, LocusAnchor, SexKaryotype, StorageProfile, SubjectStripeId, VariantClass,
    WindowId, normalize_linear_allele,
};
use warptile_io::{
    ContigRegistry, StreamedCallsetMeta, StreamedCapsule, StreamingBulkConfig, VcfIngestOptions,
    ingest_owned_into_engine, ingest_vcf_str, ingest_vcf_str_collapsing,
    stream_vcf_reader_bulk_collapsing,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Path {
    Default,
    Collapsed,
    Compacted,
    Streamed(StorageProfile),
}

const PATHS: [Path; 7] = [
    Path::Default,
    Path::Collapsed,
    Path::Compacted,
    Path::Streamed(StorageProfile::ClinicalDual),
    Path::Streamed(StorageProfile::BiobankDual),
    Path::Streamed(StorageProfile::LocusBcf),
    Path::Streamed(StorageProfile::LocusGt),
];

struct Store {
    engine: WarptileEngine,
    contigs: ContigRegistry,
    options: VcfIngestOptions,
}

/// Adds a header with `samples` columns to tab-free `lines` (fields separated by spaces).
fn vcf(samples: usize, lines: &[&str]) -> String {
    let mut out = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1>\n##contig=<ID=chrX>\n##contig=<ID=chrY>\n##contig=<ID=chrM>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
         ##INFO=<ID=GENE,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..samples {
        write!(out, "\ts{s}").unwrap();
    }
    for line in lines {
        out.push('\n');
        out.push_str(&line.split_whitespace().collect::<Vec<_>>().join("\t"));
    }
    out.push('\n');
    out
}

async fn load(text: &str, path: Path, karyotype: SexKaryotype) -> Result<Store, String> {
    let mut contigs = ContigRegistry::grch38_default();
    let mut headers = HeaderTemplateStore::new();
    let profile = match path {
        Path::Streamed(p) => p,
        _ => StorageProfile::ClinicalDual,
    };
    let options = VcfIngestOptions {
        storage_profile: profile,
        strip_cohort_info: matches!(path, Path::Streamed(_)),
        ..VcfIngestOptions::default()
    };
    let mut config = EngineConfig {
        durable_wal: false,
        storage_profile: profile,
        ..EngineConfig::default()
    };
    for name in ["chr1", "chrX", "chrY", "chrM"] {
        let id = contigs.id_of(name).unwrap();
        config.contig_kinds.insert(id, contigs.ploidy_kind(id));
    }
    let mut engine = WarptileEngine::init_in_memory(config).await.unwrap();
    if let Path::Streamed(storage_profile) = path {
        let mut chunks = Vec::new();
        let out = stream_vcf_reader_bulk_collapsing(
            Cursor::new(text.as_bytes()),
            &options,
            &mut headers,
            &mut contigs,
            None,
            StreamingBulkConfig {
                storage_profile,
                // Locus-only profiles flush after every window, so state must survive a flush.
                chunk_windows: if storage_profile.is_locus_only() {
                    1
                } else {
                    StreamingBulkConfig::default().chunk_windows
                },
                ..StreamingBulkConfig::default()
            },
            |chunk| {
                chunks.push(chunk);
                Ok(())
            },
        )
        .map_err(|e| e.to_string())?;
        let meta = out
            .callsets_meta
            .iter()
            .map(StreamedCallsetMeta::as_meta_tuple);
        let mut session = engine.begin_bulk_window_ingest(meta, karyotype).unwrap();
        for chunk in chunks {
            session
                .compact_and_upload_window_chunk(&mut engine, chunk.facts_by_stripe_window)
                .await
                .unwrap();
        }
        if storage_profile.is_locus_only() {
            session.finish_locus_only(&mut engine).await.unwrap();
        } else {
            let capsules = out
                .capsules
                .into_iter()
                .map(StreamedCapsule::into_payload_tuple);
            session
                .finish_with_capsules(&mut engine, capsules)
                .await
                .unwrap();
        }
    } else {
        let ingest = if path == Path::Default {
            ingest_vcf_str
        } else {
            ingest_vcf_str_collapsing
        };
        let callsets =
            ingest(text, &options, &mut headers, &mut contigs, None).map_err(|e| e.to_string())?;
        for c in &callsets {
            engine
                .register_subject_karyotype(c.data.subject, karyotype)
                .unwrap();
        }
        ingest_owned_into_engine(&mut engine, callsets)
            .await
            .unwrap();
        if path == Path::Compacted {
            engine
                .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
                .await
                .unwrap();
        }
    }
    Ok(Store {
        engine,
        contigs,
        options,
    })
}

impl Store {
    /// `(AC, AN)` of a 1-based `contig:pos:ref:alt`.
    fn counts(&self, contig: &str, pos: u32, ref_bases: &str, alt: &str) -> (u64, u64) {
        let (pos, ref_bases, alt_bases) =
            normalize_linear_allele(pos - 1, ref_bases.as_bytes(), alt.as_bytes());
        let contig = self.contigs.id_of(contig).unwrap();
        let anchor = LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len: ref_bases.len() as u32,
        };
        let payload = warptile_core::AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        };
        let uid = AlleleUid::compute(self.options.coord_system, &anchor, &payload);
        let query = LocusQuery::at(contig, pos, VariantClass::Snv).with_allele(uid);
        let res = self.engine.query_locus_an(&query).unwrap();
        (res.ac, res.an.an_total_with_star)
    }

    fn an(&self, contig: &str, pos: u32) -> u64 {
        let contig = self.contigs.id_of(contig).unwrap();
        let query = LocusQuery::at(contig, pos - 1, VariantClass::Snv);
        let res = self.engine.query_locus_an(&query).unwrap();
        res.an.an_total_with_star
    }
}

async fn all_paths(text: &str, karyotype: SexKaryotype, check: impl Fn(&Store, Path)) {
    for path in PATHS {
        let store = load(text, path, karyotype).await.unwrap();
        check(&store, path);
    }
}

/// `(sample, first base, last base, copies)` of the called ploidies that tiles keep for inferred
/// `*`, 1-based. The subject ids of these stores start at 1.
fn star_ploidies(store: &Store, contig: &str, pos: u32) -> Vec<(u16, u32, u32, u8)> {
    let contig = store.contigs.id_of(contig).unwrap();
    let window = WindowId::from_linear_pos(contig, pos - 1).0;
    let stripe = SubjectStripeId(0);
    let view = store.engine.load_super_tile_view(window, stripe).unwrap();
    let view = view.unwrap();
    let modality = view.section_directory().unwrap()[0].modality;
    let section = view.decode_section(stripe, modality).unwrap().unwrap();
    let entries = section.star_ploidy.iter();
    entries
        .map(|p| {
            let copies = p.exception.copy_count();
            (p.local.0 - 1, p.start_0based + 1, p.end_0based_excl, copies)
        })
        .collect()
}

#[tokio::test]
async fn deletions_keep_the_ploidy_of_their_genotype() {
    // Deleted bases: chr1 101-104 and, across a window border, 65,535-65,540; chrX 5,000,001-3.
    // Only what the contig does not imply is recorded, so nothing for diploid calls on chr1.
    let text = vcf(
        5,
        &[
            "chr1 100 . CAAAA C . . . GT 1 ./1 0/1 1/1 0",
            "chr1 65534 . CAAAAAA C . . . GT 0/1 1 .|1 0/0 ./.",
            "chrX 5000000 . CAAA C . . . GT 1 0/1 0 1/1 .",
        ],
    );
    all_paths(&text, SexKaryotype::XX, |store, path| {
        if matches!(path, Path::Default | Path::Collapsed) {
            return;
        }
        let at = |contig, pos| star_ploidies(store, contig, pos);
        let first = [
            (0, 101, 104, 1),
            (1, 101, 104, 1),
            (1, 65_535, 65_536, 1),
            (2, 65_535, 65_536, 1),
        ];
        assert_eq!(at("chr1", 100), first, "{path:?}");
        let second = [(1, 65_537, 65_540, 1), (2, 65_537, 65_540, 1)];
        assert_eq!(at("chr1", 65_537), second, "{path:?}");
        let x = [
            (0, 5_000_001, 5_000_003, 1),
            (1, 5_000_001, 5_000_003, 2),
            (3, 5_000_001, 5_000_003, 2),
        ];
        assert_eq!(at("chrX", 5_000_001), x, "{path:?}");
    })
    .await;
}

#[tokio::test]
async fn called_genotypes_count_whatever_their_quality() {
    let text = vcf(
        4,
        &[
            "chr1 100 . A G . . . GT:GQ:DP 0/0:.:. 0/0:0:0 0/1:.:. ./.:50:30",
            "chr1 200 . C T . . . GT 0/0 0|0 0/1 .",
            "chr1 300 . C . . . . GT:GQ 0/0:0 0/0:30 ./.:9 0/0:.",
        ],
    );
    all_paths(&text, SexKaryotype::XX, |s, path| {
        assert_eq!(s.counts("chr1", 100, "A", "G"), (1, 6), "{path:?}");
        assert_eq!(s.counts("chr1", 200, "C", "T"), (1, 6), "{path:?}");
        assert_eq!(s.an("chr1", 300), 6, "{path:?}");
    })
    .await;
}

#[tokio::test]
async fn nothing_is_callable_between_cohort_records() {
    let text = vcf(
        3,
        &[
            "chr1 100 . A G . . . GT 0/0 0/1 0/0",
            "chr1 101 . A G . . . GT 0/0 0/0 0/1",
            "chr1 5000 . C T . . . GT 0/0 ./. 0/1",
            "chr1 70000 . C T . . . GT 0/0 0/0 0/1",
        ],
    );
    all_paths(&text, SexKaryotype::XX, |s, path| {
        for pos in [99, 102, 3000, 4999, 5001, 65_536, 65_537, 69_999, 70_001] {
            assert_eq!(s.an("chr1", pos), 0, "{path:?} at {pos}");
        }
        for (pos, an) in [(100, 6), (101, 6), (5000, 4), (70_000, 6)] {
            assert_eq!(s.an("chr1", pos), an, "{path:?} at {pos}");
        }
    })
    .await;
}

/// Sample 0 carries a deletion over POS 65,501-65,580 (across a window boundary) and has no call at
/// two records inside it. Such a record says "unknown", as `bcftools` counts it, not `*`.
#[tokio::test]
async fn no_call_inside_a_deletion_of_the_same_sample_adds_nothing() {
    let deletion = format!("chr1 65500 . {} A . . . GT 0/1 0/0", "A".repeat(81));
    let text = vcf(
        2,
        &[
            &deletion,
            "chr1 65510 . A G . . . GT ./. 0/1",
            "chr1 65520 . A G . . . GT 0/0 0/1",
            "chr1 65550 . A G . . . GT ./. 0/1",
            "chr1 65560 . A G . . . GT . 1/1",
        ],
    );
    all_paths(&text, SexKaryotype::XX, |s, path| {
        for (pos, counts) in [
            (65_510, (1, 2)),
            (65_520, (1, 4)),
            (65_550, (1, 2)),
            (65_560, (2, 2)),
        ] {
            assert_eq!(s.counts("chr1", pos, "A", "G"), counts, "{path:?} at {pos}");
        }
    })
    .await;
}

#[tokio::test]
async fn hom_ref_does_not_reach_beyond_the_position_of_a_long_ref() {
    let text = vcf(
        2,
        &[
            "chr1 100 . ACGT A . . . GT 0/0 0/1",
            "chr1 200 . A G . . . GT 0/0 0/0",
        ],
    );
    all_paths(&text, SexKaryotype::XX, |s, path| {
        assert_eq!(s.counts("chr1", 100, "ACGT", "A"), (1, 4), "{path:?}");
        assert_eq!(s.an("chr1", 199), 0, "{path:?}");
    })
    .await;
}

#[tokio::test]
async fn gvcf_blocks_cover_their_interval() {
    let text = vcf(
        1,
        &[
            "chr1 100 . A <NON_REF> . . END=199 GT:DP:GQ:MIN_DP 0/0:30:0:0",
            "chr1 200 . A <NON_REF> . . END=299 GT:DP:GQ 0/0:30:99",
            "chr1 300 . A <NON_REF> . . END=399 GT:DP:GQ ./.:30:99",
            "chr1 400 . A G,<NON_REF> . . . GT:DP:GQ 0/1:30:99",
        ],
    );
    all_paths(&text, SexKaryotype::XX, |s, path| {
        for (pos, an) in [
            (99, 0),
            (100, 2),
            (150, 2),
            (299, 2),
            (300, 0),
            (399, 0),
            (400, 2),
            (401, 0),
        ] {
            assert_eq!(s.an("chr1", pos), an, "{path:?} at {pos}");
        }
    })
    .await;
}

#[tokio::test]
async fn ploidy_comes_from_the_genotype() {
    let text = vcf(
        4,
        &[
            // autosome: haploid ref, haploid alt, half-calls
            "chr1 100 . A G . . . GT 0 1 ./1 0/.",
            "chr1 200 . A G . . . GT 0/0 1/1 0/1 0/0",
            // chrX non-PAR: haploid males and diploid females, no karyotype needed
            "chrX 50000000 . A G . . . GT 0 1 0/1 0/0",
            "chrY 10000000 . A G . . . GT 0 1 . .",
            "chrM 500 . A G . . . GT 0 1 0/1 .",
        ],
    );
    for karyotype in [SexKaryotype::Unknown, SexKaryotype::XX, SexKaryotype::XY] {
        all_paths(&text, karyotype, |s, path| {
            let ctx = format!("{path:?} {karyotype:?}");
            assert_eq!(s.counts("chr1", 100, "A", "G"), (2, 4), "{ctx}");
            assert_eq!(s.counts("chr1", 200, "A", "G"), (3, 8), "{ctx}");
            assert_eq!(s.counts("chrX", 50_000_000, "A", "G"), (2, 6), "{ctx}");
            assert_eq!(s.counts("chrY", 10_000_000, "A", "G"), (1, 2), "{ctx}");
            assert_eq!(s.counts("chrM", 500, "A", "G"), (2, 4), "{ctx}");
        })
        .await;
    }
}

#[tokio::test]
async fn equal_alleles_share_an_identity_and_never_exceed_the_ploidy() {
    let text = vcf(
        3,
        &[
            "chr1 100 . A G . . . GT 0/1 0|1 1/1",
            "chr1 100 . AT GT . . . GT 0/1 1|0 1/1",
            // `CA>CG` is `A>G` at 201.
            "chr1 200 . CA CG,C . . . GT 0/1 1/2 0/0",
        ],
    );
    all_paths(&text, SexKaryotype::XX, |s, path| {
        // s0: 0/1 twice may be the same copy; s1: opposite haplotypes; s2: two copies.
        assert_eq!(s.counts("chr1", 100, "A", "G"), (5, 6), "{path:?}");
        assert_eq!(s.counts("chr1", 100, "AT", "GT"), (5, 6), "{path:?}");
        assert_eq!(s.counts("chr1", 201, "A", "G"), (2, 6), "{path:?}");
    })
    .await;
}

#[tokio::test]
async fn malformed_input_is_rejected_with_its_line_in_every_path() {
    let good = "chr1 100 . A G . . . GT:GQ 0/0:1 0/1:2";
    let cases = [
        ("chr1 200 . A G . . . GT 0/0", "1 sample columns"),
        ("chr1 200 . A G . . . GT 0/0 0/0 0/0", "3 sample columns"),
        ("chr1 0 . A G . . . GT 0/0 0/0", "POS"),
        ("chr1 x . A G . . . GT 0/0 0/0", "POS"),
        ("chr1 200 . A G . . . GT:GQ 0/0:x 0/0:1", "GQ"),
        ("chr1 200 . A G . . . GT 0/2 0/0", "exceeds"),
        ("chr1 200 . A G . . . GT 0/x 0/0", "invalid genotype"),
        ("chr1 200 . A G . . . GT 0/0/1 0/0", "ploidy"),
        ("chr1 99 . A G . . . GT 0/0 0/0", "sort"),
        ("chr1 200 . A A . . . GT 0/0 0/0", "identical"),
    ];
    for (line, needle) in cases {
        let text = vcf(2, &[good, line]);
        for path in PATHS {
            let Err(err) = load(&text, path, SexKaryotype::XX).await else {
                panic!("{path:?} accepted {line}");
            };
            // 10 header lines, then the good line.
            assert!(err.contains("line 12"), "{path:?}: {err}");
            assert!(err.contains(needle), "{path:?} {needle}: {err}");
        }
    }
}

#[test]
fn site_info_is_kept_verbatim_and_never_becomes_a_sample_value() {
    let ingest = |samples: usize, line: &str| {
        let mut contigs = ContigRegistry::grch38_default();
        let mut headers = HeaderTemplateStore::new();
        let options = VcfIngestOptions {
            base_callset_id: CallsetId(1),
            ..VcfIngestOptions::default()
        };
        ingest_vcf_str(
            &vcf(samples, &[line]),
            &options,
            &mut headers,
            &mut contigs,
            None,
        )
        .unwrap()
    };
    let cohort = ingest(
        2,
        "chrM 100 . A G . . DP=900;AF=0.25;GENE=007;X=010;Y=1.50 GT 0/1 0/0",
    );
    for callset in &cohort {
        let rec = &callset.data.records[0];
        assert_eq!(rec.dp_opt(), None);
        assert_eq!(rec.gq_opt(), None);
        assert_eq!((rec.somatic_vaf, rec.heteroplasmy), (None, None));
        let text = |key: &str| {
            let (_, v) = rec.ext_tags.iter().find(|(k, _)| k == key).unwrap();
            format!("{v:?}")
        };
        assert_eq!(text("INFO:GENE"), "Str(\"007\")");
        assert_eq!(text("INFO:X"), "Str(\"010\")");
        assert_eq!(text("INFO:Y"), "Str(\"1.50\")");
        assert_eq!(text("INFO:DP"), "Int(900)");
    }
    // One sample without FORMAT/DP: the site depth is that sample's depth.
    let single = ingest(1, "chr1 100 . A G . . DP=31 GT 0/1");
    assert_eq!(single[0].data.records[0].dp_opt(), Some(31));
    // FORMAT/DP is there but missing: it stays missing.
    let single = ingest(1, "chr1 100 . A G . . DP=31 GT:DP 0/1:.");
    assert_eq!(single[0].data.records[0].dp_opt(), None);
}

#[test]
fn missing_and_large_list_entries_do_not_shift_or_saturate() {
    let mut contigs = ContigRegistry::grch38_default();
    let mut headers = HeaderTemplateStore::new();
    let text = vcf(
        2,
        &["chr1 100 . A G,T . . . GT:AD:PL 0/2:12,.,30:70000,.,3,4,0,6 0/1:5,6,0:9,0,8,7,6,5"],
    );
    let callsets = ingest_vcf_str(
        &text,
        &VcfIngestOptions::default(),
        &mut headers,
        &mut contigs,
        None,
    )
    .unwrap();
    let rec = &callsets[0].data.records;
    let alt2 = rec.iter().find(|r| r.source_alt_index == 2).unwrap();
    assert_eq!(alt2.alt_depth, Some(30));
    let raw = |key: &str| {
        let found = alt2.ext_tags.iter().find(|(k, _)| k == key);
        found.map(|(_, v)| format!("{v:?}"))
    };
    assert_eq!(
        raw("FORMAT:PL").as_deref(),
        Some("Str(\"70000,.,3,4,0,6\")")
    );
    assert_eq!(raw("FORMAT:AD").as_deref(), Some("Str(\"12,.,30\")"));
    let alt1 = rec.iter().find(|r| r.source_alt_index == 1).unwrap();
    assert_eq!(alt1.alt_depth, None);
}

/// Reads supporting `*` belong to the upstream deletion, so they are no evidence for an allele here.
#[test]
fn star_reads_do_not_create_a_witness() {
    let mut contigs = ContigRegistry::grch38_default();
    let mut headers = HeaderTemplateStore::new();
    let text = vcf(1, &["chr1 100 . A G,* . . . GT:AD:DP 0/0:20,3,9:32"]);
    let options = VcfIngestOptions::default();
    let callsets = ingest_vcf_str(&text, &options, &mut headers, &mut contigs, None).unwrap();
    let depths: Vec<_> = callsets[0]
        .data
        .witnesses
        .iter()
        .map(|w| w.ad_alt)
        .collect();
    assert_eq!(depths, [3]);
}

/// Lines at one position may call different numbers of copies: the most complete call counts.
#[tokio::test]
async fn the_call_on_the_line_of_an_allele_sets_the_ploidy() {
    let lines = [
        "chr1 90 . A C . PASS . GT 0/0 0/0 0/0 0/0",
        "chr1 100 . A C . PASS . GT 1/. 1/1 0/1 0/0",
        "chr1 100 . A G . PASS . GT ./1 ./0 ./. 0/.",
        "chr1 110 . A C . PASS . GT 0/. 0/. 0/1 1/.",
        "chr1 110 . A G . PASS . GT 0/1 0/0 ./. 0",
        // Trimmed, this line is at 121 like the next one.
        "chr1 120 . AT AG . PASS . GT 0/. 0/0 0/. 0/0",
        "chr1 121 . T C . PASS . GT 0/1 1/. 0/. 0/0",
        "chr1 130 . A C . PASS . GT 0/1 0/0 0/0 0/0",
        "chrM 200 . A C . PASS . GT 1 0/1 0 0/0",
        "chrM 200 . A G . PASS . GT 0 1 0/0 0",
    ];
    for path in PATHS {
        let store = load(&vcf(4, &lines), path, SexKaryotype::XX).await.unwrap();
        for (contig, pos, alt, want) in [
            ("chr1", 90, "C", (0, 8)),
            // 1 + 2 + 1 copies of C; 1 + 2 + 2 + 2 called copies on its line, 1 + 1 + 0 + 1 on that
            // of G.
            ("chr1", 100, "C", (4, 7)),
            ("chr1", 100, "G", (1, 3)),
            // 1 + 1 + 2 + 1 and 2 + 2 + 0 + 1.
            ("chr1", 110, "C", (2, 5)),
            ("chr1", 110, "G", (1, 5)),
            ("chr1", 130, "C", (1, 8)),
            // 1 + 2 + 1 + 2 and 1 + 1 + 2 + 1.
            ("chrM", 200, "C", (2, 6)),
            ("chrM", 200, "G", (1, 5)),
        ] {
            assert_eq!(
                store.counts(contig, pos, "A", alt),
                want,
                "{path:?} {contig}:{pos}{alt}"
            );
        }
        // 2 + 1 + 1 + 2 and 1 + 2 + 1 + 2.
        assert_eq!(store.counts("chr1", 121, "T", "C"), (2, 6), "{path:?} 121");
        assert_eq!(store.counts("chr1", 121, "T", "G"), (0, 6), "{path:?} 121");
    }
}
