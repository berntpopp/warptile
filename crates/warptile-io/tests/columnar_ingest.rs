//! The columnar bulk path must answer every query like the per-call path.
//!
//! Random genotype-only files go through both. They mix multi-allelic and `*` records, half-calls,
//! haploid and missing genotypes, deletions across windows, repeated and untrimmed alleles, sex
//! chromosomes, lines with extra `FORMAT` fields, and samples of two stripes. A second file is
//! then added to the same store, so windows that already hold data are merged as well.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::io::Cursor;

use warptile_capsule::HeaderTemplateStore;
use warptile_catalog::{CohortColumns, EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    AlleleUid, CallsetId, ContigId, GlobalSubjectId, SexKaryotype, StorageProfile, VariantClass,
};
use warptile_io::{
    ContigRegistry, StreamedCallsetMeta, StreamingBulkConfig, VcfIngestOptions,
    stream_vcf_reader_bulk_collapsing,
};

/// `SplitMix64`.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    /// True in `percent` of the calls.
    fn chance(&mut self, percent: usize) -> bool {
        self.below(100) < percent
    }

    fn pick<'a>(&mut self, items: &[&'a str]) -> &'a str {
        items[self.below(items.len())]
    }

    fn bases(&mut self, len: usize) -> String {
        (0..len).map(|_| self.pick(&["A", "C", "G", "T"])).collect()
    }
}

/// How often unusual cells occur in one file, in percent.
struct Mix {
    alt: usize,
    missing: usize,
    half: usize,
    haploid: usize,
    extra_format: usize,
    phased: usize,
}

/// `(REF, ALT, INFO)` of a random record.
fn alleles(rng: &mut Rng) -> (String, String, String) {
    let first = rng.pick(&["A", "C", "G", "T"]).to_owned();
    let other = |b: &str| if b == "A" { "G" } else { "A" }.to_owned();
    let none = ".".to_owned();
    match rng.below(12) {
        0..=4 => (first.clone(), other(&first), none),
        5 => (first.clone(), format!("{first}{}", rng.bases(3)), none),
        6 | 7 => {
            let len = [1, 2, 9, 40, 900][rng.below(5)];
            (format!("{first}{}", rng.bases(len)), first, none)
        }
        8 => {
            // Same allele change as an SNV further right.
            let (head, last) = (rng.bases(3), rng.pick(&["A", "C"]));
            (format!("{head}{last}"), format!("{head}T"), none)
        }
        9 => (first.clone(), format!("{},*", other(&first)), none),
        10 => {
            let tail = rng.bases(4);
            let alts = format!("{first},{}{tail},*", other(&first));
            (format!("{first}{tail}"), alts, none)
        }
        _ => {
            let len = [30, 5_000, 150_000][rng.below(3)];
            (
                first,
                "<DEL>".to_owned(),
                format!("SVTYPE=DEL;SVLEN=-{len}"),
            )
        }
    }
}

fn cell(rng: &mut Rng, mix: &Mix, alts: usize) -> String {
    let any = |rng: &mut Rng| rng.below(alts + 1);
    let sep = if rng.chance(mix.phased) { '|' } else { '/' };
    if rng.chance(mix.missing) {
        return rng.pick(&["./.", ".|.", "."]).to_owned();
    }
    if rng.chance(mix.half) {
        let allele = any(rng);
        return if rng.chance(50) {
            format!("{allele}{sep}.")
        } else {
            format!(".{sep}{allele}")
        };
    }
    if rng.chance(mix.haploid) {
        return any(rng).to_string();
    }
    if rng.chance(mix.alt) {
        return format!("{}{sep}{}", any(rng), any(rng));
    }
    format!("0{sep}0")
}

fn random_vcf(rng: &mut Rng, samples: usize, contigs: &[&str]) -> String {
    let small = |rng: &mut Rng| [0, 0, 1, 10][rng.below(4)];
    let mix = Mix {
        alt: [2, 20, 60][rng.below(3)],
        missing: small(rng),
        half: small(rng),
        haploid: small(rng),
        extra_format: [0, 0, 5][rng.below(3)],
        phased: [0, 50, 95, 100][rng.below(4)],
    };
    let mut out = String::from(
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n\
         ##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"l\">\n\
         ##FILTER=<ID=q10,Description=\"q\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n",
    );
    for c in contigs {
        writeln!(out, "##contig=<ID={c}>").unwrap();
    }
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in 0..samples {
        write!(out, "\ts{s}").unwrap();
    }
    out.push('\n');
    for contig in contigs {
        let mut pos = 65_536 - 60 + rng.below(40);
        let mut last: Option<(usize, String, String, String)> = None;
        for _ in 0..rng.below(60) {
            pos += [0, 0, 1, 2, 7, 30, 700, 40_000][rng.below(8)];
            let (ref_, alt, info) = match &last {
                // The same allele twice at one position.
                Some((p, r, a, i)) if *p == pos && rng.chance(20) => {
                    (r.clone(), a.clone(), i.clone())
                }
                _ => alleles(rng),
            };
            let filter = rng.pick(&["PASS", "PASS", ".", "q10"]);
            let has_dp = rng.chance(mix.extra_format);
            let format = if has_dp { "GT:DP" } else { "GT" };
            write!(
                out,
                "{contig}\t{pos}\tr{pos}\t{ref_}\t{alt}\t.\t{filter}\t{info}\t{format}"
            )
            .unwrap();
            let count = alt.split(',').count();
            for _ in 0..samples {
                out.push('\t');
                out.push_str(&cell(rng, &mix, count));
                if has_dp {
                    write!(out, ":{}", rng.below(40)).unwrap();
                }
            }
            out.push('\n');
            last = Some((pos, ref_, alt, info));
        }
    }
    out
}

struct Loader {
    engine: WarptileEngine,
    contigs: ContigRegistry,
    headers: HeaderTemplateStore,
    profile: StorageProfile,
    columnar: bool,
    sites: BTreeSet<(ContigId, u32, AlleleUid)>,
    column_calls: usize,
    subjects: Vec<GlobalSubjectId>,
}

impl Loader {
    async fn new(profile: StorageProfile, columnar: bool) -> Self {
        let contigs = ContigRegistry::grch38_default();
        let mut config = EngineConfig {
            durable_wal: false,
            storage_profile: profile,
            ..EngineConfig::default()
        };
        for name in ["chr1", "chr2", "chrX", "chrY"] {
            let id = contigs.id_of(name).unwrap();
            config.contig_kinds.insert(id, contigs.ploidy_kind(id));
        }
        Self {
            engine: WarptileEngine::init_in_memory(config).await.unwrap(),
            contigs,
            headers: HeaderTemplateStore::new(),
            profile,
            columnar,
            sites: BTreeSet::new(),
            column_calls: 0,
            subjects: Vec::new(),
        }
    }

    /// Loads `text`; returns the number of records and the indexed sites.
    async fn add(&mut self, text: &str, first: u64) -> (usize, Vec<String>) {
        let options = VcfIngestOptions {
            storage_profile: self.profile,
            base_callset_id: CallsetId(first),
            base_subject_id: GlobalSubjectId(first),
            ..VcfIngestOptions::default()
        };
        let config = StreamingBulkConfig {
            storage_profile: self.profile,
            columnar: self.columnar,
            ..StreamingBulkConfig::default()
        };
        let mut chunks = Vec::new();
        let out = stream_vcf_reader_bulk_collapsing(
            Cursor::new(text.as_bytes()),
            &options,
            &mut self.headers,
            &mut self.contigs,
            None,
            config,
            |chunk| {
                chunks.push(chunk);
                Ok(())
            },
        )
        .unwrap();
        self.subjects
            .extend((first..).take(out.callsets_meta.len()).map(GlobalSubjectId));
        let meta = out.callsets_meta.iter();
        let mut session = self
            .engine
            .begin_bulk_window_ingest(
                meta.map(StreamedCallsetMeta::as_meta_tuple),
                SexKaryotype::XX,
            )
            .unwrap();
        for chunk in chunks {
            let columns = chunk.columns_by_stripe_window;
            let calls = columns.values().flat_map(|w| &w.columns);
            self.column_calls += calls.map(|c| c.carriers.len()).sum::<usize>();
            session
                .compact_and_upload_columns(&mut self.engine, columns, chunk.facts_by_stripe_window)
                .await
                .unwrap();
        }
        session.finish_locus_only(&mut self.engine).await.unwrap();
        let sites = out.unique_sites.iter();
        self.sites
            .extend(sites.map(|s| (s.contig, s.pos_0based, s.allele_uid)));
        let described = out.unique_sites.iter().map(|s| format!("{s:?}"));
        (out.total_records, described.collect())
    }
}

/// Compares both stores at every allele and at positions around the records.
fn assert_same(columnar: &Loader, general: &Loader, seed: u64) {
    assert_eq!(columnar.sites, general.sites, "seed {seed}");
    // Genotypes with separator and allele order.
    let loci = general
        .sites
        .iter()
        .map(|&(contig, pos, uid)| LocusQuery::at(contig, pos, VariantClass::Snv).with_allele(uid));
    let loci: Vec<LocusQuery> = loci.collect();
    let cells = |loader: &Loader| {
        let columns = CohortColumns::new(&loader.subjects).unwrap();
        loader.engine.scan_genotypes(&loci, &columns).unwrap()
    };
    for ((got, want), locus) in cells(columnar).iter().zip(cells(general)).zip(&loci) {
        assert_eq!(*got, want, "seed {seed}, {locus:?}");
    }
    let mut positions = BTreeSet::new();
    for &(contig, pos, uid) in &general.sites {
        let query = LocusQuery::at(contig, pos, VariantClass::Snv).with_allele(uid);
        let at = format!("seed {seed}, {}:{} {uid:?}", contig.0, pos + 1);
        assert_eq!(
            columnar.engine.query_locus_an(&query).unwrap(),
            general.engine.query_locus_an(&query).unwrap(),
            "{at}"
        );
        assert_eq!(
            columnar.engine.query_carriers(&query).unwrap(),
            general.engine.query_carriers(&query).unwrap(),
            "{at}"
        );
        for step in [0, 1, 2, 5, 40, 600, 65_536, 131_072] {
            positions.insert((contig, pos + step));
            positions.insert((contig, pos.saturating_sub(step)));
        }
    }
    for (contig, pos) in positions {
        let query = LocusQuery::at(contig, pos, VariantClass::Snv);
        assert_eq!(
            columnar.engine.query_locus_an(&query).unwrap(),
            general.engine.query_locus_an(&query).unwrap(),
            "seed {seed}, {}:{}",
            contig.0,
            pos + 1
        );
    }
}

#[tokio::test]
async fn random_files_give_the_same_answers_as_the_general_path() {
    let mut column_calls = 0;
    for seed in 0..30_u64 {
        let mut rng = Rng(seed);
        let samples = [1, 3, 17, 40][rng.below(4)];
        let contigs: &[&str] = [&["chr1", "chr2"][..], &["chr1", "chrX", "chrY"]][rng.below(2)];
        let profile = [StorageProfile::LocusGt, StorageProfile::LocusBcf][rng.below(2)];
        // The first file ends or starts in the middle of a stripe boundary now and then.
        let first = [0, 65_536 - 9][rng.below(2)];
        let files = [
            (random_vcf(&mut rng, samples, contigs), first),
            (random_vcf(&mut rng, 6, contigs), first + 100),
        ];
        let mut columnar = Loader::new(profile, true).await;
        let mut general = Loader::new(profile, false).await;
        for (text, first) in &files {
            let got = columnar.add(text, *first).await;
            let want = general.add(text, *first).await;
            assert_eq!(got, want, "seed {seed}");
            assert_same(&columnar, &general, seed);
        }
        assert_eq!(general.column_calls, 0);
        column_calls += columnar.column_calls;
    }
    assert!(column_calls > 2_000, "only {column_calls} columnar calls");
}
