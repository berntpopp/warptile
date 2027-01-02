//! A bulk-loaded sample is exported at every line of the source file with the genotype written
//! there. Expected values are the columns of the source text.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::io::Cursor;

use warptile_capsule::{CapsuleMode, HeaderTemplateStore, WarpCapsuleData, WarpCapsuleReader};
use warptile_catalog::allele_linear_locus;
use warptile_core::CallsetId;
use warptile_io::{
    CallsetExport, CohortVcfFormat, ContigRegistry, SiteList, StreamingBulkConfig,
    StreamingBulkOutput, VcfExportOptions, VcfIngestOptions, stream_vcf_reader_bulk_collapsing,
};

const LIST_ID: u64 = 42;

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        usize::try_from((self.0 >> 33) % u64::try_from(n).unwrap()).unwrap()
    }

    fn pick<'a>(&mut self, from: &[&'a str]) -> &'a str {
        from[self.below(from.len())]
    }
}

fn header(samples: usize) -> String {
    let mut text = String::from("##fileformat=VCFv4.3\n");
    for contig in ["chr1", "chr2", "chrX", "chrY"] {
        writeln!(text, "##contig=<ID={contig}>").unwrap();
    }
    text.push_str(
        "##FILTER=<ID=q10,Description=\"q\">\n##FILTER=<ID=s50,Description=\"s\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..samples {
        write!(text, "\ts{i}").unwrap();
    }
    text.push('\n');
    text
}

/// Random cohort file: several windows and contigs, repeated positions, unlisted alleles, deletions
/// and `*`, sites without `ALT`, symbolic alleles, both phase spellings and all ploidies.
fn random_vcf(seed: u64, samples: usize) -> String {
    let mut rng = Rng(seed);
    let mut text = header(samples);
    for contig in ["chr1", "chr2", "chrX", "chrY"] {
        let mut pos = 1_000;
        for _ in 0..rng.below(60) + 5 {
            pos += [0, 0, 1, 1, 7, 300, 40_000][rng.below(7)];
            let (ref_bases, alt) = [
                ("A", "G"),
                ("A", "G"),
                ("A", "C,T"),
                ("ACGT", "A"),
                ("ACGT", "ACTT,A,*"),
                ("C", "*,G"),
                ("T", "."),
                ("G", "<DEL>"),
                ("C", "CTT,CT,A,G"),
            ][rng.below(9)];
            let alleles = if alt == "." {
                0
            } else {
                alt.split(',').count()
            };
            let info = if alt == "<DEL>" {
                format!("SVTYPE=DEL;END={}", pos + 50)
            } else {
                ".".to_owned()
            };
            let id = rng.pick(&[".", "rs1", "a;b"]);
            let qual = rng.pick(&[".", "50", "12.5"]);
            let filter = rng.pick(&[".", "PASS", "q10;s50"]);
            let format = rng.pick(&["GT", "GT", "GT:DP:GQ", "GT:AD:DP"]);
            write!(
                text,
                "{contig}\t{pos}\t{id}\t{ref_bases}\t{alt}\t{qual}\t{filter}\t{info}\t{format}"
            )
            .unwrap();
            // Usual genotype of the line, and how often a sample has it.
            let usual = rng.pick(&["0/0", "0|0", "0/0", "0|0", "./.", "0"]);
            let share = [1, 3, 20][rng.below(3)];
            for _ in 0..samples {
                let gt = if rng.below(share) > 0 {
                    usual.to_owned()
                } else {
                    let mut allele = || match rng.below(alleles + 3) {
                        0 => ".".to_owned(),
                        n => (n - 1).min(alleles).to_string(),
                    };
                    let (a, b) = (allele(), allele());
                    match rng.below(7) {
                        0 => a,
                        1..=3 => format!("{a}|{b}"),
                        _ => format!("{a}/{b}"),
                    }
                };
                let (dp, gq) = (rng.below(40), rng.below(99));
                let depths: Vec<String> = (0..=alleles)
                    .map(|_| match rng.below(9) {
                        0 => ".".to_owned(),
                        n => (n * 5 % 23).to_string(),
                    })
                    .collect();
                let depths = depths.join(",");
                match format {
                    "GT" => write!(text, "\t{gt}"),
                    "GT:DP:GQ" => write!(text, "\t{gt}:{dp}:{gq}"),
                    _ => write!(text, "\t{gt}:{depths}:{dp}"),
                }
                .unwrap();
            }
            text.push('\n');
        }
    }
    text
}

struct Loaded {
    output: StreamingBulkOutput,
    headers: HeaderTemplateStore,
    contigs: ContigRegistry,
}

fn load(text: &str, mode: CapsuleMode) -> Loaded {
    load_with(text, mode, true)
}

/// `strip` leaves out `INFO` and vendor `FORMAT` tags, as `--bulk-load` does.
fn load_with(text: &str, mode: CapsuleMode, strip: bool) -> Loaded {
    let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::grch38_default());
    let options = VcfIngestOptions {
        mode,
        strip_cohort_info: strip,
        base_callset_id: CallsetId(100),
        ..VcfIngestOptions::default()
    };
    let config = StreamingBulkConfig {
        site_list: Some(LIST_ID),
        ..StreamingBulkConfig::default()
    };
    let output = stream_vcf_reader_bulk_collapsing(
        Cursor::new(text),
        &options,
        &mut headers,
        &mut contigs,
        None,
        config,
        |_| Ok(()),
    )
    .unwrap();
    Loaded {
        output,
        headers,
        contigs,
    }
}

impl Loaded {
    fn capsule(&self, sample: usize) -> WarpCapsuleData {
        let bytes = &self.output.capsules[sample].capsule_bytes;
        let reader = WarpCapsuleReader::open(bytes, None).unwrap();
        reader.read_all().unwrap()
    }

    /// Data lines of the exported `VCF`, split into columns.
    fn export(&self, sample: usize, list: &[u8]) -> Vec<Vec<String>> {
        let data = self.capsule(sample);
        let mut out = Vec::new();
        CallsetExport {
            data: &data,
            template: self.headers.get(&data.header_template_sha256).unwrap(),
            contigs: &self.contigs,
            options: VcfExportOptions::default(),
            sites: Some(&SiteList::open(list).unwrap()),
        }
        .write(&mut out, CohortVcfFormat::Vcf)
        .unwrap();
        rows(&String::from_utf8(out).unwrap())
    }

    fn list(&self) -> &[u8] {
        self.output.site_list.as_deref().unwrap()
    }
}

fn rows(text: &str) -> Vec<Vec<String>> {
    let lines = text.lines().filter(|l| !l.starts_with('#'));
    lines
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

fn field<'a>(row: &'a [String], column: usize, key: &str) -> Option<&'a str> {
    let at = row[8].split(':').position(|k| k == key)?;
    row[column].split(':').nth(at)
}

/// `GQ` as quantized capsules store it, see `docs/spec/warp-capsule-v1.md`.
fn gq_floor(stored: &str) -> String {
    let floors = [0, 1, 3, 5, 8, 10, 13, 15, 20, 25, 30, 40, 50, 60, 80, 99];
    let Ok(gq) = stored.parse::<u8>() else {
        return stored.to_owned();
    };
    let floor = floors.iter().rev().find(|f| **f <= gq);
    floor.unwrap().to_string()
}

#[test]
fn every_line_is_exported_with_its_genotype() {
    let samples = 12;
    let mut carried = 0;
    for seed in 0..25 {
        let text = random_vcf(seed, samples);
        let source = rows(&text);
        for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
            let loaded = load(&text, mode);
            for sample in 0..samples {
                let exported = loaded.export(sample, loaded.list());
                assert_eq!(exported.len(), source.len(), "seed {seed} sample {sample}");
                for (got, want) in exported.iter().zip(&source) {
                    let context = format!("seed {seed} {mode:?} sample {sample} {}", want[1]);
                    assert_eq!(got[..7], want[..7], "{context}");
                    let gt = field(want, 9 + sample, "GT").unwrap();
                    assert_eq!(field(got, 9, "GT"), Some(gt), "{context}");
                    let has_alt = gt.split(['/', '|']).any(|a| !matches!(a, "0" | "."));
                    for key in ["DP", "GQ", "AD"] {
                        let stored = field(want, 9 + sample, key).unwrap_or(".");
                        let got = field(got, 9, key).unwrap_or(".");
                        if has_alt && mode == CapsuleMode::LosslessClinical {
                            assert_eq!(got, stored, "{context} {key}");
                            carried += 1;
                        } else if key == "AD" {
                            // Only the depths of called alleles may be known.
                            let same = got.split(',').zip(stored.split(','));
                            let ok = got == "." || same.clone().all(|(g, s)| g == "." || g == s);
                            assert!(ok && same.count() > 0, "{context} {got} {stored}");
                        } else if !has_alt {
                            // Hom-ref lines with alternate reads keep a record, and so do half-calls
                            // where another line of the position calls more.
                            let binned = mode == CapsuleMode::QuantizedBiobank && key == "GQ";
                            let same = got == stored || (binned && got == gq_floor(stored));
                            assert!(got == "." || same, "{context} {key} {got}");
                        }
                    }
                }
            }
        }
    }
    assert!(carried > 1_000);
}

#[test]
fn a_run_minimum_is_not_reported_as_a_site_value() {
    let text = format!(
        "{}chr1\t100\t.\tA\tG\t.\t.\t.\tGT:DP:GQ\t0/0:30:60\n\
         chr1\t200\t.\tA\tG\t.\t.\t.\tGT:DP:GQ\t0/0:10:40\n",
        header(1)
    );
    let loaded = load(&text, CapsuleMode::LosslessClinical);
    for row in loaded.export(0, loaded.list()) {
        assert_eq!(
            (field(&row, 9, "DP"), field(&row, 9, "GQ")),
            (Some("."), Some("."))
        );
    }
}

#[test]
fn reference_blocks_stay_blocks_between_the_lines() {
    let text = format!(
        "{}chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=149\tGT:DP:GQ\t0/0:30:60\n\
         chr1\t150\t.\tA\tG,<NON_REF>\t.\t.\t.\tGT:DP:GQ\t0/1:31:61\n\
         chr1\t151\t.\tC\tT,<NON_REF>\t.\t.\t.\tGT:DP:GQ\t0/0:32:62\n\
         chr1\t152\t.\tA\t<NON_REF>\t.\t.\tEND=300\tGT:DP:GQ\t./.:0:0\n\
         chr2\t10\t.\tA\t<NON_REF>\t.\t.\tEND=20\tGT:DP:GQ\t0/0:33:63\n",
        header(1)
    );
    let loaded = load(&text, CapsuleMode::LosslessClinical);
    let list = SiteList::open(loaded.list()).unwrap();
    assert_eq!(list.lines(), 2, "blocks are not listed");
    let got: Vec<String> = loaded
        .export(0, loaded.list())
        .iter()
        .map(|r| {
            format!(
                "{}:{} {} {} {}",
                r[0],
                r[1],
                r[4],
                r[7],
                field(r, 9, "GT").unwrap()
            )
        })
        .collect();
    assert_eq!(
        got,
        [
            "chr1:100 <*> END=149 0/0",
            "chr1:150 G,<NON_REF> . 0/1",
            "chr1:151 T,<NON_REF> . 0/0",
            "chr1:152 <*> END=300 ./.",
            "chr2:10 <*> END=20 0/0",
        ]
    );
}

#[test]
fn erased_alleles_disappear_from_every_export() {
    let text = format!(
        "{}chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\n\
         chr1\t200\t.\tA\tG,T\t.\t.\t.\tGT\t0/1\t0/2\n\
         chr1\t300\t.\tA\tG\t.\t.\t.\tGT\t0/0\t1/1\n",
        header(2)
    );
    let loaded = load(&text, CapsuleMode::LosslessClinical);
    // The first sample is shredded: only it carries `100 A>G` and `200 A>G`.
    let private: Vec<_> = loaded.output.unique_sites.clone();
    let private: Vec<_> = private
        .into_iter()
        .filter(|s| {
            let at = allele_linear_locus(&s.allele_uid).unwrap().1;
            at == 99 || (at == 199 && s.alt_bases == b"G")
        })
        .collect();
    assert_eq!(private.len(), 2);
    let list = SiteList::open(loaded.list()).unwrap();
    let erased = list
        .without_alleles(&private, &BTreeSet::new(), true)
        .unwrap()
        .unwrap();
    let got: Vec<String> = loaded
        .export(1, &erased)
        .iter()
        .map(|r| format!("{} {} {}", r[1], r[4], field(r, 9, "GT").unwrap()))
        .collect();
    assert_eq!(got, ["200 T 0/1", "300 G 1/1"]);
}

#[test]
fn a_foreign_site_list_is_refused() {
    let text = random_vcf(3, 2);
    let loaded = load(&text, CapsuleMode::LosslessClinical);
    let data = loaded.capsule(0);
    let list = SiteList::open(loaded.list()).unwrap();
    assert_eq!(
        list.callsets(),
        &BTreeSet::from([CallsetId(100), CallsetId(101)])
    );
    let mut other = data.clone();
    other.callset_id = CallsetId(7);
    let export = |data: &WarpCapsuleData| {
        CallsetExport {
            data,
            template: loaded.headers.get(&data.header_template_sha256).unwrap(),
            contigs: &loaded.contigs,
            options: VcfExportOptions::default(),
            sites: Some(&list),
        }
        .write(Vec::new(), CohortVcfFormat::Bcf)
    };
    assert!(export(&data).is_ok());
    assert!(export(&other).is_err());
    other.callset_id = data.callset_id;
    other.site_calls = None;
    assert!(export(&other).is_err());
}

/// Lists with missing items keep the type of the header, which `BCF` needs.
#[test]
fn lists_with_missing_items_are_exported_as_bcf() {
    let head = header(1).replace(
        "#CHROM",
        "##INFO=<ID=XI,Number=.,Type=Integer,Description=\"i\">\n\
         ##INFO=<ID=XF,Number=A,Type=Float,Description=\"f\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n\
         ##FORMAT=<ID=YF,Number=A,Type=Float,Description=\"y\">\n#CHROM",
    );
    let line = "chr1\t100\t.\tA\tG,T\t.\t.\tXI=3,.;XF=0.5,.\tGT:PL:YF\t0/1:28,0,51,.,.,.:.,0.25\n";
    let loaded = load_with(
        &format!("{head}{line}"),
        CapsuleMode::LosslessClinical,
        false,
    );
    let data = loaded.capsule(0);
    let list = SiteList::open(loaded.list()).unwrap();
    for sites in [Some(&list), None] {
        let mut out = Vec::new();
        CallsetExport {
            data: &data,
            template: loaded.headers.get(&data.header_template_sha256).unwrap(),
            contigs: &loaded.contigs,
            options: VcfExportOptions::default(),
            sites,
        }
        .write(&mut out, CohortVcfFormat::Bcf)
        .unwrap();
        let mut reader = noodles::bcf::io::Reader::new(out.as_slice());
        let header = reader.read_header().unwrap();
        let record = reader.record_bufs(&header).next().unwrap().unwrap();
        let text = format!("{record:?}");
        if sites.is_some() {
            let pl = "Integer([Some(28), Some(0), Some(51), None, None, None])";
            assert!(text.contains(pl), "{text}");
            assert!(text.contains("Float([None, Some(0.25)])"), "{text}");
            assert!(text.contains("Integer([Some(3), None])"), "{text}");
            assert!(text.contains("Float([Some(0.5), None])"), "{text}");
        }
    }
}
