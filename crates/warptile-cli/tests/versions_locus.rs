//! Several stored callsets per person in the profiles `locus-bcf` and `locus-gt`, which keep only the
//! tiles of current callsets.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fs;
use std::path::Path;

use common::callers::{answers, carried, next, vcf};
use common::{Store, files_below};

const SAMPLES: [&str; 3] = ["ann", "bob", "cas"];
const PROFILES: [&str; 2] = ["locus-bcf", "locus-gt"];

/// The `VCF` `text` with the sample in column `keep` only.
fn one_sample(text: &str, keep: usize) -> String {
    let lines = text.lines().map(|line| {
        if line.starts_with("##") {
            return format!("{line}\n");
        }
        let f: Vec<&str> = line.split('\t').collect();
        format!("{}\t{}\n", f[..9].join("\t"), f[9 + keep])
    });
    lines.collect()
}

/// A new store with `profile` that reads the files one after the other.
fn fresh(flags: &[&str], profile: &str, files: &[&str]) -> Store {
    let store = Store::init(flags);
    for (n, text) in files.iter().enumerate() {
        let input = store.write(&format!("{n}.vcf"), text);
        let person = (n + 1).to_string();
        let args = [
            "--input",
            &input,
            "--profile",
            profile,
            "--subject-id",
            &person,
        ];
        let one = text
            .lines()
            .any(|l| l.starts_with("#CHROM") && l.split('\t').count() == 10);
        store.run("ingest", &args[..if one { 6 } else { 4 }]);
    }
    store
}

/// [`answers`] with a list of sites, a filter and a quality limit.
fn more_answers(store: &Store) -> Vec<String> {
    let mut out = answers(store).to_vec();
    let path = store.path("more");
    for (command, args) in [
        (
            "export",
            &["--format", "vcf", "--sites-only", "--output"][..],
        ),
        ("query", &["--where", "carriers >= 1 and ac < 4", "--out"]),
        (
            "query",
            &[
                "--mode", "summary", "--contig", "chr1", "--min-gq", "20", "--out",
            ],
        ),
    ] {
        if args.contains(&"--min-gq") && store.run("inspect", &[])["storage_profile"] == "locus-gt"
        {
            continue;
        }
        store.run(command, &[args, &[path.as_str()]].concat());
        out.push(fs::read_to_string(&path).unwrap());
    }
    out
}

fn assert_same(got: &[String], want: &[String], context: &str) {
    for (got, want) in got.iter().zip(want) {
        let first = got.lines().zip(want.lines()).find(|(a, b)| a != b);
        assert_eq!(first, None, "{context}");
        assert_eq!(got.lines().count(), want.lines().count(), "{context}");
    }
}

fn count(store: &Store, magic: &[u8]) -> usize {
    let files = files_below(Path::new(&store.path("store")));
    let found = |bytes: &Vec<u8>| bytes.windows(magic.len()).filter(|w| *w == magic).count();
    files.values().map(found).sum()
}

/// The `VCF` `text` with `AD`, which the first sample lacks in some lines.
fn with_reads(state: &mut u64, text: &str) -> String {
    let mut out = String::new();
    for line in text.lines() {
        let mut f: Vec<String> = line.split('\t').map(str::to_owned).collect();
        if line.starts_with("#CHROM") {
            out += "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n";
        } else if !line.starts_with('#') {
            f[8] += ":AD";
            let alts = f[4].split(',').count();
            for (nth, cell) in f.iter_mut().skip(9).enumerate() {
                if nth == 0 && next(state, 5) == 0 {
                    *cell += ":.";
                    continue;
                }
                let depths = (0..=alts).map(|_| [0, 0, 1, 2, 30][next(state, 5)].to_string());
                *cell = format!("{cell}:{}", depths.collect::<Vec<_>>().join(","));
            }
        }
        out += &f.join("\t");
        out.push('\n');
    }
    out
}

/// Filters on the reads of calls without the allele.
const READS: [&str; 6] = [
    "any(everyone, noncarrier and ad >= 2)",
    "any(everyone, noncarrier and ab >= 0.1)",
    "any(everyone, noncarrier and dp >= 100 and ad == 30)",
    "none(everyone, carrier or ad >= 2)",
    "any(\"ann\", noncarrier and ad < 2)",
    "any(\"cas\", carrier) and all(\"bob\", noncarrier and ad < 2)",
];

/// The result of each of [`READS`].
fn reads(store: &Store) -> Vec<String> {
    let path = store.path("reads");
    let ask = |text: &&str| {
        store.run("query", &["--where", text, "--out", &path]);
        fs::read_to_string(&path).unwrap()
    };
    READS.iter().map(ask).collect()
}

/// Filters on the reads of calls without the allele need witnesses and the site list of a bulk load.
/// Both answer as before when a version is the current one again.
#[test]
fn versions_answer_filters_on_reads() {
    let mut state = 77;
    for bulk in [true, false] {
        let files: Vec<String> = (0..2)
            .map(|_| {
                let text = vcf(&mut state, &SAMPLES);
                with_reads(&mut state, &text)
            })
            .collect();
        let mode = ["--profile", "locus-bcf", "--bulk-load"];
        let mode = &mode[..if bulk { 3 } else { 2 }];
        let store = Store::init(&["--plaintext"]);
        let first = store.write("first.vcf", &files[0]);
        store.run("ingest", &[&["--input", &first], mode].concat());
        let before = reads(&store);
        let rows: Vec<usize> = before.iter().map(|r| r.lines().count()).collect();
        assert!(rows[0] > 5 && rows[2] > 1, "{rows:?}");
        assert_eq!(rows[4] > 1 && rows[5] > 1, bulk, "{rows:?}");

        let second = store.write("second.vcf", &files[1]);
        store.run("ingest", &["--input", &second, "--make-current"]);
        let alone = fresh(&["--plaintext"], "locus-bcf", &[&files[1]]);
        assert_same(&reads(&store), &reads(&alone), &format!("{bulk} new"));
        // One person after the other, with the same answers as two loads of their own files.
        store.run("callsets", &["--use", "1"]);
        let mixed = Store::init(&["--plaintext"]);
        for (person, file, mode) in [(1, 0, mode), (2, 1, &mode[..2]), (3, 1, &mode[..2])] {
            let text = one_sample(&files[file], person - 1);
            let input = mixed.write(&format!("{person}.vcf"), &text);
            let person = person.to_string();
            let args = ["--input", &input, "--subject-id", &person];
            mixed.run("ingest", &[&args, mode].concat());
        }
        assert_same(&reads(&store), &reads(&mixed), &format!("{bulk} mixed"));
        store.run("callsets", &["--use", "2"]);
        store.run("compact", &["--force"]);
        store.run("callsets", &["--use", "3"]);
        assert_same(&reads(&store), &before, &format!("{bulk} back"));
    }
}

/// An interrupted bulk load leaves a site list behind, whose callset numbers are used again.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn a_list_of_an_interrupted_load_says_nothing_about_the_next_file() {
    let mut state = 5;
    let text = vcf(&mut state, &SAMPLES);
    let [first, second] = std::array::from_fn(|_| with_reads(&mut state, &text));
    let empty = Store::init(&["--plaintext"]);
    let first = empty.write("first.vcf", &first);
    let second_file = empty.write("second.vcf", &second);
    let load = ["--input", &first, "--profile", "locus-bcf", "--bulk-load"];
    let want = reads(&fresh(&["--plaintext"], "locus-bcf", &[&second]));
    let mut left_behind = 0;
    for point in 1.. {
        let store = empty.duplicate();
        if !store.crash("ingest", &load, point) {
            break;
        }
        let files = files_below(Path::new(&store.path("store")));
        let has_list = files.keys().any(|path| path.contains("/site_lists/"));
        if has_list && store.run("inspect", &[])["total_callsets"] == 0 {
            left_behind += 1;
            let args = ["--input", &second_file, "--profile", "locus-bcf"];
            store.run("ingest", &args);
            assert_same(&reads(&store), &want, &format!("point {point}"));
        }
    }
    assert!(left_behind > 0);
}

/// Persons change between three files one by one, in any order. The store always answers like a new
/// one that read the current file of each person.
#[test]
fn any_mixture_of_versions_answers_like_a_new_store() {
    let mut state = 4_242;
    for (profile, bulk) in [
        ("locus-bcf", true),
        ("locus-bcf", false),
        ("locus-gt", true),
    ] {
        let files: Vec<String> = (0..3).map(|_| vcf(&mut state, &SAMPLES)).collect();
        let store = Store::init(&["--plaintext"]);
        for (n, text) in files.iter().enumerate() {
            let input = store.write(&format!("{n}.vcf"), text);
            let mut args = vec!["--input", &input, "--profile", profile];
            args.push(["--make-current", "--keep-current"][usize::from(n == 2)]);
            if n == 0 {
                args.pop();
                args.extend(bulk.then_some("--bulk-load"));
            }
            store.run("ingest", &args);
        }
        let mut current = [1; 3];
        for step in 0..8 {
            if step > 0 {
                let person = next(&mut state, 3);
                current[person] = next(&mut state, 3);
                let id = (3 * current[person] + person + 1).to_string();
                store.run("callsets", &["--use", &id]);
            }
            if step == 4 {
                store.run("compact", &["--force"]);
            }
            let parts = [0, 1, 2].map(|p| one_sample(&files[current[p]], p));
            let want = fresh(
                &["--plaintext"],
                profile,
                &parts.each_ref().map(String::as_str),
            );
            let context = format!("{profile} {bulk} step {step} {current:?}");
            assert_same(&more_answers(&store), &more_answers(&want), &context);
        }
    }
}

#[test]
fn a_version_that_is_not_current_is_exported_like_a_current_one() {
    let mut state = 99;
    for profile in PROFILES {
        let [old, new] = std::array::from_fn(|_| vcf(&mut state, &SAMPLES[..1]));
        let store = fresh(&["--plaintext"], profile, &[&old]);
        let input = store.write("new.vcf", &new);
        store.run("ingest", &["--input", &input, "--keep-current"]);
        let alone = fresh(&["--plaintext"], profile, &[&new]);
        let path = store.path("one");
        let export = |store: &Store, id: &str| {
            let args = ["--format", "vcf", "--callset-id", id, "--output", &path];
            store.run("export", &args);
            fs::read_to_string(&path).unwrap()
        };
        assert_eq!(export(&store, "2"), export(&alone, "1"), "{profile}");
        let args = [
            "--format",
            "arrow-json",
            "--callset-id",
            "2",
            "--output",
            &path,
        ];
        assert!(store.fail("export", &args).contains(profile));
    }
}

/// Persons with one callset have no capsule, and none is left of an erased person.
#[test]
fn only_versions_that_are_not_current_have_a_capsule() {
    let mut state = 12;
    for profile in PROFILES {
        let [old, new] = std::array::from_fn(|_| vcf(&mut state, &SAMPLES));
        let store = fresh(&["--plaintext"], profile, &[&old]);
        assert_eq!(count(&store, b"WFCT\x01"), 0);
        assert_eq!(
            store.run("inspect", &[])["capsule_count"]
                .as_u64()
                .unwrap_or(0),
            0
        );
        let input = store.write("new.vcf", &new);
        store.run("ingest", &["--input", &input, "--make-current"]);
        assert_eq!(count(&store, b"WFCT\x01"), 3);
        store.run("delete", &["--shred-subject", "1"]);
        assert_eq!(count(&store, b"WFCT\x01"), 2, "{profile}");
        store.run("delete", &["--callset-id", "2"]);
        assert_eq!(count(&store, b"WFCT\x01"), 1, "{profile}");
        assert!(store.fail("callsets", &["--use", "1"]).contains("eras"));
    }
}

/// The capsules of an encrypted store can only be used with its keys.
#[test]
fn an_encrypted_store_keeps_versions_encrypted() {
    let mut state = 3;
    let [old, new] = std::array::from_fn(|_| vcf(&mut state, &SAMPLES[..1]));
    let store = Store::init(&[]);
    let keys = store.path("keys.json");
    let input = store.write("old.vcf", &old);
    let args = [
        "--input",
        &input,
        "--profile",
        "locus-bcf",
        "--keyring",
        &keys,
    ];
    store.run("ingest", &args);
    let before = more_answers(&store);
    let input = store.write("new.vcf", &new);
    store.run(
        "ingest",
        &["--input", &input, "--make-current", "--keyring", &keys],
    );
    assert_eq!(count(&store, b"WFCT\x01"), 0);
    store.run("callsets", &["--use", "1", "--keyring", &keys]);
    assert_same(&more_answers(&store), &before, "encrypted");
    store.run("compact", &["--force", "--keyring", &keys]);
    assert_eq!(count(&store, b"WFCT\x01"), 0);
    store.run("callsets", &["--use", "2", "--keyring", &keys]);
    fs::remove_file(&keys).unwrap();
    store.fail("callsets", &["--use", "1", "--keyring", &keys]);
    let export = ["--format", "vcf", "--callset-id", "1", "--output", "-"];
    store.fail("export", &export);
}

/// `replace` drops the genotypes of the former callset, whether or not others are kept.
#[test]
fn replace_and_versions_go_together() {
    let mut state = 8;
    let files: Vec<String> = (0..3).map(|_| vcf(&mut state, &SAMPLES[..1])).collect();
    let store = fresh(&["--plaintext"], "locus-bcf", &[&files[0]]);
    let second = store.write("second.vcf", &files[1]);
    store.run("ingest", &["--input", &second, "--make-current"]);
    let third = store.write("third.vcf", &files[2]);
    store.run(
        "replace",
        &[
            "--input",
            &third,
            "--old-callset-id",
            "2",
            "--new-callset-id",
            "3",
        ],
    );
    // `replace` leaves the alleles that nobody carries in the site index as they are, and a `*` only
    // shows where an allele is listed.
    let calls = |store: &Store| {
        let mut found = carried(&answers(store)[0]);
        found.retain(|call| !call.contains(" * "));
        found
    };
    let solo = |n: usize| calls(&fresh(&["--plaintext"], "locus-bcf", &[&files[n]]));
    assert_same(&calls(&store), &solo(2), "replaced");
    let error = store.fail("callsets", &["--use", "2"]);
    assert!(error.contains("no stored genotypes"), "{error}");
    store.run("callsets", &["--use", "1"]);
    assert_same(&calls(&store), &solo(0), "back");
    store.run("callsets", &["--use", "3"]);
    assert_same(&calls(&store), &solo(2), "again");
}

/// Cleaning up removes neither the capsules of versions that are not current nor the lists of their
/// alleles, which exist in no other file.
#[test]
fn cleaning_up_keeps_what_the_other_versions_need() {
    let mut state = 77;
    for (profile, flags) in [("locus-bcf", &["--plaintext"][..]), ("locus-gt", &[])] {
        let [first, second] = [(); 2].map(|()| vcf(&mut state, &SAMPLES));
        let store = fresh(flags, profile, &[&first]);
        let input = store.write("second.vcf", &second);
        store.run(
            "ingest",
            &["--input", &input, "--keep-current", "--label", "b"],
        );
        let old = more_answers(&store);
        let mut new = Vec::new();
        for (round, (target, other)) in [("4", "1"), ("1", "4"), ("4", "1"), ("1", "4")]
            .into_iter()
            .enumerate()
        {
            let context = format!("{profile} round {round}");
            let first: u64 = target.parse().unwrap();
            for id in first..first + 3 {
                store.run("callsets", &["--use", &id.to_string()]);
            }
            let lists = |store: &Store| {
                let root = store.path("store/warptile_meta");
                files_below(Path::new(&root))
                    .into_iter()
                    .filter(|(name, _)| name.contains("site_"))
                    .collect::<Vec<_>>()
            };
            let out = store.path("aside.vcf");
            let export = ["--format", "vcf", "--callset-id", other, "--output", &out];
            store.run("export", &export);
            let (aside, kept) = (fs::read_to_string(&out).unwrap(), lists(&store));
            assert!(kept.iter().any(|(name, _)| name.contains("site_names")));
            if round == 2 {
                store.run("compact", &["--force"]);
            }
            store.run("cleanup", &[]);
            assert_eq!(store.run("cleanup", &["--dry-run"])["outdated_files"], 0);
            assert!(lists(&store) == kept, "{context}");
            store.run("export", &export);
            assert_eq!(fs::read_to_string(&out).unwrap(), aside, "{context}");
            let got = more_answers(&store);
            if round == 0 {
                assert_ne!(got, old);
                new.clone_from(&got);
            }
            assert_same(&got, if target == "1" { &old } else { &new }, &context);
        }
    }
}

#[test]
fn a_replacement_keeps_symbolic_sites_that_others_are_called_for() {
    let text = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
        ##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tann\tbob\tcas\n\
        chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0\n\
        chr1\t200\t.\tA\t<DEL>\t.\tPASS\tEND=900\tGT\t0/0\t0/0\t0/0\n\
        chr1\t300\t.\tA\t<INS>\t.\tPASS\tEND=300;SVLEN=70\tGT\t0/0\t0/0\t0/0\n\
        chr1\t400\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\t0/0\t0/1\n";
    let store = fresh(&["--plaintext"], "locus-bcf", &[text]);
    let without = |line: &&str| {
        !["chr1\t100", "chr1\t200", "chr1\t300"]
            .iter()
            .any(|p| line.starts_with(p))
    };
    let lines: Vec<&str> = text.lines().filter(without).collect();
    let input = store.write("new.vcf", &one_sample(&lines.join("\n"), 0));
    let ids = ["--old-callset-id", "1", "--new-callset-id", "9"];
    store.run("replace", &[&ids[..], &["--input", &input]].concat());
    let out = store.path("after.vcf");
    store.run("export", &["--format", "vcf", "--output", &out]);
    let text = fs::read_to_string(out).unwrap();
    let rows = text.lines().filter(|l| !l.starts_with('#'));
    let positions: Vec<&str> = rows.map(|l| l.split('\t').nth(1).unwrap()).collect();
    assert_eq!(positions, ["100", "200", "300", "400"]);
}

/// A file of `sample` with one `<DEL>` on `contig` with the copy number `cn`.
fn deletion(store: &Store, name: &str, sample: &str, contig: &str, cn: u8) -> String {
    let text = format!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n##ALT=<ID=DEL,Description=\"d\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"c\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n\
         {contig}\t700\t.\tA\t<DEL>\t.\tPASS\tEND=9000\tGT:CN\t0/1:{cn}\n"
    );
    store.write(name, &text)
}

/// Numbers of alleles with `cn == 0` and `cn == 1`.
fn copy_numbers(store: &Store) -> [usize; 2] {
    ["cn == 0", "cn == 1"].map(|filter| {
        let path = store.path("cn.tsv");
        store.run(
            "query",
            &["--mode", "summary", "--where", filter, "--out", &path],
        );
        fs::read_to_string(path).unwrap().lines().count() - 1
    })
}

const RGFA: &str = "S\ts1\tACGT\tSN:Z:chr1\tSO:i:0\tSR:i:0\nS\ts2\tG\tSN:Z:chr1\tSO:i:4\tSR:i:0\n\
    S\ts3\tT\tSN:Z:alt\tSO:i:0\tSR:i:1\nS\ts4\tACGT\tSN:Z:chr1\tSO:i:5\tSR:i:0\n\
    L\ts1\t+\ts2\t+\t0M\nL\ts2\t+\ts4\t+\t0M\nL\ts1\t+\ts3\t+\t0M\nL\ts3\t+\ts4\t+\t0M\n";
const SV: [&str; 2] = ["--modality", "sv-rd"];

#[test]
fn copy_numbers_are_those_of_the_current_callsets() {
    for profile in ["locus-bcf", "clinical-dual"] {
        let store = Store::init(&["--plaintext"]);
        let ingest = |args: &[&str]| {
            let args = [&["--profile", profile], args].concat();
            store.run("ingest", &args);
        };
        let one = deletion(&store, "one.vcf", "ann", "chr1", 1);
        let zero = deletion(&store, "zero.vcf", "ann", "chr1", 0);
        let snv = store.write("snv.vcf", &common::one_site_vcf("ann", 99));
        let snv_2 = store.write("snv_2.vcf", &common::one_site_vcf("ann", 98));
        ingest(&["--input", &snv, "--modality", "hifi-wgs"]);
        ingest(&[&["--input", &one, "--subject-id", "1"], &SV[..]].concat());
        assert_eq!(copy_numbers(&store), [0, 1], "{profile}");
        ingest(&[&["--input", &zero, "--keep-current"], &SV[..]].concat());
        assert_eq!(copy_numbers(&store), [0, 1], "{profile} kept");
        let ids = ["--old-callset-id", "1", "--new-callset-id", "4"];
        store.run("replace", &[&ids[..], &["--input", &snv_2]].concat());
        assert_eq!(copy_numbers(&store), [0, 1], "{profile} other technology");
        ingest(
            &[
                &["--input", &one, "--make-current", "--label", "x"],
                &SV[..],
            ]
            .concat(),
        );
        store.run("delete", &["--callset-id", "2"]);
        assert_eq!(copy_numbers(&store), [0, 0], "{profile} deleted");
    }
}

#[test]
fn copy_numbers_of_several_files_are_stored() {
    for profile in ["locus-bcf", "clinical-dual"] {
        for (samples, contigs) in [
            (["ann", "bob"], ["chr1"; 2]),
            (["ann"; 2], ["chr1", "chr2"]),
        ] {
            let store = Store::init(&["--plaintext"]);
            let first = deletion(&store, "1.vcf", samples[0], contigs[0], 1);
            let second = deletion(&store, "2.vcf", samples[1], contigs[1], 0);
            let files = ["--input", &first, "--input", &second, "--profile", profile];
            store.run("ingest", &[&files, &SV[..]].concat());
            assert_eq!(copy_numbers(&store), [1, 1], "{profile} {samples:?}");
        }
    }
}

/// The metrics of a version are kept with its callset, so an erased person leaves none.
#[test]
fn copy_numbers_go_with_the_person() {
    let store = Store::init(&["--plaintext"]);
    let one = deletion(&store, "one.vcf", "ann", "chr1", 1);
    let zero = deletion(&store, "zero.vcf", "ann", "chr1", 0);
    store.run("ingest", &[&["--input", &one], &SV[..]].concat());
    store.run(
        "ingest",
        &[&["--input", &zero, "--keep-current"], &SV[..]].concat(),
    );
    store.run("delete", &["--shred-subject", "1"]);
    assert!(!Path::new(&store.path("store/warptile_meta/sv_format.wsv")).exists());
}

#[test]
#[cfg_attr(not(debug_assertions), ignore = "requires debug crash hooks (#42)")]
fn copy_numbers_survive_every_crash() {
    let empty = Store::init(&["--plaintext"]);
    let file = deletion(&empty, "one.vcf", "ann", "chr1", 1);
    let args = [&["--input", &file, "--profile", "locus-bcf"], &SV[..]].concat();
    for point in 1.. {
        let store = empty.duplicate();
        let finished = !store.crash("ingest", &args, point);
        if store.run("inspect", &[])["active_callsets"] == 0 {
            // Callset 1 is then of another person, who must not get these values.
            let other = store.duplicate();
            let graph = other.write("g.rgfa", RGFA);
            other.run("ingest", &["--input", &graph, "--subject-id", "9"]);
            assert!(!Path::new(&other.path("store/warptile_meta/sv_format.wsv")).exists());
            store.run("ingest", &args);
        }
        assert_eq!(copy_numbers(&store), [0, 1], "point {point}");
        if finished {
            break;
        }
    }
}

/// A changed byte is an error, and files of v0.6.2, which name persons, are read.
#[test]
fn copy_number_files_are_checked() {
    let store = Store::init(&["--plaintext"]);
    let file = deletion(&store, "one.vcf", "ann", "chr1", 1);
    store.run("ingest", &[&["--input", &file], &SV[..]].concat());
    let path = store.path("store/warptile_meta/sv_format.wsv");
    let bytes = fs::read(&path).unwrap();
    for place in (0..bytes.len()).step_by(9) {
        let mut damaged = bytes.clone();
        damaged[place] ^= 2;
        fs::write(&path, damaged).unwrap();
        store.fail("query", &["--mode", "summary", "--where", "cn == 1"]);
    }
    // Person 1 has callset 1, and the old file has neither a checksum nor a list of callsets.
    fs::write(&path, [b"WTSV\x01", &bytes[21..]].concat()).unwrap();
    assert_eq!(copy_numbers(&store), [0, 1]);
}

/// An import without copy numbers reads only the list of callsets, unless one of them is left over from
/// a crash. Its number can also be below that of a stored one.
#[test]
fn imports_do_not_unpack_the_copy_numbers_of_others() {
    for flags in [&["--plaintext"][..], &[]] {
        let store = Store::init(flags);
        let file = deletion(&store, "one.vcf", "ann", "chr1", 1);
        store.run(
            "ingest",
            &[&["--input", &file, "--callset-id", "5"], &SV[..]].concat(),
        );
        let path = store.path("store/warptile_meta/sv_format.wsv");
        let bytes = fs::read(&path).unwrap();
        let at = if flags.is_empty() { 9 } else { 13 };
        assert_eq!(bytes[at..at + 8], 5_u64.to_le_bytes());
        let graph = store.write("g.rgfa", RGFA);
        let other = ["--input", &graph, "--subject-id", "9", "--callset-id", "3"];

        let mut damaged = bytes.clone();
        *damaged.last_mut().unwrap() ^= 1;
        fs::write(&path, &damaged).unwrap();
        store.duplicate().run("ingest", &other);
        // Callset 3 is not stored, so its entries must go before the number is given again.
        damaged[at] = 3;
        fs::write(&path, &damaged).unwrap();
        store.fail("ingest", &other);
    }
}
