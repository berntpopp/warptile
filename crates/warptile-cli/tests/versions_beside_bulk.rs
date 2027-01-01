//! Erasing a person of a bulk load keeps the reference calls of the others, also when these are read
//! from their capsules again because a CNV callset in the same slot changes.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use common::callers::{next, vcf};
use common::{HEADER, Store, files_below, one_site_vcf};
use warptile_core::{AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor};
use warptile_io::SiteList;

const PEOPLE: [&str; 3] = ["ann", "bob", "cyd"];
const PROFILES: [&str; 2] = ["clinical-dual", "biobank-dual"];

fn ingest(store: &Store, text: &str, args: &[&str]) {
    let input = store.write("in.vcf", text);
    store.run("ingest", &[&["--input", &input], args].concat());
}

/// `AN` at a position for an allele that no file names.
fn an(store: &Store, contig: &str, pos_0based: u32) -> u64 {
    let pos = pos_0based.to_string();
    let id = if contig == "chrX" { 23 } else { 1 };
    let anchor = LocusAnchor::Linear {
        contig: ContigId(id),
        pos_0based,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: "A".into(),
        alt_bases: "ACCCCC".into(),
    };
    let system = CoordSystemDigest::from_descriptor("GRCh38");
    let uid = AlleleUid::compute(system, &anchor, &payload);
    let bytes = [
        &uid.coord_system.0[..],
        &uid.anchor_sort_key,
        &uid.vrs_digest,
    ]
    .concat();
    let mut allele = String::new();
    for b in bytes {
        let _ = write!(allele, "{b:02x}");
    }
    let args = ["--contig", contig, "--pos", &pos, "--allele", &allele];
    let answer = store.run("an", &args);
    answer["an_total_with_star"].as_u64().unwrap()
}

#[test]
fn a_reference_call_outlives_the_only_carrier_of_the_line() {
    let exome = format!(
        "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tann\tbob\n\
         chr1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\t0/0\n\
         chr1\t200\trs77\tA\tG\t40\tLowQual\t.\tGT\t0/0\t0/1\n\
         chr1\t300\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\t0/0\n"
    );
    for profile in PROFILES {
        for flags in [&["--plaintext"][..], &[]] {
            for erase in [["--shred-subject", "2"], ["--callset-id", "2"]] {
                let context = format!("{profile} {flags:?} {erase:?}");
                let store = Store::init(flags);
                let of = ["--profile", profile, "--subject-id", "1", "--modality"];
                ingest(
                    &store,
                    &exome,
                    &[&of[..], &["srs-wes", "--bulk-load"]].concat(),
                );
                ingest(
                    &store,
                    &one_site_vcf("ann", 5_000),
                    &[&of[..], &["sv-rd"]].concat(),
                );
                assert_eq!(an(&store, "chr1", 199), 4, "{context}");
                store.run("delete", &erase);
                assert_eq!(an(&store, "chr1", 199), 2, "{context}: erased");

                let root = store.path("store/warptile_meta/site_lists");
                let files = files_below(Path::new(&root));
                let list = SiteList::open(files.values().next().unwrap()).unwrap();
                let lines: Vec<_> = list.blocks().flat_map(Result::unwrap).collect();
                // Without any field of the line, and so without bytes of them: a reader refuses excess.
                let mut bare = lines[0].clone().unwrap();
                bare.pos_0based = 199;
                (bare.ref_bases, bare.alts, bare.filter) = (String::new(), Vec::new(), None);
                assert_eq!(lines[1], Some(bare), "{context}");
                assert!(lines[2].as_ref().is_some_and(|l| l.ref_bases == "A"));

                store.run("delete", &["--callset-id", "3"]);
                assert_eq!(an(&store, "chr1", 199), 2, "{context}: CNV deleted");
                assert_eq!(an(&store, "chr1", 99), 2, "{context}: CNV deleted");
                store.run("compact", &["--force"]);
                assert_eq!(an(&store, "chr1", 199), 2, "{context}: compacted");
                let out = store.path("ann.vcf");
                let args = ["--callset-id", "1", "--format", "vcf", "--output", &out];
                store.run("export", &args);
                let text = fs::read_to_string(out).unwrap();
                let rows = text.lines().filter(|l| !l.starts_with('#'));
                let positions: Vec<_> = rows.map(|l| l.split('\t').nth(1).unwrap()).collect();
                assert_eq!(positions, ["100", "300"], "{context}");
            }
        }
    }
}

/// What the store should have of one person.
#[derive(Clone, Default)]
struct Person {
    exome: bool,
    /// Whether it is from the bulk load, and its text.
    cnv: Option<(bool, String)>,
}

/// The columns of `people` in `text`.
fn columns_of(text: &str, people: &[&str]) -> String {
    let mut out = String::new();
    let mut wanted = Vec::new();
    for line in text.lines() {
        if line.starts_with("##") {
            out += line;
        } else {
            let fields: Vec<&str> = line.split('\t').collect();
            if line.starts_with('#') {
                let at = |p: &&str| fields.iter().position(|f| f == p).unwrap();
                wanted = (0..9).chain(people.iter().map(at)).collect();
            }
            let kept: Vec<&str> = wanted.iter().map(|&i| fields[i]).collect();
            out += &kept.join("\t");
        }
        out.push('\n');
    }
    out
}

/// A file for a bulk load, with a line at all positions of [`vcf`]. Half calls on two lines also count
/// between them there, which differs from what the capsules give for a callset beside it.
fn on_every_position(state: &mut u64) -> String {
    let mut lines = BTreeMap::new();
    let mut header = String::new();
    while lines.len() < 80 {
        header.clear();
        for line in vcf(state, &PEOPLE).split_inclusive('\n') {
            let mut fields = line.split('\t');
            match (fields.next(), fields.next().map(str::parse::<u32>)) {
                (Some(contig), Some(Ok(pos))) => {
                    let key = (contig.to_owned(), pos);
                    lines.entry(key).or_insert_with(|| line.to_owned());
                }
                _ => header += line,
            }
        }
    }
    header + &lines.into_values().collect::<String>()
}

/// Loads the columns of `people` under their usual numbers.
fn load(store: &Store, text: &str, people: &[&str], modality: &str, args: &[&str]) {
    if people.is_empty() {
        return;
    }
    let mut map = "sample\tsubject_id\tsex\n".to_owned();
    for person in people {
        let number = PEOPLE.iter().position(|p| p == person).unwrap() + 1;
        let _ = writeln!(map, "{person}\t{number}\tunknown");
    }
    let map = store.write("people.tsv", &map);
    let of = ["--samples", &map, "--modality", modality];
    ingest(store, &columns_of(text, people), &[&of[..], args].concat());
}

/// `AC`, `AN` and the genotypes, without qualities, of every allele with a carrier.
fn carried(store: &Store) -> Vec<String> {
    let path = store.path("carried.vcf");
    let args = ["--format", "vcf", "--split-alleles", "--output", &path];
    store.run("export", &args);
    let text = fs::read_to_string(path).unwrap();
    let rows = text.lines().filter(|l| !l.starts_with("##"));
    let rows = rows.filter(|l| !l.contains("\tAC=0;") && !l.contains("\tAC=0,"));
    // Two files may have different copies of a half call; which one is written is not defined.
    let genotype = |f: &str| {
        let gt = f.split(':').next().unwrap();
        match gt.split_once(['/', '|']) {
            Some((".", called) | (called, ".")) => format!("{called}/."),
            _ => gt.to_owned(),
        }
    };
    rows.map(|l| {
        let fields: Vec<&str> = l.split('\t').collect();
        let genotypes: Vec<_> = fields[9..].iter().map(|f| genotype(f)).collect();
        format!("{} {}", fields[..8].join(" "), genotypes.join(" "))
    })
    .collect()
}

/// The current callset of a person.
fn current(store: &Store, person: &str, modality: &str) -> String {
    let list = store.run("callsets", &["--json"]);
    let rows = list["callsets"].as_array().unwrap();
    let row = rows
        .iter()
        .find(|r| r["sample"] == person && r["technology"] == modality && r["status"] == "active");
    row.unwrap()["callset_id"].to_string().replace('"', "")
}

/// `AN` at each position of `text`, whatever allele is listed there.
fn all_an(store: &Store, text: &str) -> Vec<(String, u64)> {
    let lines = text.lines().filter(|l| !l.starts_with('#'));
    lines
        .map(|l| {
            let mut fields = l.split('\t');
            let (contig, pos) = (fields.next().unwrap(), fields.next().unwrap());
            let found = an(store, contig, pos.parse::<u32>().unwrap() - 1);
            (format!("{contig}:{pos}"), found)
        })
        .collect()
}

#[test]
fn erasures_and_cnv_changes_in_any_order_leave_the_calls_of_the_others() {
    let mut state = 77;
    for (round, profile) in (0..6).zip(PROFILES.into_iter().cycle()) {
        let flags: &[&str] = if round % 3 == 0 {
            &[]
        } else {
            &["--plaintext"]
        };
        let [exome, cnv] = [(); 2].map(|()| on_every_position(&mut state));
        let bulk = ["--profile", profile, "--bulk-load"];
        let single = ["--profile", profile];
        let store = Store::init(flags);
        load(&store, &exome, &PEOPLE, "srs-wes", &bulk);
        load(&store, &cnv, &PEOPLE, "sv-rd", &bulk);
        let first = Person {
            exome: true,
            cnv: Some((true, cnv.clone())),
        };
        let mut people: BTreeMap<&str, Person> = PEOPLE.map(|p| (p, first.clone())).into();
        let (mut done, mut last) = (Vec::new(), None);
        for _ in 0..7 {
            let name = PEOPLE[next(&mut state, 3)];
            let Some(mut person) = people.remove(name) else {
                continue;
            };
            let what = next(&mut state, 5);
            match what {
                0 if !people.is_empty() => {
                    let number = PEOPLE.iter().position(|p| *p == name).unwrap() + 1;
                    store.run("delete", &["--shred-subject", &number.to_string()]);
                    person = Person::default();
                }
                1 if person.exome && !people.is_empty() => {
                    let id = current(&store, name, "srs-wes");
                    store.run("delete", &["--callset-id", &id]);
                    person.exome = false;
                }
                2 if person.cnv.is_some() && !people.is_empty() => {
                    let id = current(&store, name, "sv-rd");
                    store.run("delete", &["--callset-id", &id]);
                    person.cnv = None;
                }
                3 if person.cnv.is_some() => {
                    let id = current(&store, name, "sv-rd");
                    store.run("callsets", &["--set-aside", &id]);
                    store.run("callsets", &["--use", &id]);
                }
                4 if person.cnv.is_some() => {
                    let text = vcf(&mut state, &[name]);
                    let args = [&single[..], &["--make-current"]].concat();
                    load(&store, &text, &[name], "sv-rd", &args);
                    person.cnv = Some((false, text));
                }
                _ => {}
            }
            done.push((what, name));
            if person.exome || person.cnv.is_some() {
                people.insert(name, person);
            }

            let fresh = Store::init(flags);
            let with = |has: &dyn Fn(&Person) -> bool| {
                let found = people.iter().filter(|(_, p)| has(p));
                found.map(|(name, _)| *name).collect::<Vec<_>>()
            };
            load(&fresh, &exome, &with(&|p| p.exome), "srs-wes", &bulk);
            let bulk_cnv = with(&|p| p.cnv.as_ref().is_some_and(|c| c.0));
            load(&fresh, &cnv, &bulk_cnv, "sv-rd", &bulk);
            for (name, person) in &people {
                if let Some((false, text)) = &person.cnv {
                    load(&fresh, text, &[*name], "sv-rd", &single);
                }
            }
            let context = format!("{profile} {flags:?} {done:?}");
            let (found, want) = (carried(&store), carried(&fresh));
            let differ: Vec<_> = found.iter().zip(&want).filter(|(f, w)| f != w).collect();
            assert!(differ.is_empty(), "{context}: {differ:#?}");
            assert_eq!(found.len(), want.len(), "{context}");
            last = Some((fresh, context));
        }
        let (fresh, context) = last.unwrap();
        assert_eq!(all_an(&store, &exome), all_an(&fresh, &exome), "{context}");
    }
}

/// Two callsets in one slot cannot change in one step, which must show before anything is written.
#[test]
fn a_label_of_an_exome_and_a_cnv_callset_is_refused_at_once() {
    let store = Store::init(&["--plaintext"]);
    for (modality, pos) in [("srs-wes", 100), ("sv-rd", 900)] {
        let of = ["--subject-id", "1", "--modality", modality];
        ingest(&store, &one_site_vcf("ann", pos), &of);
        let kept = [&of[..], &["--keep-current", "--label", "new"]].concat();
        ingest(&store, &one_site_vcf("ann", pos + 1), &kept);
    }
    let error = store.fail("callsets", &["--use-label", "new"]);
    assert!(error.contains("--use"), "{error}");
    assert!(error.contains("nothing was changed"), "{error}");
    let record = store.path("store/warptile_meta/pending_erasure.bin");
    assert!(!Path::new(&record).exists());
    for id in ["2", "4"] {
        store.run("callsets", &["--use", id]);
    }
}
