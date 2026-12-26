//! End-to-end tests of `warptile annotate --refresh`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::fs;

use common::{Store, one_site_vcf};

const TABLE: &str = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tCANONICAL\tX\tY\tNOTE\n\
                     chr1\t100\tA\tG\tG1\tHIGH\tYES\t3\t4\tone\n\
                     chr1\t100\tA\tG\tG2\tLOW\tYES\t1\t2\ttwo\n\
                     chr1\t100\tA\tG\tG3\tLOW\t.\t9\t9\tnever\n\
                     chr1\t200\tA\tG\tG1\tHIGH\tYES\t7\t8\tthree\n";
const OPTIONS: [&str; 6] = [
    "--fields",
    "X,Y",
    "--text-fields",
    "NOTE",
    "--transcripts-with",
    "CANONICAL",
];

/// A store with the allele at 100, annotated from `t.tsv` as `vep`, and then the one at 200.
fn store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let ingest = |name: &str, pos, id| {
        let vcf = store.write(&format!("{name}.vcf"), &one_site_vcf(name, pos));
        let args = ["--input", &vcf, "--callset-id", id, "--subject-id", id];
        store.run("ingest", &args);
    };
    ingest("A", 100, "1");
    let table = store.write("t.tsv", TABLE);
    let import = ["--name", "vep", "--input", &table];
    store.run("annotate", &[&import[..], &OPTIONS].concat());
    ingest("B", 200, "2");
    store
}

fn layer(store: &Store) -> String {
    store.path("store/warptile_meta/annotations/vep.wann")
}

/// Runs a command that a message has between backticks, in a shell.
fn run_quoted(message: &str) {
    let command = message.split('`').nth(1).unwrap();
    let command = command.replacen("warptile", env!("CARGO_BIN_EXE_warptile"), 1);
    let out = std::process::Command::new("sh")
        .args(["-c", &command])
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{command}: {error}");
}

#[test]
fn a_refresh_repeats_the_import_for_the_alleles_of_now() {
    let store = store();
    let inspect = || store.run("inspect", &[])["annotations"][0].clone();
    assert_eq!(inspect()["alleles_added_since"], 1);
    let fields = store.output("fields", &[]);
    let text = String::from_utf8(fields.stdout).unwrap();
    let text = text.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(
        text.contains("1 alleles were added to the store since"),
        "{text}"
    );

    run_quoted(&format!(
        "`{}`",
        inspect()["refresh_with"].as_str().unwrap()
    ));
    let now = inspect();
    assert_eq!(now["alleles_added_since"], 0);
    assert_eq!(now["origin"]["transcripts_with"], "CANONICAL");
    // The same as an import with all options into the store of now.
    let refreshed = fs::read(layer(&store)).unwrap();
    let import = ["--name", "vep", "--input", &store.path("t.tsv")];
    let status = store.run("annotate", &[&import[..], &OPTIONS].concat());
    assert_eq!(status["alleles_annotated"], 2);
    assert_eq!(fs::read(layer(&store)).unwrap(), refreshed);
}

#[test]
fn only_the_same_file_refreshes() {
    let store = store();
    let refresh = ["--name", "vep", "--refresh"];
    let before = fs::read(layer(&store)).unwrap();
    let given = |file: &str| {
        let path = store.path(file);
        [&refresh[..], &["--input"]]
            .concat()
            .into_iter()
            .map(str::to_owned)
            .chain([path])
            .collect::<Vec<String>>()
    };
    let fail = |args: &[String]| {
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let error = store.fail("annotate", &args);
        assert_eq!(fs::read(layer(&store)).unwrap(), before);
        error
    };
    let plain = refresh.map(str::to_owned);

    // Changed in place.
    store.write("t.tsv", &TABLE.replace("HIGH", "LOW"));
    let error = fail(&plain);
    assert!(error.contains("is not what annotation"), "{error}");
    let instead = "--fields X,Y --text-fields NOTE --transcripts-with CANONICAL`";
    assert!(error.contains(instead), "{error}");
    // Gone, and then found elsewhere under another name.
    fs::remove_file(store.path("t.tsv")).unwrap();
    let error = fail(&plain);
    assert!(error.contains("no longer at"), "{error}");
    assert!(error.contains("--refresh --input DIR/t.tsv`"), "{error}");
    store.write("other.tsv", "CHROM\tPOS\tREF\tALT\nchr1\t100\tA\tG\n");
    let error = fail(&given("other.tsv"));
    assert!(error.contains("is not what annotation"), "{error}");
    store.write("moved.tsv", TABLE);
    let args = given("moved.tsv");
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let status = store.run("annotate", &args);
    assert_eq!(status["alleles_annotated"], 2);
    assert_eq!(status["origin"]["files"][0]["file"], "moved.tsv");
    // That is where it is now.
    store.run("annotate", &refresh);

    let error = store.fail("annotate", &["--refresh", "--name", "vep", "--fields", "X"]);
    assert!(error.contains("cannot be used with"), "{error}");
    let error = store.fail("annotate", &["--refresh"]);
    assert!(error.contains("\"default\"; the store has: vep"), "{error}");
}

fn crc32(bytes: &[u8]) -> u32 {
    !bytes.iter().fold(!0, |crc, byte| {
        (0..8).fold(crc ^ u32::from(*byte), |crc, _| {
            (crc >> 1) ^ (0xEDB8_8320 * (crc & 1))
        })
    })
}

/// `fixtures/wann/version1.wann` was written from a file `a.tsv` with `--fields CADD` by a version that
/// kept the largest number of all genes, and no path.
#[test]
fn the_warning_about_an_old_layer_has_the_command_that_renews_it() {
    let store = store();
    fs::rename(layer(&store), layer(&store).replace("vep", "default")).unwrap();
    let old = include_bytes!("fixtures/wann/version1.wann");
    fs::write(layer(&store).replace("vep", "default"), old).unwrap();
    let stderr = |args: &[&str]| {
        let out = store.output("query", args).stderr;
        String::from_utf8(out).unwrap()
    };
    let out = store.path("q.tsv");
    // The annotation `default` is used without being named.
    let used = stderr(&["--where", "CADD >= 1", "--out", &out]);
    let command = "--name default --refresh --input DIR/a.tsv`";
    assert!(used.contains(command), "{used}");
    let unused = stderr(&["--where", "af >= 0", "--out", &out]);
    assert!(!unused.contains("--refresh"), "{unused}");
    let fields = store.output("fields", &[]);
    let fields = String::from_utf8(fields.stdout).unwrap();
    let fields = fields.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(fields.contains("--refresh --input DIR/a.tsv"), "{fields}");
    let error = store.fail("annotate", &["--refresh"]);
    assert!(
        error.contains("imported from a.tsv (SHA-256 dd3ade42"),
        "{error}"
    );
    assert!(error.contains("did not record where it is"), "{error}");

    // As if that file had been this one.
    let table = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tCADD\n\
                 chr1\t100\tA\tG\tG1\tHIGH\t31\nchr1\t100\tA\tG\tG2\tLOW\t2\n";
    let table = store.write("new.tsv", table);
    let import = ["--input", &table, "--name", "other", "--fields", "CADD"];
    let status = store.run("annotate", &import);
    let digest = status["origin"]["files"][0]["sha256"].as_str().unwrap();
    let mut layer_bytes = old.to_vec();
    let known = b"dd3ade42d504bf19d72ed966d582c065a4ce21d71070a44d9f08ef09284c55b9";
    let place = old.windows(64).position(|w| w == known).unwrap();
    layer_bytes[place..place + 64].copy_from_slice(digest.as_bytes());
    let len = u32::from_le_bytes(old[8..12].try_into().unwrap()) as usize;
    assert_eq!(crc32(&old[16..16 + len]).to_le_bytes(), old[12..16]);
    let checksum = crc32(&layer_bytes[16..16 + len]).to_le_bytes();
    layer_bytes[12..16].copy_from_slice(&checksum);
    fs::write(layer(&store).replace("vep", "default"), layer_bytes).unwrap();
    store.run("annotate", &["--refresh", "--input", &table]);
    let stderr = stderr(&["--where", "CADD < 3", "--out", &out]);
    assert!(!stderr.contains("older version"), "{stderr}");
    let text = fs::read_to_string(&out).unwrap();
    assert_eq!(text.lines().count(), 2, "{text}");
}
