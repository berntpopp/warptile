//! Runs the `warptile` binary against a temporary store.
#![allow(dead_code)]

pub mod callers;
pub mod people;
pub mod samples;
pub mod trios;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use serde_json::Value;
use tempfile::TempDir;

/// `VCF` header lines up to, not including, `#CHROM`.
pub const HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
";

/// One-sample `VCF` with a single heterozygous `chr1` site.
pub fn one_site_vcf(sample: &str, pos: u32) -> String {
    format!(
        "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\nchr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n"
    )
}

pub fn warptile(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(args)
        .output()
        .unwrap()
}

fn copy_dir(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        let target = to.join(entry.file_name());
        if entry.file_type().unwrap().is_dir() {
            copy_dir(&entry.path(), &target);
        } else {
            fs::copy(entry.path(), target).unwrap();
        }
    }
}

/// Every file below `dir` with its content, by relative path.
pub fn files_below(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut out = BTreeMap::new();
    let mut dirs = vec![dir.to_owned()];
    while let Some(next) = dirs.pop() {
        for entry in fs::read_dir(next).into_iter().flatten() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else {
                let name = path.strip_prefix(dir).unwrap().to_str().unwrap();
                out.insert(name.to_owned(), fs::read(&path).unwrap());
            }
        }
    }
    out
}

/// Like [`files_below`], with the text of the sample table instead of its compressed files.
pub fn contents_below(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut files = files_below(dir);
    for bytes in files.values_mut() {
        if bytes.starts_with(b"WSMP") {
            *bytes = samples::plain(bytes);
        }
    }
    files
}

pub struct Store {
    dir: TempDir,
    flags: Vec<String>,
    /// Further environment variables of every command.
    environment: Vec<(&'static str, &'static str)>,
}

impl Store {
    /// Creates `<tmp>/store`; `flags` are repeated on every command.
    pub fn init(flags: &[&str]) -> Self {
        let store = Self {
            dir: tempfile::tempdir().unwrap(),
            flags: flags.iter().map(|&f| f.to_owned()).collect(),
            environment: Vec::new(),
        };
        store.run("init", &[]);
        store
    }

    /// From now on, imports divide tiles of any size into parts.
    pub fn with_small_parts(mut self) -> Self {
        self.environment.push(("WARPTILE_TEST_PART_BYTES", "0"));
        self
    }

    /// From now on, every tile gets an object of its own, so that a cleanup removes those that are
    /// outdated.
    pub fn with_object_per_tile(mut self) -> Self {
        self.environment.push(("WARPTILE_TEST_PACK_BYTES", "1"));
        self
    }

    pub fn path(&self, name: &str) -> String {
        self.dir.path().join(name).to_str().unwrap().to_owned()
    }

    pub fn write(&self, name: &str, text: &str) -> String {
        let path = self.path(name);
        fs::write(&path, text).unwrap();
        path
    }

    pub fn command(&self, command: &str, args: &[&str]) -> Command {
        let mut out = Command::new(env!("CARGO_BIN_EXE_warptile"));
        out.args([command, "--store", &self.path("store")]);
        out.args(&self.flags).args(args);
        out.envs(self.environment.iter().copied());
        out
    }

    pub fn output(&self, command: &str, args: &[&str]) -> Output {
        self.command(command, args).output().unwrap()
    }

    /// Runs a command that aborts at the `point`-th crash point. Returns `false` if it finished
    /// before.
    pub fn crash(&self, command: &str, args: &[&str], point: u64) -> bool {
        let out = self
            .command(command, args)
            .env("WARPTILE_TEST_CRASH_AT", point.to_string())
            .output()
            .unwrap();
        assert!(
            out.status.success() || out.status.code().is_none(),
            "{command} at point {point}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        !out.status.success()
    }

    /// A copy of the store in a directory of its own.
    pub fn duplicate(&self) -> Self {
        let copy = Self {
            dir: tempfile::tempdir().unwrap(),
            flags: self.flags.clone(),
            environment: self.environment.clone(),
        };
        copy_dir(self.dir.path(), copy.dir.path());
        copy
    }

    pub fn run(&self, command: &str, args: &[&str]) -> Value {
        let out = self.output(command, args);
        assert!(
            out.status.success(),
            "{command} {args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        serde_json::from_slice(&out.stdout).unwrap()
    }

    /// Runs a command that must fail and returns its standard error.
    pub fn fail(&self, command: &str, args: &[&str]) -> String {
        let out = self.output(command, args);
        assert!(!out.status.success(), "{command} {args:?} must fail");
        String::from_utf8(out.stderr).unwrap()
    }
}
