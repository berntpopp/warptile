//! Runs the `warptile` binary against a temporary store.
#![allow(dead_code)]

use std::fs;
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

pub struct Store {
    dir: TempDir,
    flags: Vec<String>,
}

impl Store {
    /// Creates `<tmp>/store`; `flags` are repeated on every command.
    pub fn init(flags: &[&str]) -> Self {
        let store = Self {
            dir: tempfile::tempdir().unwrap(),
            flags: flags.iter().map(|&f| f.to_owned()).collect(),
        };
        store.run("init", &[]);
        store
    }

    pub fn path(&self, name: &str) -> String {
        self.dir.path().join(name).to_str().unwrap().to_owned()
    }

    pub fn write(&self, name: &str, text: &str) -> String {
        let path = self.path(name);
        fs::write(&path, text).unwrap();
        path
    }

    pub fn output(&self, command: &str, args: &[&str]) -> Output {
        let store = self.path("store");
        let mut all = vec![command, "--store", &store];
        all.extend(self.flags.iter().map(String::as_str));
        all.extend_from_slice(args);
        warptile(&all)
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
