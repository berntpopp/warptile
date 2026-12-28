//! Files with simulated families.

use std::fmt::Write as _;

/// `VCF` header lines up to, not including, `#CHROM`.
const HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
";

/// A cohort `VCF` with `samples`. `lines` are contig, position, `REF`, `ALT`, `FORMAT` and genotypes.
pub fn cohort(samples: &str, lines: &[String]) -> String {
    let mut out = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT ".to_owned();
    writeln!(out, "{samples}").unwrap();
    for line in lines {
        let mut fields = line.splitn(5, ' ');
        let mut next = || fields.next().unwrap();
        let (contig, pos, ref_bases, alt) = (next(), next(), next(), next());
        writeln!(
            out,
            "{contig} {pos} . {ref_bases} {alt} . PASS . {}",
            next()
        )
        .unwrap();
    }
    format!("{HEADER}{}", out.replace(' ', "\t"))
}

/// The table for `ingest --samples` of `people`, which are `NAME:SEX` with spaces between them.
pub fn sexes(people: &str) -> String {
    let mut out = "sample\tsubject_id\tsex\n".to_owned();
    for (person, id) in people.split_whitespace().zip(1..) {
        let (name, sex) = person.split_once(':').unwrap();
        writeln!(out, "{name}\t{id}\t{sex}").unwrap();
    }
    out
}

/// Numbers that are the same in every run (`xorshift`).
pub struct Random(u64);

impl Random {
    pub const fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1)
    }

    /// A number below `end`.
    pub fn below(&mut self, end: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        usize::try_from((self.0 >> 11) % u64::try_from(end).unwrap()).unwrap()
    }

    /// Whether something with this probability happens.
    pub fn happens(&mut self, probability: f64) -> bool {
        #[allow(clippy::cast_precision_loss)]
        let drawn = self.below(1 << 30) as f64 / f64::from(1 << 30);
        drawn < probability
    }
}
