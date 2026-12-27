//! Random expressions on random alleles, against the evaluator of [`super::naive`].

use super::super::parser::parse;
use super::super::syntax::Expr;
use super::naive::{Call, Naive, Row};
use super::*;

/// `SplitMix64`, so that every run has the same cases.
pub(super) struct Random(u64);

impl Random {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    pub fn pick<'a, T>(&mut self, all: &'a [T]) -> &'a T {
        &all[self.below(all.len())]
    }

    fn chance(&mut self, percent: usize) -> bool {
        self.below(100) < percent
    }
}

const OPS: [&str; 6] = ["==", "!=", "<", "<=", ">", ">="];
/// Fields with numbers that are among their values.
const NUMBERS: [(&str, &[&str]); 10] = [
    ("pos", &["99", "100", "150.5", "300", "-1", "1e2", "505"]),
    ("ac", &["0", "1", "2"]),
    ("an", &["0", "10"]),
    ("af", &["0", "0.1", "0.2", "1e-1"]),
    ("carriers", &["0", "1"]),
    ("hets", &["1", "2"]),
    ("homs", &["0", "1"]),
    ("hwe", &["0.05", "0.5"]),
    ("CADD_PHRED", &["20", "25", "25.1"]),
    ("gnomADe_AF", &["0.1", "0.001", "1e-3", "0"]),
];
const TEXTS: [(&str, &[&str]); 8] = [
    ("chrom", &["1", "chr1", "2", "chrX", "M", "chrMT"]),
    ("ref", &["A", "AC", "CAT"]),
    ("alt", &["A", "G", "\"<DEL>\"", "'*'"]),
    ("type", &["snv", "mnv", "ins", "del", "complex", "symbolic"]),
    ("gene", &["PKD1", "PKD2", "HNF1B", "\"PKD1\""]),
    ("gene_id", &["ENSG01", "ENSG04"]),
    (
        "effect",
        &["stop_gained", "missense_variant", "splice_region_variant"],
    ),
    (
        "CLIN_SIG",
        &["Pathogenic", "Benign", "\"Likely pathogenic\""],
    ),
];
const RANKS: [(&str, &[&str]); 2] = [
    ("impact", &["MODIFIER", "LOW", "MODERATE", "HIGH"]),
    ("lof", &["LC", "HC"]),
];
const GROUPS: [&str; 9] = [
    "everyone",
    "cases",
    "controls",
    "family",
    "\"P1\"",
    "\"P 4\"",
    "batch == 3",
    "batch not in (3, x)",
    "35 < age <= 60",
];

fn list(random: &mut Random, values: &[&str]) -> String {
    let n = 1 + random.below(3);
    let values: Vec<_> = (0..n).map(|_| *random.pick(values)).collect();
    format!("({})", values.join(", "))
}

fn chain(random: &mut Random, field: &str, values: &[&str]) -> String {
    let ops = random.pick(&[["<", "<="], [">", ">="]]);
    let (first, second) = (random.pick(ops), random.pick(ops));
    let (low, high) = (random.pick(values), random.pick(values));
    format!("{low} {first} {field} {second} {high}")
}

/// Joins parts from `leaf` with random parentheses.
fn joined(random: &mut Random, depth: usize, leaf: &dyn Fn(&mut Random) -> String) -> String {
    if depth == 0 || random.chance(25) {
        return leaf(random);
    }
    let part = |random: &mut Random| {
        let text = joined(random, depth - 1, leaf);
        if random.chance(60) {
            format!("({text})")
        } else {
            text
        }
    };
    match random.below(5) {
        0 => format!("not ({})", joined(random, depth - 1, leaf)),
        1 | 2 => format!("{} and {}", part(random), part(random)),
        3 => format!("{} or {}", part(random), part(random)),
        _ => format!("{} or {} and {}", part(random), part(random), part(random)),
    }
}

/// A condition on genotypes that is exact for all samples.
fn genotype(random: &mut Random, deep: bool) -> String {
    const CLASSES: [&str; 6] = ["carrier", "het", "hom", "noncarrier", "called", "nocall"];
    const DETAILS: [&str; 6] = [
        "gq >= 20",
        "gq < 50",
        "10 <= gq < 30",
        "pass",
        "missing(gq)",
        "hom",
    ];
    const DEPTHS: [&str; 4] = [
        "depth >= 10",
        "depth >= 20",
        "depth >= 30",
        "missing(depth)",
    ];
    joined(random, 2, &|random| match random.below(5) {
        0 => {
            let class = *random.pick(&["carrier", "het", "hom"]);
            let detail = joined(random, 2, &|random| (*random.pick(&DETAILS)).to_owned());
            format!("({class} and ({detail}))")
        }
        1 if deep => (*random.pick(&DEPTHS)).to_owned(),
        2 => "good".to_owned(),
        _ => (*random.pick(&CLASSES)).to_owned(),
    })
}

fn samples(random: &mut Random) -> String {
    let group = *random.pick(&GROUPS);
    // The other groups lack samples with coverage or of each technology.
    let whole = matches!(
        group,
        "everyone" | "cases" | "family" | "\"P1\"" | "batch == 3"
    );
    let genotype = genotype(random, whole);
    match random.below(3) {
        0 if whole => format!("({group}, {genotype}, srs-wgs)"),
        _ => format!("({group}, {genotype})"),
    }
}

fn condition(random: &mut Random) -> String {
    let (number, numbers) = *random.pick(&NUMBERS);
    let (text, texts) = *random.pick(&TEXTS);
    let (rank, ranks) = *random.pick(&RANKS);
    let not = if random.chance(30) { "not " } else { "" };
    match random.below(19) {
        0..=2 => format!("{number} {} {}", random.pick(&OPS), random.pick(numbers)),
        3 => chain(random, number, numbers),
        4 => format!("{number} {not}in {}", list(random, numbers)),
        5 | 6 => format!("{text} {} {}", random.pick(&OPS[..2]), random.pick(texts)),
        7 => format!("{text} {not}in {}", list(random, texts)),
        8 => format!("{rank} {} {}", random.pick(&OPS), random.pick(ranks)),
        9 if random.chance(50) => chain(random, rank, ranks),
        9 => format!("{rank} {not}in {}", list(random, ranks)),
        10 => format!(
            "missing({})",
            random.pick(&[number, text, rank, "`odd field`"])
        ),
        11 => format!("rare({number}, {})", random.pick(numbers)),
        12 => (*random.pick(&[
            "in_bed(exome_v8)",
            "in_bed(exome_v8, 20)",
            "in_bed(@panel.bed)",
            "gene in @genes.txt",
            "pos in @numbers.txt",
            "rare_enough",
            "damaging",
        ]))
        .to_owned(),
        13 => {
            let limit = random.pick(&["0", "0.25", "0.5", "1"]);
            let op = random.pick(&OPS);
            format!("frac{} {op} {limit}", samples(random))
        }
        14 => format!(
            "count{} {} {}",
            samples(random),
            random.pick(&OPS),
            random.below(4)
        ),
        15 | 16 => format!(
            "{}{}",
            random.pick(&["any", "all", "none"]),
            samples(random)
        ),
        _ => group_number(random),
    }
}

fn group_number(random: &mut Random) -> String {
    let group = random.pick(&["everyone", "cases", "family", "\"P1\"", "batch == 3"]);
    let technology = random.pick(&["", ", srs-wgs"]);
    let (name, limits) = random.pick(&[
        ("ac", ["0", "1", "3"]),
        ("an", ["0", "4", "7"]),
        ("af", ["0", "0.25", "0.4"]),
        ("hwe", ["0.1", "0.3", "0.5"]),
        ("callrate", ["0.5", "0.8", "1"]),
    ]);
    let (op, limit) = (random.pick(&OPS), random.pick(limits));
    format!("{name}({group}{technology}) {op} {limit}")
}

fn genotype_of(random: &mut Random) -> Genotype {
    let gq = random.pick(&[
        None,
        Some(0),
        Some(10),
        Some(19),
        Some(20),
        Some(30),
        Some(99),
    ]);
    let (gq, pass) = (*gq, random.chance(70));
    match random.below(8) {
        0 | 1 => Genotype::Het { gq, pass },
        2 => Genotype::Hom { gq, pass },
        3 => Genotype::NoCall,
        4 => Genotype::NoCopy,
        _ => Genotype::NonCarrier,
    }
}

fn row(random: &mut Random) -> Row {
    let calls = PEOPLE.iter().map(|person| {
        let single = person.technologies.iter();
        Call {
            single: single.map(|t| (*t, genotype_of(random))).collect(),
            resolved: genotype_of(random),
            depth: person.has_depth.then(|| *random.pick(&[0, 10, 20, 30])),
        }
    });
    let calls = calls.collect();
    let an = u64::from(random.chance(80)) * 10;
    let number = |random: &mut Random, all: &[&str]| random.pick(all).parse::<f32>().unwrap();
    let gene_effect = (random.below(5) as u32, random.below(5) as u32);
    let texts = random.below(3);
    let site = Site {
        needs: Needs::default(),
        chrom: (*random.pick(&["chr1", "1", "2", "chrX", "chrY", "chrM", "MT"])).to_owned(),
        pos: *random.pick(&[
            0, 1, 79, 98, 99, 100, 101, 150, 210, 211, 230, 299, 300, 505,
        ]),
        reference: (*random.pick(&["A", "AC", "CAT"])).to_owned(),
        alternate: (*random.pick(&["A", "G", "GT", "<DEL>", "*"])).to_owned(),
        counts: StoredCounts {
            ac: random.below(3) as u64,
            an,
            carriers: random.below(3) as u64,
        },
        hets_and_homs: (random.below(3) as u64, random.below(2) as u64),
        hwe: *random.pick(&[f64::NAN, 0.05, 0.5, 1.0]),
        bounds: None,
        numbers: vec![
            number(random, &["nan", "20", "25", "25.1", "30"]),
            number(random, &["nan", "0", "0.001", "0.1", "0.5"]),
            f32::NAN,
        ],
        text: (0..texts).map(|_| random.below(3) as u32).collect(),
    };
    Row {
        site,
        gene_effect: random.chance(85).then_some(gene_effect),
        calls,
    }
}

/// Counts as a command would, from one genotype at a time.
fn counts(filter: &Filter, row: &Row) -> Vec<SampleCount> {
    let count = |test: &SampleTest| {
        let mut count = SampleCount::default();
        for index in members(&test.group) {
            let call = &row.calls[index];
            let genotype = call.genotype(test.technology.as_deref());
            let levels = test.condition.levels();
            let reached = |depth: u32| levels.iter().filter(|level| depth >= **level).count();
            let depth = call.depth.map(reached);
            let holds = test.condition.holds(genotype, depth);
            count.holds += u32::from(holds);
            count.with_locus += u32::from(genotype != Genotype::NoCopy);
            let copies = match genotype {
                Genotype::NonCarrier | Genotype::FewReads { .. } => 0,
                Genotype::Het { .. } => 1,
                Genotype::Hom { .. } => 2,
                Genotype::NoCall | Genotype::NoCopy => continue,
            };
            count.alleles.ac += copies;
            count.alleles.an += 2;
            count.alleles.hwe[copies as usize] += 1;
        }
        count
    };
    filter.sample_tests().iter().map(count).collect()
}

fn check(store: &Store, expr: &Expr, filters: &[Filter; 2], row: &mut Row) -> Outcomes {
    let [filter, again] = filters;
    row.site.needs = filter.needs();
    let counts = counts(filter, row);
    let staged = filter.evaluate(&row.site, row.gene_effect, None);
    let full = filter.evaluate(&row.site, row.gene_effect, Some(&counts));
    let context = || format!("{expr}\n{:?} {:?} {counts:?}", row.site, row.gene_effect);
    assert!(full.is_decided() && staged.contains(full), "{}", context());

    let reparsed = again.evaluate(&row.site, row.gene_effect, Some(&counts));
    assert_eq!(reparsed, full, "{}", context());

    let naive = Naive { store, row }.site(expr);
    let naive = naive.map_or(Outcomes::UNKNOWN, Outcomes::of);
    assert_eq!(full, naive, "{}", context());

    // Nor can it be unknown elsewhere, as commands report how often it is.
    if full != Outcomes::FALSE {
        let site = &row.site;
        let (pos, length) = (u64::from(site.pos), site.reference.len() as u64);
        if let Some(regions) = filter.regions() {
            let kept = regions
                .iter()
                .any(|r| r.admits(&site.chrom, pos, pos, length));
            assert!(kept, "{}\n{regions:?}", context());
        }
    }
    full
}

#[test]
fn random_expressions_agree_with_the_naive_evaluator() {
    let store = Store::new();
    let mut random = Random::new(20_261_226);
    let mut seen = [0_usize; 3];
    let (mut pruned, mut staged) = (0, 0);
    for _ in 0..4000 {
        let text = joined(&mut random, 4, &condition);
        let filter = store.compile(&text).unwrap_or_else(|err| panic!("{err}"));
        let expr = parse(&text).unwrap();
        let printed = expr.to_string();
        assert_eq!(parse(&printed).unwrap().to_string(), printed);
        let again = store
            .compile(&printed)
            .unwrap_or_else(|err| panic!("{err}"));
        assert_eq!(again.sample_tests(), filter.sample_tests());
        pruned += usize::from(filter.regions().is_some());
        let filters = [filter, again];
        for _ in 0..25 {
            let mut row = row(&mut random);
            let full = check(&store, &expr, &filters, &mut row);
            let all = [Outcomes::TRUE, Outcomes::FALSE, Outcomes::UNKNOWN];
            seen[all.iter().position(|o| *o == full).unwrap()] += 1;
            let early = filters[0].evaluate(&row.site, row.gene_effect, None);
            staged += usize::from(!filters[0].sample_tests().is_empty() && early.is_decided());
        }
    }
    // The cases are worth something only if all of this occurs often.
    assert!(seen.iter().all(|n| *n > 5000), "{seen:?}");
    assert!(pruned > 150 && staged > 5000, "{pruned} {staged}");
}
