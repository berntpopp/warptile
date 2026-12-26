//! Truth for single alleles.

use super::super::allele_type;
use super::*;

const PKD1_HIGH: Option<(u32, u32)> = Some((0, 0));

fn truth(text: &str, site: &Site, gene_effect: Option<(u32, u32)>) -> Outcomes {
    compile(text).evaluate(site, gene_effect, None)
}

/// Checks expressions against `t`, `f` or `u`.
fn check(site: &Site, gene_effect: Option<(u32, u32)>, cases: &[(&str, char)]) {
    for (text, expected) in cases {
        let expected = match expected {
            't' => Outcomes::TRUE,
            'f' => Outcomes::FALSE,
            _ => Outcomes::UNKNOWN,
        };
        assert_eq!(truth(text, site, gene_effect), expected, "{text}");
    }
}

#[test]
fn a_p_value_equals_the_limit_it_differs_from_by_rounding() {
    // The sum for 9 homozygous, 3 heterozygous and 1 other homozygous sample, which is 1/5.
    let mut site = Site::new();
    site.hwe = 0.199_999_999_999_999_98;
    let cases = [
        ("hwe < 0.2", 'f'),
        ("hwe == 0.2", 't'),
        ("hwe < 0.200001", 't'),
    ];
    check(&site, None, &cases);
}

#[test]
fn sets_of_outcomes_follow_kleene() {
    let values = [Outcomes::FALSE, Outcomes::UNKNOWN, Outcomes::TRUE];
    // In this order, `and` is the smaller and `or` the larger, and `not` turns the order around.
    for (i, a) in values.iter().enumerate() {
        assert_eq!(a.not(), values[2 - i]);
        for (j, b) in values.iter().enumerate() {
            assert_eq!(a.and(*b), values[i.min(j)]);
            assert_eq!(a.or(*b), values[i.max(j)]);
        }
    }
    // A set has the results of all its members and no others.
    let set = |bits: usize| {
        let chosen = (0..3).filter(move |i| bits & (1 << i) != 0);
        chosen.map(|i| values[i]).collect::<Vec<_>>()
    };
    let every = [
        Outcomes::TRUE,
        Outcomes::FALSE,
        Outcomes::UNKNOWN,
        Outcomes::TRUE_OR_FALSE,
        Outcomes::ANY,
        Outcomes::TRUE.not().and(Outcomes::ANY),
        Outcomes::TRUE.and(Outcomes::ANY),
        Outcomes::UNKNOWN.and(Outcomes::ANY),
        Outcomes::UNKNOWN.or(Outcomes::ANY),
    ];
    let bits = |o: Outcomes| {
        (0..3)
            .filter(|i| o.contains(values[*i]))
            .map(|i| 1 << i)
            .sum()
    };
    for a in every {
        assert_eq!(a.is_decided(), set(bits(a)).len() == 1);
        for b in every {
            for results in [Outcomes::and, Outcomes::or] {
                let found = results(a, b);
                let pairs = set(bits(a))
                    .into_iter()
                    .flat_map(|x| set(bits(b)).into_iter().map(move |y| results(x, y)));
                let expected: std::collections::BTreeSet<usize> = pairs.map(bits).collect();
                assert_eq!(bits(found), expected.iter().sum::<usize>());
            }
        }
    }
}

#[test]
fn fields_of_the_site() {
    let site = Site::new();
    check(
        &site,
        None,
        &[
            ("chrom == 1 and chrom == chr1 and chrom in (2, 1)", 't'),
            ("chrom != 1", 'f'),
            ("chrom == 2", 'f'),
            (
                "pos == 100 and 100 <= pos < 101 and pos in @numbers.txt",
                't',
            ),
            ("ref == A and alt == G and alt not in (A, C)", 't'),
            ("ref == a", 'f'),
            ("type == snv and type in (snv, ins) and type != del", 't'),
            ("ac == 1 and an == 10 and af == 0.1 and af <= 0.1", 't'),
            (
                "carriers == 1 and hets == 1 and homs == 0 and hwe > 0.4",
                't',
            ),
            (
                "missing(af) or missing(chrom) or missing(pos) or missing(hwe)",
                'f',
            ),
            ("0.2 > af > 0.1", 'f'),
        ],
    );
    let mut empty = site;
    empty.counts = StoredCounts::default();
    empty.hwe = f64::NAN;
    let cases = [
        ("af < 1", 'u'),
        ("not af < 1", 'u'),
        ("af != 1", 'u'),
        (
            "missing(af) and missing(hwe) and rare(af, 0.1) and ac == 0",
            't',
        ),
        ("hwe in (1, 2)", 'u'),
    ];
    check(&empty, None, &cases);
}

#[test]
fn fields_of_genes_and_effects() {
    let site = Site::new();
    let cases = [
        (
            "gene == PKD1 and gene_id == ENSG01 and gene in (PKD1, PKD2)",
            't',
        ),
        ("gene != PKD1 or gene not in @genes.txt", 'f'),
        ("gene in @\"my genes.txt\"", 'f'),
        (
            "impact == HIGH and impact >= MODERATE and MODIFIER < impact <= HIGH",
            't',
        ),
        ("impact < HIGH or impact in (LOW, MODERATE)", 'f'),
        ("lof == HC and lof > LC and lof in (LC, HC)", 't'),
        ("effect == stop_gained and effect != intron_variant", 't'),
        (
            "missing(gene) or missing(impact) or missing(lof) or missing(effect)",
            'f',
        ),
        ("damaging", 't'),
    ];
    check(&site, PKD1_HIGH, &cases);
    let cases = [
        ("gene == PKD1", 'u'),
        ("gene not in (PKD1)", 'u'),
        (
            "gene_id == ENSG01 or impact < HIGH or lof == HC or effect != stop_gained",
            'u',
        ),
        (
            "missing(gene) and missing(impact) and missing(lof) and missing(effect)",
            't',
        ),
    ];
    check(&site, None, &cases);
    // The gene has no symbol, and the effect says nothing.
    check(
        &site,
        Some((3, 3)),
        &cases.map(|(text, truth)| {
            (
                if text.starts_with("gene_id") {
                    "gene == PKD1"
                } else {
                    text
                },
                truth,
            )
        }),
    );
    check(
        &site,
        Some((3, 3)),
        &[("gene_id == ENSG04 and not missing(gene_id)", 't')],
    );
    let cases = [
        (
            "effect == missense_variant and effect in (splice_region_variant, stop_gained)",
            't',
        ),
        ("effect != missense_variant", 'f'),
        ("lof == HC", 'u'),
    ];
    check(&site, Some((1, 1)), &cases);
}

#[test]
fn fields_of_the_annotation() {
    let mut site = Site::new();
    // The stored 0.1 is not the 0.1 of `f64`.
    let cases = [
        (
            "gnomADe_AF == 0.1 and gnomADe_AF <= 0.1 and gnomADe_AF in (0.1, 7)",
            't',
        ),
        (
            "gnomADe_AF > 0.1 or gnomADe_AF < 0.1 or 0.1 < gnomADe_AF < 1",
            'f',
        ),
        ("CADD_PHRED >= 25", 't'),
        ("`odd field` > 1", 'u'),
        ("rare(`odd field`, 0.1) and missing(`odd field`)", 't'),
        ("rare(gnomADe_AF, 0.1)", 'f'),
        (
            "CLIN_SIG == Pathogenic and CLIN_SIG != \"Likely pathogenic\"",
            't',
        ),
    ];
    check(&site, None, &cases);
    site.text = vec![1, 2];
    check(
        &site,
        None,
        &[
            ("CLIN_SIG in (Pathogenic, Benign)", 't'),
            ("CLIN_SIG != Benign", 'f'),
        ],
    );
    // Values of a field without a list cannot be checked beforehand.
    assert_eq!(truth("HGVSp == p.Arg3Ter", &site, None), Outcomes::TRUE);
    assert_eq!(truth("HGVSp == p.Arg4Ter", &site, None), Outcomes::FALSE);
    site.text.clear();
    let cases = [("CLIN_SIG != Benign", 'u'), ("missing(CLIN_SIG)", 't')];
    check(&site, None, &cases);
}

#[test]
fn types_do_not_depend_on_shared_bases() {
    for (reference, alternate, expected) in [
        ("A", "G", "snv"),
        ("CAT", "CGT", "snv"),
        ("AC", "GT", "mnv"),
        ("A", "AT", "ins"),
        ("CAA", "CAAA", "ins"),
        ("AT", "A", "del"),
        ("CAA", "CA", "del"),
        ("AC", "GTT", "complex"),
        ("A", "a", "complex"),
        ("A", "<DEL>", "symbolic"),
        ("A", "*", "symbolic"),
        ("A", "A[chr2:5[", "symbolic"),
    ] {
        assert_eq!(
            allele_type(reference.as_bytes(), alternate.as_bytes()),
            expected,
            "{reference}>{alternate}"
        );
    }
}

#[test]
fn regions_hold_any_base_of_the_reference() {
    let mut site = Site::new();
    let mut at = |chrom: &str, pos: u32, reference: &str, text: &str| {
        (site.chrom, site.pos) = (chrom.to_owned(), pos);
        reference.clone_into(&mut site.reference);
        truth(text, &site, None).is_true()
    };
    assert!(!at("1", 99, "A", "in_bed(exome_v8)"));
    assert!(at("1", 99, "AC", "in_bed(exome_v8)"));
    assert!(at("chr1", 100, "A", "in_bed(exome_v8)"));
    assert!(at("chr1", 210, "A", "in_bed(exome_v8)"));
    assert!(!at("chr1", 211, "A", "in_bed(exome_v8)"));
    assert!(at("chr1", 230, "A", "in_bed(exome_v8, 20)"));
    assert!(!at("chr1", 231, "A", "in_bed(exome_v8, 20)"));
    assert!(at("chr1", 80, "A", "in_bed(exome_v8, 20)"));
    assert!(at("chr2", 501, "A", "in_bed(exome_v8)"));
    assert!(!at("3", 501, "A", "in_bed(exome_v8)"));
    assert!(at("X", 10, "A", "in_bed(@panel.bed)"));
    for name in ["M", "MT", "chrM", "chrMT"] {
        assert!(at(name, 99, "A", "in_bed(@panel.bed)"));
        for text in [
            "chrom == M",
            "chrom in (chrMT)",
            "chrom == MT and chrom == chrM",
        ] {
            assert!(at(name, 1, "A", text), "{name} {text}");
        }
    }
    assert!(!at("X", 21, "A", "in_bed(@panel.bed)"));
}

#[test]
fn regions_and_genes_to_read() {
    let regions = |text: &str| compile(text).regions();
    let region = |chrom: Option<&str>, first, last, reaches| Region {
        chrom: chrom.map(str::to_owned),
        first,
        last,
        reaches,
    };
    let only = |chrom, first, last| Some(vec![region(Some(chrom), first, last, 0)]);
    assert_eq!(
        regions("chrom == chr1 and 100 <= pos <= 200"),
        only("1", 100, 200)
    );
    assert_eq!(
        regions("not (chrom != 1 or pos < 5 or pos > 9.5)"),
        only("1", 5, 9)
    );
    assert_eq!(regions("chrom == 1 and pos in (5)"), only("1", 5, 5));
    assert_eq!(regions("chrom == 1 and af < 0.1"), only("1", 0, u64::MAX));
    assert_eq!(regions("chrom == 1 and pos < 5 and pos > 7"), Some(vec![]));
    assert_eq!(regions("pos < 0 or pos == 1.5"), Some(vec![]));
    for text in [
        "af < 0.1",
        "chrom != 1",
        "chrom == 1 or af < 1",
        "not in_bed(exome_v8)",
        "pos > -1",
    ] {
        assert_eq!(regions(text), None, "{text}");
    }
    let expected = vec![
        region(Some("1"), 0, 210, 100),
        region(Some("2"), 0, 600, 501),
    ];
    assert_eq!(regions("in_bed(exome_v8)"), Some(expected));
    let long = region(Some("1"), 0, 210, 100);
    assert!(long.admits("chr1", 95, 95, 6) && !long.admits("chr1", 95, 95, 5));
    assert!(!long.admits("chr1", 211, 400, 9) && !long.admits("2", 100, 100, 1));

    assert_eq!(regions("chrom == chrM"), only("MT", 0, u64::MAX));
    let mitochondrial = region(Some("MT"), 0, 9, 0);
    assert!(
        ["M", "MT", "chrM", "chrMT"]
            .iter()
            .all(|name| mitochondrial.admits(name, 1, 1, 1))
    );
}

#[test]
fn needs_name_what_has_to_be_read() {
    let none = Needs::default();
    assert_eq!(compile("pos > 5 and type == snv").needs(), none);
    let needs = compile("hwe < 1 and af < 0.1").needs();
    assert!(needs.hwe && needs.counts && !needs.annotation && !needs.genotypes);
    for text in [
        "gene == PKD1",
        "missing(lof)",
        "CADD_PHRED > 1",
        "missing(CLIN_SIG)",
    ] {
        let needs = compile(text).needs();
        assert_eq!(
            needs,
            Needs {
                annotation: true,
                ..none
            },
            "{text}"
        );
    }
    let needs = |text: &str| {
        let needs = compile(&format!("any(everyone, {text})")).needs();
        assert!(needs.genotypes);
        (needs.gq, needs.pass, needs.depth)
    };
    assert_eq!(needs("carrier"), (false, false, false));
    assert_eq!(needs("carrier and gq >= 20"), (true, false, false));
    assert_eq!(needs("carrier and pass"), (false, true, false));
    assert_eq!(needs("good and depth >= 10"), (true, true, true));
    // Only what matters counts.
    assert_eq!(
        needs("carrier and (pass or not pass)"),
        (false, false, false)
    );
}
