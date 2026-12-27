//! What is refused, and how the error helps.

use super::*;

/// Checks the marked text (`^` stands for the end), and a part of the message with its help.
fn refuse(cases: &[(&str, &str, &str)]) {
    for (text, place, part) in cases {
        let err = error(text);
        let at = if *place == "^" {
            text.len()
        } else {
            text.find(place).unwrap()
        };
        assert!(err.to_string().contains(part), "{text}\n{err}");
        assert_eq!(err.position(), at, "{text}\n{err}");
    }
}

#[test]
fn an_error_shows_the_place() {
    let shown = error("ac > 1 and\n\tafs < 0.01 and\n ac > 2").to_string();
    let expected = "filter: unknown field or definition \"afs\"\n   afs < 0.01 and\n   ^\n  \
                    did you mean \"af\"?";
    assert_eq!(shown, expected);
    let long = format!(
        "{}afs < 1{}",
        "ac > 1 and ".repeat(30),
        " and ac > 1".repeat(30)
    );
    let shown = error(&long).to_string();
    let lines: Vec<&str> = shown.lines().collect();
    let column = lines[2].find('^').unwrap();
    assert!(lines[1][column..].starts_with("afs < 1") && lines[1].len() < 140);
    let core: warptile_core::CoreError = error("é == 1").into();
    assert!(core.to_string().contains('^'));
}

#[test]
fn syntax_errors() {
    refuse(&[
        ("", "^", "expected a condition, but found the end"),
        ("# nothing", "^", "expected a condition"),
        ("af < 1 && ac > 1", "&&", "write \"and\""),
        ("af < 1 || ac > 1", "||", "write \"or\""),
        ("af < 1 & ac > 1", "&", "write \"and\""),
        ("af < 1 | ac > 1", "|", "write \"or\""),
        ("!(af < 1)", "!", "write \"not\""),
        ("af = 1", "=", "write \"==\""),
        ("af => 1", "=>", "write \">=\""),
        ("af < 1 AND ac > 1", "AND", "lower case: \"and\""),
        ("af < 1 ac > 1", "ac", "expected \"and\", \"or\" or the end"),
        ("af < 1)", ")", "or the end"),
        ("(af < 1", "^", "or \")\""),
        ("af <", "^", "expected a value"),
        ("af ~ 1", "~", "unexpected character"),
        ("alt == \"A", "\"", "closing \" is missing"),
        ("`` == 1", "`", "name is empty"),
        ("gene in @", "@", "needs the name of a file"),
        ("gene in PKD1", "PKD1", "expected a list"),
        ("gene in ()", ")", "expected a value"),
        ("gene in (PKD1 PKD2)", "PKD2", "\",\" or \")\""),
        ("gene IN (PKD1)", "IN", "lower case: \"in\""),
        ("gene == and", "and", "needs quotes"),
        ("0.1 > af", "0.1", "write \"af < 0.1\""),
        ("0.1", "0.1", "is a value"),
        ("af < `ac`", "`ac`", "with a value only"),
        ("0.1 < af > 0.01", "> 0.01", "do not make a chain"),
        ("0.1 == af == 0.1", "== 0.1", "do not make a chain"),
        ("af < 1 < 2", "1", "field in the middle"),
        ("1 < af < 2 < 3", "< 3", "end of the chain"),
        ("count(everyone, het) < 1 < 2", "< 2", "part of a chain"),
        ("count(everyone, het)", "^", "such as \">= 2\""),
        ("not not af < 1", "not af", "expected a condition"),
        ("misssing(af)", "misssing", "did you mean \"missing\""),
        ("rare(af)", ")", "expected \",\""),
        ("rare(af, x)", "x", "expected a number"),
        ("missing(1)", "1", "backticks"),
        ("in_bed(\"x\")", "\"x\"", "@regions.bed"),
        ("any(everyone)", ")", "and a condition on genotypes"),
        ("any(everyone, het", "^", "or \")\""),
        ("any(6, het)", "6", "needs quotes"),
        ("af(everyone)", "^", "a comparison"),
        ("af(everyone, srs-wgs, x) < 1", ", x", "\")\""),
        ("af(af(everyone) > 1) < 1", "af(e", "a group is"),
        ("any(count(everyone, het) > 1, het)", "count", "a group is"),
    ]);
}

#[test]
fn unknown_names_and_values() {
    refuse(&[
        ("CAD_PHRED > 1", "CAD", "did you mean \"CADD_PHRED\""),
        ("damagin", "damagin", "did you mean \"damaging\""),
        ("gene == PKD3", "PKD3", "did you mean \"PKD1\""),
        ("gene == ENSG01", "ENSG01", "use gene_id"),
        ("gene_id == PKD1", "PKD1", "use gene"),
        ("gene in @unknown.txt", "@unknown", "no value of the list"),
        ("gene == \"\"", "\"\"", "not a gene"),
        (
            "impact >= moderate",
            "moderate",
            "did you mean \"MODERATE\"",
        ),
        ("lof == high", "high", "LC, HC"),
        ("type == snp", "snp", "did you mean \"snv\""),
        (
            "effect == missense",
            "missense",
            "the annotation has no missense in effect, but:",
        ),
        (
            "effect in (stop_gained, stop_gain)",
            "stop_gain)",
            "stop_gained",
        ),
        ("chrom == chr11", "chr11", "no chromosome \"chr11\""),
        ("chrom == chr11", "chr11", "did you mean \"chr1\""),
        ("chrom in (1, 22)", "22", "did you mean \"2\""),
        ("chrom != Y1Z", "Y1Z", "no chromosome \"Y1Z\""),
        (
            "in_bed(@foreign.bed)",
            "@foreign",
            "no chromosome of foreign.bed: a, b, c, d, e, ...",
        ),
        (
            "CLIN_SIG == pathogenic",
            "pathogenic",
            "did you mean \"Pathogenic\"",
        ),
        ("any(familly, het)", "familly", "did you mean \"family\""),
        ("any(P1, het)", "P1", "needs quotes"),
        ("any(\"family\", het)", "\"family\"", "no quotes"),
        ("any(\"P2x\", het)", "\"P2x\"", "did you mean \"P2\""),
        ("any(batch, het)", "batch", "batch == VALUE"),
        ("any(bach == 3, het)", "bach", "did you mean \"batch\""),
        ("any(everyone, hett)", "hett", "did you mean \"het\""),
        (
            "any(everyone, het, srs-wg)",
            "srs-wg",
            "did you mean \"srs-wgs\"",
        ),
        ("in_bed(exome_v7)", "exome_v7", "did you mean \"exome_v8\""),
        ("in_bed(panel.bed)", "panel.bed", "@panel.bed"),
        (
            "gene in @absent.txt",
            "@absent",
            "cannot read @absent.txt: no such file",
        ),
    ]);
}

#[test]
fn wrong_types_and_empty_sets() {
    refuse(&[
        ("af < low", "low", "not a number"),
        ("af < \"0.1\"", "\"0.1\"", "not a number"),
        ("CADD_PHRED in (1, x)", "x", "not a number"),
        ("af in @genes.txt", "@genes", "PKD1 is not a number"),
        ("gene < PKD1", "PKD1", "no order"),
        ("type >= snv", "snv", "no order"),
        ("rare(gene, 1)", "gene", "numeric field"),
        ("rare(impact, 1)", "impact", "numeric field"),
        ("af", "af", "needs a comparison"),
        ("carrier", "carrier", "any(everyone, carrier)"),
        ("gq >= 20", "gq", "needs samples"),
        ("damaging == 1", "damaging", "used as a word"),
        ("gene in @empty.txt", "@empty", "has no values"),
        ("in_bed(nothing)", "nothing", "has no intervals"),
        ("in_bed(@bad.bed)", "@bad", "line 2 is not a BED interval"),
        ("in_bed(exome_v8, 1.5)", "1.5", "whole number"),
        ("in_bed(exome_v8, -1)", "-1", "whole number"),
        ("any(nobody, het)", "nobody", "has no samples"),
        ("any(broken, het)", "broken", "the table is damaged"),
        ("any(batch == 9, het)", "batch", "batch == 9 has no samples"),
        ("any(batch > x, het)", "x", "not a number"),
        (
            "any(everyone, het, lrs-wgs)",
            "lrs-wgs",
            "no sample of the group everyone",
        ),
        (
            "any(\"P2\", het, srs-wes)",
            "srs-wes",
            "no sample of the group \"P2\"",
        ),
    ]);
}

#[test]
fn conditions_on_genotypes_have_to_be_exact() {
    refuse(&[
        (
            "any(everyone, noncarrier and gq >= 20)",
            "noncarrier",
            "carrier and",
        ),
        ("any(everyone, not (gq < 20))", "not", "without the allele"),
        ("any(everyone, gq >= 20)", "gq", "without the allele"),
        (
            "any(everyone, called and pass)",
            "called",
            "without the allele",
        ),
        (
            "any(everyone, nocall or gq >= 20)",
            "nocall",
            "without the allele",
        ),
        (
            "any(everyone, missing(gq))",
            "missing",
            "without the allele",
        ),
        ("any(everyone, carrier and gq >= 21)", "21", "exact are"),
        ("any(everyone, carrier and gq >= 3)", "3", "exact are"),
        ("any(everyone, carrier and gq > 20)", "20", "exact are"),
        ("any(everyone, carrier and gq == 20)", "20", "exact are"),
        (
            "any(everyone, carrier and gq in (20, 30))",
            "gq",
            "exact are",
        ),
        ("any(everyone, carrier and 10 < gq < 20)", "10", "exact are"),
        ("any(everyone, gq)", "gq", "gq >= 20"),
        ("any(everyone, depth < 20)", "depth", "not (depth >= LEVEL)"),
        (
            "any(everyone, 10 <= depth < 20)",
            "depth",
            "no other comparison",
        ),
        ("any(everyone, depth >= 15)", "15", "levels are 10, 20, 30"),
        ("any(everyone, depth >= 0.5)", "0.5", "levels are"),
        (
            "any(\"6\", depth >= 20)",
            "depth",
            "no sample of the group \"6\" has coverage",
        ),
        ("any(everyone, carrier == 1)", "carrier", "used as a word"),
        ("any(everyone, missing(het))", "het", "used as a word"),
        ("any(everyone, af > 1)", "af", "unknown genotype field"),
        (
            "any(everyone, any(cases, het))",
            "any(cases",
            "cannot count",
        ),
        ("any(everyone, in_bed(exome_v8))", "in_bed", "cannot count"),
    ]);
}

#[test]
fn definitions_are_checked() {
    let with = |all: &[(&str, &str)], text: &str| {
        let mut store = Store::new();
        let all = all.iter().map(|(n, e)| ((*n).to_owned(), (*e).to_owned()));
        store.definitions = all.collect();
        store.compile(text).map_err(|err| err.to_string())
    };
    let refused = |all: &[(&str, &str)], text: &str, part: &str| {
        let err = with(all, text).unwrap_err();
        assert!(err.contains(part), "{err}");
    };
    refused(&[("a", "af < 1 and a")], "a", "refers to itself: a -> a");
    let cycle = [
        ("x", "a"),
        ("a", "b"),
        ("b", "ac > 1 or c"),
        ("c", "any(cases, b)"),
    ];
    refused(
        &cycle,
        "af < 1",
        "definition of c: a definition refers to itself: b -> c -> b",
    );
    refused(&[("af", "ac > 1")], "ac > 1", "name of a field");
    refused(&[("het", "ac > 1")], "ac > 1", "name of a field");
    refused(&[("count", "ac > 1")], "ac > 1", "word of the language");
    refused(&[("a b", "ac > 1")], "ac > 1", "a name has only");
    refused(&[("12", "ac > 1")], "ac > 1", "a name has only");
    refused(&[("a", "ac > 1"), ("a", "ac > 2")], "a", "defined twice");
    refused(
        &[("a", "ac >")],
        "ac > 1",
        "definition of a: expected a value",
    );
    refused(&[("a", "acc > 1")], "a", "definition of a: unknown field");
    refused(
        &[("CADD_PHRED", "ac > 1")],
        "CADD_PHRED",
        "hides the definition",
    );
    // Names are looked up only in definitions that are used.
    assert!(with(&[("a", "acc > 1")], "ac > 1").is_ok());

    // Definitions that double at each level are refused before they fill the memory.
    let doubling: Vec<(String, String)> = (1..60)
        .map(|i| (format!("d{i}"), format!("d{} and d{}", i - 1, i - 1)))
        .chain([("d0".to_owned(), "af < 1".to_owned())])
        .collect();
    let mut store = Store::new();
    store.definitions = doubling;
    let err = store.compile("d59").unwrap_err().to_string();
    assert!(err.contains("more than 10000 conditions"), "{err}");
    // Neither does a long chain of them exhaust the stack.
    store.definitions = (1..5000)
        .map(|i| (format!("d{i}"), format!("not d{}", i - 1)))
        .chain([("d0".to_owned(), "af < 1".to_owned())])
        .collect();
    let err = store.compile("d4999").unwrap_err().to_string();
    assert!(err.contains("definitions within definitions"), "{err}");
}

#[test]
fn what_the_store_lacks_is_named() {
    let bare = |text: &str| {
        let err = compile_with(text, &Schema::default()).unwrap_err();
        err.to_string()
    };
    assert!(bare("impact == HIGH").contains("\"impact\" needs an annotation"));
    assert!(bare("CADD_PHRED > 1").contains("see --annotation"));
    assert!(bare("any(cases, het)").contains("attribute \"status\""));
    let everyone = strings(&["everyone"]);
    let schema = Schema {
        groups: &everyone,
        ..Schema::default()
    };
    let err = compile_with("any(everyone, het)", &schema).unwrap_err();
    assert!(err.to_string().contains("--group"));
}

#[test]
fn what_is_only_suspicious_is_a_warning() {
    let filter = compile("gene in @genes.txt or gene in (PKD1, X1)");
    let expected = [
        "1 of 3 values of a list are not a gene of the annotation: NOTAGENE",
        "1 of 2 values of a list are not a gene of the annotation: X1",
    ];
    assert_eq!(filter.warnings(), expected);
    let filter = compile("in_bed(@mixed.bed) or not in_bed(@mixed.bed)");
    let expected = ["2 of 3 chromosomes of mixed.bed are not in the store: U1, U2"];
    assert_eq!(filter.warnings(), expected);
    assert_eq!(compile("in_bed(@panel.bed)").warnings(), [""; 0]);
}

#[test]
fn an_annotation_without_loftee_has_no_lof_to_compare() {
    let mut store = Store::new();
    store.effects.retain(|e| e.lof == LofConfidence::None);
    for text in [
        "lof == HC",
        "lof >= LC",
        "lof not in (LC, HC)",
        "LC <= lof <= HC",
    ] {
        let err = store.compile(text).unwrap_err().to_string();
        assert!(
            err.contains("LOFTEE") && err.contains("impact == HIGH"),
            "{err}"
        );
    }
    assert!(store.compile("missing(lof)").is_ok());
}
