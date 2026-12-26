//! What can be written, and how it is printed.

use super::super::lexer::{Token, tokens};
use super::super::parser::{MAX_DEPTH, parse};
use super::*;

fn printed(text: &str) -> String {
    parse(text)
        .unwrap_or_else(|p| panic!("{}", p.within("test", text)))
        .to_string()
}

#[test]
fn every_rule_of_the_grammar_reads_and_prints() {
    for text in [
        "af < 0.01",
        "af == 1 or af != 1 or af <= 1 or af > 1 or af >= 1",
        "0.001 <= af < 0.01",
        "HIGH >= impact > LOW",
        "gene in (PKD1, \"PKD2\")",
        "gene not in @genes.txt",
        "gene in @\"my genes.txt\"",
        "missing(af) and rare(gnomADe_AF, 1e-3)",
        "in_bed(@panel.bed) or in_bed(@dir/panel.bed, 20) or in_bed(exome_v8) or in_bed(exome_v8, 20)",
        "any(everyone, carrier) and all(cases, het) and none(controls, hom)",
        "count(\"P 4\", carrier and gq >= 20) >= 2",
        "frac(batch == 3, noncarrier or nocall, srs-wgs) > 0.5",
        "count(30 <= age < 50, het) == 1 and any(batch not in (3, 4), het)",
        "not a and (b or c) and not (d and e)",
        "a and b or c and d",
        "(a and b) and c",
        "a or (b or c)",
        "not (not a)",
        "`odd field` > 1 and missing(`and`) and `12` < 3",
        "alt == '\"'",
    ] {
        assert_eq!(printed(text), text);
        assert_eq!(printed(&printed(text)), text);
    }
}

#[test]
fn spaces_comments_and_needless_parentheses_do_not_matter() {
    let text = "((af<0.01))and # rare\n\tnot(`gene`==PKD1)#end";
    assert_eq!(printed(text), "af < 0.01 and not gene == PKD1");
    assert_eq!(printed("af<-1e+5 or af>.5"), "af < -1e+5 or af > .5");
}

#[test]
fn and_binds_tighter_than_or_and_not_tightest() {
    assert_eq!(printed("(a and b) or c"), "a and b or c");
    assert_eq!(printed("a and (b or c)"), "a and (b or c)");
    assert_eq!(printed("(not a) and b"), "not a and b");
}

#[test]
fn numbers_are_told_from_words() {
    let kinds = |text: &str| match tokens(text).unwrap().as_slice() {
        [(0, Token::Number(_))] => 'n',
        [(0, Token::Word(_))] => 'w',
        other => panic!("{other:?}"),
    };
    for text in ["1", "-1", ".5", "1.", "1e5", "1e-5", "1E+5", "007"] {
        assert_eq!(kinds(text), 'n', "{text}");
    }
    for text in [
        "inf", "-inf", "nan", "1e999", "1000G_AF", "chr1:5", "-", "NA12878", "é",
    ] {
        assert_eq!(kinds(text), 'w', "{text}");
    }
    assert!(tokens("1e+").is_err());
}

#[test]
fn deep_nesting_is_an_error_and_not_a_crash() {
    let nested = |open: &str, close: &str, n: usize| {
        let (open, close) = (open.repeat(n), close.repeat(n));
        parse(&format!("{open}a{close}")).map(|_| ())
    };
    assert!(nested("(", ")", MAX_DEPTH).is_ok());
    assert!(nested("(", ")", MAX_DEPTH + 1).is_err());
    for open in [
        "(",
        "not (",
        "any(a, ",
        "any(count(",
        "count(",
        "a or (b and not (",
        "missing(",
    ] {
        assert!(nested(open, ")", 100_000).is_err(), "{open}");
        assert!(nested(open, "", 100_000).is_err(), "{open}");
    }
}

#[test]
fn a_mix_of_tokens_never_crashes() {
    let parts = [
        "and", "or", "not", "in", "(", ")", ",", "af", "gq", "1", "'x'", "`y`", "@f", "==", "<",
        "any", "count", "missing", "in_bed", "rare", "everyone", "carrier", "é", "#\n", "frac",
    ];
    let mut random = random::Random::new(7);
    let store = Store::new();
    for _ in 0..30_000 {
        let length = random.below(14);
        let text: Vec<_> = (0..length).map(|_| *random.pick(&parts)).collect();
        if let Err(err) = store.compile(&text.join(" ")) {
            assert!(err.to_string().contains('^'));
        }
    }
}

#[test]
fn definitions_come_from_arguments_and_files() {
    let pair = |a: &str, b: &str| (a.to_owned(), b.to_owned());
    assert_eq!(
        parse_definition("x = af <= 1").unwrap(),
        pair("x", "af <= 1")
    );
    assert!(parse_definition("af").is_err() && parse_definition(" =1").is_err());
    let text = "# mine\nx = af < 1 # low\n   and ac > 1\n\n  # note\n\tor ac == 0\ny=x\r\n";
    let all = parse_definitions(text).unwrap();
    assert_eq!(all.len(), 2);
    assert_eq!(printed(&all[0].1), "af < 1 and ac > 1 or ac == 0");
    assert_eq!(all[1], pair("y", "x"));
    assert!(parse_definitions("  x = 1").is_err());
    assert!(parse_definitions("x\n").is_err());
}
