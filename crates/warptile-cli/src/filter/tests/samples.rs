//! Conditions on genotypes and the samples they count.

use super::*;
use warptile_analytics::AlleleTally;
use warptile_capsule::{CallReads, ReadCount, ReadShare};

fn condition(text: &str) -> GenotypeCondition {
    let filter = compile(&format!("any(everyone, {text})"));
    filter.sample_tests()[0].condition.clone()
}

fn truth(text: &str) -> (bool, bool, bool, bool) {
    let condition = condition(text);
    assert!(!condition.uses_gq() && !condition.uses_pass());
    let (gq, pass) = (None, false);
    let holds = |genotype| condition.holds(genotype, None);
    (
        holds(Genotype::Het { gq, pass }),
        holds(Genotype::Hom { gq, pass }),
        holds(Genotype::NonCarrier),
        holds(Genotype::NoCall),
    )
}

#[test]
fn fields_hold_for_their_classes() {
    assert_eq!(truth("carrier"), (true, true, false, false));
    assert_eq!(truth("het"), (true, false, false, false));
    assert_eq!(truth("hom"), (false, true, false, false));
    assert_eq!(truth("noncarrier"), (false, false, true, false));
    assert_eq!(truth("called"), (true, true, true, false));
    assert_eq!(truth("nocall"), (false, false, false, true));
    assert_eq!(truth("not het"), (false, true, true, true));
    assert_eq!(truth("het or nocall"), (true, false, false, true));
    // Without a copy of the locus nothing holds.
    assert!(!condition("not carrier").holds(Genotype::NoCopy, None));
}

#[test]
fn quality_and_filter_belong_to_carriers() {
    let het = |gq, pass| Genotype::Het { gq, pass };
    let hom = |gq, pass| Genotype::Hom { gq, pass };
    let good = condition("carrier and 20 <= gq < 40 and pass");
    assert!(good.uses_gq() && good.uses_pass());
    assert!(good.holds(het(Some(20), true), None) && good.holds(hom(Some(39), true), None));
    for (gq, pass) in [
        (Some(19), true),
        (Some(40), true),
        (Some(20), false),
        (None, true),
    ] {
        assert!(!good.holds(het(gq, pass), None));
    }
    assert!(!good.holds(Genotype::NonCarrier, None) && !good.holds(Genotype::NoCall, None));
    // A missing quality is neither below nor above a limit.
    assert!(!condition("carrier and not (gq < 20)").holds(het(None, true), None));
    assert!(condition("carrier and missing(gq)").holds(het(None, true), None));
    assert!(condition("carrier and rare(gq, 20)").holds(het(None, true), None));
    let mixed = condition("hom or het and gq >= 30 or noncarrier");
    assert!(mixed.holds(hom(None, false), None) && mixed.holds(Genotype::NonCarrier, None));
    assert!(!mixed.holds(het(Some(29), true), None));
    assert!(mixed.uses_gq() && !mixed.uses_pass());
}

#[test]
fn depth_is_known_for_all_samples_with_coverage() {
    let deep = condition("noncarrier and depth >= 20");
    assert_eq!(deep.levels(), [20]);
    assert!(deep.uses_depth());
    assert!(deep.holds(Genotype::NonCarrier, Some(1)));
    assert!(!deep.holds(Genotype::NonCarrier, Some(0)));
    assert!(!deep.holds(Genotype::NonCarrier, None));
    assert!(deep.holds(Genotype::NonCarrier, Some(1)));
    // Neither is known without coverage.
    let shallow = condition("not depth >= 20");
    assert!(shallow.holds(Genotype::NoCall, Some(0)) && !shallow.holds(Genotype::NoCall, None));
    let either = condition("carrier or depth >= 30 or depth >= 10");
    assert_eq!(either.levels(), [10]);
    // Coverage belongs to the person: no control with this technology has any, but another has.
    assert_eq!(
        compile("any(controls, depth >= 20, srs-wes)")
            .sample_tests()
            .len(),
        1
    );
    assert!(condition("missing(depth)").holds(Genotype::NoCall, None));
    let between = condition("depth >= 10 and not depth >= 30");
    assert_eq!(between.levels(), [10, 30]);
    let holds = [0, 1, 2].map(|reached| between.holds(Genotype::NoCall, Some(reached)));
    assert_eq!(holds, [false, true, false]);
}

#[test]
fn equal_tests_are_counted_once() {
    let filter = compile(
        "any(cases, carrier) and count(cases, het or hom) < 3 and none(cases, carrier) \
         and all(cases, carrier, srs-wgs) and any(controls, carrier)",
    );
    let tests = filter.sample_tests();
    assert_eq!(tests.len(), 3);
    assert_eq!(tests[1].technology.as_deref(), Some("srs-wgs"));
    assert_eq!(tests[2].group, Group::Controls);
}

#[test]
fn counts_decide_what_they_leave_open() {
    let count = |holds, with_locus| {
        [SampleCount {
            holds,
            with_locus,
            open: 0,
            ..SampleCount::default()
        }]
    };
    let site = Site::new();
    let truth = |text: &str, counts: Option<[SampleCount; 1]>| {
        let counts = counts.as_ref().map(<[SampleCount; 1]>::as_slice);
        compile(text).evaluate(&site, None, counts)
    };
    for (text, counts, expected) in [
        ("count(everyone, het) >= 2", count(2, 6), Outcomes::TRUE),
        ("count(everyone, het) >= 2", count(1, 6), Outcomes::FALSE),
        ("any(everyone, het)", count(0, 0), Outcomes::FALSE),
        ("none(everyone, het)", count(0, 0), Outcomes::TRUE),
        ("all(everyone, het)", count(3, 3), Outcomes::TRUE),
        ("all(everyone, het)", count(2, 3), Outcomes::FALSE),
        ("all(everyone, het)", count(0, 0), Outcomes::UNKNOWN),
        ("frac(everyone, het) >= 0.9", count(9, 10), Outcomes::TRUE),
        ("frac(everyone, het) < 0.9", count(0, 0), Outcomes::UNKNOWN),
    ] {
        assert_eq!(truth(text, Some(counts)), expected, "{text}");
        assert!(!truth(text, None).is_decided(), "{text}");
    }
    assert_eq!(
        truth("pos == 1 and any(everyone, het)", None),
        Outcomes::FALSE
    );
    assert_eq!(
        truth("pos == 100 or any(everyone, het)", None),
        Outcomes::TRUE
    );
    let open = truth("missing(pos) or af < 2 and any(everyone, het)", None);
    assert_eq!(open, Outcomes::TRUE_OR_FALSE);
    // Not decided, but never selected.
    let lost = truth("`odd field` > 1 and any(everyone, het)", None);
    assert!(!lost.is_decided() && !lost.can_be_true());
}

#[test]
fn groups_come_from_attributes() {
    let names = |group: &str| {
        let filter = compile(&format!("any({group}, het)"));
        let members = members(&filter.sample_tests()[0].group);
        members.iter().map(|i| PEOPLE[*i].name).collect::<Vec<_>>()
    };
    assert_eq!(names("everyone").len(), 6);
    assert_eq!(names("cases"), ["P1", "P 4"]);
    assert_eq!(names("\"P 4\""), ["P 4"]);
    assert_eq!(names("family"), ["P1", "P2", "P3"]);
    assert_eq!(names("batch == 3"), ["P1", "P2", "6"]);
    assert_eq!(names("batch == \"3\""), ["P1", "6"]);
    // A sample without the attribute is in neither group.
    assert_eq!(names("batch != 3"), ["P3", "P5"]);
    assert_eq!(names("batch in (x, 4)"), ["P3", "P5"]);
    assert_eq!(names("batch not in (x, 4)"), ["P1", "P2", "6"]);
    assert_eq!(names("40 <= age < 60"), ["P1", "P2"]);
    assert_eq!(names("age < 40"), ["P5"]);
}

fn reads(depth: Option<u32>, allele: Option<u32>) -> CallReads {
    CallReads::of_counts(depth, allele)
}

/// Truth for a heterozygote with `gq` 30.
fn het_with(condition: &GenotypeCondition, reads: &CallReads) -> Outcomes {
    let (gq, pass) = (Some(30), true);
    match condition.verdict(Genotype::Het { gq, pass }, None) {
        Verdict::Fails => Outcomes::FALSE,
        Verdict::Holds => Outcomes::TRUE,
        Verdict::Open(case) => condition.with_reads(case, reads),
    }
}

#[test]
fn reads_are_only_asked_where_the_tiles_leave_it_open() {
    let good = condition("het and gq >= 20 and dp >= 10 or hom");
    assert!(good.uses_reads() && good.uses_gq());
    let verdict = |genotype| good.verdict(genotype, None);
    let (gq, pass) = (Some(20), false);
    assert!(matches!(
        verdict(Genotype::Het { gq, pass }),
        Verdict::Open(_)
    ));
    assert_eq!(verdict(Genotype::Hom { gq, pass }), Verdict::Holds);
    let gq = Some(19);
    assert_eq!(verdict(Genotype::Het { gq, pass }), Verdict::Fails);
    assert_eq!(verdict(Genotype::NonCarrier), Verdict::Fails);
    assert!(!condition("carrier and (dp >= 10 and het and hom)").uses_reads());
}

#[test]
fn comparisons_of_reads_follow_kleene() {
    let (t, f, u) = (Outcomes::TRUE, Outcomes::FALSE, Outcomes::UNKNOWN);
    for (text, dp, ad, expected) in [
        ("dp >= 10", Some(10), None, t),
        ("dp < 10", Some(10), None, f),
        ("not (dp < 10)", None, Some(4), u),
        ("missing(dp)", None, Some(4), t),
        ("rare(dp, 10)", None, None, t),
        ("5 <= ad < 8", Some(3), Some(7), t),
        ("ad != 7", Some(3), Some(7), f),
        ("ab == 0.25", Some(20), Some(5), t),
        ("ab == 1", Some(3), Some(7), t),
        ("ab >= 0", Some(0), Some(0), u),
        ("missing(ab)", Some(0), Some(0), t),
        ("missing(ad)", Some(0), Some(0), f),
        ("(ab > 0.1 or dp >= 5)", Some(9), None, t),
        ("(ab > 0.1 or dp >= 5)", Some(4), None, u),
        ("(ab > 0.1 and dp >= 5)", Some(4), None, f),
        ("not (ab > 0.1 or gq < 20)", Some(100), Some(3), t),
    ] {
        let condition = condition(&format!("carrier and {text}"));
        let found = het_with(&condition, &reads(dp, ad));
        assert_eq!(found, expected, "{text} for DP {dp:?} and AD {ad:?}");
    }
}

#[test]
fn a_lower_bound_decides_what_it_can() {
    let (t, f, u) = (Outcomes::TRUE, Outcomes::FALSE, Outcomes::UNKNOWN);
    // At least 100 reads of the allele, a fifth of all.
    let known = CallReads {
        depth: Some(ReadCount::AtLeast(255)),
        allele: Some(ReadCount::AtLeast(100)),
        share: Some(ReadShare::Rounded(13_107)),
    };
    for (text, expected) in [
        ("ad >= 100", t),
        ("ad > 99", t),
        ("ad > 100", u),
        ("ad < 100", f),
        ("ad <= 100", u),
        ("ad <= 99", f),
        ("ad == 100", u),
        ("ad == 99", f),
        ("ad != 99", t),
        ("ab == 0.2", t),
        ("ab > 0.2", f),
        ("ab < 0.20002", t),
        ("missing(ad)", f),
    ] {
        let condition = condition(&format!("carrier and {text}"));
        assert_eq!(het_with(&condition, &known), expected, "{text}");
    }
}

#[test]
fn stores_refuse_what_they_cannot_say_about_reads() {
    let store = Store::new();
    let message = |reads, text: &str| {
        let schema = Schema {
            reads,
            ..store.schema()
        };
        let text = format!("any(everyone, carrier and {text})");
        let result = compile_with(&text, &schema);
        result.map_or_else(|err| err.to_string(), |_| String::new())
    };
    let nothing = StoredReads::Nothing("locus-gt");
    for text in ["dp >= 10", "missing(ad)", "0.2 <= ab <= 0.8"] {
        for name in ["locus-gt", "clinical-dual", "biobank-dual"] {
            assert!(message(nothing, text).contains(name), "{text}");
        }
        assert_eq!(message(StoredReads::Rounded, text), "");
    }
    for text in [
        "dp >= 255",
        "dp < 255",
        "dp <= 254",
        "dp == 254",
        "dp > 254",
    ] {
        assert_eq!(message(StoredReads::Rounded, text), "", "{text}");
    }
    for text in [
        "dp >= 256",
        "dp > 255",
        "dp == 255",
        "dp <= 255",
        "dp < 256",
    ] {
        assert_eq!(message(StoredReads::Exact, text), "", "{text}");
        let refused = message(StoredReads::Rounded, text);
        assert!(refused.contains("clinical-dual"), "{text}: {refused}");
    }
}

#[test]
fn open_samples_leave_a_count_open_only_if_they_can_change_it() {
    let count = |holds, open| {
        [SampleCount {
            holds,
            with_locus: 10,
            open,
            ..SampleCount::default()
        }]
    };
    let site = Site::new();
    let both = Outcomes::TRUE_OR_FALSE;
    for (text, holds, open, expected) in [
        ("any(everyone, G)", 0, 1, both),
        ("any(everyone, G)", 1, 3, Outcomes::TRUE),
        ("none(everyone, G)", 1, 3, Outcomes::FALSE),
        ("count(everyone, G) >= 5", 1, 3, Outcomes::FALSE),
        ("count(everyone, G) >= 5", 1, 4, both),
        ("count(everyone, G) == 3", 1, 5, both),
        ("count(everyone, G) == 3", 4, 5, Outcomes::FALSE),
        ("count(everyone, G) != 9", 4, 4, Outcomes::TRUE),
        ("all(everyone, G)", 8, 1, Outcomes::FALSE),
        ("all(everyone, G)", 8, 2, both),
        ("frac(everyone, G) > 0.5", 2, 3, Outcomes::FALSE),
        ("frac(everyone, G) > 0.5", 2, 4, both),
    ] {
        let filter = compile(&text.replace('G', "het and dp >= 10"));
        let counts = count(holds, open);
        let found = filter.evaluate(&site, None, Some(&counts));
        // More than one truth may be listed, but never the final one left out.
        assert_eq!(found, expected, "{text} with {holds} and {open} open");
    }
}

#[test]
fn few_reads_decide_what_they_can() {
    let (t, f, u) = (Outcomes::TRUE, Outcomes::FALSE, Outcomes::UNKNOWN);
    // Truth if nothing is known, for fewer than 2 reads, and if they are also less than 3 % of all.
    for (text, nothing, few, share) in [
        ("ad >= 2", u, f, f),
        ("ad > 1", u, f, f),
        ("ad < 2", u, t, t),
        ("ad <= 1", u, t, t),
        ("ad >= 1", u, u, u),
        ("ad == 0", u, u, u),
        ("ad >= 0", u, t, t),
        ("ad == 5", u, f, f),
        ("ad != 5", u, t, t),
        ("dp >= 10", u, u, u),
        ("missing(ad)", u, f, f),
        ("missing(dp)", u, u, f),
        ("missing(ab)", u, u, f),
        ("rare(ad, 2)", u, t, t),
        ("ab >= 0.03", u, u, f),
        ("ab < 0.03", u, u, t),
        ("ab <= 0.03", u, u, t),
        ("ab >= 0.05", u, u, f),
        ("ab >= 0.02", u, u, u),
        ("ab < 0.02", u, u, u),
        ("ab >= 0", u, u, t),
        ("ab > 0", u, u, u),
        ("ab == 0.5", u, u, f),
        ("ad >= 2 and dp >= 10", u, f, f),
        ("(ad < 2 or dp >= 10)", u, t, t),
        ("not (ad >= 2 or ab >= 0.03)", u, u, t),
    ] {
        let condition = condition(&format!("noncarrier and {text}"));
        let truth = |genotype| match condition.verdict(genotype, None) {
            Verdict::Fails => f,
            Verdict::Holds => t,
            Verdict::Open(_) => u,
        };
        let few_reads = |share| truth(Genotype::FewReads { share });
        let found = (
            truth(Genotype::NonCarrier),
            few_reads(false),
            few_reads(true),
        );
        assert_eq!(found, (nothing, few, share), "{text}");
        assert!(condition.uses_reads_of_others() && !condition.uses_reads_of_carriers());
    }
    // The reads of a missing genotype are not known, but nothing is open.
    let condition = condition("ad >= 2");
    assert_eq!(condition.verdict(Genotype::NoCall, None), Verdict::Fails);
}

#[test]
fn stores_with_witnesses_only_refuse_the_reads_of_carriers() {
    let store = Store::new();
    let schema = Schema {
        reads: StoredReads::Witnesses("locus-bcf"),
        ..store.schema()
    };
    for text in [
        "carrier or ad >= 2",
        "noncarrier and ab < 0.03",
        "not carrier and dp >= 10",
    ] {
        let text = format!("any(everyone, {text})");
        assert!(compile_with(&text, &schema).is_ok(), "{text}");
    }
    for text in ["ad >= 2", "het and dp >= 10", "hom or ad >= 2"] {
        let text = format!("any(everyone, {text})");
        let message = compile_with(&text, &schema).unwrap_err().to_string();
        assert!(message.contains("locus-bcf"), "{text}: {message}");
    }
}

#[test]
fn numbers_of_a_group() {
    let count = |holds, alleles| {
        [SampleCount {
            holds,
            with_locus: 10,
            open: 0,
            alleles,
        }]
    };
    let some = AlleleTally {
        ac: 5,
        an: 16,
        hwe: [4, 3, 1],
        ..AlleleTally::default()
    };
    let none = AlleleTally::default();
    let site = Site::new();
    for (text, holds, alleles, expected) in [
        ("ac(cases) == 5", 8, some, Outcomes::TRUE),
        ("an(cases) == 16", 8, some, Outcomes::TRUE),
        ("af(cases) == 0.3125", 8, some, Outcomes::TRUE),
        ("af(cases, srs-wgs) < 0.3", 8, some, Outcomes::FALSE),
        ("callrate(cases) == 0.8", 8, some, Outcomes::TRUE),
        ("hwe(cases) > 0.743", 8, some, Outcomes::TRUE),
        ("hwe(cases) < 0.744", 8, some, Outcomes::TRUE),
        ("ac(cases) == 0", 0, none, Outcomes::TRUE),
        ("af(cases) == 0", 0, none, Outcomes::UNKNOWN),
        ("hwe(cases) >= 0", 0, none, Outcomes::UNKNOWN),
        ("not callrate(cases) > 0", 0, none, Outcomes::TRUE),
    ] {
        let filter = compile(text);
        assert_eq!(filter.evaluate(&site, None, None), Outcomes::ANY, "{text}");
        let counts = count(holds, alleles);
        assert_eq!(
            filter.evaluate(&site, None, Some(&counts)),
            expected,
            "{text}"
        );
    }
    // One test gives all numbers of a group.
    let filter = compile("af(cases) < 1 and callrate(cases) > 0 and count(cases, called) > 1");
    assert_eq!(filter.sample_tests().len(), 1);
    assert!(filter.sample_tests()[0].alleles);
}

/// Whatever genotypes the samples outside of a group have, the bounds must admit the truth.
#[test]
fn counts_of_all_samples_bound_those_of_a_group() {
    let mut decided = 0;
    for text in [
        "af(everyone) >= 0.2",
        "af(everyone) < 0.5",
        "af(everyone) == 0.25",
        "ac(everyone) >= 3",
        "an(everyone) != 4",
        "not (an(everyone) <= 6)",
    ] {
        let filter = compile(text);
        for (excluded, an) in (0..4_u64).flat_map(|e| (0..9_u64).map(move |an| (e, an))) {
            for ac in 0..=an {
                let mut site = Site::new();
                site.bounds = Some(AlleleBounds::without(excluded, ac, an));
                let possible = filter.evaluate(&site, None, None);
                decided += u32::from(possible.is_decided());
                // The others have at most two alleles each.
                for (other_an, other_ac) in
                    (0..=an.min(2 * excluded)).flat_map(|n| (0..=n).map(move |a| (n, a)))
                {
                    if other_ac > ac || ac - other_ac > an - other_an {
                        continue;
                    }
                    let counts = [SampleCount {
                        alleles: AlleleTally {
                            ac: u32::try_from(ac - other_ac).unwrap(),
                            an: u32::try_from(an - other_an).unwrap(),
                            hwe: [0; 3],
                            ..AlleleTally::default()
                        },
                        ..SampleCount::default()
                    }];
                    let truth = filter.evaluate(&site, None, Some(&counts));
                    assert!(possible.contains(truth), "{text} {excluded} {ac}/{an}");
                }
            }
        }
    }
    assert!(decided > 300, "{decided}");
}
