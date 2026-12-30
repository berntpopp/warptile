#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

fn het(pos: u32, ref_bases: &'static str, alt_bases: &'static str) -> Het<'static> {
    Het {
        pos,
        ref_bases: ref_bases.as_bytes(),
        alt_bases: alt_bases.as_bytes(),
        span: None,
        origin: Origin::Unknown,
        phase: None,
        other_deleted: false,
        line: None,
    }
}

fn sv_het(pos: u32, alt_bases: &'static str, span: u32) -> Het<'static> {
    Het {
        span: Some(span),
        ..het(pos, "A", alt_bases)
    }
}

fn set(name: u32) -> PhaseSet {
    (0, Some(name))
}

fn apart(a: &Het<'_>, b: &Het<'_>) -> bool {
    assert_eq!(exclude_each_other(a, b), exclude_each_other(b, a));
    exclude_each_other(a, b)
}

#[test]
fn origins_need_the_genotypes_of_both_parents_or_a_homozygous_one() {
    use InParent::{Always, Has, Lacks, Unknown};
    for (father, mother, origin) in [
        (Has, Lacks, Origin::Father),
        (Always, Lacks, Origin::Father),
        (Always, Has, Origin::Father),
        (Always, Unknown, Origin::Father),
        (Lacks, Has, Origin::Mother),
        (Has, Always, Origin::Mother),
        (Lacks, Lacks, Origin::New),
        (Has, Has, Origin::Either),
        // The child would have two copies, so some genotype is wrong.
        (Always, Always, Origin::Either),
        (Lacks, Unknown, Origin::NotFather),
        (Has, Unknown, Origin::PerhapsFather),
        (Unknown, Unknown, Origin::Unknown),
    ] {
        assert_eq!(Origin::of(father, mother), origin, "{father:?} {mother:?}");
    }
    assert_eq!(Origin::NotFather.side(), None);
}

#[test]
fn one_base_cannot_be_two_things_on_one_copy() {
    assert!(apart(&het(10, "A", "C"), &het(10, "A", "G")));
    assert!(!apart(&het(10, "A", "C"), &het(11, "A", "G")));
    // The second base of the longer one agrees, or not.
    assert!(!apart(&het(10, "AT", "GC"), &het(11, "T", "C")));
    assert!(apart(&het(10, "AT", "GC"), &het(11, "T", "G")));
    // T stays T in the longer one.
    assert!(apart(&het(10, "ATG", "GTC"), &het(11, "T", "C")));
    // Insertions, and deletions that could be written elsewhere.
    assert!(!apart(&het(10, "A", "C"), &het(10, "A", "AT")));
    assert!(!apart(&het(10, "ATG", "A"), &het(11, "T", "C")));
    let deleted = Het {
        other_deleted: true,
        ..het(11, "T", "C")
    };
    assert!(apart(&het(10, "ATG", "A"), &deleted));
    assert!(!apart(&het(10, "A", "G"), &deleted));
    assert!(!apart(&het(10, "A", "<DEL>"), &deleted));
    // Symbolic `<DEL>` with span covers pos 11 -> proven trans when other_deleted is true.
    assert!(apart(&sv_het(10, "<DEL>", 500), &deleted));
    assert!(!apart(&sv_het(10, "<DUP>", 500), &deleted));
}

#[test]
fn sv_snv_rules_del_trans_contradiction_and_dedup() {
    // 1. 1/* SNV inside symbolic <DEL> -> Trans (Genotype), 0 contradictions.
    let del = sv_het(100, "<DEL>", 2000);
    let snv_star = Het {
        other_deleted: true,
        ..het(500, "C", "T")
    };
    let pairs = Pairs::new(vec![del.clone(), snv_star]);
    assert_eq!(pairs.relation(0, 1), (Relation::Trans, Evidence::Genotype));
    assert_eq!(pairs.counts().contradictions, 0);

    // 2. 0/1 SNV inside het <DEL> -> contradiction flagged, not promoted to Trans.
    let snv_het = het(500, "C", "T");
    let pairs = Pairs::new(vec![del.clone(), snv_het]);
    assert_eq!(pairs.relation(0, 1), (Relation::Possible, Evidence::None));
    assert_eq!(pairs.counts().contradictions, 1);

    // 3. Duplicate same-type <DEL> with >= 80% reciprocal overlap deduplicated to 1 hit.
    let del_dup = sv_het(120, "<DEL>", 1950);
    let pairs = Pairs::new(vec![del.clone(), del_dup.clone()]);
    assert_eq!(pairs.hets.len(), 1);
    assert_eq!(pairs.counts().of(Relation::Possible), 0);

    // 4. True biallelic trans overlapping <DEL>s (by phase or parents) MUST NOT be collapsed.
    let del_p1 = Het {
        phase: Some((set(1), true)),
        ..del.clone()
    };
    let del_p2 = Het {
        phase: Some((set(1), false)),
        ..del_dup.clone()
    };
    let trans_phase = Pairs::new(vec![del_p1, del_p2]);
    assert_eq!(trans_phase.hets.len(), 2);
    assert_eq!(
        trans_phase.relation(0, 1),
        (Relation::Trans, Evidence::Phase)
    );
    let del_dad = Het {
        origin: Origin::Father,
        ..del.clone()
    };
    let del_mom = Het {
        origin: Origin::Mother,
        ..del_dup
    };
    let trans_parents = Pairs::new(vec![del_dad, del_mom]);
    assert_eq!(trans_parents.hets.len(), 2);
    assert_eq!(
        trans_parents.relation(0, 1),
        (Relation::Trans, Evidence::Parents)
    );

    // 5. Different-type SVs or <80% reciprocal overlap stay distinct.
    let dup = sv_het(100, "<DUP>", 2000);
    assert_eq!(Pairs::new(vec![del.clone(), dup]).hets.len(), 2);
    let small_del = sv_het(100, "<DEL>", 500);
    assert_eq!(Pairs::new(vec![del, small_del]).hets.len(), 2);
}

#[test]
fn alleles_of_one_line_are_apart() {
    let line = |line, alt, alleles| SourceLine {
        pos: 9,
        line,
        alt,
        alleles,
    };
    let (a, b) = (line(None, 1, [1, 2]), line(None, 2, [1, 2]));
    assert!(a.has_both(&b) && b.has_both(&a));
    assert!(!a.has_both(&line(Some(1), 2, [1, 2])));
    // As rounded capsules have it.
    assert!(a.has_both(&line(None, 1, [2, 1])));
    // Two lines `0/1` and `1/0`, which are no source lines with two alleles, and three alleles.
    assert!(!line(None, 1, [0, 1]).has_both(&line(None, 1, [1, 0])));
    assert!(!line(None, 1, [2, 3]).has_both(&line(None, 2, [2, 3])));
    let hets = |a, b| {
        vec![
            Het {
                line: a,
                ..het(9, "A", "C")
            },
            Het {
                line: b,
                ..het(9, "A", "AT")
            },
        ]
    };
    let unknown = Pairs::new(hets(None, None));
    assert!(unknown.asks_for_lines());
    assert_eq!(unknown.relation(0, 1), (Relation::Possible, Evidence::None));
    let known = Pairs::new(hets(Some(&a), Some(&b)));
    assert_eq!(known.relation(0, 1), (Relation::Trans, Evidence::Genotype));
    assert!(!known.asks_for_lines());
    // Pairs already proven in trans by parents or phase do not need capsule line lookups.
    let trans_by_parents = Pairs::new(vec![
        Het {
            origin: Origin::Father,
            ..het(9, "A", "C")
        },
        Het {
            origin: Origin::Mother,
            ..het(9, "A", "AT")
        },
    ]);
    assert_eq!(
        trans_by_parents.relation(0, 1),
        (Relation::Trans, Evidence::Parents)
    );
    assert!(!trans_by_parents.asks_for_lines());
}

#[test]
fn the_parents_decide_before_the_phase_and_connect_phase_sets() {
    let phased = |pos, origin, ps, first| Het {
        origin,
        phase: Some((set(ps), first)),
        ..het(pos, "A", "C")
    };
    let pairs = Pairs::new(vec![
        phased(1_000, Origin::Father, 1, true),
        phased(2_000, Origin::Either, 1, false),
        phased(3_000, Origin::Unknown, 2, true),
        phased(4_000, Origin::Mother, 2, true),
        phased(5_000, Origin::Unknown, 3, true),
    ]);
    let expected = [
        (0, 1, Relation::Trans, Evidence::Phase),
        (0, 2, Relation::Trans, Evidence::PhaseAndParents),
        (0, 3, Relation::Trans, Evidence::Parents),
        (1, 2, Relation::Cis, Evidence::PhaseAndParents),
        (2, 3, Relation::Cis, Evidence::Phase),
        (3, 4, Relation::Possible, Evidence::None),
    ];
    for (i, j, relation, evidence) in expected {
        assert_eq!(pairs.relation(i, j), (relation, evidence), "{i} {j}");
    }
    let pairs = Pairs::new(vec![
        phased(1_000, Origin::Father, 1, true),
        phased(2_000, Origin::Mother, 1, true),
        phased(3_000, Origin::New, 1, true),
        phased(4_000, Origin::Father, 2, true),
    ]);
    assert_eq!(pairs.relation(0, 1), (Relation::Trans, Evidence::Parents));
    // The set does not tell where its copies come from.
    assert_eq!(pairs.relation(2, 3), (Relation::Possible, Evidence::None));
    assert_eq!(pairs.counts().contradictions, 1);
}

#[test]
fn counts_equal_those_of_all_pairs() {
    let mut state = 5_u32;
    let mut below = |limit: u32| {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (state >> 16) % limit
    };
    let origins = [
        Origin::Father,
        Origin::Mother,
        Origin::New,
        Origin::Either,
        Origin::Unknown,
    ];
    for _ in 0..300 {
        let mut pos = 100;
        let hets: Vec<Het<'_>> = (0..=below(24))
            .map(|_| {
                pos += below(3) * below(40);
                let phase = (below(2) == 0).then(|| (set(below(3)), below(2) == 0));
                Het {
                    origin: origins[below(5) as usize],
                    phase,
                    ..het(pos, "A", ["C", "G", "T"][below(3) as usize])
                }
            })
            .collect();
        let pairs = Pairs::new(hets);
        let mut by_reason: BTreeMap<_, u64> = BTreeMap::new();
        for j in 0..pairs.hets.len() {
            for i in 0..j {
                *by_reason.entry(pairs.relation(i, j)).or_default() += 1;
            }
        }
        let mut counts = pairs.counts().by_reason;
        counts.retain(|_, count| *count > 0);
        assert_eq!(counts, by_reason);
    }
}
