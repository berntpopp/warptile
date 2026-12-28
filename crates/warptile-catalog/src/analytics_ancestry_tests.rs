#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

/// Two groups on one component: `A` with the populations `a1` around 0 and `a2` around 10, `B` with `b`
/// around 100. Each has five people at -2, -1, 0, 1 and 2 from its mean.
fn people() -> Vec<(&'static str, &'static str, [f64; 1])> {
    let mut out = Vec::new();
    for (group, population, mean) in [("B", "b", 100.0), ("A", "a1", 0.0), ("A", "a2", 10.0)] {
        for apart in [-2.0, -1.0, 0.0, 1.0, 2.0] {
            out.push((group, population, [mean + apart]));
        }
    }
    out
}

fn model(people: &[(&'static str, &'static str, [f64; 1])]) -> Result<AncestryModel, CoreError> {
    let people = people
        .iter()
        .map(|(group, population, scores)| AncestryReference {
            group,
            population,
            scores,
        });
    AncestryModel::new(&people.collect::<Vec<_>>(), 1)
}

#[track_caller]
fn near(got: f64, expected: f64) {
    assert!((got - expected).abs() < 1e-9, "{got} is not {expected}");
}

#[test]
fn places_follow_the_t_distribution_of_each_population() {
    let model = model(&people()).unwrap();
    assert_eq!(model.groups, ["A", "B"]);
    assert_eq!(model.populations, ["a1", "a2", "b"]);
    // Sum of squares 10 in each population, so the shared variance is 30 / 12 = 2.5, and that of a
    // population (10 + 30 * 2.5) / 34 = 2.5. With the uncertain mean it is 2.5 * 6 / 5 = 3.
    // At 3 from the mean of a1, t^2 is 9 / 3 = 3 with 34 degrees of freedom; at 7 from that of a2, 49 / 3.
    let place = model.place(&[3.0], &[0.0]).unwrap();
    let density = |square: f64| (1.0 + square / 34.0).powf(-17.5);
    let (one, two) = (density(3.0), density(49.0 / 3.0));
    near(place.populations[0], one / (one + two));
    near(place.groups[0], 1.0);
    // Two-sided P of t = sqrt(3) with 34 degrees of freedom.
    let tail = crate::analytics_stats::StudentT::new(34.0).two_sided_p(3.0_f64.sqrt());
    near(place.typical[0], tail);
    assert!(place.typical[1] < 1e-20);
}

#[test]
fn an_uncertain_place_makes_more_people_typical() {
    let model = model(&people()).unwrap();
    // A variance of 3 + 9 instead of 3, so that t is 6 / sqrt(12) = sqrt(3) instead of 6 / sqrt(3).
    let sure = model.place(&[-6.0], &[0.0]).unwrap();
    let unsure = model.place(&[-6.0], &[9.0]).unwrap();
    let tail = |t: f64| crate::analytics_stats::StudentT::new(34.0).two_sided_p(t);
    near(sure.typical[0], tail(12.0_f64.sqrt()));
    near(unsure.typical[0], tail(3.0_f64.sqrt()));
}

#[test]
fn a_group_is_as_likely_as_another_however_many_populations_it_has() {
    // In the middle between a2 and b, both are equally far. a1 is out of reach.
    let mut people = people();
    for person in &mut people[..5] {
        person.2[0] -= 80.0;
    }
    let place = model(&people).unwrap().place(&[15.0], &[0.0]).unwrap();
    // Density 1/2 for a2, as its group has two populations, and 1 for b.
    let t2 = |x: f64| (1.0 + x * x / 3.0 / 34.0).powf(-17.5);
    let all = 0.5 * t2(5.0) + 0.5 * t2(15.0) + t2(5.0);
    near(place.groups[1], t2(5.0) / all);
}

#[test]
fn unusable_reference_people_are_refused() {
    let all = people();
    assert!(model(&all[..5]).is_err(), "one population");
    assert!(model(&all[1..]).is_err(), "four people");
    let mut twice = all.clone();
    twice[0].1 = "a1";
    assert!(model(&twice).is_err(), "a population in two groups");
    let same: Vec<_> = all.iter().map(|(g, p, _)| (*g, *p, [1.0])).collect();
    assert!(model(&same).is_err(), "no variation");
    let usable = model(&all).unwrap();
    assert_eq!(usable.place(&[f64::NAN], &[0.0]), None);
    assert_eq!(usable.place(&[], &[]), None);
}
