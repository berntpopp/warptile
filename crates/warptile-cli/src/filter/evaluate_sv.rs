//! SV `FORMAT` metric (`CN`, `QS`, `NP`, `PE`/`PR`, `SR`) predicate evaluation helpers (#87.3).

use warptile_io::SvFormatMetrics;

use super::super::outcomes::Outcomes;
use super::{Leaf, NumberField, NumberTest, SiteValues, Tree};

impl NumberField {
    pub(super) const fn is_sv_metric(self) -> bool {
        matches!(self, Self::Cn | Self::Qs | Self::Np | Self::Pe | Self::Sr)
    }

    pub(super) fn sv_value(self, m: SvFormatMetrics) -> Option<f64> {
        match self {
            Self::Cn => m.cn.map(f64::from),
            Self::Qs => m.qs.map(f64::from),
            Self::Np => m.np.map(f64::from),
            Self::Pe => m.pe.map(f64::from),
            Self::Sr => m.sr.map(f64::from),
            _ => None,
        }
    }

    pub(super) fn outcome<S: SiteValues + ?Sized>(
        self,
        site: &S,
        test: &NumberTest<f64>,
    ) -> Outcomes {
        if !self.is_sv_metric() {
            return test.outcome(self.value(site));
        }
        let mut saw_any = false;
        for &m in site.sv_metrics() {
            if let Some(v) = self.sv_value(m) {
                saw_any = true;
                if test.outcome(v).is_true() {
                    return Outcomes::TRUE;
                }
            }
        }
        if saw_any {
            Outcomes::FALSE
        } else {
            Outcomes::UNKNOWN
        }
    }

    pub(super) fn is_missing<S: SiteValues + ?Sized>(self, site: &S) -> Outcomes {
        if !self.is_sv_metric() {
            return Outcomes::of(self.value(site).is_nan());
        }
        let present = site
            .sv_metrics()
            .iter()
            .any(|&m| self.sv_value(m).is_some());
        Outcomes::of(!present)
    }
}

/// Returns `true` if `tree` is a pure SV-metric predicate (leaf or negated leaf) that can be
/// evaluated jointly per carrier in a `Tree::And` conjunction (#87.3 M2).
pub(super) fn is_sv_metric_term(tree: &Tree, leaves: &[Leaf]) -> bool {
    match tree {
        Tree::Leaf(i) => matches!(
            leaves.get(*i),
            Some(Leaf::Number(f, _) | Leaf::NumberMissing(f)) if f.is_sv_metric()
        ),
        Tree::Not(inner) => is_sv_metric_term(inner, leaves),
        Tree::And(parts) => !parts.is_empty() && parts.iter().all(|p| is_sv_metric_term(p, leaves)),
        Tree::Or(_) => false,
    }
}

/// Evaluates a single pure SV-metric predicate on one carrier's metrics.
fn eval_term_for_carrier(tree: &Tree, leaves: &[Leaf], m: SvFormatMetrics) -> Outcomes {
    match tree {
        Tree::Leaf(i) => match leaves.get(*i) {
            Some(Leaf::Number(f, test)) => {
                f.sv_value(m).map_or(Outcomes::UNKNOWN, |v| test.outcome(v))
            }
            Some(Leaf::NumberMissing(f)) => Outcomes::of(f.sv_value(m).is_none()),
            _ => Outcomes::UNKNOWN,
        },
        Tree::Not(inner) => eval_term_for_carrier(inner, leaves, m).not(),
        Tree::And(parts) => {
            Outcomes::all(parts.iter().map(|p| eval_term_for_carrier(p, leaves, m)))
        }
        Tree::Or(_) => Outcomes::UNKNOWN,
    }
}

/// Evaluates `Tree::And(parts)`, evaluating any 2+ SV-metric terms jointly per carrier so that
/// e.g. `np >= 3 and qs >= 200` requires the same carrier to satisfy both (#87.3 M2).
pub(super) fn eval_and_tree(
    parts: &[Tree],
    leaves: &[Leaf],
    carriers: &[SvFormatMetrics],
    eval_other: impl Fn(&Tree) -> Outcomes,
) -> Outcomes {
    let sv_count = parts
        .iter()
        .filter(|p| is_sv_metric_term(p, leaves))
        .count();
    if sv_count < 2 {
        return Outcomes::all(parts.iter().map(eval_other));
    }
    let mut sv_parts = Vec::with_capacity(sv_count);
    let mut out = Outcomes::TRUE;
    for part in parts {
        if is_sv_metric_term(part, leaves) {
            sv_parts.push(part);
        } else {
            out = out.and(eval_other(part));
        }
    }
    out.and(eval_sv_and(&sv_parts, leaves, carriers))
}

/// Evaluates a conjunction of SV-metric predicates per carrier: returns `TRUE` only if the SAME
/// carrier satisfies every predicate in `sv_parts`.
fn eval_sv_and(sv_parts: &[&Tree], leaves: &[Leaf], carriers: &[SvFormatMetrics]) -> Outcomes {
    if carriers.is_empty() {
        return Outcomes::all(
            sv_parts
                .iter()
                .map(|p| eval_term_for_carrier(p, leaves, SvFormatMetrics::default())),
        );
    }
    let mut saw_false = false;
    for &m in carriers {
        let out = Outcomes::all(sv_parts.iter().map(|p| eval_term_for_carrier(p, leaves, m)));
        if out.is_true() {
            return Outcomes::TRUE;
        }
        if out == Outcomes::FALSE {
            saw_false = true;
        }
    }
    if saw_false {
        Outcomes::FALSE
    } else {
        Outcomes::UNKNOWN
    }
}
