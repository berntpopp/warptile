//! `DataFusion` `Expr` predicate extractor for region/window, consequence-bitmap, and
//! subject/stripe pushdown (`#31`).

use std::collections::BTreeSet;
use std::ops::RangeInclusive;

use datafusion::common::ScalarValue;
use datafusion::logical_expr::{Between, BinaryExpr, Expr, Operator, TableProviderFilterPushDown};
use warptile_core::{ConsequenceClass, ContigId, WINDOW_SIZE_BP, WindowId};
use warptile_io::ContigRegistry;

/// Extracted pushdown bounds collected from `DataFusion` filter expressions.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ExtractedPredicates {
    /// Allowed contig names (`None` = unrestricted; `Some(empty)` = unsatisfiable).
    pub contigs: Option<BTreeSet<String>>,
    /// Inclusive 0-based minimum position bound.
    pub pos_0based_min: Option<u32>,
    /// Inclusive 0-based maximum position bound.
    pub pos_0based_max: Option<u32>,
    /// Allowed consequence classes (`None` = unrestricted; `Some(empty)` = unsatisfiable).
    pub consequences: Option<BTreeSet<ConsequenceClass>>,
    /// Allowed global subject identifiers (`None` = unrestricted).
    pub subject_ids: Option<BTreeSet<u64>>,
    /// Allowed stripe identifiers (`None` = unrestricted).
    pub stripe_ids: Option<BTreeSet<u32>>,
    /// `true` if contradictory bounds prove the predicate matches zero rows.
    pub unsatisfiable: bool,
}

impl ExtractedPredicates {
    /// Extracts all pushable conjunctive predicates from `filters`.
    #[must_use]
    pub fn from_filters(filters: &[Expr]) -> Self {
        let mut out = Self::default();
        for expr in filters {
            out.apply_expr(expr);
        }
        if let (Some(lo), Some(hi)) = (out.pos_0based_min, out.pos_0based_max)
            && lo > hi
        {
            out.unsatisfiable = true;
        }
        out
    }

    /// Returns `true` if `window` can possibly contain matching rows under the extracted
    /// `(contig, pos_0based_min..=pos_0based_max)` bounds.
    #[must_use]
    pub fn matches_window(&self, window: WindowId, contigs: &ContigRegistry) -> bool {
        if self.unsatisfiable {
            return false;
        }
        if let Some(allowed) = &self.contigs {
            let name = contigs.name_or_fallback(window.contig);
            let matched = allowed
                .iter()
                .any(|c| contigs.id_of(c) == Some(window.contig) || c == &name);
            if !matched {
                return false;
            }
        }
        let win_start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
        let win_end_incl = win_start.saturating_add(WINDOW_SIZE_BP).saturating_sub(1);
        if let Some(min_pos) = self.pos_0based_min
            && win_end_incl < min_pos
        {
            return false;
        }
        if let Some(max_pos) = self.pos_0based_max
            && win_start > max_pos
        {
            return false;
        }
        true
    }

    /// Extracted bounds of the 0-based position.
    #[must_use]
    pub fn pos_range(&self) -> RangeInclusive<u32> {
        self.pos_0based_min.unwrap_or(0)..=self.pos_0based_max.unwrap_or(u32::MAX)
    }

    /// Returns `true` if `(contig, pos_0based)` satisfies the extracted region bounds.
    #[must_use]
    pub fn matches_locus(
        &self,
        contig: ContigId,
        pos_0based: u32,
        contigs: &ContigRegistry,
    ) -> bool {
        if self.unsatisfiable {
            return false;
        }
        if let Some(allowed) = &self.contigs {
            let name = contigs.name_or_fallback(contig);
            if !allowed
                .iter()
                .any(|c| contigs.id_of(c) == Some(contig) || c == &name)
            {
                return false;
            }
        }
        if let Some(min_pos) = self.pos_0based_min
            && pos_0based < min_pos
        {
            return false;
        }
        if let Some(max_pos) = self.pos_0based_max
            && pos_0based > max_pos
        {
            return false;
        }
        true
    }

    /// Returns `true` if `subject_id` matches pushed `subject_id` and `stripe_id` filters.
    #[must_use]
    pub fn matches_subject(&self, subject_id: u64, stripe_id: u32) -> bool {
        if self.unsatisfiable {
            return false;
        }
        if let Some(ids) = &self.subject_ids
            && !ids.contains(&subject_id)
        {
            return false;
        }
        if let Some(stripes) = &self.stripe_ids
            && !stripes.contains(&stripe_id)
        {
            return false;
        }
        true
    }

    /// Returns the restricted set of allowed `SubjectStripeId.0` values derived from pushed
    /// `stripe_id` and `subject_id` (`subject_id >> 16`) filters, or `None` when unrestricted (`M11`).
    #[must_use]
    pub fn allowed_stripes(&self) -> Option<BTreeSet<u32>> {
        let from_subjects = self.subject_ids.as_ref().map(|ids| {
            ids.iter()
                .filter_map(|&sid| u32::try_from(sid >> 16).ok())
                .collect::<BTreeSet<u32>>()
        });
        match (&self.stripe_ids, from_subjects) {
            (Some(s), Some(from_s)) => Some(s.intersection(&from_s).copied().collect()),
            (Some(s), None) => Some(s.clone()),
            (None, Some(from_s)) => Some(from_s),
            (None, None) => None,
        }
    }

    fn apply_expr(&mut self, expr: &Expr) {
        match expr {
            Expr::BinaryExpr(BinaryExpr { left, op, right }) => match op {
                Operator::And => {
                    self.apply_expr(left);
                    self.apply_expr(right);
                }
                Operator::Eq | Operator::Gt | Operator::GtEq | Operator::Lt | Operator::LtEq => {
                    if let (Some(col), Some(lit)) = (extract_col(left), extract_lit(right)) {
                        self.apply_comparison(col, *op, lit);
                    } else if let (Some(lit), Some(col)) = (extract_lit(left), extract_col(right))
                        && let Some(flipped) = flip_op(*op)
                    {
                        self.apply_comparison(col, flipped, lit);
                    }
                }
                _ => {}
            },
            Expr::InList(in_list) if !in_list.negated => {
                if let Some(col) = extract_col(&in_list.expr) {
                    let lits: Vec<&ScalarValue> =
                        in_list.list.iter().filter_map(extract_lit).collect();
                    if lits.len() == in_list.list.len() {
                        self.apply_in_list(col, &lits);
                    }
                }
            }
            Expr::Between(Between {
                expr,
                negated: false,
                low,
                high,
            }) => {
                if let (Some(col), Some(lo), Some(hi)) =
                    (extract_col(expr), extract_lit(low), extract_lit(high))
                {
                    self.apply_comparison(col, Operator::GtEq, lo);
                    self.apply_comparison(col, Operator::LtEq, hi);
                }
            }
            _ => {}
        }
    }

    fn apply_comparison(&mut self, col: &str, op: Operator, lit: &ScalarValue) {
        match col {
            "contig" if op == Operator::Eq => {
                if let Some(s) = scalar_as_str(lit) {
                    intersect_set(
                        &mut self.contigs,
                        BTreeSet::from([s.to_owned()]),
                        &mut self.unsatisfiable,
                    );
                }
            }
            "consequence" if op == Operator::Eq => {
                // H-1: Only push a sound `.wtl.ann` bitmap superset for non-empty canonical
                // single-class or comma-joined consequence strings; never mark `''` or unknown
                // literals unsatisfiable here (let DataFusion evaluate plain SQL string equality).
                if let Some(s) = scalar_as_str(lit)
                    && let Some(classes) = parse_consequence_superset(s)
                {
                    intersect_set(&mut self.consequences, classes, &mut self.unsatisfiable);
                }
            }
            "pos_0based" => {
                if let Some(val) = scalar_as_i64(lit) {
                    self.apply_pos_bound(op, val, false);
                }
            }
            "pos_1based" => {
                if let Some(val) = scalar_as_i64(lit) {
                    self.apply_pos_bound(op, val, true);
                }
            }
            "subject_id" if op == Operator::Eq => {
                if let Some(val) = scalar_as_u64(lit) {
                    intersect_set(
                        &mut self.subject_ids,
                        BTreeSet::from([val]),
                        &mut self.unsatisfiable,
                    );
                }
            }
            "stripe_id" if op == Operator::Eq => {
                if let Some(val) = scalar_as_u32(lit) {
                    intersect_set(
                        &mut self.stripe_ids,
                        BTreeSet::from([val]),
                        &mut self.unsatisfiable,
                    );
                }
            }
            _ => {}
        }
    }

    fn apply_in_list(&mut self, col: &str, lits: &[&ScalarValue]) {
        match col {
            "contig" => {
                let set: BTreeSet<String> = lits
                    .iter()
                    .filter_map(|v| scalar_as_str(v).map(str::to_owned))
                    .collect();
                if set.len() == lits.len() {
                    intersect_set(&mut self.contigs, set, &mut self.unsatisfiable);
                }
            }
            "consequence" => {
                // Push union of canonical classes ONLY if every literal in the IN-list maps to
                // canonical non-empty class(es), preserving exact superset semantics (H-1).
                let mut union = BTreeSet::new();
                let mut all_pushable = !lits.is_empty();
                for v in lits {
                    if let Some(classes) = scalar_as_str(v).and_then(parse_consequence_superset) {
                        union.extend(classes);
                    } else {
                        all_pushable = false;
                        break;
                    }
                }
                if all_pushable {
                    intersect_set(&mut self.consequences, union, &mut self.unsatisfiable);
                }
            }
            "subject_id" => {
                let set: BTreeSet<u64> = lits.iter().filter_map(|v| scalar_as_u64(v)).collect();
                if set.len() == lits.len() {
                    intersect_set(&mut self.subject_ids, set, &mut self.unsatisfiable);
                }
            }
            "stripe_id" => {
                let set: BTreeSet<u32> = lits.iter().filter_map(|v| scalar_as_u32(v)).collect();
                if set.len() == lits.len() {
                    intersect_set(&mut self.stripe_ids, set, &mut self.unsatisfiable);
                }
            }
            _ => {}
        }
    }

    fn apply_pos_bound(&mut self, op: Operator, raw: i64, one_based: bool) {
        let zero_based = if one_based {
            raw.saturating_sub(1)
        } else {
            raw
        };
        match op {
            Operator::Eq => {
                if zero_based < 0 || zero_based > i64::from(u32::MAX) {
                    self.unsatisfiable = true;
                    return;
                }
                if let Ok(v) = u32::try_from(zero_based) {
                    self.tighten_min(v);
                    self.tighten_max(v);
                }
            }
            Operator::GtEq => {
                if zero_based > i64::from(u32::MAX) {
                    self.unsatisfiable = true;
                } else if zero_based >= 0
                    && let Ok(v) = u32::try_from(zero_based)
                {
                    self.tighten_min(v);
                }
            }
            Operator::Gt => {
                let min_v = zero_based.saturating_add(1);
                if min_v > i64::from(u32::MAX) {
                    self.unsatisfiable = true;
                } else if min_v >= 0
                    && let Ok(v) = u32::try_from(min_v)
                {
                    self.tighten_min(v);
                }
            }
            Operator::LtEq => {
                if zero_based < 0 {
                    self.unsatisfiable = true;
                } else {
                    let v = u32::try_from(zero_based).unwrap_or(u32::MAX);
                    self.tighten_max(v);
                }
            }
            Operator::Lt => {
                let max_v = zero_based.saturating_sub(1);
                if max_v < 0 {
                    self.unsatisfiable = true;
                } else {
                    let v = u32::try_from(max_v).unwrap_or(u32::MAX);
                    self.tighten_max(v);
                }
            }
            _ => {}
        }
    }

    fn tighten_min(&mut self, val: u32) {
        self.pos_0based_min = Some(self.pos_0based_min.map_or(val, |cur| cur.max(val)));
    }

    fn tighten_max(&mut self, val: u32) {
        self.pos_0based_max = Some(self.pos_0based_max.map_or(val, |cur| cur.min(val)));
    }
}

/// Classifies each `DataFusion` filter expression for `supports_filters_pushdown`.
///
/// Always uses `Inexact` for pushed region (`contig`, `pos_0based`, `pos_1based`), canonical
/// `consequence` bitmap supersets, `subject_id`, and `stripe_id` filters so `DataFusion` retains
/// exact, consistent SQL string/predicate evaluation across `=`, `!=`, `IN`, `OR`, `LIKE`, and
/// `CASE` (`H-1`).
#[must_use]
pub fn classify_filters(filters: &[&Expr]) -> Vec<TableProviderFilterPushDown> {
    filters
        .iter()
        .map(|expr| {
            let mut probe = ExtractedPredicates::default();
            probe.apply_expr(expr);
            let pushed = probe.contigs.is_some()
                || probe.pos_0based_min.is_some()
                || probe.pos_0based_max.is_some()
                || probe.consequences.is_some()
                || probe.subject_ids.is_some()
                || probe.stripe_ids.is_some()
                || probe.unsatisfiable;
            if pushed {
                TableProviderFilterPushDown::Inexact
            } else {
                TableProviderFilterPushDown::Unsupported
            }
        })
        .collect()
}

/// Parses a non-empty canonical single or comma-joined consequence string into its constituent
/// [`ConsequenceClass`]es so `.wtl.ann` bitmap pruning is a guaranteed superset (`H-1`).
fn parse_consequence_superset(raw: &str) -> Option<BTreeSet<ConsequenceClass>> {
    if raw.is_empty() {
        return None;
    }
    let mut out = BTreeSet::new();
    for part in raw.split(',') {
        let cls = parse_consequence_name(part)?;
        out.insert(cls);
    }
    (!out.is_empty()).then_some(out)
}

/// Maps a canonical SQL consequence string literal to a [`ConsequenceClass`] (`H-1`).
#[must_use]
pub fn parse_consequence_name(raw: &str) -> Option<ConsequenceClass> {
    match raw {
        "missense" => Some(ConsequenceClass::Missense),
        "loss_of_function" => Some(ConsequenceClass::LossOfFunction),
        "synonymous" => Some(ConsequenceClass::Synonymous),
        "splice" => Some(ConsequenceClass::Splice),
        "intronic" => Some(ConsequenceClass::Intronic),
        "intergenic" => Some(ConsequenceClass::Intergenic),
        "regulatory" => Some(ConsequenceClass::Regulatory),
        "structural" => Some(ConsequenceClass::Structural),
        "repeat_expansion" => Some(ConsequenceClass::RepeatExpansion),
        _ => None,
    }
}

/// Formats a [`ConsequenceClass`] to its canonical lowercase SQL label.
#[must_use]
pub const fn consequence_sql_name(cls: ConsequenceClass) -> &'static str {
    match cls {
        ConsequenceClass::Missense => "missense",
        ConsequenceClass::LossOfFunction => "loss_of_function",
        ConsequenceClass::Synonymous => "synonymous",
        ConsequenceClass::Splice => "splice",
        ConsequenceClass::Intronic => "intronic",
        ConsequenceClass::Intergenic => "intergenic",
        ConsequenceClass::Regulatory => "regulatory",
        ConsequenceClass::Structural => "structural",
        ConsequenceClass::RepeatExpansion => "repeat_expansion",
    }
}

fn intersect_set<T: Ord>(slot: &mut Option<BTreeSet<T>>, incoming: BTreeSet<T>, unsat: &mut bool) {
    if let Some(existing) = slot {
        existing.retain(|v| incoming.contains(v));
        if existing.is_empty() {
            *unsat = true;
        }
    } else {
        if incoming.is_empty() {
            *unsat = true;
        }
        *slot = Some(incoming);
    }
}

fn extract_col(expr: &Expr) -> Option<&str> {
    match expr {
        Expr::Column(c) => Some(c.name.as_str()),
        Expr::Cast(c) => extract_col(&c.expr),
        Expr::TryCast(c) => extract_col(&c.expr),
        Expr::Alias(a) => extract_col(&a.expr),
        _ => None,
    }
}

fn extract_lit(expr: &Expr) -> Option<&ScalarValue> {
    match expr {
        Expr::Literal(v, _) => Some(v),
        Expr::Cast(c) => extract_lit(&c.expr),
        Expr::TryCast(c) => extract_lit(&c.expr),
        Expr::Alias(a) => extract_lit(&a.expr),
        _ => None,
    }
}

const fn flip_op(op: Operator) -> Option<Operator> {
    match op {
        Operator::Eq => Some(Operator::Eq),
        Operator::Gt => Some(Operator::Lt),
        Operator::GtEq => Some(Operator::LtEq),
        Operator::Lt => Some(Operator::Gt),
        Operator::LtEq => Some(Operator::GtEq),
        _ => None,
    }
}

fn scalar_as_str(v: &ScalarValue) -> Option<&str> {
    match v {
        ScalarValue::Utf8(Some(s))
        | ScalarValue::LargeUtf8(Some(s))
        | ScalarValue::Utf8View(Some(s)) => Some(s.as_str()),
        _ => None,
    }
}

fn scalar_as_i64(v: &ScalarValue) -> Option<i64> {
    match *v {
        ScalarValue::Int8(Some(x)) => Some(i64::from(x)),
        ScalarValue::Int16(Some(x)) => Some(i64::from(x)),
        ScalarValue::Int32(Some(x)) => Some(i64::from(x)),
        ScalarValue::Int64(Some(x)) => Some(x),
        ScalarValue::UInt8(Some(x)) => Some(i64::from(x)),
        ScalarValue::UInt16(Some(x)) => Some(i64::from(x)),
        ScalarValue::UInt32(Some(x)) => Some(i64::from(x)),
        ScalarValue::UInt64(Some(x)) => i64::try_from(x).ok(),
        _ => None,
    }
}

fn scalar_as_u64(v: &ScalarValue) -> Option<u64> {
    scalar_as_i64(v).and_then(|x| u64::try_from(x).ok())
}

fn scalar_as_u32(v: &ScalarValue) -> Option<u32> {
    scalar_as_i64(v).and_then(|x| u32::try_from(x).ok())
}
