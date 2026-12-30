//! Recursive-descent parser, one function per rule of the grammar.

use super::error::Problem;
use super::lexer::{Token, tokens};
use super::syntax::{
    Expr, FUNCTIONS, GroupName, GroupNumber, List, Name, Node, Op, Operand, Quantifier, RESERVED,
    RegionSet, Samples, Value,
};

/// Parentheses within parentheses that an expression can have, so that none exhausts the stack.
pub(super) const MAX_DEPTH: usize = 64;

/// Reads a whole expression.
pub(super) fn parse(text: &str) -> Result<Expr, Problem> {
    let mut parser = Parser {
        tokens: tokens(text)?,
        next: 0,
        end: text.len(),
        depth: 0,
    };
    let expr = parser.expr()?;
    match parser.peek() {
        None => Ok(expr),
        Some(_) => Err(parser.expected_joint("the end")),
    }
}

struct Parser {
    tokens: Vec<(usize, Token)>,
    next: usize,
    end: usize,
    depth: usize,
}

/// Something that can stand on the left of a comparison.
enum Side {
    /// An unquoted word can be a field or a value.
    Word(Name),
    Field(Name),
    Value(Value),
    Samples(Operand),
}

impl Parser {
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.next).map(|(_, token)| token)
    }

    fn peek_second(&self) -> Option<&Token> {
        self.tokens.get(self.next + 1).map(|(_, token)| token)
    }

    /// Position of the next token.
    fn at(&self) -> usize {
        self.tokens.get(self.next).map_or(self.end, |(at, _)| *at)
    }

    fn found(&self) -> String {
        self.peek()
            .map_or_else(|| "the end".to_owned(), Token::describe)
    }

    fn expected(&self, what: &str) -> Problem {
        Problem::new(
            self.at(),
            format!("expected {what}, but found {}", self.found()),
        )
    }

    /// The error behind a complete condition.
    fn expected_joint(&self, or: &str) -> Problem {
        let problem = self.expected(&format!("\"and\", \"or\" or {or}"));
        self.lower_case_hint(problem)
    }

    fn lower_case_hint(&self, problem: Problem) -> Problem {
        match self.peek() {
            Some(Token::Word(word)) => {
                let lower = word.to_lowercase();
                if lower != *word && RESERVED.contains(&lower.as_str()) {
                    return problem
                        .help(format!("words of the language are lower case: {lower:?}"));
                }
                problem
            }
            _ => problem,
        }
    }

    fn take(&mut self, token: &Token) -> bool {
        let found = self.peek() == Some(token);
        self.next += usize::from(found);
        found
    }

    fn take_word(&mut self, word: &str) -> bool {
        let found = matches!(self.peek(), Some(Token::Word(w)) if w == word);
        self.next += usize::from(found);
        found
    }

    fn take_op(&mut self) -> Option<Op> {
        let Some(Token::Op(op)) = self.peek() else {
            return None;
        };
        let op = *op;
        self.next += 1;
        Some(op)
    }

    fn require(&mut self, token: &Token) -> Result<(), Problem> {
        if self.take(token) {
            return Ok(());
        }
        Err(self.expected(&token.describe()))
    }

    fn expr(&mut self) -> Result<Expr, Problem> {
        self.joined("or", Node::Or, |parser| {
            parser.joined("and", Node::And, Self::not)
        })
    }

    fn joined(
        &mut self,
        word: &str,
        join: impl Fn(Vec<Expr>) -> Node,
        part: impl Fn(&mut Self) -> Result<Expr, Problem>,
    ) -> Result<Expr, Problem> {
        let first = part(self)?;
        let at = first.at;
        let mut parts = Vec::new();
        while self.take_word(word) {
            parts.push(part(self)?);
        }
        if parts.is_empty() {
            return Ok(first);
        }
        parts.insert(0, first);
        let node = join(parts);
        Ok(Expr { at, node })
    }

    fn not(&mut self) -> Result<Expr, Problem> {
        let at = self.at();
        if !self.take_word("not") {
            return self.primary();
        }
        let node = Node::Not(Box::new(self.primary()?));
        Ok(Expr { at, node })
    }

    /// Runs `inner` one level deeper.
    fn nested<T>(
        &mut self,
        inner: impl FnOnce(&mut Self) -> Result<T, Problem>,
    ) -> Result<T, Problem> {
        if self.depth >= MAX_DEPTH {
            return Err(Problem::new(
                self.at(),
                format!("more than {MAX_DEPTH} levels of parentheses"),
            ));
        }
        self.depth += 1;
        let result = inner(self);
        self.depth -= 1;
        result
    }

    fn primary(&mut self) -> Result<Expr, Problem> {
        if self.take(&Token::Open) {
            let expr = self.nested(Self::expr)?;
            if self.take(&Token::Close) {
                return Ok(expr);
            }
            return Err(self.expected_joint("\")\""));
        }
        let at = self.at();
        if let Some(Token::Word(word)) = self.peek()
            && self.peek_second() == Some(&Token::Open)
            && let Some(node) = self.call(&word.clone())?
        {
            return Ok(Expr { at, node });
        }
        self.comparison()
    }

    /// Reads a call that is a condition of its own; those that give a number are left to `comparison`.
    fn call(&mut self, word: &str) -> Result<Option<Node>, Problem> {
        let quantifier = match word {
            "any" => Some(Quantifier::Any),
            "all" => Some(Quantifier::All),
            "none" => Some(Quantifier::None),
            "count" | "frac" | "abs" => return Ok(None),
            _ if GroupNumber::find(word).is_some() => return Ok(None),
            _ if RESERVED.contains(&word) => return Err(self.expected("a condition")),
            _ => None,
        };
        if quantifier.is_none() && !FUNCTIONS.contains(&word) {
            let problem = Problem::new(self.at(), format!("unknown function {word:?}"));
            return Err(self.lower_case_hint(problem.nearest(word, FUNCTIONS)));
        }
        self.next += 1;
        if let Some(quantifier) = quantifier {
            return Ok(Some(Node::Samples(quantifier, self.samples()?)));
        }
        self.require(&Token::Open)?;
        let node = match word {
            "in_bed" => self.in_bed()?,
            "rare" => {
                let field = self.name("a field")?;
                self.require(&Token::Comma)?;
                Node::Rare(field, self.number()?)
            }
            _ => Node::Missing(self.name("a field")?),
        };
        self.require(&Token::Close)?;
        Ok(Some(node))
    }

    fn in_bed(&mut self) -> Result<Node, Problem> {
        let at = self.at();
        let set = if let Some(Token::File(text)) = self.peek() {
            let text = text.clone();
            self.next += 1;
            RegionSet::File(Name { at, text })
        } else {
            let name = self.name("@FILE or the name of a stored region set");
            RegionSet::Stored(name.map_err(|p| p.help("a file is written as @regions.bed"))?)
        };
        let padding = if self.take(&Token::Comma) {
            Some(self.number()?)
        } else {
            None
        };
        Ok(Node::InBed(set, padding))
    }

    fn name(&mut self, what: &str) -> Result<Name, Problem> {
        let at = self.at();
        let text = match self.peek() {
            Some(Token::Word(text)) if !RESERVED.contains(&text.as_str()) => text.clone(),
            Some(Token::Name(text)) => text.clone(),
            Some(Token::Number(_)) => {
                let help = "a name that reads as a number is written in backticks";
                return Err(self.expected(what).help(help));
            }
            _ => return Err(self.expected(what)),
        };
        self.next += 1;
        Ok(Name { at, text })
    }

    fn number(&mut self) -> Result<Value, Problem> {
        match self.peek() {
            Some(Token::Number(_)) => self.value(),
            _ => Err(self.expected("a number")),
        }
    }

    fn value(&mut self) -> Result<Value, Problem> {
        let at = self.at();
        let (text, quoted) = match self.peek() {
            Some(Token::Text(text)) => (text.clone(), true),
            Some(Token::Word(text)) if RESERVED.contains(&text.as_str()) => {
                let help = format!("the text {text:?} needs quotes");
                return Err(self.expected("a value").help(help));
            }
            Some(Token::Word(text) | Token::Number(text)) => (text.clone(), false),
            _ => return Err(self.expected("a value")),
        };
        self.next += 1;
        Ok(Value { at, text, quoted })
    }

    fn side(&mut self) -> Result<Side, Problem> {
        let at = self.at();
        let side = match self.peek() {
            Some(Token::Word(word)) if RESERVED.contains(&word.as_str()) => None,
            Some(Token::Word(word)) => {
                let text = word.clone();
                let make: Option<fn(Samples) -> Operand> = match text.as_str() {
                    "count" => Some(Operand::Count),
                    "frac" => Some(Operand::Fraction),
                    _ => None,
                };
                if self.peek_second() == Some(&Token::Open) {
                    if let Some(make) = make {
                        self.next += 1;
                        return Ok(Side::Samples(make(self.samples()?)));
                    }
                    if text == "abs" {
                        self.next += 1;
                        return Ok(Side::Samples(self.abs_diff()?));
                    }
                    if let Some(number) = GroupNumber::find(&text) {
                        self.next += 1;
                        return Ok(Side::Samples(self.group_number(number)?));
                    }
                }
                Some(Side::Word(Name { at, text }))
            }
            Some(Token::Name(text)) => {
                let text = text.clone();
                Some(Side::Field(Name { at, text }))
            }
            Some(Token::Number(text)) => {
                let (text, quoted) = (text.clone(), false);
                Some(Side::Value(Value { at, text, quoted }))
            }
            Some(Token::Text(text)) => {
                let (text, quoted) = (text.clone(), true);
                Some(Side::Value(Value { at, text, quoted }))
            }
            _ => None,
        };
        let side = side.ok_or_else(|| self.expected("a condition"))?;
        self.next += 1;
        Ok(side)
    }

    fn comparison(&mut self) -> Result<Expr, Problem> {
        let at = self.at();
        let left = self.side()?;
        if let Some(op) = self.take_op() {
            let node = self.compared(left, op)?;
            return Ok(Expr { at, node });
        }
        let negated = matches!(self.peek_second(), Some(Token::Word(w)) if w == "in")
            && self.take_word("not");
        let is_in = self.take_word("in");
        let node = match left {
            Side::Word(field) | Side::Field(field) if is_in => Node::In {
                field,
                negated,
                list: self.list()?,
            },
            Side::Word(name) | Side::Field(name) => {
                let hint = matches!(self.peek(), Some(Token::Word(w)) if w.to_lowercase() == "in");
                if hint {
                    return Err(self.lower_case_hint(self.expected("\"in\"")));
                }
                Node::Word(name.text)
            }
            Side::Value(value) => {
                let shown = format!("{value} is a value and not a condition");
                return Err(Problem::new(at, shown).help("a field stands before its values"));
            }
            Side::Samples(_) => {
                let expected = self.expected("a comparison such as \">= 2\"");
                return Err(expected.help("any(...) asks for at least one sample"));
            }
        };
        Ok(Expr { at, node })
    }

    /// Reads what follows the first operator of a comparison.
    fn compared(&mut self, left: Side, op: Op) -> Result<Node, Problem> {
        let right_at = self.at();
        if self.peek_second() == Some(&Token::Open)
            && let Some(Token::Word(w)) = self.peek()
            && FUNCTIONS.contains(&w.as_str())
        {
            let is_numeric_fn =
                matches!(w.as_str(), "count" | "frac" | "abs") || GroupNumber::find(w).is_some();
            if is_numeric_fn {
                let left_op = match left {
                    Side::Samples(operand) => operand,
                    Side::Word(name) | Side::Field(name) => Operand::Field(name),
                    Side::Value(value) => {
                        let message = "a comparison begins with the field";
                        return Err(Problem::new(value.at, message));
                    }
                };
                let right_op = self.numeric_operand()?;
                return Ok(Node::CompareOperands(left_op, op, right_op));
            }
            let message = "a function stands at the start of a comparison";
            let help =
                "join two comparisons with \"and\", such as af(cases) > 0 and af(cases) < 0.1";
            return Err(Problem::new(right_at, message).help(help));
        }
        // The name in the middle of a chain can need backticks, which no value has.
        let backticks = matches!(self.peek(), Some(Token::Name(_)));
        let middle = if backticks {
            let Name { at, text } = self.name("a field")?;
            let quoted = false;
            Value { at, text, quoted }
        } else {
            self.value()?
        };
        let second_at = self.at();
        let Some(second) = self.take_op() else {
            return match left {
                Side::Value(value) => {
                    let help = format!("write \"{middle} {} {value}\"", op.mirrored());
                    let message = "a comparison begins with the field";
                    Err(Problem::new(value.at, message).help(help))
                }
                _ if backticks => {
                    let message = "a field can be compared with a value only";
                    Err(Problem::new(right_at, message))
                }
                Side::Samples(operand) => Ok(Node::Compare(operand, op, middle)),
                Side::Word(name) | Side::Field(name) => {
                    Ok(Node::Compare(Operand::Field(name), op, middle))
                }
            };
        };
        let low = match left {
            Side::Value(value) => value,
            Side::Word(Name { at, text }) => Value {
                at,
                text,
                quoted: false,
            },
            Side::Field(name) => {
                let message = "a chain has its field in the middle";
                return Err(Problem::new(name.at, message).help("such as 0.001 <= af < 0.01"));
            }
            Side::Samples(_) => {
                let message = "a count or fraction cannot be part of a chain";
                return Err(
                    Problem::new(second_at, message).help("join two comparisons with \"and\"")
                );
            }
        };
        if middle.quoted || super::lexer::is_number(&middle.text) && !backticks {
            let message = "a chain has its field in the middle";
            return Err(Problem::new(middle.at, message).help("such as 0.001 <= af < 0.01"));
        }
        if !op.chains_with(second) {
            let message = format!("\"{op}\" and \"{second}\" do not make a chain");
            let help = "both have to be < or <=, or both > or >=";
            return Err(Problem::new(second_at, message).help(help));
        }
        let (at, text) = (middle.at, middle.text);
        let node = Node::Between(low, op, Name { at, text }, second, self.value()?);
        match self.peek() {
            Some(Token::Op(_)) => Err(self.expected_joint("the end of the chain")),
            _ => Ok(node),
        }
    }

    fn list(&mut self) -> Result<List, Problem> {
        let at = self.at();
        if let Some(Token::File(text)) = self.peek() {
            let text = text.clone();
            self.next += 1;
            return Ok(List::File(Name { at, text }));
        }
        if !self.take(&Token::Open) {
            return Err(self.expected("a list such as (A, B) or @FILE"));
        }
        let mut values = vec![self.value()?];
        while self.take(&Token::Comma) {
            values.push(self.value()?);
        }
        if self.take(&Token::Close) {
            return Ok(List::Values(values));
        }
        Err(self.expected("\",\" or \")\""))
    }

    /// Reads `abs(operand - operand)`.
    fn abs_diff(&mut self) -> Result<Operand, Problem> {
        self.require(&Token::Open)?;
        let left = self.numeric_operand()?;
        if !self.take_word("-") {
            return Err(self.expected("\"-\""));
        }
        let right = self.numeric_operand()?;
        self.require(&Token::Close)?;
        Ok(Operand::AbsDiff(Box::new(left), Box::new(right)))
    }

    fn numeric_operand(&mut self) -> Result<Operand, Problem> {
        let at = self.at();
        match self.side()? {
            Side::Samples(operand) => Ok(operand),
            Side::Word(name) | Side::Field(name) => Ok(Operand::Field(name)),
            Side::Value(value) => Err(Problem::new(
                at,
                format!("{value} is a value; expected a field or function"),
            )),
        }
    }

    /// Reads `(group[, technology])`.
    fn group_number(&mut self, number: GroupNumber) -> Result<Operand, Problem> {
        self.require(&Token::Open)?;
        let group = self.group()?;
        let technology = self.technology()?;
        Ok(Operand::Number(number, group, technology))
    }

    /// Reads `[, technology])`.
    fn technology(&mut self) -> Result<Option<Value>, Problem> {
        let technology = if self.take(&Token::Comma) {
            Some(self.value()?)
        } else {
            None
        };
        if self.take(&Token::Close) {
            Ok(technology)
        } else {
            Err(self.expected_joint("\")\""))
        }
    }

    fn group(&mut self) -> Result<GroupName, Problem> {
        let at = self.at();
        let alone = matches!(self.peek_second(), Some(Token::Comma | Token::Close));
        Ok(match self.peek() {
            Some(Token::Text(text)) if alone => {
                let text = text.clone();
                self.next += 1;
                GroupName::Sample(Name { at, text })
            }
            Some(Token::Number(_)) if alone => {
                let help = "the name of a sample needs quotes";
                return Err(self.expected("a group").help(help));
            }
            _ if alone => GroupName::Word(self.name("a group")?),
            _ => {
                let test = self.nested(Self::comparison)?;
                if matches!(test.node, Node::Word(_)) {
                    return Err(self.expected("\",\" and a condition on genotypes"));
                }
                if matches!(
                    test.node,
                    Node::Compare(
                        Operand::Count(_)
                            | Operand::Fraction(_)
                            | Operand::Number(..)
                            | Operand::AbsDiff(..),
                        ..
                    ) | Node::CompareOperands(..)
                ) {
                    let message = "a group is a name or a comparison on an attribute";
                    return Err(Problem::new(at, message));
                }
                GroupName::Test(Box::new(test))
            }
        })
    }

    /// Reads `(group, genotype[, technology])`.
    fn samples(&mut self) -> Result<Samples, Problem> {
        self.require(&Token::Open)?;
        let group = self.group()?;
        if !self.take(&Token::Comma) {
            return Err(self.expected("\",\" and a condition on genotypes"));
        }
        let genotype = Box::new(self.nested(Self::expr)?);
        let technology = self.technology()?;
        Ok(Samples {
            group,
            genotype,
            technology,
        })
    }
}
