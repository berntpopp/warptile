//! Splits an expression into tokens with their byte positions.

use super::error::Problem;
use super::syntax::Op;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum Token {
    /// Letters, digits, `_`, `.`, `-` and `:`.
    Word(String),
    /// A word that reads as a finite number, as it was written.
    Number(String),
    /// Text in single or double quotes.
    Text(String),
    /// A name in backticks.
    Name(String),
    /// What follows `@`.
    File(String),
    Op(Op),
    Open,
    Close,
    Comma,
}

impl Token {
    /// How an error names the token.
    pub fn describe(&self) -> String {
        match self {
            Self::Word(text) | Self::Number(text) => format!("{text:?}"),
            Self::Text(text) => format!("the text {text:?}"),
            Self::Name(text) => format!("the name {text:?}"),
            Self::File(text) => format!("the file @{text}"),
            Self::Op(op) => format!("\"{op}\""),
            Self::Open => "\"(\"".to_owned(),
            Self::Close => "\")\"".to_owned(),
            Self::Comma => "\",\"".to_owned(),
        }
    }
}

pub(super) fn is_word_char(c: char) -> bool {
    c.is_alphanumeric() || matches!(c, '_' | '.' | '-' | ':')
}

/// Whether a word is a number. `inf` and `nan` are words.
pub(super) fn is_number(text: &str) -> bool {
    text.starts_with(|c: char| c.is_ascii_digit() || matches!(c, '-' | '.'))
        && text.parse::<f64>().is_ok_and(f64::is_finite)
}

/// Whether a file name can stand behind `@` without quotes.
pub(super) fn is_file_char(c: char) -> bool {
    !c.is_whitespace() && !matches!(c, '(' | ')' | ',' | '#' | '"' | '\'')
}

fn length_while(text: &str, belongs: impl Fn(char) -> bool) -> usize {
    text.find(|c| !belongs(c)).unwrap_or(text.len())
}

/// Reads up to the closing quote; gives the text and the bytes used with both quotes.
fn quoted(text: &str, quote: char, at: usize) -> Result<(String, usize), Problem> {
    let mut parts = text.splitn(3, quote);
    let inner = parts.nth(1).filter(|_| parts.next().is_some());
    let inner = inner.ok_or_else(|| Problem::new(at, format!("the closing {quote} is missing")))?;
    Ok((inner.to_owned(), inner.len() + 2))
}

fn word(rest: &str) -> (Token, usize) {
    let mut length = length_while(rest, is_word_char);
    let (head, tail) = rest.split_at(length);
    // The plus of `1e+5` is the only one of the language.
    if let Some(exponent) = tail.strip_prefix('+')
        && head.ends_with(['e', 'E'])
    {
        let more = length + 1 + length_while(exponent, is_word_char);
        if rest.get(..more).is_some_and(is_number) {
            length = more;
        }
    }
    let text = rest.get(..length).unwrap_or_default().to_owned();
    if is_number(&text) {
        (Token::Number(text), length)
    } else {
        (Token::Word(text), length)
    }
}

fn operator(rest: &str, at: usize) -> Result<(Token, usize), Problem> {
    let known = [
        ("==", Op::Equal),
        ("!=", Op::NotEqual),
        ("<=", Op::AtMost),
        (">=", Op::AtLeast),
        ("<", Op::Below),
        (">", Op::Above),
    ];
    if let Some((text, op)) = known.iter().find(|(text, _)| rest.starts_with(text)) {
        return Ok((Token::Op(*op), text.len()));
    }
    let refused = [
        ("&&", "and"),
        ("||", "or"),
        ("&", "and"),
        ("|", "or"),
        ("!", "not"),
        ("=>", ">="),
        ("=<", "<="),
        ("=", "=="),
    ];
    let found = refused.iter().find(|(text, _)| rest.starts_with(text));
    if let Some((text, instead)) = found {
        let message = format!("\"{text}\" is not part of the filter language");
        return Err(Problem::new(at, message).help(format!("write \"{instead}\"")));
    }
    let c = rest.chars().next().unwrap_or_default();
    Err(Problem::new(at, format!("unexpected character {c:?}"))
        .help("text with special characters needs quotes"))
}

pub(super) fn tokens(text: &str) -> Result<Vec<(usize, Token)>, Problem> {
    let mut found = Vec::new();
    let mut at = 0;
    while let Some(rest) = text.get(at..)
        && let Some(first) = rest.chars().next()
    {
        let (token, length) = match first {
            c if c.is_whitespace() => {
                at += c.len_utf8();
                continue;
            }
            '#' => {
                at += length_while(rest, |c| c != '\n');
                continue;
            }
            '(' => (Token::Open, 1),
            ')' => (Token::Close, 1),
            ',' => (Token::Comma, 1),
            '"' | '\'' => {
                let (inner, length) = quoted(rest, first, at)?;
                (Token::Text(inner), length)
            }
            '`' => {
                let (inner, length) = quoted(rest, first, at)?;
                if inner.is_empty() {
                    return Err(Problem::new(at, "the name is empty"));
                }
                (Token::Name(inner), length)
            }
            '@' => file(rest.get(1..).unwrap_or_default(), at)?,
            c if is_word_char(c) => word(rest),
            _ => operator(rest, at)?,
        };
        found.push((at, token));
        at += length;
    }
    Ok(found)
}

fn file(rest: &str, at: usize) -> Result<(Token, usize), Problem> {
    let quote = rest.chars().next().filter(|c| matches!(c, '"' | '\''));
    let (name, length) = if let Some(quote) = quote {
        quoted(rest, quote, at + 1)?
    } else {
        let length = length_while(rest, is_file_char);
        (rest.get(..length).unwrap_or_default().to_owned(), length)
    };
    if name.is_empty() {
        return Err(Problem::new(at, "\"@\" needs the name of a file"));
    }
    Ok((Token::File(name), length + 1))
}
