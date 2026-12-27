//! Output for a person at a terminal: tables, as opposed to the `JSON` status of most commands.

use std::io::{ErrorKind, Write as _};
use std::process::ExitCode;

/// Columns of a terminal, assumed because the standard library does not tell them.
pub const LINE_WIDTH: usize = 100;
/// Space between columns.
const GAP: usize = 2;

/// Writes a table or status to standard output. A reader that stops early, such as `head`, is no error.
pub fn print(text: &str) -> ExitCode {
    let mut out = std::io::stdout().lock();
    match out.write_all(text.as_bytes()).and_then(|()| out.flush()) {
        Err(e) if e.kind() != ErrorKind::BrokenPipe => {
            eprintln!("warptile error: write to standard output: {e}");
            ExitCode::FAILURE
        }
        _ => ExitCode::SUCCESS,
    }
}

/// Number with a comma between groups of three digits.
pub fn grouped(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::new();
    for (i, digit) in digits.chars().enumerate() {
        if i > 0 && digits.len().saturating_sub(i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(digit);
    }
    out
}

/// Text on one line without control characters, for cells of tables.
pub fn cell(text: &str) -> String {
    let clean = |c: char| if c.is_control() { ' ' } else { c };
    text.chars().map(clean).collect()
}

fn text_width(text: &str) -> usize {
    text.chars().count()
}

/// Width that each column needs.
pub fn widths(rows: &[Vec<String>]) -> Vec<usize> {
    let mut out: Vec<usize> = Vec::new();
    for row in rows {
        out.resize(out.len().max(row.len()), 0);
        for (width, text) in out.iter_mut().zip(row) {
            *width = (*width).max(text_width(text));
        }
    }
    out
}

/// Lays out rows, the first of which is the header. The columns in `numbers` are aligned to the
/// right.
pub fn aligned(rows: &[Vec<String>], numbers: &[usize]) -> String {
    let widths = widths(rows);
    let lines = rows.iter().map(|row| {
        let cells = row.iter().zip(&widths).enumerate();
        let cells = cells.map(|(i, (text, width))| pad(text, *width, numbers.contains(&i)));
        let line: Vec<String> = cells.collect();
        line.join(&" ".repeat(GAP)).trim_end().to_owned() + "\n"
    });
    lines.collect()
}

fn pad(text: &str, to: usize, right: bool) -> String {
    let space = " ".repeat(to.saturating_sub(text_width(text)));
    if right {
        space + text
    } else {
        text.to_owned() + &space
    }
}

/// Lays out one row in columns of the given `widths`; the last cell, given as words, follows in as
/// many lines as it needs.
pub fn wrapped(cells: &[String], widths: &[usize], words: &[String]) -> String {
    let mut line: String = cells
        .iter()
        .zip(widths)
        .map(|(text, width)| pad(text, width.saturating_add(GAP), false))
        .collect();
    let indent = text_width(&line);
    let mut out = String::new();
    let mut empty = true;
    for word in words {
        let needed = text_width(&line)
            .saturating_add(text_width(word))
            .saturating_add(1);
        if !empty && needed > LINE_WIDTH {
            out.push_str(line.trim_end());
            out.push('\n');
            line = " ".repeat(indent);
            empty = true;
        }
        if !empty {
            line.push(' ');
        }
        line.push_str(word);
        empty = false;
    }
    out.push_str(line.trim_end());
    out.push('\n');
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(cells: &[&str]) -> Vec<String> {
        cells.iter().map(|&c| c.to_owned()).collect()
    }

    #[test]
    fn columns_are_aligned() {
        let rows = [row(&["NAME", "N"]), row(&["Zoë", "12"]), row(&["b", "1"])];
        assert_eq!(aligned(&rows, &[1]), "NAME   N\nZoë   12\nb      1\n");
        assert_eq!(aligned(&rows, &[]), "NAME  N\nZoë   12\nb     1\n");
    }

    #[test]
    fn long_cells_continue_below_themselves() {
        let words = vec!["x".repeat(40); 3];
        let text = wrapped(&row(&["a"]), &[3], &words);
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 2);
        assert!(lines.iter().all(|l| l.len() <= LINE_WIDTH));
        assert_eq!(
            lines.get(1).copied(),
            Some(format!("     {}", "x".repeat(40)).as_str())
        );
        assert_eq!(wrapped(&row(&["a"]), &[3], &[]), "a\n");
    }

    #[test]
    fn numbers_are_grouped() {
        for (n, text) in [
            (0, "0"),
            (999, "999"),
            (1000, "1,000"),
            (1_234_567, "1,234,567"),
        ] {
            assert_eq!(grouped(n), text);
        }
        assert_eq!(cell("a\tb\nc"), "a b c");
    }
}
