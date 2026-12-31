//! CIF 1.1 tokenization and single-data-block parsing.

use std::collections::{BTreeMap, BTreeSet};

use mol_core::{Diagnostic, DiagnosticCode, MolError, MolResult};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CifValueKind {
    Bare,
    Quoted,
    Text,
    Unknown,
    NotApplicable,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CifValue {
    pub text: String,
    pub kind: CifValueKind,
    pub line: usize,
    pub column: usize,
}

impl CifValue {
    pub fn is_missing(&self) -> bool {
        matches!(
            self.kind,
            CifValueKind::Unknown | CifValueKind::NotApplicable
        )
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum CifTokenKind {
    Value(CifValue),
    DataBlock(String),
    Loop,
    Tag(String),
    Stop,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CifToken {
    pub kind: CifTokenKind,
    pub line: usize,
    pub column: usize,
}

#[derive(Debug, Default)]
pub(crate) struct CifLoop {
    pub tags: Vec<String>,
    pub rows: Vec<Vec<CifValue>>,
}

#[derive(Debug, Default)]
pub(crate) struct CifDocument {
    pub scalars: BTreeMap<String, CifValue>,
    pub loops: Vec<CifLoop>,
}

impl CifDocument {
    /// Values in one category, in file order. Each row contains the full tag
    /// name and value so readers never depend on column position.
    pub(crate) fn category(&self, category: &str) -> Vec<Vec<(&str, &CifValue)>> {
        let prefix = format!("_{}.", category.to_ascii_lowercase());
        let mut rows = Vec::new();
        for (tag, value) in &self.scalars {
            if tag.starts_with(&prefix) {
                rows.push(vec![(tag.as_str(), value)]);
            }
        }
        for loop_ in &self.loops {
            let indexes = loop_
                .tags
                .iter()
                .enumerate()
                .filter(|(_, tag)| tag.starts_with(&prefix))
                .collect::<Vec<_>>();
            if indexes.is_empty() {
                continue;
            }
            for row in &loop_.rows {
                rows.push(
                    indexes
                        .iter()
                        .map(|(index, tag)| (tag.as_str(), &row[*index]))
                        .collect(),
                );
            }
        }
        rows
    }
}

pub(crate) fn parse(input: &str) -> MolResult<CifDocument> {
    let tokens = tokenize(input)?;
    Parser { tokens, index: 0 }.parse()
}

fn invalid(message: impl Into<String>, line: usize, column: usize) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_text_position(line.max(1), column.max(1))
            .with_field("mmcif"),
    )
}

fn tokenize(input: &str) -> MolResult<Vec<CifToken>> {
    Lexer {
        chars: input.chars().collect(),
        index: 0,
        line: 1,
        column: 1,
    }
    .run()
}

struct Parser {
    tokens: Vec<CifToken>,
    index: usize,
}

impl Parser {
    fn parse(mut self) -> MolResult<CifDocument> {
        let first = self
            .tokens
            .first()
            .ok_or_else(|| invalid("CIF file is empty", 1, 1))?;
        let CifTokenKind::DataBlock(name) = &first.kind else {
            return Err(invalid(
                "CIF file must start with a data_ block",
                first.line,
                first.column,
            ));
        };
        let blocks = self
            .tokens
            .iter()
            .filter_map(|token| match &token.kind {
                CifTokenKind::DataBlock(name) => Some(name.clone()),
                _ => None,
            })
            .collect::<Vec<_>>();
        if blocks.len() != 1 {
            let names = blocks
                .iter()
                .map(|name| format!("data_{name}"))
                .collect::<Vec<_>>()
                .join(", ");
            return Err(invalid(
                format!("CIF file must contain exactly one data block; found {names}"),
                self.tokens.first().map_or(1, |token| token.line),
                self.tokens.first().map_or(1, |token| token.column),
            ));
        }
        if name.is_empty() {
            return Err(invalid(
                "CIF data_ block name is empty",
                first.line,
                first.column,
            ));
        }
        let mut document = CifDocument::default();
        self.index = 1;
        let mut tags = BTreeSet::new();
        while self.index < self.tokens.len() {
            let token = &self.tokens[self.index];
            match &token.kind {
                CifTokenKind::Tag(tag) => {
                    let tag = tag.clone();
                    if !tags.insert(tag.clone()) {
                        return Err(invalid(
                            format!("duplicate CIF tag {tag}"),
                            token.line,
                            token.column,
                        ));
                    }
                    self.index += 1;
                    let value = self.value("a CIF tag must be followed by one value")?;
                    document.scalars.insert(tag.clone(), value);
                }
                CifTokenKind::Loop => {
                    self.index += 1;
                    let loop_ = self.loop_(&mut tags)?;
                    document.loops.push(loop_);
                }
                CifTokenKind::DataBlock(_) => {
                    return Err(invalid(
                        "multiple CIF data blocks are not supported",
                        token.line,
                        token.column,
                    ));
                }
                CifTokenKind::Stop => {
                    return Err(invalid(
                        "CIF stop_ has no matching loop_",
                        token.line,
                        token.column,
                    ));
                }
                CifTokenKind::Value(_) => {
                    return Err(invalid(
                        "CIF value appears outside a loop",
                        token.line,
                        token.column,
                    ));
                }
            }
        }
        Ok(document)
    }

    fn value(&mut self, message: &str) -> MolResult<CifValue> {
        let Some(token) = self.tokens.get(self.index) else {
            return Err(invalid(message, 1, 1));
        };
        let CifTokenKind::Value(value) = &token.kind else {
            return Err(invalid(message, token.line, token.column));
        };
        self.index += 1;
        Ok(value.clone())
    }

    fn loop_(&mut self, seen: &mut BTreeSet<String>) -> MolResult<CifLoop> {
        let first = self
            .tokens
            .get(self.index)
            .ok_or_else(|| invalid("unterminated CIF loop", 1, 1))?;
        let mut tags = Vec::new();
        while let Some(CifTokenKind::Tag(tag)) =
            self.tokens.get(self.index).map(|token| &token.kind)
        {
            let token = &self.tokens[self.index];
            if !seen.insert(tag.clone()) {
                return Err(invalid(
                    format!("duplicate CIF tag {tag}"),
                    token.line,
                    token.column,
                ));
            }
            tags.push(tag.clone());
            self.index += 1;
        }
        if tags.is_empty() {
            return Err(invalid(
                "CIF loop_ has no column tags",
                first.line,
                first.column,
            ));
        }
        let mut values = Vec::new();
        while let Some(token) = self.tokens.get(self.index) {
            match &token.kind {
                CifTokenKind::Value(value) => values.push(value.clone()),
                CifTokenKind::Stop => {
                    self.index += 1;
                    break;
                }
                _ => break,
            }
            self.index += 1;
        }
        if values.is_empty() {
            return Ok(CifLoop {
                tags,
                rows: Vec::new(),
            });
        }
        if values.len() % tags.len() != 0 {
            let last = &values[values.len() - 1];
            return Err(invalid(
                format!(
                    "CIF loop has {} values for {} columns; the last row is incomplete",
                    values.len(),
                    tags.len()
                ),
                last.line,
                last.column,
            ));
        }
        Ok(CifLoop {
            rows: values.chunks(tags.len()).map(|row| row.to_vec()).collect(),
            tags,
        })
    }
}

struct Lexer {
    chars: Vec<char>,
    index: usize,
    line: usize,
    column: usize,
}

impl Lexer {
    fn peek(&self) -> Option<char> {
        self.chars.get(self.index).copied()
    }

    fn peek_next(&self) -> Option<char> {
        self.chars.get(self.index + 1).copied()
    }

    fn bump(&mut self) -> Option<char> {
        let value = self.peek()?;
        self.index += 1;
        if value == '\n' {
            self.line += 1;
            self.column = 1;
        } else {
            self.column += 1;
        }
        Some(value)
    }

    fn consume_newline(&mut self) {
        if self.peek() == Some('\r') {
            self.bump();
        }
        if self.peek() == Some('\n') {
            self.bump();
        } else {
            self.line += 1;
            self.column = 1;
        }
    }

    fn run(mut self) -> MolResult<Vec<CifToken>> {
        let mut tokens = Vec::new();
        while let Some(character) = self.peek() {
            if character.is_whitespace() {
                self.bump();
                continue;
            }
            if character == '#' {
                while self
                    .peek()
                    .is_some_and(|value| value != '\n' && value != '\r')
                {
                    self.bump();
                }
                continue;
            }
            let line = self.line;
            let column = self.column;
            if character == ';' && column == 1 {
                tokens.push(self.text_field(line, column)?);
                continue;
            }
            if character == '\'' || character == '"' {
                tokens.push(self.quoted_field(character, line, column)?);
                continue;
            }
            let mut text = String::new();
            while let Some(value) = self.peek() {
                if value.is_whitespace() || value == '#' {
                    break;
                }
                text.push(self.bump().unwrap_or(value));
            }
            let lower = text.to_ascii_lowercase();
            let kind = match lower.as_str() {
                _ if lower.starts_with("data_") => CifTokenKind::DataBlock(text[5..].to_owned()),
                "loop_" => CifTokenKind::Loop,
                "stop_" => CifTokenKind::Stop,
                _ if lower.starts_with('_') => CifTokenKind::Tag(lower),
                _ if lower.starts_with("save_") => {
                    return Err(invalid("CIF save frames are not supported", line, column));
                }
                "?" => CifTokenKind::Value(CifValue {
                    kind: CifValueKind::Unknown,
                    text,
                    line,
                    column,
                }),
                "." => CifTokenKind::Value(CifValue {
                    kind: CifValueKind::NotApplicable,
                    text,
                    line,
                    column,
                }),
                _ => CifTokenKind::Value(CifValue {
                    kind: CifValueKind::Bare,
                    text,
                    line,
                    column,
                }),
            };
            tokens.push(CifToken { kind, line, column });
        }
        Ok(tokens)
    }

    fn quoted_field(&mut self, quote: char, line: usize, column: usize) -> MolResult<CifToken> {
        self.bump();
        let mut text = String::new();
        loop {
            let Some(value) = self.peek() else {
                return Err(invalid("unterminated CIF quoted string", line, column));
            };
            if value == quote && self.peek_next().is_none_or(|next| next.is_whitespace()) {
                self.bump();
                break;
            }
            text.push(self.bump().unwrap_or(value));
        }
        Ok(CifToken {
            kind: CifTokenKind::Value(CifValue {
                text,
                kind: CifValueKind::Quoted,
                line,
                column,
            }),
            line,
            column,
        })
    }

    fn text_field(&mut self, line: usize, column: usize) -> MolResult<CifToken> {
        self.bump();
        let mut text = String::new();
        loop {
            match self.peek() {
                None => {
                    return Err(invalid(
                        "unterminated CIF semicolon text field",
                        line,
                        column,
                    ))
                }
                Some('\r') | Some('\n') => {
                    self.consume_newline();
                    if self.peek() == Some(';') && self.column == 1 {
                        self.bump();
                        while self
                            .peek()
                            .is_some_and(|value| !matches!(value, '\r' | '\n'))
                        {
                            let trailing = self.bump().unwrap_or(' ');
                            if trailing == '#' {
                                while self
                                    .peek()
                                    .is_some_and(|value| !matches!(value, '\r' | '\n'))
                                {
                                    self.bump();
                                }
                                break;
                            }
                            if !trailing.is_whitespace() && trailing != '#' {
                                return Err(invalid(
                                    "CIF semicolon text terminator must end the line",
                                    self.line,
                                    self.column,
                                ));
                            }
                        }
                        break;
                    }
                    text.push('\n');
                }
                Some(value) => text.push(self.bump().unwrap_or(value)),
            }
        }
        Ok(CifToken {
            kind: CifTokenKind::Value(CifValue {
                text,
                kind: CifValueKind::Text,
                line,
                column,
            }),
            line,
            column,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_quotes_text_null_values_and_unordered_columns() {
        let document = parse(
            "data_Test\n# comment\nloop_\n_second\n_first\n2 'O5''\n?\n;hello\nworld\n;\n.\n.\nstop_\n_title '?'\n",
        )
        .unwrap();
        assert_eq!(document.category("atom_site").len(), 0);
        let row = &document.loops[0].rows[0];
        assert_eq!(row[0].text, "2");
        assert_eq!(row[1].text, "O5'");
        assert_eq!(row[1].kind, CifValueKind::Quoted);
        assert_eq!(document.loops[0].rows[1][1].text, "hello\nworld");
        assert_eq!(document.loops[0].rows[1][1].kind, CifValueKind::Text);
        assert_eq!(
            document.loops[0].rows[2][1].kind,
            CifValueKind::NotApplicable
        );
        assert_eq!(document.scalars["_title"].kind, CifValueKind::Quoted);
        assert_eq!(document.scalars["_title"].text, "?");
    }

    #[test]
    fn quote_requires_whitespace_after_closing_quote() {
        let error = parse("data_x\n_value 'a'b\n").unwrap_err();
        let MolError::Diagnostic { diagnostic } = error else {
            panic!("expected a diagnostic");
        };
        assert_eq!(diagnostic.line, Some(2));
        let document = parse("data_x\n_value 'a' # comment\n").unwrap();
        assert_eq!(document.scalars["_value"].text, "a");
    }

    #[test]
    fn rejects_truncated_loops_strings_and_multiple_blocks() {
        for input in [
            "data_x\nloop_\n_a\n_b\n1\n",
            "data_x\n_value 'unterminated\n",
            "data_x\n_value\n;unterminated\n",
            "data_a\n_value 1\ndata_b\n_value 2\n",
        ] {
            assert!(parse(input).is_err(), "{input}");
        }
        let error = parse("data_a\ndata_b\n").unwrap_err().to_string();
        assert!(error.contains("data_a") && error.contains("data_b"));
    }

    #[test]
    fn tags_are_case_insensitive_and_duplicates_are_rejected() {
        let document = parse("DaTa_x\n_Atom_Site.ID 1\n").unwrap();
        assert!(document.scalars.contains_key("_atom_site.id"));
        assert!(parse("data_x\n_A 1\n_a 2\n").is_err());
    }
}
