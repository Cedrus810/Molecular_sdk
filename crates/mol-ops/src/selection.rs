use mol_core::{AtomId, Diagnostic, DiagnosticCode, MolError, MolResult, Structure};
use serde::{Deserialize, Serialize};

use crate::vocabulary::{SelectionClass, SELECTION_VOCABULARY_VERSION};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SelectionField {
    Name,
    Element,
    /// Residue number from the source file.
    Resid,
    Resname,
    Chain,
    /// Zero-based position in the structure.
    Index,
    /// Atom number from the source file.
    Serial,
}

impl SelectionField {
    const ALL: [Self; 7] = [
        Self::Name,
        Self::Element,
        Self::Resid,
        Self::Resname,
        Self::Chain,
        Self::Index,
        Self::Serial,
    ];

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Name => "name",
            Self::Element => "element",
            Self::Resid => "resid",
            Self::Resname => "resname",
            Self::Chain => "chain",
            Self::Index => "index",
            Self::Serial => "serial",
        }
    }

    const fn is_integer(self) -> bool {
        matches!(self, Self::Resid | Self::Index | Self::Serial)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SelectionComparator {
    Eq,
    Neq,
    Lt,
    Le,
    Gt,
    Ge,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum SelectionValue {
    Pattern(String),
    Integer(i64),
    /// Both ends are included.
    Range {
        first: i64,
        last: i64,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct SelectionSpan {
    pub start: usize,
    pub len: usize,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum SelectionExpression {
    Predicate {
        field: SelectionField,
        comparator: SelectionComparator,
        value: SelectionValue,
        span: SelectionSpan,
    },
    Class {
        class: SelectionClass,
        span: SelectionSpan,
    },
    And(Box<SelectionExpression>, Box<SelectionExpression>),
    Or(Box<SelectionExpression>, Box<SelectionExpression>),
    Not(Box<SelectionExpression>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MissingFieldPolicy {
    #[default]
    Error,
    Skip,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SelectionOptions {
    pub missing_field: MissingFieldPolicy,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SelectionResult {
    pub atoms: Vec<AtomId>,
}

impl SelectionResult {
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }
}

/// The properties of one atom that a selection can test.
///
/// File adapters can fill this directly, without building a [`Structure`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct AtomRecord<'a> {
    pub name: &'a str,
    pub element: Option<&'a str>,
    pub residue_name: Option<&'a str>,
    pub residue_number: Option<i32>,
    pub chain: Option<&'a str>,
    pub serial: Option<u32>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Selection {
    source: String,
    expression: SelectionExpression,
}

impl Selection {
    pub fn parse(source: impl Into<String>) -> MolResult<Self> {
        let source = source.into();
        let tokens = lex(&source)?;
        let mut parser = Parser {
            tokens,
            source: &source,
            position: 0,
            nesting: 0,
        };
        let expression = parser.parse_expression()?;
        if parser.current().kind != TokenKind::Eof {
            return Err(parser.error_at_current("unexpected trailing token"));
        }
        Ok(Self { source, expression })
    }

    pub fn expression(&self) -> &SelectionExpression {
        &self.expression
    }

    pub fn evaluate(
        &self,
        structure: &Structure,
        options: SelectionOptions,
    ) -> MolResult<SelectionResult> {
        structure.validate()?;
        self.evaluate_records(
            structure.atoms.iter().map(|atom| {
                let residue = atom
                    .residue
                    .map(|residue| &structure.residues[residue.index()]);
                let chain = atom
                    .chain
                    .or_else(|| residue.and_then(|residue| residue.chain))
                    .map(|chain| structure.chains[chain.index()].name.as_str());
                AtomRecord {
                    name: &atom.name,
                    element: atom.element.as_deref(),
                    residue_name: residue.map(|residue| residue.name.as_str()),
                    residue_number: residue.and_then(|residue| residue.source_number),
                    chain,
                    serial: atom.source_number,
                }
            }),
            options,
        )
    }

    /// Evaluates the selection over atoms given in structure order.
    pub fn evaluate_records<'a>(
        &self,
        records: impl IntoIterator<Item = AtomRecord<'a>>,
        options: SelectionOptions,
    ) -> MolResult<SelectionResult> {
        let mut atoms = Vec::new();
        for (index, record) in records.into_iter().enumerate() {
            let id = AtomId::from_index(index)
                .ok_or_else(|| MolError::invalid("too many atoms to select from"))?;
            let context = EvaluationContext {
                id,
                record,
                options,
                source: &self.source,
            };
            if evaluate_expression(&self.expression, &context)? {
                atoms.push(id);
            }
        }
        Ok(SelectionResult { atoms })
    }
}

#[derive(Debug, Clone, PartialEq)]
struct Token {
    kind: TokenKind,
    start: usize,
    len: usize,
}

#[derive(Debug, Clone, PartialEq)]
enum TokenKind {
    LeftParen,
    RightParen,
    Comparator(SelectionComparator),
    And,
    Or,
    Not,
    Ident(String),
    String(String),
    Integer(i64),
    Range(i64, i64),
    Eof,
}

fn lex(source: &str) -> MolResult<Vec<Token>> {
    let mut tokens = Vec::new();
    let mut chars = source.char_indices().peekable();
    while let Some((start, character)) = chars.next() {
        if character.is_whitespace() {
            continue;
        }
        let token_end;
        let kind = match character {
            '(' => {
                token_end = start + 1;
                TokenKind::LeftParen
            }
            ')' => {
                token_end = start + 1;
                TokenKind::RightParen
            }
            '=' => {
                if chars.next_if(|(_, value)| *value == '=').is_none() {
                    return Err(selection_error(source, start, "expected '==' after '='"));
                }
                token_end = start + 2;
                TokenKind::Comparator(SelectionComparator::Eq)
            }
            '!' => {
                if chars.next_if(|(_, value)| *value == '=').is_none() {
                    return Err(selection_error(source, start, "expected '!=' after '!'"));
                }
                token_end = start + 2;
                TokenKind::Comparator(SelectionComparator::Neq)
            }
            '<' | '>' => {
                let inclusive = chars.next_if(|(_, value)| *value == '=').is_some();
                token_end = start + 1 + usize::from(inclusive);
                TokenKind::Comparator(match (character, inclusive) {
                    ('<', false) => SelectionComparator::Lt,
                    ('<', true) => SelectionComparator::Le,
                    (_, false) => SelectionComparator::Gt,
                    (_, true) => SelectionComparator::Ge,
                })
            }
            '\'' | '"' => {
                let (value, end) = lex_string(source, start, character, &mut chars)?;
                token_end = end;
                TokenKind::String(value)
            }
            _ => {
                let mut end = start + character.len_utf8();
                while let Some(&(next_start, next_character)) = chars.peek() {
                    if next_character.is_whitespace()
                        || matches!(
                            next_character,
                            '(' | ')' | '=' | '!' | '<' | '>' | '\'' | '"'
                        )
                    {
                        break;
                    }
                    chars.next();
                    end = next_start + next_character.len_utf8();
                }
                token_end = end;
                let word = &source[start..end];
                if let Some(value) = parse_integer(word) {
                    let value = value.ok_or_else(|| {
                        selection_error(source, start, "integer exceeds the supported range")
                    })?;
                    TokenKind::Integer(value)
                } else if let Some((first, last)) = word
                    .split_once(':')
                    .and_then(|(first, last)| Some((parse_integer(first)?, parse_integer(last)?)))
                {
                    let (Some(first), Some(last)) = (first, last) else {
                        return Err(selection_error(
                            source,
                            start,
                            "integer exceeds the supported range",
                        ));
                    };
                    if first > last {
                        return Err(selection_error(
                            source,
                            start,
                            "range start must not exceed its end",
                        ));
                    }
                    TokenKind::Range(first, last)
                } else if word.eq_ignore_ascii_case("and") {
                    TokenKind::And
                } else if word.eq_ignore_ascii_case("or") {
                    TokenKind::Or
                } else if word.eq_ignore_ascii_case("not") {
                    TokenKind::Not
                } else {
                    TokenKind::Ident(word.to_owned())
                }
            }
        };
        let len = token_end - start;
        tokens.push(Token { kind, start, len });
    }
    tokens.push(Token {
        kind: TokenKind::Eof,
        start: source.len(),
        len: 0,
    });
    Ok(tokens)
}

/// `None` when the word is not an integer, `Some(None)` when it overflows.
fn parse_integer(word: &str) -> Option<Option<i64>> {
    let digits = word.strip_prefix('-').unwrap_or(word);
    (!digits.is_empty() && digits.chars().all(|value| value.is_ascii_digit()))
        .then(|| word.parse::<i64>().ok())
}

fn lex_string(
    source: &str,
    start: usize,
    quote: char,
    chars: &mut std::iter::Peekable<std::str::CharIndices<'_>>,
) -> MolResult<(String, usize)> {
    let mut value = String::new();
    while let Some((_, character)) = chars.next() {
        match character {
            character if character == quote => {
                let end = chars.peek().map_or(source.len(), |(index, _)| *index);
                return Ok((value, end));
            }
            '\n' | '\r' => {
                return Err(selection_error(source, start, "unterminated quoted string"))
            }
            '\\' => {
                let (_, escaped) = chars.next().ok_or_else(|| {
                    selection_error(source, start, "unterminated escape in quoted string")
                })?;
                value.push(match escaped {
                    '\\' => '\\',
                    '\'' => '\'',
                    '"' => '"',
                    'n' => '\n',
                    'r' => '\r',
                    't' => '\t',
                    _ => {
                        return Err(selection_error(
                            source,
                            start,
                            format!("unsupported escape \\{escaped}"),
                        ))
                    }
                });
            }
            character => value.push(character),
        }
    }
    Err(selection_error(source, start, "unterminated quoted string"))
}

/// Parentheses and `not` inside each other. Every level takes stack space, and a
/// thread may have little of it.
const MAX_NESTING: usize = 256;

struct Parser<'a> {
    tokens: Vec<Token>,
    source: &'a str,
    position: usize,
    nesting: usize,
}

/// Joins operands in order. The tree is balanced: a list of a hundred thousand atom
/// indexes must not become as many levels.
fn join(
    mut operands: Vec<SelectionExpression>,
    operator: fn(Box<SelectionExpression>, Box<SelectionExpression>) -> SelectionExpression,
) -> Option<SelectionExpression> {
    while operands.len() > 1 {
        let mut joined = Vec::with_capacity(operands.len().div_ceil(2));
        let mut rest = operands.into_iter();
        while let Some(left) = rest.next() {
            joined.push(match rest.next() {
                Some(right) => operator(Box::new(left), Box::new(right)),
                None => left,
            });
        }
        operands = joined;
    }
    operands.pop()
}

impl Parser<'_> {
    fn current(&self) -> &Token {
        &self.tokens[self.position]
    }

    fn advance(&mut self) -> Token {
        let token = self.tokens[self.position].clone();
        if token.kind != TokenKind::Eof {
            self.position += 1;
        }
        token
    }

    fn parse_expression(&mut self) -> MolResult<SelectionExpression> {
        self.parse_or()
    }

    fn parse_or(&mut self) -> MolResult<SelectionExpression> {
        let mut operands = vec![self.parse_and()?];
        while self.current().kind == TokenKind::Or {
            self.advance();
            operands.push(self.parse_and()?);
        }
        self.joined(operands, SelectionExpression::Or)
    }

    fn parse_and(&mut self) -> MolResult<SelectionExpression> {
        let mut operands = vec![self.parse_unary()?];
        while self.current().kind == TokenKind::And {
            self.advance();
            operands.push(self.parse_unary()?);
        }
        self.joined(operands, SelectionExpression::And)
    }

    fn joined(
        &self,
        operands: Vec<SelectionExpression>,
        operator: fn(Box<SelectionExpression>, Box<SelectionExpression>) -> SelectionExpression,
    ) -> MolResult<SelectionExpression> {
        join(operands, operator).ok_or_else(|| self.error_at_current("expected an expression"))
    }

    fn nested(
        &mut self,
        parse: fn(&mut Self) -> MolResult<SelectionExpression>,
    ) -> MolResult<SelectionExpression> {
        if self.nesting == MAX_NESTING {
            return Err(self.error_at_current("the selection is nested too deeply"));
        }
        self.nesting += 1;
        let expression = parse(self);
        self.nesting -= 1;
        expression
    }

    fn parse_unary(&mut self) -> MolResult<SelectionExpression> {
        if self.current().kind == TokenKind::Not {
            self.advance();
            let expression = self.nested(Self::parse_unary)?;
            Ok(SelectionExpression::Not(Box::new(expression)))
        } else {
            self.parse_primary()
        }
    }

    fn parse_primary(&mut self) -> MolResult<SelectionExpression> {
        if self.current().kind == TokenKind::LeftParen {
            self.advance();
            let expression = self.nested(Self::parse_expression)?;
            if self.current().kind != TokenKind::RightParen {
                return Err(self.error_at_current("expected ')'"));
            }
            self.advance();
            Ok(expression)
        } else {
            self.parse_predicate()
        }
    }

    /// Reads a class, `FIELD OP VALUE`, or the short form `FIELD VALUE...`,
    /// which matches any of the listed values.
    fn parse_predicate(&mut self) -> MolResult<SelectionExpression> {
        let field_token = self.current().clone();
        let TokenKind::Ident(word) = &field_token.kind else {
            return Err(self.error_at_current("expected a selection field or class"));
        };
        if let Some(class) = SelectionClass::from_word(word) {
            self.advance();
            return Ok(SelectionExpression::Class {
                class,
                span: SelectionSpan {
                    start: field_token.start,
                    len: field_token.len,
                },
            });
        }
        let Some(field) = SelectionField::ALL
            .into_iter()
            .find(|field| word.eq_ignore_ascii_case(field.as_str()))
        else {
            let words = SelectionField::ALL
                .map(SelectionField::as_str)
                .into_iter()
                .chain(SelectionClass::ALL.map(SelectionClass::as_str))
                .collect::<Vec<_>>()
                .join(", ");
            return Err(self.error_at_token(
                &field_token,
                format!(
                    "unknown selection word '{word}'; vocabulary v{SELECTION_VOCABULARY_VERSION} supports {words}"
                ),
            ));
        };
        self.advance();
        if let TokenKind::Comparator(comparator) = self.current().kind {
            if !field.is_integer()
                && !matches!(
                    comparator,
                    SelectionComparator::Eq | SelectionComparator::Neq
                )
            {
                return Err(self
                    .error_at_current(format!("{} supports only '==' and '!='", field.as_str())));
            }
            self.advance();
            return self.parse_value(&field_token, field, comparator);
        }
        let mut operands = vec![self.parse_value(&field_token, field, SelectionComparator::Eq)?];
        while matches!(
            self.current().kind,
            TokenKind::Ident(_)
                | TokenKind::String(_)
                | TokenKind::Integer(_)
                | TokenKind::Range(..)
        ) {
            operands.push(self.parse_value(&field_token, field, SelectionComparator::Eq)?);
        }
        self.joined(operands, SelectionExpression::Or)
    }

    fn parse_value(
        &mut self,
        field_token: &Token,
        field: SelectionField,
        comparator: SelectionComparator,
    ) -> MolResult<SelectionExpression> {
        let token = self.current().clone();
        let equality = matches!(
            comparator,
            SelectionComparator::Eq | SelectionComparator::Neq
        );
        let value = match (&token.kind, field.is_integer()) {
            (TokenKind::Integer(value), true) => SelectionValue::Integer(*value),
            (TokenKind::Range(first, last), true) if equality => SelectionValue::Range {
                first: *first,
                last: *last,
            },
            (TokenKind::Range(..), true) => {
                return Err(self.error_at_token(&token, "a range works only with '==' and '!='"))
            }
            (TokenKind::Ident(value) | TokenKind::String(value), false) => {
                SelectionValue::Pattern(value.clone())
            }
            // Chain labels and residue names may be digits, as in chain 1.
            (TokenKind::Integer(_), false)
                if matches!(field, SelectionField::Chain | SelectionField::Resname) =>
            {
                SelectionValue::Pattern(
                    self.source[token.start..token.start + token.len].to_owned(),
                )
            }
            (_, true) => {
                return Err(self.error_at_token(
                    &token,
                    format!("{} requires an integer value", field.as_str()),
                ))
            }
            (_, false) => {
                return Err(self.error_at_token(
                    &token,
                    format!("{} requires a string or wildcard pattern", field.as_str()),
                ))
            }
        };
        self.advance();
        Ok(SelectionExpression::Predicate {
            field,
            comparator,
            value,
            span: SelectionSpan {
                start: field_token.start,
                len: token.start + token.len - field_token.start,
            },
        })
    }

    fn error_at_current(&self, message: impl Into<String>) -> MolError {
        self.error_at_token(self.current(), message)
    }

    fn error_at_token(&self, token: &Token, message: impl Into<String>) -> MolError {
        selection_error(self.source, token.start, message)
    }
}

struct EvaluationContext<'a> {
    id: AtomId,
    record: AtomRecord<'a>,
    options: SelectionOptions,
    source: &'a str,
}

fn evaluate_expression(
    expression: &SelectionExpression,
    context: &EvaluationContext<'_>,
) -> MolResult<bool> {
    match expression {
        SelectionExpression::Predicate {
            field,
            comparator,
            value,
            span,
        } => evaluate_predicate(*field, *comparator, value, *span, context),
        SelectionExpression::Class { class, span } => match context.record.residue_name {
            Some(residue) => Ok(class.contains(context.record.name, residue)),
            None if class.needs_residue_name() => missing_field(*span, "residue name", context),
            None => Ok(class.contains(context.record.name, "")),
        },
        SelectionExpression::And(left, right) => {
            Ok(evaluate_expression(left, context)? && evaluate_expression(right, context)?)
        }
        SelectionExpression::Or(left, right) => {
            Ok(evaluate_expression(left, context)? || evaluate_expression(right, context)?)
        }
        SelectionExpression::Not(expression) => Ok(!evaluate_expression(expression, context)?),
    }
}

fn evaluate_predicate(
    field: SelectionField,
    comparator: SelectionComparator,
    value: &SelectionValue,
    span: SelectionSpan,
    context: &EvaluationContext<'_>,
) -> MolResult<bool> {
    let record = &context.record;
    let (text, number, missing) = match field {
        SelectionField::Name => (Some(record.name), None, "name"),
        SelectionField::Element => (record.element, None, "element"),
        SelectionField::Resname => (record.residue_name, None, "residue name"),
        SelectionField::Chain => (record.chain, None, "chain"),
        SelectionField::Resid => (
            None,
            record.residue_number.map(i64::from),
            "residue/source_number",
        ),
        SelectionField::Index => (None, i64::try_from(context.id.index()).ok(), "index"),
        SelectionField::Serial => (None, record.serial.map(i64::from), "source_number"),
    };
    let ordering = match (value, text, number) {
        (SelectionValue::Pattern(pattern), Some(text), _) => {
            let matched = wildcard_match(pattern, text, field == SelectionField::Element);
            return Ok(matched == (comparator == SelectionComparator::Eq));
        }
        (SelectionValue::Range { first, last }, _, Some(number)) => {
            let matched = (*first..=*last).contains(&number);
            return Ok(matched == (comparator == SelectionComparator::Eq));
        }
        (SelectionValue::Integer(value), _, Some(number)) => number.cmp(value),
        (_, None, None) => return missing_field(span, missing, context),
        _ => {
            return Err(MolError::invalid(
                "selection predicate has an invalid typed value",
            ))
        }
    };
    Ok(match comparator {
        SelectionComparator::Eq => ordering.is_eq(),
        SelectionComparator::Neq => ordering.is_ne(),
        SelectionComparator::Lt => ordering.is_lt(),
        SelectionComparator::Le => ordering.is_le(),
        SelectionComparator::Gt => ordering.is_gt(),
        SelectionComparator::Ge => ordering.is_ge(),
    })
}

fn missing_field(
    span: SelectionSpan,
    field: &str,
    context: &EvaluationContext<'_>,
) -> MolResult<bool> {
    match context.options.missing_field {
        MissingFieldPolicy::Skip => Ok(false),
        MissingFieldPolicy::Error => Err(selection_error(
            context.source,
            span.start,
            format!(
                "atom {} cannot evaluate {field}: required field is missing",
                context.id.index()
            ),
        )),
    }
}

fn wildcard_match(pattern: &str, value: &str, case_insensitive: bool) -> bool {
    let pattern = pattern.chars().collect::<Vec<_>>();
    let value = value.chars().collect::<Vec<_>>();
    let mut pattern_index = 0_usize;
    let mut value_index = 0_usize;
    let mut star_index = None;
    let mut star_match_index = 0_usize;
    while value_index < value.len() {
        if pattern_index < pattern.len()
            && (pattern[pattern_index] == '?'
                || characters_equal(pattern[pattern_index], value[value_index], case_insensitive))
        {
            pattern_index += 1;
            value_index += 1;
        } else if pattern_index < pattern.len() && pattern[pattern_index] == '*' {
            star_index = Some(pattern_index);
            pattern_index += 1;
            star_match_index = value_index;
        } else if let Some(star) = star_index {
            pattern_index = star + 1;
            star_match_index += 1;
            value_index = star_match_index;
        } else {
            return false;
        }
    }
    while pattern_index < pattern.len() && pattern[pattern_index] == '*' {
        pattern_index += 1;
    }
    pattern_index == pattern.len()
}

fn characters_equal(left: char, right: char, case_insensitive: bool) -> bool {
    if case_insensitive {
        left.eq_ignore_ascii_case(&right)
    } else {
        left == right
    }
}

fn selection_error(source: &str, offset: usize, message: impl Into<String>) -> MolError {
    let offset = offset.min(source.len());
    let prefix = &source[..offset];
    let line = prefix.bytes().filter(|value| *value == b'\n').count() + 1;
    let column = prefix
        .rsplit('\n')
        .next()
        .unwrap_or_default()
        .chars()
        .count()
        + 1;
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_text_position(line, column)
            .with_field("selection"),
    )
}
