use mol_core::{AtomId, Diagnostic, DiagnosticCode, MolError, MolResult, Structure};
use serde::{Deserialize, Serialize};

pub const SELECTION_VOCABULARY_VERSION: u32 = 1;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SelectionField {
    Name,
    Element,
    Resid,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SelectionComparator {
    Eq,
    Neq,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum SelectionValue {
    Pattern(String),
    Residue(i32),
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
        let mut atoms = Vec::new();
        for atom in &structure.atoms {
            let context = EvaluationContext {
                structure,
                atom,
                options,
                source: &self.source,
            };
            if evaluate_expression(&self.expression, &context)? {
                atoms.push(atom.id);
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
    Eq,
    Neq,
    And,
    Or,
    Not,
    Ident(String),
    String(String),
    Integer(i32),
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
                TokenKind::Eq
            }
            '!' => {
                if chars.next_if(|(_, value)| *value == '=').is_none() {
                    return Err(selection_error(source, start, "expected '!=' after '!'"));
                }
                token_end = start + 2;
                TokenKind::Neq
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
                        || matches!(next_character, '(' | ')' | '=' | '!' | '\'' | '"')
                    {
                        break;
                    }
                    chars.next();
                    end = next_start + next_character.len_utf8();
                }
                token_end = end;
                let word = &source[start..end];
                let digits = word.strip_prefix('-').unwrap_or(word);
                if !digits.is_empty() && digits.chars().all(|value| value.is_ascii_digit()) {
                    let value = word.parse::<i32>().map_err(|_| {
                        selection_error(source, start, "residue integer exceeds the i32 range")
                    })?;
                    TokenKind::Integer(value)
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

struct Parser<'a> {
    tokens: Vec<Token>,
    source: &'a str,
    position: usize,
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
        let mut expression = self.parse_and()?;
        while self.current().kind == TokenKind::Or {
            self.advance();
            let right = self.parse_and()?;
            expression = SelectionExpression::Or(Box::new(expression), Box::new(right));
        }
        Ok(expression)
    }

    fn parse_and(&mut self) -> MolResult<SelectionExpression> {
        let mut expression = self.parse_unary()?;
        while self.current().kind == TokenKind::And {
            self.advance();
            let right = self.parse_unary()?;
            expression = SelectionExpression::And(Box::new(expression), Box::new(right));
        }
        Ok(expression)
    }

    fn parse_unary(&mut self) -> MolResult<SelectionExpression> {
        if self.current().kind == TokenKind::Not {
            self.advance();
            let expression = self.parse_unary()?;
            Ok(SelectionExpression::Not(Box::new(expression)))
        } else {
            self.parse_primary()
        }
    }

    fn parse_primary(&mut self) -> MolResult<SelectionExpression> {
        if self.current().kind == TokenKind::LeftParen {
            self.advance();
            let expression = self.parse_expression()?;
            if self.current().kind != TokenKind::RightParen {
                return Err(self.error_at_current("expected ')'"));
            }
            self.advance();
            Ok(expression)
        } else {
            self.parse_predicate()
        }
    }

    fn parse_predicate(&mut self) -> MolResult<SelectionExpression> {
        let field_token = self.current().clone();
        let TokenKind::Ident(field_name) = &field_token.kind else {
            return Err(self.error_at_current("expected a selection field"));
        };
        let field = if field_name.eq_ignore_ascii_case("name") {
            SelectionField::Name
        } else if field_name.eq_ignore_ascii_case("element") {
            SelectionField::Element
        } else if field_name.eq_ignore_ascii_case("resid") {
            SelectionField::Resid
        } else {
            return Err(self.error_at_token(
                &field_token,
                format!(
                    "unknown selection field '{field_name}'; vocabulary v{SELECTION_VOCABULARY_VERSION} supports name, element, and resid"
                ),
            ));
        };
        self.advance();
        let comparator = match self.current().kind {
            TokenKind::Eq => SelectionComparator::Eq,
            TokenKind::Neq => SelectionComparator::Neq,
            _ => return Err(self.error_at_current("expected '==' or '!='")),
        };
        self.advance();
        let value_token = self.current().clone();
        let value = match (field, &value_token.kind) {
            (SelectionField::Resid, TokenKind::Integer(value)) => SelectionValue::Residue(*value),
            (SelectionField::Name | SelectionField::Element, TokenKind::Ident(value)) => {
                SelectionValue::Pattern(value.clone())
            }
            (SelectionField::Name | SelectionField::Element, TokenKind::String(value)) => {
                SelectionValue::Pattern(value.clone())
            }
            (SelectionField::Resid, _) => {
                return Err(self.error_at_token(&value_token, "resid requires an integer value"))
            }
            (SelectionField::Name | SelectionField::Element, _) => {
                return Err(self.error_at_token(
                    &value_token,
                    "name and element require a string or wildcard pattern",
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
                len: value_token.start + value_token.len - field_token.start,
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
    structure: &'a Structure,
    atom: &'a mol_core::Atom,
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
    let structure = context.structure;
    let atom = context.atom;
    let matched = match field {
        SelectionField::Name => {
            let SelectionValue::Pattern(pattern) = value else {
                return Err(MolError::invalid(
                    "name predicate has an invalid typed value",
                ));
            };
            wildcard_match(pattern, &atom.name, false)
        }
        SelectionField::Element => {
            let SelectionValue::Pattern(pattern) = value else {
                return Err(MolError::invalid(
                    "element predicate has an invalid typed value",
                ));
            };
            let Some(element) = &atom.element else {
                return missing_field(span, field, context);
            };
            wildcard_match(pattern, element, true)
        }
        SelectionField::Resid => {
            let SelectionValue::Residue(expected_residue) = value else {
                return Err(MolError::invalid(
                    "resid predicate has an invalid typed value",
                ));
            };
            let Some(residue_id) = atom.residue else {
                return missing_field(span, field, context);
            };
            let Some(residue) = structure.residues.get(residue_id.index()) else {
                return Err(MolError::invalid("residue reference is out of bounds"));
            };
            let Some(source_number) = residue.source_number else {
                return missing_field(span, field, context);
            };
            source_number == *expected_residue
        }
    };
    Ok(match comparator {
        SelectionComparator::Eq => matched,
        SelectionComparator::Neq => !matched,
    })
}

fn missing_field(
    span: SelectionSpan,
    field: SelectionField,
    context: &EvaluationContext<'_>,
) -> MolResult<bool> {
    match context.options.missing_field {
        MissingFieldPolicy::Skip => Ok(false),
        MissingFieldPolicy::Error => {
            let field = match field {
                SelectionField::Name => "name",
                SelectionField::Element => "element",
                SelectionField::Resid => "residue/source_number",
            };
            Err(selection_error(
                context.source,
                span.start,
                format!(
                    "atom {} cannot evaluate {field}: required field is missing",
                    context.atom.id.index()
                ),
            ))
        }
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
