//! Structured diagnostics with stable codes and source locations.

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Severity {
    Info,
    Warning,
    Error,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DiagnosticCode {
    IndexOutOfBounds,
    DuplicateSourceNumber,
    NonFiniteValue,
    LengthMismatch,
    InvalidReference,
    DegenerateCell,
    IllConditionedCell,
    UnsupportedUnit,
    TruncatedFrame,
    FormatConflict,
    InvalidData,
}

impl DiagnosticCode {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::IndexOutOfBounds => "index_out_of_bounds",
            Self::DuplicateSourceNumber => "duplicate_source_number",
            Self::NonFiniteValue => "non_finite_value",
            Self::LengthMismatch => "length_mismatch",
            Self::InvalidReference => "invalid_reference",
            Self::DegenerateCell => "degenerate_cell",
            Self::IllConditionedCell => "ill_conditioned_cell",
            Self::UnsupportedUnit => "unsupported_unit",
            Self::TruncatedFrame => "truncated_frame",
            Self::FormatConflict => "format_conflict",
            Self::InvalidData => "invalid_data",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Diagnostic {
    pub code: DiagnosticCode,
    pub severity: Severity,
    pub message: String,
    pub path: Option<String>,
    pub line: Option<usize>,
    pub column: Option<usize>,
    pub frame: Option<u64>,
    pub byte_offset: Option<u64>,
    pub dataset_path: Option<String>,
    pub field: Option<String>,
    pub expected: Option<String>,
    pub actual: Option<String>,
}

impl Diagnostic {
    pub fn error(code: DiagnosticCode, message: impl Into<String>) -> Self {
        Self {
            code,
            severity: Severity::Error,
            message: message.into(),
            path: None,
            line: None,
            column: None,
            frame: None,
            byte_offset: None,
            dataset_path: None,
            field: None,
            expected: None,
            actual: None,
        }
    }

    pub fn with_path(mut self, path: impl Into<String>) -> Self {
        self.path = Some(path.into());
        self
    }

    pub fn with_text_position(mut self, line: usize, column: usize) -> Self {
        self.line = Some(line);
        self.column = Some(column);
        self
    }

    pub fn with_frame(mut self, frame: u64) -> Self {
        self.frame = Some(frame);
        self
    }

    pub fn with_byte_offset(mut self, byte_offset: u64) -> Self {
        self.byte_offset = Some(byte_offset);
        self
    }

    pub fn with_dataset_path(mut self, path: impl Into<String>) -> Self {
        self.dataset_path = Some(path.into());
        self
    }

    pub fn with_field(mut self, field: impl Into<String>) -> Self {
        self.field = Some(field.into());
        self
    }

    pub fn with_expected(mut self, expected: impl Into<String>) -> Self {
        self.expected = Some(expected.into());
        self
    }

    pub fn with_actual(mut self, actual: impl Into<String>) -> Self {
        self.actual = Some(actual.into());
        self
    }
}
