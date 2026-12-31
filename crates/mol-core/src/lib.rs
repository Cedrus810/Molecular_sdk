//! Core domain types for molecular structures and trajectory frames.

#![cfg_attr(test, allow(clippy::unwrap_used, clippy::expect_used))]

mod cell;
mod diagnostic;
mod elements;
mod frame;
mod ids;
mod structure;
mod units;

pub use cell::{
    Cell, MinimumImage, Periodicity, CELL_MATCH_TOLERANCE_NM, MAX_MINIMUM_IMAGE_CANDIDATES,
};
pub use diagnostic::{Diagnostic, DiagnosticCode, Severity};
pub use elements::{atomic_number, atomic_weight, element_symbol};
pub use frame::Frame;
pub use ids::{AtomId, BondId, ChainId, ResidueId};
pub use structure::{Atom, Bond, BondOrder, Chain, NewAtom, Residue, Structure, StructureBuilder};
pub use units::{Angle, Charge, Energy, Force, Length, Mass, Time, Velocity};

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Errors shared by the core model and format adapters.
#[derive(Debug, Error, Clone, Serialize, Deserialize, PartialEq)]
pub enum MolError {
    #[error("{}", diagnostic.message)]
    Diagnostic { diagnostic: Box<Diagnostic> },
    #[error("{message}")]
    InvalidData { message: String },
    #[error("{path}: {message}")]
    AtPath { path: String, message: String },
    #[error("{0}")]
    Io(String),
    #[error("{0}")]
    Unsupported(String),
}

impl MolError {
    pub fn diagnostic(diagnostic: Diagnostic) -> Self {
        Self::Diagnostic {
            diagnostic: Box::new(diagnostic),
        }
    }

    pub fn invalid(message: impl Into<String>) -> Self {
        Self::InvalidData {
            message: message.into(),
        }
    }

    pub fn at_path(path: impl Into<String>, message: impl Into<String>) -> Self {
        Self::AtPath {
            path: path.into(),
            message: message.into(),
        }
    }

    pub fn io(message: impl Into<String>) -> Self {
        Self::Io(message.into())
    }

    pub fn unsupported(message: impl Into<String>) -> Self {
        Self::Unsupported(message.into())
    }
}

impl From<Diagnostic> for MolError {
    fn from(diagnostic: Diagnostic) -> Self {
        Self::diagnostic(diagnostic)
    }
}

pub type MolResult<T> = Result<T, MolError>;
