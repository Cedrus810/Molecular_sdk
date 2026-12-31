//! H5MD 1.x adapter for a single particle group.
//!
//! Positions define the frames. Velocities and forces have their own steps and
//! join the frame whose step they share.

mod reader;
mod structure;
#[cfg(test)]
mod tests;
mod units;
mod writer;

pub use reader::H5mdReader;
pub use writer::{H5mdPrecision, H5mdWriter};

use hdf5::types::VarLenUnicode;
use hdf5::Container;
use mol_core::{Diagnostic, DiagnosticCode, MolError, MolResult};

fn h5_error(error: impl std::fmt::Display, path: &str) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, error.to_string())
            .with_dataset_path(path)
            .with_field("h5md"),
    )
}

/// Reads fixed-length or variable-length strings.
fn read_strings(container: &Container, path: &str) -> MolResult<Vec<String>> {
    let values: Vec<VarLenUnicode> = container
        .read_raw()
        .map_err(|error| h5_error(error, path))?;
    values.iter().map(|value| checked(value, path)).collect()
}

/// The HDF5 library hands out the bytes of a file as text without looking at them.
fn checked(value: &VarLenUnicode, path: &str) -> MolResult<String> {
    std::str::from_utf8(value.as_bytes())
        .map(str::to_owned)
        .map_err(|_| h5_error("a string is not valid UTF-8", path))
}
