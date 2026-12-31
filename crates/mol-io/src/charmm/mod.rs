//! CHARMM PSF, parameter, and coordinate readers for the declared P4 subset.

mod crd;
mod materialize;
mod parameters;
mod psf;

pub use crd::CharmmCrdReader;
pub use materialize::CharmmSystemReader;
use mol_core::MolResult;

#[derive(Debug, Clone)]
pub struct CharmmReadOptions {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_terms: usize,
    pub max_nonbonded_pairs: usize,
}

impl Default for CharmmReadOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
            max_atoms: 1_000_000,
            max_terms: 2_000_000,
            max_nonbonded_pairs: 1_000_000,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CharmmSystem {
    pub structure: mol_core::Structure,
    pub topology: mol_model::Topology,
    pub hamiltonian: mol_model::Hamiltonian,
    pub coordinates: mol_core::Frame,
    pub warnings: Vec<String>,
}

pub(crate) fn read_text(path: &std::path::Path, limit: usize) -> MolResult<String> {
    let metadata = std::fs::metadata(path).map_err(|error| {
        mol_core::MolError::invalid(format!("cannot stat {}: {error}", path.display()))
    })?;
    if metadata.len() > limit as u64 {
        return Err(mol_core::MolError::invalid(format!(
            "{} exceeds the {limit}-byte input limit",
            path.display()
        )));
    }
    std::fs::read_to_string(path).map_err(|error| {
        mol_core::MolError::invalid(format!("cannot read {}: {error}", path.display()))
    })
}
