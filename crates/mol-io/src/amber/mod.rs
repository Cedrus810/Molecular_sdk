//! AMBER prmtop/inpcrd readers for the declared M05 subset.

mod inpcrd;
mod prmtop;
mod writer;

use std::path::Path;

use mol_core::{Cell, MolResult, Periodicity, CELL_MATCH_TOLERANCE_NM};

use self::prmtop::AmberTopologyData;

pub use inpcrd::AmberCoordinates;
pub use prmtop::AmberTopologyData as AmberTopology;
pub use writer::{AmberInpcrdWriter, AmberSystemWriter, AmberTopologyWriter, AmberWriteSummary};

#[derive(Debug, Clone)]
pub struct AmberReadOptions {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_terms: usize,
    pub max_nonbonded_pairs: usize,
}

impl Default for AmberReadOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
            max_atoms: 1_000_000,
            max_terms: 2_000_000,
            max_nonbonded_pairs: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct AmberSystem {
    pub topology: AmberTopologyData,
    pub coordinates: AmberCoordinates,
}

#[derive(Debug, Clone, Default)]
pub struct AmberTopologyReader;

impl AmberTopologyReader {
    pub fn read_path(
        path: impl AsRef<Path>,
        options: AmberReadOptions,
    ) -> MolResult<AmberTopologyData> {
        prmtop::read_path(path.as_ref(), options)
    }
}

#[derive(Debug, Clone, Default)]
pub struct AmberInpcrdReader;

impl AmberInpcrdReader {
    pub fn read_path(
        path: impl AsRef<Path>,
        expected_atoms: Option<usize>,
        options: AmberReadOptions,
    ) -> MolResult<AmberCoordinates> {
        inpcrd::read_path(path.as_ref(), expected_atoms, options)
    }
}

#[derive(Debug, Clone, Default)]
pub struct AmberSystemReader;

impl AmberSystemReader {
    pub fn read_paths(
        topology_path: impl AsRef<Path>,
        coordinate_path: impl AsRef<Path>,
        options: AmberReadOptions,
    ) -> MolResult<AmberSystem> {
        let mut topology = AmberTopologyReader::read_path(topology_path, options.clone())?;
        let mut coordinates = AmberInpcrdReader::read_path(
            coordinate_path,
            Some(topology.structure.atoms.len()),
            options,
        )?;
        if let Some(coordinate_cell) = coordinates.frame.cell() {
            if let Some(topology_cell) = topology.cell {
                let different = topology_cell
                    .vectors
                    .iter()
                    .flatten()
                    .zip(coordinate_cell.vectors.iter().flatten())
                    .any(|(left, right)| (left - right).abs() > 0.0);
                let matches = topology_cell
                    .vectors
                    .iter()
                    .flatten()
                    .zip(coordinate_cell.vectors.iter().flatten())
                    .all(|(left, right)| (left - right).abs() <= CELL_MATCH_TOLERANCE_NM);
                if !matches {
                    // Constant-pressure runs change the box but not the prmtop, and
                    // AMBER itself starts from the coordinate file.
                    topology.cell = Some(*coordinate_cell);
                    topology.warnings.push(
                        "prmtop and inpcrd cells differ; using the inpcrd cell, as AMBER does"
                            .to_owned(),
                    );
                } else if different {
                    coordinates.frame.set_cell(Some(topology_cell))?;
                    topology.warnings.push(
                        "prmtop and inpcrd cells differ within file precision; using the prmtop cell"
                            .to_owned(),
                    );
                }
            } else {
                topology.cell = Some(*coordinate_cell);
                topology.hamiltonian.settings.boundary = mol_model::BoundaryCondition::Periodic;
            }
        }
        Ok(AmberSystem {
            topology,
            coordinates,
        })
    }
}

/// Builds a periodic cell with `a` along x and `b` in the xy plane, from lengths
/// in nm and angles in radians.
pub fn cell_from_lengths_angles(lengths_nm: [f64; 3], angles_rad: [f64; 3]) -> MolResult<Cell> {
    if lengths_nm
        .iter()
        .any(|value| !value.is_finite() || *value <= 0.0)
        || angles_rad
            .iter()
            .any(|value| !value.is_finite() || *value <= 0.0 || *value >= std::f64::consts::PI)
    {
        return Err(mol_core::MolError::invalid(
            "box lengths and angles are invalid",
        ));
    }
    let [a, b, c] = lengths_nm;
    let [alpha, beta, gamma] = angles_rad;
    let sin_gamma = gamma.sin();
    if sin_gamma.abs() <= 1.0e-12 {
        return Err(mol_core::MolError::invalid("box gamma angle is degenerate"));
    }
    let bx = b * gamma.cos();
    let by = b * sin_gamma;
    let cx = c * beta.cos();
    let cy = c * (alpha.cos() - beta.cos() * gamma.cos()) / sin_gamma;
    let zero_tolerance = 1.0e-12;
    let bx = if bx.abs() <= zero_tolerance * b {
        0.0
    } else {
        bx
    };
    let cx = if cx.abs() <= zero_tolerance * c {
        0.0
    } else {
        cx
    };
    let cy = if cy.abs() <= zero_tolerance * c {
        0.0
    } else {
        cy
    };
    let cz_squared = c * c - cx * cx - cy * cy;
    let tolerance = 1.0e-12 * c * c;
    if cz_squared <= tolerance {
        return Err(mol_core::MolError::invalid(
            "box lengths and angles produce a singular cell",
        ));
    }
    Cell::new(
        [[a, 0.0, 0.0], [bx, by, 0.0], [cx, cy, cz_squared.sqrt()]],
        [Periodicity::Periodic; 3],
    )
}
