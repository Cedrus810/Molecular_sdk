//! GROMACS topology and MDP readers for the declared M03 subset.

mod bonded;
mod materialize;
mod mdp;
mod parse;
mod preprocess;
mod writer;

use std::path::Path;

use mol_core::{MolError, MolResult, Structure};
use mol_model::{Hamiltonian, Topology};

use self::preprocess::Preprocessor;

pub use preprocess::GromacsReadOptions;
pub use writer::{GromacsSystem, GromacsSystemWriter, GromacsWriteSummary};

#[derive(Debug, Clone, PartialEq)]
pub struct GromacsDefaults {
    pub nonbonded_function: u32,
    pub combination_rule: u32,
    pub gen_pairs: bool,
    pub fudge_lj: f64,
    pub fudge_qq: f64,
    pub source: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GromacsAtomType {
    pub name: String,
    pub bonded_type: Option<String>,
    pub atomic_number: Option<u16>,
    pub mass: f64,
    pub charge: f64,
    pub v: f64,
    pub w: f64,
    pub source: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GromacsMoleculeInstance {
    pub name: String,
    pub count: usize,
    pub atom_offset: usize,
    pub atom_count: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GromacsTopology {
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub system_name: Option<String>,
    pub defaults: GromacsDefaults,
    pub atom_types: Vec<GromacsAtomType>,
    pub molecule_instances: Vec<GromacsMoleculeInstance>,
    pub warnings: Vec<String>,
    pub source_files: Vec<String>,
}

impl GromacsTopology {
    pub fn apply_mdp(&mut self, mdp: &GromacsMdp) {
        self.hamiltonian.settings = mdp.settings.clone();
        self.warnings.extend(mdp.warnings.iter().cloned());
    }
}

#[derive(Debug, Clone, Default)]
pub struct GromacsTopologyReader;

impl GromacsTopologyReader {
    pub fn read_path(
        path: impl AsRef<Path>,
        options: GromacsReadOptions,
    ) -> MolResult<GromacsTopology> {
        let path = path.as_ref();
        let max_nonbonded_pairs = options.max_nonbonded_pairs;
        let max_atoms = options.max_atoms;
        let mut preprocessor = Preprocessor::new(options)?;
        let lines = preprocessor.process(path)?;
        let raw = parse::parse(&lines)?;
        // grompp then permutes improper atoms the way LEaP does, which changes the
        // energy of impropers that are not exactly planar.
        if preprocessor.is_defined("_FF_AMBER_LEAP_ATOM_REORDERING")
            && raw.molecules.iter().any(|molecule| {
                molecule
                    .dihedrals
                    .iter()
                    .any(|dihedral| dihedral.kind == parse::RawDihedralKind::Improper)
            })
        {
            return Err(MolError::unsupported(
                "GROMACS force fields with LEaP improper reordering are not supported",
            ));
        }
        materialize::expand(raw, max_nonbonded_pairs, max_atoms)
    }
}

pub use mdp::GromacsMdp;
