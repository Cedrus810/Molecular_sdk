//! GROMACS topology and MDP readers for the declared M03 subset.

mod bonded;
mod materialize;
mod mdp;
mod parse;
mod preprocess;
mod table;
mod writer;

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use mol_core::{AtomId, MolError, MolResult, Structure};
use mol_model::{Hamiltonian, PotentialTerm, Topology, TorsionTable};

use self::preprocess::Preprocessor;

pub use preprocess::GromacsReadOptions;
pub use table::GromacsDihedralTable;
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

/// How a restraint pulls, apart from where to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GromacsRestraintPotential {
    /// Function 1, with one constant for each axis.
    Harmonic {
        force_constants_kj_per_mol_nm2: [f64; 3],
    },
    /// Function 2; see [`PotentialTerm::FlatBottomRestraint`].
    FlatBottom {
        axes: [bool; 3],
        radius_nm: f64,
        inverted: bool,
        force_constant_kj_per_mol_nm2: f64,
    },
}

/// A `[ position_restraints ]` entry. The topology does not say where the atom is
/// held; GROMACS takes that from the file given to `grompp -r`.
#[derive(Debug, Clone, PartialEq)]
pub struct GromacsPositionRestraint {
    pub atom: AtomId,
    pub potential: GromacsRestraintPotential,
    pub source: String,
}

/// A function 8 dihedral. The topology has only the number of its table; GROMACS
/// takes the table from the files given to `mdrun -tableb`.
#[derive(Debug, Clone, PartialEq)]
pub struct GromacsTabulatedDihedral {
    pub atoms: [AtomId; 4],
    pub table: usize,
    pub scale: f64,
    pub source: String,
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
    /// Restraints that are not in `hamiltonian` yet; see
    /// [`Self::apply_position_restraints`].
    pub position_restraints: Vec<GromacsPositionRestraint>,
    /// Dihedrals that are not in `hamiltonian` yet; see
    /// [`Self::apply_dihedral_tables`].
    pub tabulated_dihedrals: Vec<GromacsTabulatedDihedral>,
    pub warnings: Vec<String>,
    pub source_files: Vec<String>,
}

impl GromacsTopology {
    /// Moves the position restraints into the Hamiltonian, holding every atom at
    /// its place in `reference`, in nm and in `[x0, y0, z0, x1, ...]` order.
    pub fn apply_position_restraints(&mut self, reference: &[f64]) -> MolResult<()> {
        if reference.len() != 3 * self.structure.atoms.len() {
            return Err(MolError::invalid(
                "restraint reference and topology atom counts disagree",
            ));
        }
        for restraint in self.position_restraints.drain(..) {
            let start = 3 * restraint.atom.index();
            let atoms = [restraint.atom];
            let reference_nm = [reference[start], reference[start + 1], reference[start + 2]];
            let source = restraint.source;
            self.hamiltonian.terms.push(match restraint.potential {
                GromacsRestraintPotential::Harmonic {
                    force_constants_kj_per_mol_nm2,
                } => PotentialTerm::PositionRestraint {
                    atoms,
                    force_constants_kj_per_mol_nm2,
                    reference_nm,
                    source,
                },
                GromacsRestraintPotential::FlatBottom {
                    axes,
                    radius_nm,
                    inverted,
                    force_constant_kj_per_mol_nm2,
                } => PotentialTerm::FlatBottomRestraint {
                    atoms,
                    axes,
                    radius_nm,
                    inverted,
                    force_constant_kj_per_mol_nm2,
                    reference_nm,
                    source,
                },
            });
        }
        Ok(())
    }

    /// Moves the function 8 dihedrals into the Hamiltonian. `tables` holds the tables
    /// by number; as in `mdrun`, more than are needed may be given.
    pub fn apply_dihedral_tables(
        &mut self,
        tables: &BTreeMap<usize, TorsionTable>,
    ) -> MolResult<()> {
        let mut indexes = BTreeMap::new();
        for dihedral in &self.tabulated_dihedrals {
            if !tables.contains_key(&dihedral.table) {
                return Err(MolError::invalid(format!(
                    "{}: dihedral table {} was not given; its file name ends in _d{}.xvg",
                    dihedral.source, dihedral.table, dihedral.table
                )));
            }
            indexes.insert(dihedral.table, 0);
        }
        for (number, index) in &mut indexes {
            *index = self.hamiltonian.torsion_tables.len();
            self.hamiltonian.torsion_tables.push(tables[number].clone());
        }
        for dihedral in self.tabulated_dihedrals.drain(..) {
            self.hamiltonian
                .terms
                .push(PotentialTerm::DihedralTabulated {
                    atoms: dihedral.atoms,
                    table: indexes[&dihedral.table],
                    scale: dihedral.scale,
                    source: dihedral.source,
                });
        }
        Ok(())
    }

    pub fn apply_mdp(&mut self, mdp: &GromacsMdp) -> MolResult<()> {
        let mode = mdp
            .values
            .get("constraints")
            .map(|value| value.to_ascii_lowercase())
            .unwrap_or_else(|| "none".to_owned());
        match mode.as_str() {
            "none" => {}
            "h-bonds" | "all-bonds" => {
                let mut bond_terms = HashMap::new();
                for term in &self.hamiltonian.terms {
                    if let PotentialTerm::BondHarmonic { atoms, .. } = term {
                        let key = pair_key(atoms[0].index(), atoms[1].index());
                        if bond_terms.insert(key, term).is_some() {
                            return Err(MolError::invalid("duplicate GROMACS harmonic bond term"));
                        }
                    }
                }
                let mut selected = Vec::new();
                for bond in &self.topology.bonds {
                    let first = bond.atoms[0].index();
                    let second = bond.atoms[1].index();
                    let selected_by_mode = mode == "all-bonds"
                        || is_hydrogen(&self.structure.atoms[first])
                        || is_hydrogen(&self.structure.atoms[second]);
                    if !selected_by_mode {
                        continue;
                    }
                    let distance = if let Some(term) = bond_terms.get(&pair_key(first, second)) {
                        let PotentialTerm::BondHarmonic { equilibrium, .. } = term else {
                            unreachable!()
                        };
                        *equilibrium
                    } else if let Some(constraint) =
                        self.topology.constraints.iter().find(|constraint| {
                            pair_key(constraint.atoms[0].index(), constraint.atoms[1].index())
                                == pair_key(first, second)
                        })
                    {
                        constraint.distance
                    } else {
                        return Err(MolError::invalid(format!(
                            "GROMACS constrained bond {}-{} has no harmonic term or explicit constraint",
                            first + 1,
                            second + 1
                        )));
                    };
                    selected.push((pair_key(first, second), distance));
                }

                let mut constraints = self
                    .topology
                    .constraints
                    .iter()
                    .map(|constraint| {
                        (
                            pair_key(constraint.atoms[0].index(), constraint.atoms[1].index()),
                            constraint.distance,
                        )
                    })
                    .collect::<HashMap<_, _>>();
                for (key, distance) in &selected {
                    if let Some(existing) = constraints.get(key) {
                        if (existing.as_nm() - distance.as_nm()).abs() > 1.0e-9 {
                            return Err(MolError::invalid(
                                "GROMACS bond and explicit constraint distances disagree",
                            ));
                        }
                    } else {
                        constraints.insert(*key, *distance);
                    }
                }
                let selected = selected
                    .into_iter()
                    .map(|(key, _)| key)
                    .collect::<std::collections::HashSet<_>>();
                self.hamiltonian.terms.retain(|term| match term {
                    PotentialTerm::BondHarmonic { atoms, .. } => {
                        !selected.contains(&pair_key(atoms[0].index(), atoms[1].index()))
                    }
                    _ => true,
                });
                let mut additions = Vec::new();
                for bond in &self.topology.bonds {
                    let key = pair_key(bond.atoms[0].index(), bond.atoms[1].index());
                    if !selected.contains(&key)
                        || self.topology.constraints.iter().any(|constraint| {
                            pair_key(constraint.atoms[0].index(), constraint.atoms[1].index())
                                == key
                        })
                    {
                        continue;
                    }
                    let distance = constraints
                        .get(&key)
                        .copied()
                        .ok_or_else(|| MolError::invalid("missing GROMACS constraint distance"))?;
                    additions.push((bond.atoms[0], bond.atoms[1], distance));
                }
                for (first, second, distance) in additions {
                    self.topology.add_constraint(first, second, distance)?;
                }
                self.warnings.push(format!(
                    "constraints={mode} converted {} bond(s) into explicit constraints",
                    selected.len()
                ));
            }
            "h-angles" | "all-angles" => {
                return Err(MolError::unsupported(
                    "GROMACS angle constraints are outside the declared subset",
                ));
            }
            value => {
                return Err(MolError::invalid(format!(
                    "unsupported GROMACS constraints value {value}"
                )));
            }
        }
        self.hamiltonian.settings = mdp.settings.clone();
        self.warnings.extend(mdp.warnings.iter().cloned());
        Ok(())
    }
}

fn pair_key(first: usize, second: usize) -> (usize, usize) {
    (first.min(second), first.max(second))
}

fn is_hydrogen(atom: &mol_core::Atom) -> bool {
    atom.element
        .as_deref()
        .is_some_and(|element| element.eq_ignore_ascii_case("H"))
        || atom.name.to_ascii_uppercase().starts_with('H')
        || atom
            .mass
            .is_some_and(|mass| (0.5..=1.5).contains(&mass.as_da()))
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
        materialize::expand(raw, max_nonbonded_pairs, max_atoms)
    }
}

pub use mdp::GromacsMdp;
