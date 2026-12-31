//! Undirected atom connectivity used to identify and rebuild molecules.

use mol_core::{AtomId, MolError, MolResult, Structure};
use mol_model::Topology;

/// Adjacency lists over atoms, stored in compressed form.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Connectivity {
    offsets: Vec<usize>,
    neighbors: Vec<AtomId>,
}

impl Connectivity {
    /// Builds connectivity from atom pairs. Repeated pairs are merged.
    pub fn from_pairs(
        atom_count: usize,
        pairs: impl IntoIterator<Item = (AtomId, AtomId)>,
    ) -> MolResult<Self> {
        let mut edges = Vec::new();
        for (first, second) in pairs {
            if first.index() >= atom_count || second.index() >= atom_count {
                return Err(MolError::invalid("connectivity atom is out of bounds"));
            }
            if first == second {
                return Err(MolError::invalid(
                    "connectivity cannot link an atom to itself",
                ));
            }
            edges.push((first, second));
            edges.push((second, first));
        }
        edges.sort_unstable();
        edges.dedup();
        let mut offsets = vec![0_usize; atom_count + 1];
        for (first, _) in &edges {
            offsets[first.index() + 1] += 1;
        }
        for index in 0..atom_count {
            offsets[index + 1] += offsets[index];
        }
        Ok(Self {
            offsets,
            neighbors: edges.into_iter().map(|(_, second)| second).collect(),
        })
    }

    /// Uses the chemical bonds of a structure.
    pub fn from_structure(structure: &Structure) -> MolResult<Self> {
        Self::from_pairs(
            structure.atoms.len(),
            structure.bonds.iter().map(|bond| (bond.first, bond.second)),
        )
    }

    /// Uses chemical bonds together with topology bonds, constraints, and
    /// virtual-site parents, so rigid waters without bond terms stay connected.
    pub fn from_system(structure: &Structure, topology: &Topology) -> MolResult<Self> {
        let sites = topology
            .virtual_sites
            .iter()
            .flat_map(|site| site.parents.iter().map(|parent| (site.atom, *parent)));
        Self::from_pairs(
            structure.atoms.len(),
            structure
                .bonds
                .iter()
                .map(|bond| (bond.first, bond.second))
                .chain(
                    topology
                        .bonds
                        .iter()
                        .map(|term| (term.atoms[0], term.atoms[1])),
                )
                .chain(
                    topology
                        .constraints
                        .iter()
                        .map(|term| (term.atoms[0], term.atoms[1])),
                )
                .chain(sites),
        )
    }

    pub fn atom_count(&self) -> usize {
        self.offsets.len() - 1
    }

    /// Neighbors in ascending atom order.
    pub fn neighbors(&self, atom: AtomId) -> &[AtomId] {
        &self.neighbors[self.offsets[atom.index()]..self.offsets[atom.index() + 1]]
    }

    /// Connected components. Molecules are ordered by their lowest atom and
    /// atoms within a molecule are ascending; isolated atoms form molecules.
    pub fn molecules(&self) -> Vec<Vec<AtomId>> {
        let mut visited = vec![false; self.atom_count()];
        let mut molecules = Vec::new();
        for start in 0..self.atom_count() {
            if visited[start] {
                continue;
            }
            visited[start] = true;
            let mut molecule = vec![atom_id(start)];
            let mut cursor = 0;
            while cursor < molecule.len() {
                for neighbor in self.neighbors(molecule[cursor]) {
                    if !visited[neighbor.index()] {
                        visited[neighbor.index()] = true;
                        molecule.push(*neighbor);
                    }
                }
                cursor += 1;
            }
            molecule.sort_unstable();
            molecules.push(molecule);
        }
        molecules
    }
}

/// Atom counts are bounded by `AtomId` when structures are built.
pub(super) fn atom_id(index: usize) -> AtomId {
    AtomId::from_raw(index as u32)
}
