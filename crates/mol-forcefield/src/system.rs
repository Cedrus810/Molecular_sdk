//! The parts of assignment that do not depend on how rules find their atoms.

use std::collections::{HashMap, HashSet};

use mol_core::{AtomId, Length, MolResult, Structure};
use mol_model::{
    BoundaryCondition, CmapGrid, CombinationRule, ForceSwitch, Hamiltonian, LjParameters,
    LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PotentialSwitch, PotentialTerm,
    SimulationSettings, TopologyBuilder,
};

use crate::assign::Assignment;
use crate::report::AssignmentReport;

pub(crate) struct LjType {
    pub sigma_nm: f64,
    pub epsilon_kj_per_mol: f64,
    pub sigma14_nm: f64,
    pub epsilon14_kj_per_mol: f64,
}

pub(crate) struct Nonbonded {
    pub charges_e: Vec<f64>,
    /// One index per atom into `types`.
    pub type_indexes: Vec<usize>,
    pub types: Vec<LjType>,
    /// Pairs that do not follow the combination rule, lower type first.
    pub overrides: HashMap<(usize, usize), LjParameters>,
    pub charge_scale_14: f64,
    pub lj_scale_14: f64,
    pub source: &'static str,
}

/// A structure with its bonded terms, before the nonbonded ones.
pub(crate) struct System {
    pub structure: Structure,
    pub topology: TopologyBuilder,
    pub terms: Vec<PotentialTerm>,
    pub cmap_grids: Vec<CmapGrid>,
    pub report: AssignmentReport,
}

impl System {
    /// Adds exclusions, 1-4 pairs, and the pair table. `sites` holds each
    /// virtual site with the atom whose exclusions it shares.
    pub fn finish(
        mut self,
        adjacency: &[Vec<usize>],
        sites: &[(usize, usize)],
        nonbonded: &Nonbonded,
    ) -> MolResult<Assignment> {
        let types = &nonbonded.types;
        let (charge_scale, lj_scale) = (nonbonded.charge_scale_14, nonbonded.lj_scale_14);
        let ids = self
            .structure
            .atoms
            .iter()
            .map(|atom| atom.id)
            .collect::<Vec<_>>();
        let (excluded, separated) = near_pairs(adjacency, sites);
        for [first, second] in excluded {
            self.topology.add_exclusion(ids[first], ids[second])?;
        }
        let lj = PairwiseNonbonded::build_table(types.len(), |low, high| {
            let [first, second] = [&types[low], &types[high]];
            Ok(nonbonded
                .overrides
                .get(&(low, high))
                .copied()
                .unwrap_or_else(|| {
                    mix(
                        [first.sigma_nm, second.sigma_nm],
                        [first.epsilon_kj_per_mol, second.epsilon_kj_per_mol],
                    )
                }))
        })?;
        for [first, second] in separated {
            let own = [first, second].map(|atom| nonbonded.type_indexes[atom]);
            let key = (own[0].min(own[1]), own[0].max(own[1]));
            let pair = nonbonded.overrides.get(&key).copied().unwrap_or_else(|| {
                mix(
                    own.map(|index| types[index].sigma14_nm),
                    own.map(|index| types[index].epsilon14_kj_per_mol),
                )
            });
            let epsilon = pair.epsilon_kj_per_mol * lj_scale;
            let product = nonbonded.charges_e[first] * nonbonded.charges_e[second] * charge_scale;
            let source = format!("1-4 pair scaled by {charge_scale} and {lj_scale}");
            let atoms = [ids[first], ids[second]];
            let has_sigma = pair.sigma.as_nm() > 0.0;
            self.topology.add_exception_with_parameters(
                atoms[0],
                atoms[1],
                charge_scale,
                lj_scale,
                Some(product),
                has_sigma.then_some(pair.sigma),
                has_sigma.then_some(epsilon),
            )?;
            if epsilon != 0.0 {
                self.terms.push(PotentialTerm::NonbondedLj126 {
                    atoms,
                    sigma: pair.sigma,
                    epsilon_kj_per_mol: epsilon,
                    source: source.clone(),
                });
            }
            if product != 0.0 {
                self.terms.push(PotentialTerm::NonbondedCoulomb {
                    atoms,
                    charge_product_e2: product,
                    source,
                });
            }
        }

        let topology = self.topology.build();
        let pairwise = PairwiseNonbonded {
            charges_e: nonbonded.charges_e.clone(),
            type_indexes: nonbonded.type_indexes.clone(),
            type_count: types.len(),
            lj,
            excluded: PairwiseNonbonded::excluded_pairs(&topology),
            source: nonbonded.source.to_owned(),
        };
        let hamiltonian = Hamiltonian {
            terms: self.terms,
            cmap_grids: self.cmap_grids,
            torsion_tables: Vec::new(),
            pairwise: (!ids.is_empty()).then_some(pairwise),
            nonbonded: NonbondedRules {
                combination_rule: CombinationRule::LorentzBerthelot,
                charge_scale_12: 0.0,
                charge_scale_13: 0.0,
                charge_scale_14: charge_scale,
                lj_scale_12: 0.0,
                lj_scale_13: 0.0,
                lj_scale_14: lj_scale,
            },
            settings: SimulationSettings {
                boundary: BoundaryCondition::NonPeriodic,
                long_range_electrostatics: LongRangeElectrostatics::None,
                cutoff: None,
                pme: None,
                force_switch: ForceSwitch::None,
                lj_potential_switch: PotentialSwitch::None,
                coulomb_potential_switch: PotentialSwitch::None,
                switch_distance: None,
                dielectric_constant: None,
                reaction_field_dielectric_constant: None,
            },
        };
        topology.validate(&self.structure)?;
        hamiltonian.validate(&self.structure)?;
        Ok(Assignment {
            structure: self.structure,
            topology,
            hamiltonian,
            report: self.report,
        })
    }
}

/// Every pair of neighbors around each atom, with the lower end first.
pub(crate) fn angles(adjacency: &[Vec<usize>]) -> Vec<[usize; 3]> {
    let mut angles = Vec::new();
    for (center, neighbors) in adjacency.iter().enumerate() {
        for (index, first) in neighbors.iter().enumerate() {
            for second in &neighbors[index + 1..] {
                angles.push([*first.min(second), center, *first.max(second)]);
            }
        }
    }
    angles.sort_unstable();
    angles
}

/// Every chain of four distinct bonded atoms, with the lower end first.
pub(crate) fn propers(adjacency: &[Vec<usize>], angles: &[[usize; 3]]) -> Vec<[usize; 4]> {
    let mut unique = HashSet::new();
    for angle in angles {
        for [first, second, third] in [*angle, [angle[2], angle[1], angle[0]]] {
            for fourth in &adjacency[third] {
                if *fourth != first && *fourth != second {
                    unique.insert(forward([first, second, third, *fourth]));
                }
            }
        }
    }
    let mut propers = unique.into_iter().collect::<Vec<_>>();
    propers.sort_unstable();
    propers
}

/// Reverses a chain of atoms when its last atom is the lower end.
pub(crate) fn forward<const N: usize>(mut atoms: [usize; N]) -> [usize; N] {
    if atoms.first() > atoms.last() {
        atoms.reverse();
    }
    atoms
}

fn mix(sigma_nm: [f64; 2], epsilon: [f64; 2]) -> LjParameters {
    LjParameters::new(
        Length::new(0.5 * (sigma_nm[0] + sigma_nm[1])),
        (epsilon[0] * epsilon[1]).sqrt(),
    )
}

pub(crate) fn triples(neighbors: &[usize]) -> Vec<[usize; 3]> {
    let mut result = Vec::new();
    for (index, first) in neighbors.iter().enumerate() {
        for (offset, second) in neighbors[index + 1..].iter().enumerate() {
            for third in &neighbors[index + offset + 2..] {
                result.push([*first, *second, *third]);
            }
        }
    }
    result
}

/// Sorted neighbors of every atom.
pub(crate) fn adjacency(structure: &Structure) -> Vec<Vec<usize>> {
    let mut adjacency = vec![Vec::new(); structure.atoms.len()];
    for bond in &structure.bonds {
        adjacency[bond.first.index()].push(bond.second.index());
        adjacency[bond.second.index()].push(bond.first.index());
    }
    for neighbors in &mut adjacency {
        neighbors.sort_unstable();
    }
    adjacency
}

/// AMBER and CHARMM topologies bond the two hydrogens of water to keep it rigid.
/// Such a bond is not chemistry and appears in no template.
pub(crate) fn without_rigidity_bonds(structure: &Structure) -> Structure {
    let adjacency = adjacency(structure);
    let hydrogen = |atom: AtomId| {
        structure.atoms[atom.index()]
            .element
            .as_deref()
            .is_some_and(|element| element.eq_ignore_ascii_case("H"))
    };
    let mut structure = structure.clone();
    let bonds = std::mem::take(&mut structure.bonds);
    structure.bonds = bonds
        .into_iter()
        .filter(|bond| {
            !(hydrogen(bond.first)
                && hydrogen(bond.second)
                && adjacency[bond.first.index()]
                    .iter()
                    .any(|other| adjacency[bond.second.index()].contains(other)))
        })
        .collect();
    for (index, bond) in structure.bonds.iter_mut().enumerate() {
        // Fewer bonds than before, so the index still fits.
        if let Some(id) = mol_core::BondId::from_index(index) {
            bond.id = id;
        }
    }
    structure
}

type Pairs = Vec<[usize; 2]>;

/// Pairs up to two bonds apart, and pairs exactly three bonds apart. A virtual
/// site counts as bonded to its reference atom and to that atom's neighbors.
fn near_pairs(adjacency: &[Vec<usize>], sites: &[(usize, usize)]) -> (Pairs, Pairs) {
    let mut graph = adjacency
        .iter()
        .map(|neighbors| neighbors.iter().copied().collect::<HashSet<_>>())
        .collect::<Vec<_>>();
    for (site, reference) in sites {
        let around = graph[*reference]
            .iter()
            .copied()
            .chain([*reference])
            .filter(|atom| atom != site)
            .collect::<Vec<_>>();
        for atom in around {
            graph[*site].insert(atom);
            graph[atom].insert(*site);
        }
    }
    let mut excluded = Vec::new();
    let mut separated = Vec::new();
    let mut distance = HashMap::new();
    for start in 0..graph.len() {
        distance.clear();
        distance.insert(start, 0);
        let mut front = vec![start];
        for step in 1..=3 {
            let mut next = Vec::new();
            for atom in &front {
                for other in &graph[*atom] {
                    if let std::collections::hash_map::Entry::Vacant(entry) = distance.entry(*other)
                    {
                        entry.insert(step);
                        next.push(*other);
                    }
                }
            }
            for other in &next {
                if *other > start {
                    let list = if step < 3 {
                        &mut excluded
                    } else {
                        &mut separated
                    };
                    list.push([start, *other]);
                }
            }
            front = next;
        }
    }
    excluded.sort_unstable();
    separated.sort_unstable();
    (excluded, separated)
}
