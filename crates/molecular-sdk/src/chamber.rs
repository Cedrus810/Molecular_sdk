//! CHARMM 1-4 parameters in the form that CHAMBER prmtop files store.

use std::collections::HashMap;

use mol_core::{MolError, MolResult};
use mol_model::{Hamiltonian, PairwiseNonbonded, PotentialTerm, Topology};

/// LJ parameters agree when the nine digits of a prmtop file would.
const RELATIVE_TOLERANCE: f64 = 1.0e-8;

type Pair = (usize, usize);

pub(crate) fn is_charmm(hamiltonian: &Hamiltonian) -> bool {
    hamiltonian.terms.iter().any(|term| {
        matches!(
            term,
            PotentialTerm::UreyBradley { .. } | PotentialTerm::ImproperHarmonic { .. }
        )
    })
}

fn pair(first: usize, second: usize) -> Pair {
    (first.min(second), first.max(second))
}

fn same(first: (f64, f64), second: (f64, f64)) -> bool {
    let close = |a: f64, b: f64| (a - b).abs() <= RELATIVE_TOLERANCE * a.abs().max(b.abs());
    close(first.1, second.1) && (first.1 == 0.0 || close(first.0, second.0))
}

/// States the LJ parameters in effect for every 1-4 pair, and splits atom types
/// until each type pair has a single set of them.
///
/// Splitting is needed after formats that identify types by their ordinary LJ
/// parameters: CHARMM types may agree in those and differ in the 1-4 ones.
pub(crate) fn prepare_exceptions(
    topology: &mut Topology,
    hamiltonian: &mut Hamiltonian,
) -> MolResult<()> {
    let mut effective = HashMap::<Pair, (mol_core::Length, f64)>::new();
    for term in &hamiltonian.terms {
        if let PotentialTerm::NonbondedLj126 {
            atoms: [first, second],
            sigma,
            epsilon_kj_per_mol,
            ..
        } = term
        {
            effective.insert(
                pair(first.index(), second.index()),
                (*sigma, *epsilon_kj_per_mol),
            );
        }
    }
    let mut observed = Vec::with_capacity(topology.exceptions.len());
    for exception in &mut topology.exceptions {
        let atoms = (exception.first.index(), exception.second.index());
        let value = effective.get(&pair(atoms.0, atoms.1)).copied();
        exception.lj_sigma = value.map(|(sigma, _)| sigma);
        exception.lj_epsilon_kj_per_mol = value.map(|(_, epsilon)| epsilon);
        exception.lj_scale = 1.0;
        observed.push((
            atoms,
            value.map_or((0.0, 0.0), |(sigma, epsilon)| (sigma.as_nm(), epsilon)),
        ));
    }
    let pairwise = hamiltonian
        .pairwise
        .as_mut()
        .ok_or_else(|| MolError::invalid("CHARMM systems require nonbonded parameters"))?;
    let original = pairwise.type_indexes.clone();
    let types = split_types(&original, pairwise.type_count, &observed);
    if types.count == pairwise.type_count {
        return Ok(());
    }
    let table = pairwise.lj.clone();
    pairwise.lj = PairwiseNonbonded::build_table(types.count, |low, high| {
        Ok(table[PairwiseNonbonded::table_index(types.origin[low], types.origin[high])])
    })?;
    pairwise.type_count = types.count;
    pairwise.type_indexes = types.indexes;
    Ok(())
}

struct Types {
    indexes: Vec<usize>,
    count: usize,
    /// Original type of each new type.
    origin: Vec<usize>,
}

fn split_types(original: &[usize], count: usize, observed: &[(Pair, (f64, f64))]) -> Types {
    let mut partners = vec![Vec::new(); original.len()];
    for ((first, second), value) in observed {
        partners[*first].push((*second, *value));
        partners[*second].push((*first, *value));
    }
    let mut types = Types {
        indexes: original.to_vec(),
        count,
        origin: (0..count).collect(),
    };
    // Each pass only splits types, so this ends with at most one type per atom.
    loop {
        let previous = types.indexes.clone();
        // Values seen by the atoms of each type, by partner type.
        let mut seen = vec![HashMap::<usize, (f64, f64)>::new(); types.count];
        // Types that atoms of a type were moved to because their values differ.
        let mut successors = vec![Vec::new(); types.count];
        for atom in 0..previous.len() {
            let own = previous[atom];
            let fits = |seen: &HashMap<usize, (f64, f64)>| {
                partners[atom].iter().all(|(partner, value)| {
                    seen.get(&previous[*partner])
                        .is_none_or(|known| same(*known, *value))
                })
            };
            let target = std::iter::once(own)
                .chain(successors[own].iter().copied())
                .find(|candidate| fits(&seen[*candidate]))
                .unwrap_or_else(|| {
                    let new = types.count;
                    types.count += 1;
                    types.origin.push(types.origin[own]);
                    seen.push(HashMap::new());
                    successors.push(Vec::new());
                    successors[own].push(new);
                    new
                });
            types.indexes[atom] = target;
            for (partner, value) in &partners[atom] {
                seen[target].entry(previous[*partner]).or_insert(*value);
            }
        }
        if types.indexes == previous {
            return types;
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn types_split_only_where_their_1_4_parameters_differ() {
        // Atoms 0-3 share a type. Pairs with atom 4 need two different values.
        let observed = [
            ((0, 4), (0.3, 1.0)),
            ((1, 4), (0.3, 1.0)),
            ((2, 4), (0.2, 0.5)),
        ];
        let types = split_types(&[0, 0, 0, 0, 1], 2, &observed);
        assert_eq!(types.count, 3);
        assert_eq!(types.origin, [0, 1, 0]);
        assert_eq!(types.indexes, [0, 0, 2, 0, 1]);

        let same = split_types(&[0, 0, 0, 0, 1], 2, &observed[..2]);
        assert_eq!(same.indexes, [0, 0, 0, 0, 1]);
    }

    #[test]
    fn splitting_spreads_to_partners() {
        // One type everywhere; every pair has its own value.
        let observed = [
            ((0, 1), (0.3, 1.0)),
            ((2, 3), (0.3, 2.0)),
            ((1, 2), (0.3, 3.0)),
        ];
        let types = split_types(&[0; 4], 1, &observed);
        let mut table = HashMap::new();
        for ((first, second), value) in observed {
            let key = pair(types.indexes[first], types.indexes[second]);
            assert!(table.insert(key, value).is_none_or(|known| known == value));
        }
    }
}
