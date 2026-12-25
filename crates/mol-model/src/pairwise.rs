//! Ordinary nonbonded interactions described by per-atom parameters.

use mol_core::{AtomId, Length, MolError, MolResult};
use serde::{Deserialize, Serialize};

use crate::topology::Topology;

/// Lennard-Jones 12-6 parameters of one atom-type pair.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LjParameters {
    /// May be zero only when `epsilon_kj_per_mol` is zero.
    pub sigma: Length,
    pub epsilon_kj_per_mol: f64,
}

impl LjParameters {
    pub fn new(sigma: Length, epsilon_kj_per_mol: f64) -> Self {
        Self {
            sigma,
            epsilon_kj_per_mol,
        }
    }
}

/// LJ126 and Coulomb interactions between every atom pair not in `excluded`.
///
/// Storage grows with the number of atoms, not pairs. Exceptions such as 1-4
/// pairs are listed in `excluded` and appear as explicit potential terms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PairwiseNonbonded {
    /// One charge per atom, in elementary charges.
    pub charges_e: Vec<f64>,
    /// One index per atom into the atom types of `lj`.
    pub type_indexes: Vec<usize>,
    pub type_count: usize,
    /// Mixed parameters per type pair, ordered by [`Self::table_index`].
    pub lj: Vec<LjParameters>,
    /// Pairs left out of the sum, each with the lower atom first, sorted.
    pub excluded: Vec<[AtomId; 2]>,
    pub source: String,
}

impl PairwiseNonbonded {
    /// Position of a type pair in `lj`: rows of a lower triangle, symmetric.
    pub fn table_index(first_type: usize, second_type: usize) -> usize {
        let (low, high) = (first_type.min(second_type), first_type.max(second_type));
        high * (high + 1) / 2 + low
    }

    /// Builds the type-pair table by calling `mix(low, high)` for each entry.
    pub fn build_table(
        type_count: usize,
        mut mix: impl FnMut(usize, usize) -> MolResult<LjParameters>,
    ) -> MolResult<Vec<LjParameters>> {
        let mut table = Vec::with_capacity(type_count * (type_count + 1) / 2);
        for high in 0..type_count {
            for low in 0..=high {
                table.push(mix(low, high)?);
            }
        }
        Ok(table)
    }

    /// Excluded and exception pairs of a topology in the order `excluded` needs.
    pub fn excluded_pairs(topology: &Topology) -> Vec<[AtomId; 2]> {
        let mut pairs = topology
            .exclusions
            .iter()
            .map(|pair| (pair.first, pair.second))
            .chain(
                topology
                    .exceptions
                    .iter()
                    .map(|pair| (pair.first, pair.second)),
            )
            .map(|(first, second)| [first.min(second), first.max(second)])
            .collect::<Vec<_>>();
        pairs.sort_unstable();
        pairs.dedup();
        pairs
    }

    /// LJ parameters between two atom types.
    pub fn lj_parameters(&self, first_type: usize, second_type: usize) -> Option<LjParameters> {
        self.lj
            .get(Self::table_index(first_type, second_type))
            .copied()
    }

    pub fn validate(&self, atom_count: usize) -> MolResult<()> {
        if self.charges_e.len() != atom_count || self.type_indexes.len() != atom_count {
            return Err(MolError::invalid(
                "pairwise nonbonded parameters must cover every atom exactly once",
            ));
        }
        if self.charges_e.iter().any(|charge| !charge.is_finite()) {
            return Err(MolError::invalid("pairwise charges must be finite"));
        }
        let table_size = self
            .type_count
            .checked_add(1)
            .and_then(|next| self.type_count.checked_mul(next))
            .map(|size| size / 2);
        if Some(self.lj.len()) != table_size {
            return Err(MolError::invalid(
                "pairwise Lennard-Jones table size does not match the type count",
            ));
        }
        if self
            .type_indexes
            .iter()
            .any(|index| *index >= self.type_count)
        {
            return Err(MolError::invalid("pairwise atom type is out of bounds"));
        }
        if self.lj.iter().any(|parameters| {
            let sigma = parameters.sigma.as_nm();
            let epsilon = parameters.epsilon_kj_per_mol;
            !sigma.is_finite()
                || !epsilon.is_finite()
                || sigma < 0.0
                || (sigma == 0.0 && epsilon != 0.0)
        }) {
            return Err(MolError::invalid(
                "invalid pairwise Lennard-Jones parameters",
            ));
        }
        if self
            .excluded
            .iter()
            .any(|[first, second]| first >= second || second.index() >= atom_count)
            || self.excluded.windows(2).any(|pair| pair[0] >= pair[1])
        {
            return Err(MolError::invalid(
                "pairwise exclusions must be sorted, unique, in-range atom pairs",
            ));
        }
        Ok(())
    }

    /// Calls `visit(first, second, charge_product, lj)` for every included pair.
    pub(crate) fn for_each_pair(
        &self,
        mut visit: impl FnMut(usize, usize, f64, LjParameters) -> MolResult<()>,
    ) -> MolResult<()> {
        let mut excluded = self.excluded.iter().peekable();
        for first in 0..self.charges_e.len() {
            for second in first + 1..self.charges_e.len() {
                if excluded
                    .next_if(|pair| pair[0].index() == first && pair[1].index() == second)
                    .is_some()
                {
                    continue;
                }
                let index = Self::table_index(self.type_indexes[first], self.type_indexes[second]);
                visit(
                    first,
                    second,
                    self.charges_e[first] * self.charges_e[second],
                    self.lj[index],
                )?;
            }
        }
        Ok(())
    }
}
