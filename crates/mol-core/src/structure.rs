//! Chemical structure model with separate internal IDs and source numbering.

use serde::{Deserialize, Serialize};
use std::collections::HashSet;

use crate::{AtomId, BondId, ChainId, Mass, MolError, MolResult, ResidueId};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BondOrder {
    Single,
    Double,
    Triple,
    Aromatic,
    Unknown,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Atom {
    pub id: AtomId,
    pub name: String,
    pub element: Option<String>,
    pub residue: Option<ResidueId>,
    pub chain: Option<ChainId>,
    pub source_number: Option<u32>,
    pub formal_charge: Option<f64>,
    pub mass: Option<Mass>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Residue {
    pub id: ResidueId,
    pub name: String,
    pub source_number: Option<i32>,
    pub chain: Option<ChainId>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Chain {
    pub id: ChainId,
    pub name: String,
    pub source_id: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Bond {
    pub id: BondId,
    pub first: AtomId,
    pub second: AtomId,
    pub order: BondOrder,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NewAtom {
    pub name: String,
    pub element: Option<String>,
    pub residue: Option<ResidueId>,
    pub chain: Option<ChainId>,
    pub source_number: Option<u32>,
    pub formal_charge: Option<f64>,
    pub mass: Option<Mass>,
}

impl NewAtom {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            element: None,
            residue: None,
            chain: None,
            source_number: None,
            formal_charge: None,
            mass: None,
        }
    }

    pub fn with_element(mut self, element: impl Into<String>) -> Self {
        self.element = Some(element.into());
        self
    }

    pub fn with_source_number(mut self, source_number: u32) -> Self {
        self.source_number = Some(source_number);
        self
    }

    pub fn with_residue(mut self, residue: ResidueId, chain: Option<ChainId>) -> Self {
        self.residue = Some(residue);
        self.chain = chain;
        self
    }

    pub fn with_formal_charge(mut self, charge: f64) -> Self {
        self.formal_charge = Some(charge);
        self
    }

    pub fn with_mass(mut self, mass: Mass) -> Self {
        self.mass = Some(mass);
        self
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Structure {
    pub atoms: Vec<Atom>,
    pub residues: Vec<Residue>,
    pub chains: Vec<Chain>,
    pub bonds: Vec<Bond>,
}

impl Structure {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_chain(
        &mut self,
        name: impl Into<String>,
        source_id: Option<String>,
    ) -> MolResult<ChainId> {
        let duplicate = source_id.as_ref().is_some_and(|source| {
            self.chains
                .iter()
                .any(|chain| chain.source_id.as_ref() == Some(source))
        });
        self.push_chain(name, source_id, duplicate)
    }

    fn push_chain(
        &mut self,
        name: impl Into<String>,
        source_id: Option<String>,
        duplicate: bool,
    ) -> MolResult<ChainId> {
        if duplicate {
            return Err(MolError::invalid("duplicate chain source identifier"));
        }
        let id = ChainId::from_index(self.chains.len())
            .ok_or_else(|| MolError::invalid("too many chains"))?;
        self.chains.push(Chain {
            id,
            name: name.into(),
            source_id,
        });
        Ok(id)
    }

    pub fn add_residue(
        &mut self,
        name: impl Into<String>,
        source_number: Option<i32>,
        chain: Option<ChainId>,
    ) -> MolResult<ResidueId> {
        let duplicate = source_number.is_some()
            && self
                .residues
                .iter()
                .any(|residue| residue.source_number == source_number && residue.chain == chain);
        self.push_residue(name, source_number, chain, duplicate)
    }

    fn push_residue(
        &mut self,
        name: impl Into<String>,
        source_number: Option<i32>,
        chain: Option<ChainId>,
        duplicate: bool,
    ) -> MolResult<ResidueId> {
        if let Some(chain_id) = chain {
            self.require_chain(chain_id)?;
        }
        if duplicate {
            return Err(MolError::invalid(
                "duplicate residue source number within chain",
            ));
        }
        let id = ResidueId::from_index(self.residues.len())
            .ok_or_else(|| MolError::invalid("too many residues"))?;
        self.residues.push(Residue {
            id,
            name: name.into(),
            source_number,
            chain,
        });
        Ok(id)
    }

    pub fn add_atom(&mut self, atom: NewAtom) -> MolResult<AtomId> {
        let duplicate = atom.source_number.is_some()
            && self
                .atoms
                .iter()
                .any(|existing| existing.source_number == atom.source_number);
        self.push_atom(atom, duplicate)
    }

    fn push_atom(&mut self, atom: NewAtom, duplicate: bool) -> MolResult<AtomId> {
        if let Some(residue_id) = atom.residue {
            self.require_residue(residue_id)?;
        }
        if let Some(chain_id) = atom.chain {
            self.require_chain(chain_id)?;
        }
        if let (Some(residue_id), Some(chain_id)) = (atom.residue, atom.chain) {
            if self.residues[residue_id.index()].chain != Some(chain_id) {
                return Err(MolError::invalid(
                    "atom chain does not match its residue chain",
                ));
            }
        }
        if let Some(charge) = atom.formal_charge {
            if !charge.is_finite() {
                return Err(MolError::invalid("formal charge must be finite"));
            }
        }
        if duplicate {
            return Err(MolError::invalid("duplicate atom source number"));
        }
        let id = AtomId::from_index(self.atoms.len())
            .ok_or_else(|| MolError::invalid("too many atoms"))?;
        self.atoms.push(Atom {
            id,
            name: atom.name,
            element: atom.element,
            residue: atom.residue,
            chain: atom.chain,
            source_number: atom.source_number,
            formal_charge: atom.formal_charge,
            mass: atom.mass,
        });
        Ok(id)
    }

    pub fn add_bond(
        &mut self,
        first: AtomId,
        second: AtomId,
        order: BondOrder,
    ) -> MolResult<BondId> {
        let duplicate = self.bonds.iter().any(|bond| {
            (bond.first == first && bond.second == second)
                || (bond.first == second && bond.second == first)
        });
        self.push_bond(first, second, order, duplicate)
    }

    fn push_bond(
        &mut self,
        first: AtomId,
        second: AtomId,
        order: BondOrder,
        duplicate: bool,
    ) -> MolResult<BondId> {
        self.require_atom(first)?;
        self.require_atom(second)?;
        if first == second {
            return Err(MolError::invalid("an atom cannot bond to itself"));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate bond between atoms"));
        }
        let id = BondId::from_index(self.bonds.len())
            .ok_or_else(|| MolError::invalid("too many bonds"))?;
        self.bonds.push(Bond {
            id,
            first,
            second,
            order,
        });
        Ok(id)
    }

    pub fn validate(&self) -> MolResult<()> {
        let mut chain_sources = HashSet::new();
        for (index, chain) in self.chains.iter().enumerate() {
            if chain.id.index() != index {
                return Err(MolError::invalid("chain IDs must match vector indexes"));
            }
            if let Some(source) = &chain.source_id {
                if !chain_sources.insert(source) {
                    return Err(MolError::invalid("duplicate chain source identifier"));
                }
            }
        }
        let mut residue_sources = HashSet::new();
        for (index, residue) in self.residues.iter().enumerate() {
            if residue.id.index() != index {
                return Err(MolError::invalid("residue IDs must match vector indexes"));
            }
            if let Some(chain) = residue.chain {
                self.require_chain(chain)?;
            }
            if let Some(source) = residue.source_number {
                if !residue_sources.insert((source, residue.chain)) {
                    return Err(MolError::invalid(
                        "duplicate residue source number within chain",
                    ));
                }
            }
        }
        let mut atom_sources = HashSet::new();
        for (index, atom) in self.atoms.iter().enumerate() {
            if atom.id.index() != index {
                return Err(MolError::invalid("atom IDs must match vector indexes"));
            }
            if let Some(residue) = atom.residue {
                self.require_residue(residue)?;
            }
            if let Some(chain) = atom.chain {
                self.require_chain(chain)?;
            }
            if let (Some(residue), Some(chain)) = (atom.residue, atom.chain) {
                if self.residues[residue.index()].chain != Some(chain) {
                    return Err(MolError::invalid(
                        "atom chain does not match its residue chain",
                    ));
                }
            }
            if atom.formal_charge.is_some_and(|charge| !charge.is_finite()) {
                return Err(MolError::invalid("formal charge must be finite"));
            }
            if atom.mass.is_some_and(|mass| !mass.as_da().is_finite()) {
                return Err(MolError::invalid("atom mass must be finite"));
            }
            if let Some(source) = atom.source_number {
                if !atom_sources.insert(source) {
                    return Err(MolError::invalid("duplicate atom source number"));
                }
            }
        }
        let mut bonds = HashSet::new();
        for (index, bond) in self.bonds.iter().enumerate() {
            if bond.id.index() != index {
                return Err(MolError::invalid("bond IDs must match vector indexes"));
            }
            self.require_atom(bond.first)?;
            self.require_atom(bond.second)?;
            if bond.first == bond.second {
                return Err(MolError::invalid("an atom cannot bond to itself"));
            }
            let endpoints = if bond.first < bond.second {
                (bond.first, bond.second)
            } else {
                (bond.second, bond.first)
            };
            if !bonds.insert(endpoints) {
                return Err(MolError::invalid("duplicate bond between atoms"));
            }
        }
        Ok(())
    }

    pub fn atom_by_source_number(&self, source_number: u32) -> Option<AtomId> {
        self.atoms
            .iter()
            .find(|atom| atom.source_number == Some(source_number))
            .map(|atom| atom.id)
    }

    pub fn residue_by_source_number(
        &self,
        source_number: i32,
        chain: Option<ChainId>,
    ) -> Option<ResidueId> {
        self.residues
            .iter()
            .find(|residue| residue.source_number == Some(source_number) && residue.chain == chain)
            .map(|residue| residue.id)
    }

    pub fn source_number_map(&self) -> std::collections::HashMap<u32, AtomId> {
        self.atoms
            .iter()
            .filter_map(|atom| atom.source_number.map(|source| (source, atom.id)))
            .collect()
    }

    fn require_atom(&self, id: AtomId) -> MolResult<()> {
        if id.index() >= self.atoms.len() {
            return Err(MolError::invalid("atom reference is out of bounds"));
        }
        Ok(())
    }

    fn require_residue(&self, id: ResidueId) -> MolResult<()> {
        if id.index() >= self.residues.len() {
            return Err(MolError::invalid("residue reference is out of bounds"));
        }
        Ok(())
    }

    fn require_chain(&self, id: ChainId) -> MolResult<()> {
        if id.index() >= self.chains.len() {
            return Err(MolError::invalid("chain reference is out of bounds"));
        }
        Ok(())
    }
}

/// Builds a [`Structure`] with constant-time duplicate checks.
///
/// Use this for whole systems; the `add_*` methods of [`Structure`] scan every
/// existing entry and suit small edits.
#[derive(Debug, Clone, Default)]
pub struct StructureBuilder {
    structure: Structure,
    chain_sources: HashSet<String>,
    residue_sources: HashSet<(i32, Option<ChainId>)>,
    atom_sources: HashSet<u32>,
    bonds: HashSet<(AtomId, AtomId)>,
}

impl std::ops::Deref for StructureBuilder {
    type Target = Structure;

    fn deref(&self) -> &Structure {
        &self.structure
    }
}

impl StructureBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn build(self) -> Structure {
        self.structure
    }

    pub fn add_chain(
        &mut self,
        name: impl Into<String>,
        source_id: Option<String>,
    ) -> MolResult<ChainId> {
        let duplicate = source_id
            .as_ref()
            .is_some_and(|source| self.chain_sources.contains(source));
        let id = self
            .structure
            .push_chain(name, source_id.clone(), duplicate)?;
        self.chain_sources.extend(source_id);
        Ok(id)
    }

    pub fn add_residue(
        &mut self,
        name: impl Into<String>,
        source_number: Option<i32>,
        chain: Option<ChainId>,
    ) -> MolResult<ResidueId> {
        let key = source_number.map(|source| (source, chain));
        let duplicate = key.is_some_and(|key| self.residue_sources.contains(&key));
        let id = self
            .structure
            .push_residue(name, source_number, chain, duplicate)?;
        self.residue_sources.extend(key);
        Ok(id)
    }

    pub fn add_atom(&mut self, atom: NewAtom) -> MolResult<AtomId> {
        let source = atom.source_number;
        let duplicate = source.is_some_and(|source| self.atom_sources.contains(&source));
        let id = self.structure.push_atom(atom, duplicate)?;
        self.atom_sources.extend(source);
        Ok(id)
    }

    pub fn add_bond(
        &mut self,
        first: AtomId,
        second: AtomId,
        order: BondOrder,
    ) -> MolResult<BondId> {
        let key = (first.min(second), first.max(second));
        let duplicate = self.bonds.contains(&key);
        let id = self.structure.push_bond(first, second, order, duplicate)?;
        self.bonds.insert(key);
        Ok(id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builds_empty_single_and_non_continuous_source_numbering() {
        let mut structure = Structure::new();
        assert!(structure.validate().is_ok());
        let chain = structure.add_chain("A", Some("author-A".into())).unwrap();
        let residue = structure.add_residue("MOL", Some(42), Some(chain)).unwrap();
        let atom = structure
            .add_atom(
                NewAtom::new("C1")
                    .with_element("C")
                    .with_source_number(9001)
                    .with_residue(residue, Some(chain)),
            )
            .unwrap();
        assert_eq!(atom.index(), 0);
        assert_eq!(structure.atom_by_source_number(9001), Some(atom));
        assert_eq!(
            structure.residue_by_source_number(42, Some(chain)),
            Some(residue)
        );
        assert!(structure.validate().is_ok());
    }

    #[test]
    fn rejects_duplicate_sources_and_invalid_references() {
        let mut structure = Structure::new();
        structure
            .add_atom(NewAtom::new("C").with_source_number(7))
            .unwrap();
        assert!(structure
            .add_atom(NewAtom::new("O").with_source_number(7))
            .is_err());
        assert!(structure
            .add_bond(AtomId::from_raw(0), AtomId::from_raw(1), BondOrder::Single)
            .is_err());
        assert!(structure
            .add_residue("MOL", None, Some(ChainId::from_raw(0)),)
            .is_err());
    }

    #[test]
    fn preserves_missing_element_and_rejects_non_finite_charge() {
        let mut structure = Structure::new();
        let atom = structure.add_atom(NewAtom::new("X")).unwrap();
        assert_eq!(structure.atoms[atom.index()].element, None);
        assert!(structure
            .add_atom(NewAtom::new("Y").with_formal_charge(f64::NAN))
            .is_err());
    }

    #[test]
    fn validate_detects_illegal_public_state() {
        let mut structure = Structure::new();
        structure
            .add_atom(NewAtom::new("C").with_source_number(1))
            .unwrap();
        structure.add_atom(NewAtom::new("O")).unwrap();
        structure.atoms[1].source_number = Some(1);
        assert!(structure.validate().is_err());

        let mut structure = Structure::new();
        let first = structure.add_atom(NewAtom::new("C")).unwrap();
        let second = structure.add_atom(NewAtom::new("O")).unwrap();
        structure
            .add_bond(first, second, BondOrder::Single)
            .unwrap();
        structure.bonds.push(Bond {
            id: BondId::from_raw(1),
            first: second,
            second: first,
            order: BondOrder::Single,
        });
        assert!(structure.validate().is_err());
    }
}
