//! Simulation topology: bonded terms, exclusions, constraints, and virtual sites.

use std::collections::{HashMap, HashSet};

use mol_core::{AtomId, Length, MolError, MolResult, Structure};
use serde::{Deserialize, Serialize};

macro_rules! term_id {
    ($name:ident) => {
        #[derive(
            Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
        )]
        #[repr(transparent)]
        pub struct $name(pub u32);

        impl $name {
            pub const fn from_index(index: usize) -> Option<Self> {
                if index > u32::MAX as usize {
                    None
                } else {
                    Some(Self(index as u32))
                }
            }

            pub const fn from_raw(raw: u32) -> Self {
                Self(raw)
            }

            pub const fn index(self) -> usize {
                self.0 as usize
            }

            pub const fn raw(self) -> u32 {
                self.0
            }
        }
    };
}

term_id!(BondTermId);
term_id!(AngleTermId);
term_id!(DihedralTermId);
term_id!(ExclusionId);
term_id!(ExceptionPairId);
term_id!(ConstraintId);
term_id!(VirtualSiteId);

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DihedralKind {
    Proper,
    Improper,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BondTerm {
    pub id: BondTermId,
    pub atoms: [AtomId; 2],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AngleTerm {
    pub id: AngleTermId,
    pub atoms: [AtomId; 3],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DihedralTerm {
    pub id: DihedralTermId,
    pub atoms: [AtomId; 4],
    pub kind: DihedralKind,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Exclusion {
    pub id: ExclusionId,
    pub first: AtomId,
    pub second: AtomId,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExceptionPair {
    pub id: ExceptionPairId,
    pub first: AtomId,
    pub second: AtomId,
    pub charge_scale: f64,
    pub lj_scale: f64,
    /// Explicit charge product overrides combination and `charge_scale` when present.
    pub charge_product_e2: Option<f64>,
    /// Explicit LJ parameters override combination and `lj_scale` when present.
    pub lj_sigma: Option<Length>,
    pub lj_epsilon_kj_per_mol: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Constraint {
    pub id: ConstraintId,
    pub atoms: [AtomId; 2],
    pub distance: Length,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VirtualSite {
    pub id: VirtualSiteId,
    pub atom: AtomId,
    pub parents: Vec<AtomId>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Topology {
    pub bonds: Vec<BondTerm>,
    pub angles: Vec<AngleTerm>,
    pub dihedrals: Vec<DihedralTerm>,
    pub exclusions: Vec<Exclusion>,
    pub exceptions: Vec<ExceptionPair>,
    pub constraints: Vec<Constraint>,
    pub virtual_sites: Vec<VirtualSite>,
}

impl Topology {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_bond(&mut self, first: AtomId, second: AtomId) -> MolResult<BondTermId> {
        let duplicate = {
            let key = pair_key(first, second);
            self.bonds
                .iter()
                .any(|term| pair_key(term.atoms[0], term.atoms[1]) == key)
        };
        self.push_bond(first, second, duplicate)
    }

    fn push_bond(
        &mut self,
        first: AtomId,
        second: AtomId,
        duplicate: bool,
    ) -> MolResult<BondTermId> {
        if first == second {
            return Err(MolError::invalid("a bond term requires two distinct atoms"));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate bond term"));
        }
        let id = BondTermId::from_index(self.bonds.len())
            .ok_or_else(|| MolError::invalid("too many bond terms"))?;
        self.bonds.push(BondTerm {
            id,
            atoms: [first, second],
        });
        Ok(id)
    }

    pub fn add_angle(&mut self, atoms: [AtomId; 3]) -> MolResult<AngleTermId> {
        let duplicate = {
            let key = angle_key(atoms);
            self.angles.iter().any(|term| angle_key(term.atoms) == key)
        };
        self.push_angle(atoms, duplicate)
    }

    fn push_angle(&mut self, atoms: [AtomId; 3], duplicate: bool) -> MolResult<AngleTermId> {
        if atoms[0] == atoms[1] || atoms[1] == atoms[2] || atoms[0] == atoms[2] {
            return Err(MolError::invalid(
                "an angle term requires three distinct atoms",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate angle term"));
        }
        let id = AngleTermId::from_index(self.angles.len())
            .ok_or_else(|| MolError::invalid("too many angle terms"))?;
        self.angles.push(AngleTerm { id, atoms });
        Ok(id)
    }

    pub fn add_dihedral(
        &mut self,
        atoms: [AtomId; 4],
        kind: DihedralKind,
    ) -> MolResult<DihedralTermId> {
        let duplicate = {
            let key = dihedral_key(atoms, kind);
            self.dihedrals
                .iter()
                .any(|term| dihedral_key(term.atoms, term.kind) == key)
        };
        self.push_dihedral(atoms, kind, duplicate)
    }

    fn push_dihedral(
        &mut self,
        atoms: [AtomId; 4],
        kind: DihedralKind,
        duplicate: bool,
    ) -> MolResult<DihedralTermId> {
        if atoms.iter().copied().collect::<HashSet<_>>().len() != 4 {
            return Err(MolError::invalid(
                "a dihedral term requires four distinct atoms",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate dihedral term"));
        }
        let id = DihedralTermId::from_index(self.dihedrals.len())
            .ok_or_else(|| MolError::invalid("too many dihedral terms"))?;
        self.dihedrals.push(DihedralTerm { id, atoms, kind });
        Ok(id)
    }

    pub fn add_exclusion(&mut self, first: AtomId, second: AtomId) -> MolResult<ExclusionId> {
        let duplicate = {
            let key = pair_key(first, second);
            self.exclusions
                .iter()
                .any(|term| pair_key(term.first, term.second) == key)
        };
        self.push_exclusion(first, second, duplicate)
    }

    fn push_exclusion(
        &mut self,
        first: AtomId,
        second: AtomId,
        duplicate: bool,
    ) -> MolResult<ExclusionId> {
        if first == second {
            return Err(MolError::invalid(
                "an exclusion requires two distinct atoms",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate exclusion"));
        }
        let id = ExclusionId::from_index(self.exclusions.len())
            .ok_or_else(|| MolError::invalid("too many exclusions"))?;
        self.exclusions.push(Exclusion { id, first, second });
        Ok(id)
    }

    pub fn add_exception(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
    ) -> MolResult<ExceptionPairId> {
        self.add_exception_with_lj(first, second, charge_scale, lj_scale, None, None)
    }

    pub fn add_exception_with_lj(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
    ) -> MolResult<ExceptionPairId> {
        self.add_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            None,
            lj_sigma,
            lj_epsilon_kj_per_mol,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn add_exception_with_parameters(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        charge_product_e2: Option<f64>,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
    ) -> MolResult<ExceptionPairId> {
        let duplicate = {
            let key = pair_key(first, second);
            self.exceptions
                .iter()
                .any(|term| pair_key(term.first, term.second) == key)
        };
        self.push_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            charge_product_e2,
            lj_sigma,
            lj_epsilon_kj_per_mol,
            duplicate,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn push_exception_with_parameters(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        charge_product_e2: Option<f64>,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
        duplicate: bool,
    ) -> MolResult<ExceptionPairId> {
        if first == second {
            return Err(MolError::invalid(
                "an exception pair requires two distinct atoms",
            ));
        }
        if !charge_scale.is_finite() || !lj_scale.is_finite() {
            return Err(MolError::invalid("exception-pair scales must be finite"));
        }
        if charge_product_e2.is_some_and(|value| !value.is_finite()) {
            return Err(MolError::invalid(
                "exception-pair charge product must be finite",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate exception pair"));
        }
        let id = ExceptionPairId::from_index(self.exceptions.len())
            .ok_or_else(|| MolError::invalid("too many exception pairs"))?;
        if lj_sigma.is_some() != lj_epsilon_kj_per_mol.is_some() {
            return Err(MolError::invalid(
                "exception-pair LJ sigma and epsilon must be provided together",
            ));
        }
        if let Some(sigma) = lj_sigma {
            if !sigma.as_nm().is_finite() || sigma.as_nm() <= 0.0 {
                return Err(MolError::invalid(
                    "exception-pair LJ sigma must be positive and finite",
                ));
            }
        }
        if lj_epsilon_kj_per_mol.is_some_and(|epsilon| !epsilon.is_finite() || epsilon < 0.0) {
            return Err(MolError::invalid(
                "exception-pair LJ epsilon must be nonnegative and finite",
            ));
        }
        self.exceptions.push(ExceptionPair {
            id,
            first,
            second,
            charge_scale,
            lj_scale,
            charge_product_e2,
            lj_sigma,
            lj_epsilon_kj_per_mol,
        });
        Ok(id)
    }

    pub fn add_constraint(
        &mut self,
        first: AtomId,
        second: AtomId,
        distance: Length,
    ) -> MolResult<ConstraintId> {
        let duplicate = {
            let key = pair_key(first, second);
            self.constraints
                .iter()
                .any(|term| pair_key(term.atoms[0], term.atoms[1]) == key)
        };
        self.push_constraint(first, second, distance, duplicate)
    }

    fn push_constraint(
        &mut self,
        first: AtomId,
        second: AtomId,
        distance: Length,
        duplicate: bool,
    ) -> MolResult<ConstraintId> {
        if first == second {
            return Err(MolError::invalid(
                "a constraint requires two distinct atoms",
            ));
        }
        if !distance.as_nm().is_finite() || distance.as_nm() <= 0.0 {
            return Err(MolError::invalid(
                "constraint distance must be positive and finite",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate constraint"));
        }
        let id = ConstraintId::from_index(self.constraints.len())
            .ok_or_else(|| MolError::invalid("too many constraints"))?;
        self.constraints.push(Constraint {
            id,
            atoms: [first, second],
            distance,
        });
        Ok(id)
    }

    pub fn add_virtual_site(
        &mut self,
        atom: AtomId,
        parents: Vec<AtomId>,
    ) -> MolResult<VirtualSiteId> {
        let duplicate = self.virtual_sites.iter().any(|site| site.atom == atom);
        self.push_virtual_site(atom, parents, duplicate)
    }

    fn push_virtual_site(
        &mut self,
        atom: AtomId,
        parents: Vec<AtomId>,
        duplicate: bool,
    ) -> MolResult<VirtualSiteId> {
        if parents.is_empty() {
            return Err(MolError::invalid(
                "a virtual site requires at least one parent",
            ));
        }
        if parents.contains(&atom) {
            return Err(MolError::invalid("a virtual site cannot be its own parent"));
        }
        let unique = parents.iter().copied().collect::<HashSet<_>>();
        if unique.len() != parents.len() {
            return Err(MolError::invalid("virtual-site parents must be unique"));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate virtual-site atom"));
        }
        let id = VirtualSiteId::from_index(self.virtual_sites.len())
            .ok_or_else(|| MolError::invalid("too many virtual sites"))?;
        self.virtual_sites.push(VirtualSite { id, atom, parents });
        Ok(id)
    }
}

/// Builds a [`Topology`] with constant-time duplicate checks.
///
/// Use this for whole systems; the `add_*` methods of [`Topology`] scan every
/// existing term and suit small edits.
#[derive(Debug, Clone, Default)]
pub struct TopologyBuilder {
    topology: Topology,
    bonds: HashSet<(AtomId, AtomId)>,
    angles: HashSet<[AtomId; 3]>,
    dihedrals: HashSet<([AtomId; 4], DihedralKind)>,
    exclusions: HashSet<(AtomId, AtomId)>,
    exceptions: HashSet<(AtomId, AtomId)>,
    constraints: HashSet<(AtomId, AtomId)>,
    virtual_sites: HashSet<AtomId>,
}

impl std::ops::Deref for TopologyBuilder {
    type Target = Topology;

    fn deref(&self) -> &Topology {
        &self.topology
    }
}

impl TopologyBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn build(self) -> Topology {
        self.topology
    }

    pub fn add_bond(&mut self, first: AtomId, second: AtomId) -> MolResult<BondTermId> {
        let key = pair_key(first, second);
        let id = self
            .topology
            .push_bond(first, second, self.bonds.contains(&key))?;
        self.bonds.insert(key);
        Ok(id)
    }

    pub fn add_angle(&mut self, atoms: [AtomId; 3]) -> MolResult<AngleTermId> {
        let key = angle_key(atoms);
        let id = self
            .topology
            .push_angle(atoms, self.angles.contains(&key))?;
        self.angles.insert(key);
        Ok(id)
    }

    pub fn add_dihedral(
        &mut self,
        atoms: [AtomId; 4],
        kind: DihedralKind,
    ) -> MolResult<DihedralTermId> {
        let key = dihedral_key(atoms, kind);
        let id = self
            .topology
            .push_dihedral(atoms, kind, self.dihedrals.contains(&key))?;
        self.dihedrals.insert(key);
        Ok(id)
    }

    pub fn add_exclusion(&mut self, first: AtomId, second: AtomId) -> MolResult<ExclusionId> {
        let key = pair_key(first, second);
        let id = self
            .topology
            .push_exclusion(first, second, self.exclusions.contains(&key))?;
        self.exclusions.insert(key);
        Ok(id)
    }

    pub fn add_exception_with_lj(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
    ) -> MolResult<ExceptionPairId> {
        self.add_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            None,
            lj_sigma,
            lj_epsilon_kj_per_mol,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn add_exception_with_parameters(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        charge_product_e2: Option<f64>,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
    ) -> MolResult<ExceptionPairId> {
        let key = pair_key(first, second);
        let id = self.topology.push_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            charge_product_e2,
            lj_sigma,
            lj_epsilon_kj_per_mol,
            self.exceptions.contains(&key),
        )?;
        self.exceptions.insert(key);
        Ok(id)
    }

    pub fn add_constraint(
        &mut self,
        first: AtomId,
        second: AtomId,
        distance: Length,
    ) -> MolResult<ConstraintId> {
        let key = pair_key(first, second);
        let id = self.topology.push_constraint(
            first,
            second,
            distance,
            self.constraints.contains(&key),
        )?;
        self.constraints.insert(key);
        Ok(id)
    }

    pub fn add_virtual_site(
        &mut self,
        atom: AtomId,
        parents: Vec<AtomId>,
    ) -> MolResult<VirtualSiteId> {
        let key = atom;
        let id =
            self.topology
                .push_virtual_site(atom, parents, self.virtual_sites.contains(&key))?;
        self.virtual_sites.insert(key);
        Ok(id)
    }
}

fn pair_key(first: AtomId, second: AtomId) -> (AtomId, AtomId) {
    if first < second {
        (first, second)
    } else {
        (second, first)
    }
}

fn angle_key(atoms: [AtomId; 3]) -> [AtomId; 3] {
    let reversed = [atoms[2], atoms[1], atoms[0]];
    atoms.min(reversed)
}

fn dihedral_key(atoms: [AtomId; 4], kind: DihedralKind) -> ([AtomId; 4], DihedralKind) {
    let reversed = [atoms[3], atoms[2], atoms[1], atoms[0]];
    let canonical = if kind == DihedralKind::Proper {
        atoms.min(reversed)
    } else {
        atoms
    };
    (canonical, kind)
}

impl Topology {
    pub fn validate(&self, structure: &Structure) -> MolResult<()> {
        structure.validate()?;
        let mut bonds = HashSet::new();
        for (index, term) in self.bonds.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid("bond-term IDs must match vector indexes"));
            }
            require_atom(structure, term.atoms[0])?;
            require_atom(structure, term.atoms[1])?;
            if term.atoms[0] == term.atoms[1] {
                return Err(MolError::invalid("a bond term requires two distinct atoms"));
            }
            if !bonds.insert(pair_key(term.atoms[0], term.atoms[1])) {
                return Err(MolError::invalid("duplicate bond term"));
            }
        }

        let mut angles = HashSet::new();
        for (index, term) in self.angles.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid(
                    "angle-term IDs must match vector indexes",
                ));
            }
            for atom in term.atoms {
                require_atom(structure, atom)?;
            }
            if term.atoms.iter().copied().collect::<HashSet<_>>().len() != 3 {
                return Err(MolError::invalid(
                    "an angle term requires three distinct atoms",
                ));
            }
            if !angles.insert(angle_key(term.atoms)) {
                return Err(MolError::invalid("duplicate angle term"));
            }
        }

        let mut dihedrals = HashSet::new();
        for (index, term) in self.dihedrals.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid(
                    "dihedral-term IDs must match vector indexes",
                ));
            }
            for atom in term.atoms {
                require_atom(structure, atom)?;
            }
            if term.atoms.iter().copied().collect::<HashSet<_>>().len() != 4 {
                return Err(MolError::invalid(
                    "a dihedral term requires four distinct atoms",
                ));
            }
            if !dihedrals.insert(dihedral_key(term.atoms, term.kind)) {
                return Err(MolError::invalid("duplicate dihedral term"));
            }
        }

        let mut exclusions = HashSet::new();
        for (index, term) in self.exclusions.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid("exclusion IDs must match vector indexes"));
            }
            require_atom(structure, term.first)?;
            require_atom(structure, term.second)?;
            if term.first == term.second {
                return Err(MolError::invalid(
                    "an exclusion requires two distinct atoms",
                ));
            }
            if !exclusions.insert(pair_key(term.first, term.second)) {
                return Err(MolError::invalid("duplicate exclusion"));
            }
        }

        let mut exceptions = HashSet::new();
        for (index, term) in self.exceptions.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid(
                    "exception-pair IDs must match vector indexes",
                ));
            }
            require_atom(structure, term.first)?;
            require_atom(structure, term.second)?;
            if term.first == term.second {
                return Err(MolError::invalid(
                    "an exception pair requires two distinct atoms",
                ));
            }
            if !term.charge_scale.is_finite() || !term.lj_scale.is_finite() {
                return Err(MolError::invalid("exception-pair scales must be finite"));
            }
            if term
                .charge_product_e2
                .is_some_and(|value| !value.is_finite())
            {
                return Err(MolError::invalid(
                    "exception-pair charge product must be finite",
                ));
            }
            if let Some(sigma) = term.lj_sigma {
                if !sigma.as_nm().is_finite() || sigma.as_nm() <= 0.0 {
                    return Err(MolError::invalid(
                        "exception-pair LJ sigma must be positive and finite",
                    ));
                }
            }
            if term
                .lj_epsilon_kj_per_mol
                .is_some_and(|epsilon| !epsilon.is_finite() || epsilon < 0.0)
            {
                return Err(MolError::invalid(
                    "exception-pair LJ epsilon must be nonnegative and finite",
                ));
            }
            if term.lj_sigma.is_some() != term.lj_epsilon_kj_per_mol.is_some() {
                return Err(MolError::invalid(
                    "exception-pair LJ sigma and epsilon must be provided together",
                ));
            }
            let key = pair_key(term.first, term.second);
            if !exceptions.insert(key) {
                return Err(MolError::invalid("duplicate exception pair"));
            }
            if exclusions.contains(&key) {
                return Err(MolError::invalid(
                    "a pair cannot be both excluded and excepted",
                ));
            }
        }

        let mut constraints = HashSet::new();
        for (index, term) in self.constraints.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid(
                    "constraint IDs must match vector indexes",
                ));
            }
            require_atom(structure, term.atoms[0])?;
            require_atom(structure, term.atoms[1])?;
            if term.atoms[0] == term.atoms[1] {
                return Err(MolError::invalid(
                    "a constraint requires two distinct atoms",
                ));
            }
            if !term.distance.as_nm().is_finite() || term.distance.as_nm() <= 0.0 {
                return Err(MolError::invalid(
                    "constraint distance must be positive and finite",
                ));
            }
            if !constraints.insert(pair_key(term.atoms[0], term.atoms[1])) {
                return Err(MolError::invalid("duplicate constraint"));
            }
        }

        let mut sites = HashMap::new();
        for (index, site) in self.virtual_sites.iter().enumerate() {
            if site.id.index() != index {
                return Err(MolError::invalid(
                    "virtual-site IDs must match vector indexes",
                ));
            }
            require_atom(structure, site.atom)?;
            if site.parents.is_empty() || site.parents.contains(&site.atom) {
                return Err(MolError::invalid("invalid virtual-site parent list"));
            }
            let unique = site.parents.iter().copied().collect::<HashSet<_>>();
            if unique.len() != site.parents.len() {
                return Err(MolError::invalid("virtual-site parents must be unique"));
            }
            for parent in &site.parents {
                require_atom(structure, *parent)?;
            }
            if sites.insert(site.atom, site.parents.clone()).is_some() {
                return Err(MolError::invalid("duplicate virtual-site atom"));
            }
        }
        let mut states = HashMap::new();
        for atom in sites.keys() {
            visit_virtual_site(*atom, &sites, &mut states)?;
        }
        Ok(())
    }
}

fn require_atom(structure: &Structure, atom: AtomId) -> MolResult<()> {
    if atom.index() < structure.atoms.len() {
        Ok(())
    } else {
        Err(MolError::invalid(
            "topology atom reference is out of bounds",
        ))
    }
}

fn visit_virtual_site(
    atom: AtomId,
    sites: &HashMap<AtomId, Vec<AtomId>>,
    states: &mut HashMap<AtomId, u8>,
) -> MolResult<()> {
    match states.get(&atom) {
        Some(1) => return Err(MolError::invalid("virtual-site parent dependency cycle")),
        Some(2) => return Ok(()),
        _ => {}
    }
    states.insert(atom, 1);
    if let Some(parents) = sites.get(&atom) {
        for parent in parents {
            if sites.contains_key(parent) {
                visit_virtual_site(*parent, sites, states)?;
            }
        }
    }
    states.insert(atom, 2);
    Ok(())
}
