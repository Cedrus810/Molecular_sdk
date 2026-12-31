use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::io::BufWriter;
use std::path::Path;

use mol_core::{Cell, Frame, MolError, MolResult, Periodicity, Structure, CELL_MATCH_TOLERANCE_NM};
use mol_model::{
    BoundaryCondition, CombinationRule, DihedralKind, FixedDistanceSite, ForceSwitch, Hamiltonian,
    LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PmeSettings, PotentialSwitch,
    PotentialTerm, Topology,
};

use crate::{GroWriter, MetadataBond, ParticleMetadata, StructureMetadata, TrajectoryWriter};

type DihedralTerms = HashMap<([usize; 4], DihedralKind), Vec<PotentialTerm>>;
type ExceptionLjTerms = HashMap<(usize, usize), (mol_core::Length, f64)>;
type ExceptionCoulombTerms = HashMap<(usize, usize), f64>;

#[derive(Debug, Clone)]
pub struct GromacsSystem {
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub cell: Option<Cell>,
    pub coordinates: Option<Frame>,
    pub system_name: Option<String>,
}

#[derive(Debug, Clone, Default)]
pub struct GromacsWriteSummary {
    pub warnings: Vec<String>,
    pub molecule_types: usize,
    pub atoms: usize,
}

#[derive(Debug, Clone, Default)]
pub struct GromacsSystemWriter;

impl GromacsSystemWriter {
    /// Writes the topology, coordinates, and settings. Tabulated dihedrals get the
    /// index of their table as its number; write the tables themselves with
    /// [`GromacsDihedralTable::write_path`](super::GromacsDihedralTable::write_path).
    pub fn write_paths(
        top_path: impl AsRef<Path>,
        gro_path: impl AsRef<Path>,
        mdp_path: impl AsRef<Path>,
        system: &GromacsSystem,
    ) -> MolResult<GromacsWriteSummary> {
        let top_path = top_path.as_ref();
        let gro_path = gro_path.as_ref();
        let mdp_path = mdp_path.as_ref();
        let layout = Layout::new(system)?;
        let top = render_top(system, &layout)?;
        let constraints = constraint_mdp_mode(system);
        let mdp = render_mdp(
            &system.hamiltonian,
            !system.topology.virtual_sites.is_empty(),
            constraints,
        )?;
        write_text(top_path, &top, "GROMACS topology")?;
        write_text(mdp_path, &mdp, "GROMACS MDP")?;
        let mut warnings = render_gro(gro_path, system)?;
        if let Some(warning) = constraint_deviation_warning(system)? {
            warnings.push(warning);
        }
        warnings.insert(
            0,
            "GRO coordinates are rounded to 0.001 nm; compare engines using the rounded coordinates"
                .to_owned(),
        );
        Ok(GromacsWriteSummary {
            warnings,
            molecule_types: layout.molecule_types.len(),
            atoms: system.structure.atoms.len(),
        })
    }
}

struct Layout {
    molecule_types: Vec<MoleculeType>,
    molecule_instances: Vec<(usize, usize)>,
    molecules: Vec<MoleculeData>,
    bond_terms: HashMap<(usize, usize), PotentialTerm>,
    angle_terms: HashMap<[usize; 3], PotentialTerm>,
    urey_bradley_terms: HashMap<[usize; 3], PotentialTerm>,
    dihedral_terms: DihedralTerms,
    cmap: CmapLayout,
}

/// Atom-type names and `[ cmaptypes ]` needed to express CMAP in GROMACS.
///
/// GROMACS selects a CMAP grid by the bonded types of its five atoms, so atoms
/// that take part in CMAP terms get their own atom types (same Lennard-Jones
/// values) carrying the grid role. Without CMAP every atom keeps `T<n>`.
#[derive(Debug, Clone, Default)]
struct CmapLayout {
    /// Atom-type name for every atom.
    atom_types: Vec<String>,
    /// Extra atom types: name and the Lennard-Jones type they copy.
    refined: Vec<(String, usize)>,
    /// Five type names and the index into `Hamiltonian::cmap_grids`.
    tuples: Vec<([String; 5], usize)>,
}

fn cmap_layout(system: &GromacsSystem) -> MolResult<CmapLayout> {
    let pairwise = pairwise_terms(system)?;
    let atom_count = system.structure.atoms.len();
    let mut roles = vec![BTreeSet::<(usize, usize)>::new(); atom_count];
    let mut cmaps = Vec::new();
    for term in &system.hamiltonian.terms {
        if let PotentialTerm::Cmap { atoms, grid, .. } = term {
            for (position, atom) in atoms.iter().enumerate() {
                roles[atom.index()].insert((position, *grid));
            }
            cmaps.push((*atoms, *grid));
        }
    }
    let mut layout = CmapLayout::default();
    let mut known = HashMap::<(usize, BTreeSet<(usize, usize)>), String>::new();
    for (index, atom_roles) in roles.iter().enumerate() {
        let base = pairwise.type_indexes[index];
        if atom_roles.is_empty() {
            layout.atom_types.push(format!("T{}", base + 1));
            continue;
        }
        let key = (base, atom_roles.clone());
        let name = if let Some(name) = known.get(&key) {
            name.clone()
        } else {
            let name = format!("T{}C{}", base + 1, layout.refined.len() + 1);
            layout.refined.push((name.clone(), base));
            known.insert(key, name.clone());
            name
        };
        layout.atom_types.push(name);
    }
    let grids = &system.hamiltonian.cmap_grids;
    let mut by_types = HashMap::<[String; 5], usize>::new();
    for (atoms, grid) in cmaps {
        let key: [String; 5] =
            std::array::from_fn(|index| layout.atom_types[atoms[index].index()].clone());
        match by_types.get(&key) {
            Some(existing) if grids[*existing] != grids[grid] => {
                return Err(MolError::unsupported(
                    "GROMACS cannot select different CMAP grids for the same five atom types",
                ));
            }
            Some(_) => {}
            None => {
                by_types.insert(key.clone(), grid);
                layout.tuples.push((key, grid));
            }
        }
    }
    Ok(layout)
}

struct MoleculeType {
    name: String,
    atoms: Vec<usize>,
    data_index: usize,
}

#[derive(Debug, Clone, Default)]
struct MoleculeData {
    bonds: Vec<usize>,
    angles: Vec<usize>,
    dihedrals: Vec<usize>,
    cmaps: Vec<[usize; 5]>,
    /// Atom, function, and parameters.
    position_restraints: Vec<(usize, String)>,
    virtual_sites: Vec<usize>,
    constraints: Vec<usize>,
    exclusions: Vec<usize>,
    exceptions: Vec<usize>,
}

impl Layout {
    fn new(system: &GromacsSystem) -> MolResult<Self> {
        system.structure.validate()?;
        system.topology.validate(&system.structure)?;
        system.hamiltonian.validate(&system.structure)?;
        if system.hamiltonian.pairwise.is_none() {
            return Err(MolError::invalid(
                "GROMACS writer requires pairwise nonbonded parameters",
            ));
        }
        validate_nonbonded_rules(&system.hamiltonian.nonbonded)?;
        let site_atoms = system
            .topology
            .virtual_sites
            .iter()
            .map(|site| site.atom.index())
            .collect::<HashSet<_>>();
        for (index, atom) in system.structure.atoms.iter().enumerate() {
            let mass = atom
                .mass
                .filter(|mass| mass.as_da().is_finite())
                .ok_or_else(|| MolError::invalid("GROMACS atoms require finite masses"))?;
            if site_atoms.contains(&index) {
                if mass.as_da() != 0.0 {
                    return Err(MolError::invalid(
                        "GROMACS virtual-site atoms must have zero mass",
                    ));
                }
            } else if mass.as_da() <= 0.0 {
                return Err(MolError::invalid("GROMACS atoms require positive masses"));
            }
        }
        if let Some(frame) = &system.coordinates {
            if frame.particle_count() != system.structure.atoms.len() {
                return Err(MolError::invalid(
                    "GROMACS coordinate and structure atom counts disagree",
                ));
            }
        } else {
            return Err(MolError::invalid(
                "GROMACS writer requires coordinates for GRO output",
            ));
        }

        let components = connected_components(system)?;
        let mut atom_component = vec![0; system.structure.atoms.len()];
        for (component_index, atoms) in components.iter().enumerate() {
            for atom in atoms {
                atom_component[*atom] = component_index;
            }
        }
        let structure_bonds = system
            .structure
            .bonds
            .iter()
            .map(|bond| pair_index(bond.first.index(), bond.second.index()))
            .collect::<HashSet<_>>();
        let topology_bonds = system
            .topology
            .bonds
            .iter()
            .map(|bond| pair_index(bond.atoms[0].index(), bond.atoms[1].index()))
            .collect::<HashSet<_>>();
        let constraint_pairs = system
            .topology
            .constraints
            .iter()
            .map(|constraint| pair_index(constraint.atoms[0].index(), constraint.atoms[1].index()))
            .collect::<HashSet<_>>();
        let represented_bonds = topology_bonds.union(&constraint_pairs).copied().collect();
        if !topology_bonds.is_subset(&structure_bonds)
            || !structure_bonds.is_subset(&represented_bonds)
        {
            return Err(MolError::invalid(
                "GROMACS structure bonds and topology bonds disagree",
            ));
        }
        for term in &system.hamiltonian.terms {
            let mut components = term.atoms().iter().map(|atom| atom_component[atom.index()]);
            let Some(first) = components.next() else {
                continue;
            };
            if components.any(|component| component != first) {
                return Err(MolError::invalid(
                    "GROMACS potential terms cannot cross molecule boundaries",
                ));
            }
        }
        for angle in &system.topology.angles {
            if atom_component[angle.atoms[0].index()] != atom_component[angle.atoms[1].index()]
                || atom_component[angle.atoms[0].index()] != atom_component[angle.atoms[2].index()]
            {
                return Err(MolError::invalid(
                    "GROMACS angles cannot cross molecule boundaries",
                ));
            }
        }
        for dihedral in &system.topology.dihedrals {
            let component = atom_component[dihedral.atoms[0].index()];
            if dihedral
                .atoms
                .iter()
                .any(|atom| atom_component[atom.index()] != component)
            {
                return Err(MolError::invalid(
                    "GROMACS dihedrals cannot cross molecule boundaries",
                ));
            }
        }
        for site in &system.topology.virtual_sites {
            let component = atom_component[site.atom.index()];
            if site
                .parents
                .iter()
                .any(|parent| atom_component[parent.index()] != component)
            {
                return Err(MolError::invalid(
                    "GROMACS virtual sites cannot cross molecule boundaries",
                ));
            }
        }
        let bond_terms = collect_bond_terms(system)?;
        let angle_terms = collect_angle_terms(system)?;
        let urey_bradley_terms = collect_urey_bradley_terms(system)?;
        let dihedral_terms = collect_dihedral_terms(system)?;
        let cmap = cmap_layout(system)?;
        let (lj_terms, coulomb_terms) = collect_exception_terms(system)?;
        validate_exception_terms(system, &lj_terms, &coulomb_terms)?;
        for exclusion in &system.topology.exclusions {
            if atom_component[exclusion.first.index()] != atom_component[exclusion.second.index()] {
                return Err(MolError::invalid(
                    "GROMACS exclusions cannot cross molecule boundaries",
                ));
            }
        }
        for exception in &system.topology.exceptions {
            if atom_component[exception.first.index()] != atom_component[exception.second.index()] {
                return Err(MolError::invalid(
                    "GROMACS exceptions cannot cross molecule boundaries",
                ));
            }
        }

        let mut molecules = vec![MoleculeData::default(); components.len()];
        for (index, bond) in system.topology.bonds.iter().enumerate() {
            molecules[atom_component[bond.atoms[0].index()]]
                .bonds
                .push(index);
        }
        for (index, angle) in system.topology.angles.iter().enumerate() {
            molecules[atom_component[angle.atoms[0].index()]]
                .angles
                .push(index);
        }
        for (index, dihedral) in system.topology.dihedrals.iter().enumerate() {
            molecules[atom_component[dihedral.atoms[0].index()]]
                .dihedrals
                .push(index);
        }
        for term in &system.hamiltonian.terms {
            if let PotentialTerm::Cmap { atoms, .. } = term {
                molecules[atom_component[atoms[0].index()]]
                    .cmaps
                    .push(atoms.map(|atom| atom.index()));
            } else if let PotentialTerm::PositionRestraint {
                atoms: [atom],
                force_constants_kj_per_mol_nm2,
                ..
            } = term
            {
                molecules[atom_component[atom.index()]]
                    .position_restraints
                    .push((
                        atom.index(),
                        format!("1 {}", force_constants_kj_per_mol_nm2.map(number).join(" ")),
                    ));
            } else if let PotentialTerm::FlatBottomRestraint {
                atoms: [atom],
                axes,
                radius_nm,
                inverted,
                force_constant_kj_per_mol_nm2,
                ..
            } = term
            {
                let geometry = match axes {
                    [true, true, true] => 1,
                    [true, false, false] => 3,
                    [false, true, false] => 4,
                    [false, false, true] => 5,
                    [false, true, true] => 6,
                    [true, false, true] => 7,
                    [true, true, false] => 8,
                    [false, false, false] => {
                        return Err(MolError::invalid("a flat-bottom restraint has no axis"))
                    }
                };
                if *inverted && *radius_nm == 0.0 {
                    continue; // It never acts, and GROMACS has no sign for it.
                }
                let radius = if *inverted { -radius_nm } else { *radius_nm };
                molecules[atom_component[atom.index()]]
                    .position_restraints
                    .push((
                        atom.index(),
                        format!(
                            "2 {geometry} {} {}",
                            number(radius),
                            number(*force_constant_kj_per_mol_nm2)
                        ),
                    ));
            }
        }
        for (index, site) in system.topology.virtual_sites.iter().enumerate() {
            molecules[atom_component[site.atom.index()]]
                .virtual_sites
                .push(index);
        }
        for (index, constraint) in system.topology.constraints.iter().enumerate() {
            molecules[atom_component[constraint.atoms[0].index()]]
                .constraints
                .push(index);
        }
        for (index, exclusion) in system.topology.exclusions.iter().enumerate() {
            molecules[atom_component[exclusion.first.index()]]
                .exclusions
                .push(index);
        }
        for (index, exception) in system.topology.exceptions.iter().enumerate() {
            molecules[atom_component[exception.first.index()]]
                .exceptions
                .push(index);
        }

        let mut layout = Self {
            molecule_types: Vec::new(),
            molecule_instances: Vec::new(),
            molecules,
            bond_terms,
            angle_terms,
            urey_bradley_terms,
            dihedral_terms,
            cmap,
        };
        let mut signatures = HashMap::<String, usize>::new();
        for (data_index, atoms) in components.iter().enumerate() {
            let signature =
                render_molecule("MOL", atoms, system, &layout.molecules[data_index], &layout)?;
            if let Some(index) = signatures.get(&signature) {
                let index = *index;
                match layout.molecule_instances.last_mut() {
                    Some((last, count)) if *last == index => *count += 1,
                    _ => layout.molecule_instances.push((index, 1)),
                }
            } else {
                let index = layout.molecule_types.len();
                signatures.insert(signature.clone(), index);
                layout.molecule_types.push(MoleculeType {
                    name: format!("M{}", index + 1),
                    atoms: atoms.clone(),
                    data_index,
                });
                layout.molecule_instances.push((index, 1));
            }
        }
        Ok(layout)
    }
}

/// Order of the functions of one dihedral.
fn function_rank(term: &PotentialTerm) -> u8 {
    match term {
        PotentialTerm::DihedralPeriodic { .. } => 0,
        PotentialTerm::DihedralRyckaertBellemans { .. } => 1,
        PotentialTerm::DihedralTabulated { .. } => 2,
        _ => 3,
    }
}

fn validate_nonbonded_rules(rules: &NonbondedRules) -> MolResult<()> {
    if rules.charge_scale_12 != 0.0
        || rules.charge_scale_13 != 0.0
        || rules.lj_scale_12 != 0.0
        || rules.lj_scale_13 != 0.0
    {
        return Err(MolError::unsupported(
            "GROMACS writer requires zero 1-2/1-3 nonbonded scaling",
        ));
    }
    if rules.lj_scale_14 < 0.0 || rules.charge_scale_14 < 0.0 {
        return Err(MolError::invalid(
            "GROMACS 1-4 nonbonded scales must be nonnegative",
        ));
    }
    Ok(())
}

fn connected_components(system: &GromacsSystem) -> MolResult<Vec<Vec<usize>>> {
    let atom_count = system.structure.atoms.len();
    let mut adjacency = vec![Vec::new(); atom_count];
    for bond in &system.topology.bonds {
        let first = bond.atoms[0].index();
        let second = bond.atoms[1].index();
        adjacency[first].push(second);
        adjacency[second].push(first);
    }
    for constraint in &system.topology.constraints {
        let first = constraint.atoms[0].index();
        let second = constraint.atoms[1].index();
        adjacency[first].push(second);
        adjacency[second].push(first);
    }
    for site in &system.topology.virtual_sites {
        for parent in &site.parents {
            adjacency[site.atom.index()].push(parent.index());
            adjacency[parent.index()].push(site.atom.index());
        }
    }
    let mut seen = vec![false; atom_count];
    let mut components = Vec::new();
    for start in 0..atom_count {
        if seen[start] {
            continue;
        }
        let mut stack = vec![start];
        seen[start] = true;
        let mut atoms = Vec::new();
        while let Some(atom) = stack.pop() {
            atoms.push(atom);
            for neighbor in &adjacency[atom] {
                if !seen[*neighbor] {
                    seen[*neighbor] = true;
                    stack.push(*neighbor);
                }
            }
        }
        atoms.sort_unstable();
        if atoms
            .last()
            .is_some_and(|last| *last + 1 - atoms[0] != atoms.len())
        {
            return Err(MolError::invalid(
                "GROMACS molecule atoms must be contiguous in the source system",
            ));
        }
        components.push(atoms);
    }
    Ok(components)
}

fn collect_bond_terms(system: &GromacsSystem) -> MolResult<HashMap<(usize, usize), PotentialTerm>> {
    let mut terms = HashMap::new();
    let constrained = system
        .topology
        .constraints
        .iter()
        .map(|constraint| pair_index(constraint.atoms[0].index(), constraint.atoms[1].index()))
        .collect::<HashSet<_>>();
    for term in &system.hamiltonian.terms {
        if let PotentialTerm::BondHarmonic { atoms, .. } = term {
            let key = pair_index(atoms[0].index(), atoms[1].index());
            if constrained.contains(&key) {
                return Err(MolError::invalid(
                    "GROMACS constrained bonds must not retain harmonic bond terms",
                ));
            }
            if terms.insert(key, term.clone()).is_some() {
                return Err(MolError::invalid("duplicate GROMACS harmonic bond term"));
            }
        }
    }
    let topology = system
        .topology
        .bonds
        .iter()
        .filter(|bond| {
            !constrained.contains(&pair_index(bond.atoms[0].index(), bond.atoms[1].index()))
        })
        .map(|bond| pair_index(bond.atoms[0].index(), bond.atoms[1].index()))
        .collect::<HashSet<_>>();
    if topology != terms.keys().copied().collect() {
        return Err(MolError::invalid(
            "GROMACS harmonic bond terms do not match topology bonds",
        ));
    }
    Ok(terms)
}

fn collect_angle_terms(system: &GromacsSystem) -> MolResult<HashMap<[usize; 3], PotentialTerm>> {
    let mut terms = HashMap::new();
    for term in &system.hamiltonian.terms {
        if let PotentialTerm::AngleHarmonic { atoms, .. } = term {
            let key = angle_key([atoms[0].index(), atoms[1].index(), atoms[2].index()]);
            if terms.insert(key, term.clone()).is_some() {
                return Err(MolError::invalid("duplicate GROMACS harmonic angle term"));
            }
        }
    }
    let topology = system
        .topology
        .angles
        .iter()
        .map(|angle| {
            angle_key([
                angle.atoms[0].index(),
                angle.atoms[1].index(),
                angle.atoms[2].index(),
            ])
        })
        .collect::<HashSet<_>>();
    if topology != terms.keys().copied().collect() {
        return Err(MolError::invalid(
            "GROMACS harmonic angle terms do not match topology angles",
        ));
    }
    Ok(terms)
}

fn collect_urey_bradley_terms(
    system: &GromacsSystem,
) -> MolResult<HashMap<[usize; 3], PotentialTerm>> {
    let mut terms = HashMap::new();
    for term in &system.hamiltonian.terms {
        if let PotentialTerm::UreyBradley { atoms, .. } = term {
            let key = angle_key([atoms[0].index(), atoms[1].index(), atoms[2].index()]);
            if terms.insert(key, term.clone()).is_some() {
                return Err(MolError::invalid("duplicate GROMACS Urey-Bradley term"));
            }
        }
    }
    let topology = system
        .topology
        .angles
        .iter()
        .map(|angle| {
            angle_key([
                angle.atoms[0].index(),
                angle.atoms[1].index(),
                angle.atoms[2].index(),
            ])
        })
        .collect::<HashSet<_>>();
    if !terms.keys().all(|key| topology.contains(key)) {
        return Err(MolError::invalid(
            "GROMACS Urey-Bradley terms must belong to topology angles",
        ));
    }
    Ok(terms)
}

fn collect_dihedral_terms(system: &GromacsSystem) -> MolResult<DihedralTerms> {
    let mut terms = HashMap::<_, Vec<_>>::new();
    for term in &system.hamiltonian.terms {
        if let PotentialTerm::DihedralRyckaertBellemans { atoms, .. }
        | PotentialTerm::DihedralTabulated { atoms, .. } = term
        {
            let kind = DihedralKind::Proper;
            let atoms = atoms.map(|atom| atom.index());
            let key = (dihedral_key_for_kind(atoms, kind), kind);
            terms.entry(key).or_default().push(term.clone());
        } else if let PotentialTerm::DihedralPeriodic { atoms, kind, .. } = term {
            let key = (
                dihedral_key_for_kind(
                    [
                        atoms[0].index(),
                        atoms[1].index(),
                        atoms[2].index(),
                        atoms[3].index(),
                    ],
                    *kind,
                ),
                *kind,
            );
            terms.entry(key).or_default().push(term.clone());
        } else if let PotentialTerm::ImproperHarmonic { atoms, .. } = term {
            let key = (
                dihedral_key_for_kind(
                    [
                        atoms[0].index(),
                        atoms[1].index(),
                        atoms[2].index(),
                        atoms[3].index(),
                    ],
                    DihedralKind::Improper,
                ),
                DihedralKind::Improper,
            );
            terms.entry(key).or_default().push(term.clone());
        }
    }
    let topology = system
        .topology
        .dihedrals
        .iter()
        .map(|dihedral| {
            (
                dihedral_key_for_kind(
                    [
                        dihedral.atoms[0].index(),
                        dihedral.atoms[1].index(),
                        dihedral.atoms[2].index(),
                        dihedral.atoms[3].index(),
                    ],
                    dihedral.kind,
                ),
                dihedral.kind,
            )
        })
        .collect::<HashSet<_>>();
    if topology != terms.keys().copied().collect() {
        return Err(MolError::invalid(
            "GROMACS periodic torsion terms do not match topology dihedrals",
        ));
    }
    Ok(terms)
}

fn collect_exception_terms(
    system: &GromacsSystem,
) -> MolResult<(ExceptionLjTerms, ExceptionCoulombTerms)> {
    let exception_keys = system
        .topology
        .exceptions
        .iter()
        .map(|exception| pair_index(exception.first.index(), exception.second.index()))
        .collect::<HashSet<_>>();
    let mut lj_terms = HashMap::new();
    let mut coulomb_terms = HashMap::new();
    for term in &system.hamiltonian.terms {
        match term {
            PotentialTerm::NonbondedLj126 {
                atoms,
                sigma,
                epsilon_kj_per_mol,
                ..
            } => {
                let key = pair_index(atoms[0].index(), atoms[1].index());
                if !exception_keys.contains(&key) {
                    return Err(MolError::invalid(
                        "GROMACS explicit LJ terms must belong to topology exceptions",
                    ));
                }
                if lj_terms
                    .insert(key, (*sigma, *epsilon_kj_per_mol))
                    .is_some()
                {
                    return Err(MolError::invalid("duplicate GROMACS LJ exception term"));
                }
            }
            PotentialTerm::NonbondedCoulomb {
                atoms,
                charge_product_e2,
                ..
            } => {
                let key = pair_index(atoms[0].index(), atoms[1].index());
                if !exception_keys.contains(&key) {
                    return Err(MolError::invalid(
                        "GROMACS explicit Coulomb terms must belong to topology exceptions",
                    ));
                }
                if coulomb_terms.insert(key, *charge_product_e2).is_some() {
                    return Err(MolError::invalid(
                        "duplicate GROMACS Coulomb exception term",
                    ));
                }
            }
            _ => {}
        }
    }
    Ok((lj_terms, coulomb_terms))
}

fn validate_exception_terms(
    system: &GromacsSystem,
    lj_terms: &ExceptionLjTerms,
    coulomb_terms: &ExceptionCoulombTerms,
) -> MolResult<()> {
    let pairwise = pairwise_terms(system)?;
    if pairwise.excluded != PairwiseNonbonded::excluded_pairs(&system.topology) {
        return Err(MolError::invalid(
            "GROMACS pairwise exclusions do not match topology exclusions and exceptions",
        ));
    }
    for exception in &system.topology.exceptions {
        if exception.charge_scale < 0.0 || exception.lj_scale < 0.0 {
            return Err(MolError::invalid(
                "GROMACS exception scales must be nonnegative",
            ));
        }
        let key = pair_index(exception.first.index(), exception.second.index());
        let expected = exception_values(exception, pairwise)?;
        match (lj_terms.get(&key), coulomb_terms.get(&key)) {
            (Some((sigma, epsilon)), charge) => {
                let charge_matches = match (charge, expected.charge_product) {
                    (None, 0.0) => true,
                    (Some(value), expected) => close(*value, expected),
                    (None, _) => false,
                };
                if !close(sigma.as_nm(), expected.sigma)
                    || !close(*epsilon, expected.epsilon)
                    || !charge_matches
                {
                    return Err(MolError::invalid(format!(
                        "GROMACS exception terms do not match topology parameters for {key:?}"
                    )));
                }
            }
            (None, Some(charge)) => {
                if expected.epsilon != 0.0 || !close(*charge, expected.charge_product) {
                    return Err(MolError::invalid(format!(
                        "GROMACS exception terms do not match topology parameters for {key:?}"
                    )));
                }
            }
            (None, None) if expected.epsilon == 0.0 && expected.charge_product == 0.0 => {}
            (None, None) => {
                return Err(MolError::invalid(format!(
                    "GROMACS exception {key:?} has no explicit nonbonded terms"
                )))
            }
        }
    }
    Ok(())
}

fn render_top(system: &GromacsSystem, layout: &Layout) -> MolResult<String> {
    let pairwise = pairwise_terms(system)?;
    let mut output = String::from("; Generated by Molecular SDK\n[ defaults ]\n");
    output.push_str(&format!(
        "1 {} no {} {}\n",
        combination_rule_number(system.hamiltonian.nonbonded.combination_rule),
        number(system.hamiltonian.nonbonded.lj_scale_14),
        number(system.hamiltonian.nonbonded.charge_scale_14)
    ));
    output.push_str("\n[ atomtypes ]\n");
    for type_index in 0..pairwise.type_count {
        let parameters = pairwise
            .lj_parameters(type_index, type_index)
            .ok_or_else(|| MolError::invalid("GROMACS Lennard-Jones type table is incomplete"))?;
        let (v, w) = lj_vw(system.hamiltonian.nonbonded.combination_rule, parameters);
        let representative = system
            .structure
            .atoms
            .iter()
            .find(|atom| pairwise.type_indexes[atom.id.index()] == type_index);
        let mass = representative
            .and_then(|atom| atom.mass)
            .map_or(0.0, |mass| mass.as_da());
        let atomic_number = representative
            .and_then(|atom| atom.element.as_deref())
            .map_or(0, atomic_number);
        output.push_str(&format!(
            "T{} {} {} 0 A {} {}\n",
            type_index + 1,
            atomic_number,
            number(mass),
            number(v),
            number(w)
        ));
    }
    for (name, base) in &layout.cmap.refined {
        let parameters = pairwise
            .lj_parameters(*base, *base)
            .ok_or_else(|| MolError::invalid("GROMACS Lennard-Jones type table is incomplete"))?;
        let (v, w) = lj_vw(system.hamiltonian.nonbonded.combination_rule, parameters);
        let representative = system
            .structure
            .atoms
            .iter()
            .find(|atom| layout.cmap.atom_types[atom.id.index()] == *name);
        let mass = representative
            .and_then(|atom| atom.mass)
            .map_or(0.0, |mass| mass.as_da());
        let atomic_number = representative
            .and_then(|atom| atom.element.as_deref())
            .map_or(0, atomic_number);
        output.push_str(&format!(
            "{} {} {} 0 A {} {}\n",
            name,
            atomic_number,
            number(mass),
            number(v),
            number(w)
        ));
    }
    let overrides = nonbonded_overrides(system)?;
    if !overrides.is_empty() {
        let variants = |type_index: usize| {
            std::iter::once(format!("T{}", type_index + 1)).chain(
                layout
                    .cmap
                    .refined
                    .iter()
                    .filter(move |(_, base)| *base == type_index)
                    .map(|(name, _)| name.clone()),
            )
        };
        output.push_str("\n[ nonbond_params ]\n");
        for (first, second, v, w) in overrides {
            for first_name in variants(first) {
                for second_name in variants(second) {
                    output.push_str(&format!(
                        "{first_name} {second_name} 1 {} {}\n",
                        number(v),
                        number(w)
                    ));
                }
            }
        }
    }
    if !layout.cmap.tuples.is_empty() {
        output.push_str("\n[ cmaptypes ]\n");
        for (names, grid_index) in &layout.cmap.tuples {
            let grid = &system.hamiltonian.cmap_grids[*grid_index];
            output.push_str(&format!(
                "{} 1 {} {} \\\n",
                names.join(" "),
                grid.size,
                grid.size
            ));
            let chunks = grid.energies_kj_per_mol.chunks(10).collect::<Vec<_>>();
            for (index, chunk) in chunks.iter().enumerate() {
                let line = chunk
                    .iter()
                    .map(|value| number(*value))
                    .collect::<Vec<_>>()
                    .join(" ");
                output.push_str(&line);
                output.push_str(if index + 1 == chunks.len() {
                    "\n"
                } else {
                    " \\\n"
                });
            }
        }
    }
    for molecule in &layout.molecule_types {
        output.push('\n');
        output.push_str(&render_molecule(
            &molecule.name,
            &molecule.atoms,
            system,
            &layout.molecules[molecule.data_index],
            layout,
        )?);
    }
    output.push_str("\n[ system ]\n");
    output.push_str(system.system_name.as_deref().unwrap_or("Molecular SDK"));
    output.push_str("\n\n[ molecules ]\n");
    for (index, count) in &layout.molecule_instances {
        output.push_str(&format!(
            "{} {}\n",
            layout.molecule_types[*index].name, count
        ));
    }
    Ok(output)
}

fn render_molecule(
    name: &str,
    atoms: &[usize],
    system: &GromacsSystem,
    data: &MoleculeData,
    layout: &Layout,
) -> MolResult<String> {
    let pairwise = pairwise_terms(system)?;
    let local = atoms
        .iter()
        .enumerate()
        .map(|(local, global)| (*global, local))
        .collect::<HashMap<_, _>>();
    let mut output = String::from("[ moleculetype ]\n");
    output.push_str(&format!("{name} 0\n\n[ atoms ]\n"));
    let mut residue_numbers = HashMap::<usize, i32>::new();
    for (local_index, global_index) in atoms.iter().copied().enumerate() {
        let atom = &system.structure.atoms[global_index];
        let residue_index = atom
            .residue
            .map(|residue| residue.index())
            .unwrap_or(usize::MAX);
        let residue_number = if let Some(number) = residue_numbers.get(&residue_index) {
            *number
        } else {
            let number = residue_numbers.len() as i32 + 1;
            residue_numbers.insert(residue_index, number);
            number
        };
        let residue_name = atom
            .residue
            .and_then(|residue| system.structure.residues.get(residue.index()))
            .map(|residue| gro_token(&residue.name, "MOL", 5))
            .unwrap_or_else(|| "MOL".to_owned());
        let mass = atom
            .mass
            .ok_or_else(|| MolError::invalid("GROMACS atom mass is missing"))?;
        output.push_str(&format!(
            "{} {} {} {} {} {} {} {}\n",
            local_index + 1,
            layout.cmap.atom_types[global_index],
            residue_number,
            residue_name,
            gro_token(
                &atom.name,
                &format!("A{:04X}", (global_index + 1) % 0x1_0000),
                5
            ),
            local_index + 1,
            number(pairwise.charges_e[global_index]),
            number(mass.as_da())
        ));
    }

    let constrained_pairs = data
        .constraints
        .iter()
        .map(|index| &system.topology.constraints[*index])
        .map(|constraint| pair_index(constraint.atoms[0].index(), constraint.atoms[1].index()))
        .collect::<HashSet<_>>();
    let mut bonds = data
        .bonds
        .iter()
        .map(|index| &system.topology.bonds[*index])
        .filter(|bond| {
            local.contains_key(&bond.atoms[0].index())
                && local.contains_key(&bond.atoms[1].index())
                && !constrained_pairs
                    .contains(&pair_index(bond.atoms[0].index(), bond.atoms[1].index()))
        })
        .map(|bond| {
            let first = local[&bond.atoms[0].index()];
            let second = local[&bond.atoms[1].index()];
            (first.min(second), first.max(second))
        })
        .collect::<Vec<_>>();
    bonds.sort_unstable();
    if !bonds.is_empty() {
        output.push_str("\n[ bonds ]\n");
        for (first, second) in bonds {
            let term = layout
                .bond_terms
                .get(&(atoms[first], atoms[second]))
                .ok_or_else(|| MolError::invalid("missing GROMACS bond term"))?;
            if let PotentialTerm::BondHarmonic {
                equilibrium,
                force_constant_kj_per_mol_nm2,
                ..
            } = term
            {
                output.push_str(&format!(
                    "{} {} 1 {} {}\n",
                    first + 1,
                    second + 1,
                    number(equilibrium.as_nm()),
                    number(*force_constant_kj_per_mol_nm2)
                ));
            }
        }
    }

    let mut angles = data
        .angles
        .iter()
        .map(|index| &system.topology.angles[*index])
        .filter(|angle| {
            angle
                .atoms
                .iter()
                .all(|atom| local.contains_key(&atom.index()))
        })
        .map(|angle| {
            angle_key([
                local[&angle.atoms[0].index()],
                local[&angle.atoms[1].index()],
                local[&angle.atoms[2].index()],
            ])
        })
        .collect::<Vec<_>>();
    angles.sort_unstable();
    if !angles.is_empty() {
        output.push_str("\n[ angles ]\n");
        for key in angles {
            let global_key = angle_key([atoms[key[0]], atoms[key[1]], atoms[key[2]]]);
            let term = layout
                .angle_terms
                .get(&global_key)
                .ok_or_else(|| MolError::invalid("missing GROMACS angle term"))?;
            if let PotentialTerm::AngleHarmonic {
                equilibrium,
                force_constant_kj_per_mol_rad2,
                ..
            } = term
            {
                if let Some(PotentialTerm::UreyBradley {
                    equilibrium: ub_equilibrium,
                    force_constant_kj_per_mol_nm2: ub_constant,
                    ..
                }) = layout.urey_bradley_terms.get(&global_key)
                {
                    output.push_str(&format!(
                        "{} {} {} 5 {} {} {} {}\n",
                        key[0] + 1,
                        key[1] + 1,
                        key[2] + 1,
                        number(equilibrium.as_rad().to_degrees()),
                        number(*force_constant_kj_per_mol_rad2),
                        number(ub_equilibrium.as_nm()),
                        number(*ub_constant)
                    ));
                } else {
                    output.push_str(&format!(
                        "{} {} {} 1 {} {}\n",
                        key[0] + 1,
                        key[1] + 1,
                        key[2] + 1,
                        number(equilibrium.as_rad().to_degrees()),
                        number(*force_constant_kj_per_mol_rad2)
                    ));
                }
            }
        }
    }

    let mut dihedrals = data
        .dihedrals
        .iter()
        .map(|index| &system.topology.dihedrals[*index])
        .filter(|dihedral| {
            dihedral
                .atoms
                .iter()
                .all(|atom| local.contains_key(&atom.index()))
        })
        .map(|dihedral| {
            let atoms = [
                local[&dihedral.atoms[0].index()],
                local[&dihedral.atoms[1].index()],
                local[&dihedral.atoms[2].index()],
                local[&dihedral.atoms[3].index()],
            ];
            (atoms, dihedral.kind)
        })
        .collect::<Vec<_>>();
    dihedrals.sort_by(|left, right| {
        dihedral_key_for_kind(left.0, left.1)
            .cmp(&dihedral_key_for_kind(right.0, right.1))
            .then_with(|| kind_rank(left.1).cmp(&kind_rank(right.1)))
    });
    if !dihedrals.is_empty() {
        output.push_str("\n[ dihedrals ]\n");
        for (key, kind) in dihedrals {
            let global_key = (
                dihedral_key_for_kind(
                    [atoms[key[0]], atoms[key[1]], atoms[key[2]], atoms[key[3]]],
                    kind,
                ),
                kind,
            );
            let mut terms = layout
                .dihedral_terms
                .get(&global_key)
                .cloned()
                .unwrap_or_default();
            terms.sort_by(|left, right| match (left, right) {
                (
                    PotentialTerm::DihedralPeriodic {
                        periodicity: left_periodicity,
                        phase: left_phase,
                        force_constant_kj_per_mol: left_constant,
                        ..
                    },
                    PotentialTerm::DihedralPeriodic {
                        periodicity: right_periodicity,
                        phase: right_phase,
                        force_constant_kj_per_mol: right_constant,
                        ..
                    },
                ) => (*left_periodicity, left_phase.as_rad(), *left_constant)
                    .partial_cmp(&(*right_periodicity, right_phase.as_rad(), *right_constant))
                    .unwrap_or(std::cmp::Ordering::Equal),
                _ => function_rank(left).cmp(&function_rank(right)),
            });
            for term in terms {
                if let PotentialTerm::DihedralRyckaertBellemans {
                    coefficients_kj_per_mol,
                    ..
                } = term
                {
                    output.push_str(&format!(
                        "{} {} {} {} 3 {}\n",
                        key[0] + 1,
                        key[1] + 1,
                        key[2] + 1,
                        key[3] + 1,
                        coefficients_kj_per_mol.map(number).join(" ")
                    ));
                } else if let PotentialTerm::DihedralTabulated { table, scale, .. } = term {
                    output.push_str(&format!(
                        "{} {} {} {} 8 {table} {}\n",
                        key[0] + 1,
                        key[1] + 1,
                        key[2] + 1,
                        key[3] + 1,
                        number(scale)
                    ));
                } else if let PotentialTerm::ImproperHarmonic {
                    equilibrium,
                    force_constant_kj_per_mol_rad2,
                    ..
                } = term
                {
                    output.push_str(&format!(
                        "{} {} {} {} 2 {} {}\n",
                        key[0] + 1,
                        key[1] + 1,
                        key[2] + 1,
                        key[3] + 1,
                        number(equilibrium.as_rad().to_degrees()),
                        number(force_constant_kj_per_mol_rad2)
                    ));
                } else if let PotentialTerm::DihedralPeriodic {
                    force_constant_kj_per_mol,
                    periodicity,
                    phase,
                    ..
                } = term
                {
                    let function = if kind == DihedralKind::Proper { 9 } else { 4 };
                    output.push_str(&format!(
                        "{} {} {} {} {} {} {} {}\n",
                        key[0] + 1,
                        key[1] + 1,
                        key[2] + 1,
                        key[3] + 1,
                        function,
                        number(phase.as_rad().to_degrees()),
                        number(force_constant_kj_per_mol),
                        periodicity
                    ));
                }
            }
        }
    }

    let mut cmaps = data
        .cmaps
        .iter()
        .map(|atoms| atoms.map(|atom| local[&atom]))
        .collect::<Vec<_>>();
    cmaps.sort_unstable();
    if !cmaps.is_empty() {
        output.push_str("\n[ cmap ]\n");
        for atoms in cmaps {
            output.push_str(&format!(
                "{} {} {} {} {} 1\n",
                atoms[0] + 1,
                atoms[1] + 1,
                atoms[2] + 1,
                atoms[3] + 1,
                atoms[4] + 1
            ));
        }
    }

    let mut restraints = data
        .position_restraints
        .iter()
        .map(|(atom, parameters)| (local[atom], parameters))
        .collect::<Vec<_>>();
    restraints.sort_by_key(|(atom, _)| *atom);
    if !restraints.is_empty() {
        output.push_str("\n[ position_restraints ]\n");
        for (atom, parameters) in restraints {
            output.push_str(&format!("{} {parameters}\n", atom + 1));
        }
    }

    let virtual_sites = data
        .virtual_sites
        .iter()
        .map(|index| &system.topology.virtual_sites[*index])
        .filter(|site| {
            local.contains_key(&site.atom.index())
                && site
                    .parents
                    .iter()
                    .all(|parent| local.contains_key(&parent.index()))
        })
        .map(|site| {
            let atom = local[&site.atom.index()];
            let parents = site
                .parents
                .iter()
                .map(|parent| local[&parent.index()])
                .collect::<Vec<_>>();
            (atom, parents, &site.geometry)
        })
        .collect::<Vec<_>>();
    if !virtual_sites.is_empty() {
        let mut vs2 = Vec::new();
        let mut vs3 = Vec::new();
        for (atom, parents, geometry) in &virtual_sites {
            match geometry {
                mol_model::VirtualSiteGeometry::Linear { weights }
                    if parents.len() == 2
                        && weights.len() == 2
                        && (weights[0] + weights[1] - 1.0).abs() <= 1.0e-12 =>
                {
                    vs2.push(format!(
                        "{} {} {} 1 {}\n",
                        atom + 1,
                        parents[0] + 1,
                        parents[1] + 1,
                        number(weights[1])
                    ));
                }
                mol_model::VirtualSiteGeometry::Linear { weights }
                    if parents.len() == 3
                        && weights.len() == 3
                        && (weights[0] + weights[1] + weights[2] - 1.0).abs() <= 1.0e-12 =>
                {
                    vs3.push(format!(
                        "{} {} {} {} 1 {} {}\n",
                        atom + 1,
                        parents[0] + 1,
                        parents[1] + 1,
                        parents[2] + 1,
                        number(weights[1]),
                        number(weights[2])
                    ));
                }
                mol_model::VirtualSiteGeometry::OutOfPlane {
                    weights,
                    cross_coefficient,
                } if parents.len() == 3
                    && (weights[0] + weights[1] + weights[2] - 1.0).abs() <= 1.0e-12 =>
                {
                    vs3.push(format!(
                        "{} {} {} {} 4 {} {} {}\n",
                        atom + 1,
                        parents[0] + 1,
                        parents[1] + 1,
                        parents[2] + 1,
                        number(weights[1]),
                        number(weights[2]),
                        number(*cross_coefficient)
                    ));
                }
                _ => {
                    let site = geometry.fixed_distance().ok_or_else(|| {
                        MolError::unsupported(
                            "GROMACS has no virtual site with this geometry; it needs weights that add up to one, or a fixed distance from the first parent in the plane of the parents",
                        )
                    })?;
                    let indexes = std::iter::once(atom)
                        .chain(parents)
                        .map(|index| (index + 1).to_string())
                        .collect::<Vec<_>>()
                        .join(" ");
                    match site {
                        FixedDistanceSite::Line { distance_nm } => {
                            vs2.push(format!("{indexes} 2 {}\n", number(distance_nm)));
                        }
                        FixedDistanceSite::Plane {
                            fraction,
                            distance_nm,
                        } => vs3.push(format!(
                            "{indexes} 2 {} {}\n",
                            number(fraction),
                            number(distance_nm)
                        )),
                        FixedDistanceSite::Angle {
                            angle_rad,
                            distance_nm,
                        } => vs3.push(format!(
                            "{indexes} 3 {} {}\n",
                            number(angle_rad.to_degrees()),
                            number(distance_nm)
                        )),
                    }
                }
            }
        }
        if !vs2.is_empty() {
            output.push_str("\n[ virtual_sites2 ]\n");
            for line in vs2 {
                output.push_str(&line);
            }
        }
        if !vs3.is_empty() {
            output.push_str("\n[ virtual_sites3 ]\n");
            for line in vs3 {
                output.push_str(&line);
            }
        }
    }

    let mut constraints = data
        .constraints
        .iter()
        .map(|index| &system.topology.constraints[*index])
        .filter(|constraint| {
            constraint
                .atoms
                .iter()
                .all(|atom| local.contains_key(&atom.index()))
        })
        .map(|constraint| {
            (
                local[&constraint.atoms[0].index()],
                local[&constraint.atoms[1].index()],
                constraint.distance,
            )
        })
        .collect::<Vec<_>>();
    constraints.sort_by_key(|left| (left.0, left.1));
    let mut settles = Vec::new();
    let mut settle_pairs = HashSet::new();
    for (index, global) in atoms.iter().copied().enumerate() {
        if index + 2 >= atoms.len()
            || !is_oxygen(&system.structure.atoms[global])
            || !is_hydrogen(&system.structure.atoms[atoms[index + 1]])
            || !is_hydrogen(&system.structure.atoms[atoms[index + 2]])
        {
            continue;
        }
        let oxygen = index;
        let first = index + 1;
        let second = index + 2;
        let pairs = [
            pair_index(oxygen, first),
            pair_index(oxygen, second),
            pair_index(first, second),
        ];
        if constraints.iter().any(|(left, right, _)| {
            let key = pair_index(*left, *right);
            !pairs.contains(&key)
                && (key.0 == oxygen
                    || key.1 == oxygen
                    || key.0 == first
                    || key.1 == first
                    || key.0 == second
                    || key.1 == second)
        }) {
            continue;
        }
        let distance = |key| {
            constraints
                .iter()
                .find(|(left, right, _)| pair_index(*left, *right) == key)
                .map(|(_, _, distance)| *distance)
        };
        let (Some(first_distance), Some(second_distance), Some(hydrogen_distance)) =
            (distance(pairs[0]), distance(pairs[1]), distance(pairs[2]))
        else {
            continue;
        };
        if (first_distance.as_nm() - second_distance.as_nm()).abs() > 1.0e-6 {
            continue;
        }
        settles.push((oxygen, first_distance, hydrogen_distance));
        settle_pairs.extend(pairs);
    }
    if !settles.is_empty() {
        output.push_str("\n[ settles ]\n");
        for (oxygen, bond, hydrogens) in settles {
            output.push_str(&format!(
                "{} 1 {} {}\n",
                oxygen + 1,
                number(bond.as_nm()),
                number(hydrogens.as_nm())
            ));
        }
    }
    constraints.retain(|(first, second, _)| !settle_pairs.contains(&pair_index(*first, *second)));
    if !constraints.is_empty() {
        output.push_str("\n[ constraints ]\n");
        for (first, second, distance) in constraints {
            let is_bond = data.bonds.iter().any(|index| {
                let bond = &system.topology.bonds[*index];
                let bond_first = local[&bond.atoms[0].index()];
                let bond_second = local[&bond.atoms[1].index()];
                pair_index(bond_first, bond_second) == pair_index(first, second)
            });
            let function = if is_bond { 1 } else { 2 };
            output.push_str(&format!(
                "{} {} {} {}\n",
                first + 1,
                second + 1,
                function,
                number(distance.as_nm())
            ));
        }
    }

    let mut exclusions = data
        .exclusions
        .iter()
        .map(|index| &system.topology.exclusions[*index])
        .map(|exclusion| (exclusion.first, exclusion.second))
        .chain(
            data.exceptions
                .iter()
                .map(|index| &system.topology.exceptions[*index])
                .map(|exception| (exception.first, exception.second)),
        )
        .filter(|(first, second)| {
            local.contains_key(&first.index()) && local.contains_key(&second.index())
        })
        .map(|(first, second)| (local[&first.index()], local[&second.index()]))
        .collect::<Vec<_>>();
    exclusions.sort_unstable();
    exclusions.dedup();
    if !exclusions.is_empty() {
        output.push_str("\n[ exclusions ]\n");
        for (first, second) in exclusions {
            output.push_str(&format!("{} {}\n", first + 1, second + 1));
        }
    }

    let mut exceptions = data
        .exceptions
        .iter()
        .map(|index| &system.topology.exceptions[*index])
        .filter(|exception| {
            local.contains_key(&exception.first.index())
                && local.contains_key(&exception.second.index())
        })
        .collect::<Vec<_>>();
    exceptions.sort_by_key(|exception| {
        (
            local[&exception.first.index()],
            local[&exception.second.index()],
        )
    });
    if !exceptions.is_empty() {
        output.push_str("\n[ pairs ]\n");
        for exception in exceptions {
            let first = local[&exception.first.index()];
            let second = local[&exception.second.index()];
            let values = exception_values(exception, pairwise)?;
            let (charge_scale, first_charge, second_charge) = pair_charges(
                exception,
                pairwise.charges_e[exception.first.index()],
                pairwise.charges_e[exception.second.index()],
                values.charge_product,
            )?;
            let (v, w) = lj_vw(
                system.hamiltonian.nonbonded.combination_rule,
                mol_model::LjParameters::new(mol_core::Length::new(values.sigma), values.epsilon),
            );
            output.push_str(&format!(
                "{} {} 2 {} {} {} {} {}\n",
                first + 1,
                second + 1,
                number(charge_scale),
                number(first_charge),
                number(second_charge),
                number(v),
                number(w)
            ));
        }
    }
    Ok(output)
}

fn pairwise_terms(system: &GromacsSystem) -> MolResult<&PairwiseNonbonded> {
    system
        .hamiltonian
        .pairwise
        .as_ref()
        .ok_or_else(|| MolError::invalid("GROMACS writer requires pairwise nonbonded parameters"))
}

fn nonbonded_overrides(system: &GromacsSystem) -> MolResult<Vec<(usize, usize, f64, f64)>> {
    let pairwise = pairwise_terms(system)?;
    let rule = system.hamiltonian.nonbonded.combination_rule;
    let mut overrides = Vec::new();
    for high in 0..pairwise.type_count {
        for low in 0..high {
            let (Some(first), Some(second), Some(mixed)) = (
                pairwise.lj_parameters(low, low),
                pairwise.lj_parameters(high, high),
                pairwise.lj_parameters(low, high),
            ) else {
                return Err(MolError::invalid(
                    "GROMACS Lennard-Jones type table is incomplete",
                ));
            };
            let (expected_v, expected_w) = match rule {
                CombinationRule::C6C12Geometric => {
                    let (first_v, first_w) = lj_vw(rule, first);
                    let (second_v, second_w) = lj_vw(rule, second);
                    ((first_v * second_v).sqrt(), (first_w * second_w).sqrt())
                }
                CombinationRule::LorentzBerthelot => (
                    (first.sigma.as_nm() + second.sigma.as_nm()) / 2.0,
                    (first.epsilon_kj_per_mol * second.epsilon_kj_per_mol).sqrt(),
                ),
                CombinationRule::Geometric => (
                    (first.sigma.as_nm() * second.sigma.as_nm()).sqrt(),
                    (first.epsilon_kj_per_mol * second.epsilon_kj_per_mol).sqrt(),
                ),
            };
            let (actual_v, actual_w) = lj_vw(rule, mixed);
            if (actual_v != 0.0 || expected_v != 0.0)
                && (actual_w != 0.0 || expected_w != 0.0)
                && (!close(actual_v, expected_v) || !close(actual_w, expected_w))
            {
                overrides.push((low, high, actual_v, actual_w));
            }
        }
    }
    Ok(overrides)
}

fn lj_vw(rule: CombinationRule, parameters: mol_model::LjParameters) -> (f64, f64) {
    if parameters.epsilon_kj_per_mol == 0.0 {
        return (0.0, 0.0);
    }
    match rule {
        CombinationRule::C6C12Geometric => {
            let sigma = parameters.sigma.as_nm();
            (
                4.0 * parameters.epsilon_kj_per_mol * sigma.powi(6),
                4.0 * parameters.epsilon_kj_per_mol * sigma.powi(12),
            )
        }
        CombinationRule::LorentzBerthelot | CombinationRule::Geometric => {
            (parameters.sigma.as_nm(), parameters.epsilon_kj_per_mol)
        }
    }
}

struct ExceptionValues {
    charge_product: f64,
    sigma: f64,
    epsilon: f64,
}

fn exception_values(
    exception: &mol_model::ExceptionPair,
    pairwise: &PairwiseNonbonded,
) -> MolResult<ExceptionValues> {
    let first_type = pairwise.type_indexes[exception.first.index()];
    let second_type = pairwise.type_indexes[exception.second.index()];
    let mixed = pairwise
        .lj_parameters(first_type, second_type)
        .ok_or_else(|| MolError::invalid("GROMACS exception LJ type is out of bounds"))?;
    let (sigma, epsilon) = match (exception.lj_sigma, exception.lj_epsilon_kj_per_mol) {
        (Some(sigma), Some(epsilon)) => (sigma.as_nm(), epsilon),
        (None, None) => (
            mixed.sigma.as_nm(),
            mixed.epsilon_kj_per_mol * exception.lj_scale,
        ),
        _ => {
            return Err(MolError::invalid(
                "GROMACS exception LJ overrides must provide both sigma and epsilon",
            ))
        }
    };
    let charge_product = exception.charge_product_e2.unwrap_or_else(|| {
        pairwise.charges_e[exception.first.index()]
            * pairwise.charges_e[exception.second.index()]
            * exception.charge_scale
    });
    Ok(ExceptionValues {
        charge_product,
        sigma,
        epsilon,
    })
}

fn pair_charges(
    exception: &mol_model::ExceptionPair,
    first_charge: f64,
    second_charge: f64,
    charge_product: f64,
) -> MolResult<(f64, f64, f64)> {
    if exception.charge_product_e2.is_none()
        || close(
            first_charge * second_charge * exception.charge_scale,
            charge_product,
        )
    {
        return Ok((exception.charge_scale, first_charge, second_charge));
    }
    if exception.charge_scale == 0.0 {
        if charge_product == 0.0 {
            return Ok((0.0, 0.0, 1.0));
        }
        return Err(MolError::invalid(
            "a zero charge scale cannot preserve a nonzero exception charge product",
        ));
    }
    Ok((1.0, charge_product, 1.0))
}

fn constraint_mdp_mode(system: &GromacsSystem) -> &'static str {
    if system.topology.constraints.is_empty() {
        return "none";
    }
    let constrained = system
        .topology
        .constraints
        .iter()
        .map(|constraint| pair_index(constraint.atoms[0].index(), constraint.atoms[1].index()))
        .collect::<HashSet<_>>();
    let mut hydrogen_bonds = 0;
    let mut constrained_hydrogen_bonds = 0;
    for bond in &system.topology.bonds {
        if is_hydrogen(&system.structure.atoms[bond.atoms[0].index()])
            || is_hydrogen(&system.structure.atoms[bond.atoms[1].index()])
        {
            hydrogen_bonds += 1;
            if constrained.contains(&pair_index(bond.atoms[0].index(), bond.atoms[1].index())) {
                constrained_hydrogen_bonds += 1;
            }
        }
    }
    if hydrogen_bonds > 0 && hydrogen_bonds == constrained_hydrogen_bonds {
        "h-bonds"
    } else {
        "none"
    }
}

fn render_mdp(
    hamiltonian: &Hamiltonian,
    has_virtual_sites: bool,
    constraints: &str,
) -> MolResult<String> {
    let settings = &hamiltonian.settings;
    if settings.boundary == BoundaryCondition::Unknown {
        return Err(MolError::invalid("GROMACS boundary condition is unknown"));
    }
    if settings.long_range_electrostatics == LongRangeElectrostatics::Unknown {
        return Err(MolError::invalid(
            "GROMACS electrostatics method is unknown",
        ));
    }
    let cutoff = settings
        .cutoff
        .ok_or_else(|| MolError::invalid("GROMACS writer requires an explicit cutoff"))?;
    if settings.boundary == BoundaryCondition::NonPeriodic
        && settings.long_range_electrostatics == LongRangeElectrostatics::Pme
    {
        return Err(MolError::invalid("PME requires periodic boundaries"));
    }
    if settings.force_switch != ForceSwitch::None
        && settings.lj_potential_switch != PotentialSwitch::None
    {
        return Err(MolError::invalid(
            "GROMACS force switching and LJ potential switching cannot both be active",
        ));
    }
    if settings.coulomb_potential_switch == PotentialSwitch::Switch {
        return Err(MolError::unsupported(
            "GROMACS coulomb-modifier does not support potential switching",
        ));
    }
    if settings.long_range_electrostatics == LongRangeElectrostatics::ReactionField
        && (settings.dielectric_constant.is_none()
            || settings.reaction_field_dielectric_constant.is_none())
    {
        return Err(MolError::invalid(
            "GROMACS reaction-field settings require epsilon-r and epsilon-rf",
        ));
    }
    let pbc = match settings.boundary {
        BoundaryCondition::Periodic => "xyz",
        BoundaryCondition::NonPeriodic => "no",
        BoundaryCondition::Unknown => unreachable!(),
    };
    let coulombtype = match settings.long_range_electrostatics {
        LongRangeElectrostatics::None => "None",
        LongRangeElectrostatics::Cutoff => "Cut-off",
        LongRangeElectrostatics::ReactionField => "Reaction-Field",
        LongRangeElectrostatics::Pme => "PME",
        LongRangeElectrostatics::Unknown => unreachable!(),
    };
    let vdw_modifier = if settings.force_switch == ForceSwitch::Switch {
        "Force-switch"
    } else {
        match settings.lj_potential_switch {
            PotentialSwitch::None => "None",
            PotentialSwitch::Shift => "Potential-shift",
            PotentialSwitch::Switch => "Potential-switch",
        }
    };
    let coulomb_modifier = match settings.coulomb_potential_switch {
        PotentialSwitch::None => "None",
        PotentialSwitch::Shift => "Potential-shift",
        PotentialSwitch::Switch => unreachable!(),
    };
    let mut output = format!(
        "pbc = {pbc}\ncoulombtype = {coulombtype}\nvdwtype = Cut-off\nrvdw = {}\nrcoulomb = {}\nrlist = {}\nvdw-modifier = {vdw_modifier}\n",
        number(cutoff.as_nm()),
        number(cutoff.as_nm()),
        number(cutoff.as_nm())
    );
    if let Some(distance) = settings.switch_distance {
        output.push_str(&format!("rvdw-switch = {}\n", number(distance.as_nm())));
    }
    output.push_str(&format!("coulomb-modifier = {coulomb_modifier}\n"));
    if let Some(value) = settings.dielectric_constant {
        output.push_str(&format!("epsilon-r = {}\n", number(value)));
    }
    if let Some(value) = settings.reaction_field_dielectric_constant {
        output.push_str(&format!("epsilon-rf = {}\n", number(value)));
    }
    if settings.long_range_electrostatics == LongRangeElectrostatics::Pme {
        if let Some(pme) = settings.pme {
            if let Some(beta) = pme.beta_per_nm {
                let relative_tolerance = PmeSettings::ewald_rtol_from_beta(beta, cutoff.as_nm())?;
                output.push_str(&format!("ewald-rtol = {}\n", number(relative_tolerance)));
            }
            if let Some(nx) = pme.nx {
                output.push_str(&format!("fourier-nx = {nx}\n"));
            }
            if let Some(ny) = pme.ny {
                output.push_str(&format!("fourier-ny = {ny}\n"));
            }
            if let Some(nz) = pme.nz {
                output.push_str(&format!("fourier-nz = {nz}\n"));
            }
            if let Some(spacing) = pme.fourier_spacing_nm {
                output.push_str(&format!("fourierspacing = {}\n", number(spacing)));
            }
            if let Some(order) = pme.interpolation_order {
                output.push_str(&format!("pme-order = {order}\n"));
            }
        }
    }
    let continuation = if has_virtual_sites { "no" } else { "yes" };
    output.push_str(&format!(
        concat!(
            "dispcorr = no\n",
            "constraints = {}\n",
            "integrator = md\n",
            "dt = 0.001\n",
            "nsteps = 0\n",
            "nstenergy = 1\n",
            "nstcalcenergy = 1\n",
            "nstlist = 1\n",
            "cutoff-scheme = Verlet\n",
            "continuation = {}\n",
            "nstfout = 1\n",
        ),
        constraints, continuation
    ));
    Ok(output)
}

fn render_gro(path: &Path, system: &GromacsSystem) -> MolResult<Vec<String>> {
    let frame = system
        .coordinates
        .as_ref()
        .ok_or_else(|| MolError::invalid("GROMACS writer requires coordinates"))?;
    let mut warnings = Vec::new();
    if let (Some(expected), Some(actual)) = (system.cell, frame.cell()) {
        let different = expected
            .vectors
            .iter()
            .flatten()
            .zip(actual.vectors.iter().flatten())
            .any(|(left, right)| (left - right).abs() > 0.0);
        let matches = expected
            .vectors
            .iter()
            .flatten()
            .zip(actual.vectors.iter().flatten())
            .all(|(left, right)| (left - right).abs() <= CELL_MATCH_TOLERANCE_NM);
        if !matches {
            return Err(MolError::invalid(
                "GROMACS topology and coordinate cells disagree",
            ));
        }
        if different {
            warnings.push(
                "topology and coordinate cells differ within file precision; using the topology cell"
                    .to_owned(),
            );
        }
    }
    let mut frame = frame.clone();
    if let Some(cell) = system.cell {
        frame.set_cell(Some(cell))?;
    }
    let mut positions = frame.positions().to_vec();
    system.topology.reconstruct_virtual_sites(&mut positions)?;
    frame.set_positions(positions)?;
    if frame.cell().is_none() {
        if let Some(cell) = system.cell {
            frame.set_cell(Some(cell))?;
        } else if system.hamiltonian.settings.boundary == BoundaryCondition::Periodic {
            return Err(MolError::invalid("periodic GROMACS systems require a cell"));
        } else {
            frame.set_cell(Some(Cell::orthogonal(
                [2.0; 3],
                [Periodicity::NonPeriodic; 3],
            )?))?;
            warnings.push(
                "non-periodic GROMACS coordinates written to GRO with a dummy 2 nm box".to_owned(),
            );
        }
    }
    let file = File::create(path)
        .map_err(|error| MolError::io(format!("cannot write {}: {error}", path.display())))?;
    let mut writer = GroWriter::new(BufWriter::new(file));
    let mut metadata_substituted = false;
    let metadata = StructureMetadata {
        particles: system
            .structure
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| {
                let residue = atom
                    .residue
                    .and_then(|index| system.structure.residues.get(index.index()));
                let chain = atom
                    .chain
                    .and_then(|index| system.structure.chains.get(index.index()));
                let fallback_name = format!("A{:04X}", (index + 1) % 0x1_0000);
                let name = gro_token(&atom.name, &fallback_name, 5);
                let residue_name = residue.map(|residue| gro_token(&residue.name, "MOL", 5));
                metadata_substituted |= name != atom.name
                    || residue.is_some_and(|residue| {
                        residue_name.as_deref() != Some(residue.name.as_str())
                    });
                ParticleMetadata {
                    name,
                    element: atom.element.clone(),
                    residue_name,
                    residue_number: residue.and_then(|residue| residue.source_number),
                    insertion_code: None,
                    chain_id: chain.map(|chain| chain.name.clone()),
                    source_number: atom.source_number,
                    formal_charge: atom.formal_charge,
                    canonical: None,
                }
            })
            .collect(),
        bonds: system
            .structure
            .bonds
            .iter()
            .map(|bond| MetadataBond {
                first: bond.first.index(),
                second: bond.second.index(),
                order: bond.order,
            })
            .collect(),
    };
    if metadata_substituted {
        warnings.push(
            "missing or invalid GRO atom/residue names were replaced with deterministic placeholders"
                .to_owned(),
        );
    }
    writer.write_frame_with_structure_metadata(
        &frame,
        Some(&metadata),
        Some("Molecular SDK conversion"),
    )?;
    writer.finish()?;
    Ok(warnings)
}

fn write_text(path: &Path, text: &str, label: &str) -> MolResult<()> {
    std::fs::write(path, text)
        .map_err(|error| MolError::io(format!("cannot write {label} {}: {error}", path.display())))
}

fn gro_token(value: &str, fallback: &str, width: usize) -> String {
    let token = value
        .chars()
        .map(|character| {
            if character.is_ascii() && !character.is_whitespace() {
                character
            } else {
                '_'
            }
        })
        .collect::<String>();
    if token.is_empty() {
        fallback.to_owned()
    } else {
        token.chars().take(width).collect()
    }
}

fn atomic_number(element: &str) -> i64 {
    mol_core::atomic_number(element).map_or(0, i64::from)
}

fn combination_rule_number(rule: CombinationRule) -> u32 {
    match rule {
        CombinationRule::C6C12Geometric => 1,
        CombinationRule::LorentzBerthelot => 2,
        CombinationRule::Geometric => 3,
    }
}

fn pair_index(first: usize, second: usize) -> (usize, usize) {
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

fn is_oxygen(atom: &mol_core::Atom) -> bool {
    atom.element
        .as_deref()
        .is_some_and(|element| element.eq_ignore_ascii_case("O"))
        || atom.name.to_ascii_uppercase().starts_with('O')
        || atom
            .mass
            .is_some_and(|mass| (15.0..=17.5).contains(&mass.as_da()))
}

fn constraint_deviation_warning(system: &GromacsSystem) -> MolResult<Option<String>> {
    if system.topology.constraints.is_empty() {
        return Ok(None);
    }
    let frame = system
        .coordinates
        .as_ref()
        .ok_or_else(|| MolError::invalid("GROMACS writer requires coordinates"))?;
    let cell = frame.cell().or(system.cell.as_ref());
    let position = |index: usize| {
        let start = index * 3;
        [
            (frame.positions()[start] * 1000.0).round() / 1000.0,
            (frame.positions()[start + 1] * 1000.0).round() / 1000.0,
            (frame.positions()[start + 2] * 1000.0).round() / 1000.0,
        ]
    };
    let mut maximum = 0.0_f64;
    for constraint in &system.topology.constraints {
        let first = position(constraint.atoms[0].index());
        let second = position(constraint.atoms[1].index());
        let mut displacement = [
            second[0] - first[0],
            second[1] - first[1],
            second[2] - first[2],
        ];
        if let Some(cell) = cell {
            displacement = cell.minimum_image(displacement)?;
        }
        let distance = displacement
            .iter()
            .map(|value| value * value)
            .sum::<f64>()
            .sqrt();
        maximum = maximum.max((distance - constraint.distance.as_nm()).abs());
    }
    Ok(Some(format!(
        "maximum constraint length deviation before solving: {maximum:.6} nm"
    )))
}

fn angle_key(atoms: [usize; 3]) -> [usize; 3] {
    atoms.min([atoms[2], atoms[1], atoms[0]])
}

fn dihedral_key_for_kind(atoms: [usize; 4], kind: DihedralKind) -> [usize; 4] {
    match kind {
        DihedralKind::Proper => atoms.min([atoms[3], atoms[2], atoms[1], atoms[0]]),
        DihedralKind::Improper => atoms,
    }
}

fn kind_rank(kind: DihedralKind) -> u8 {
    match kind {
        DihedralKind::Proper => 0,
        DihedralKind::Improper => 1,
    }
}

fn close(actual: f64, expected: f64) -> bool {
    (actual - expected).abs() <= 1.0e-12 + 1.0e-8 * expected.abs()
}

fn number(value: f64) -> String {
    value.to_string()
}
