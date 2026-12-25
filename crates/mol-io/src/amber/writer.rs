use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use mol_core::{AtomId, BondOrder, Cell, MolError, MolResult, Periodicity};
use mol_model::{
    BoundaryCondition, CombinationRule, DihedralKind, ForceSwitch, LongRangeElectrostatics,
    PairwiseNonbonded, PotentialSwitch, PotentialTerm,
};

use super::prmtop::AMBER_HARMONIC_FACTOR;
use super::{AmberCoordinates, AmberSystem, AmberTopologyData};

const KCAL_TO_KJ: f64 = 4.184;
const AMBER_CHARGE_SCALE: f64 = 18.222_3;
const VELOCITY_TO_NM_PER_PS: f64 = 20.455 * 0.1;

type BondParameters = Vec<(f64, f64)>;
type DihedralParameters = Vec<(f64, i64, f64, f64, f64)>;
type Layout<T> = (Vec<i64>, T);

#[derive(Debug, Clone, Default)]
pub struct AmberTopologyWriter;

impl AmberTopologyWriter {
    pub fn write_path(path: impl AsRef<Path>, topology: &AmberTopologyData) -> MolResult<()> {
        let text = topology_to_text(topology)?;
        fs::write(path, text)
            .map_err(|error| MolError::invalid(format!("cannot write AMBER prmtop: {error}")))
    }
}

#[derive(Debug, Clone, Default)]
pub struct AmberInpcrdWriter;

impl AmberInpcrdWriter {
    pub fn write_path(path: impl AsRef<Path>, coordinates: &AmberCoordinates) -> MolResult<()> {
        let text = inpcrd_to_text(coordinates)?;
        fs::write(path, text)
            .map_err(|error| MolError::invalid(format!("cannot write AMBER inpcrd: {error}")))
    }
}

#[derive(Debug, Clone, Default)]
pub struct AmberSystemWriter;

impl AmberSystemWriter {
    pub fn write_paths(
        topology_path: impl AsRef<Path>,
        coordinate_path: impl AsRef<Path>,
        system: &AmberSystem,
    ) -> MolResult<()> {
        if system.coordinates.frame.particle_count() != system.topology.structure.atoms.len() {
            return Err(MolError::invalid(
                "AMBER system coordinate and topology atom counts disagree",
            ));
        }
        if system.coordinates.frame.cell() != system.topology.cell.as_ref() {
            return Err(MolError::invalid(
                "AMBER system coordinate and topology cells disagree",
            ));
        }
        let topology_text = if system.topology.cell.is_some_and(|cell| {
            cell.vectors[0][1].abs() > 1.0e-12
                || cell.vectors[0][2].abs() > 1.0e-12
                || cell.vectors[1][2].abs() > 1.0e-12
                || (cell.vectors[0][0] - cell.vectors[1][1]).abs() > 1.0e-12
                || (cell.vectors[0][0] - cell.vectors[2][2]).abs() > 1.0e-12
        }) {
            let mut topology = system.topology.clone();
            topology.cell = None;
            topology.hamiltonian.settings.boundary = BoundaryCondition::NonPeriodic;
            topology_to_text(&topology)?
        } else {
            topology_to_text(&system.topology)?
        };
        let coordinate_text = inpcrd_to_text(&system.coordinates)?;
        fs::write(topology_path, topology_text)
            .map_err(|error| MolError::invalid(format!("cannot write AMBER prmtop: {error}")))?;
        fs::write(coordinate_path, coordinate_text)
            .map_err(|error| MolError::invalid(format!("cannot write AMBER inpcrd: {error}")))
    }
}

fn topology_to_text(topology: &AmberTopologyData) -> MolResult<String> {
    validate_topology(topology)?;
    let structure = &topology.structure;
    let atom_count = structure.atoms.len();
    let type_count = topology
        .hamiltonian
        .pairwise
        .as_ref()
        .map_or(0, |pairwise| pairwise.type_count);
    let residues = residue_layout(structure)?;
    let (bonds, bond_parameters) = bond_layout(topology)?;
    let (angles, angle_parameters) = angle_layout(topology)?;
    let (dihedrals, dihedral_parameters) = dihedral_layout(topology)?;
    let exclusions = exclusion_layout(topology)?;
    let lj = lj_layout(topology)?;

    let mut pointers = vec![0_i64; 32];
    pointers[0] = integer(atom_count, "atom count")?;
    pointers[1] = integer(type_count, "atom type count")?;
    pointers[3] = integer(bonds.len() / 3, "bond count")?;
    pointers[5] = integer(angles.len() / 4, "angle count")?;
    pointers[7] = integer(dihedrals.len() / 5, "dihedral count")?;
    pointers[10] = integer(
        exclusions.iter().map(Vec::len).sum::<usize>(),
        "exclusion count",
    )?;
    pointers[11] = integer(residues.len(), "residue count")?;
    pointers[15] = integer(bond_parameters.len(), "bond parameter count")?;
    pointers[16] = integer(angle_parameters.len(), "angle parameter count")?;
    pointers[17] = integer(dihedral_parameters.len(), "dihedral parameter count")?;
    pointers[12] = pointers[3];
    pointers[13] = pointers[5];
    pointers[14] = pointers[7];
    pointers[27] = integer(if topology.cell.is_some() { 1 } else { 0 }, "IFBOX")?;
    let residue_ends = residues
        .iter()
        .skip(1)
        .map(|(_, start)| *start)
        .chain([atom_count]);
    let largest_residue = residues
        .iter()
        .zip(residue_ends)
        .map(|((_, start), end)| end - start)
        .max()
        .unwrap_or(0);
    pointers[28] = integer(largest_residue, "largest residue")?;
    pointers[31] = 1;

    let mut output = String::from("%VERSION VERSION_STAMP = V0001.000  DATE = 12/24/26 00:00:00\n");
    output.push_str("%FLAG TITLE\n%FORMAT(20a4)\nMolecular SDK\n");
    flag_ints(&mut output, "POINTERS", &pointers)?;
    flag_strings(
        &mut output,
        "ATOM_NAME",
        &string_values(
            structure.atoms.iter().map(|atom| atom.name.as_str()),
            "atom name",
        )?,
    )?;
    flag_floats(
        &mut output,
        "CHARGE",
        &topology
            .charges_e
            .iter()
            .map(|charge| charge * AMBER_CHARGE_SCALE)
            .collect::<Vec<_>>(),
    )?;
    flag_floats(
        &mut output,
        "MASS",
        &structure
            .atoms
            .iter()
            .map(|atom| {
                atom.mass.map(|mass| mass.as_da()).ok_or_else(|| {
                    MolError::invalid("AMBER writer requires an atomic mass for every atom")
                })
            })
            .collect::<MolResult<Vec<_>>>()?,
    )?;
    flag_ints(
        &mut output,
        "ATOM_TYPE_INDEX",
        &topology
            .nonbonded_type_indexes
            .iter()
            .map(|index| integer(index + 1, "atom type index"))
            .collect::<MolResult<Vec<_>>>()?,
    )?;
    flag_strings(&mut output, "AMBER_ATOM_TYPE", &topology.atom_types)?;
    flag_strings(
        &mut output,
        "RESIDUE_LABEL",
        &string_values(
            residues
                .iter()
                .map(|(index, _)| structure.residues[*index].name.as_str()),
            "residue label",
        )?,
    )?;
    flag_ints(
        &mut output,
        "RESIDUE_POINTER",
        &residues
            .iter()
            .map(|(_, start)| integer(*start + 1, "residue pointer"))
            .collect::<MolResult<Vec<_>>>()?,
    )?;
    flag_ints(
        &mut output,
        "ATOMIC_NUMBER",
        &structure
            .atoms
            .iter()
            .map(|atom| atomic_number(atom.element.as_deref()))
            .collect::<Vec<_>>(),
    )?;
    if let Some(chain_ids) = chain_labels(structure, &residues)? {
        flag_strings(&mut output, "RESIDUE_CHAINID", &chain_ids)?;
    }
    flag_ints(
        &mut output,
        "RESIDUE_NUMBER",
        &residues
            .iter()
            .map(|(index, position)| {
                structure.residues[*index]
                    .source_number
                    .map(i64::from)
                    .unwrap_or(*position as i64 + 1)
            })
            .collect::<Vec<_>>(),
    )?;

    write_parameter_flags(&mut output, "BOND", &bond_parameters)?;
    write_parameter_flags(&mut output, "ANGLE", &angle_parameters)?;
    write_dihedral_flags(&mut output, &dihedral_parameters)?;
    flag_ints(&mut output, "BONDS_INC_HYDROGEN", &[])?;
    flag_ints(&mut output, "BONDS_WITHOUT_HYDROGEN", &bonds)?;
    flag_ints(&mut output, "ANGLES_INC_HYDROGEN", &[])?;
    flag_ints(&mut output, "ANGLES_WITHOUT_HYDROGEN", &angles)?;
    flag_ints(&mut output, "DIHEDRALS_INC_HYDROGEN", &[])?;
    flag_ints(&mut output, "DIHEDRALS_WITHOUT_HYDROGEN", &dihedrals)?;

    let counts = exclusions
        .iter()
        .map(|values| values.len() as i64)
        .collect::<Vec<_>>();
    let excluded = exclusions.into_iter().flatten().collect::<Vec<_>>();
    flag_ints(&mut output, "NUMBER_EXCLUDED_ATOMS", &counts)?;
    flag_ints(&mut output, "EXCLUDED_ATOMS_LIST", &excluded)?;

    let matrix_size = type_count
        .checked_mul(type_count)
        .ok_or_else(|| MolError::invalid("AMBER nonbonded matrix size overflow"))?;
    let mut indexes = Vec::with_capacity(matrix_size);
    for first in 0..type_count {
        for second in 0..type_count {
            let key = pair(first, second);
            indexes.push(integer(lj.indexes[&key], "nonbonded parameter index")?);
        }
    }
    flag_ints(&mut output, "NONBONDED_PARM_INDEX", &indexes)?;
    flag_floats(&mut output, "LENNARD_JONES_ACOEF", &lj.a)?;
    flag_floats(&mut output, "LENNARD_JONES_BCOEF", &lj.b)?;
    // sander requires these sections even though the IR has nothing to put in them.
    for name in ["SOLTY", "HBOND_ACOEF", "HBOND_BCOEF", "HBCUT"] {
        flag_floats(&mut output, name, &[])?;
    }
    flag_strings(
        &mut output,
        "TREE_CHAIN_CLASSIFICATION",
        &vec!["BLA".to_owned(); atom_count],
    )?;
    flag_ints(&mut output, "JOIN_ARRAY", &vec![0; atom_count])?;
    flag_ints(&mut output, "IROTAT", &vec![0; atom_count])?;
    if let Some(cell) = topology.cell {
        let molecules = molecule_sizes(structure)?;
        let molecule_count = integer(molecules.len(), "molecule count")?;
        // The IR does not mark solvent, so every molecule is written as solute.
        flag_ints(
            &mut output,
            "SOLVENT_POINTERS",
            &[pointers[11], molecule_count, molecule_count + 1],
        )?;
        flag_ints(&mut output, "ATOMS_PER_MOLECULE", &molecules)?;
        let values = box_dimensions(&cell)?;
        flag_floats(&mut output, "BOX_DIMENSIONS", &values)?;
    }
    Ok(output)
}

fn validate_topology(topology: &AmberTopologyData) -> MolResult<()> {
    topology.structure.validate()?;
    topology.topology.validate(&topology.structure)?;
    topology.hamiltonian.validate(&topology.structure)?;
    let atom_count = topology.structure.atoms.len();
    if atom_count == 0 || topology.charges_e.len() != atom_count {
        return Err(MolError::invalid(
            "AMBER writer requires one charge per atom and a nonempty structure",
        ));
    }
    if topology.charges_e.iter().any(|charge| !charge.is_finite()) {
        return Err(MolError::invalid("AMBER charges must be finite"));
    }
    if topology.atom_types.len() != atom_count
        || topology.nonbonded_type_indexes.len() != atom_count
    {
        return Err(MolError::invalid(
            "AMBER atom types and nonbonded type indexes must match the atom count",
        ));
    }
    if !topology.topology.constraints.is_empty() || !topology.topology.virtual_sites.is_empty() {
        return Err(MolError::unsupported(
            "AMBER writer does not support constraints or virtual sites",
        ));
    }
    let rules = &topology.hamiltonian.nonbonded;
    if rules.combination_rule != CombinationRule::LorentzBerthelot
        || rules.charge_scale_12 != 0.0
        || rules.charge_scale_13 != 0.0
        || rules.lj_scale_12 != 0.0
        || rules.lj_scale_13 != 0.0
    {
        return Err(MolError::unsupported(
            "AMBER writer requires Lorentz-Berthelot mixing and zero 1-2/1-3 scaling",
        ));
    }
    let settings = &topology.hamiltonian.settings;
    if settings.boundary
        != if topology.cell.is_some() {
            BoundaryCondition::Periodic
        } else {
            BoundaryCondition::NonPeriodic
        }
        || !matches!(
            settings.long_range_electrostatics,
            LongRangeElectrostatics::Unknown | LongRangeElectrostatics::None
        )
        || settings.cutoff.is_some()
        || settings.force_switch != ForceSwitch::None
        || settings.lj_potential_switch != PotentialSwitch::None
        || settings.coulomb_potential_switch != PotentialSwitch::None
        || settings.switch_distance.is_some()
        || settings.dielectric_constant.is_some()
        || settings.reaction_field_dielectric_constant.is_some()
    {
        return Err(MolError::unsupported(
            "AMBER prmtop cannot preserve these nonbonded run settings",
        ));
    }
    if topology.cell.is_some_and(|cell| {
        cell.periodicity != [Periodicity::Periodic; 3]
            || cell.vectors[0][1].abs() > 1.0e-12
            || cell.vectors[0][2].abs() > 1.0e-12
            || cell.vectors[1][2].abs() > 1.0e-12
            || (cell.vectors[0][0] - cell.vectors[1][1]).abs() > 1.0e-12
            || (cell.vectors[0][0] - cell.vectors[2][2]).abs() > 1.0e-12
    }) {
        return Err(MolError::unsupported(
            "AMBER prmtop writer currently requires an orthogonal periodic cell; use inpcrd for triclinic boxes",
        ));
    }
    if topology
        .structure
        .bonds
        .iter()
        .any(|bond| bond.order != BondOrder::Single)
    {
        return Err(MolError::unsupported(
            "AMBER prmtop cannot preserve bond orders",
        ));
    }
    if topology
        .structure
        .atoms
        .iter()
        .any(|atom| atom.mass.is_none_or(|mass| mass.as_da() <= 0.0))
    {
        return Err(MolError::invalid(
            "AMBER writer requires a positive mass for every atom",
        ));
    }
    if topology
        .structure
        .atoms
        .iter()
        .any(|atom| atom.formal_charge.is_some())
    {
        return Err(MolError::unsupported(
            "AMBER prmtop cannot preserve separate formal charges",
        ));
    }
    if topology
        .structure
        .atoms
        .iter()
        .enumerate()
        .any(|(index, atom)| {
            atom.source_number
                .is_some_and(|source| source as usize != index + 1)
                || atom
                    .element
                    .as_deref()
                    .is_some_and(|element| atomic_number(Some(element)) == 0)
        })
    {
        return Err(MolError::unsupported(
            "AMBER writer requires sequential atom source numbers and known elements",
        ));
    }
    let mut chain_names = HashSet::new();
    for (index, chain) in topology.structure.chains.iter().enumerate() {
        if chain.name.is_empty() || !chain_names.insert(chain.name.as_str()) {
            return Err(MolError::unsupported(
                "AMBER writer requires nonempty unique chain names",
            ));
        }
        let expected_source = format!("amber-{index}-{}", chain.name);
        if chain
            .source_id
            .as_deref()
            .is_some_and(|source| source != expected_source)
        {
            return Err(MolError::unsupported(
                "AMBER prmtop cannot preserve arbitrary chain source identifiers",
            ));
        }
    }
    let used_chains = topology
        .structure
        .residues
        .iter()
        .filter_map(|residue| residue.chain)
        .collect::<HashSet<_>>();
    if used_chains.len() != topology.structure.chains.len() {
        return Err(MolError::invalid(
            "AMBER writer cannot preserve unused chains",
        ));
    }
    let structure_bonds = topology
        .structure
        .bonds
        .iter()
        .map(|bond| pair(bond.first.index(), bond.second.index()))
        .collect::<HashSet<_>>();
    let topology_bonds = topology
        .topology
        .bonds
        .iter()
        .map(|bond| pair(bond.atoms[0].index(), bond.atoms[1].index()))
        .collect::<HashSet<_>>();
    if structure_bonds != topology_bonds {
        return Err(MolError::invalid(
            "AMBER structure bonds and topology bonds must agree",
        ));
    }
    let exclusions = exclusion_pairs(topology)?
        .into_iter()
        .collect::<HashSet<_>>();
    for bond in &topology.topology.bonds {
        if !exclusions.contains(&pair(bond.atoms[0].index(), bond.atoms[1].index())) {
            return Err(MolError::invalid(
                "AMBER topology must exclude every bonded pair",
            ));
        }
    }
    for angle in &topology.topology.angles {
        if !exclusions.contains(&pair(angle.atoms[0].index(), angle.atoms[2].index())) {
            return Err(MolError::invalid(
                "AMBER topology must exclude every 1-3 pair",
            ));
        }
    }
    let dihedral_pairs = topology
        .topology
        .dihedrals
        .iter()
        .filter(|dihedral| dihedral.kind == DihedralKind::Proper)
        .map(|dihedral| pair(dihedral.atoms[0].index(), dihedral.atoms[3].index()))
        .collect::<HashSet<_>>();
    let exception_pairs = topology
        .topology
        .exceptions
        .iter()
        .map(|exception| pair(exception.first.index(), exception.second.index()))
        .collect::<HashSet<_>>();
    if !exception_pairs.is_subset(&dihedral_pairs) {
        return Err(MolError::invalid(
            "AMBER exceptions must be the end atoms of a proper dihedral",
        ));
    }
    let scales = topology
        .topology
        .exceptions
        .iter()
        .map(|exception| (exception.charge_scale, exception.lj_scale))
        .collect::<Vec<_>>();
    let uniform = scales.first().is_some_and(|first| {
        scales.iter().all(|scale| {
            (scale.0 - first.0).abs() <= 1.0e-12 && (scale.1 - first.1).abs() <= 1.0e-12
        })
    });
    let expected_scales = if uniform {
        scales.first().copied().unwrap_or((1.0 / 1.2, 0.5))
    } else {
        (1.0 / 1.2, 0.5)
    };
    if (rules.charge_scale_14 - expected_scales.0).abs() > 1.0e-12
        || (rules.lj_scale_14 - expected_scales.1).abs() > 1.0e-12
    {
        return Err(MolError::invalid(
            "AMBER global 1-4 scale metadata does not match explicit exceptions",
        ));
    }
    Ok(())
}

fn residue_layout(structure: &mol_core::Structure) -> MolResult<Vec<(usize, usize)>> {
    let mut result = Vec::new();
    let mut used = HashSet::new();
    for (atom_index, atom) in structure.atoms.iter().enumerate() {
        let residue = atom.residue.ok_or_else(|| {
            MolError::invalid("AMBER writer requires every atom to belong to a residue")
        })?;
        let residue_index = residue.index();
        if residue_index >= structure.residues.len() {
            return Err(MolError::invalid(
                "AMBER residue reference is out of bounds",
            ));
        }
        if result.last().map(|(last, _)| *last) != Some(residue_index) {
            if residue_index != result.len() {
                return Err(MolError::invalid(
                    "AMBER residues must be ordered by their atom ranges",
                ));
            }
            if !used.insert(residue_index) {
                return Err(MolError::invalid(
                    "AMBER residues must occupy contiguous atom ranges",
                ));
            }
            result.push((residue_index, atom_index));
        }
    }
    if used.len() != structure.residues.len() {
        return Err(MolError::invalid(
            "AMBER writer cannot preserve unused residues",
        ));
    }
    Ok(result)
}

/// Sizes of the bonded components, which AMBER requires to be contiguous.
fn molecule_sizes(structure: &mol_core::Structure) -> MolResult<Vec<i64>> {
    let atom_count = structure.atoms.len();
    let mut neighbors = vec![Vec::new(); atom_count];
    for bond in &structure.bonds {
        neighbors[bond.first.index()].push(bond.second.index());
        neighbors[bond.second.index()].push(bond.first.index());
    }
    let mut visited = vec![false; atom_count];
    let mut sizes = Vec::new();
    let mut start = 0;
    while start < atom_count {
        let mut stack = vec![start];
        let mut size = 0;
        let mut last = start;
        visited[start] = true;
        while let Some(atom) = stack.pop() {
            size += 1;
            last = last.max(atom);
            for &next in &neighbors[atom] {
                if !visited[next] {
                    visited[next] = true;
                    stack.push(next);
                }
            }
        }
        if last - start + 1 != size {
            return Err(MolError::unsupported(
                "periodic AMBER topologies require each molecule's atoms to be contiguous",
            ));
        }
        sizes.push(integer(size, "molecule size")?);
        start += size;
    }
    Ok(sizes)
}

fn chain_label(structure: &mol_core::Structure, chain: Option<mol_core::ChainId>) -> String {
    chain
        .and_then(|id| structure.chains.get(id.index()))
        .map(|chain| chain.name.as_str())
        .filter(|name| !name.is_empty())
        .unwrap_or("SYSTEM")
        .to_owned()
}

fn bond_layout(topology: &AmberTopologyData) -> MolResult<Layout<BondParameters>> {
    let mut records = Vec::new();
    let mut parameters = Vec::new();
    let mut matched_terms = 0;
    let mut terms = HashMap::<_, Vec<_>>::new();
    for term in &topology.hamiltonian.terms {
        if let PotentialTerm::BondHarmonic {
            atoms,
            force_constant_kj_per_mol_nm2,
            equilibrium,
            ..
        } = term
        {
            terms
                .entry(pair(atoms[0].index(), atoms[1].index()))
                .or_default()
                .push((
                    *force_constant_kj_per_mol_nm2 / (KCAL_TO_KJ / 0.01) / AMBER_HARMONIC_FACTOR,
                    equilibrium.as_nm() / 0.1,
                ));
        }
    }
    for bond in &topology.topology.bonds {
        let matches = terms
            .remove(&pair(bond.atoms[0].index(), bond.atoms[1].index()))
            .unwrap_or_default();
        if matches.len() != 1 {
            return Err(MolError::invalid(
                "each AMBER topology bond requires exactly one harmonic bond term",
            ));
        }
        matched_terms += matches.len();
        let parameter = parameter_index(&mut parameters, matches[0]);
        records.extend([
            packed_atom(bond.atoms[0])?,
            packed_atom(bond.atoms[1])?,
            integer(parameter as i64 + 1, "bond parameter index")?,
        ]);
    }
    if records.len() / 3 != topology.topology.bonds.len() {
        return Err(MolError::invalid("AMBER bond layout is inconsistent"));
    }
    let term_count = topology
        .hamiltonian
        .terms
        .iter()
        .filter(|term| matches!(term, PotentialTerm::BondHarmonic { .. }))
        .count();
    if matched_terms != term_count {
        return Err(MolError::invalid(
            "AMBER Hamiltonian contains a bond term absent from the topology",
        ));
    }
    Ok((records, parameters))
}

fn angle_layout(topology: &AmberTopologyData) -> MolResult<Layout<BondParameters>> {
    let mut records = Vec::new();
    let mut parameters = Vec::new();
    let mut matched_terms = 0;
    let mut terms = HashMap::<_, Vec<_>>::new();
    for term in &topology.hamiltonian.terms {
        if let PotentialTerm::AngleHarmonic {
            atoms,
            force_constant_kj_per_mol_rad2,
            equilibrium,
            ..
        } = term
        {
            terms.entry(angle_key(*atoms)).or_default().push((
                *force_constant_kj_per_mol_rad2 / KCAL_TO_KJ / AMBER_HARMONIC_FACTOR,
                equilibrium.as_rad(),
            ));
        }
    }
    for angle in &topology.topology.angles {
        let matches = terms.remove(&angle_key(angle.atoms)).unwrap_or_default();
        if matches.len() != 1 {
            return Err(MolError::invalid(
                "each AMBER topology angle requires exactly one harmonic angle term",
            ));
        }
        matched_terms += matches.len();
        let parameter = parameter_index(&mut parameters, matches[0]);
        records.extend([
            packed_atom(angle.atoms[0])?,
            packed_atom(angle.atoms[1])?,
            packed_atom(angle.atoms[2])?,
            integer(parameter as i64 + 1, "angle parameter index")?,
        ]);
    }
    let term_count = topology
        .hamiltonian
        .terms
        .iter()
        .filter(|term| matches!(term, PotentialTerm::AngleHarmonic { .. }))
        .count();
    if matched_terms != term_count {
        return Err(MolError::invalid(
            "AMBER Hamiltonian contains an angle term absent from the topology",
        ));
    }
    Ok((records, parameters))
}

fn dihedral_layout(topology: &AmberTopologyData) -> MolResult<Layout<DihedralParameters>> {
    let mut records = Vec::new();
    let mut parameters = Vec::new();
    let mut matched_terms = 0;
    let mut active_pairs = HashSet::new();
    let exceptions = topology
        .topology
        .exceptions
        .iter()
        .map(|exception| {
            (
                pair(exception.first.index(), exception.second.index()),
                exception,
            )
        })
        .collect::<HashMap<_, _>>();
    let mut terms = HashMap::<_, Vec<_>>::new();
    for term in &topology.hamiltonian.terms {
        if let PotentialTerm::DihedralPeriodic {
            atoms,
            kind,
            force_constant_kj_per_mol,
            periodicity,
            phase,
            ..
        } = term
        {
            terms.entry(dihedral_key(*atoms, *kind)).or_default().push((
                *force_constant_kj_per_mol / KCAL_TO_KJ,
                *periodicity,
                phase.as_rad(),
            ));
        }
    }
    for dihedral in &topology.topology.dihedrals {
        let matches = terms
            .remove(&dihedral_key(dihedral.atoms, dihedral.kind))
            .unwrap_or_default();
        if matches.is_empty() {
            return Err(MolError::invalid(
                "each AMBER topology dihedral requires at least one periodic term",
            ));
        }
        matched_terms += matches.len();
        let end_pair = pair(dihedral.atoms[0].index(), dihedral.atoms[3].index());
        let exception = exceptions.get(&end_pair);
        // Dihedrals without a 1-4 interaction still need positive placeholder scales.
        let (charge_scale, lj_scale) = exception.map_or((1.0 / 1.2, 0.5), |exception| {
            (exception.charge_scale, exception.lj_scale)
        });
        if !charge_scale.is_finite()
            || !lj_scale.is_finite()
            || charge_scale <= 0.0
            || lj_scale <= 0.0
        {
            return Err(MolError::invalid(
                "AMBER 1-4 scales must be positive and finite",
            ));
        }
        for (constant, periodicity, phase) in matches {
            let parameter = (
                constant,
                i64::from(periodicity),
                phase,
                1.0 / charge_scale,
                1.0 / lj_scale,
            );
            let parameter = parameter_index(&mut parameters, parameter);
            let improper = dihedral.kind == DihedralKind::Improper;
            // Exactly one record per 1-4 pair may be active, or AMBER counts the
            // pair again. A negative third index marks the inactive ones.
            let active = !improper && exception.is_some() && active_pairs.insert(end_pair);
            let mut atoms = dihedral.atoms;
            if !active && (atoms[2].index() == 0 || atoms[3].index() == 0) {
                // Zero cannot carry a sign; the reversed order is the same angle.
                atoms.reverse();
            }
            let third = packed_atom(atoms[2])?;
            let fourth = packed_atom(atoms[3])?;
            records.extend([
                packed_atom(atoms[0])?,
                packed_atom(atoms[1])?,
                if active { third } else { -third },
                if improper { -fourth } else { fourth },
                integer(parameter as i64 + 1, "dihedral parameter index")?,
            ]);
        }
    }
    let term_count = topology
        .hamiltonian
        .terms
        .iter()
        .filter(|term| matches!(term, PotentialTerm::DihedralPeriodic { .. }))
        .count();
    if matched_terms != term_count {
        return Err(MolError::invalid(
            "AMBER Hamiltonian contains a dihedral term absent from the topology",
        ));
    }
    Ok((records, parameters))
}

fn write_parameter_flags(
    output: &mut String,
    name: &str,
    parameters: &[(f64, f64)],
) -> MolResult<()> {
    flag_floats(
        output,
        &format!("{name}_FORCE_CONSTANT"),
        &parameters
            .iter()
            .map(|(constant, _)| *constant)
            .collect::<Vec<_>>(),
    )?;
    flag_floats(
        output,
        &format!("{name}_EQUIL_VALUE"),
        &parameters
            .iter()
            .map(|(_, value)| *value)
            .collect::<Vec<_>>(),
    )
}

fn write_dihedral_flags(
    output: &mut String,
    parameters: &[(f64, i64, f64, f64, f64)],
) -> MolResult<()> {
    flag_floats(
        output,
        "DIHEDRAL_FORCE_CONSTANT",
        &parameters.iter().map(|v| v.0).collect::<Vec<_>>(),
    )?;
    flag_floats(
        output,
        "DIHEDRAL_PERIODICITY",
        &parameters.iter().map(|v| v.1 as f64).collect::<Vec<_>>(),
    )?;
    flag_floats(
        output,
        "DIHEDRAL_PHASE",
        &parameters.iter().map(|v| v.2).collect::<Vec<_>>(),
    )?;
    flag_floats(
        output,
        "SCEE_SCALE_FACTOR",
        &parameters.iter().map(|v| v.3).collect::<Vec<_>>(),
    )?;
    flag_floats(
        output,
        "SCNB_SCALE_FACTOR",
        &parameters.iter().map(|v| v.4).collect::<Vec<_>>(),
    )
}

/// Lists, for each atom, the higher-numbered atoms left out of the ordinary
/// nonbonded sum. AMBER includes 1-4 pairs here, and uses a single zero for an
/// atom without entries.
fn exclusion_layout(topology: &AmberTopologyData) -> MolResult<Vec<Vec<i64>>> {
    let mut pairs = exclusion_pairs(topology)?;
    pairs.extend(
        topology
            .topology
            .exceptions
            .iter()
            .map(|exception| pair(exception.first.index(), exception.second.index())),
    );
    pairs.sort_unstable();
    pairs.dedup();
    let mut layout = vec![Vec::new(); topology.structure.atoms.len()];
    for (first, second) in pairs {
        layout[first].push(integer(second + 1, "excluded atom")?);
    }
    for values in &mut layout {
        if values.is_empty() {
            values.push(0);
        }
    }
    Ok(layout)
}

fn exclusion_pairs(topology: &AmberTopologyData) -> MolResult<Vec<(usize, usize)>> {
    let mut pairs = topology
        .topology
        .exclusions
        .iter()
        .map(|exclusion| pair(exclusion.first.index(), exclusion.second.index()))
        .collect::<Vec<_>>();
    pairs.sort_unstable();
    pairs.dedup();
    Ok(pairs)
}

struct LjLayout {
    indexes: HashMap<(usize, usize), i64>,
    a: Vec<f64>,
    b: Vec<f64>,
}

/// Checks the nonbonded IR against the AMBER arrays and derives A/B coefficients.
fn lj_layout(topology: &AmberTopologyData) -> MolResult<LjLayout> {
    let pairwise =
        topology.hamiltonian.pairwise.as_ref().ok_or_else(|| {
            MolError::invalid("AMBER writer requires pairwise nonbonded parameters")
        })?;
    if pairwise.charges_e != topology.charges_e
        || pairwise.type_indexes != topology.nonbonded_type_indexes
    {
        return Err(MolError::invalid(
            "AMBER charges and type indexes must match the pairwise nonbonded parameters",
        ));
    }
    if pairwise.excluded != PairwiseNonbonded::excluded_pairs(&topology.topology) {
        return Err(MolError::invalid(
            "AMBER pairwise exclusions must match the topology exclusions and exceptions",
        ));
    }

    let mut lj_terms = HashMap::<(usize, usize), (f64, f64)>::new();
    let mut coulomb_terms = HashMap::<(usize, usize), f64>::new();
    for term in &topology.hamiltonian.terms {
        match term {
            PotentialTerm::NonbondedLj126 {
                atoms,
                sigma,
                epsilon_kj_per_mol,
                ..
            } => {
                let key = pair(atoms[0].index(), atoms[1].index());
                if lj_terms
                    .insert(key, (sigma.as_nm(), *epsilon_kj_per_mol))
                    .is_some()
                {
                    return Err(MolError::invalid("duplicate AMBER Lennard-Jones pair term"));
                }
            }
            PotentialTerm::NonbondedCoulomb {
                atoms,
                charge_product_e2,
                ..
            } => {
                let key = pair(atoms[0].index(), atoms[1].index());
                if coulomb_terms.insert(key, *charge_product_e2).is_some() {
                    return Err(MolError::invalid("duplicate AMBER Coulomb pair term"));
                }
            }
            _ => {}
        }
    }
    let close = |first: f64, second: f64| (first - second).abs() <= 1.0e-12;
    for exception in &topology.topology.exceptions {
        let key = pair(exception.first.index(), exception.second.index());
        let charge = topology.charges_e[key.0] * topology.charges_e[key.1] * exception.charge_scale;
        let explicit_charge = exception.charge_product_e2.ok_or_else(|| {
            MolError::invalid("AMBER writer requires explicit 1-4 charge products")
        })?;
        if !close(explicit_charge, charge) {
            return Err(MolError::invalid(
                "AMBER 1-4 charge product does not match charges and SCEE",
            ));
        }
        if !close(coulomb_terms.remove(&key).unwrap_or(0.0), charge) {
            return Err(MolError::invalid(
                "AMBER 1-4 Coulomb term does not match the exception",
            ));
        }
        // AMBER derives 1-4 LJ from the type table, so other values are lost.
        let table = pairwise
            .lj_parameters(pairwise.type_indexes[key.0], pairwise.type_indexes[key.1])
            .ok_or_else(|| MolError::invalid("AMBER atom type is out of bounds"))?;
        let expected = table.epsilon_kj_per_mol * exception.lj_scale;
        let (sigma, epsilon) = match (exception.lj_sigma, exception.lj_epsilon_kj_per_mol) {
            (Some(sigma), Some(epsilon)) => (sigma.as_nm(), epsilon),
            _ => (table.sigma.as_nm(), 0.0),
        };
        let (term_sigma, term_epsilon) = lj_terms.remove(&key).unwrap_or((sigma, 0.0));
        if !close(epsilon, expected)
            || !close(term_epsilon, expected)
            || (expected != 0.0 && !(close(sigma, table.sigma.as_nm()) && close(term_sigma, sigma)))
        {
            return Err(MolError::invalid(
                "AMBER 1-4 Lennard-Jones parameters do not match the atom-type table",
            ));
        }
    }
    if !lj_terms.is_empty() || !coulomb_terms.is_empty() {
        return Err(MolError::unsupported(
            "AMBER prmtop cannot store explicit nonbonded terms other than 1-4 exceptions",
        ));
    }

    let mut layout = LjLayout {
        indexes: HashMap::new(),
        a: Vec::new(),
        b: Vec::new(),
    };
    // sander computes 1-4 indexes as j (j - 1) / 2 + i without consulting
    // NONBONDED_PARM_INDEX, so the coefficients must follow that order.
    for second in 0..pairwise.type_count {
        for first in 0..=second {
            let parameters = pairwise
                .lj_parameters(first, second)
                .ok_or_else(|| MolError::invalid("AMBER atom type is out of bounds"))?;
            let sigma6 = (parameters.sigma.as_nm() / 0.1).powi(6);
            let b = 4.0 * parameters.epsilon_kj_per_mol / KCAL_TO_KJ * sigma6;
            let a = b * sigma6;
            if !a.is_finite() || a < 0.0 || (parameters.epsilon_kj_per_mol != 0.0 && a == 0.0) {
                return Err(MolError::invalid(
                    "AMBER Lennard-Jones coefficients overflow or are invalid",
                ));
            }
            layout.a.push(a);
            layout.b.push(b);
            layout
                .indexes
                .insert((first, second), layout.a.len() as i64);
        }
    }
    Ok(layout)
}

fn inpcrd_to_text(coordinates: &AmberCoordinates) -> MolResult<String> {
    let frame = &coordinates.frame;
    frame.validate()?;
    if frame.particle_count() == 0 {
        return Err(MolError::invalid("AMBER inpcrd requires at least one atom"));
    }
    if frame.forces().is_some() || frame.step().is_some() {
        return Err(MolError::unsupported(
            "AMBER inpcrd cannot preserve forces or step numbers",
        ));
    }
    if !coordinates.title.is_ascii() || coordinates.title.contains(['\n', '\r']) {
        return Err(MolError::invalid(
            "AMBER inpcrd title must be a single ASCII line",
        ));
    }
    if frame.particle_count() > 99_999 {
        return Err(MolError::invalid(
            "AMBER inpcrd atom count exceeds five columns",
        ));
    }
    let mut output = format!("{}\n", coordinates.title);
    if let Some(time) = frame.time() {
        output.push_str(&format!(
            "{:5}{}\n",
            frame.particle_count(),
            fixed_f12(time.as_ps())?
        ));
    } else {
        output.push_str(&format!("{:5}\n", frame.particle_count()));
    }
    write_frame_block(&mut output, frame.positions(), 10.0)?;
    if let Some(velocities) = frame.velocities() {
        write_frame_block(&mut output, velocities, 1.0 / VELOCITY_TO_NM_PER_PS)?;
    }
    if let Some(cell) = frame.cell() {
        let (lengths, angles) = cell_lengths_angles(cell)?;
        let mut values = lengths.map(|value| value * 10.0).to_vec();
        values.extend(angles.map(|value| value.to_degrees()));
        output.push_str(&fixed_fields(&values)?);
        output.push('\n');
    }
    Ok(output)
}

fn write_frame_block(output: &mut String, values: &[f64], scale: f64) -> MolResult<()> {
    for pair in values.chunks(6) {
        let converted = pair.iter().map(|value| value * scale).collect::<Vec<_>>();
        output.push_str(&fixed_fields(&converted)?);
        output.push('\n');
    }
    Ok(())
}

fn cell_lengths_angles(cell: &Cell) -> MolResult<([f64; 3], [f64; 3])> {
    cell.validate()?;
    if cell.periodicity != [Periodicity::Periodic; 3]
        || cell.vectors[0][1].abs() > 1.0e-12
        || cell.vectors[0][2].abs() > 1.0e-12
        || cell.vectors[1][2].abs() > 1.0e-12
        || cell.vectors[0][0] <= 0.0
        || cell.vectors[1][1] <= 0.0
        || cell.vectors[2][2] <= 0.0
    {
        return Err(MolError::unsupported(
            "AMBER inpcrd writer requires a lower-triangular periodic cell",
        ));
    }
    let [a, b, c] = cell.vectors;
    let lengths = [norm(a), norm(b), norm(c)];
    let angles = [
        angle_between(b, c),
        angle_between(a, c),
        angle_between(a, b),
    ];
    Ok((lengths, angles))
}

fn box_dimensions(cell: &Cell) -> MolResult<[f64; 4]> {
    let (lengths, angles) = cell_lengths_angles(cell)?;
    if angles
        .iter()
        .any(|angle| (angle - std::f64::consts::FRAC_PI_2).abs() > 1.0e-12)
    {
        return Err(MolError::unsupported("AMBER prmtop box is not orthogonal"));
    }
    Ok([
        90.0,
        lengths[0] * 10.0,
        lengths[1] * 10.0,
        lengths[2] * 10.0,
    ])
}

fn chain_labels(
    structure: &mol_core::Structure,
    residues: &[(usize, usize)],
) -> MolResult<Option<Vec<String>>> {
    let labels = residues
        .iter()
        .map(|(index, _)| chain_label(structure, structure.residues[*index].chain))
        .collect::<Vec<_>>();
    if labels
        .iter()
        .all(|label| label.is_empty() || label == "SYSTEM")
    {
        Ok(None)
    } else {
        Ok(Some(labels))
    }
}

fn atomic_number(element: Option<&str>) -> i64 {
    match element {
        Some("H") => 1,
        Some("C") => 6,
        Some("N") => 7,
        Some("O") => 8,
        Some("F") => 9,
        Some("Na") => 11,
        Some("Mg") => 12,
        Some("P") => 15,
        Some("S") => 16,
        Some("Cl") => 17,
        Some("K") => 19,
        Some("Ca") => 20,
        Some("Fe") => 26,
        Some("Zn") => 30,
        Some("Br") => 35,
        Some("I") => 53,
        _ => 0,
    }
}

fn string_values<'a>(values: impl Iterator<Item = &'a str>, field: &str) -> MolResult<Vec<String>> {
    values
        .map(|value| {
            if value.is_empty() || !value.is_ascii() || value.len() > 4 {
                return Err(MolError::unsupported(format!(
                    "AMBER {field} must be nonempty ASCII of at most four characters"
                )));
            }
            Ok(value.to_owned())
        })
        .collect()
}

fn flag_ints(output: &mut String, name: &str, values: &[i64]) -> MolResult<()> {
    output.push_str(&format!("%FLAG {name}\n%FORMAT(10I8)\n"));
    if values.is_empty() {
        output.push('\n'); // AMBER reads one record even from an empty section.
    }
    for chunk in values.chunks(10) {
        for value in chunk {
            let field = value.to_string();
            if field.len() > 8 {
                return Err(MolError::invalid(format!(
                    "AMBER {name} integer exceeds 8 columns"
                )));
            }
            output.push_str(&format!("{field:>8}"));
        }
        output.push('\n');
    }
    Ok(())
}

fn flag_floats(output: &mut String, name: &str, values: &[f64]) -> MolResult<()> {
    output.push_str(&format!("%FLAG {name}\n%FORMAT(5E16.8)\n"));
    if values.is_empty() {
        output.push('\n');
    }
    for chunk in values.chunks(5) {
        for value in chunk {
            output.push_str(&scientific_f16(*value)?);
        }
        output.push('\n');
    }
    Ok(())
}

fn flag_strings(output: &mut String, name: &str, values: &[String]) -> MolResult<()> {
    for value in values {
        if value.is_empty() || !value.is_ascii() || value.len() > 4 {
            return Err(MolError::unsupported(format!(
                "AMBER {name} values must be nonempty ASCII of at most four characters"
            )));
        }
    }
    output.push_str(&format!("%FLAG {name}\n%FORMAT(20a4)\n"));
    for chunk in values.chunks(20) {
        for value in chunk {
            output.push_str(value);
            output.push_str(&" ".repeat(4 - value.len()));
        }
        output.push('\n');
    }
    Ok(())
}

fn scientific_f16(value: f64) -> MolResult<String> {
    if !value.is_finite() {
        return Err(MolError::invalid("AMBER output value must be finite"));
    }
    let raw = format!("{value:.8E}");
    let (mantissa, exponent) = raw
        .split_once('E')
        .ok_or_else(|| MolError::invalid("cannot format AMBER floating value"))?;
    let exponent = exponent
        .parse::<i32>()
        .map_err(|_| MolError::invalid("cannot format AMBER exponent"))?;
    let field = format!(
        "{mantissa}E{}{:02}",
        if exponent < 0 { '-' } else { '+' },
        exponent.abs()
    );
    if field.len() > 16 {
        return Err(MolError::invalid("AMBER floating value exceeds 16 columns"));
    }
    Ok(format!("{field:>16}"))
}

fn fixed_f12(value: f64) -> MolResult<String> {
    let field = format!("{value:.7}");
    if field.len() > 12 {
        return Err(MolError::invalid("AMBER inpcrd value exceeds 12 columns"));
    }
    Ok(format!("{field:>12}"))
}

fn fixed_fields(values: &[f64]) -> MolResult<String> {
    values.iter().map(|value| fixed_f12(*value)).collect()
}

fn integer<T>(value: T, field: &str) -> MolResult<i64>
where
    T: TryInto<i64>,
    T::Error: std::fmt::Debug,
{
    value
        .try_into()
        .map_err(|_| MolError::invalid(format!("AMBER {field} exceeds the integer range")))
}

/// Packed indexes are zero-based coordinate offsets: 3 * (atom number - 1).
fn packed_atom(atom: AtomId) -> MolResult<i64> {
    Ok(integer(atom.index(), "packed atom")? * 3)
}

fn parameter_index<T: PartialEq>(parameters: &mut Vec<T>, value: T) -> usize {
    if let Some(index) = parameters.iter().position(|existing| *existing == value) {
        index
    } else {
        parameters.push(value);
        parameters.len() - 1
    }
}

fn pair(first: usize, second: usize) -> (usize, usize) {
    (first.min(second), first.max(second))
}

fn angle_key(atoms: [AtomId; 3]) -> [AtomId; 3] {
    atoms.min([atoms[2], atoms[1], atoms[0]])
}

fn dihedral_key(atoms: [AtomId; 4], kind: DihedralKind) -> ([AtomId; 4], DihedralKind) {
    let canonical = match kind {
        DihedralKind::Proper => atoms.min([atoms[3], atoms[2], atoms[1], atoms[0]]),
        DihedralKind::Improper => atoms,
    };
    (canonical, kind)
}

fn norm(vector: [f64; 3]) -> f64 {
    (vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2]).sqrt()
}

fn angle_between(first: [f64; 3], second: [f64; 3]) -> f64 {
    let dot = first[0] * second[0] + first[1] * second[1] + first[2] * second[2];
    (dot / (norm(first) * norm(second))).clamp(-1.0, 1.0).acos()
}
