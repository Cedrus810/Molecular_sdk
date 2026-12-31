use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use mol_core::{
    AtomId, BondOrder, Cell, Length, MolError, MolResult, Periodicity, CELL_MATCH_TOLERANCE_NM,
};
use mol_model::{
    BoundaryCondition, DihedralKind, ForceSwitch, LongRangeElectrostatics, PairwiseNonbonded,
    PotentialSwitch, PotentialTerm,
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
pub struct AmberWriteSummary {
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Default)]
pub struct AmberTopologyWriter;

impl AmberTopologyWriter {
    pub fn write_path(path: impl AsRef<Path>, topology: &AmberTopologyData) -> MolResult<()> {
        Self::write_path_with_summary(path, topology).map(|_| ())
    }

    pub fn write_path_with_summary(
        path: impl AsRef<Path>,
        topology: &AmberTopologyData,
    ) -> MolResult<AmberWriteSummary> {
        let (text, warnings) = topology_to_text(topology)?;
        fs::write(path, text)
            .map_err(|error| MolError::invalid(format!("cannot write AMBER prmtop: {error}")))?;
        Ok(AmberWriteSummary { warnings })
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
        Self::write_paths_with_summary(topology_path, coordinate_path, system).map(|_| ())
    }

    pub fn write_paths_with_summary(
        topology_path: impl AsRef<Path>,
        coordinate_path: impl AsRef<Path>,
        system: &AmberSystem,
    ) -> MolResult<AmberWriteSummary> {
        if system.coordinates.frame.particle_count() != system.topology.structure.atoms.len() {
            return Err(MolError::invalid(
                "AMBER system coordinate and topology atom counts disagree",
            ));
        }
        if let (Some(expected), Some(actual)) =
            (system.topology.cell, system.coordinates.frame.cell())
        {
            let matches = expected
                .vectors
                .iter()
                .flatten()
                .zip(actual.vectors.iter().flatten())
                .all(|(left, right)| (left - right).abs() <= CELL_MATCH_TOLERANCE_NM);
            if !matches {
                return Err(MolError::invalid(
                    "AMBER system coordinate and topology cells disagree",
                ));
            }
        }
        let (topology_text, mut topology_warnings) = topology_to_text(&system.topology)?;
        let mut coordinates = system.coordinates.clone();
        if let (Some(expected), Some(actual)) = (system.topology.cell, coordinates.frame.cell()) {
            if expected.vectors != actual.vectors {
                coordinates.frame.set_cell(Some(expected))?;
                topology_warnings.push(
                    "coordinate cell differed within file precision; using the topology cell"
                        .to_owned(),
                );
            }
        }
        let mut positions = coordinates.frame.positions().to_vec();
        system
            .topology
            .topology
            .reconstruct_virtual_sites(&mut positions)?;
        coordinates.frame.set_positions(positions)?;
        let coordinate_text = inpcrd_to_text(&coordinates)?;
        fs::write(topology_path, topology_text)
            .map_err(|error| MolError::invalid(format!("cannot write AMBER prmtop: {error}")))?;
        fs::write(coordinate_path, coordinate_text)
            .map_err(|error| MolError::invalid(format!("cannot write AMBER inpcrd: {error}")))?;
        Ok(AmberWriteSummary {
            warnings: topology_warnings,
        })
    }
}

/// CHARMM terms exist only in the CHAMBER variant of the prmtop format.
pub(crate) fn needs_chamber(terms: &[PotentialTerm]) -> bool {
    terms.iter().any(|term| {
        matches!(
            term,
            PotentialTerm::UreyBradley { .. } | PotentialTerm::ImproperHarmonic { .. }
        )
    })
}

fn topology_to_text(topology: &AmberTopologyData) -> MolResult<(String, Vec<String>)> {
    let (mut topology, mut warnings) = normalize_constraints(topology)?;
    normalize_virtual_sites(&mut topology, &mut warnings)?;
    validate_topology(&topology)?;
    let topology = &topology;
    let structure = &topology.structure;
    let atom_count = structure.atoms.len();
    let type_count = topology
        .hamiltonian
        .pairwise
        .as_ref()
        .map_or(0, |pairwise| pairwise.type_count);
    let residues = residue_layout(structure)?;
    let (bonds_with_hydrogen, bonds_without_hydrogen, bond_parameters) = bond_layout(topology)?;
    let (angles, angle_parameters) = angle_layout(topology)?;
    let (dihedrals, dihedral_parameters) = dihedral_layout(topology)?;
    let exclusions = exclusion_layout(topology)?;
    if topology.hamiltonian.terms.iter().any(|term| {
        matches!(
            term,
            PotentialTerm::DihedralRyckaertBellemans { .. }
                | PotentialTerm::DihedralTabulated { .. }
        )
    }) {
        return Err(MolError::unsupported(
            "AMBER prmtop holds only periodic dihedrals; Ryckaert-Bellemans ones must be expanded first",
        ));
    }
    let chamber = needs_chamber(&topology.hamiltonian.terms);
    let lj = lj_layout(topology, chamber)?;

    let mut pointers = vec![0_i64; 32];
    pointers[0] = integer(atom_count, "atom count")?;
    pointers[1] = integer(type_count, "atom type count")?;
    pointers[2] = integer(bonds_with_hydrogen.len() / 3, "bond count with hydrogen")?;
    pointers[3] = integer(
        bonds_without_hydrogen.len() / 3,
        "bond count without hydrogen",
    )?;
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
    let prmtop_box = topology.cell.as_ref().map(box_dimensions).transpose()?;
    pointers[27] = prmtop_box.map_or(0, |(kind, _)| kind);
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
    pointers[30] = integer(topology.topology.virtual_sites.len(), "NUMEXTRA")?;
    pointers[31] = 1;

    let mut output = String::from("%VERSION VERSION_STAMP = V0001.000  DATE = 12/24/26 00:00:00\n");
    // sander switches to CHARMM rules when it finds these two sections.
    output.push_str(if chamber {
        "%FLAG CTITLE\n%FORMAT(20a4)\nMolecular SDK\n"
    } else {
        "%FLAG TITLE\n%FORMAT(20a4)\nMolecular SDK\n"
    });
    flag_ints(&mut output, "POINTERS", &pointers)?;
    if chamber {
        output.push_str(&format!(
            "%FLAG FORCE_FIELD_TYPE\n%FORMAT(i2,a78)\n 1{:>78}\n",
            "CHARMM force field: converted by Molecular SDK"
        ));
    }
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
    let chain_ids_omitted = structure
        .chains
        .iter()
        .any(|chain| !chain.name.is_ascii() || chain.name.len() > 4);
    if let Some(chain_ids) = chain_labels(structure, &residues)? {
        flag_strings(&mut output, "RESIDUE_CHAINID", &chain_ids)?;
    } else if chain_ids_omitted {
        warnings.push(
            "AMBER RESIDUE_CHAINID omitted because at least one chain name exceeds four ASCII characters"
                .to_owned(),
        );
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
    flag_ints(&mut output, "BONDS_INC_HYDROGEN", &bonds_with_hydrogen)?;
    flag_ints(
        &mut output,
        "BONDS_WITHOUT_HYDROGEN",
        &bonds_without_hydrogen,
    )?;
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
    if chamber {
        flag_floats(&mut output, "LENNARD_JONES_14_ACOEF", &lj.a14)?;
        flag_floats(&mut output, "LENNARD_JONES_14_BCOEF", &lj.b14)?;
        write_urey_bradley_flags(&mut output, topology)?;
        write_improper_flags(&mut output, topology)?;
    }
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
    if let Some((_, dimensions)) = prmtop_box {
        let molecules = molecule_sizes(structure)?;
        let molecule_count = integer(molecules.len(), "molecule count")?;
        // Like tleap and ParmEd, count everything from the first water on as solvent.
        let (solute_residues, first_solvent) = match first_water(structure, &molecules) {
            Some((molecule, atom)) => {
                let residue = residues.partition_point(|(_, start)| *start <= atom) - 1;
                (integer(residue, "solute residue count")?, molecule + 1)
            }
            None => (pointers[11], molecules.len() + 1),
        };
        flag_ints(
            &mut output,
            "SOLVENT_POINTERS",
            &[
                solute_residues,
                molecule_count,
                integer(first_solvent, "solvent molecule")?,
            ],
        )?;
        flag_ints(&mut output, "ATOMS_PER_MOLECULE", &molecules)?;
        flag_floats(&mut output, "BOX_DIMENSIONS", &dimensions)?;
    }
    write_cmap_flags(&mut output, topology, chamber)?;
    Ok((output, warnings))
}

/// Writes `CMAP_COUNT`, `CMAP_RESOLUTION`, `CMAP_PARAMETER_nn` and `CMAP_INDEX`.
/// Grids are phi-major from -180 degrees and converted to kcal/mol.
/// CHAMBER files use the prefix `CHARMM_`.
fn write_cmap_flags(
    output: &mut String,
    topology: &AmberTopologyData,
    chamber: bool,
) -> MolResult<()> {
    let prefix = if chamber { "CHARMM_" } else { "" };
    let grids = &topology.hamiltonian.cmap_grids;
    let mut indexes = Vec::new();
    for term in &topology.hamiltonian.terms {
        if let PotentialTerm::Cmap { atoms, grid, .. } = term {
            for atom in atoms {
                indexes.push(integer(atom.index() + 1, "CMAP atom index")?);
            }
            indexes.push(integer(grid + 1, "CMAP type index")?);
        }
    }
    if grids.is_empty() && indexes.is_empty() {
        return Ok(());
    }
    flag_ints_format(
        output,
        &format!("{prefix}CMAP_COUNT"),
        "2I8",
        2,
        &[
            integer(indexes.len() / 6, "CMAP term count")?,
            integer(grids.len(), "CMAP type count")?,
        ],
    )?;
    let resolutions = grids
        .iter()
        .map(|grid| integer(grid.size, "CMAP resolution"))
        .collect::<MolResult<Vec<_>>>()?;
    flag_ints_format(
        output,
        &format!("{prefix}CMAP_RESOLUTION"),
        "20I4",
        20,
        &resolutions,
    )?;
    for (index, grid) in grids.iter().enumerate() {
        output.push_str(&format!(
            "%FLAG {prefix}CMAP_PARAMETER_{:02}\n%FORMAT(8F9.5)\n",
            index + 1
        ));
        for chunk in grid.energies_kj_per_mol.chunks(8) {
            for value in chunk {
                let field = format!("{:.5}", value / KCAL_TO_KJ);
                if field.len() > 9 {
                    return Err(MolError::invalid("AMBER CMAP energy exceeds 9 columns"));
                }
                output.push_str(&format!("{field:>9}"));
            }
            output.push('\n');
        }
    }
    flag_ints_format(output, &format!("{prefix}CMAP_INDEX"), "6I8", 6, &indexes)
}

/// 1-3 springs by their two end atoms, in the CHARMM form `K (r - r0)^2`.
fn write_urey_bradley_flags(output: &mut String, topology: &AmberTopologyData) -> MolResult<()> {
    let mut parameters = Vec::new();
    let mut records = Vec::new();
    for term in &topology.hamiltonian.terms {
        if let PotentialTerm::UreyBradley {
            atoms,
            force_constant_kj_per_mol_nm2,
            equilibrium,
            ..
        } = term
        {
            let parameter = (
                force_constant_kj_per_mol_nm2 / (KCAL_TO_KJ / 0.01) / AMBER_HARMONIC_FACTOR,
                equilibrium.as_nm() / 0.1,
            );
            records.extend([
                integer(atoms[0].index() + 1, "Urey-Bradley atom")?,
                integer(atoms[2].index() + 1, "Urey-Bradley atom")?,
                integer(
                    parameter_index(&mut parameters, parameter) + 1,
                    "Urey-Bradley type",
                )?,
            ]);
        }
    }
    flag_ints_format(
        output,
        "CHARMM_UREY_BRADLEY_COUNT",
        "2I8",
        2,
        &[
            integer(records.len() / 3, "Urey-Bradley count")?,
            integer(parameters.len(), "Urey-Bradley type count")?,
        ],
    )?;
    flag_ints(output, "CHARMM_UREY_BRADLEY", &records)?;
    write_parameter_flags(output, "CHARMM_UREY_BRADLEY", &parameters)
}

/// Harmonic impropers in the CHARMM form `K (psi - psi0)^2` with psi0 in radians.
fn write_improper_flags(output: &mut String, topology: &AmberTopologyData) -> MolResult<()> {
    let mut parameters = Vec::new();
    let mut records = Vec::new();
    for term in &topology.hamiltonian.terms {
        if let PotentialTerm::ImproperHarmonic {
            atoms,
            force_constant_kj_per_mol_rad2,
            equilibrium,
            ..
        } = term
        {
            let parameter = (
                force_constant_kj_per_mol_rad2 / KCAL_TO_KJ / AMBER_HARMONIC_FACTOR,
                equilibrium.as_rad(),
            );
            for atom in atoms {
                records.push(integer(atom.index() + 1, "improper atom")?);
            }
            records.push(integer(
                parameter_index(&mut parameters, parameter) + 1,
                "improper type",
            )?);
        }
    }
    let count = |value: usize| integer(value, "improper count").map(|value| [value]);
    flag_ints(output, "CHARMM_NUM_IMPROPERS", &count(records.len() / 5)?)?;
    flag_ints(output, "CHARMM_IMPROPERS", &records)?;
    flag_ints(output, "CHARMM_NUM_IMPR_TYPES", &count(parameters.len())?)?;
    let (constants, phases): (Vec<_>, Vec<_>) = parameters.into_iter().unzip();
    flag_floats(output, "CHARMM_IMPROPER_FORCE_CONSTANT", &constants)?;
    flag_floats(output, "CHARMM_IMPROPER_PHASE", &phases)
}

fn flag_ints_format(
    output: &mut String,
    name: &str,
    format: &str,
    per_line: usize,
    values: &[i64],
) -> MolResult<()> {
    let width = format
        .split('I')
        .nth(1)
        .and_then(|width| width.parse::<usize>().ok())
        .ok_or_else(|| MolError::invalid("invalid AMBER integer format"))?;
    output.push_str(&format!("%FLAG {name}\n%FORMAT({format})\n"));
    if values.is_empty() {
        output.push('\n');
    }
    for chunk in values.chunks(per_line) {
        for value in chunk {
            let field = value.to_string();
            if field.len() > width {
                return Err(MolError::invalid(format!(
                    "AMBER {name} integer exceeds {width} columns"
                )));
            }
            output.push_str(&format!("{field:>width$}"));
        }
        output.push('\n');
    }
    Ok(())
}

fn normalize_constraints(
    topology: &AmberTopologyData,
) -> MolResult<(AmberTopologyData, Vec<String>)> {
    topology.structure.validate()?;
    topology.topology.validate(&topology.structure)?;
    topology.hamiltonian.validate(&topology.structure)?;
    let mut normalized = topology.clone();
    if normalized.topology.constraints.is_empty() {
        return Ok((normalized, Vec::new()));
    }

    let mut structure_bonds = normalized
        .structure
        .bonds
        .iter()
        .map(|bond| pair(bond.first.index(), bond.second.index()))
        .collect::<HashSet<_>>();
    let mut topology_bonds = normalized
        .topology
        .bonds
        .iter()
        .map(|bond| pair(bond.atoms[0].index(), bond.atoms[1].index()))
        .collect::<HashSet<_>>();
    let mut exclusions = normalized
        .topology
        .exclusions
        .iter()
        .map(|exclusion| pair(exclusion.first.index(), exclusion.second.index()))
        .collect::<HashSet<_>>();
    let mut term_positions = HashMap::<_, Vec<usize>>::new();
    for (index, term) in normalized.hamiltonian.terms.iter().enumerate() {
        if let PotentialTerm::BondHarmonic { atoms, .. } = term {
            term_positions
                .entry(pair(atoms[0].index(), atoms[1].index()))
                .or_default()
                .push(index);
        }
    }

    let mut represented = 0;
    let mut synthesized = 0;
    let constraints = normalized.topology.constraints.clone();
    // Rigid water gets an H-H bond this way, as in topologies from tleap.
    for constraint in &constraints {
        let first = constraint.atoms[0];
        let second = constraint.atoms[1];
        let key = pair(first.index(), second.index());
        if !structure_bonds.contains(&key) {
            normalized
                .structure
                .add_bond(first, second, BondOrder::Single)?;
            structure_bonds.insert(key);
        }
        if !topology_bonds.contains(&key) {
            normalized.topology.add_bond(first, second)?;
            topology_bonds.insert(key);
        }
        if !exclusions.contains(&key) {
            normalized.topology.add_exclusion(first, second)?;
            exclusions.insert(key);
        }
        match term_positions.get(&key).map(Vec::as_slice) {
            Some([index]) => {
                if let PotentialTerm::BondHarmonic { equilibrium, .. } =
                    &mut normalized.hamiltonian.terms[*index]
                {
                    *equilibrium = constraint.distance;
                }
            }
            Some([]) | None => {
                normalized
                    .hamiltonian
                    .terms
                    .push(PotentialTerm::BondHarmonic {
                        atoms: [first, second],
                        force_constant_kj_per_mol_nm2: 0.0,
                        equilibrium: constraint.distance,
                        source: "AMBER constraint approximation".to_owned(),
                    });
                synthesized += 1;
            }
            Some(_) => {
                return Err(MolError::invalid(
                    "AMBER constraint bond has multiple harmonic terms",
                ));
            }
        }
        represented += 1;
    }
    normalized.topology.constraints.clear();

    let mut warnings = Vec::new();
    if represented > 0 {
        warnings.push(format!(
            "AMBER prmtop does not encode constraints; {represented} constraint(s) were written as bonds with equilibrium lengths; set ntc/ntf in mdin"
        ));
    }
    if synthesized > 0 {
        warnings.push(format!(
            "{synthesized} AMBER constraint bond(s) had no harmonic force constant; zero placeholders were written and require ntc/ntf"
        ));
    }
    Ok((normalized, warnings))
}

fn normalize_virtual_sites(
    topology: &mut AmberTopologyData,
    warnings: &mut Vec<String>,
) -> MolResult<()> {
    if topology.topology.virtual_sites.is_empty() {
        return Ok(());
    }
    let sites = topology.topology.virtual_sites.clone();
    let mut angles = HashMap::new();
    let mut lengths = HashMap::new();
    for term in &topology.hamiltonian.terms {
        match term {
            PotentialTerm::AngleHarmonic {
                atoms, equilibrium, ..
            } => {
                angles.insert(
                    (atoms[1].index(), pair(atoms[0].index(), atoms[2].index())),
                    equilibrium.as_rad(),
                );
            }
            PotentialTerm::BondHarmonic {
                atoms, equilibrium, ..
            } => {
                lengths
                    .entry(pair(atoms[0].index(), atoms[1].index()))
                    .or_insert(equilibrium.as_nm());
            }
            _ => {}
        }
    }
    let mut assumed = 0;
    let mut written = 0;
    for site in sites {
        let mol_model::VirtualSiteGeometry::Linear { weights } = site.geometry else {
            return Err(MolError::unsupported(
                "AMBER extra-point writing currently requires linear water virtual sites",
            ));
        };
        if weights.len() != 3
            || (weights[1] - weights[2]).abs() > 1.0e-12
            || (weights[0] + weights[1] + weights[2] - 1.0).abs() > 1.0e-12
        {
            return Err(MolError::unsupported(
                "AMBER extra-point writing requires symmetric three-parent water geometry",
            ));
        }
        let [oxygen, first_hydrogen, second_hydrogen] = site.parents.as_slice() else {
            return Err(MolError::invalid(
                "AMBER virtual site requires three parents",
            ));
        };
        let oxygen = *oxygen;
        let first_hydrogen = *first_hydrogen;
        let second_hydrogen = *second_hydrogen;
        let site_index = site.atom.index();
        topology.atom_types[site_index] = "EP".to_owned();
        topology.structure.atoms[site_index].mass = Some(mol_core::Mass::new(0.0));
        let oxygen_hydrogen = pair(oxygen.index(), first_hydrogen.index());
        let hydrogen_hydrogen = pair(first_hydrogen.index(), second_hydrogen.index());
        let length_oh = lengths
            .get(&oxygen_hydrogen)
            .copied()
            .ok_or_else(|| MolError::invalid("AMBER virtual site requires an O-H bond term"))?;
        // sander places the site from the lengths written here, so they must
        // describe the water model at hand.
        let from_angle = |angle: f64| 2.0 * length_oh * (angle / 2.0).sin();
        let length_hh = lengths
            .get(&hydrogen_hydrogen)
            .copied()
            .or_else(|| {
                angles
                    .get(&(oxygen.index(), hydrogen_hydrogen))
                    .map(|angle| from_angle(*angle))
            })
            .unwrap_or_else(|| {
                assumed += 1;
                from_angle(104.52_f64.to_radians())
            });
        let denominator = (length_oh * length_oh - 0.25 * length_hh * length_hh).sqrt();
        if denominator <= 0.0 {
            return Err(MolError::invalid(
                "AMBER virtual-site water geometry is degenerate",
            ));
        }
        let length_site = (weights[1] + weights[2]) * denominator;
        add_zero_bond(topology, oxygen, site.atom, length_site)?;
        if !topology
            .topology
            .bonds
            .iter()
            .any(|bond| pair(bond.atoms[0].index(), bond.atoms[1].index()) == hydrogen_hydrogen)
        {
            add_zero_bond(topology, first_hydrogen, second_hydrogen, length_hh)?;
        }
        written += 1;
    }
    if assumed > 0 {
        warnings.push(format!(
            "{assumed} water(s) with a virtual site state neither an H-H distance nor an H-O-H angle; the TIP4P angle of 104.52 degrees was assumed"
        ));
    }
    if written > 0 {
        warnings.push(format!(
            "{written} AMBER virtual site(s) written as EP atoms with zero-force EP-O and H-H bonds; sander reconstructs their positions"
        ));
    }
    Ok(())
}

fn add_zero_bond(
    topology: &mut AmberTopologyData,
    first: mol_core::AtomId,
    second: mol_core::AtomId,
    length_nm: f64,
) -> MolResult<()> {
    let key = pair(first.index(), second.index());
    if topology
        .topology
        .bonds
        .iter()
        .any(|bond| pair(bond.atoms[0].index(), bond.atoms[1].index()) == key)
    {
        return Ok(());
    }
    if !topology
        .structure
        .bonds
        .iter()
        .any(|bond| pair(bond.first.index(), bond.second.index()) == key)
    {
        topology
            .structure
            .add_bond(first, second, BondOrder::Single)?;
    }
    topology.topology.add_bond(first, second)?;
    if !topology
        .topology
        .exclusions
        .iter()
        .any(|exclusion| pair(exclusion.first.index(), exclusion.second.index()) == key)
    {
        topology.topology.add_exclusion(first, second)?;
        if let Some(pairwise) = &mut topology.hamiltonian.pairwise {
            pairwise.excluded = PairwiseNonbonded::excluded_pairs(&topology.topology);
        }
    }
    topology
        .hamiltonian
        .terms
        .push(PotentialTerm::BondHarmonic {
            atoms: [first, second],
            force_constant_kj_per_mol_nm2: 0.0,
            equilibrium: Length::new(length_nm),
            source: "AMBER extra-point connectivity".to_owned(),
        });
    Ok(())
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
    if !topology.topology.constraints.is_empty() {
        return Err(MolError::unsupported(
            "AMBER writer does not support constraints",
        ));
    }
    let rules = &topology.hamiltonian.nonbonded;
    // The A and B tables hold every type pair, so any mixing rule fits.
    if rules.charge_scale_12 != 0.0
        || rules.charge_scale_13 != 0.0
        || rules.lj_scale_12 != 0.0
        || rules.lj_scale_13 != 0.0
    {
        return Err(MolError::unsupported(
            "AMBER writer requires zero 1-2/1-3 scaling",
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
        .enumerate()
        .any(|(index, atom)| {
            atom.mass.is_none_or(|mass| {
                if topology
                    .topology
                    .virtual_sites
                    .iter()
                    .any(|site| site.atom.index() == index)
                {
                    mass.as_da() != 0.0
                } else {
                    mass.as_da() <= 0.0
                }
            })
        })
    {
        return Err(MolError::invalid(
            "AMBER writer requires zero mass for virtual sites and positive mass for other atoms",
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

/// Index and first atom of the first water molecule: one oxygen, two hydrogens,
/// and any massless sites, whatever the residue is called.
fn first_water(structure: &mol_core::Structure, molecules: &[i64]) -> Option<(usize, usize)> {
    let mut start = 0;
    for (index, size) in molecules.iter().enumerate() {
        let end = start + usize::try_from(*size).ok()?;
        let (mut oxygens, mut hydrogens, mut others) = (0, 0, 0);
        for atom in &structure.atoms[start..end] {
            let mass = atom.mass.map_or(0.0, |mass| mass.as_da());
            match atom.element.as_deref() {
                Some("O") => oxygens += 1,
                Some("H") => hydrogens += 1,
                None if mass == 0.0 => {}
                // Some sources, such as OpenMM System XML, give masses only.
                None if (15.5..16.5).contains(&mass) => oxygens += 1,
                None if (0.9..1.1).contains(&mass) => hydrogens += 1,
                _ => others += 1,
            }
        }
        if (oxygens, hydrogens, others) == (1, 2, 0) {
            return Some((index, start));
        }
        start = end;
    }
    None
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

fn bond_layout(topology: &AmberTopologyData) -> MolResult<(Vec<i64>, Vec<i64>, BondParameters)> {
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
    let mut records_with_hydrogen = Vec::new();
    let mut records_without_hydrogen = Vec::new();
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
        let record = [
            packed_atom(bond.atoms[0])?,
            packed_atom(bond.atoms[1])?,
            integer(parameter as i64 + 1, "bond parameter index")?,
        ];
        if is_hydrogen(&topology.structure.atoms[bond.atoms[0].index()])
            || is_hydrogen(&topology.structure.atoms[bond.atoms[1].index()])
        {
            records_with_hydrogen.extend(record);
        } else {
            records_without_hydrogen.extend(record);
        }
    }
    if records_with_hydrogen.len() / 3 + records_without_hydrogen.len() / 3
        != topology.topology.bonds.len()
    {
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
    Ok((records_with_hydrogen, records_without_hydrogen, parameters))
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
    let harmonic_impropers = topology
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::ImproperHarmonic { atoms, .. } => Some(*atoms),
            _ => None,
        })
        .collect::<HashSet<_>>();
    // Placeholders for dihedrals without a 1-4 interaction, which still need
    // positive scales.
    let default_scales = if needs_chamber(&topology.hamiltonian.terms) {
        (1.0, 1.0)
    } else {
        (1.0 / 1.2, 0.5)
    };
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
        if matches.is_empty() && harmonic_impropers.contains(&dihedral.atoms) {
            continue;
        }
        if matches.is_empty() {
            return Err(MolError::invalid(
                "each AMBER topology dihedral requires at least one periodic term",
            ));
        }
        matched_terms += matches.len();
        let end_pair = pair(dihedral.atoms[0].index(), dihedral.atoms[3].index());
        let exception = exceptions.get(&end_pair);
        let (charge_scale, lj_scale) = exception.map_or(default_scales, |exception| {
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
    /// Coefficients for 1-4 pairs; filled only for CHAMBER files.
    a14: Vec<f64>,
    b14: Vec<f64>,
}

/// A and B in kcal/mol and angstrom.
fn lj_coefficients(sigma_nm: f64, epsilon_kj_per_mol: f64) -> MolResult<(f64, f64)> {
    let sigma6 = (sigma_nm / 0.1).powi(6);
    let b = 4.0 * epsilon_kj_per_mol / KCAL_TO_KJ * sigma6;
    let a = b * sigma6;
    if !a.is_finite() || a < 0.0 || (epsilon_kj_per_mol != 0.0 && a == 0.0) {
        return Err(MolError::invalid(
            "AMBER Lennard-Jones coefficients overflow or are invalid",
        ));
    }
    Ok((a, b))
}

/// Checks the nonbonded IR against the AMBER arrays and derives A/B coefficients.
fn lj_layout(topology: &AmberTopologyData, chamber: bool) -> MolResult<LjLayout> {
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
    let mut lj14 = HashMap::<(usize, usize), (f64, f64)>::new();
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
        let types = pair(pairwise.type_indexes[key.0], pairwise.type_indexes[key.1]);
        if chamber {
            let sigma = exception.lj_sigma.map_or(0.0, Length::as_nm);
            let epsilon = exception.lj_epsilon_kj_per_mol.unwrap_or(0.0);
            let term = lj_terms.remove(&key).unwrap_or((sigma, 0.0));
            if !close(term.1, epsilon) || (epsilon != 0.0 && !close(term.0, sigma)) {
                return Err(MolError::invalid(
                    "AMBER 1-4 Lennard-Jones term does not match the exception",
                ));
            }
            let value = lj_coefficients(sigma, epsilon / exception.lj_scale)?;
            let stored = *lj14.entry(types).or_insert(value);
            // The file keeps nine significant digits.
            let same = |first: f64, second: f64| (first - second).abs() <= 1.0e-8 * first.abs();
            if !same(stored.0, value.0) || !same(stored.1, value.1) {
                return Err(MolError::unsupported(format!(
                    "AMBER stores 1-4 Lennard-Jones parameters per type pair, but pairs of types {} and {} differ",
                    types.0 + 1,
                    types.1 + 1
                )));
            }
            continue;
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
        a14: Vec::new(),
        b14: Vec::new(),
    };
    // sander computes 1-4 indexes as j (j - 1) / 2 + i without consulting
    // NONBONDED_PARM_INDEX, so the coefficients must follow that order.
    for second in 0..pairwise.type_count {
        for first in 0..=second {
            let parameters = pairwise
                .lj_parameters(first, second)
                .ok_or_else(|| MolError::invalid("AMBER atom type is out of bounds"))?;
            let (a, b) = lj_coefficients(parameters.sigma.as_nm(), parameters.epsilon_kj_per_mol)?;
            layout.a.push(a);
            layout.b.push(b);
            if chamber {
                // Type pairs without a 1-4 pair are never looked up.
                let (a, b) = lj14.get(&(first, second)).copied().unwrap_or((a, b));
                layout.a14.push(a);
                layout.b14.push(b);
            }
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

/// `IFBOX` and `BOX_DIMENSIONS`. The section holds one angle, so programs take
/// the others of a general triclinic box from the coordinate file.
fn box_dimensions(cell: &Cell) -> MolResult<(i64, [f64; 4])> {
    // Coordinate files give angles with seven decimals.
    const ANGLE_TOLERANCE_RAD: f64 = 1.0e-7;
    let (lengths, angles) = cell_lengths_angles(cell)?;
    let all = |expected: f64| {
        angles
            .iter()
            .all(|angle| (angle - expected).abs() <= ANGLE_TOLERANCE_RAD)
    };
    let octahedral = (-1.0_f64 / 3.0).acos();
    let (kind, angle) = if all(std::f64::consts::FRAC_PI_2) {
        (1, 90.0)
    } else if all(octahedral) {
        (2, octahedral.to_degrees())
    } else {
        (3, angles[1].to_degrees())
    };
    Ok((
        kind,
        [
            angle,
            lengths[0] * 10.0,
            lengths[1] * 10.0,
            lengths[2] * 10.0,
        ],
    ))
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
        .any(|label| !label.is_ascii() || label.len() > 4)
    {
        return Ok(None);
    }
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
    element
        .and_then(mol_core::atomic_number)
        .map_or(0, i64::from)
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
