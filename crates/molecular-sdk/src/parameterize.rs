//! From a structure and a force field to a parameterized system.

use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use mol_convert::SystemFormat;
use mol_core::{Bond, BondId, BondOrder, Frame, MolError, MolResult, Structure};
use mol_forcefield::{
    AssignOptions, Assignment, AssignmentReport, EnvironmentOptions, ForceField, SmirnoffForceField,
};
use mol_io::{Mol2Reader, MoleculeFormat, MoleculeReader, MoleculeRecord, ReadStatus, SdfReader};
use mol_model::{BoundaryCondition, LongRangeElectrostatics};
use mol_ops::perceive_bonds;

use crate::convert::{load_parameters, LoadedSystem, SystemLoadOptions};
use crate::trajectory::{
    detect_trajectory_format, open_trajectory, structure_from_metadata, TrajectoryReadOptions,
};

/// Where the bonds used for template matching come from.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum BondSource {
    /// Add bonds from distances when some atom of a residue with several atoms
    /// has no bond, as in PDB files.
    #[default]
    Auto,
    /// Use only the bonds of the structure.
    Structure,
    /// Always add bonds from distances.
    Distances,
}

#[derive(Debug, Clone, Default)]
pub struct ParameterizeOptions {
    pub assign: AssignOptions,
    pub bonds: BondSource,
}

#[derive(Debug, Clone)]
pub struct ParameterizedSystem {
    pub system: LoadedSystem,
    pub report: AssignmentReport,
    /// Bonds added from distances.
    pub perceived_bonds: usize,
}

/// Opens a molecule library for sequential reading.
pub fn open_molecules<'a>(
    reader: impl BufRead + 'a,
    format: MoleculeFormat,
) -> Box<dyn MoleculeReader + 'a> {
    match format {
        MoleculeFormat::Sdf => Box::new(SdfReader::new(reader)),
        MoleculeFormat::Mol2 => Box::new(Mol2Reader::new(reader)),
    }
}

/// SDF data item in which OpenFF stores partial charges.
const CHARGE_ITEM: &str = "atom.dprop.PartialCharge";

/// Atoms, bonds, and coordinates that parameters are to be found for.
#[derive(Debug, Clone)]
pub struct LoadedStructure {
    pub structure: Structure,
    pub frame: Frame,
    /// One charge per atom, when a molecule file states them.
    pub partial_charges_e: Option<Vec<f64>>,
    pub warnings: Vec<String>,
}

fn read_molecule(input: &Path, format: MoleculeFormat) -> MolResult<MoleculeRecord> {
    let file = File::open(input)
        .map_err(|error| MolError::io(format!("cannot open {}: {error}", input.display())))?;
    let mut reader = open_molecules(BufReader::new(file), format);
    let (Some(record), None) = (reader.read_record()?, reader.read_record()?) else {
        return Err(MolError::invalid(format!(
            "{} must hold exactly one molecule",
            input.display()
        )));
    };
    Ok(record)
}

/// Partial charges of a record: the charge column of MOL2, or the data item
/// that OpenFF writes into SDF.
pub fn partial_charges(record: &MoleculeRecord) -> MolResult<Option<Vec<f64>>> {
    let column = record
        .atoms
        .iter()
        .map(|atom| atom.partial_charge_e)
        .collect::<Option<Vec<_>>>()
        .filter(|charges| !charges.is_empty());
    let Some(item) = record.data.iter().find(|item| item.name == CHARGE_ITEM) else {
        return Ok(column);
    };
    let charges = item
        .value
        .split_whitespace()
        .map(str::parse::<f64>)
        .collect::<Result<Vec<_>, _>>()
        .ok()
        .filter(|charges| charges.len() == record.atoms.len())
        .ok_or_else(|| {
            MolError::invalid(format!(
                "molecule \"{}\": {CHARGE_ITEM} must hold one number for each of the {} atoms",
                record.name,
                record.atoms.len()
            ))
        })?;
    Ok(Some(charges))
}

/// Reads the partial charges of a file with the same atoms in the same order.
pub fn load_partial_charges(input: &Path, structure: &Structure) -> MolResult<Vec<f64>> {
    let fail = |message: String| MolError::invalid(format!("{}: {message}", input.display()));
    let format = MoleculeFormat::from_path(input)
        .ok_or_else(|| fail("charges are read from MOL2 or SDF files".to_owned()))?;
    let record = read_molecule(input, format)?;
    if record.structure.atoms.len() != structure.atoms.len() {
        return Err(fail(format!(
            "the file has {} atoms, but the structure {}",
            record.structure.atoms.len(),
            structure.atoms.len()
        )));
    }
    for (own, other) in structure.atoms.iter().zip(&record.structure.atoms) {
        if own.element != other.element {
            return Err(fail(format!(
                "atom {} is {}, but {} in the structure; the atoms must have the same order",
                own.id.index(),
                other.element.as_deref().unwrap_or("unknown"),
                own.element.as_deref().unwrap_or("unknown")
            )));
        }
    }
    partial_charges(&record)?.ok_or_else(|| fail("the file has no partial charges".to_owned()))
}

fn load_molecule(input: &Path, format: MoleculeFormat) -> MolResult<LoadedStructure> {
    let record = read_molecule(input, format)?;
    let partial_charges_e = partial_charges(&record)?;
    let mut structure = record.structure;
    if structure.residues.is_empty() {
        // The PDB name for an unknown ligand; SDF has no residues.
        let residue = structure.add_residue("UNL", Some(1), None)?;
        for atom in &mut structure.atoms {
            atom.residue = Some(residue);
        }
    }
    Ok(LoadedStructure {
        structure,
        frame: record.frame,
        partial_charges_e,
        warnings: record.warnings,
    })
}

/// Reads the atoms and coordinates of a structure file, of a file with one
/// molecule, or of an engine system whose parameters are to be replaced.
pub fn load_structure(
    input: &Path,
    coordinates: Option<&Path>,
    trajectory: &TrajectoryReadOptions,
    system: &SystemLoadOptions,
) -> MolResult<LoadedStructure> {
    if SystemFormat::from_path(input).is_some() {
        let loaded = load_parameters(input, coordinates, system)?;
        let mut frame = loaded.coordinates.ok_or_else(|| {
            MolError::invalid(format!(
                "{} holds no coordinates; add --coordinates",
                input.display()
            ))
        })?;
        if frame.cell().is_none() {
            frame.set_cell(loaded.cell)?;
        }
        return Ok(LoadedStructure {
            structure: loaded.structure,
            frame,
            partial_charges_e: None,
            warnings: loaded.warnings,
        });
    }
    if coordinates.is_some() {
        return Err(MolError::invalid(
            "a structure file holds its own coordinates",
        ));
    }
    if let Some(format) = MoleculeFormat::from_path(input) {
        return load_molecule(input, format);
    }
    let format = detect_trajectory_format(input)?;
    let mut reader = open_trajectory(input, format, trajectory)?;
    let mut frame = Frame::empty();
    if reader.read_into(&mut frame)? != ReadStatus::Ready {
        return Err(MolError::invalid(format!(
            "{} holds no complete frame",
            input.display()
        )));
    }
    let metadata = reader.structure_metadata().ok_or_else(|| {
        MolError::unsupported(format!(
            "{} does not name its atoms and residues",
            input.display()
        ))
    })?;
    if metadata
        .particles
        .iter()
        .all(|particle| particle.element.is_none())
    {
        return Err(MolError::unsupported(format!(
            "{} does not record elements, which template matching needs; use PDB or mmCIF",
            input.display()
        )));
    }
    let structure = structure_from_metadata(metadata)?;
    Ok(LoadedStructure {
        structure,
        frame,
        partial_charges_e: None,
        warnings: reader.warnings(),
    })
}

/// Assigns the parameters of `force_field` to a structure with hydrogens.
pub fn parameterize(
    mut structure: Structure,
    coordinates: Frame,
    force_field: &ForceField,
    options: &ParameterizeOptions,
) -> MolResult<ParameterizedSystem> {
    if coordinates.particle_count() != structure.atoms.len() {
        return Err(MolError::invalid(
            "structure and coordinates have different atom counts",
        ));
    }
    let perceived_bonds = complete_bonds(&mut structure, &coordinates, options.bonds)?;
    let assignment = force_field.assign(&structure, &options.assign)?;
    Ok(parameterized(assignment, coordinates, perceived_bonds))
}

/// Assigns the parameters of a SMIRNOFF force field to a structure with
/// hydrogens, formal charges, and bond orders.
pub fn parameterize_by_environment(
    structure: &Structure,
    coordinates: Frame,
    force_field: &SmirnoffForceField,
    options: &EnvironmentOptions<'_>,
) -> MolResult<ParameterizedSystem> {
    if coordinates.particle_count() != structure.atoms.len() {
        return Err(MolError::invalid(
            "structure and coordinates have different atom counts",
        ));
    }
    let assignment = force_field.assign(structure, options)?;
    let mut coordinates = coordinates;
    if !assignment.topology.virtual_sites.is_empty() {
        let mut positions = coordinates.positions().to_vec();
        positions.resize(assignment.structure.atoms.len() * 3, 0.0);
        assignment
            .topology
            .reconstruct_virtual_sites(&mut positions)?;
        coordinates.set_velocities(None)?;
        coordinates.set_forces(None)?;
        coordinates.set_positions(positions)?;
    }
    Ok(parameterized(assignment, coordinates, 0))
}

fn parameterized(
    assignment: Assignment,
    coordinates: Frame,
    perceived_bonds: usize,
) -> ParameterizedSystem {
    let mut hamiltonian = assignment.hamiltonian;
    let cell = coordinates.cell().copied();
    // A force field says nothing about cutoffs or long-range electrostatics.
    hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::Unknown;
    if cell.is_some() {
        hamiltonian.settings.boundary = BoundaryCondition::Periodic;
    }
    let mut warnings = assignment.report.warnings.clone();
    if perceived_bonds > 0 {
        warnings.push(format!(
            "{perceived_bonds} bond(s) were found from distances and confirmed by residue templates"
        ));
    }
    if !assignment.report.conflicts.is_empty() {
        warnings.push(format!(
            "{} group(s) of atom types match several rules of equal priority; the assignment report lists them",
            assignment.report.conflicts.len()
        ));
    }
    if !assignment.report.missing.is_empty() {
        warnings.push(format!(
            "{} group(s) of atom types have no bonded parameters; the assignment report lists them",
            assignment.report.missing.len()
        ));
    }
    ParameterizedSystem {
        system: LoadedSystem {
            source: SystemFormat::ForceField,
            structure: assignment.structure,
            topology: assignment.topology,
            hamiltonian,
            cell,
            coordinates: Some(coordinates),
            warnings,
        },
        report: assignment.report,
        perceived_bonds,
    }
}

/// Adds the bonds that distances show, when `source` asks for them. Returns how
/// many were added.
pub fn complete_bonds(
    structure: &mut Structure,
    coordinates: &Frame,
    source: BondSource,
) -> MolResult<usize> {
    let perceive = match source {
        BondSource::Auto => lacks_bonds(structure),
        BondSource::Structure => false,
        BondSource::Distances => true,
    };
    if perceive {
        add_perceived_bonds(structure, coordinates)
    } else {
        Ok(0)
    }
}

fn lacks_bonds(structure: &Structure) -> bool {
    let mut bonded = vec![false; structure.atoms.len()];
    for bond in &structure.bonds {
        bonded[bond.first.index()] = true;
        bonded[bond.second.index()] = true;
    }
    let mut sizes = vec![0_usize; structure.residues.len()];
    for residue in structure.atoms.iter().filter_map(|atom| atom.residue) {
        sizes[residue.index()] += 1;
    }
    structure.atoms.iter().any(|atom| {
        atom.element.is_some()
            && !bonded[atom.id.index()]
            && atom
                .residue
                .is_some_and(|residue| sizes[residue.index()] > 1)
    })
}

fn add_perceived_bonds(structure: &mut Structure, frame: &Frame) -> MolResult<usize> {
    let mut known = structure
        .bonds
        .iter()
        .map(|bond| [bond.first.min(bond.second), bond.first.max(bond.second)])
        .collect::<HashSet<_>>();
    let before = known.len();
    for [first, second] in perceive_bonds(structure, frame.positions(), frame.cell())? {
        if known.insert([first.min(second), first.max(second)]) {
            let id = BondId::from_index(structure.bonds.len())
                .ok_or_else(|| MolError::invalid("too many bonds"))?;
            structure.bonds.push(Bond {
                id,
                first,
                second,
                order: BondOrder::Unknown,
            });
        }
    }
    Ok(known.len() - before)
}
