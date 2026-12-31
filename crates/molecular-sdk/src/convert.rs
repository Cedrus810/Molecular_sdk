//! End-to-end molecular system conversion execution.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::path::{Path, PathBuf};

use mol_convert::{
    ConversionPlan, ConversionPlanner, ConversionPolicy, ConversionRequest, SystemFormat,
};
use mol_core::{AtomId, BondOrder, Cell, Frame, MolError, MolResult, Periodicity, Structure};
use mol_io::{
    detect_format, AmberCoordinates, AmberReadOptions, AmberSystem, AmberSystemReader,
    AmberSystemWriter, AmberTopology, AmberTopologyReader, CharmmCrdReader, CharmmReadOptions,
    CharmmSystemReader, GroReader, GroWriter, GromacsDihedralTable, GromacsMdp, GromacsReadOptions,
    GromacsSystem, GromacsSystemWriter, GromacsTopologyReader, OpenMMReadOptions, OpenMMSystem,
    OpenMMSystemReader, OpenMMSystemWriter, ReadStatus, TrajectoryReader, TrajectoryWriter,
};
use mol_model::{
    ryckaert_bellemans_as_periodic, BoundaryCondition, DihedralKind, ForceSwitch, Hamiltonian,
    LongRangeElectrostatics, PeriodicComponent, PotentialSwitch, PotentialTerm, Topology,
};

use mol_ops::{Connectivity, SliceOptions};

use crate::chamber;
use crate::edit::slice_system;
use crate::trajectory::{open_trajectory, structure_metadata, TrajectoryReadOptions};

#[derive(Debug, Clone, Default)]
pub struct SystemLoadOptions {
    pub amber: AmberReadOptions,
    pub openmm: OpenMMReadOptions,
    pub gromacs: GromacsReadOptions,
    pub charmm: CharmmReadOptions,
    pub charmm_parameters: Vec<PathBuf>,
    pub mdp: Option<PathBuf>,
    /// Periodic cell of a CHARMM system. PSF and CRD files hold none; it takes
    /// precedence over a cell in other coordinate files.
    pub cell: Option<Cell>,
    /// GRO file with the reference positions of GROMACS position restraints, the
    /// one that `grompp` takes with `-r`.
    pub restraint_coordinates: Option<PathBuf>,
    /// `table_d<number>.xvg` files of GROMACS function 8 dihedrals, the ones that
    /// `mdrun` takes with `-tableb`.
    pub dihedral_tables: Vec<PathBuf>,
}

#[derive(Debug, Clone)]
pub struct LoadedSystem {
    pub source: SystemFormat,
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub cell: Option<Cell>,
    pub coordinates: Option<Frame>,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OpenMmMethod {
    NoCutoff,
    ReactionField,
    Pme,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GromacsMethod {
    Cutoff,
    ReactionField,
    Pme,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum ConstraintMode {
    #[default]
    None,
    HBonds,
}

#[derive(Debug, Clone, Default)]
pub struct ConversionOptions {
    pub policy: ConversionPolicy,
    pub openmm_method: Option<OpenMmMethod>,
    pub gromacs_method: Option<GromacsMethod>,
    pub cutoff_nm: Option<f64>,
    pub rf_dielectric: Option<f64>,
    pub constraints: ConstraintMode,
    pub coordinates_preserved_separately: bool,
}

#[derive(Debug, Clone, Default)]
pub struct SystemWriteSummary {
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct PreparedConversion {
    pub loaded: LoadedSystem,
    pub plan: ConversionPlan,
    pub warnings: Vec<String>,
    /// Source index of every atom, when atoms had to move so that each molecule
    /// is contiguous. Other files in the source order no longer fit the output.
    pub atom_order: Option<Vec<usize>>,
}

fn system_format(input: &Path) -> MolResult<SystemFormat> {
    SystemFormat::from_path(input).ok_or_else(|| {
        MolError::unsupported(format!(
            "cannot determine molecular system format from {}",
            input.display()
        ))
    })
}

/// Loads a system for conversion, which needs AMBER coordinates and GROMACS
/// run settings.
pub fn load_system(
    input: &Path,
    coordinates: Option<&Path>,
    options: &SystemLoadOptions,
) -> MolResult<LoadedSystem> {
    match system_format(input)? {
        SystemFormat::AmberPrmtopInpcrd if coordinates.is_none() => Err(MolError::invalid(
            "AMBER conversion requires --coordinates <inpcrd>",
        )),
        SystemFormat::GromacsTopology if options.mdp.is_none() => Err(MolError::invalid(
            "GROMACS conversion requires --mdp <file>",
        )),
        _ => load_parameters(input, coordinates, options),
    }
}

/// Loads topology and parameters without requiring AMBER coordinates or GROMACS
/// run settings. Settings that no input file states stay unknown.
pub fn load_parameters(
    input: &Path,
    coordinates: Option<&Path>,
    options: &SystemLoadOptions,
) -> MolResult<LoadedSystem> {
    let source = system_format(input)?;
    if options.cell.is_some() && source != SystemFormat::CharmmPsf {
        return Err(MolError::invalid(
            "a separate cell is only for CHARMM PSF input; other formats state their own",
        ));
    }
    match source {
        SystemFormat::AmberPrmtopInpcrd => {
            let Some(coordinates) = coordinates else {
                let topology = AmberTopologyReader::read_path(input, options.amber.clone())?;
                return Ok(LoadedSystem {
                    source,
                    structure: topology.structure,
                    topology: topology.topology,
                    hamiltonian: topology.hamiltonian,
                    cell: topology.cell,
                    coordinates: None,
                    warnings: topology.warnings,
                });
            };
            let system = AmberSystemReader::read_paths(input, coordinates, options.amber.clone())?;
            let warnings = system.topology.warnings.clone();
            Ok(LoadedSystem {
                source,
                structure: system.topology.structure,
                topology: system.topology.topology,
                hamiltonian: system.topology.hamiltonian,
                cell: system.topology.cell,
                coordinates: Some(system.coordinates.frame),
                warnings,
            })
        }
        SystemFormat::OpenMmSystemXml => {
            let system = OpenMMSystemReader::read_path(input, options.openmm.clone())?;
            let coordinates = coordinates
                .map(|path| read_gro_frame(path, None))
                .transpose()?
                .flatten();
            if coordinates
                .as_ref()
                .is_some_and(|frame| frame.particle_count() != system.structure.atoms.len())
            {
                return Err(MolError::invalid(
                    "OpenMM coordinate and System particle counts disagree",
                ));
            }
            let warnings = system.warnings;
            Ok(LoadedSystem {
                source,
                structure: system.structure,
                topology: system.topology,
                hamiltonian: system.hamiltonian,
                cell: system.cell,
                coordinates,
                warnings,
            })
        }
        SystemFormat::GromacsTopology => {
            let mdp = options
                .mdp
                .as_ref()
                .map(GromacsMdp::read_path)
                .transpose()?;
            let mut read_options = options.gromacs.clone();
            if let Some(mdp) = &mdp {
                read_options.defines.extend(mdp.defines()?);
            }
            let mut topology = GromacsTopologyReader::read_path(input, read_options)?;
            if let Some(mdp) = &mdp {
                topology.apply_mdp(mdp)?;
            }
            if !topology.position_restraints.is_empty() {
                let path = options.restraint_coordinates.as_ref().ok_or_else(|| {
                    MolError::invalid(format!(
                        "{} position restraint(s) need the coordinates that grompp takes with -r; give them with --restraint-coordinates",
                        topology.position_restraints.len()
                    ))
                })?;
                let reference = read_gro_frame(path, Some(topology.structure.atoms.len()))?
                    .ok_or_else(|| {
                        MolError::invalid(format!("{} holds no frame", path.display()))
                    })?;
                topology.apply_position_restraints(reference.positions())?;
            }
            if !topology.tabulated_dihedrals.is_empty() {
                if options.dihedral_tables.is_empty() {
                    return Err(MolError::invalid(format!(
                        "{} tabulated dihedral(s) need the tables that mdrun takes with -tableb; give them with --table",
                        topology.tabulated_dihedrals.len()
                    )));
                }
                let mut tables = BTreeMap::new();
                for path in &options.dihedral_tables {
                    let read = GromacsDihedralTable::read_path(path)?;
                    topology.warnings.extend(read.warnings);
                    if tables.insert(read.number, read.table).is_some() {
                        return Err(MolError::invalid(format!(
                            "dihedral table {} was given twice",
                            read.number
                        )));
                    }
                }
                topology.apply_dihedral_tables(&tables)?;
            }
            let coordinates = coordinates
                .map(|path| read_gro_frame(path, Some(topology.structure.atoms.len())))
                .transpose()?
                .flatten();
            let warnings = topology.warnings.clone();
            let cell = coordinates.as_ref().and_then(Frame::cell).copied();
            Ok(LoadedSystem {
                source,
                structure: topology.structure,
                topology: topology.topology,
                hamiltonian: topology.hamiltonian,
                cell,
                coordinates,
                warnings,
            })
        }
        SystemFormat::CharmmPsf => {
            let coordinates = coordinates.ok_or_else(|| {
                MolError::invalid("CHARMM PSF loading requires --coordinates <crd, pdb, or gro>")
            })?;
            let (mut frame, names) =
                read_charmm_coordinates(coordinates, options.charmm.max_input_bytes)?;
            if options.cell.is_some() {
                frame.set_cell(options.cell)?;
            }
            let system = CharmmSystemReader::read_with_coordinates(
                input,
                frame,
                &options.charmm_parameters,
                options.charmm.clone(),
            )?;
            let mut warnings = system.warnings;
            let differing = names
                .iter()
                .zip(&system.structure.atoms)
                .filter(|(name, atom)| **name != atom.name)
                .count();
            if differing > 0 {
                warnings.push(format!(
                    "{differing} atom name(s) in {} differ from the PSF; the atoms must be in the same order",
                    coordinates.display()
                ));
            }
            Ok(LoadedSystem {
                source,
                structure: system.structure,
                topology: system.topology,
                hamiltonian: system.hamiltonian,
                cell: system.coordinates.cell().copied(),
                coordinates: Some(system.coordinates),
                warnings,
            })
        }
        SystemFormat::ForceField => Err(MolError::unsupported(
            "a force field is not a system; use parameterize",
        )),
    }
}

/// Name of a source that holds no run settings, for messages.
fn settings_owner(source: SystemFormat) -> &'static str {
    match source {
        SystemFormat::CharmmPsf => "CHARMM PSF",
        SystemFormat::ForceField => "a force field",
        _ => "AMBER prmtop",
    }
}

/// Reads CRD files, and by extension any other format that holds coordinates.
/// Names are empty when the file has none to compare.
fn read_charmm_coordinates(path: &Path, max_bytes: usize) -> MolResult<(Frame, Vec<String>)> {
    let extension = path.extension().and_then(|value| value.to_str());
    let Ok(format) = detect_format(extension, &[]) else {
        return Ok((
            CharmmCrdReader::read_path(path, None, max_bytes)?,
            Vec::new(),
        ));
    };
    let mut reader = open_trajectory(path, format, &TrajectoryReadOptions::default())?;
    let mut frame = Frame::empty();
    if reader.read_into(&mut frame)? != ReadStatus::Ready {
        return Err(MolError::invalid(format!(
            "{} holds no complete frame",
            path.display()
        )));
    }
    let names = reader
        .structure_metadata()
        .map_or_else(Vec::new, |metadata| {
            metadata
                .particles
                .iter()
                .map(|particle| particle.name.clone())
                .collect()
        });
    Ok((frame, names))
}

fn read_gro_frame(path: &Path, expected: Option<usize>) -> MolResult<Option<Frame>> {
    let file = File::open(path)
        .map_err(|error| MolError::io(format!("cannot read {}: {error}", path.display())))?;
    let mut reader = GroReader::new(BufReader::new(file));
    let mut frame = Frame::empty();
    match reader.read_into(&mut frame)? {
        ReadStatus::Ready => {
            if expected.is_some_and(|expected| frame.particle_count() != expected) {
                return Err(MolError::invalid(
                    "coordinate and topology particle counts disagree",
                ));
            }
            Ok(Some(frame))
        }
        ReadStatus::End => Ok(None),
        ReadStatus::Truncated => Err(MolError::invalid("coordinate file is truncated")),
    }
}

/// The atoms molecule by molecule and residue by residue, or `None` when they are
/// in such an order.
fn molecule_order(loaded: &LoadedSystem) -> MolResult<Option<Vec<AtomId>>> {
    let mut molecules = Connectivity::from_system(&loaded.structure, &loaded.topology)?.molecules();
    for molecule in &mut molecules {
        let mut starts = HashMap::new();
        for atom in &*molecule {
            let residue = loaded.structure.atoms[atom.index()].residue;
            starts.entry(residue).or_insert(*atom);
        }
        molecule.sort_by_key(|atom| starts[&loaded.structure.atoms[atom.index()].residue]);
    }
    let order = molecules.into_iter().flatten().collect::<Vec<_>>();
    let sorted = order.is_sorted();
    Ok((!sorted).then_some(order))
}

pub fn prepare_conversion(
    mut loaded: LoadedSystem,
    target: SystemFormat,
    options: &ConversionOptions,
) -> MolResult<PreparedConversion> {
    let mut warnings = Vec::new();
    let needs_whole_molecules = match target {
        SystemFormat::GromacsTopology => true,
        SystemFormat::AmberPrmtopInpcrd => loaded.cell.is_some(),
        _ => false,
    };
    let atom_order = if needs_whole_molecules {
        molecule_order(&loaded)?
    } else {
        None
    };
    if let Some(order) = &atom_order {
        loaded = slice_system(&loaded, order, SliceOptions::default())?.0;
        let moved = order
            .iter()
            .enumerate()
            .filter(|(new, old)| *new != old.index())
            .count();
        warnings.push(format!(
            "{moved} atom(s) changed position because {} needs the atoms of each molecule together; trajectories in the old order no longer fit",
            target.as_str()
        ));
    }
    let atom_order = atom_order.map(|order| order.into_iter().map(AtomId::index).collect());
    if loaded.source == SystemFormat::AmberPrmtopInpcrd
        && options.constraints == ConstraintMode::None
        && loaded.structure.atoms.iter().any(is_hydrogen)
    {
        warnings.push(
            "AMBER prmtop does not record constraints; no --constraints mode was selected, so hydrogen bonds remain flexible"
                .to_owned(),
        );
    }
    if options.constraints == ConstraintMode::HBonds {
        let count = apply_h_bond_constraints(&mut loaded)?
            + if loaded.source == SystemFormat::ForceField {
                make_water_rigid(&mut loaded)?
            } else {
                0
            };
        warnings.push(format!(
            "converted {count} hydrogen-containing bond(s) into explicit constraints"
        ));
    }
    if matches!(
        loaded.source,
        SystemFormat::AmberPrmtopInpcrd | SystemFormat::CharmmPsf | SystemFormat::ForceField
    ) && target == SystemFormat::OpenMmSystemXml
    {
        let method = match options.openmm_method {
            Some(method) => method,
            None if loaded.cell.is_none() => OpenMmMethod::NoCutoff,
            None => {
                return Err(MolError::invalid(
                    "periodic AMBER conversion requires --openmm-method pme or reaction-field",
                ))
            }
        };
        warnings.push(format!(
            "{} does not store run settings; using OpenMM {}",
            settings_owner(loaded.source),
            match method {
                OpenMmMethod::NoCutoff => "NoCutoff",
                OpenMmMethod::ReactionField => "ReactionField",
                OpenMmMethod::Pme => "PME",
            }
        ));
        loaded.hamiltonian.settings.force_switch = ForceSwitch::None;
        loaded.hamiltonian.settings.lj_potential_switch = PotentialSwitch::None;
        loaded.hamiltonian.settings.coulomb_potential_switch = PotentialSwitch::None;
        loaded.hamiltonian.settings.switch_distance = None;
        match method {
            OpenMmMethod::NoCutoff => {
                if loaded.cell.is_some() {
                    return Err(MolError::invalid(
                        "OpenMM NoCutoff conversion requires a non-periodic AMBER system",
                    ));
                }
                loaded.hamiltonian.settings.boundary = BoundaryCondition::NonPeriodic;
                loaded.hamiltonian.settings.long_range_electrostatics =
                    LongRangeElectrostatics::None;
                loaded.hamiltonian.settings.cutoff = None;
                loaded.hamiltonian.settings.dielectric_constant = None;
                loaded
                    .hamiltonian
                    .settings
                    .reaction_field_dielectric_constant = None;
            }
            OpenMmMethod::ReactionField => {
                let cutoff = options
                    .cutoff_nm
                    .filter(|value| value.is_finite() && *value > 0.0)
                    .ok_or_else(|| {
                        MolError::invalid("reaction-field conversion requires --cutoff-nm")
                    })?;
                loaded.hamiltonian.settings.boundary = if loaded.cell.is_some() {
                    BoundaryCondition::Periodic
                } else {
                    BoundaryCondition::NonPeriodic
                };
                loaded.hamiltonian.settings.long_range_electrostatics =
                    LongRangeElectrostatics::ReactionField;
                loaded.hamiltonian.settings.cutoff = Some(mol_core::Length::new(cutoff));
                loaded.hamiltonian.settings.dielectric_constant = Some(1.0);
                let rf_dielectric = options.rf_dielectric.unwrap_or(78.3);
                if !rf_dielectric.is_finite() || rf_dielectric <= 0.0 {
                    return Err(MolError::invalid(
                        "reaction-field conversion requires a positive finite rfDielectric",
                    ));
                }
                loaded
                    .hamiltonian
                    .settings
                    .reaction_field_dielectric_constant = Some(rf_dielectric);
            }
            OpenMmMethod::Pme => {
                if loaded.cell.is_none() {
                    return Err(MolError::invalid("PME conversion requires a periodic cell"));
                }
                let cutoff = options
                    .cutoff_nm
                    .filter(|value| value.is_finite() && *value > 0.0)
                    .ok_or_else(|| MolError::invalid("PME conversion requires --cutoff-nm"))?;
                loaded.hamiltonian.settings.boundary = BoundaryCondition::Periodic;
                loaded.hamiltonian.settings.long_range_electrostatics =
                    LongRangeElectrostatics::Pme;
                loaded.hamiltonian.settings.cutoff = Some(mol_core::Length::new(cutoff));
                loaded.hamiltonian.settings.dielectric_constant = None;
                loaded
                    .hamiltonian
                    .settings
                    .reaction_field_dielectric_constant = None;
            }
        }
    }
    if matches!(
        loaded.source,
        SystemFormat::AmberPrmtopInpcrd | SystemFormat::CharmmPsf | SystemFormat::ForceField
    ) && target == SystemFormat::GromacsTopology
    {
        let method = options.gromacs_method.ok_or_else(|| {
            MolError::invalid(
                "AMBER to GROMACS conversion requires --gromacs-method cutoff, reaction-field, or pme",
            )
        })?;
        warnings.push(format!(
            "{} does not store run settings; using GROMACS {:?}",
            settings_owner(loaded.source),
            method
        ));
        loaded.hamiltonian.settings.force_switch = ForceSwitch::None;
        loaded.hamiltonian.settings.lj_potential_switch = PotentialSwitch::None;
        loaded.hamiltonian.settings.coulomb_potential_switch = PotentialSwitch::None;
        loaded.hamiltonian.settings.switch_distance = None;
        let cutoff = options
            .cutoff_nm
            .filter(|value| value.is_finite() && *value > 0.0)
            .ok_or_else(|| MolError::invalid("GROMACS conversion requires --cutoff-nm"))?;
        loaded.hamiltonian.settings.cutoff = Some(mol_core::Length::new(cutoff));
        match method {
            GromacsMethod::Cutoff => {
                loaded.hamiltonian.settings.boundary = if loaded.cell.is_some() {
                    BoundaryCondition::Periodic
                } else {
                    BoundaryCondition::NonPeriodic
                };
                loaded.hamiltonian.settings.long_range_electrostatics =
                    LongRangeElectrostatics::Cutoff;
                loaded.hamiltonian.settings.dielectric_constant = Some(1.0);
                loaded
                    .hamiltonian
                    .settings
                    .reaction_field_dielectric_constant = None;
            }
            GromacsMethod::ReactionField => {
                loaded.hamiltonian.settings.boundary = if loaded.cell.is_some() {
                    BoundaryCondition::Periodic
                } else {
                    BoundaryCondition::NonPeriodic
                };
                loaded.hamiltonian.settings.long_range_electrostatics =
                    LongRangeElectrostatics::ReactionField;
                loaded.hamiltonian.settings.dielectric_constant = Some(1.0);
                let rf_dielectric = options.rf_dielectric.unwrap_or(78.3);
                if !rf_dielectric.is_finite() || rf_dielectric <= 0.0 {
                    return Err(MolError::invalid(
                        "reaction-field conversion requires a positive finite rfDielectric",
                    ));
                }
                loaded
                    .hamiltonian
                    .settings
                    .reaction_field_dielectric_constant = Some(rf_dielectric);
            }
            GromacsMethod::Pme => {
                if loaded.cell.is_none() {
                    return Err(MolError::invalid("PME conversion requires a periodic cell"));
                }
                loaded.hamiltonian.settings.boundary = BoundaryCondition::Periodic;
                loaded.hamiltonian.settings.long_range_electrostatics =
                    LongRangeElectrostatics::Pme;
                loaded.hamiltonian.settings.dielectric_constant = Some(1.0);
                loaded
                    .hamiltonian
                    .settings
                    .reaction_field_dielectric_constant = None;
            }
        }
    }
    if target != SystemFormat::OpenMmSystemXml {
        // Only OpenMM has sites in local axes. In rigid molecules plain weights place
        // them identically.
        loaded.topology.simplify_rigid_virtual_sites();
    }
    let request = ConversionRequest {
        source: loaded.source,
        target,
        structure: loaded.structure.clone(),
        topology: loaded.topology.clone(),
        hamiltonian: loaded.hamiltonian.clone(),
        cell: loaded.cell,
        coordinates: loaded.coordinates.clone(),
        coordinates_preserved_separately: options.coordinates_preserved_separately,
        policy: options.policy.clone(),
    };
    let plan = ConversionPlanner::plan(&request)?;
    Ok(PreparedConversion {
        loaded,
        plan,
        warnings,
        atom_order,
    })
}

/// Files that a conversion writes.
#[derive(Debug, Clone, Copy)]
pub struct SystemOutputPaths<'a> {
    pub system: &'a Path,
    pub coordinates: Option<&'a Path>,
    pub mdp: Option<&'a Path>,
    /// Reference positions of position restraints, for `grompp -r`.
    pub restraint_coordinates: Option<&'a Path>,
    /// One file for every table of `Hamiltonian::torsion_tables`, in order; see
    /// [`dihedral_table_paths`].
    pub dihedral_tables: &'a [PathBuf],
}

/// Names that `mdrun -tableb` recognizes: `<prefix>_d0.xvg`, `<prefix>_d1.xvg`, ...
pub fn dihedral_table_paths(prefix: &Path, hamiltonian: &Hamiltonian) -> Vec<PathBuf> {
    (0..hamiltonian.torsion_tables.len())
        .map(|number| {
            let mut name = prefix.as_os_str().to_owned();
            name.push(format!("_d{number}.xvg"));
            PathBuf::from(name)
        })
        .collect()
}

/// Writes a system without position restraints and tabulated dihedrals. See [`write_prepared_files`].
pub fn write_prepared_system(
    prepared: &PreparedConversion,
    output: &Path,
    output_coordinates: Option<&Path>,
    output_mdp: Option<&Path>,
) -> MolResult<SystemWriteSummary> {
    write_prepared_files(
        prepared,
        &SystemOutputPaths {
            system: output,
            coordinates: output_coordinates,
            mdp: output_mdp,
            restraint_coordinates: None,
            dihedral_tables: &[],
        },
    )
}

pub fn write_prepared_files(
    prepared: &PreparedConversion,
    paths: &SystemOutputPaths<'_>,
) -> MolResult<SystemWriteSummary> {
    let SystemOutputPaths {
        system: output,
        coordinates: output_coordinates,
        mdp: output_mdp,
        restraint_coordinates: output_restraints,
        dihedral_tables: output_tables,
    } = *paths;
    if !prepared.plan.execution_ready {
        return Err(MolError::unsupported(format!(
            "conversion plan is blocked: {}",
            prepared
                .plan
                .blockers
                .iter()
                .map(|issue| issue.message.as_str())
                .collect::<Vec<_>>()
                .join("; ")
        )));
    }
    if output_restraints.is_some()
        && (prepared.plan.target != SystemFormat::GromacsTopology
            || prepared.plan.summary.position_restraint_terms == 0)
    {
        return Err(MolError::invalid(
            "--output-restraint-coordinates is only valid for GROMACS output with position restraints",
        ));
    }
    if !output_tables.is_empty() && prepared.plan.target != SystemFormat::GromacsTopology {
        return Err(MolError::invalid(
            "--output-tables is only valid for GROMACS output",
        ));
    }
    match prepared.plan.target {
        SystemFormat::OpenMmSystemXml => {
            if output_mdp.is_some() {
                return Err(MolError::invalid(
                    "--output-mdp is only valid for GROMACS output",
                ));
            }
            let mut hamiltonian = prepared.loaded.hamiltonian.clone();
            if hamiltonian.settings.long_range_electrostatics
                != LongRangeElectrostatics::ReactionField
                && hamiltonian.settings.dielectric_constant == Some(1.0)
            {
                hamiltonian.settings.dielectric_constant = None;
            }
            let system = OpenMMSystem {
                structure: prepared.loaded.structure.clone(),
                topology: prepared.loaded.topology.clone(),
                hamiltonian,
                cell: prepared.loaded.cell,
                warnings: prepared.loaded.warnings.clone(),
                force_types: Vec::new(),
            };
            OpenMMSystemWriter::write_path(output, &system)?;
            if let Some(path) = output_coordinates {
                let mut frame = prepared
                    .loaded
                    .coordinates
                    .as_ref()
                    .ok_or_else(|| {
                        MolError::invalid("no coordinates are available for --output-coordinates")
                    })?
                    .clone();
                if !prepared.loaded.topology.virtual_sites.is_empty() {
                    let mut positions = frame.positions().to_vec();
                    prepared
                        .loaded
                        .topology
                        .reconstruct_virtual_sites(&mut positions)?;
                    frame.set_positions(positions)?;
                }
                if frame.cell().is_none() {
                    frame.set_cell(Some(Cell::orthogonal(
                        [2.0; 3],
                        [Periodicity::NonPeriodic; 3],
                    )?))?;
                }
                write_gro(path, &frame, &prepared.loaded.structure)?;
            }
            Ok(SystemWriteSummary::default())
        }
        SystemFormat::GromacsTopology => {
            let gro = output_coordinates
                .ok_or_else(|| MolError::invalid("GROMACS output requires --output-coordinates"))?;
            let mdp = output_mdp
                .ok_or_else(|| MolError::invalid("GROMACS output requires --output-mdp"))?;
            let reference = restraint_reference(&prepared.loaded)?;
            if reference.is_some() && output_restraints.is_none() {
                return Err(MolError::invalid(
                    "GROMACS output of position restraints requires --output-restraint-coordinates",
                ));
            }
            let tables = &prepared.loaded.hamiltonian.torsion_tables;
            if output_tables.len() != tables.len() {
                return Err(MolError::invalid(format!(
                    "GROMACS output of {} dihedral table(s) requires --output-tables",
                    tables.len()
                )));
            }
            let system = GromacsSystem {
                structure: prepared.loaded.structure.clone(),
                topology: prepared.loaded.topology.clone(),
                hamiltonian: prepared.loaded.hamiltonian.clone(),
                cell: prepared.loaded.cell,
                coordinates: prepared.loaded.coordinates.clone(),
                system_name: Some("Molecular SDK conversion".to_owned()),
            };
            let mut warnings =
                GromacsSystemWriter::write_paths(output, gro, mdp, &system)?.warnings;
            for (path, table) in output_tables.iter().zip(tables) {
                GromacsDihedralTable::write_path(path, table)?;
            }
            if !tables.is_empty() {
                warnings.push(
                    "the topology uses dihedral tables; give the table files to mdrun with -tableb"
                        .to_owned(),
                );
            }
            if let (Some(reference), Some(path)) = (reference, output_restraints) {
                write_gro(path, &reference, &prepared.loaded.structure)?;
                warnings.push(
                    "position restraints are always on in the written topology; give grompp the restraint coordinates with -r"
                        .to_owned(),
                );
            }
            Ok(SystemWriteSummary { warnings })
        }
        SystemFormat::AmberPrmtopInpcrd => {
            if output_mdp.is_some() {
                return Err(MolError::invalid(
                    "--output-mdp is only valid for GROMACS output",
                ));
            }
            let coordinates = output_coordinates.ok_or_else(|| {
                MolError::invalid("AMBER output requires --output-coordinates <inpcrd>")
            })?;
            let mut frame = prepared.loaded.coordinates.clone().ok_or_else(|| {
                MolError::invalid("no coordinates are available for --output-coordinates")
            })?;
            let cell =
                if prepared.loaded.hamiltonian.settings.boundary == BoundaryCondition::Periodic {
                    prepared.loaded.cell.or_else(|| frame.cell().copied())
                } else {
                    None
                };
            if frame.cell().copied() != cell {
                frame.set_cell(cell)?;
            }
            let mut structure = prepared.loaded.structure.clone();
            if structure.chains.is_empty() {
                let chain = structure.add_chain("C1", Some("amber-0-C1".to_owned()))?;
                for residue in &mut structure.residues {
                    if residue.chain.is_none() {
                        residue.chain = Some(chain);
                    }
                }
                for atom in &mut structure.atoms {
                    if atom.chain.is_none() {
                        atom.chain = Some(chain);
                    }
                }
            }
            if structure.residues.is_empty() {
                let chain = structure
                    .chains
                    .first()
                    .map(|chain| chain.id)
                    .ok_or_else(|| MolError::invalid("AMBER output requires at least one chain"))?;
                let residue = structure.add_residue("MOL", Some(1), Some(chain))?;
                for atom in &mut structure.atoms {
                    atom.residue = Some(residue);
                    atom.chain = Some(chain);
                }
            }
            for (index, chain) in structure.chains.iter_mut().enumerate() {
                chain.name = format!("C{}", index + 1);
                chain.source_id = Some(format!("amber-{index}-C{}", index + 1));
            }
            for (index, atom) in structure.atoms.iter_mut().enumerate() {
                if atom.name.is_empty() || !atom.name.is_ascii() || atom.name.len() > 4 {
                    atom.name = format!("{:04X}", (index + 1) % 0x1_0000);
                }
                atom.source_number = Some(
                    u32::try_from(index + 1)
                        .map_err(|_| MolError::invalid("AMBER atom count exceeds u32"))?,
                );
                if atom.mass.is_some_and(|mass| mass.as_da() == 0.0) {
                    atom.element = None;
                }
            }
            // The plan is ready only when losing formal charges and bond orders
            // was approved.
            for atom in &mut structure.atoms {
                atom.formal_charge = None;
            }
            for bond in &mut structure.bonds {
                bond.order = BondOrder::Single;
            }
            let mut hamiltonian = prepared.loaded.hamiltonian.clone();
            let mut topology = prepared.loaded.topology.clone();
            hamiltonian.terms = hamiltonian
                .terms
                .into_iter()
                .flat_map(amber_terms)
                .collect();
            let charmm = chamber::is_charmm(&hamiltonian);
            if charmm {
                chamber::prepare_exceptions(&mut topology, &mut hamiltonian)?;
            }
            let pairwise = hamiltonian.pairwise.clone().ok_or_else(|| {
                MolError::invalid("AMBER output requires pairwise nonbonded parameters")
            })?;
            for exception in &mut topology.exceptions {
                let first = exception.first.index();
                let second = exception.second.index();
                if exception.charge_product_e2.is_none() {
                    exception.charge_product_e2 = Some(
                        pairwise.charges_e[first]
                            * pairwise.charges_e[second]
                            * exception.charge_scale,
                    );
                }
                if let Some(charge_product) = exception.charge_product_e2 {
                    let base = pairwise.charges_e[first] * pairwise.charges_e[second];
                    exception.charge_scale = if base != 0.0 {
                        charge_product / base
                    } else if charge_product == 0.0 {
                        1.0
                    } else {
                        return Err(MolError::unsupported(
                            "AMBER cannot represent a nonzero 1-4 charge product for uncharged atoms",
                        ));
                    };
                }
                if charmm {
                    continue;
                }
                if exception.lj_sigma.is_none() {
                    let mixed = pairwise
                        .lj_parameters(pairwise.type_indexes[first], pairwise.type_indexes[second])
                        .filter(|mixed| mixed.epsilon_kj_per_mol != 0.0);
                    exception.lj_sigma = mixed.map(|mixed| mixed.sigma);
                    exception.lj_epsilon_kj_per_mol =
                        mixed.map(|mixed| mixed.epsilon_kj_per_mol * exception.lj_scale);
                }
                if let (Some(sigma), Some(epsilon)) =
                    (exception.lj_sigma, exception.lj_epsilon_kj_per_mol)
                {
                    let mixed = pairwise
                        .lj_parameters(pairwise.type_indexes[first], pairwise.type_indexes[second])
                        .ok_or_else(|| {
                            MolError::invalid("AMBER exception LJ type is out of bounds")
                        })?;
                    if epsilon != 0.0
                        && (sigma.as_nm() - mixed.sigma.as_nm()).abs()
                            > 1.0e-9 * mixed.sigma.as_nm().max(1.0)
                    {
                        return Err(MolError::unsupported(format!(
                            "AMBER cannot preserve a 1-4 Lennard-Jones sigma override for atoms {first}-{second}: {} vs {}",
                            sigma.as_nm(),
                            mixed.sigma.as_nm()
                        )));
                    }
                    if epsilon != 0.0 {
                        exception.lj_sigma = Some(mixed.sigma);
                        for term in &mut hamiltonian.terms {
                            if let mol_model::PotentialTerm::NonbondedLj126 {
                                atoms,
                                sigma: term_sigma,
                                ..
                            } = term
                            {
                                let first_atom = atoms[0].index();
                                let second_atom = atoms[1].index();
                                if (first_atom == first && second_atom == second)
                                    || (first_atom == second && second_atom == first)
                                {
                                    *term_sigma = mixed.sigma;
                                }
                            }
                        }
                    }
                    exception.lj_scale = if mixed.epsilon_kj_per_mol != 0.0 {
                        epsilon / mixed.epsilon_kj_per_mol
                    } else if epsilon == 0.0 {
                        1.0
                    } else {
                        return Err(MolError::unsupported(
                            "AMBER cannot represent a 1-4 Lennard-Jones epsilon for a zero-epsilon type pair",
                        ));
                    };
                }
            }
            if let Some(first) = topology.exceptions.first() {
                let uniform = topology.exceptions.iter().all(|exception| {
                    (exception.charge_scale - first.charge_scale).abs() <= 1.0e-12
                        && (exception.lj_scale - first.lj_scale).abs() <= 1.0e-12
                });
                let (charge_scale, lj_scale) = if uniform {
                    (first.charge_scale, first.lj_scale)
                } else {
                    (1.0 / 1.2, 0.5)
                };
                hamiltonian.nonbonded.charge_scale_14 = charge_scale;
                hamiltonian.nonbonded.lj_scale_14 = lj_scale;
            } else {
                hamiltonian.nonbonded.charge_scale_14 = 1.0 / 1.2;
                hamiltonian.nonbonded.lj_scale_14 = 0.5;
            }
            hamiltonian.settings.boundary = if cell.is_some() {
                BoundaryCondition::Periodic
            } else {
                BoundaryCondition::NonPeriodic
            };
            hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::Unknown;
            hamiltonian.settings.cutoff = None;
            hamiltonian.settings.pme = None;
            hamiltonian.settings.force_switch = ForceSwitch::None;
            hamiltonian.settings.lj_potential_switch = PotentialSwitch::None;
            hamiltonian.settings.coulomb_potential_switch = PotentialSwitch::None;
            hamiltonian.settings.switch_distance = None;
            hamiltonian.settings.dielectric_constant = None;
            hamiltonian.settings.reaction_field_dielectric_constant = None;
            let system = AmberSystem {
                topology: AmberTopology {
                    structure,
                    topology,
                    hamiltonian,
                    cell,
                    charges_e: pairwise.charges_e.clone(),
                    atom_types: pairwise
                        .type_indexes
                        .iter()
                        .map(|index| format!("T{}", index + 1))
                        .collect(),
                    nonbonded_type_indexes: pairwise.type_indexes.clone(),
                    warnings: Vec::new(),
                    source_files: Vec::new(),
                },
                coordinates: AmberCoordinates {
                    frame,
                    title: "Molecular SDK conversion".to_owned(),
                },
            };
            let summary =
                AmberSystemWriter::write_paths_with_summary(output, coordinates, &system)?;
            let mut warnings = summary.warnings;
            warnings.extend([
                    "AMBER prmtop does not store run settings; supply a separate run-control file"
                        .to_owned(),
                    "AMBER and SDK Coulomb constants differ by about 3.5e-5; converted electrostatic energies retain that difference"
                        .to_owned(),
            ]);
            Ok(SystemWriteSummary { warnings })
        }
        SystemFormat::CharmmPsf => Err(MolError::unsupported(
            "CHARMM PSF output is not implemented",
        )),
        SystemFormat::ForceField => Err(MolError::unsupported(
            "a parameterized system needs an engine file format as its target",
        )),
    }
}

/// Terms that a prmtop can hold in place of `term`. The plan has reported
/// restraints as an approved loss and constant energy shifts as a warning.
fn amber_terms(term: PotentialTerm) -> Vec<PotentialTerm> {
    match term {
        PotentialTerm::PositionRestraint { .. } | PotentialTerm::FlatBottomRestraint { .. } => {
            Vec::new()
        }
        PotentialTerm::DihedralRyckaertBellemans {
            atoms,
            coefficients_kj_per_mol,
            source,
        } => {
            let (mut components, _) = ryckaert_bellemans_as_periodic(&coefficients_kj_per_mol);
            if components.is_empty() {
                // AMBER finds 1-4 pairs through dihedrals, so it stays with k = 0.
                components.push(PeriodicComponent {
                    periodicity: 1,
                    phase_rad: 0.0,
                    force_constant_kj_per_mol: 0.0,
                });
            }
            components
                .into_iter()
                .map(|component| PotentialTerm::DihedralPeriodic {
                    atoms,
                    kind: DihedralKind::Proper,
                    force_constant_kj_per_mol: component.force_constant_kj_per_mol,
                    periodicity: component.periodicity,
                    phase: mol_core::Angle::new(component.phase_rad),
                    source: source.clone(),
                })
                .collect()
        }
        other => vec![other],
    }
}

/// The coordinates with every restrained atom at its reference position.
fn restraint_reference(loaded: &LoadedSystem) -> MolResult<Option<Frame>> {
    let mut references = loaded
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::PositionRestraint {
                atoms: [atom],
                reference_nm,
                ..
            }
            | PotentialTerm::FlatBottomRestraint {
                atoms: [atom],
                reference_nm,
                ..
            } => Some((atom.index(), *reference_nm)),
            _ => None,
        })
        .peekable();
    if references.peek().is_none() {
        return Ok(None);
    }
    let mut frame = loaded
        .coordinates
        .clone()
        .ok_or_else(|| MolError::invalid("position restraints need coordinates to be written"))?;
    let mut positions = frame.positions().to_vec();
    let mut placed = HashMap::new();
    for (atom, reference) in references {
        if placed
            .insert(atom, reference)
            .is_some_and(|other| other != reference)
        {
            return Err(MolError::unsupported(format!(
                "GROMACS cannot restrain atom {atom} to two positions"
            )));
        }
        positions[3 * atom..3 * atom + 3].copy_from_slice(&reference);
    }
    frame.set_positions(positions)?;
    if frame.cell().is_none() {
        frame.set_cell(loaded.cell)?;
    }
    Ok(Some(frame))
}

fn write_gro(path: &Path, frame: &Frame, structure: &Structure) -> MolResult<()> {
    let file = File::create(path)
        .map_err(|error| MolError::io(format!("cannot write {}: {error}", path.display())))?;
    let mut writer = GroWriter::new(BufWriter::new(file));
    let metadata = structure_metadata(structure);
    writer.write_frame_with_structure_metadata(
        frame,
        Some(&metadata),
        Some("Molecular SDK conversion"),
    )?;
    writer.finish()?;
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

fn apply_h_bond_constraints(loaded: &mut LoadedSystem) -> MolResult<usize> {
    let mut bond_terms = HashMap::new();
    for term in &loaded.hamiltonian.terms {
        if let mol_model::PotentialTerm::BondHarmonic {
            atoms, equilibrium, ..
        } = term
        {
            let key = pair_key(atoms[0].index(), atoms[1].index());
            if bond_terms.insert(key, *equilibrium).is_some() {
                return Err(MolError::invalid("duplicate harmonic bond term"));
            }
        }
    }
    let mut selected = Vec::new();
    for bond in &loaded.topology.bonds {
        let first = bond.atoms[0].index();
        let second = bond.atoms[1].index();
        if !is_hydrogen(&loaded.structure.atoms[first])
            && !is_hydrogen(&loaded.structure.atoms[second])
        {
            continue;
        }
        let key = pair_key(first, second);
        let distance = if let Some(distance) = bond_terms.get(&key) {
            *distance
        } else if let Some(constraint) = loaded.topology.constraints.iter().find(|constraint| {
            pair_key(constraint.atoms[0].index(), constraint.atoms[1].index()) == key
        }) {
            constraint.distance
        } else {
            return Err(MolError::invalid(format!(
                "hydrogen bond {first}-{second} has neither a harmonic term nor an explicit constraint"
            )));
        };
        selected.push((key, bond.atoms[0], bond.atoms[1], distance));
    }
    let selected_keys = selected
        .iter()
        .map(|(key, ..)| *key)
        .collect::<HashSet<_>>();
    loaded.hamiltonian.terms.retain(|term| match term {
        mol_model::PotentialTerm::BondHarmonic { atoms, .. } => {
            !selected_keys.contains(&pair_key(atoms[0].index(), atoms[1].index()))
        }
        _ => true,
    });
    let mut added = 0;
    for (key, first, second, distance) in selected {
        if let Some(existing) = loaded.topology.constraints.iter().find(|constraint| {
            pair_key(constraint.atoms[0].index(), constraint.atoms[1].index()) == key
        }) {
            if (existing.distance.as_nm() - distance.as_nm()).abs() > 1.0e-9 {
                return Err(MolError::invalid(
                    "hydrogen bond and explicit constraint distances disagree",
                ));
            }
        } else {
            loaded.topology.add_constraint(first, second, distance)?;
            added += 1;
        }
    }
    Ok(added)
}

/// Replaces the angle of every water by a constraint between its hydrogens.
///
/// Topology files bond the two hydrogens for this purpose; residue templates
/// hold only the chemical bonds. The hydrogen bonds must already be constrained.
fn make_water_rigid(loaded: &mut LoadedSystem) -> MolResult<usize> {
    let mut neighbors = vec![Vec::new(); loaded.structure.atoms.len()];
    for bond in &loaded.topology.bonds {
        neighbors[bond.atoms[0].index()].push(bond.atoms[1]);
        neighbors[bond.atoms[1].index()].push(bond.atoms[0]);
    }
    let lengths = loaded
        .topology
        .constraints
        .iter()
        .map(|constraint| {
            (
                pair_key(constraint.atoms[0].index(), constraint.atoms[1].index()),
                constraint.distance.as_nm(),
            )
        })
        .collect::<HashMap<_, _>>();
    let mut rigid = Vec::new();
    let structure = &loaded.structure;
    loaded.hamiltonian.terms.retain(|term| {
        let mol_model::PotentialTerm::AngleHarmonic {
            atoms: [first, center, second],
            equilibrium,
            ..
        } = term
        else {
            return true;
        };
        let oxygen = structure.atoms[center.index()]
            .element
            .as_deref()
            .is_some_and(|element| element.eq_ignore_ascii_case("O"));
        let water = oxygen
            && neighbors[center.index()].len() == 2
            && [first, second].iter().all(|atom| {
                is_hydrogen(&structure.atoms[atom.index()]) && neighbors[atom.index()].len() == 1
            });
        let sides = [first, second].map(|atom| {
            lengths
                .get(&pair_key(atom.index(), center.index()))
                .copied()
        });
        let (true, [Some(left), Some(right)]) = (water, sides) else {
            return true;
        };
        let square = left * left + right * right - 2.0 * left * right * equilibrium.as_rad().cos();
        rigid.push((*first, *second, square.sqrt()));
        false
    });
    let removed = rigid
        .iter()
        .map(|(first, second, _)| pair_key(first.index(), second.index()))
        .collect::<HashSet<_>>();
    let angles = &mut loaded.topology.angles;
    angles.retain(|angle| {
        !removed.contains(&pair_key(angle.atoms[0].index(), angle.atoms[2].index()))
    });
    for (index, angle) in angles.iter_mut().enumerate() {
        angle.id = mol_model::AngleTermId::from_index(index)
            .ok_or_else(|| MolError::invalid("too many angles"))?;
    }
    for (first, second, distance) in &rigid {
        loaded
            .topology
            .add_constraint(*first, *second, mol_core::Length::new(*distance))?;
    }
    Ok(rigid.len())
}

fn pair_key(first: usize, second: usize) -> (usize, usize) {
    (first.min(second), first.max(second))
}
