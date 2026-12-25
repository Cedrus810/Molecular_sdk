//! End-to-end molecular system conversion execution.

use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::path::{Path, PathBuf};

use mol_convert::{
    ConversionPlan, ConversionPlanner, ConversionPolicy, ConversionRequest, SystemFormat,
};
use mol_core::{Cell, Frame, MolError, MolResult, Periodicity, Structure};
use mol_io::{
    AmberCoordinates, AmberReadOptions, AmberSystem, AmberSystemReader, AmberSystemWriter,
    AmberTopology, GroReader, GroWriter, GromacsMdp, GromacsReadOptions, GromacsSystem,
    GromacsSystemWriter, GromacsTopologyReader, MetadataBond, OpenMMReadOptions, OpenMMSystem,
    OpenMMSystemReader, OpenMMSystemWriter, ParticleMetadata, ReadStatus, StructureMetadata,
    TrajectoryReader, TrajectoryWriter,
};
use mol_model::{
    BoundaryCondition, ForceSwitch, Hamiltonian, LongRangeElectrostatics, PotentialSwitch, Topology,
};

#[derive(Debug, Clone, Default)]
pub struct SystemLoadOptions {
    pub amber: AmberReadOptions,
    pub openmm: OpenMMReadOptions,
    pub gromacs: GromacsReadOptions,
    pub mdp: Option<PathBuf>,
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

#[derive(Debug, Clone, Default)]
pub struct ConversionOptions {
    pub policy: ConversionPolicy,
    pub openmm_method: Option<OpenMmMethod>,
    pub gromacs_method: Option<GromacsMethod>,
    pub cutoff_nm: Option<f64>,
    pub rf_dielectric: Option<f64>,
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
}

pub fn load_system(
    input: &Path,
    coordinates: Option<&Path>,
    options: &SystemLoadOptions,
) -> MolResult<LoadedSystem> {
    let source = SystemFormat::from_path(input).ok_or_else(|| {
        MolError::unsupported(format!(
            "cannot determine molecular system format from {}",
            input.display()
        ))
    })?;
    match source {
        SystemFormat::AmberPrmtopInpcrd => {
            let coordinates = coordinates.ok_or_else(|| {
                MolError::invalid("AMBER conversion requires --coordinates <inpcrd>")
            })?;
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
                .ok_or_else(|| MolError::invalid("GROMACS conversion requires --mdp <file>"))?;
            let mut topology = GromacsTopologyReader::read_path(input, options.gromacs.clone())?;
            topology.apply_mdp(&GromacsMdp::read_path(mdp)?);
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
    }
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

pub fn prepare_conversion(
    mut loaded: LoadedSystem,
    target: SystemFormat,
    options: &ConversionOptions,
) -> MolResult<PreparedConversion> {
    let mut warnings = Vec::new();
    if loaded.source == SystemFormat::AmberPrmtopInpcrd && target == SystemFormat::OpenMmSystemXml {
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
            "AMBER prmtop does not store run settings; using OpenMM {}",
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
    if loaded.source == SystemFormat::AmberPrmtopInpcrd && target == SystemFormat::GromacsTopology {
        let method = options.gromacs_method.ok_or_else(|| {
            MolError::invalid(
                "AMBER to GROMACS conversion requires --gromacs-method cutoff, reaction-field, or pme",
            )
        })?;
        warnings.push(format!(
            "AMBER prmtop does not store run settings; using GROMACS {:?}",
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
    })
}

pub fn write_prepared_system(
    prepared: &PreparedConversion,
    output: &Path,
    output_coordinates: Option<&Path>,
    output_mdp: Option<&Path>,
) -> MolResult<SystemWriteSummary> {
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
    match prepared.plan.target {
        SystemFormat::OpenMmSystemXml => {
            if output_mdp.is_some() {
                return Err(MolError::invalid(
                    "--output-mdp is only valid for GROMACS output",
                ));
            }
            let system = OpenMMSystem {
                structure: prepared.loaded.structure.clone(),
                topology: prepared.loaded.topology.clone(),
                hamiltonian: prepared.loaded.hamiltonian.clone(),
                cell: prepared.loaded.cell,
                warnings: prepared.loaded.warnings.clone(),
                force_types: Vec::new(),
            };
            OpenMMSystemWriter::write_path(output, &system)?;
            if let Some(path) = output_coordinates {
                let frame = prepared.loaded.coordinates.as_ref().ok_or_else(|| {
                    MolError::invalid("no coordinates are available for --output-coordinates")
                })?;
                let frame = if frame.cell().is_some() {
                    frame.clone()
                } else {
                    let mut frame = frame.clone();
                    frame.set_cell(Some(Cell::orthogonal(
                        [2.0; 3],
                        [Periodicity::NonPeriodic; 3],
                    )?))?;
                    frame
                };
                write_gro(path, &frame, &prepared.loaded.structure)?;
            }
            Ok(SystemWriteSummary::default())
        }
        SystemFormat::GromacsTopology => {
            let gro = output_coordinates
                .ok_or_else(|| MolError::invalid("GROMACS output requires --output-coordinates"))?;
            let mdp = output_mdp
                .ok_or_else(|| MolError::invalid("GROMACS output requires --output-mdp"))?;
            let system = GromacsSystem {
                structure: prepared.loaded.structure.clone(),
                topology: prepared.loaded.topology.clone(),
                hamiltonian: prepared.loaded.hamiltonian.clone(),
                cell: prepared.loaded.cell,
                coordinates: prepared.loaded.coordinates.clone(),
                system_name: Some("Molecular SDK conversion".to_owned()),
            };
            let summary = GromacsSystemWriter::write_paths(output, gro, mdp, &system)?;
            Ok(SystemWriteSummary {
                warnings: summary.warnings,
            })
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
            let pairwise = prepared
                .loaded
                .hamiltonian
                .pairwise
                .as_ref()
                .ok_or_else(|| {
                    MolError::invalid("AMBER output requires pairwise nonbonded parameters")
                })?;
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
            }
            let mut hamiltonian = prepared.loaded.hamiltonian.clone();
            let mut topology = prepared.loaded.topology.clone();
            for exception in &mut topology.exceptions {
                let first = exception.first.index();
                let second = exception.second.index();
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
            }
            hamiltonian.settings.boundary = if cell.is_some() {
                BoundaryCondition::Periodic
            } else {
                BoundaryCondition::NonPeriodic
            };
            hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::Unknown;
            hamiltonian.settings.cutoff = None;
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
            AmberSystemWriter::write_paths(output, coordinates, &system)?;
            Ok(SystemWriteSummary {
                warnings: vec![
                    "AMBER prmtop does not store run settings; supply a separate run-control file"
                        .to_owned(),
                    "AMBER and SDK Coulomb constants differ by about 3.5e-5; converted electrostatic energies retain that difference"
                        .to_owned(),
                ],
            })
        }
    }
}

fn write_gro(path: &Path, frame: &Frame, structure: &Structure) -> MolResult<()> {
    let file = File::create(path)
        .map_err(|error| MolError::io(format!("cannot write {}: {error}", path.display())))?;
    let mut writer = GroWriter::new(BufWriter::new(file));
    let metadata = StructureMetadata {
        particles: structure
            .atoms
            .iter()
            .map(|atom| {
                let residue = atom
                    .residue
                    .and_then(|index| structure.residues.get(index.index()));
                let chain = atom
                    .chain
                    .and_then(|index| structure.chains.get(index.index()));
                ParticleMetadata {
                    name: atom.name.clone(),
                    element: atom.element.clone(),
                    residue_name: residue.map(|residue| residue.name.clone()),
                    residue_number: residue.and_then(|residue| residue.source_number),
                    insertion_code: None,
                    chain_id: chain.map(|chain| chain.name.clone()),
                    source_number: atom.source_number,
                    formal_charge: atom.formal_charge,
                }
            })
            .collect(),
        bonds: structure
            .bonds
            .iter()
            .map(|bond| MetadataBond {
                first: bond.first.index(),
                second: bond.second.index(),
                order: bond.order,
            })
            .collect(),
    };
    writer.write_frame_with_structure_metadata(
        frame,
        Some(&metadata),
        Some("Molecular SDK conversion"),
    )?;
    writer.finish()?;
    Ok(())
}
