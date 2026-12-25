//! OpenMM serialized `System` XML reader for the declared M04 subset.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use mol_core::{
    AtomId, BondOrder, Cell, Diagnostic, DiagnosticCode, Length, Mass, MolError, MolResult,
    NewAtom, Periodicity, Structure, StructureBuilder,
};
use mol_model::{
    BoundaryCondition, CombinationRule, DihedralKind, ForceSwitch, Hamiltonian, LjParameters,
    LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PotentialSwitch, PotentialTerm,
    SimulationSettings, Topology, TopologyBuilder,
};
use roxmltree::{Document, Node};

#[derive(Debug, Clone)]
pub struct OpenMMReadOptions {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_forces: usize,
    pub max_terms: usize,
    pub max_nonbonded_pairs: usize,
}

impl Default for OpenMMReadOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
            max_atoms: 1_000_000,
            max_forces: 1024,
            max_terms: 2_000_000,
            max_nonbonded_pairs: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct OpenMMSystem {
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub cell: Option<Cell>,
    pub warnings: Vec<String>,
    pub force_types: Vec<String>,
}

#[derive(Debug, Clone, Default)]
pub struct OpenMMSystemReader;

impl OpenMMSystemReader {
    pub fn read_path(
        path: impl AsRef<Path>,
        options: OpenMMReadOptions,
    ) -> MolResult<OpenMMSystem> {
        let path = path.as_ref();
        let metadata = fs::metadata(path).map_err(|error| {
            MolError::invalid(format!(
                "cannot stat OpenMM System XML {}: {error}",
                path.display()
            ))
        })?;
        if metadata.len() > options.max_input_bytes as u64 {
            return Err(MolError::invalid(format!(
                "OpenMM System XML {} exceeds the size limit",
                path.display()
            )));
        }
        let text = fs::read_to_string(path).map_err(|error| {
            MolError::invalid(format!(
                "cannot read OpenMM System XML {}: {error}",
                path.display()
            ))
        })?;
        let document = Document::parse(&text).map_err(|error| {
            MolError::diagnostic(
                Diagnostic::error(DiagnosticCode::InvalidData, format!("invalid XML: {error}"))
                    .with_path(path.display().to_string())
                    .with_field("openmm"),
            )
        })?;
        parse_document(path, &document, options)
    }
}

fn parse_document(
    path: &Path,
    document: &Document<'_>,
    options: OpenMMReadOptions,
) -> MolResult<OpenMMSystem> {
    let root = document.root_element();
    if root.tag_name().name() != "System" {
        return Err(error(
            path,
            root,
            "OpenMM ForceField/template XML is not a serialized System",
        ));
    }
    if require_attribute(root, "type", path)? != "System" {
        return Err(error(path, root, "OpenMM root type must be System"));
    }
    match attribute(root, "version", path)?.parse::<u32>() {
        Ok(1) => {}
        _ => return Err(error(path, root, "unsupported OpenMM System version")),
    }
    ensure_only_children(
        path,
        root,
        &["PeriodicBoxVectors", "Particles", "Constraints", "Forces"],
    )?;

    let mut structure = StructureBuilder::new();
    let mut topology = TopologyBuilder::new();
    let mut terms = Vec::new();
    let mut warnings = Vec::new();
    let mut force_types = Vec::new();
    let mut cell = parse_cell(path, root)?;
    let particles = parse_particles(path, root, &options, &mut structure)?;
    parse_constraints(path, root, &particles, &mut topology)?;

    let forces = required_child(path, root, "Forces")?;
    let force_nodes = element_children(forces);
    if force_nodes.len() > options.max_forces {
        return Err(error(
            path,
            forces,
            format!("OpenMM force count exceeds {}", options.max_forces),
        ));
    }
    let mut nonbonded: Option<NonbondedData> = None;
    let mut periodic = false;
    for force in force_nodes {
        if force.tag_name().name() != "Force" {
            return Err(error(
                path,
                force,
                "unexpected element inside OpenMM Forces",
            ));
        }
        let force_type = require_attribute(force, "type", path)?.to_owned();
        force_types.push(force_type.clone());
        match force_type.as_str() {
            "HarmonicBondForce" => {
                ensure_only_children(path, force, &["Bonds"])?;
                periodic |= parse_harmonic_bonds(
                    path,
                    force,
                    &particles,
                    &mut structure,
                    &mut topology,
                    &mut terms,
                    &options,
                )?;
            }
            "HarmonicAngleForce" => {
                ensure_only_children(path, force, &["Angles"])?;
                periodic |= parse_harmonic_angles(
                    path,
                    force,
                    &particles,
                    &mut topology,
                    &mut terms,
                    &options,
                )?;
            }
            "PeriodicTorsionForce" => {
                ensure_only_children(path, force, &["Torsions"])?;
                periodic |= parse_periodic_torsions(
                    path,
                    force,
                    &particles,
                    &mut topology,
                    &mut terms,
                    &options,
                )?;
            }
            "NonbondedForce" => {
                if nonbonded.is_some() {
                    return Err(error(
                        path,
                        force,
                        "multiple NonbondedForce elements are unsupported",
                    ));
                }
                nonbonded = Some(parse_nonbonded(path, force, &particles, &mut warnings)?);
            }
            "CMMotionRemover" => {
                ensure_only_children(path, force, &[])?;
                validate_force_version(path, force, 1, 1)?;
                warnings
                    .push("CMMotionRemover has no potential and was not materialized".to_owned());
            }
            _ => {
                return Err(error(
                    path,
                    force,
                    format!("unsupported OpenMM Force type {force_type}"),
                ))
            }
        }
    }

    let mut settings = SimulationSettings {
        boundary: BoundaryCondition::Unknown,
        long_range_electrostatics: LongRangeElectrostatics::None,
        cutoff: None,
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    let mut pairwise = None;
    if let Some(nonbonded) = nonbonded {
        periodic |= nonbonded.periodic;
        settings = nonbonded.settings.clone();
        pairwise = Some(build_nonbonded(
            path,
            &nonbonded,
            &particles,
            &mut topology,
            &mut terms,
            &options,
        )?);
    } else {
        warnings
            .push("no NonbondedForce was present; nonbonded interactions are absent".to_owned());
    }
    if periodic {
        settings.boundary = BoundaryCondition::Periodic;
    } else if settings.boundary == BoundaryCondition::Unknown {
        settings.boundary = BoundaryCondition::NonPeriodic;
    }
    if let Some(cell) = cell.as_mut() {
        cell.periodicity = if periodic {
            [Periodicity::Periodic; 3]
        } else {
            [Periodicity::NonPeriodic; 3]
        };
        cell.validate()?;
    }

    let hamiltonian = Hamiltonian {
        terms,
        pairwise,
        nonbonded: NonbondedRules {
            combination_rule: CombinationRule::LorentzBerthelot,
            charge_scale_12: 0.0,
            charge_scale_13: 0.0,
            charge_scale_14: 1.0,
            lj_scale_12: 0.0,
            lj_scale_13: 0.0,
            lj_scale_14: 1.0,
        },
        settings,
    };
    let structure = structure.build();
    let topology = topology.build();
    topology.validate(&structure)?;
    hamiltonian.validate(&structure)?;
    Ok(OpenMMSystem {
        structure,
        topology,
        hamiltonian,
        cell,
        warnings,
        force_types,
    })
}

#[derive(Debug, Clone)]
struct NonbondedParticle {
    charge: f64,
    sigma: f64,
    epsilon: f64,
}

#[derive(Debug, Clone)]
struct NonbondedException {
    first: usize,
    second: usize,
    charge_product: f64,
    sigma: f64,
    epsilon: f64,
}

#[derive(Debug, Clone)]
struct NonbondedData {
    periodic: bool,
    settings: SimulationSettings,
    particles: Vec<NonbondedParticle>,
    exceptions: Vec<NonbondedException>,
}

fn parse_cell(path: &Path, root: Node<'_, '_>) -> MolResult<Option<Cell>> {
    let Some(box_node) = optional_child(root, "PeriodicBoxVectors") else {
        return Ok(None);
    };
    let a = required_child(path, box_node, "A")?;
    let b = required_child(path, box_node, "B")?;
    let c = required_child(path, box_node, "C")?;
    let vectors = [
        parse_vec3(path, a)?,
        parse_vec3(path, b)?,
        parse_vec3(path, c)?,
    ];
    Cell::new(vectors, [Periodicity::Unknown; 3])
        .map(Some)
        .map_err(|error| MolError::at_path(path.display().to_string(), error.to_string()))
}

fn parse_vec3(path: &Path, node: Node<'_, '_>) -> MolResult<[f64; 3]> {
    Ok([
        parse_f64_attribute(path, node, "x")?,
        parse_f64_attribute(path, node, "y")?,
        parse_f64_attribute(path, node, "z")?,
    ])
}

fn parse_particles(
    path: &Path,
    root: Node<'_, '_>,
    options: &OpenMMReadOptions,
    structure: &mut StructureBuilder,
) -> MolResult<Vec<AtomId>> {
    let particles = required_child(path, root, "Particles")?;
    let nodes = element_children(particles);
    if nodes.len() > options.max_atoms {
        return Err(error(
            path,
            particles,
            format!("OpenMM particle count exceeds {}", options.max_atoms),
        ));
    }
    let mut ids = Vec::with_capacity(nodes.len());
    for (index, node) in nodes.into_iter().enumerate() {
        if node.tag_name().name() != "Particle" {
            return Err(error(path, node, "unexpected OpenMM particle element"));
        }
        if element_children(node).into_iter().next().is_some() {
            return Err(error(
                path,
                node,
                "OpenMM virtual sites are outside the declared subset",
            ));
        }
        let mass = parse_f64_attribute(path, node, "mass")?;
        if mass <= 0.0 {
            return Err(error(path, node, "OpenMM particle mass must be positive"));
        }
        let id = structure.add_atom(
            NewAtom::new(format!("Particle{}", index + 1))
                .with_source_number(
                    u32::try_from(index + 1)
                        .map_err(|_| MolError::invalid("too many OpenMM particles"))?,
                )
                .with_mass(Mass::new(mass)),
        )?;
        ids.push(id);
    }
    Ok(ids)
}

fn parse_constraints(
    path: &Path,
    root: Node<'_, '_>,
    particles: &[AtomId],
    topology: &mut TopologyBuilder,
) -> MolResult<()> {
    let Some(constraints) = optional_child(root, "Constraints") else {
        return Ok(());
    };
    for node in element_children(constraints) {
        if node.tag_name().name() != "Constraint" {
            return Err(error(path, node, "unexpected OpenMM constraint element"));
        }
        let first = parse_particle_index(path, node, "p1", particles.len())?;
        let second = parse_particle_index(path, node, "p2", particles.len())?;
        let distance = parse_f64_attribute(path, node, "d")?;
        topology.add_constraint(particles[first], particles[second], Length::new(distance))?;
    }
    Ok(())
}

fn parse_harmonic_bonds(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    structure: &mut StructureBuilder,
    topology: &mut TopologyBuilder,
    terms: &mut Vec<PotentialTerm>,
    options: &OpenMMReadOptions,
) -> MolResult<bool> {
    validate_force_version(path, force, 1, 2)?;
    let periodic = parse_bool_attribute(path, force, "usesPeriodic")?.unwrap_or(false);
    let bonds = required_child(path, force, "Bonds")?;
    for node in element_children(bonds) {
        if node.tag_name().name() != "Bond" {
            return Err(error(path, node, "unexpected HarmonicBondForce element"));
        }
        let first = parse_particle_index(path, node, "p1", particles.len())?;
        let second = parse_particle_index(path, node, "p2", particles.len())?;
        let distance = parse_f64_attribute(path, node, "d")?;
        let force_constant = parse_f64_attribute(path, node, "k")?;
        let first = particles[first];
        let second = particles[second];
        structure.add_bond(first, second, BondOrder::Single)?;
        topology.add_bond(first, second)?;
        push_term(
            terms,
            PotentialTerm::BondHarmonic {
                atoms: [first, second],
                force_constant_kj_per_mol_nm2: force_constant,
                equilibrium: Length::new(distance),
                source: force_source(force, "HarmonicBondForce"),
            },
            options,
        )?;
    }
    Ok(periodic)
}

fn parse_harmonic_angles(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    topology: &mut TopologyBuilder,
    terms: &mut Vec<PotentialTerm>,
    options: &OpenMMReadOptions,
) -> MolResult<bool> {
    validate_force_version(path, force, 1, 2)?;
    let periodic = parse_bool_attribute(path, force, "usesPeriodic")?.unwrap_or(false);
    let angles = required_child(path, force, "Angles")?;
    for node in element_children(angles) {
        if node.tag_name().name() != "Angle" {
            return Err(error(path, node, "unexpected HarmonicAngleForce element"));
        }
        let atoms = [
            particles[parse_particle_index(path, node, "p1", particles.len())?],
            particles[parse_particle_index(path, node, "p2", particles.len())?],
            particles[parse_particle_index(path, node, "p3", particles.len())?],
        ];
        let angle = parse_f64_attribute(path, node, "a")?;
        let force_constant = parse_f64_attribute(path, node, "k")?;
        topology.add_angle(atoms)?;
        push_term(
            terms,
            PotentialTerm::AngleHarmonic {
                atoms,
                force_constant_kj_per_mol_rad2: force_constant,
                equilibrium: mol_core::Angle::new(angle),
                source: force_source(force, "HarmonicAngleForce"),
            },
            options,
        )?;
    }
    Ok(periodic)
}

fn parse_periodic_torsions(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    topology: &mut TopologyBuilder,
    terms: &mut Vec<PotentialTerm>,
    options: &OpenMMReadOptions,
) -> MolResult<bool> {
    validate_force_version(path, force, 1, 2)?;
    let periodic = parse_bool_attribute(path, force, "usesPeriodic")?.unwrap_or(false);
    let torsions = required_child(path, force, "Torsions")?;
    for node in element_children(torsions) {
        if node.tag_name().name() != "Torsion" {
            return Err(error(path, node, "unexpected PeriodicTorsionForce element"));
        }
        let atoms = [
            particles[parse_particle_index(path, node, "p1", particles.len())?],
            particles[parse_particle_index(path, node, "p2", particles.len())?],
            particles[parse_particle_index(path, node, "p3", particles.len())?],
            particles[parse_particle_index(path, node, "p4", particles.len())?],
        ];
        let periodicity = parse_u32_attribute(path, node, "periodicity")?;
        let phase = parse_f64_attribute(path, node, "phase")?;
        let force_constant = parse_f64_attribute(path, node, "k")?;
        if !topology.dihedrals.iter().any(|term| {
            let reversed = [term.atoms[3], term.atoms[2], term.atoms[1], term.atoms[0]];
            term.kind == DihedralKind::Proper
                && term.atoms.min(reversed) == atoms.min([atoms[3], atoms[2], atoms[1], atoms[0]])
        }) {
            topology.add_dihedral(atoms, DihedralKind::Proper)?;
        }
        push_term(
            terms,
            PotentialTerm::DihedralPeriodic {
                atoms,
                kind: DihedralKind::Proper,
                force_constant_kj_per_mol: force_constant,
                periodicity,
                phase: mol_core::Angle::new(phase),
                source: force_source(force, "PeriodicTorsionForce"),
            },
            options,
        )?;
    }
    Ok(periodic)
}

fn parse_nonbonded(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    warnings: &mut Vec<String>,
) -> MolResult<NonbondedData> {
    validate_force_version(path, force, 1, 4)?;
    ensure_only_children(
        path,
        force,
        &[
            "GlobalParameters",
            "ParticleOffsets",
            "ExceptionOffsets",
            "Particles",
            "Exceptions",
        ],
    )?;
    let method = parse_u32_attribute(path, force, "method")?;
    let cutoff = parse_f64_attribute(path, force, "cutoff")?;
    let use_switching = parse_bool_attribute(path, force, "useSwitchingFunction")?.unwrap_or(false);
    let switching_distance = optional_f64_attribute(path, force, "switchingDistance")?;
    let rf_dielectric = optional_f64_attribute(path, force, "rfDielectric")?;
    let dispersion_correction = optional_u32_attribute(path, force, "dispersionCorrection")?;
    let include_direct_space =
        parse_bool_attribute(path, force, "includeDirectSpace")?.unwrap_or(true);
    if !include_direct_space {
        return Err(error(
            path,
            force,
            "NonbondedForce includeDirectSpace=false is unsupported",
        ));
    }
    for section in ["GlobalParameters", "ParticleOffsets", "ExceptionOffsets"] {
        if let Some(node) = optional_child(force, section) {
            if element_children(node).into_iter().next().is_some() {
                return Err(error(
                    path,
                    node,
                    format!("NonbondedForce {section} are outside the declared subset"),
                ));
            }
        }
    }

    let periodic = matches!(method, 2 | 4);
    let (boundary, long_range_electrostatics) = match method {
        0 => (
            BoundaryCondition::NonPeriodic,
            LongRangeElectrostatics::None,
        ),
        1 => (
            BoundaryCondition::NonPeriodic,
            LongRangeElectrostatics::ReactionField,
        ),
        2 => (
            BoundaryCondition::Periodic,
            LongRangeElectrostatics::ReactionField,
        ),
        4 => (BoundaryCondition::Periodic, LongRangeElectrostatics::Pme),
        3 | 5 => {
            return Err(error(
                path,
                force,
                "OpenMM Ewald and LJPME methods are outside the declared subset",
            ))
        }
        _ => return Err(error(path, force, "unknown OpenMM NonbondedForce method")),
    };
    if !cutoff.is_finite() || cutoff <= 0.0 {
        return Err(error(
            path,
            force,
            "NonbondedForce cutoff must be positive and finite",
        ));
    }
    let cutoff = if method == 0 {
        None
    } else {
        Some(Length::new(cutoff))
    };
    let potential_switch = if use_switching {
        let distance = switching_distance
            .ok_or_else(|| error(path, force, "NonbondedForce switching distance is missing"))?;
        if !distance.is_finite()
            || distance <= 0.0
            || cutoff.is_some_and(|cutoff| distance >= cutoff.as_nm())
        {
            return Err(error(
                path,
                force,
                "NonbondedForce switching distance must be positive and below cutoff",
            ));
        }
        PotentialSwitch::Switch
    } else {
        PotentialSwitch::None
    };
    let switch_distance = (potential_switch == PotentialSwitch::Switch)
        .then_some(switching_distance)
        .flatten()
        .map(Length::new);
    if method == 0 && use_switching {
        return Err(error(
            path,
            force,
            "NoCutoff NonbondedForce cannot use a switching function",
        ));
    }
    if dispersion_correction.is_some_and(|value| value != 0) {
        warnings.push(
            "OpenMM long-range dispersion correction is not represented by the current IR"
                .to_owned(),
        );
    }

    let particle_nodes = required_child(path, force, "Particles")?;
    let mut nonbonded_particles = Vec::with_capacity(particles.len());
    for node in element_children(particle_nodes) {
        if node.tag_name().name() != "Particle" {
            return Err(error(
                path,
                node,
                "unexpected NonbondedForce particle element",
            ));
        }
        let charge = parse_f64_attribute(path, node, "q")?;
        let sigma = parse_f64_attribute(path, node, "sig")?;
        let epsilon = parse_f64_attribute(path, node, "eps")?;
        if sigma <= 0.0 || epsilon < 0.0 {
            return Err(error(
                path,
                node,
                "NonbondedForce sigma must be positive and epsilon nonnegative",
            ));
        }
        nonbonded_particles.push(NonbondedParticle {
            charge,
            sigma,
            epsilon,
        });
    }
    if nonbonded_particles.len() != particles.len() {
        return Err(error(
            path,
            particle_nodes,
            "NonbondedForce particle count does not match System particles",
        ));
    }

    let exception_nodes = required_child(path, force, "Exceptions")?;
    let mut exceptions = Vec::new();
    let mut seen = HashSet::new();
    for node in element_children(exception_nodes) {
        if node.tag_name().name() != "Exception" {
            return Err(error(
                path,
                node,
                "unexpected NonbondedForce exception element",
            ));
        }
        let first = parse_particle_index(path, node, "p1", particles.len())?;
        let second = parse_particle_index(path, node, "p2", particles.len())?;
        if first == second {
            return Err(error(
                path,
                node,
                "NonbondedForce exception cannot join an atom to itself",
            ));
        }
        let key = pair_key(first, second);
        if !seen.insert(key) {
            return Err(error(path, node, "duplicate NonbondedForce exception"));
        }
        let charge_product = parse_f64_attribute(path, node, "q")?;
        let sigma = parse_f64_attribute(path, node, "sig")?;
        let epsilon = parse_f64_attribute(path, node, "eps")?;
        let excluded = charge_product == 0.0 && epsilon == 0.0;
        if sigma < 0.0 || (!excluded && sigma == 0.0) || epsilon < 0.0 {
            return Err(error(
                path,
                node,
                "NonbondedForce exception has invalid sigma or epsilon",
            ));
        }
        exceptions.push(NonbondedException {
            first,
            second,
            charge_product,
            sigma,
            epsilon,
        });
    }

    Ok(NonbondedData {
        periodic,
        settings: SimulationSettings {
            boundary,
            long_range_electrostatics,
            cutoff,
            force_switch: ForceSwitch::None,
            lj_potential_switch: potential_switch,
            coulomb_potential_switch: potential_switch,
            switch_distance,
            dielectric_constant: if matches!(method, 1 | 2) {
                Some(1.0)
            } else {
                None
            },
            reaction_field_dielectric_constant: if matches!(method, 1 | 2) {
                rf_dielectric
            } else {
                None
            },
        },
        particles: nonbonded_particles,
        exceptions,
    })
}

fn build_nonbonded(
    path: &Path,
    data: &NonbondedData,
    particles: &[AtomId],
    topology: &mut TopologyBuilder,
    terms: &mut Vec<PotentialTerm>,
    options: &OpenMMReadOptions,
) -> MolResult<PairwiseNonbonded> {
    let mut pair_count = 0_usize;
    for exception in &data.exceptions {
        pair_count += 1;
        check_pair_count(path, pair_count, options)?;
        let first = particles[exception.first];
        let second = particles[exception.second];
        if exception.charge_product == 0.0 && exception.epsilon == 0.0 {
            topology.add_exclusion(first, second)?;
            continue;
        }
        topology.add_exception_with_parameters(
            first,
            second,
            1.0,
            1.0,
            Some(exception.charge_product),
            Some(Length::new(exception.sigma)),
            Some(exception.epsilon),
        )?;
        if exception.epsilon != 0.0 {
            push_term(
                terms,
                PotentialTerm::NonbondedLj126 {
                    atoms: [first, second],
                    sigma: Length::new(exception.sigma),
                    epsilon_kj_per_mol: exception.epsilon,
                    source: "OpenMM NonbondedForce exception".to_owned(),
                },
                options,
            )?;
        }
        if exception.charge_product != 0.0 {
            push_term(
                terms,
                PotentialTerm::NonbondedCoulomb {
                    atoms: [first, second],
                    charge_product_e2: exception.charge_product,
                    source: "OpenMM NonbondedForce exception".to_owned(),
                },
                options,
            )?;
        }
    }

    let mut types = Vec::<(f64, f64)>::new();
    let mut known_types = HashMap::new();
    let type_indexes = data
        .particles
        .iter()
        .map(|particle| {
            *known_types
                .entry((particle.sigma.to_bits(), particle.epsilon.to_bits()))
                .or_insert_with(|| {
                    types.push((particle.sigma, particle.epsilon));
                    types.len() - 1
                })
        })
        .collect();
    let table_size = types.len() * (types.len() + 1) / 2;
    check_pair_count(path, pair_count + table_size, options)?;
    Ok(PairwiseNonbonded {
        charges_e: data
            .particles
            .iter()
            .map(|particle| particle.charge)
            .collect(),
        type_indexes,
        type_count: types.len(),
        lj: PairwiseNonbonded::build_table(types.len(), |low, high| {
            let ((first_sigma, first_epsilon), (second_sigma, second_epsilon)) =
                (types[low], types[high]);
            Ok(LjParameters::new(
                Length::new((first_sigma + second_sigma) / 2.0),
                (first_epsilon * second_epsilon).sqrt(),
            ))
        })?,
        excluded: PairwiseNonbonded::excluded_pairs(topology),
        source: "OpenMM NonbondedForce".to_owned(),
    })
}

fn check_pair_count(path: &Path, count: usize, options: &OpenMMReadOptions) -> MolResult<()> {
    if count > options.max_nonbonded_pairs {
        Err(MolError::at_path(
            path.display().to_string(),
            format!(
                "OpenMM exceptions plus Lennard-Jones type pairs exceed {}",
                options.max_nonbonded_pairs
            ),
        ))
    } else {
        Ok(())
    }
}

fn push_term(
    terms: &mut Vec<PotentialTerm>,
    term: PotentialTerm,
    options: &OpenMMReadOptions,
) -> MolResult<()> {
    if terms.len() >= options.max_terms {
        return Err(MolError::invalid(format!(
            "OpenMM potential term count exceeds {}",
            options.max_terms
        )));
    }
    terms.push(term);
    Ok(())
}

fn validate_force_version(
    path: &Path,
    force: Node<'_, '_>,
    minimum: u32,
    maximum: u32,
) -> MolResult<()> {
    let version = parse_u32_attribute(path, force, "version")?;
    if (minimum..=maximum).contains(&version) {
        Ok(())
    } else {
        Err(error(
            path,
            force,
            format!("unsupported OpenMM Force version {version}"),
        ))
    }
}

fn force_source(force: Node<'_, '_>, default: &str) -> String {
    force
        .attribute("name")
        .filter(|name| !name.is_empty())
        .map_or_else(
            || format!("OpenMM {default}"),
            |name| format!("OpenMM {default} {name}"),
        )
}

fn element_children<'a, 'input>(node: Node<'a, 'input>) -> Vec<Node<'a, 'input>> {
    node.children().filter(|child| child.is_element()).collect()
}

fn ensure_only_children(path: &Path, node: Node<'_, '_>, allowed: &[&str]) -> MolResult<()> {
    let mut seen = HashSet::new();
    for child in element_children(node) {
        let name = child.tag_name().name();
        if !allowed.contains(&name) {
            return Err(error(
                path,
                child,
                format!(
                    "unexpected OpenMM element {name} inside {}",
                    node.tag_name().name()
                ),
            ));
        }
        if !seen.insert(name) {
            return Err(error(
                path,
                child,
                format!(
                    "duplicate OpenMM element {name} inside {}",
                    node.tag_name().name()
                ),
            ));
        }
    }
    Ok(())
}

fn optional_child<'a, 'input>(node: Node<'a, 'input>, name: &str) -> Option<Node<'a, 'input>> {
    node.children()
        .find(|child| child.is_element() && child.tag_name().name() == name)
}

fn required_child<'a, 'input>(
    path: &Path,
    node: Node<'a, 'input>,
    name: &str,
) -> MolResult<Node<'a, 'input>> {
    optional_child(node, name)
        .ok_or_else(|| error(path, node, format!("missing OpenMM element {name}")))
}

fn attribute<'a, 'input>(node: Node<'a, 'input>, name: &str, path: &Path) -> MolResult<&'a str> {
    node.attribute(name)
        .ok_or_else(|| error(path, node, format!("missing OpenMM attribute {name}")))
}

fn require_attribute<'a, 'input>(
    node: Node<'a, 'input>,
    name: &str,
    path: &Path,
) -> MolResult<&'a str> {
    attribute(node, name, path)
}

fn optional_f64_attribute(path: &Path, node: Node<'_, '_>, name: &str) -> MolResult<Option<f64>> {
    node.attribute(name)
        .map(|value| parse_f64(path, node, name, value))
        .transpose()
}

fn optional_u32_attribute(path: &Path, node: Node<'_, '_>, name: &str) -> MolResult<Option<u32>> {
    node.attribute(name)
        .map(|value| parse_u32(path, node, name, value))
        .transpose()
}

fn parse_f64_attribute(path: &Path, node: Node<'_, '_>, name: &str) -> MolResult<f64> {
    parse_f64(path, node, name, require_attribute(node, name, path)?)
}

fn parse_u32_attribute(path: &Path, node: Node<'_, '_>, name: &str) -> MolResult<u32> {
    parse_u32(path, node, name, require_attribute(node, name, path)?)
}

fn parse_bool_attribute(path: &Path, node: Node<'_, '_>, name: &str) -> MolResult<Option<bool>> {
    let Some(value) = node.attribute(name) else {
        return Ok(None);
    };
    match value.to_ascii_lowercase().as_str() {
        "true" | "1" => Ok(Some(true)),
        "false" | "0" => Ok(Some(false)),
        _ => Err(error(
            path,
            node,
            format!("invalid boolean attribute {name}: {value}"),
        )),
    }
}

fn parse_particle_index(
    path: &Path,
    node: Node<'_, '_>,
    name: &str,
    particle_count: usize,
) -> MolResult<usize> {
    let value = parse_u32_attribute(path, node, name)?;
    let index = usize::try_from(value)
        .map_err(|_| error(path, node, format!("attribute {name} is too large")))?;
    if index >= particle_count {
        return Err(error(
            path,
            node,
            format!("attribute {name} references particle {index} outside 0..{particle_count}"),
        ));
    }
    Ok(index)
}

fn parse_f64(path: &Path, node: Node<'_, '_>, name: &str, value: &str) -> MolResult<f64> {
    let parsed = value.parse::<f64>().map_err(|_| {
        error(
            path,
            node,
            format!("invalid numeric attribute {name}: {value}"),
        )
    })?;
    if !parsed.is_finite() {
        return Err(error(
            path,
            node,
            format!("attribute {name} must be finite"),
        ));
    }
    Ok(parsed)
}

fn parse_u32(path: &Path, node: Node<'_, '_>, name: &str, value: &str) -> MolResult<u32> {
    value.parse::<u32>().map_err(|_| {
        error(
            path,
            node,
            format!("invalid integer attribute {name}: {value}"),
        )
    })
}

fn pair_key(first: usize, second: usize) -> (usize, usize) {
    if first <= second {
        (first, second)
    } else {
        (second, first)
    }
}

fn error(path: &Path, node: Node<'_, '_>, message: impl Into<String>) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_path(path.display().to_string())
            .with_byte_offset(node.range().start as u64)
            .with_field("openmm"),
    )
}
