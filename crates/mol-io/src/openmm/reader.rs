//! OpenMM serialized `System` XML reader for the declared M04 subset.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use mol_core::{
    AtomId, BondOrder, Cell, Diagnostic, DiagnosticCode, Length, Mass, MolError, MolResult,
    NewAtom, Periodicity, Structure, StructureBuilder,
};
use mol_model::{
    BoundaryCondition, CmapGrid, CombinationRule, DihedralKind, ForceSwitch, Hamiltonian,
    LjParameters, LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PmeSettings,
    PotentialSwitch, PotentialTerm, SimulationSettings, Topology, TopologyBuilder, TorsionTable,
};
use roxmltree::{Document, Node};

use super::restraint::{FlatBottomForm, RestraintForm};
use super::table;
use crate::force_field_xml::parse_xml;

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
        let document = parse_xml(&text).map_err(|error| {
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
    let mut pending_urey_bradley = Vec::new();
    let mut cmap_grids = Vec::new();
    let mut torsion_tables = Vec::new();
    let mut warnings = Vec::new();
    let mut force_types = Vec::new();
    let mut cell = parse_cell(path, root)?;
    let particles = parse_particles(path, root, &options, &mut structure, &mut topology)?;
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
    let mut custom_nonbonded: Option<CustomNonbondedData> = None;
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
                let urey_bradley = force.attribute("name") == Some("urey_bradley");
                periodic |= parse_harmonic_bonds(
                    path,
                    force,
                    &particles,
                    &mut structure,
                    &mut topology,
                    &mut terms,
                    &options,
                    urey_bradley,
                    &mut pending_urey_bradley,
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
            "CMAPTorsionForce" => {
                ensure_only_children(path, force, &["Maps", "Torsions"])?;
                periodic |= parse_cmap_torsions(
                    path,
                    force,
                    &particles,
                    &mut terms,
                    &mut cmap_grids,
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
            "CustomTorsionForce" => {
                ensure_only_children(
                    path,
                    force,
                    &[
                        "PerTorsionParameters",
                        "GlobalParameters",
                        "EnergyParameterDerivatives",
                        "Torsions",
                    ],
                )?;
                periodic |= parse_custom_torsions(
                    path,
                    force,
                    &particles,
                    &mut topology,
                    &mut terms,
                    &options,
                )?;
            }
            "RBTorsionForce" => {
                ensure_only_children(path, force, &["Torsions"])?;
                periodic |= parse_ryckaert_bellemans(
                    path,
                    force,
                    &particles,
                    &mut topology,
                    &mut terms,
                    &options,
                )?;
            }
            "CustomCompoundBondForce" => {
                ensure_only_children(
                    path,
                    force,
                    &[
                        "PerBondParameters",
                        "GlobalParameters",
                        "EnergyParameterDerivatives",
                        "Bonds",
                        "Functions",
                    ],
                )?;
                periodic |= parse_tabulated_torsions(
                    path,
                    force,
                    &particles,
                    &mut topology,
                    &mut terms,
                    &mut torsion_tables,
                    &options,
                )?;
            }
            "CustomExternalForce" => {
                ensure_only_children(
                    path,
                    force,
                    &["PerParticleParameters", "GlobalParameters", "Particles"],
                )?;
                parse_position_restraints(path, force, &particles, &mut terms, &options)?;
            }
            "CustomNonbondedForce" => {
                if custom_nonbonded.is_some() {
                    return Err(error(
                        path,
                        force,
                        "multiple CustomNonbondedForce elements are unsupported",
                    ));
                }
                custom_nonbonded = Some(parse_custom_nonbonded(path, force, &particles, &options)?);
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

    let mut middles = HashMap::new();
    if !pending_urey_bradley.is_empty() {
        for angle in &topology.angles {
            let [first, middle, last] = angle.atoms;
            middles
                .entry((first.min(last), first.max(last)))
                .or_insert(middle);
        }
    }
    for (first, second, equilibrium, force_constant, source) in pending_urey_bradley {
        let Some(middle) = middles.get(&(first.min(second), first.max(second))) else {
            return Err(error(
                path,
                forces,
                "OpenMM Urey-Bradley term must belong to a topology angle",
            ));
        };
        push_term(
            &mut terms,
            PotentialTerm::UreyBradley {
                atoms: [first, *middle, second],
                force_constant_kj_per_mol_nm2: force_constant,
                equilibrium,
                source,
            },
            &options,
        )?;
    }

    let mut settings = SimulationSettings {
        boundary: BoundaryCondition::Unknown,
        long_range_electrostatics: LongRangeElectrostatics::None,
        cutoff: None,
        pme: None,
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
        let mut built = build_nonbonded(
            path,
            &nonbonded,
            &particles,
            &mut topology,
            &mut terms,
            &options,
        )?;
        if let Some(custom) = custom_nonbonded {
            if nonbonded
                .particles
                .iter()
                .any(|particle| particle.epsilon != 0.0)
            {
                return Err(error(
                    path,
                    forces,
                    "OpenMM CustomNonbondedForce requires zero LJ epsilon in NonbondedForce particles",
                ));
            }
            apply_custom_nonbonded(path, custom, &mut built, &settings, &options)?;
        }
        pairwise = Some(built);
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
        cmap_grids,
        torsion_tables,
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

#[derive(Debug, Clone)]
struct CustomNonbondedData {
    method: u32,
    cutoff: f64,
    type_indexes: Vec<usize>,
    type_count: usize,
    a: Vec<f64>,
    b: Vec<f64>,
    exclusions: Vec<[usize; 2]>,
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
    topology: &mut TopologyBuilder,
) -> MolResult<Vec<AtomId>> {
    let particles = required_child(path, root, "Particles")?;
    let nodes = element_children(particles);
    let particle_count = nodes.len();
    if particle_count > options.max_atoms {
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
        let children = element_children(node);
        if children.len() > 1 {
            return Err(error(
                path,
                node,
                "an OpenMM particle has multiple virtual-site definitions",
            ));
        }
        let mass = parse_f64_attribute(path, node, "mass")?;
        let id = structure.add_atom(
            NewAtom::new(format!("Particle{}", index + 1))
                .with_source_number(
                    u32::try_from(index + 1)
                        .map_err(|_| MolError::invalid("too many OpenMM particles"))?,
                )
                .with_mass(Mass::new(mass)),
        )?;
        ids.push(id);
        if let Some(&site) = children.first() {
            if mass != 0.0 {
                return Err(error(
                    path,
                    site,
                    "OpenMM virtual-site particles must have zero mass",
                ));
            }
            let (parents, geometry) = parse_openmm_virtual_site(path, site, particle_count)?;
            topology.add_virtual_site_with_geometry(id, parents, geometry)?;
        } else if mass <= 0.0 {
            return Err(error(path, node, "OpenMM particle mass must be positive"));
        }
    }
    Ok(ids)
}

fn parse_openmm_virtual_site(
    path: &Path,
    node: Node<'_, '_>,
    particle_count: usize,
) -> MolResult<(Vec<mol_core::AtomId>, mol_model::VirtualSiteGeometry)> {
    let parents = |names: [&str; 3]| {
        names
            .into_iter()
            .map(|name| {
                let index = parse_particle_index(path, node, name, particle_count)?;
                Ok(mol_core::AtomId::from_raw(u32::try_from(index).map_err(
                    |_| {
                        mol_core::MolError::invalid("OpenMM virtual-site parent index is too large")
                    },
                )?))
            })
            .collect::<MolResult<Vec<_>>>()
    };
    match node.tag_name().name() {
        "TwoParticleAverageSite" => {
            let first = parse_particle_index(path, node, "p1", particle_count)?;
            let second = parse_particle_index(path, node, "p2", particle_count)?;
            let parents = [first, second]
                .into_iter()
                .map(|index| {
                    Ok(mol_core::AtomId::from_raw(u32::try_from(index).map_err(
                        |_| {
                            mol_core::MolError::invalid(
                                "OpenMM virtual-site parent index is too large",
                            )
                        },
                    )?))
                })
                .collect::<MolResult<Vec<_>>>()?;
            let geometry = mol_model::VirtualSiteGeometry::Linear {
                weights: vec![
                    parse_f64_attribute(path, node, "w1")?,
                    parse_f64_attribute(path, node, "w2")?,
                ],
            };
            Ok((parents, geometry))
        }
        "ThreeParticleAverageSite" => {
            let geometry = mol_model::VirtualSiteGeometry::Linear {
                weights: vec![
                    parse_f64_attribute(path, node, "w1")?,
                    parse_f64_attribute(path, node, "w2")?,
                    parse_f64_attribute(path, node, "w3")?,
                ],
            };
            Ok((parents(["p1", "p2", "p3"])?, geometry))
        }
        "OutOfPlaneSite" => {
            let weight12 = parse_f64_attribute(path, node, "w12")?;
            let weight13 = parse_f64_attribute(path, node, "w13")?;
            let geometry = mol_model::VirtualSiteGeometry::OutOfPlane {
                weights: [1.0 - weight12 - weight13, weight12, weight13],
                cross_coefficient: parse_f64_attribute(path, node, "wc")?,
            };
            Ok((parents(["p1", "p2", "p3"])?, geometry))
        }
        "LocalCoordinatesSite" => {
            let count = (1..)
                .take_while(|index| node.has_attribute(format!("p{index}").as_str()))
                .count();
            let parents = (1..=count)
                .map(|index| {
                    let index =
                        parse_particle_index(path, node, &format!("p{index}"), particle_count)?;
                    mol_core::AtomId::from_index(index).ok_or_else(|| {
                        mol_core::MolError::invalid("OpenMM virtual-site parent index is too large")
                    })
                })
                .collect::<MolResult<Vec<_>>>()?;
            let weights = |name: &str| {
                (1..=count)
                    .map(|index| parse_f64_attribute(path, node, &format!("{name}{index}")))
                    .collect::<MolResult<Vec<_>>>()
            };
            let geometry = mol_model::VirtualSiteGeometry::LocalFrame {
                origin: weights("wo")?,
                x: weights("wx")?,
                y: weights("wy")?,
                position_nm: [
                    parse_f64_attribute(path, node, "pos1")?,
                    parse_f64_attribute(path, node, "pos2")?,
                    parse_f64_attribute(path, node, "pos3")?,
                ],
            };
            Ok((parents, geometry))
        }
        _ => Err(error(path, node, "unsupported OpenMM virtual-site type")),
    }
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

#[allow(clippy::too_many_arguments)]
fn parse_harmonic_bonds(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    structure: &mut StructureBuilder,
    topology: &mut TopologyBuilder,
    terms: &mut Vec<PotentialTerm>,
    options: &OpenMMReadOptions,
    urey_bradley: bool,
    pending_urey_bradley: &mut Vec<(AtomId, AtomId, Length, f64, String)>,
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
        if urey_bradley {
            pending_urey_bradley.push((
                first,
                second,
                Length::new(distance),
                force_constant,
                force_source(force, "HarmonicBondForce"),
            ));
            continue;
        }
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

fn parse_custom_torsions(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    topology: &mut TopologyBuilder,
    terms: &mut Vec<PotentialTerm>,
    options: &OpenMMReadOptions,
) -> MolResult<bool> {
    validate_force_version(path, force, 3, 3)?;
    let energy = require_attribute(force, "energy", path)?;
    if energy != "k*min(dtheta, 2*pi-dtheta)^2; dtheta = abs(theta-theta0);pi = 3.141593;" {
        return Err(MolError::unsupported(format!(
            "{}: unsupported CustomTorsionForce energy expression",
            path.display()
        )));
    }
    let periodic = parse_bool_attribute(path, force, "usesPeriodic")?.unwrap_or(false);
    let parameters = required_child(path, force, "PerTorsionParameters")?;
    let parameter_nodes = element_children(parameters);
    if parameter_nodes.len() != 2
        || parameter_nodes[0].attribute("name") != Some("k")
        || parameter_nodes[1].attribute("name") != Some("theta0")
    {
        return Err(error(
            path,
            parameters,
            "CustomTorsionForce requires per-torsion parameters k and theta0",
        ));
    }
    for section in ["GlobalParameters", "EnergyParameterDerivatives"] {
        if let Some(node) = optional_child(force, section) {
            if element_children(node).into_iter().next().is_some() {
                return Err(error(
                    path,
                    node,
                    format!("CustomTorsionForce {section} are unsupported"),
                ));
            }
        }
    }
    let torsions = required_child(path, force, "Torsions")?;
    for node in element_children(torsions) {
        if node.tag_name().name() != "Torsion" {
            return Err(error(path, node, "unexpected CustomTorsionForce element"));
        }
        let atoms = [
            particles[parse_particle_index(path, node, "p1", particles.len())?],
            particles[parse_particle_index(path, node, "p2", particles.len())?],
            particles[parse_particle_index(path, node, "p3", particles.len())?],
            particles[parse_particle_index(path, node, "p4", particles.len())?],
        ];
        let force_constant = parse_f64_attribute(path, node, "param1")?;
        let equilibrium = parse_f64_attribute(path, node, "param2")?;
        topology.add_dihedral(atoms, DihedralKind::Improper)?;
        push_term(
            terms,
            PotentialTerm::ImproperHarmonic {
                atoms,
                // The expression has no factor of one half.
                force_constant_kj_per_mol_rad2: 2.0 * force_constant,
                equilibrium: mol_core::Angle::new(equilibrium),
                source: force_source(force, "CustomTorsionForce"),
            },
            options,
        )?;
    }
    Ok(periodic)
}

/// Tabulated torsions as the SDK writes them.
fn parse_tabulated_torsions(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    topology: &mut TopologyBuilder,
    terms: &mut Vec<PotentialTerm>,
    tables: &mut Vec<TorsionTable>,
    options: &OpenMMReadOptions,
) -> MolResult<bool> {
    validate_force_version(path, force, 3, 3)?;
    let periodic = parse_bool_attribute(path, force, "usesPeriodic")?.unwrap_or(false);
    let names = |section: &'static str| -> MolResult<Vec<&str>> {
        Ok(element_children(required_child(path, force, section)?)
            .into_iter()
            .map(|node| node.attribute("name").unwrap_or_default())
            .collect())
    };
    if require_attribute(force, "particles", path)? != "4"
        || names("PerBondParameters")? != ["k"]
        || names("Functions")? != ["c"]
        || !names("GlobalParameters")?.is_empty()
        || !names("EnergyParameterDerivatives")?.is_empty()
    {
        return Err(error(
            path,
            force,
            "CustomCompoundBondForce is read only as a tabulated torsion",
        ));
    }
    let functions = element_children(required_child(path, force, "Functions")?);
    let function = functions[0];
    if function.attribute("type") != Some("Discrete1DFunction") {
        return Err(error(path, function, "expected a Discrete1DFunction"));
    }
    let values = element_children(required_child(path, function, "Values")?)
        .into_iter()
        .map(|node| parse_f64_attribute(path, node, "v"))
        .collect::<MolResult<Vec<_>>>()?;
    let table = table::from_force(require_attribute(force, "energy", path)?, &values)
        .map_err(|problem| error(path, force, problem.to_string()))?;
    let canonical = |atoms: [AtomId; 4]| atoms.min([atoms[3], atoms[2], atoms[1], atoms[0]]);
    let mut known = topology
        .dihedrals
        .iter()
        .filter(|dihedral| dihedral.kind == DihedralKind::Proper)
        .map(|dihedral| canonical(dihedral.atoms))
        .collect::<HashSet<_>>();
    for node in element_children(required_child(path, force, "Bonds")?) {
        if node.tag_name().name() != "Bond" {
            return Err(error(
                path,
                node,
                "unexpected CustomCompoundBondForce element",
            ));
        }
        let mut atoms = [AtomId::from_raw(0); 4];
        for (atom, name) in atoms.iter_mut().zip(["p1", "p2", "p3", "p4"]) {
            *atom = particles[parse_particle_index(path, node, name, particles.len())?];
        }
        if known.insert(canonical(atoms)) {
            topology.add_dihedral(atoms, DihedralKind::Proper)?;
        }
        push_term(
            terms,
            PotentialTerm::DihedralTabulated {
                atoms,
                table: tables.len(),
                scale: parse_f64_attribute(path, node, "param1")?,
                source: force_source(force, "CustomCompoundBondForce"),
            },
            options,
        )?;
    }
    tables.push(table);
    Ok(periodic)
}

fn parse_ryckaert_bellemans(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    topology: &mut TopologyBuilder,
    terms: &mut Vec<PotentialTerm>,
    options: &OpenMMReadOptions,
) -> MolResult<bool> {
    validate_force_version(path, force, 1, 2)?;
    let periodic = parse_bool_attribute(path, force, "usesPeriodic")?.unwrap_or(false);
    let canonical = |atoms: [AtomId; 4]| atoms.min([atoms[3], atoms[2], atoms[1], atoms[0]]);
    let mut known = topology
        .dihedrals
        .iter()
        .filter(|dihedral| dihedral.kind == DihedralKind::Proper)
        .map(|dihedral| canonical(dihedral.atoms))
        .collect::<HashSet<_>>();
    for node in element_children(required_child(path, force, "Torsions")?) {
        if node.tag_name().name() != "Torsion" {
            return Err(error(path, node, "unexpected RBTorsionForce element"));
        }
        let mut atoms = [AtomId::from_raw(0); 4];
        for (atom, name) in atoms.iter_mut().zip(["p1", "p2", "p3", "p4"]) {
            *atom = particles[parse_particle_index(path, node, name, particles.len())?];
        }
        let mut coefficients = [0.0; 6];
        for (value, name) in coefficients
            .iter_mut()
            .zip(["c0", "c1", "c2", "c3", "c4", "c5"])
        {
            *value = parse_f64_attribute(path, node, name)?;
        }
        if known.insert(canonical(atoms)) {
            topology.add_dihedral(atoms, DihedralKind::Proper)?;
        }
        push_term(
            terms,
            PotentialTerm::DihedralRyckaertBellemans {
                atoms,
                coefficients_kj_per_mol: coefficients,
                source: force_source(force, "RBTorsionForce"),
            },
            options,
        )?;
    }
    Ok(periodic)
}

fn parse_position_restraints(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    terms: &mut Vec<PotentialTerm>,
    options: &OpenMMReadOptions,
) -> MolResult<()> {
    validate_force_version(path, force, 1, 1)?;
    let energy = require_attribute(force, "energy", path)?;
    let harmonic = RestraintForm::ALL
        .into_iter()
        .find(|form| form.energy == energy);
    let flat = FlatBottomForm::ALL
        .into_iter()
        .find(|form| form.energy == energy);
    let expected = match (&harmonic, &flat) {
        (Some(form), _) => form.parameters(),
        (_, Some(form)) => form.parameters(),
        (None, None) => {
            return Err(MolError::unsupported(format!(
                "{}: unsupported CustomExternalForce energy expression",
                path.display()
            )))
        }
    };
    let parameters = required_child(path, force, "PerParticleParameters")?;
    let names = element_children(parameters)
        .into_iter()
        .map(|node| node.attribute("name").unwrap_or_default())
        .collect::<Vec<_>>();
    if names != expected {
        return Err(error(
            path,
            parameters,
            format!(
                "CustomExternalForce requires the per-particle parameters {}",
                expected.join(", ")
            ),
        ));
    }
    if let Some(globals) = optional_child(force, "GlobalParameters") {
        if !element_children(globals).is_empty() {
            return Err(error(
                path,
                globals,
                "CustomExternalForce GlobalParameters are unsupported",
            ));
        }
    }
    for node in element_children(required_child(path, force, "Particles")?) {
        if node.tag_name().name() != "Particle" {
            return Err(error(path, node, "unexpected CustomExternalForce element"));
        }
        let atom = particles[parse_particle_index(path, node, "index", particles.len())?];
        let mut values = Vec::with_capacity(names.len());
        for index in 1..=names.len() {
            values.push(parse_f64_attribute(path, node, &format!("param{index}"))?);
        }
        let source = force_source(force, "CustomExternalForce");
        let (action, reference) = values.split_at(names.len() - 3);
        let reference_nm = [reference[0], reference[1], reference[2]];
        let term = if let Some(form) = &harmonic {
            PotentialTerm::PositionRestraint {
                atoms: [atom],
                force_constants_kj_per_mol_nm2: if form.even {
                    [action[0]; 3]
                } else {
                    [action[0], action[1], action[2]]
                },
                reference_nm,
                source,
            }
        } else {
            let axes = match action {
                [_, _, _, x, y, z] if [x, y, z].iter().all(|used| [0.0, 1.0].contains(used)) => {
                    [*x == 1.0, *y == 1.0, *z == 1.0]
                }
                [_, _, _] => [true; 3],
                _ => return Err(error(path, node, "ax, ay, and az must be 0 or 1")),
            };
            if ![1.0, -1.0].contains(&action[2]) {
                return Err(error(path, node, "s must be 1 or -1"));
            }
            PotentialTerm::FlatBottomRestraint {
                atoms: [atom],
                axes,
                radius_nm: action[1],
                inverted: action[2] < 0.0,
                force_constant_kj_per_mol_nm2: action[0],
                reference_nm,
                source,
            }
        };
        push_term(terms, term, options)?;
    }
    Ok(())
}

fn parse_custom_nonbonded(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    options: &OpenMMReadOptions,
) -> MolResult<CustomNonbondedData> {
    validate_force_version(path, force, 3, 3)?;
    if require_attribute(force, "energy", path)?
        != "(a/r6)^2-b/r6; r6=r^6;a=acoef(type1, type2);b=bcoef(type1, type2)"
    {
        return Err(MolError::unsupported(format!(
            "{}: unsupported CustomNonbondedForce energy expression",
            path.display()
        )));
    }
    if parse_bool_attribute(path, force, "useSwitchingFunction")?.unwrap_or(false)
        || parse_bool_attribute(path, force, "useLongRangeCorrection")?.unwrap_or(false)
    {
        return Err(error(
            path,
            force,
            "CustomNonbondedForce switching and long-range correction are unsupported",
        ));
    }
    ensure_only_children(
        path,
        force,
        &[
            "PerParticleParameters",
            "GlobalParameters",
            "ComputedValues",
            "EnergyParameterDerivatives",
            "Particles",
            "Exclusions",
            "Functions",
            "InteractionGroups",
        ],
    )?;
    let parameters = required_child(path, force, "PerParticleParameters")?;
    let parameter_nodes = element_children(parameters);
    if parameter_nodes.len() != 1 || parameter_nodes[0].attribute("name") != Some("type") {
        return Err(error(
            path,
            parameters,
            "CustomNonbondedForce requires one per-particle parameter named type",
        ));
    }
    for section in [
        "GlobalParameters",
        "ComputedValues",
        "EnergyParameterDerivatives",
        "InteractionGroups",
    ] {
        if let Some(node) = optional_child(force, section) {
            if element_children(node).into_iter().next().is_some() {
                return Err(error(
                    path,
                    node,
                    format!("CustomNonbondedForce {section} are unsupported"),
                ));
            }
        }
    }
    let particle_nodes = required_child(path, force, "Particles")?;
    let mut type_indexes = Vec::with_capacity(particles.len());
    for node in element_children(particle_nodes) {
        if node.tag_name().name() != "Particle" {
            return Err(error(
                path,
                node,
                "unexpected CustomNonbondedForce particle element",
            ));
        }
        type_indexes.push(
            usize::try_from(parse_u32_attribute(path, node, "param1")?)
                .map_err(|_| error(path, node, "CustomNonbondedForce type index is too large"))?,
        );
    }
    if type_indexes.len() != particles.len() {
        return Err(error(
            path,
            particle_nodes,
            "CustomNonbondedForce particle count does not match System particles",
        ));
    }
    let type_count = type_indexes
        .iter()
        .copied()
        .max()
        .map_or(0, |index| index + 1);
    if type_count == 0 {
        return Err(error(path, force, "CustomNonbondedForce has no atom types"));
    }
    let exclusions_node = required_child(path, force, "Exclusions")?;
    let mut exclusions = Vec::new();
    for node in element_children(exclusions_node) {
        if node.tag_name().name() != "Exclusion" {
            return Err(error(
                path,
                node,
                "unexpected CustomNonbondedForce exclusion element",
            ));
        }
        let first = parse_particle_index(path, node, "p1", particles.len())?;
        let second = parse_particle_index(path, node, "p2", particles.len())?;
        if first == second {
            return Err(error(
                path,
                node,
                "CustomNonbondedForce exclusion cannot join an atom to itself",
            ));
        }
        exclusions.push([first.min(second), first.max(second)]);
    }
    exclusions.sort_unstable();
    exclusions.dedup();
    let functions = required_child(path, force, "Functions")?;
    let mut coefficients = HashMap::<String, Vec<f64>>::new();
    for node in element_children(functions) {
        if node.tag_name().name() != "Function" {
            return Err(error(
                path,
                node,
                "unexpected CustomNonbondedForce function element",
            ));
        }
        let name = require_attribute(node, "name", path)?;
        if !matches!(name, "acoef" | "bcoef")
            || require_attribute(node, "type", path)? != "Discrete2DFunction"
            || parse_u32_attribute(path, node, "version")? != 1
            || parse_u32_attribute(path, node, "xsize")? as usize != type_count
            || parse_u32_attribute(path, node, "ysize")? as usize != type_count
        {
            return Err(error(
                path,
                node,
                "unsupported CustomNonbondedForce function",
            ));
        }
        let values_node = required_child(path, node, "Values")?;
        let values = element_children(values_node)
            .into_iter()
            .map(|value| {
                if value.tag_name().name() != "Value" {
                    return Err(error(
                        path,
                        value,
                        "unexpected CustomNonbondedForce value element",
                    ));
                }
                parse_f64(path, value, "v", attribute(value, "v", path)?)
            })
            .collect::<MolResult<Vec<_>>>()?;
        if values.len() != type_count * type_count
            || coefficients.insert(name.to_owned(), values).is_some()
        {
            return Err(error(
                path,
                node,
                "invalid or duplicate CustomNonbondedForce coefficient table",
            ));
        }
    }
    let a = coefficients.remove("acoef").ok_or_else(|| {
        error(
            path,
            functions,
            "missing CustomNonbondedForce acoef function",
        )
    })?;
    let b = coefficients.remove("bcoef").ok_or_else(|| {
        error(
            path,
            functions,
            "missing CustomNonbondedForce bcoef function",
        )
    })?;
    check_pair_count(
        path,
        exclusions.len() + type_count * (type_count + 1) / 2,
        options,
    )?;
    Ok(CustomNonbondedData {
        method: parse_u32_attribute(path, force, "method")?,
        cutoff: parse_f64_attribute(path, force, "cutoff")?,
        type_indexes,
        type_count,
        a,
        b,
        exclusions,
    })
}

fn apply_custom_nonbonded(
    path: &Path,
    data: CustomNonbondedData,
    pairwise: &mut PairwiseNonbonded,
    settings: &SimulationSettings,
    options: &OpenMMReadOptions,
) -> MolResult<()> {
    let expected_method = match (settings.boundary, settings.long_range_electrostatics) {
        (BoundaryCondition::NonPeriodic, LongRangeElectrostatics::None) => 0,
        (BoundaryCondition::NonPeriodic, LongRangeElectrostatics::ReactionField) => 1,
        (BoundaryCondition::Periodic, LongRangeElectrostatics::ReactionField) => 2,
        // This force has no PME of its own.
        (BoundaryCondition::Periodic, LongRangeElectrostatics::Pme) => 2,
        _ => {
            return Err(MolError::invalid(format!(
                "{}: unsupported nonbonded method for CustomNonbondedForce",
                path.display()
            )))
        }
    };
    if data.method != expected_method
        || !data.cutoff.is_finite()
        || data.cutoff <= 0.0
        || settings
            .cutoff
            .is_some_and(|cutoff| (cutoff.as_nm() - data.cutoff).abs() > 1.0e-12)
    {
        return Err(MolError::invalid(format!(
            "{}: CustomNonbondedForce method or cutoff disagrees with NonbondedForce",
            path.display()
        )));
    }
    let expected_exclusions = pairwise
        .excluded
        .iter()
        .map(|pair| [pair[0].index(), pair[1].index()])
        .collect::<Vec<_>>();
    if data.exclusions != expected_exclusions {
        return Err(MolError::invalid(format!(
            "{}: CustomNonbondedForce exclusions do not match NonbondedForce exceptions and exclusions",
            path.display()
        )));
    }
    let size = data.type_count;
    let mut table = Vec::with_capacity(size * (size + 1) / 2);
    for high in 0..size {
        for low in 0..=high {
            let index = high * size + low;
            let a = data.a[index];
            let b = data.b[index];
            if !a.is_finite() || !b.is_finite() || a < 0.0 || b < 0.0 {
                return Err(MolError::invalid(format!(
                    "{}: CustomNonbondedForce coefficients must be finite and nonnegative",
                    path.display()
                )));
            }
            let (sigma, epsilon) = if a == 0.0 && b == 0.0 {
                (0.0, 0.0)
            } else if a > 0.0 && b > 0.0 {
                // a = 2 sqrt(epsilon) sigma^6, b = 4 epsilon sigma^6
                ((a * a / b).powf(1.0 / 6.0), (b / (2.0 * a)).powi(2))
            } else {
                return Err(MolError::invalid(format!(
                    "{}: CustomNonbondedForce A/B coefficients must both be positive or both zero",
                    path.display()
                )));
            };
            table.push(LjParameters::new(Length::new(sigma), epsilon));
        }
    }
    check_pair_count(path, expected_exclusions.len() + table.len(), options)?;
    pairwise.type_indexes = data.type_indexes;
    pairwise.type_count = size;
    pairwise.lj = table;
    pairwise.source = "OpenMM NonbondedForce charges and CustomNonbondedForce NBFIX".to_owned();
    Ok(())
}

/// Reads `CMAPTorsionForce`: `Maps/Map[size]/Energy[e]` grids and
/// `Torsions/Torsion[map,a1..a4,b1..b4]`. OpenMM grids start at 0 degrees with
/// psi in the outer index; they are converted to the IR layout.
fn parse_cmap_torsions(
    path: &Path,
    force: Node<'_, '_>,
    particles: &[AtomId],
    terms: &mut Vec<PotentialTerm>,
    grids: &mut Vec<CmapGrid>,
    options: &OpenMMReadOptions,
) -> MolResult<bool> {
    validate_force_version(path, force, 1, 2)?;
    let periodic = parse_bool_attribute(path, force, "usesPeriodic")?.unwrap_or(false);
    let maps = required_child(path, force, "Maps")?;
    let grid_offset = grids.len();
    for node in element_children(maps) {
        if node.tag_name().name() != "Map" {
            return Err(error(path, node, "unexpected CMAPTorsionForce element"));
        }
        let size = usize::try_from(parse_u32_attribute(path, node, "size")?)
            .map_err(|_| error(path, node, "CMAP size is too large"))?;
        let values = element_children(node)
            .into_iter()
            .map(|energy| {
                if energy.tag_name().name() != "Energy" {
                    return Err(error(path, energy, "unexpected CMAPTorsionForce element"));
                }
                parse_f64(path, energy, "e", attribute(energy, "e", path)?)
            })
            .collect::<MolResult<Vec<_>>>()?;
        grids.push(
            CmapGrid::from_openmm_layout(size, &values)
                .map_err(|source| error(path, node, source.to_string()))?,
        );
    }
    let torsions = required_child(path, force, "Torsions")?;
    for node in element_children(torsions) {
        if node.tag_name().name() != "Torsion" {
            return Err(error(path, node, "unexpected CMAPTorsionForce element"));
        }
        let mut indexes = [0_usize; 8];
        for (slot, name) in indexes
            .iter_mut()
            .zip(["a1", "a2", "a3", "a4", "b1", "b2", "b3", "b4"])
        {
            *slot = parse_particle_index(path, node, name, particles.len())?;
        }
        if indexes[4..7] != indexes[1..4] {
            return Err(MolError::unsupported(format!(
                "{}: CMAP torsions must share three atoms between the phi and psi dihedrals",
                path.display()
            )));
        }
        let map = usize::try_from(parse_u32_attribute(path, node, "map")?)
            .map_err(|_| error(path, node, "CMAP map index is too large"))?;
        if grid_offset + map >= grids.len() {
            return Err(error(path, node, "CMAP torsion references a missing map"));
        }
        let atoms = [
            particles[indexes[0]],
            particles[indexes[1]],
            particles[indexes[2]],
            particles[indexes[3]],
            particles[indexes[7]],
        ];
        push_term(
            terms,
            PotentialTerm::Cmap {
                atoms,
                grid: grid_offset + map,
                source: force_source(force, "CMAPTorsionForce"),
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
    let ewald_tolerance = optional_f64_attribute(path, force, "ewaldTolerance")?;
    let alpha = optional_f64_attribute(path, force, "alpha")?.unwrap_or(0.0);
    let nx = optional_u32_attribute(path, force, "nx")?.filter(|value| *value != 0);
    let ny = optional_u32_attribute(path, force, "ny")?.filter(|value| *value != 0);
    let nz = optional_u32_attribute(path, force, "nz")?.filter(|value| *value != 0);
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

    let pme = if method == 4 {
        if !alpha.is_finite() || alpha < 0.0 {
            return Err(error(
                path,
                force,
                "NonbondedForce alpha must be nonnegative",
            ));
        }
        let (beta_per_nm, nx, ny, nz) = if alpha > 0.0 {
            (Some(alpha), nx, ny, nz)
        } else {
            if nx.is_some() || ny.is_some() || nz.is_some() {
                warnings.push("OpenMM ignores PME grid dimensions when alpha is zero".to_owned());
            }
            let tolerance = ewald_tolerance.unwrap_or(0.0005);
            let cutoff_nm = cutoff
                .map(|value| value.as_nm())
                .ok_or_else(|| error(path, force, "OpenMM PME requires a cutoff"))?;
            (
                Some(PmeSettings::beta_from_openmm_tolerance(
                    tolerance, cutoff_nm,
                )?),
                None,
                None,
                None,
            )
        };
        Some(PmeSettings {
            beta_per_nm,
            nx,
            ny,
            nz,
            fourier_spacing_nm: None,
            interpolation_order: Some(5),
        })
    } else {
        None
    };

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
            pme,
            force_switch: ForceSwitch::None,
            lj_potential_switch: potential_switch,
            // OpenMM applies its switching function to Lennard-Jones only.
            coulomb_potential_switch: PotentialSwitch::None,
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
