use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

use mol_core::Frame;
use mol_io::{
    AmberReadOptions, AmberSystemReader, GroReader, GromacsMdp, GromacsReadOptions,
    GromacsTopologyReader, OpenMMReadOptions, OpenMMSystem, OpenMMSystemReader, OpenMMSystemWriter,
    TrajectoryReader,
};
use mol_model::BoundaryCondition;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

const ENERGY_ATOL: f64 = 1.0e-3;
const ENERGY_RTOL: f64 = 1.0e-5;
const FORCE_ATOL: f64 = 1.0e-3;
/// Mixed-precision GROMACS keeps bond lengths to about 6e-9 nm; with force
/// constants near 4.8e5 kJ/(mol nm^2) each bond adds up to about 3e-3 of noise,
/// once from the stored length and once from the computed distance.
const FORCE_ATOL_SINGLE: f64 = 1.0e-2;
const FORCE_RTOL: f64 = 1.0e-4;
const AMBER_KCAL_TO_KJ: f64 = 4.184;
const AMBER_ANGSTROM_TO_NM: f64 = 0.1;
/// Coulomb constant built into AMBER charges (18.2223^2 kcal angstrom / mol) in
/// kJ nm / mol, relative to the CODATA value used by the SDK evaluator.
const AMBER_TO_SDK_COULOMB: f64 =
    18.222_3 * 18.222_3 * AMBER_KCAL_TO_KJ * AMBER_ANGSTROM_TO_NM / 138.935_457_644_076_5;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
enum ValidationStatus {
    Passed,
    Failed,
    Partial,
    Skipped,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct Values {
    energy_kj_per_mol: f64,
    forces_kj_per_mol_nm: Vec<f64>,
}

#[derive(Debug, Clone, Serialize)]
struct Comparison {
    passed: bool,
    energy_abs_error: f64,
    energy_rel_error: f64,
    force_max_abs_error: f64,
    force_max_rel_error: f64,
    first_failure: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
struct CaseReport {
    id: String,
    engine: &'static str,
    status: ValidationStatus,
    reason: Option<String>,
    tool: Option<String>,
    version: Option<String>,
    commands: Vec<String>,
    fixture_sha256: BTreeMap<String, String>,
    reference: Option<Values>,
    external: Option<Values>,
    comparison: Option<Comparison>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Configuration {
    Equilibrium,
    BondStretch,
    DihedralTwist,
    NonbondedApproach,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NegativeControl {
    Charge14Scale,
    DihedralPhase,
    BondForceFactor,
}

impl Configuration {
    const ALL: [Self; 4] = [
        Self::Equilibrium,
        Self::BondStretch,
        Self::DihedralTwist,
        Self::NonbondedApproach,
    ];

    const fn suffix(self) -> &'static str {
        match self {
            Self::Equilibrium => "equilibrium",
            Self::BondStretch => "bond_stretch",
            Self::DihedralTwist => "dihedral_twist",
            Self::NonbondedApproach => "nonbonded_approach",
        }
    }
}

fn apply_configuration(
    loaded: &mut molecular_sdk::LoadedSystem,
    configuration: Configuration,
) -> std::io::Result<()> {
    if configuration == Configuration::Equilibrium {
        return Ok(());
    }
    let frame = loaded
        .coordinates
        .as_mut()
        .ok_or_else(|| std::io::Error::other("configuration source has no coordinates"))?;
    let mut positions = frame.positions().to_vec();
    match configuration {
        Configuration::Equilibrium => {}
        Configuration::BondStretch => {
            let bond = loaded
                .topology
                .bonds
                .first()
                .ok_or_else(|| std::io::Error::other("bond-stretch case has no bond"))?;
            let first = bond.atoms[0].index();
            let second = bond.atoms[1].index();
            let delta = [
                positions[second * 3] - positions[first * 3],
                positions[second * 3 + 1] - positions[first * 3 + 1],
                positions[second * 3 + 2] - positions[first * 3 + 2],
            ];
            let length = (delta[0].powi(2) + delta[1].powi(2) + delta[2].powi(2)).sqrt();
            if length <= 1.0e-12 {
                return Err(std::io::Error::other("bond-stretch bond has zero length"));
            }
            for axis in 0..3 {
                positions[second * 3 + axis] += delta[axis] * 0.02 / length;
            }
        }
        Configuration::DihedralTwist => {
            let dihedral = loaded
                .topology
                .dihedrals
                .iter()
                .find(|dihedral| dihedral.kind == mol_model::DihedralKind::Proper)
                .or_else(|| loaded.topology.dihedrals.first())
                .ok_or_else(|| std::io::Error::other("dihedral-twist case has no dihedral"))?;
            let atoms = dihedral.atoms.map(|atom| atom.index());
            let origin = [
                positions[atoms[1] * 3],
                positions[atoms[1] * 3 + 1],
                positions[atoms[1] * 3 + 2],
            ];
            let axis = [
                positions[atoms[2] * 3] - origin[0],
                positions[atoms[2] * 3 + 1] - origin[1],
                positions[atoms[2] * 3 + 2] - origin[2],
            ];
            let axis_length = (axis[0].powi(2) + axis[1].powi(2) + axis[2].powi(2)).sqrt();
            if axis_length <= 1.0e-12 {
                return Err(std::io::Error::other("dihedral-twist axis has zero length"));
            }
            let unit = [
                axis[0] / axis_length,
                axis[1] / axis_length,
                axis[2] / axis_length,
            ];
            let mut adjacency = vec![Vec::new(); loaded.structure.atoms.len()];
            for bond in &loaded.topology.bonds {
                let first = bond.atoms[0].index();
                let second = bond.atoms[1].index();
                adjacency[first].push(second);
                adjacency[second].push(first);
            }
            let mut side = Vec::new();
            let mut stack = vec![atoms[3]];
            let mut seen = vec![false; loaded.structure.atoms.len()];
            seen[atoms[3]] = true;
            while let Some(atom) = stack.pop() {
                side.push(atom);
                for neighbor in &adjacency[atom] {
                    if (*neighbor == atoms[1] && atom == atoms[2])
                        || (*neighbor == atoms[2] && atom == atoms[1])
                        || seen[*neighbor]
                    {
                        continue;
                    }
                    seen[*neighbor] = true;
                    stack.push(*neighbor);
                }
            }
            let angle = 30.0_f64.to_radians();
            let cosine = angle.cos();
            let sine = angle.sin();
            for atom in side {
                let offset = [
                    positions[atom * 3] - origin[0],
                    positions[atom * 3 + 1] - origin[1],
                    positions[atom * 3 + 2] - origin[2],
                ];
                let dot = offset[0] * unit[0] + offset[1] * unit[1] + offset[2] * unit[2];
                let parallel = [dot * unit[0], dot * unit[1], dot * unit[2]];
                let perpendicular = [
                    offset[0] - parallel[0],
                    offset[1] - parallel[1],
                    offset[2] - parallel[2],
                ];
                let cross = [
                    unit[1] * perpendicular[2] - unit[2] * perpendicular[1],
                    unit[2] * perpendicular[0] - unit[0] * perpendicular[2],
                    unit[0] * perpendicular[1] - unit[1] * perpendicular[0],
                ];
                for component in 0..3 {
                    positions[atom * 3 + component] = origin[component]
                        + parallel[component]
                        + perpendicular[component] * cosine
                        + cross[component] * sine;
                }
            }
        }
        Configuration::NonbondedApproach => {
            let pairwise = loaded
                .hamiltonian
                .pairwise
                .as_ref()
                .ok_or_else(|| std::io::Error::other("nonbonded case has no pairwise model"))?;
            let mut selected = None;
            'pairs: for first in 0..loaded.structure.atoms.len() {
                for second in first + 1..loaded.structure.atoms.len() {
                    let pair = [
                        mol_core::AtomId::from_raw(first as u32),
                        mol_core::AtomId::from_raw(second as u32),
                    ];
                    if pairwise.excluded.binary_search(&pair).is_err() {
                        selected = Some((first, second));
                        break 'pairs;
                    }
                }
            }
            if selected.is_none() {
                if let Some(exception) = loaded.topology.exceptions.first() {
                    let first = exception.first.index();
                    let second = exception.second.index();
                    let (first, second) = if first < second {
                        (first, second)
                    } else {
                        (second, first)
                    };
                    selected = Some((first, second));
                }
            }
            let (first, second) = selected
                .ok_or_else(|| std::io::Error::other("nonbonded case has no included pair"))?;
            let mut best = None;
            for direction in [
                [1.0, 0.0, 0.0],
                [-1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, -1.0, 0.0],
                [0.0, 0.0, 1.0],
                [0.0, 0.0, -1.0],
            ] {
                let candidate = [
                    positions[first * 3] + direction[0] * 0.45,
                    positions[first * 3 + 1] + direction[1] * 0.45,
                    positions[first * 3 + 2] + direction[2] * 0.45,
                ];
                if let Some(cell) = loaded.cell {
                    let fractional = cell.fractional_coordinates(candidate).map_err(|error| {
                        std::io::Error::other(format!("invalid nonbonded candidate: {error}"))
                    })?;
                    if (0..3).any(|axis| {
                        cell.periodicity[axis] == mol_core::Periodicity::Periodic
                            && !(0.0..=1.0).contains(&fractional[axis])
                    }) {
                        continue;
                    }
                }
                let mut clearance = f64::INFINITY;
                for atom in 0..loaded.structure.atoms.len() {
                    if atom == first || atom == second {
                        continue;
                    }
                    let distance = [
                        candidate[0] - positions[atom * 3],
                        candidate[1] - positions[atom * 3 + 1],
                        candidate[2] - positions[atom * 3 + 2],
                    ];
                    clearance = clearance.min(
                        (distance[0].powi(2) + distance[1].powi(2) + distance[2].powi(2)).sqrt(),
                    );
                }
                if best.is_none_or(|(value, _)| clearance > value) {
                    best = Some((clearance, candidate));
                }
            }
            let (_, candidate) = best.ok_or_else(|| {
                std::io::Error::other("nonbonded approach has no in-cell candidate")
            })?;
            positions[second * 3..second * 3 + 3].copy_from_slice(&candidate);
        }
    }
    frame
        .set_positions(positions)
        .map_err(|error| std::io::Error::other(error.to_string()))
}

fn round_frame_to_gro(frame: &mut Frame) -> std::io::Result<()> {
    let positions = frame
        .positions()
        .iter()
        .map(|value| (*value * 1000.0).round() / 1000.0)
        .collect();
    frame
        .set_positions(positions)
        .map_err(|error| std::io::Error::other(error.to_string()))
}

#[derive(Debug, Clone, Serialize)]
struct ValidationReport {
    schema_version: u32,
    status: ValidationStatus,
    cases: Vec<CaseReport>,
    untested: Vec<String>,
}

pub fn run(root: &Path, output: Option<&Path>, require_all: bool) -> std::io::Result<()> {
    let mut cases = vec![
        run_amber(root),
        run_gromacs(root, &GROMACS_CHAIN),
        run_gromacs(root, &GROMACS_SOLVATED),
        run_openmm(root, &OPENMM_CHAIN),
        run_openmm(root, &OPENMM_SOLVATED),
        run_openmm_writer_amber(root),
        run_openmm_writer_solvated(root),
    ];
    for configuration in Configuration::ALL {
        cases.push(run_openmm_conversion_amber(root, configuration));
        cases.push(run_gromacs_conversion_amber(root, configuration));
        cases.push(run_gromacs_to_openmm_chain(root, configuration));
        cases.push(run_openmm_to_gromacs_chain(root, configuration));
        cases.push(run_gromacs_to_amber_alanine(root, configuration));
        cases.push(run_openmm_to_amber_alanine(root, configuration));
    }
    cases.push(run_negative_control(root, NegativeControl::Charge14Scale));
    cases.push(run_negative_control(root, NegativeControl::DihedralPhase));
    cases.push(run_negative_control(root, NegativeControl::BondForceFactor));
    let status = overall_status(&cases);
    let report = ValidationReport {
        schema_version: 1,
        status,
        cases,
        untested: vec![
            "broader CLI conversion acceptance".to_owned(),
            "PME, switching, constraints, and virtual-site force propagation".to_owned(),
        ],
    };
    let output = output
        .map(Path::to_path_buf)
        .unwrap_or_else(|| root.join("target/engine-validation.json"));
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }
    let json = serde_json::to_string_pretty(&report)
        .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error))?;
    fs::write(&output, format!("{json}\n"))?;
    let markdown_path = output.with_extension("md");
    fs::write(&markdown_path, render_markdown(&report))?;
    println!("validation status: {:?}", report.status);
    println!("json report: {}", output.display());
    println!("markdown report: {}", markdown_path.display());

    if report
        .cases
        .iter()
        .any(|case| case.status == ValidationStatus::Failed)
    {
        return Err(std::io::Error::other(
            "one or more engine comparisons failed",
        ));
    }
    if require_all && report.status != ValidationStatus::Passed {
        return Err(std::io::Error::other(
            "--require-all was set but not every engine case passed",
        ));
    }
    Ok(())
}

fn overall_status(cases: &[CaseReport]) -> ValidationStatus {
    if cases
        .iter()
        .any(|case| case.status == ValidationStatus::Failed)
    {
        ValidationStatus::Failed
    } else if cases
        .iter()
        .all(|case| case.status == ValidationStatus::Skipped)
    {
        ValidationStatus::Skipped
    } else if cases
        .iter()
        .any(|case| case.status == ValidationStatus::Skipped)
    {
        ValidationStatus::Partial
    } else {
        ValidationStatus::Passed
    }
}

fn run_amber(root: &Path) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/amber/ala-dipeptide.prmtop",
            "ala-dipeptide.prmtop",
        ),
        (
            "tests/fixtures/amber/ala-dipeptide.inpcrd",
            "ala-dipeptide.inpcrd",
        ),
    ];
    let mut case = base_case("amber_ala_dipeptide", "AMBER", &fixtures, root);
    let reference = match AmberSystemReader::read_paths(
        root.join("tests/fixtures/amber/ala-dipeptide.prmtop"),
        root.join("tests/fixtures/amber/ala-dipeptide.inpcrd"),
        AmberReadOptions::default(),
    ) {
        Ok(mut system) => {
            // The engines define the electrostatic constant differently; evaluate the
            // SDK terms with AMBER's so that the comparison tests the parsed parameters.
            if let Some(pairwise) = &mut system.topology.hamiltonian.pairwise {
                for charge in &mut pairwise.charges_e {
                    *charge *= AMBER_TO_SDK_COULOMB.sqrt();
                }
            }
            for term in &mut system.topology.hamiltonian.terms {
                if let mol_model::PotentialTerm::NonbondedCoulomb {
                    charge_product_e2, ..
                } = term
                {
                    *charge_product_e2 *= AMBER_TO_SDK_COULOMB;
                }
            }
            match system
                .topology
                .hamiltonian
                .evaluate_reference(system.coordinates.frame.positions())
            {
                Ok(value) => value,
                Err(error) => {
                    return fail_case(
                        &mut case,
                        format!("SDK reference evaluation failed: {error}"),
                    )
                }
            }
        }
        Err(error) => return fail_case(&mut case, format!("SDK fixture load failed: {error}")),
    };
    case.reference = Some(Values {
        energy_kj_per_mol: reference.energy_kj_per_mol,
        forces_kj_per_mol_nm: reference.forces_kj_per_mol_nm,
    });
    let Some(tool) = find_executable("sander").or_else(|| find_executable("pmemd")) else {
        return skip_case(&mut case, "neither sander nor pmemd was found in PATH");
    };
    case.tool = Some(tool.display().to_string());
    case.version = best_effort_version(&tool);
    match amber_external(root, &tool, &mut case.commands) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

struct GromacsFixture {
    id: &'static str,
    topology: &'static str,
    includes: &'static [&'static str],
    settings: &'static str,
    coordinates: &'static str,
}

const GROMACS_CHAIN: GromacsFixture = GromacsFixture {
    id: "gromacs_chain",
    topology: "system.top",
    includes: &["forcefield.itp", "molecules.itp"],
    settings: "validation.mdp",
    coordinates: "validation.gro",
};
const GROMACS_SOLVATED: GromacsFixture = GromacsFixture {
    id: "gromacs_solvated",
    topology: "solvated.top",
    includes: &[],
    settings: "solvated.mdp",
    coordinates: "solvated.gro",
};

impl GromacsFixture {
    fn files(&self) -> Vec<&'static str> {
        [self.topology, self.settings, self.coordinates]
            .into_iter()
            .chain(self.includes.iter().copied())
            .collect()
    }
}

fn run_gromacs(root: &Path, fixture: &GromacsFixture) -> CaseReport {
    let paths = fixture
        .files()
        .into_iter()
        .map(|name| (format!("tests/fixtures/gromacs/{name}"), name))
        .collect::<Vec<_>>();
    let fixtures = paths
        .iter()
        .map(|(path, name)| (path.as_str(), *name))
        .collect::<Vec<_>>();
    let mut case = base_case(fixture.id, "GROMACS", &fixtures, root);
    let reference = match gromacs_reference(root, fixture) {
        Ok(value) => value,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    case.reference = Some(reference);
    let Some(tool) = find_executable("gmx") else {
        return skip_case(&mut case, "gmx was not found in PATH");
    };
    case.tool = Some(tool.display().to_string());
    case.version = best_effort_version(&tool);
    let expected_forces = case
        .reference
        .as_ref()
        .map_or(0, |reference| reference.forces_kj_per_mol_nm.len());
    match gromacs_external(root, &tool, fixture, expected_forces, &mut case.commands) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

struct OpenMmFixture {
    id: &'static str,
    system: &'static str,
    coordinates: &'static str,
}

const OPENMM_CHAIN: OpenMmFixture = OpenMmFixture {
    id: "openmm_chain",
    system: "nonperiodic-system.xml",
    coordinates: "validation-coordinates.txt",
};
const OPENMM_SOLVATED: OpenMmFixture = OpenMmFixture {
    id: "openmm_solvated",
    system: "solvated-system.xml",
    coordinates: "solvated-coordinates.txt",
};

fn run_openmm(root: &Path, fixture: &OpenMmFixture) -> CaseReport {
    let system = format!("tests/fixtures/openmm/{}", fixture.system);
    let coordinates = format!("tests/fixtures/openmm/{}", fixture.coordinates);
    let fixtures = [
        (system.as_str(), fixture.system),
        (coordinates.as_str(), fixture.coordinates),
    ];
    let mut case = base_case(fixture.id, "OpenMM", &fixtures, root);
    let reference = match openmm_reference(root, fixture) {
        Ok(value) => value,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    case.reference = Some(reference);
    let Some(prefix) = find_openmm_prefix() else {
        return skip_case(
            &mut case,
            "no OpenMM installation (include/OpenMM.h and lib/) was found via OPENMM_DIR or PATH",
        );
    };
    case.tool = Some(prefix.display().to_string());
    match openmm_external(root, &prefix, fixture, &mut case) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn run_openmm_writer_amber(root: &Path) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/amber/ala-dipeptide.prmtop",
            "ala-dipeptide.prmtop",
        ),
        (
            "tests/fixtures/amber/ala-dipeptide.inpcrd",
            "ala-dipeptide.inpcrd",
        ),
    ];
    let mut case = base_case("openmm_writer_amber_alanine", "OpenMM", &fixtures, root);
    let amber = match AmberSystemReader::read_paths(
        root.join("tests/fixtures/amber/ala-dipeptide.prmtop"),
        root.join("tests/fixtures/amber/ala-dipeptide.inpcrd"),
        AmberReadOptions::default(),
    ) {
        Ok(system) => system,
        Err(error) => return fail_case(&mut case, format!("SDK AMBER load failed: {error}")),
    };
    let mut system = OpenMMSystem {
        structure: amber.topology.structure,
        topology: amber.topology.topology,
        hamiltonian: amber.topology.hamiltonian,
        cell: amber.topology.cell,
        warnings: Vec::new(),
        force_types: Vec::new(),
    };
    system.hamiltonian.settings.boundary = BoundaryCondition::NonPeriodic;
    system.hamiltonian.settings.long_range_electrostatics =
        mol_model::LongRangeElectrostatics::None;
    system.hamiltonian.settings.cutoff = None;
    let positions = amber.coordinates.frame.positions();
    let reference = match system.hamiltonian.evaluate_reference(positions) {
        Ok(value) => value,
        Err(error) => {
            return fail_case(
                &mut case,
                format!("SDK writer source evaluation failed: {error}"),
            )
        }
    };
    case.reference = Some(Values {
        energy_kj_per_mol: reference.energy_kj_per_mol,
        forces_kj_per_mol_nm: reference.forces_kj_per_mol_nm,
    });
    let Some(prefix) = find_openmm_prefix() else {
        return skip_case(
            &mut case,
            "no OpenMM installation (include/OpenMM.h and lib/) was found via OPENMM_DIR or PATH",
        );
    };
    case.tool = Some(prefix.display().to_string());
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let xml = temp.path().join("written.xml");
    if let Err(error) = OpenMMSystemWriter::write_path(&xml, &system) {
        return fail_case(&mut case, format!("SDK OpenMM write failed: {error}"));
    }
    let coordinates = temp.path().join("coordinates.txt");
    if let Err(error) = write_openmm_coordinates(&coordinates, positions) {
        return fail_case(&mut case, error.to_string());
    }
    match openmm_external_paths(root, &prefix, &xml, &coordinates, &mut case) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn run_openmm_writer_solvated(root: &Path) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/openmm/solvated-system.xml",
            "solvated-system.xml",
        ),
        (
            "tests/fixtures/openmm/solvated-coordinates.txt",
            "solvated-coordinates.txt",
        ),
    ];
    let mut case = base_case("openmm_writer_solvated", "OpenMM", &fixtures, root);
    let system = match OpenMMSystemReader::read_path(
        root.join("tests/fixtures/openmm/solvated-system.xml"),
        OpenMMReadOptions::default(),
    ) {
        Ok(system) => system,
        Err(error) => return fail_case(&mut case, format!("SDK OpenMM load failed: {error}")),
    };
    let coordinates = root.join("tests/fixtures/openmm/solvated-coordinates.txt");
    let positions = match read_openmm_coordinates(&coordinates, system.structure.atoms.len()) {
        Ok(positions) => positions,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let Some(cell) = system.cell else {
        return fail_case(&mut case, "solvated OpenMM fixture has no cell");
    };
    let reference = match system
        .hamiltonian
        .evaluate_reference_in_cell(&positions, &cell)
    {
        Ok(value) => value,
        Err(error) => {
            return fail_case(
                &mut case,
                format!("SDK writer source evaluation failed: {error}"),
            )
        }
    };
    case.reference = Some(Values {
        energy_kj_per_mol: reference.energy_kj_per_mol,
        forces_kj_per_mol_nm: reference.forces_kj_per_mol_nm,
    });
    let Some(prefix) = find_openmm_prefix() else {
        return skip_case(
            &mut case,
            "no OpenMM installation (include/OpenMM.h and lib/) was found via OPENMM_DIR or PATH",
        );
    };
    case.tool = Some(prefix.display().to_string());
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let xml = temp.path().join("written.xml");
    if let Err(error) = OpenMMSystemWriter::write_path(&xml, &system) {
        return fail_case(&mut case, format!("SDK OpenMM write failed: {error}"));
    }
    match openmm_external_paths(root, &prefix, &xml, &coordinates, &mut case) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn run_openmm_conversion_amber(root: &Path, configuration: Configuration) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/amber/ala-dipeptide.prmtop",
            "ala-dipeptide.prmtop",
        ),
        (
            "tests/fixtures/amber/ala-dipeptide.inpcrd",
            "ala-dipeptide.inpcrd",
        ),
    ];
    let mut case = base_case(
        format!("openmm_conversion_amber_alanine_{}", configuration.suffix()),
        "OpenMM",
        &fixtures,
        root,
    );
    let mut loaded = match molecular_sdk::load_system(
        &root.join("tests/fixtures/amber/ala-dipeptide.prmtop"),
        Some(&root.join("tests/fixtures/amber/ala-dipeptide.inpcrd")),
        &molecular_sdk::SystemLoadOptions::default(),
    ) {
        Ok(system) => system,
        Err(error) => return fail_case(&mut case, format!("SDK AMBER load failed: {error}")),
    };
    if let Err(error) = apply_configuration(&mut loaded, configuration) {
        return fail_case(&mut case, error.to_string());
    }
    let prepared = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::OpenMmSystemXml,
        &molecular_sdk::ConversionOptions {
            policy: molecular_sdk::ConversionPolicy::default()
                .allow_loss(molecular_sdk::LossKind::StructuralMetadata)
                .allow_loss(molecular_sdk::LossKind::BondOrders)
                .allow_loss(molecular_sdk::LossKind::DihedralKind),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK conversion plan failed: {error}")),
    };
    if !prepared.plan.execution_ready {
        return fail_case(&mut case, "SDK conversion plan is not execution ready");
    }
    let Some(coordinates) = prepared.loaded.coordinates.as_ref() else {
        return fail_case(&mut case, "AMBER fixture has no coordinates");
    };
    let positions = coordinates.positions();
    let reference = match prepared.loaded.hamiltonian.evaluate_reference(positions) {
        Ok(value) => value,
        Err(error) => {
            return fail_case(
                &mut case,
                format!("SDK conversion source evaluation failed: {error}"),
            )
        }
    };
    case.reference = Some(Values {
        energy_kj_per_mol: reference.energy_kj_per_mol,
        forces_kj_per_mol_nm: reference.forces_kj_per_mol_nm,
    });
    let Some(prefix) = find_openmm_prefix() else {
        return skip_case(
            &mut case,
            "no OpenMM installation (include/OpenMM.h and lib/) was found via OPENMM_DIR or PATH",
        );
    };
    case.tool = Some(prefix.display().to_string());
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let xml = temp.path().join("converted.xml");
    if let Err(error) = molecular_sdk::write_prepared_system(&prepared, &xml, None, None) {
        return fail_case(&mut case, format!("SDK conversion write failed: {error}"));
    }
    let coordinates = temp.path().join("coordinates.txt");
    if let Err(error) = write_openmm_coordinates(&coordinates, positions) {
        return fail_case(&mut case, error.to_string());
    }
    match openmm_external_paths(root, &prefix, &xml, &coordinates, &mut case) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn run_gromacs_conversion_amber(root: &Path, configuration: Configuration) -> CaseReport {
    let fixtures = [
        ("tests/fixtures/amber/chain.prmtop", "chain.prmtop"),
        ("tests/fixtures/amber/chain.inpcrd", "chain.inpcrd"),
    ];
    let mut case = base_case(
        format!("gromacs_conversion_amber_chain_{}", configuration.suffix()),
        "GROMACS",
        &fixtures,
        root,
    );
    let mut loaded = match molecular_sdk::load_system(
        &root.join("tests/fixtures/amber/chain.prmtop"),
        Some(&root.join("tests/fixtures/amber/chain.inpcrd")),
        &molecular_sdk::SystemLoadOptions::default(),
    ) {
        Ok(system) => system,
        Err(error) => return fail_case(&mut case, format!("SDK AMBER load failed: {error}")),
    };
    if let Err(error) = apply_configuration(&mut loaded, configuration) {
        return fail_case(&mut case, error.to_string());
    }
    let prepared = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::GromacsTopology,
        &molecular_sdk::ConversionOptions {
            policy: molecular_sdk::ConversionPolicy::default()
                .allow_loss(molecular_sdk::LossKind::BondOrders)
                .allow_loss(molecular_sdk::LossKind::CoordinateMetadata),
            gromacs_method: Some(molecular_sdk::GromacsMethod::Cutoff),
            cutoff_nm: Some(0.9),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK conversion plan failed: {error}")),
    };
    if !prepared.plan.execution_ready {
        return fail_case(&mut case, "SDK conversion plan is not execution ready");
    }
    let Some(tool) = find_executable("gmx") else {
        return skip_case(&mut case, "gmx was not found in PATH");
    };
    case.tool = Some(tool.display().to_string());
    case.version = best_effort_version(&tool);
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let topology = temp.path().join("converted.top");
    let coordinates = temp.path().join("converted.gro");
    let settings = temp.path().join("converted.mdp");
    if let Err(error) = molecular_sdk::write_prepared_system(
        &prepared,
        &topology,
        Some(&coordinates),
        Some(&settings),
    ) {
        return fail_case(&mut case, format!("SDK conversion write failed: {error}"));
    }
    let file = match File::open(&coordinates) {
        Ok(file) => file,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let mut reader = GroReader::new(BufReader::new(file));
    let mut frame = Frame::empty();
    if let Err(error) = reader.read_into(&mut frame) {
        return fail_case(&mut case, format!("SDK converted GRO load failed: {error}"));
    }
    let Some(cell) = frame.cell() else {
        return fail_case(&mut case, "converted GRO has no cell");
    };
    let positions = frame.positions().to_vec();
    let reference = match prepared
        .loaded
        .hamiltonian
        .evaluate_reference_in_cell(&positions, cell)
    {
        Ok(value) => value,
        Err(error) => {
            return fail_case(
                &mut case,
                format!("SDK conversion source evaluation failed: {error}"),
            )
        }
    };
    let expected_forces = reference.forces_kj_per_mol_nm.len();
    case.reference = Some(Values {
        energy_kj_per_mol: reference.energy_kj_per_mol,
        forces_kj_per_mol_nm: reference.forces_kj_per_mol_nm,
    });
    match gromacs_external_paths(
        &tool,
        &topology,
        &coordinates,
        &settings,
        expected_forces,
        &mut case.commands,
    ) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn periodic_alanine(root: &Path) -> std::io::Result<molecular_sdk::LoadedSystem> {
    let mut loaded = molecular_sdk::load_system(
        &root.join("tests/fixtures/amber/ala-dipeptide.prmtop"),
        Some(&root.join("tests/fixtures/amber/ala-dipeptide.inpcrd")),
        &molecular_sdk::SystemLoadOptions::default(),
    )
    .map_err(|error| std::io::Error::other(format!("SDK AMBER load failed: {error}")))?;
    let cell = mol_core::Cell::orthogonal([3.0; 3], [mol_core::Periodicity::Periodic; 3])
        .map_err(|error| std::io::Error::other(error.to_string()))?;
    loaded.cell = Some(cell);
    loaded
        .coordinates
        .as_mut()
        .ok_or_else(|| std::io::Error::other("AMBER fixture has no coordinates"))?
        .set_cell(Some(cell))
        .map_err(|error| std::io::Error::other(error.to_string()))?;
    Ok(loaded)
}

fn openmm_chain_loaded(root: &Path) -> std::io::Result<molecular_sdk::LoadedSystem> {
    let system = OpenMMSystemReader::read_path(
        root.join("tests/fixtures/openmm/nonperiodic-system.xml"),
        OpenMMReadOptions::default(),
    )
    .map_err(|error| std::io::Error::other(format!("SDK OpenMM load failed: {error}")))?;
    let positions = read_openmm_coordinates(
        &root.join("tests/fixtures/openmm/validation-coordinates.txt"),
        system.structure.atoms.len(),
    )?;
    let frame = Frame::new(positions)
        .map_err(|error| std::io::Error::other(format!("SDK OpenMM frame failed: {error}")))?;
    Ok(molecular_sdk::LoadedSystem {
        source: molecular_sdk::SystemFormat::OpenMmSystemXml,
        structure: system.structure,
        topology: system.topology,
        hamiltonian: system.hamiltonian,
        cell: system.cell,
        coordinates: Some(frame),
        warnings: system.warnings,
    })
}

fn conversion_policy() -> molecular_sdk::ConversionPolicy {
    molecular_sdk::ConversionPolicy::default().allow_losses([
        molecular_sdk::LossKind::StructuralMetadata,
        molecular_sdk::LossKind::FormalCharges,
        molecular_sdk::LossKind::BondOrders,
        molecular_sdk::LossKind::DihedralKind,
        molecular_sdk::LossKind::Constraints,
        molecular_sdk::LossKind::VirtualSites,
        molecular_sdk::LossKind::RunSettings,
        molecular_sdk::LossKind::UnknownRunSettings,
        molecular_sdk::LossKind::NonbondedCombinationRule,
        molecular_sdk::LossKind::NonbondedScaling,
        molecular_sdk::LossKind::TopologyClassification,
        molecular_sdk::LossKind::CellOrientation,
        molecular_sdk::LossKind::CoordinateMetadata,
        molecular_sdk::LossKind::Coordinates,
    ])
}

fn amber_reference(hamiltonian: &mol_model::Hamiltonian, frame: &Frame) -> std::io::Result<Values> {
    let evaluate =
        |hamiltonian: &mol_model::Hamiltonian| -> std::io::Result<mol_model::ReferenceEvaluation> {
            if hamiltonian.settings.boundary == BoundaryCondition::Periodic {
                let cell = frame
                    .cell()
                    .ok_or_else(|| std::io::Error::other("periodic AMBER reference has no cell"))?;
                hamiltonian
                    .evaluate_reference_in_cell(frame.positions(), cell)
                    .map_err(|error| std::io::Error::other(error.to_string()))
            } else {
                hamiltonian
                    .evaluate_reference(frame.positions())
                    .map_err(|error| std::io::Error::other(error.to_string()))
            }
        };
    let mut amber = hamiltonian.clone();
    if let Some(pairwise) = &mut amber.pairwise {
        for charge in &mut pairwise.charges_e {
            *charge *= AMBER_TO_SDK_COULOMB.sqrt();
        }
    }
    for term in &mut amber.terms {
        if let mol_model::PotentialTerm::NonbondedCoulomb {
            charge_product_e2, ..
        } = term
        {
            *charge_product_e2 *= AMBER_TO_SDK_COULOMB;
        }
    }
    let value = evaluate(&amber)?;
    Ok(Values {
        energy_kj_per_mol: value.energy_kj_per_mol,
        forces_kj_per_mol_nm: value.forces_kj_per_mol_nm,
    })
}

fn run_gromacs_to_openmm_chain(root: &Path, configuration: Configuration) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/openmm/nonperiodic-system.xml",
            "nonperiodic-system.xml",
        ),
        (
            "tests/fixtures/openmm/validation-coordinates.txt",
            "validation-coordinates.txt",
        ),
    ];
    let mut case = base_case(
        format!("gromacs_to_openmm_chain_{}", configuration.suffix()),
        "OpenMM",
        &fixtures,
        root,
    );
    let Some(gmx) = find_executable("gmx") else {
        return skip_case(&mut case, "gmx was not found in PATH");
    };
    let Some(prefix) = find_openmm_prefix() else {
        return skip_case(
            &mut case,
            "no OpenMM installation (include/OpenMM.h and lib/) was found via OPENMM_DIR or PATH",
        );
    };
    case.tool = Some(prefix.display().to_string());
    let mut loaded = match openmm_chain_loaded(root) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    if let Err(error) = apply_configuration(&mut loaded, configuration) {
        return fail_case(&mut case, error.to_string());
    }
    let cell = match mol_core::Cell::orthogonal([3.0; 3], [mol_core::Periodicity::Periodic; 3]) {
        Ok(cell) => cell,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    loaded.cell = Some(cell);
    if let Some(frame) = &mut loaded.coordinates {
        if let Err(error) = frame.set_cell(Some(cell)) {
            return fail_case(&mut case, error.to_string());
        }
    }
    loaded.hamiltonian.settings.boundary = BoundaryCondition::Periodic;
    loaded.hamiltonian.settings.long_range_electrostatics =
        mol_model::LongRangeElectrostatics::Cutoff;
    loaded.hamiltonian.settings.cutoff = Some(mol_core::Length::new(1.4));
    loaded.hamiltonian.settings.force_switch = mol_model::ForceSwitch::None;
    loaded.hamiltonian.settings.lj_potential_switch = mol_model::PotentialSwitch::None;
    loaded.hamiltonian.settings.coulomb_potential_switch = mol_model::PotentialSwitch::None;
    loaded.hamiltonian.settings.switch_distance = None;
    loaded.hamiltonian.settings.dielectric_constant = Some(1.0);
    loaded
        .hamiltonian
        .settings
        .reaction_field_dielectric_constant = None;
    let gromacs = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::GromacsTopology,
        &molecular_sdk::ConversionOptions {
            policy: conversion_policy(),
            gromacs_method: Some(molecular_sdk::GromacsMethod::Cutoff),
            cutoff_nm: Some(1.4),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK GROMACS plan failed: {error}")),
    };
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let top = temp.path().join("source.top");
    let gro = temp.path().join("source.gro");
    let mdp = temp.path().join("source.mdp");
    if let Err(error) = molecular_sdk::write_prepared_system(&gromacs, &top, Some(&gro), Some(&mdp))
    {
        return fail_case(&mut case, format!("SDK GROMACS write failed: {error}"));
    }
    let mut loaded = match molecular_sdk::load_system(
        &top,
        Some(&gro),
        &molecular_sdk::SystemLoadOptions {
            mdp: Some(mdp.clone()),
            ..molecular_sdk::SystemLoadOptions::default()
        },
    ) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, format!("SDK GROMACS load failed: {error}")),
    };
    let Some(frame) = loaded.coordinates.as_ref() else {
        return fail_case(&mut case, "GROMACS source has no coordinates");
    };
    let positions = frame.positions().to_vec();
    let source = match gromacs_external_paths(
        &gmx,
        &top,
        &gro,
        &mdp,
        loaded.structure.atoms.len() * 3,
        &mut case.commands,
    ) {
        Ok(value) => value,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    case.reference = Some(source);
    // The 1.4 nm cutoff covers every pair in this small system and no periodic
    // image, so the source GROMACS single point is also an OpenMM NoCutoff case.
    loaded.cell = None;
    if let Some(frame) = &mut loaded.coordinates {
        if let Err(error) = frame.set_cell(None) {
            return fail_case(&mut case, error.to_string());
        }
    }
    loaded.hamiltonian.settings.boundary = BoundaryCondition::NonPeriodic;
    loaded.hamiltonian.settings.long_range_electrostatics =
        mol_model::LongRangeElectrostatics::None;
    loaded.hamiltonian.settings.cutoff = None;
    loaded.hamiltonian.settings.force_switch = mol_model::ForceSwitch::None;
    loaded.hamiltonian.settings.lj_potential_switch = mol_model::PotentialSwitch::None;
    loaded.hamiltonian.settings.coulomb_potential_switch = mol_model::PotentialSwitch::None;
    loaded.hamiltonian.settings.switch_distance = None;
    loaded.hamiltonian.settings.dielectric_constant = None;
    loaded
        .hamiltonian
        .settings
        .reaction_field_dielectric_constant = None;
    let prepared = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::OpenMmSystemXml,
        &molecular_sdk::ConversionOptions {
            policy: conversion_policy(),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK OpenMM plan failed: {error}")),
    };
    if !prepared.plan.execution_ready {
        return fail_case(&mut case, "SDK OpenMM plan is not execution ready");
    }
    let xml = temp.path().join("converted.xml");
    if let Err(error) = molecular_sdk::write_prepared_system(&prepared, &xml, None, None) {
        return fail_case(&mut case, format!("SDK OpenMM write failed: {error}"));
    }
    let coordinates = temp.path().join("coordinates.txt");
    if let Err(error) = write_openmm_coordinates(&coordinates, &positions) {
        return fail_case(&mut case, error.to_string());
    }
    match openmm_external_paths(root, &prefix, &xml, &coordinates, &mut case) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn run_openmm_to_gromacs_chain(root: &Path, configuration: Configuration) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/openmm/nonperiodic-system.xml",
            "nonperiodic-system.xml",
        ),
        (
            "tests/fixtures/openmm/validation-coordinates.txt",
            "validation-coordinates.txt",
        ),
    ];
    let mut case = base_case(
        format!("openmm_to_gromacs_chain_{}", configuration.suffix()),
        "GROMACS",
        &fixtures,
        root,
    );
    let Some(tool) = find_executable("gmx") else {
        return skip_case(&mut case, "gmx was not found in PATH");
    };
    let Some(prefix) = find_openmm_prefix() else {
        return skip_case(
            &mut case,
            "no OpenMM installation (include/OpenMM.h and lib/) was found via OPENMM_DIR or PATH",
        );
    };
    case.tool = Some(tool.display().to_string());
    case.version = best_effort_version(&tool);
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let mut loaded = match openmm_chain_loaded(root) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, format!("SDK OpenMM load failed: {error}")),
    };
    if let Err(error) = apply_configuration(&mut loaded, configuration) {
        return fail_case(&mut case, error.to_string());
    }
    if let Some(frame) = &mut loaded.coordinates {
        if let Err(error) = round_frame_to_gro(frame) {
            return fail_case(&mut case, error.to_string());
        }
    }
    let source_system = root.join("tests/fixtures/openmm/nonperiodic-system.xml");
    let source_coordinates = temp.path().join("source-coordinates.txt");
    let Some(source_frame) = loaded.coordinates.as_ref() else {
        return fail_case(&mut case, "OpenMM source has no coordinates");
    };
    if let Err(error) = write_openmm_coordinates(&source_coordinates, source_frame.positions()) {
        return fail_case(&mut case, error.to_string());
    }
    let source = match openmm_external_paths(
        root,
        &prefix,
        &source_system,
        &source_coordinates,
        &mut case,
    ) {
        Ok(value) => value,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let expected_forces = source.forces_kj_per_mol_nm.len();
    case.reference = Some(source);
    // Match the source NoCutoff single point with a GROMACS cutoff that covers
    // every pair and no periodic image in this small validation system.
    let cell = match mol_core::Cell::orthogonal([3.0; 3], [mol_core::Periodicity::Periodic; 3]) {
        Ok(cell) => cell,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    loaded.cell = Some(cell);
    if let Some(frame) = &mut loaded.coordinates {
        if let Err(error) = frame.set_cell(Some(cell)) {
            return fail_case(&mut case, error.to_string());
        }
    }
    loaded.hamiltonian.settings.boundary = BoundaryCondition::Periodic;
    loaded.hamiltonian.settings.long_range_electrostatics =
        mol_model::LongRangeElectrostatics::Cutoff;
    loaded.hamiltonian.settings.cutoff = Some(mol_core::Length::new(1.4));
    loaded.hamiltonian.settings.force_switch = mol_model::ForceSwitch::None;
    loaded.hamiltonian.settings.lj_potential_switch = mol_model::PotentialSwitch::None;
    loaded.hamiltonian.settings.coulomb_potential_switch = mol_model::PotentialSwitch::None;
    loaded.hamiltonian.settings.switch_distance = None;
    loaded.hamiltonian.settings.dielectric_constant = Some(1.0);
    loaded
        .hamiltonian
        .settings
        .reaction_field_dielectric_constant = None;
    let prepared = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::GromacsTopology,
        &molecular_sdk::ConversionOptions {
            policy: conversion_policy(),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK GROMACS plan failed: {error}")),
    };
    if !prepared.plan.execution_ready {
        return fail_case(&mut case, "SDK GROMACS plan is not execution ready");
    }
    let top = temp.path().join("converted.top");
    let converted_gro = temp.path().join("converted.gro");
    let mdp = temp.path().join("converted.mdp");
    if let Err(error) =
        molecular_sdk::write_prepared_system(&prepared, &top, Some(&converted_gro), Some(&mdp))
    {
        return fail_case(&mut case, format!("SDK GROMACS write failed: {error}"));
    }
    match gromacs_external_paths(
        &tool,
        &top,
        &converted_gro,
        &mdp,
        expected_forces,
        &mut case.commands,
    ) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn run_gromacs_to_amber_alanine(root: &Path, configuration: Configuration) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/amber/ala-dipeptide.prmtop",
            "ala-dipeptide.prmtop",
        ),
        (
            "tests/fixtures/amber/ala-dipeptide.inpcrd",
            "ala-dipeptide.inpcrd",
        ),
    ];
    let mut case = base_case(
        format!("gromacs_to_amber_alanine_{}", configuration.suffix()),
        "AMBER",
        &fixtures,
        root,
    );
    let Some(tool) = find_executable("sander").or_else(|| find_executable("pmemd")) else {
        return skip_case(&mut case, "neither sander nor pmemd was found in PATH");
    };
    case.tool = Some(tool.display().to_string());
    case.version = best_effort_version(&tool);
    let mut loaded = match periodic_alanine(root) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    if let Err(error) = apply_configuration(&mut loaded, configuration) {
        return fail_case(&mut case, error.to_string());
    }
    let gromacs = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::GromacsTopology,
        &molecular_sdk::ConversionOptions {
            policy: conversion_policy(),
            gromacs_method: Some(molecular_sdk::GromacsMethod::Cutoff),
            cutoff_nm: Some(1.4),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK GROMACS plan failed: {error}")),
    };
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let top = temp.path().join("source.top");
    let gro = temp.path().join("source.gro");
    let mdp = temp.path().join("source.mdp");
    if let Err(error) = molecular_sdk::write_prepared_system(&gromacs, &top, Some(&gro), Some(&mdp))
    {
        return fail_case(&mut case, format!("SDK GROMACS write failed: {error}"));
    }
    let loaded = match molecular_sdk::load_system(
        &top,
        Some(&gro),
        &molecular_sdk::SystemLoadOptions {
            mdp: Some(mdp.clone()),
            ..molecular_sdk::SystemLoadOptions::default()
        },
    ) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, format!("SDK GROMACS load failed: {error}")),
    };
    let Some(frame) = loaded.coordinates.as_ref() else {
        return fail_case(&mut case, "conversion source has no coordinates");
    };
    let reference = match amber_reference(&loaded.hamiltonian, frame) {
        Ok(value) => value,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    case.reference = Some(reference);
    let prepared = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::AmberPrmtopInpcrd,
        &molecular_sdk::ConversionOptions {
            policy: conversion_policy(),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK AMBER plan failed: {error}")),
    };
    if !prepared.plan.execution_ready {
        return fail_case(&mut case, "SDK AMBER plan is not execution ready");
    }
    let prmtop = temp.path().join("converted.prmtop");
    let inpcrd = temp.path().join("converted.inpcrd");
    if let Err(error) =
        molecular_sdk::write_prepared_system(&prepared, &prmtop, Some(&inpcrd), None)
    {
        return fail_case(&mut case, format!("SDK AMBER write failed: {error}"));
    }
    match amber_external_paths(&tool, &prmtop, &inpcrd, 14.0, &mut case.commands) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn run_openmm_to_amber_alanine(root: &Path, configuration: Configuration) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/amber/ala-dipeptide.prmtop",
            "ala-dipeptide.prmtop",
        ),
        (
            "tests/fixtures/amber/ala-dipeptide.inpcrd",
            "ala-dipeptide.inpcrd",
        ),
    ];
    let mut case = base_case(
        format!("openmm_to_amber_alanine_{}", configuration.suffix()),
        "AMBER",
        &fixtures,
        root,
    );
    let Some(tool) = find_executable("sander").or_else(|| find_executable("pmemd")) else {
        return skip_case(&mut case, "neither sander nor pmemd was found in PATH");
    };
    case.tool = Some(tool.display().to_string());
    case.version = best_effort_version(&tool);
    let mut loaded = match molecular_sdk::load_system(
        &root.join("tests/fixtures/amber/ala-dipeptide.prmtop"),
        Some(&root.join("tests/fixtures/amber/ala-dipeptide.inpcrd")),
        &molecular_sdk::SystemLoadOptions::default(),
    ) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, format!("SDK AMBER load failed: {error}")),
    };
    if let Err(error) = apply_configuration(&mut loaded, configuration) {
        return fail_case(&mut case, error.to_string());
    }
    let openmm = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::OpenMmSystemXml,
        &molecular_sdk::ConversionOptions {
            policy: conversion_policy(),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK OpenMM plan failed: {error}")),
    };
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let xml = temp.path().join("source.xml");
    let gro = temp.path().join("source.gro");
    if let Err(error) = molecular_sdk::write_prepared_system(&openmm, &xml, Some(&gro), None) {
        return fail_case(&mut case, format!("SDK OpenMM write failed: {error}"));
    }
    let loaded = match molecular_sdk::load_system(
        &xml,
        Some(&gro),
        &molecular_sdk::SystemLoadOptions::default(),
    ) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, format!("SDK OpenMM load failed: {error}")),
    };
    let Some(frame) = loaded.coordinates.as_ref() else {
        return fail_case(&mut case, "conversion source has no coordinates");
    };
    let reference = match amber_reference(&loaded.hamiltonian, frame) {
        Ok(value) => value,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    case.reference = Some(reference);
    let prepared = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::AmberPrmtopInpcrd,
        &molecular_sdk::ConversionOptions {
            policy: conversion_policy(),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK AMBER plan failed: {error}")),
    };
    if !prepared.plan.execution_ready {
        return fail_case(&mut case, "SDK AMBER plan is not execution ready");
    }
    let prmtop = temp.path().join("converted.prmtop");
    let inpcrd = temp.path().join("converted.inpcrd");
    if let Err(error) =
        molecular_sdk::write_prepared_system(&prepared, &prmtop, Some(&inpcrd), None)
    {
        return fail_case(&mut case, format!("SDK AMBER write failed: {error}"));
    }
    match amber_external_paths(&tool, &prmtop, &inpcrd, 999.0, &mut case.commands) {
        Ok(values) => finish_case(&mut case, values),
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn run_negative_control(root: &Path, control: NegativeControl) -> CaseReport {
    let fixtures = [
        (
            "tests/fixtures/amber/ala-dipeptide.prmtop",
            "ala-dipeptide.prmtop",
        ),
        (
            "tests/fixtures/amber/ala-dipeptide.inpcrd",
            "ala-dipeptide.inpcrd",
        ),
    ];
    let name = match control {
        NegativeControl::Charge14Scale => "charge_14_scale",
        NegativeControl::DihedralPhase => "dihedral_phase",
        NegativeControl::BondForceFactor => "bond_force_factor",
    };
    let mut case = base_case(format!("negative_{name}"), "OpenMM", &fixtures, root);
    let Some(prefix) = find_openmm_prefix() else {
        return skip_case(
            &mut case,
            "no OpenMM installation (include/OpenMM.h and lib/) was found via OPENMM_DIR or PATH",
        );
    };
    case.tool = Some(prefix.display().to_string());
    let loaded = match molecular_sdk::load_system(
        &root.join("tests/fixtures/amber/ala-dipeptide.prmtop"),
        Some(&root.join("tests/fixtures/amber/ala-dipeptide.inpcrd")),
        &molecular_sdk::SystemLoadOptions::default(),
    ) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, format!("SDK AMBER load failed: {error}")),
    };
    let mut prepared = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::OpenMmSystemXml,
        &molecular_sdk::ConversionOptions {
            policy: conversion_policy(),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, format!("SDK conversion plan failed: {error}")),
    };
    let Some(frame) = prepared.loaded.coordinates.as_ref() else {
        return fail_case(&mut case, "negative-control source has no coordinates");
    };
    let positions = frame.positions().to_vec();
    let reference = match prepared.loaded.hamiltonian.evaluate_reference(&positions) {
        Ok(value) => value,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    match control {
        NegativeControl::Charge14Scale => {
            let Some(exception) = prepared.loaded.topology.exceptions.first_mut() else {
                return fail_case(&mut case, "negative-control system has no 1-4 exception");
            };
            let first = exception.first;
            let second = exception.second;
            exception.charge_scale *= 0.5;
            if let Some(charge) = exception.charge_product_e2.as_mut() {
                *charge *= 0.5;
            }
            for term in &mut prepared.loaded.hamiltonian.terms {
                if let mol_model::PotentialTerm::NonbondedCoulomb {
                    atoms,
                    charge_product_e2,
                    ..
                } = term
                {
                    if *atoms == [first, second] || *atoms == [second, first] {
                        *charge_product_e2 *= 0.5;
                    }
                }
            }
        }
        NegativeControl::DihedralPhase => {
            let Some(term) = prepared
                .loaded
                .hamiltonian
                .terms
                .iter_mut()
                .find_map(|term| {
                    if let mol_model::PotentialTerm::DihedralPeriodic { phase, .. } = term {
                        Some(phase)
                    } else {
                        None
                    }
                })
            else {
                return fail_case(&mut case, "negative-control system has no dihedral");
            };
            *term = mol_core::Angle::new(term.as_rad() + std::f64::consts::FRAC_PI_2);
        }
        NegativeControl::BondForceFactor => {
            let Some(term) = prepared
                .loaded
                .hamiltonian
                .terms
                .iter_mut()
                .find_map(|term| {
                    if let mol_model::PotentialTerm::BondHarmonic {
                        force_constant_kj_per_mol_nm2,
                        ..
                    } = term
                    {
                        Some(force_constant_kj_per_mol_nm2)
                    } else {
                        None
                    }
                })
            else {
                return fail_case(&mut case, "negative-control system has no bond");
            };
            *term *= 2.0;
        }
    }
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let xml = temp.path().join("negative.xml");
    if let Err(error) = molecular_sdk::write_prepared_system(&prepared, &xml, None, None) {
        return fail_case(&mut case, format!("SDK negative write failed: {error}"));
    }
    let coordinates = temp.path().join("coordinates.txt");
    if let Err(error) = write_openmm_coordinates(&coordinates, &positions) {
        return fail_case(&mut case, error.to_string());
    }
    let external = match openmm_external_paths(root, &prefix, &xml, &coordinates, &mut case) {
        Ok(value) => value,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let comparison = compare(
        &Values {
            energy_kj_per_mol: reference.energy_kj_per_mol,
            forces_kj_per_mol_nm: reference.forces_kj_per_mol_nm,
        },
        &external,
        FORCE_ATOL,
    );
    if comparison.passed {
        return fail_case(&mut case, "negative control was not detected");
    }
    case.status = ValidationStatus::Passed;
    case.reason = Some("negative control rejected as expected".to_owned());
    case.comparison = Some(comparison);
    case.external = Some(external);
    case
}

fn base_case(
    id: impl Into<String>,
    engine: &'static str,
    fixtures: &[(&str, &str)],
    root: &Path,
) -> CaseReport {
    let id = id.into();
    let mut fixture_sha256 = BTreeMap::new();
    for (relative, label) in fixtures {
        let bytes = fs::read(root.join(relative)).unwrap_or_default();
        fixture_sha256.insert((*label).to_owned(), format!("{:x}", Sha256::digest(bytes)));
    }
    CaseReport {
        id,
        engine,
        status: ValidationStatus::Skipped,
        reason: None,
        tool: None,
        version: None,
        commands: Vec::new(),
        fixture_sha256,
        reference: None,
        external: None,
        comparison: None,
    }
}

fn skip_case(case: &mut CaseReport, reason: impl Into<String>) -> CaseReport {
    case.status = ValidationStatus::Skipped;
    case.reason = Some(reason.into());
    case.clone()
}

fn fail_case(case: &mut CaseReport, reason: impl Into<String>) -> CaseReport {
    case.status = ValidationStatus::Failed;
    case.reason = Some(reason.into());
    case.clone()
}

fn finish_case(case: &mut CaseReport, external: Values) -> CaseReport {
    let Some(reference) = case.reference.as_ref() else {
        return fail_case(case, "SDK reference values are missing");
    };
    let force_atol = if case.engine == "GROMACS" || case.id.contains("gromacs") {
        FORCE_ATOL_SINGLE
    } else {
        FORCE_ATOL
    };
    let comparison = compare(reference, &external, force_atol);
    case.status = if comparison.passed {
        ValidationStatus::Passed
    } else {
        ValidationStatus::Failed
    };
    if !comparison.passed {
        case.reason = Some("energy or force comparison exceeded the frozen tolerance".to_owned());
    }
    case.comparison = Some(comparison);
    case.external = Some(external);
    case.clone()
}

fn gromacs_reference(root: &Path, fixture: &GromacsFixture) -> std::io::Result<Values> {
    let mut topology = GromacsTopologyReader::read_path(
        root.join("tests/fixtures/gromacs").join(fixture.topology),
        GromacsReadOptions::default(),
    )
    .map_err(|error| std::io::Error::other(format!("SDK GROMACS load failed: {error}")))?;
    let mdp = GromacsMdp::read_path(root.join("tests/fixtures/gromacs").join(fixture.settings))
        .map_err(|error| std::io::Error::other(format!("SDK MDP load failed: {error}")))?;
    topology.apply_mdp(&mdp);
    let file = File::open(
        root.join("tests/fixtures/gromacs")
            .join(fixture.coordinates),
    )?;
    let mut reader = GroReader::new(BufReader::new(file));
    let mut frame = Frame::empty();
    reader
        .read_into(&mut frame)
        .map_err(|error| std::io::Error::other(format!("SDK GRO load failed: {error}")))?;
    if topology.structure.atoms.len() != frame.particle_count() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "GROMACS topology has {} atoms but validation.gro has {}",
                topology.structure.atoms.len(),
                frame.particle_count()
            ),
        ));
    }
    let max_term_atom = topology
        .hamiltonian
        .terms
        .iter()
        .flat_map(mol_model::PotentialTerm::atoms)
        .map(|atom| atom.index())
        .max();
    // GROMACS stores coordinates in single precision. Rounding moves an atom by up
    // to 1e-7 nm, which stiff bonds turn into forces of about 0.1 kJ/(mol nm), so
    // evaluate the same rounded coordinates.
    let positions = frame
        .positions()
        .iter()
        .map(|value| f64::from(*value as f32))
        .collect::<Vec<_>>();
    // The chain fixture fits inside the cutoff; the solvated box needs images.
    let value = match frame.cell() {
        Some(cell) => topology
            .hamiltonian
            .evaluate_reference_in_cell(&positions, cell),
        None => topology.hamiltonian.evaluate_reference(&positions),
    }
        .map_err(|error| {
            std::io::Error::other(format!(
                "SDK reference evaluation failed with {} atoms and max term atom {max_term_atom:?}: {error}",
                frame.particle_count()
            ))
        })?;
    Ok(Values {
        energy_kj_per_mol: value.energy_kj_per_mol,
        forces_kj_per_mol_nm: value.forces_kj_per_mol_nm,
    })
}

fn openmm_reference(root: &Path, fixture: &OpenMmFixture) -> std::io::Result<Values> {
    let system = OpenMMSystemReader::read_path(
        root.join("tests/fixtures/openmm").join(fixture.system),
        OpenMMReadOptions::default(),
    )
    .map_err(|error| std::io::Error::other(format!("SDK OpenMM load failed: {error}")))?;
    let positions = read_openmm_coordinates(
        &root.join("tests/fixtures/openmm").join(fixture.coordinates),
        system.structure.atoms.len(),
    )?;
    let periodic = system.hamiltonian.settings.boundary == BoundaryCondition::Periodic;
    let value = match system.cell {
        Some(cell) if periodic => system
            .hamiltonian
            .evaluate_reference_in_cell(&positions, &cell),
        _ => system.hamiltonian.evaluate_reference(&positions),
    }
    .map_err(|error| std::io::Error::other(format!("SDK reference evaluation failed: {error}")))?;
    Ok(Values {
        energy_kj_per_mol: value.energy_kj_per_mol,
        forces_kj_per_mol_nm: value.forces_kj_per_mol_nm,
    })
}

fn read_openmm_coordinates(path: &Path, expected: usize) -> std::io::Result<Vec<f64>> {
    let text = fs::read_to_string(path)?;
    let mut tokens = text.split_whitespace();
    let count = tokens
        .next()
        .and_then(|value| value.parse::<usize>().ok())
        .ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "invalid OpenMM coordinate count",
            )
        })?;
    if count != expected {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "OpenMM coordinate count does not match the System",
        ));
    }
    let mut positions = Vec::with_capacity(count * 3);
    for _ in 0..count {
        for _ in 0..3 {
            let value = tokens
                .next()
                .and_then(|value| value.parse::<f64>().ok())
                .filter(|value| value.is_finite())
                .ok_or_else(|| {
                    std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        "invalid OpenMM coordinate",
                    )
                })?;
            positions.push(value);
        }
    }
    Ok(positions)
}

fn write_openmm_coordinates(path: &Path, positions: &[f64]) -> std::io::Result<()> {
    if !positions.len().is_multiple_of(3) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "OpenMM coordinate array length must be a multiple of three",
        ));
    }
    let mut output = String::new();
    output.push_str(&format!("{}\n", positions.len() / 3));
    for [x, y, z] in positions.as_chunks::<3>().0 {
        output.push_str(&format!("{:.17} {:.17} {:.17}\n", x, y, z));
    }
    fs::write(path, output)
}

fn amber_external(root: &Path, tool: &Path, commands: &mut Vec<String>) -> std::io::Result<Values> {
    let temp = tempfile::tempdir()?;
    for name in ["ala-dipeptide.prmtop", "ala-dipeptide.inpcrd"] {
        fs::copy(
            root.join("tests/fixtures/amber").join(name),
            temp.path().join(name),
        )?;
    }
    amber_external_paths(
        tool,
        &temp.path().join("ala-dipeptide.prmtop"),
        &temp.path().join("ala-dipeptide.inpcrd"),
        999.0,
        commands,
    )
}

fn amber_external_paths(
    tool: &Path,
    topology: &Path,
    coordinates: &Path,
    cutoff_angstrom: f64,
    commands: &mut Vec<String>,
) -> std::io::Result<Values> {
    let temp = tempfile::tempdir()?;
    fs::write(
        temp.path().join("min.in"),
        format!(
            "SDK single point\n &cntrl\n  imin=0, nstlim=1, irest=0, ntx=1, ntb=0, igb=0, cut={cutoff_angstrom},\n  ntc=1, ntf=1, ntpr=1, ntt=0, tempi=0.0\n /\n &debugf\n  do_debugf=1, dumpfrc=1\n /\n"
        ),
    )?;
    let output = run_command(
        tool,
        &[
            "-O",
            "-i",
            "min.in",
            "-o",
            "min.out",
            "-p",
            topology.to_str().ok_or_else(|| {
                std::io::Error::new(std::io::ErrorKind::InvalidInput, "non-UTF8 prmtop path")
            })?,
            "-c",
            coordinates.to_str().ok_or_else(|| {
                std::io::Error::new(std::io::ErrorKind::InvalidInput, "non-UTF8 inpcrd path")
            })?,
            "-r",
            "restrt",
            "-x",
            "mdcrd",
        ],
        temp.path(),
        None,
        commands,
    )?;
    let _ = output;
    let (energy, forces) =
        parse_amber_force_dump(&fs::read_to_string(temp.path().join("forcedump.dat"))?)?;
    let energy = energy * AMBER_KCAL_TO_KJ;
    let forces = forces
        .into_iter()
        .map(|force| force * AMBER_KCAL_TO_KJ / AMBER_ANGSTROM_TO_NM)
        .collect::<Vec<_>>();
    Ok(Values {
        energy_kj_per_mol: energy,
        forces_kj_per_mol_nm: forces,
    })
}

fn gromacs_external(
    root: &Path,
    tool: &Path,
    fixture: &GromacsFixture,
    expected_forces: usize,
    commands: &mut Vec<String>,
) -> std::io::Result<Values> {
    let temp = tempfile::tempdir()?;
    for name in fixture.files() {
        fs::copy(
            root.join("tests/fixtures/gromacs").join(name),
            temp.path().join(name),
        )?;
    }
    gromacs_external_paths(
        tool,
        &temp.path().join(fixture.topology),
        &temp.path().join(fixture.coordinates),
        &temp.path().join(fixture.settings),
        expected_forces,
        commands,
    )
}

fn gromacs_external_paths(
    tool: &Path,
    topology: &Path,
    coordinates: &Path,
    settings: &Path,
    expected_forces: usize,
    commands: &mut Vec<String>,
) -> std::io::Result<Values> {
    let temp = tempfile::tempdir()?;
    run_command(
        tool,
        &[
            "grompp",
            "-f",
            settings.to_str().ok_or_else(|| {
                std::io::Error::new(std::io::ErrorKind::InvalidInput, "non-UTF8 MDP path")
            })?,
            "-c",
            coordinates.to_str().ok_or_else(|| {
                std::io::Error::new(std::io::ErrorKind::InvalidInput, "non-UTF8 GRO path")
            })?,
            "-p",
            topology.to_str().ok_or_else(|| {
                std::io::Error::new(std::io::ErrorKind::InvalidInput, "non-UTF8 topology path")
            })?,
            "-o",
            "topol.tpr",
            "-po",
            "mdout.mdp",
            "-maxwarn",
            "1",
        ],
        temp.path(),
        None,
        commands,
    )?;
    run_command(
        tool,
        &[
            "mdrun",
            "-s",
            "topol.tpr",
            "-deffnm",
            "md",
            "-nt",
            "1",
            "-nb",
            "cpu",
            "-nsteps",
            "0",
        ],
        temp.path(),
        None,
        commands,
    )?;
    run_command(
        tool,
        &["energy", "-f", "md.edr", "-o", "energy.xvg"],
        temp.path(),
        Some("Potential\n"),
        commands,
    )?;
    run_command(
        tool,
        &[
            "traj",
            "-f",
            "md.trr",
            "-s",
            "topol.tpr",
            "-of",
            "force.xvg",
            "-fp",
            "-xvg",
            "none",
        ],
        temp.path(),
        Some("0\n"),
        commands,
    )?;
    let energy = parse_gromacs_energy(&fs::read_to_string(temp.path().join("energy.xvg"))?)?;
    let forces = parse_gromacs_forces(
        &fs::read_to_string(temp.path().join("force.xvg"))?,
        expected_forces,
    )?;
    Ok(Values {
        energy_kj_per_mol: energy,
        forces_kj_per_mol_nm: forces,
    })
}

fn openmm_external(
    root: &Path,
    prefix: &Path,
    fixture: &OpenMmFixture,
    case: &mut CaseReport,
) -> std::io::Result<Values> {
    openmm_external_paths(
        root,
        prefix,
        &root.join("tests/fixtures/openmm").join(fixture.system),
        &root.join("tests/fixtures/openmm").join(fixture.coordinates),
        case,
    )
}

fn openmm_external_paths(
    root: &Path,
    prefix: &Path,
    system_path: &Path,
    coordinates_path: &Path,
    case: &mut CaseReport,
) -> std::io::Result<Values> {
    let commands = &mut case.commands;
    let temp = tempfile::tempdir()?;
    let library = prefix.join("lib");
    let compiler = std::env::var_os("CXX")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("c++"));
    let helper = root.join("tests/interop/openmm_single_point.cpp");
    let executable = temp.path().join("openmm_single_point");
    let args = [
        format!("-I{}", prefix.join("include").display()),
        helper.to_string_lossy().to_string(),
        "-o".to_owned(),
        executable.to_string_lossy().to_string(),
        format!("-L{}", library.display()),
        "-lOpenMM".to_owned(),
        format!("-Wl,-rpath,{}", library.display()),
    ];
    let args = args.iter().map(String::as_str).collect::<Vec<_>>();
    run_command(&compiler, &args, root, None, commands)?;
    let output_json = temp.path().join("openmm-result.json");
    run_command(
        &executable,
        &[
            system_path.to_str().ok_or_else(|| {
                std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    "non-UTF8 OpenMM System path",
                )
            })?,
            coordinates_path.to_str().ok_or_else(|| {
                std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    "non-UTF8 OpenMM coordinate path",
                )
            })?,
            output_json.to_str().unwrap_or_default(),
        ],
        temp.path(),
        None,
        commands,
    )?;
    let version = run_command(&executable, &["--version"], temp.path(), None, commands)?;
    case.version = Some(String::from_utf8_lossy(&version.stdout).trim().to_owned());
    let text = fs::read_to_string(output_json)?;
    serde_json::from_str(&text)
        .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error))
}

/// Reads the total energy (kcal/mol) and total force (kcal/mol/angstrom) that
/// sander writes to `forcedump.dat` at full precision.
fn parse_amber_force_dump(text: &str) -> std::io::Result<(f64, Vec<f64>)> {
    let invalid = |message: &str| std::io::Error::new(std::io::ErrorKind::InvalidData, message);
    let parse_row = |line: &str| {
        line.split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()
            .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error))
    };
    let mut lines = text.lines();
    let atom_count = lines
        .next()
        .and_then(|line| line.trim().parse::<usize>().ok())
        .ok_or_else(|| invalid("AMBER force dump has no atom count"))?;
    let energy = lines
        .by_ref()
        .find(|line| line.contains("START of Energies"))
        .and_then(|_| lines.next())
        .ok_or_else(|| invalid("AMBER force dump has no energy section"))
        .and_then(parse_row)?
        .first()
        .copied()
        .ok_or_else(|| invalid("AMBER force dump has an empty energy row"))?;
    lines
        .by_ref()
        .find(|line| line.contains("Total Force"))
        .ok_or_else(|| invalid("AMBER force dump has no total force section"))?;
    let mut forces = Vec::with_capacity(atom_count * 3);
    for line in lines.take(atom_count) {
        forces.extend(parse_row(line)?);
    }
    if forces.len() != atom_count * 3 {
        return Err(invalid("AMBER force dump has an incomplete force section"));
    }
    Ok((energy, forces))
}

fn parse_gromacs_energy(text: &str) -> std::io::Result<f64> {
    let mut last = None;
    for line in text.lines() {
        if line.trim_start().starts_with(['#', '@']) {
            continue;
        }
        let values = line
            .split_whitespace()
            .filter_map(|value| value.parse::<f64>().ok())
            .filter(|value| value.is_finite())
            .collect::<Vec<_>>();
        if values.len() >= 2 {
            last = Some(values[1]);
        }
    }
    last.ok_or_else(|| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "GROMACS energy file has no data rows",
        )
    })
}

fn parse_gromacs_forces(text: &str, expected: usize) -> std::io::Result<Vec<f64>> {
    for line in text.lines() {
        if line.trim_start().starts_with(['#', '@']) {
            continue;
        }
        let mut values = line
            .split_whitespace()
            .filter_map(|value| value.parse::<f64>().ok())
            .filter(|value| value.is_finite())
            .collect::<Vec<_>>();
        if values.len() == expected + 1 {
            values.remove(0);
        }
        if values.len() == expected {
            return Ok(values);
        }
    }
    Err(std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        format!("GROMACS force file has no row with {expected} components"),
    ))
}

fn compare(reference: &Values, external: &Values, force_atol: f64) -> Comparison {
    if !reference.energy_kj_per_mol.is_finite()
        || !external.energy_kj_per_mol.is_finite()
        || reference
            .forces_kj_per_mol_nm
            .iter()
            .chain(&external.forces_kj_per_mol_nm)
            .any(|value| !value.is_finite())
    {
        return Comparison {
            passed: false,
            energy_abs_error: 0.0,
            energy_rel_error: 0.0,
            force_max_abs_error: 0.0,
            force_max_rel_error: 0.0,
            first_failure: Some(
                "reference or external output contains a non-finite value".to_owned(),
            ),
        };
    }
    let energy_abs_error = (external.energy_kj_per_mol - reference.energy_kj_per_mol).abs();
    let energy_rel_error = relative_error(energy_abs_error, reference.energy_kj_per_mol);
    let mut force_max_abs_error = 0.0_f64;
    let mut force_max_rel_error = 0.0_f64;
    let mut first_failure = None;
    if external.forces_kj_per_mol_nm.len() != reference.forces_kj_per_mol_nm.len() {
        first_failure = Some(format!(
            "force length mismatch: reference {}, external {}",
            reference.forces_kj_per_mol_nm.len(),
            external.forces_kj_per_mol_nm.len()
        ));
    } else {
        for (index, (expected, actual)) in reference
            .forces_kj_per_mol_nm
            .iter()
            .zip(&external.forces_kj_per_mol_nm)
            .enumerate()
        {
            let absolute = (actual - expected).abs();
            let relative = relative_error(absolute, *expected);
            force_max_abs_error = force_max_abs_error.max(absolute);
            force_max_rel_error = force_max_rel_error.max(relative);
            if first_failure.is_none() && absolute > force_atol + FORCE_RTOL * expected.abs() {
                first_failure = Some(format!(
                    "force component {index}: reference {expected:.12}, external {actual:.12}, absolute error {absolute:.6}"
                ));
            }
        }
    }
    let energy_passed =
        energy_abs_error <= ENERGY_ATOL + ENERGY_RTOL * reference.energy_kj_per_mol.abs();
    let forces_passed = first_failure.is_none();
    if !energy_passed && first_failure.is_none() {
        first_failure = Some(format!(
            "energy: reference {:.12}, external {:.12}, absolute error {energy_abs_error:.6}",
            reference.energy_kj_per_mol, external.energy_kj_per_mol
        ));
    }
    Comparison {
        passed: energy_passed && forces_passed,
        energy_abs_error,
        energy_rel_error,
        force_max_abs_error,
        force_max_rel_error,
        first_failure,
    }
}

fn relative_error(absolute: f64, reference: f64) -> f64 {
    if reference.abs() <= f64::EPSILON {
        if absolute <= f64::EPSILON {
            0.0
        } else {
            f64::INFINITY
        }
    } else {
        absolute / reference.abs()
    }
}

fn render_markdown(report: &ValidationReport) -> String {
    let mut output = String::from(
        "# M07 independent engine validation\n\nGenerated by `cargo xtask validate-engines`.\n\n",
    );
    output.push_str(&format!("Overall status: **{:?}**\n\n", report.status));
    output.push_str(
        "| Case | Engine | Status | Tool | Energy abs error | Force max abs error | Notes |\n\
         | --- | --- | --- | --- | ---: | ---: | --- |\n",
    );
    for case in &report.cases {
        let comparison = case.comparison.as_ref();
        output.push_str(&format!(
            "| {} | {} | {:?} | {} | {} | {} | {} |\n",
            case.id,
            case.engine,
            case.status,
            case.tool.as_deref().unwrap_or("unavailable"),
            comparison
                .map(|value| format!("{:.6}", value.energy_abs_error))
                .unwrap_or_else(|| "-".to_owned()),
            comparison
                .map(|value| format!("{:.6}", value.force_max_abs_error))
                .unwrap_or_else(|| "-".to_owned()),
            case.reason.as_deref().unwrap_or("")
        ));
    }
    output.push_str("\n## Frozen tolerances\n\n");
    output.push_str(&format!(
        "- Energy: `{ENERGY_ATOL}` kJ/mol absolute + `{ENERGY_RTOL}` relative.\n\
         - Force component: `{FORCE_ATOL}` kJ/(mol nm) absolute (`{FORCE_ATOL_SINGLE}` for mixed-precision GROMACS) + `{FORCE_RTOL}` relative.\n"
    ));
    output.push_str("\n## Untested ranges\n\n");
    for item in &report.untested {
        output.push_str(&format!("- {item}\n"));
    }
    output
}

fn find_executable(name: &str) -> Option<PathBuf> {
    let paths = std::env::var_os("PATH")?;
    for directory in std::env::split_paths(&paths) {
        for candidate in [directory.join(name), directory.join(format!("{name}.exe"))] {
            if candidate.is_file() {
                return Some(candidate);
            }
        }
    }
    None
}

/// Finds an OpenMM installation prefix. OpenMM ships no `openmm-config` tool, so
/// look for its headers and library under `OPENMM_DIR` or beside `PATH` entries.
fn find_openmm_prefix() -> Option<PathBuf> {
    let from_env = std::env::var_os("OPENMM_DIR").map(PathBuf::from);
    let path = std::env::var_os("PATH").unwrap_or_default();
    let from_path = std::env::split_paths(&path)
        .filter_map(|directory| directory.parent().map(Path::to_path_buf))
        .collect::<Vec<_>>();
    from_env
        .into_iter()
        .chain(from_path)
        .find(|prefix| prefix.join("include/OpenMM.h").is_file() && prefix.join("lib").is_dir())
}

fn best_effort_version(tool: &Path) -> Option<String> {
    let output = Command::new(tool).arg("--version").output().ok()?;
    let text = String::from_utf8_lossy(&output.stdout);
    let text = if text.trim().is_empty() {
        String::from_utf8_lossy(&output.stderr)
    } else {
        text
    };
    text.lines()
        .find(|line| {
            let line = line.to_ascii_lowercase();
            line.contains("version") && line.contains(|c: char| c.is_ascii_digit())
        })
        .or_else(|| text.lines().next())
        .map(|line| line.trim().to_owned())
}

fn run_command(
    tool: &Path,
    args: &[&str],
    current_dir: &Path,
    stdin: Option<&str>,
    commands: &mut Vec<String>,
) -> std::io::Result<Output> {
    commands.push(format!("{} {}", tool.display(), args.join(" ")));
    let mut command = Command::new(tool);
    command.args(args).current_dir(current_dir);
    command.stdout(Stdio::piped()).stderr(Stdio::piped());
    if stdin.is_some() {
        command.stdin(Stdio::piped());
    } else {
        command.stdin(Stdio::null());
    }
    let mut child = command.spawn()?;
    if let Some(text) = stdin {
        if let Some(mut writer) = child.stdin.take() {
            writer.write_all(text.as_bytes())?;
        }
    }
    let output = child.wait_with_output()?;
    if !output.status.success() {
        return Err(std::io::Error::other(format!(
            "command failed with {}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        )));
    }
    Ok(output)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;

    fn values(energy: f64, forces: &[f64]) -> Values {
        Values {
            energy_kj_per_mol: energy,
            forces_kj_per_mol_nm: forces.to_vec(),
        }
    }

    #[test]
    fn comparator_accepts_exact_values_and_rejects_negative_controls() {
        let reference = values(10.0, &[1.0, -2.0, 3.0]);
        assert!(compare(&reference, &reference, FORCE_ATOL).passed);
        assert!(!compare(&reference, &values(10.1, &[1.0, -2.0, 3.0]), FORCE_ATOL).passed);
        assert!(!compare(&reference, &values(10.0, &[1.0, -2.1, 3.0]), FORCE_ATOL).passed);
        assert!(!compare(&reference, &values(10.0, &[1.0, -2.0]), FORCE_ATOL).passed);
        assert!(!compare(&reference, &values(f64::NAN, &[1.0, -2.0, 3.0]), FORCE_ATOL).passed);
        assert!(
            !compare(
                &reference,
                &values(10.0, &[1.0, f64::INFINITY, 3.0]),
                FORCE_ATOL
            )
            .passed
        );
    }

    #[test]
    fn parses_native_text_outputs() {
        let dump = " 1\n 0.0 0.0 0.0\n 0 START of Energies\n -0.125E+02\n 0.1E+01\n 2 Total Force\n 0.1E+01 -0.2E+01 0.3E+01\n 3 Bond Force\n";
        assert_eq!(
            parse_amber_force_dump(dump).unwrap(),
            (-12.5, vec![1.0, -2.0, 3.0])
        );
        assert!(parse_amber_force_dump(" 2\n 0 START of Energies\n 1.0\n").is_err());
        assert_eq!(
            parse_gromacs_energy("# xvg\n@ title\n0.0 -12.5\n").unwrap(),
            -12.5
        );
        assert_eq!(
            parse_gromacs_forces("0.0 1.0 2.0 3.0\n", 3).unwrap(),
            vec![1.0, 2.0, 3.0]
        );
    }

    #[test]
    fn amber_native_units_are_converted_to_internal_units() {
        let energy_kj = 2.0 * AMBER_KCAL_TO_KJ;
        let force_kj_nm = 3.0 * AMBER_KCAL_TO_KJ / AMBER_ANGSTROM_TO_NM;
        assert!((energy_kj - 8.368).abs() < 1.0e-12);
        assert!((force_kj_nm - 125.52).abs() < 1.0e-12);
    }
}
