//! Parameter assignment compared with programs that assign the same force fields.
//!
//! tleap and OpenMM's `ForceField` each build a system from residues; the SDK
//! assigns parameters to the same atoms from OpenMM's force-field files. The
//! engine then evaluates both systems at the same coordinates. The solvated case
//! is `run_assigned` in `protein.rs`. OpenFF Interchange does the same for a small
//! molecule and a SMIRNOFF force field.

use super::cmap::{frame_of, other, run_engine, write_input, EngineFiles, GromacsBox, Tools};
use super::*;
use molecular_sdk::{LoadedSystem, ParameterizeOptions, ParameterizedSystem};

const UBQ_PDB: &str = "tests/fixtures/amber/ubq.pdb";
const BPTI_PDB: &str = "tests/fixtures/forcefield/bpti.pdb";

/// The angles in OpenMM's AMBER files are rounded: 257 types differ from tleap's
/// by up to 5.4e-5 degrees. This changes ubiquitin by 0.003 kJ/mol and 0.007
/// kJ/(mol nm), measured 2026-12-28 with sander.
pub(super) const ROUNDED_ANGLES: f64 = 0.02;
/// Both systems run in one engine with identical parameters.
const SAME_ENGINE: f64 = 1.0e-6;

/// AMBER and OpenMM run without a boundary and ignore it. The cutoff exceeds
/// every distance in a small molecule.
const NO_BOX: GromacsBox = GromacsBox {
    edge_nm: 20.0,
    cutoff_nm: 9.0,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum AmberForceField {
    Ff14sb,
    Ff19sb,
}

impl AmberForceField {
    const fn name(self) -> &'static str {
        match self {
            Self::Ff14sb => "ff14SB",
            Self::Ff19sb => "ff19SB",
        }
    }

    const fn file(self) -> &'static str {
        match self {
            Self::Ff14sb => "amber14/protein.ff14SB.xml",
            Self::Ff19sb => "amber19/protein.ff19SB.xml",
        }
    }
}

/// Directory of the force fields that OpenMM's Python package installs.
pub(super) fn data_directory(prefix: &Path) -> std::io::Result<PathBuf> {
    fs::read_dir(prefix.join("lib"))?
        .filter_map(Result::ok)
        .map(|entry| entry.path().join("site-packages/openmm/app/data"))
        .find(|path| path.join("charmm36.xml").is_file())
        .ok_or_else(|| other("OpenMM's force-field files were not found"))
}

pub(super) fn assign(
    structure: molecular_sdk::Structure,
    frame: Frame,
    data: &Path,
    files: &[&str],
    case: &mut CaseReport,
) -> std::io::Result<ParameterizedSystem> {
    let paths = files.iter().map(|file| data.join(file)).collect::<Vec<_>>();
    for (path, name) in paths.iter().zip(files) {
        case.fixture_sha256.insert(
            (*name).to_owned(),
            format!("{:x}", Sha256::digest(fs::read(path)?)),
        );
    }
    let force_field = molecular_sdk::OpenMMForceFieldReader::read_paths(
        &paths,
        molecular_sdk::OpenMMForceFieldReadOptions::default(),
    )
    .map_err(other)?;
    molecular_sdk::parameterize(
        structure,
        frame,
        &force_field,
        &ParameterizeOptions::default(),
    )
    .map_err(other)
}

/// Gives assigned impropers the atom order of the reference where the two list
/// the same atoms, center, and parameters differently. Returns how many changed.
///
/// tleap orders the improper at the second residue's nitrogen unlike the rule it
/// follows everywhere else. OpenMM and the SDK follow the rule.
pub(super) fn adopt_improper_order(assigned: &mut LoadedSystem, reference: &LoadedSystem) -> usize {
    use mol_model::{DihedralKind, PotentialTerm};
    let key = |atoms: &[mol_core::AtomId; 4]| {
        let mut outer = [atoms[0], atoms[1], atoms[3]];
        outer.sort_unstable();
        (atoms[2], outer)
    };
    let orders = reference
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralPeriodic {
                atoms,
                kind: DihedralKind::Improper,
                ..
            } => Some((key(atoms), *atoms)),
            _ => None,
        })
        .collect::<BTreeMap<_, _>>();
    let mut changed = BTreeMap::new();
    for term in &mut assigned.hamiltonian.terms {
        if let PotentialTerm::DihedralPeriodic {
            atoms,
            kind: DihedralKind::Improper,
            ..
        } = term
        {
            if let Some(order) = orders.get(&key(atoms)).filter(|order| *order != atoms) {
                changed.insert(*atoms, *order);
                *atoms = *order;
            }
        }
    }
    for dihedral in &mut assigned.topology.dihedrals {
        if dihedral.kind == DihedralKind::Improper {
            if let Some(order) = changed.get(&dihedral.atoms) {
                dihedral.atoms = *order;
            }
        }
    }
    changed.len()
}

pub(super) fn finish(
    case: &mut CaseReport,
    reference: Values,
    external: Values,
    tolerance: f64,
    metrics: serde_json::Value,
) {
    let comparison = compare_with_tolerances(&reference, &external, tolerance, 0.0, tolerance, 0.0);
    case.status = if comparison.passed {
        ValidationStatus::Passed
    } else {
        ValidationStatus::Failed
    };
    case.reference = Some(reference);
    case.external = Some(external);
    case.comparison = Some(comparison);
    case.metrics = Some(metrics);
}

pub(super) fn assignment_metrics(assigned: &ParameterizedSystem) -> serde_json::Value {
    serde_json::json!({
        "residues": assigned.report.residues.len(),
        "terms": assigned.report.terms,
        "rule_conflicts": assigned.report.conflicts.len(),
        "missing": assigned.report.missing.len(),
        "perceived_bonds": assigned.perceived_bonds,
    })
}

/// Ubiquitin from tleap, assigned again by the SDK with `assigned_with`.
fn leap_protein(
    leap: AmberForceField,
    assigned_with: AmberForceField,
    case: &mut CaseReport,
    root: &Path,
) -> std::io::Result<()> {
    let tools = Tools::find();
    let (Some(tleap), Some(openmm)) = (find_executable("tleap"), find_openmm_prefix()) else {
        return Err(other("tleap and OpenMM's force-field files are required"));
    };
    tools.record(VsEngine::Amber, case);
    let temp = tempfile::tempdir()?;
    fs::copy(root.join(UBQ_PDB), temp.path().join("ubq.pdb"))?;
    fs::write(
        temp.path().join("leap.in"),
        format!(
            "source leaprc.protein.{}\nm = loadpdb ubq.pdb\nsaveamberparm m leap.prmtop leap.inpcrd\nquit\n",
            leap.name()
        ),
    )?;
    run_command(
        &tleap,
        &["-f", "leap.in"],
        temp.path(),
        None,
        &mut case.commands,
    )?;
    let source = EngineFiles {
        topology: temp.path().join("leap.prmtop"),
        coordinates: temp.path().join("leap.inpcrd"),
        settings: temp.path().join("leap.mdin"),
    };
    let loaded = molecular_sdk::load_system(
        &source.topology,
        Some(&source.coordinates),
        &molecular_sdk::SystemLoadOptions::default(),
    )
    .map_err(other)?;
    let frame = frame_of(&loaded)?;
    let mut assigned = assign(
        loaded.structure.clone(),
        frame.clone(),
        &data_directory(&openmm)?,
        &[assigned_with.file()],
        case,
    )?;
    let mut metrics = assignment_metrics(&assigned);
    metrics["impropers_reordered"] = adopt_improper_order(&mut assigned.system, &loaded).into();
    let target = EngineFiles::new(temp.path(), VsEngine::Amber, "sdk");
    write_input(assigned.system, VsEngine::Amber, &target, NO_BOX)?;
    // One coordinate file for both, so its rounding cancels.
    fs::copy(&source.coordinates, &target.coordinates)?;
    let mut run = |files: &EngineFiles| {
        run_engine(root, &tools, VsEngine::Amber, files, &frame, NO_BOX, case)
    };
    let reference = run(&source)?;
    let external = run(&target)?;
    finish(case, reference, external, ROUNDED_ANGLES, metrics);
    Ok(())
}

pub(super) fn run_leap(root: &Path, force_field: AmberForceField) -> CaseReport {
    let mut case = base_case(
        format!("forcefield_{}_to_amber", force_field.name().to_lowercase()),
        "AMBER",
        &[(UBQ_PDB, "ubq.pdb")],
        root,
    );
    match leap_protein(force_field, force_field, &mut case, root) {
        Ok(()) => case,
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

/// The comparison must notice one AMBER protein force field used for the other.
pub(super) fn run_negative(root: &Path) -> CaseReport {
    let mut case = base_case(
        "negative_forcefield_ff14sb_for_ff19sb",
        "AMBER",
        &[(UBQ_PDB, "ubq.pdb")],
        root,
    );
    if let Err(error) = leap_protein(
        AmberForceField::Ff19sb,
        AmberForceField::Ff14sb,
        &mut case,
        root,
    ) {
        return fail_case(&mut case, error.to_string());
    }
    if case.comparison.as_ref().is_none_or(|result| result.passed) {
        return fail_case(&mut case, "the wrong force field was not detected");
    }
    case.status = ValidationStatus::Passed;
    case.reason = Some("the wrong force field was rejected as expected".to_owned());
    case
}

/// BPTI in CHARMM36: terminal patches, three disulfide patches, NBFIX tables,
/// Urey-Bradley terms, harmonic impropers, and CMAP. The PDB file has no bonds.
pub(super) fn run_charmm(root: &Path) -> CaseReport {
    let mut case = base_case(
        "forcefield_charmm36_to_openmm",
        "OpenMM",
        &[(BPTI_PDB, "bpti.pdb")],
        root,
    );
    match charmm(root, &mut case) {
        Ok(()) => case,
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn charmm(root: &Path, case: &mut CaseReport) -> std::io::Result<()> {
    const BUILD: &str = "import sys, openmm as mm, openmm.app as app\n\
        pdb = app.PDBFile(sys.argv[1])\n\
        system = app.ForceField(sys.argv[2]).createSystem(pdb.topology, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False)\n\
        open(sys.argv[3], 'w').write(mm.XmlSerializer.serialize(system))\n";
    let tools = Tools::find();
    let prefix = find_openmm_prefix().ok_or_else(|| other("OpenMM is required"))?;
    tools.record(VsEngine::OpenMm, case);
    let data = data_directory(&prefix)?;
    let temp = tempfile::tempdir()?;
    let source = EngineFiles::new(temp.path(), VsEngine::OpenMm, "openmm");
    let target = EngineFiles::new(temp.path(), VsEngine::OpenMm, "sdk");
    let path = |path: &Path| path.display().to_string();
    let input = root.join(BPTI_PDB);
    run_command(
        &prefix.join("bin/python"),
        &[
            "-I",
            "-c",
            BUILD,
            &path(&input),
            &path(&data.join("charmm36.xml")),
            &path(&source.topology),
        ],
        temp.path(),
        None,
        &mut case.commands,
    )?;
    let loaded = molecular_sdk::load_structure(
        &input,
        None,
        &molecular_sdk::TrajectoryReadOptions::default(),
        &molecular_sdk::SystemLoadOptions::default(),
    )
    .map_err(other)?;
    let frame = loaded.frame;
    let assigned = assign(
        loaded.structure,
        frame.clone(),
        &data,
        &["charmm36.xml"],
        case,
    )?;
    let metrics = assignment_metrics(&assigned);
    write_input(assigned.system, VsEngine::OpenMm, &target, NO_BOX)?;
    fs::copy(&target.coordinates, &source.coordinates)?;
    let mut run = |files: &EngineFiles| {
        run_engine(root, &tools, VsEngine::OpenMm, files, &frame, NO_BOX, case)
    };
    let reference = run(&source)?;
    let external = run(&target)?;
    finish(case, reference, external, SAME_ENGINE, metrics);
    Ok(())
}

const OPENFF: &str = "tests/fixtures/smirnoff/openff-2.2.1.offxml";
const MOLECULES: &str = "tests/fixtures/smirnoff/molecules.sdf";
/// Paracetamol: several torsion components, and impropers at carbon and nitrogen.
const MOLECULE: &str = "CC(=O)Nc1ccc(O)cc1";
/// Name of the rule that constrains hydrogens; without it the force field is
/// `openff_unconstrained-2.2.1`.
const HYDROGEN_CONSTRAINT: &str = "c1";
/// Name of the improper rule for amide nitrogen.
const AMIDE_IMPROPER: &str = "i4";
/// Interchange writes the 1-4 electrostatic scale for GROMACS with six digits.
const ROUNDED_SCALE: f64 = 0.001;

fn openff(
    root: &Path,
    engine: VsEngine,
    without: &[&str],
    case: &mut CaseReport,
) -> std::io::Result<()> {
    const BUILD: &str = "import sys\n\
        from openff.toolkit import ForceField, Molecule\n\
        molecule = Molecule.from_file(sys.argv[1], 'SDF')\n\
        built = ForceField(sys.argv[2]).create_interchange(molecule.to_topology(), charge_from_molecules=[molecule])\n\
        built.to_top('openff.top')\n\
        built.to_prmtop('openff.prmtop')\n";
    let tools = Tools::find();
    let prefix = find_openmm_prefix().ok_or_else(|| other("OpenMM and OpenFF are required"))?;
    tools.record(engine, case);
    let temp = tempfile::tempdir()?;

    let library = fs::read_to_string(root.join(MOLECULES))?;
    let record = library
        .split_inclusive("$$$$\n")
        .find_map(|record| record.strip_prefix(MOLECULE))
        .ok_or_else(|| other("the molecule is missing"))?;
    let input = temp.path().join("molecule.sdf");
    fs::write(&input, format!("paracetamol{record}"))?;
    let flexible = temp.path().join("openff.offxml");
    let text = fs::read_to_string(root.join(OPENFF))?;
    let constraint = format!("id=\"{HYDROGEN_CONSTRAINT}\"");
    let lines = text.lines().filter(|line| !line.contains(&constraint));
    fs::write(&flexible, lines.collect::<Vec<_>>().join("\n"))?;
    run_command(
        &prefix.join("bin/python"),
        &[
            "-W",
            "ignore",
            "-c",
            BUILD,
            &input.display().to_string(),
            &flexible.display().to_string(),
        ],
        temp.path(),
        None,
        &mut case.commands,
    )?;

    let mut force_field = molecular_sdk::SmirnoffReader::read_paths(
        &[flexible],
        &molecular_sdk::SmirnoffReadOptions::default(),
    )
    .map_err(other)?;
    force_field
        .impropers
        .retain(|rule| !without.contains(&rule.id.as_str()));
    let loaded = molecular_sdk::load_structure(
        &input,
        None,
        &molecular_sdk::TrajectoryReadOptions::default(),
        &molecular_sdk::SystemLoadOptions::default(),
    )
    .map_err(other)?;
    let frame = loaded.frame;
    let assigned = molecular_sdk::parameterize_by_environment(
        &loaded.structure,
        frame.clone(),
        &force_field,
        &molecular_sdk::EnvironmentOptions {
            charges_e: loaded.partial_charges_e.as_deref(),
            allow_missing: false,
        },
    )
    .map_err(other)?;
    let metrics = assignment_metrics(&assigned);
    let target = EngineFiles::new(temp.path(), engine, "sdk");
    write_input(assigned.system, engine, &target, NO_BOX)?;
    let source = EngineFiles {
        topology: temp.path().join(match engine {
            VsEngine::Gromacs => "openff.top",
            _ => "openff.prmtop",
        }),
        ..EngineFiles::new(temp.path(), engine, "openff")
    };
    // One coordinate file and one run input for both.
    fs::copy(&target.coordinates, &source.coordinates)?;
    if target.settings.is_file() {
        fs::copy(&target.settings, &source.settings)?;
    }
    let mut run =
        |files: &EngineFiles| run_engine(root, &tools, engine, files, &frame, NO_BOX, case);
    let reference = run(&source)?;
    let external = run(&target)?;
    let tolerance = match engine {
        VsEngine::Gromacs => ROUNDED_SCALE,
        _ => SAME_ENGINE,
    };
    finish(case, reference, external, tolerance, metrics);
    Ok(())
}

fn openff_case(name: &str, engine: &'static str, root: &Path) -> CaseReport {
    base_case(
        name,
        engine,
        &[
            (OPENFF, "openff-2.2.1.offxml"),
            (MOLECULES, "molecules.sdf"),
        ],
        root,
    )
}

pub(super) fn run_openff(root: &Path, engine: VsEngine) -> CaseReport {
    let (name, program) = match engine {
        VsEngine::Gromacs => ("forcefield_openff_to_gromacs", "GROMACS"),
        _ => ("forcefield_openff_to_amber", "AMBER"),
    };
    let mut case = openff_case(name, program, root);
    match openff(root, engine, &[], &mut case) {
        Ok(()) => case,
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

/// The comparison must notice one improper rule that was not applied.
pub(super) fn run_negative_openff(root: &Path) -> CaseReport {
    let mut case = openff_case("negative_forcefield_openff_improper", "AMBER", root);
    if let Err(error) = openff(root, VsEngine::Amber, &[AMIDE_IMPROPER], &mut case) {
        return fail_case(&mut case, error.to_string());
    }
    if case.comparison.as_ref().is_none_or(|result| result.passed) {
        return fail_case(&mut case, "the missing improper was not detected");
    }
    case.status = ValidationStatus::Passed;
    case.reason = Some("the missing improper was rejected as expected".to_owned());
    case
}
