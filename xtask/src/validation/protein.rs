//! Full solvated ff19SB + OPC protein acceptance across AMBER, GROMACS, and OpenMM.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::time::Instant;

use mol_core::Frame;
use mol_model::{BoundaryCondition, LongRangeElectrostatics, PmeSettings, PotentialSwitch};
use molecular_sdk::{MergeOptions, SliceOptions};

use super::*;

const LEAP_IN: &str = "tests/fixtures/amber/protein-leap.in";
const UBQ_PDB: &str = "tests/fixtures/amber/ubq.pdb";
const FIXTURES: [(&str, &str); 2] = [(LEAP_IN, "protein-leap.in"), (UBQ_PDB, "ubq.pdb")];
const BETA_PER_NM: f64 = 3.0;
const CUTOFF_NM: f64 = 0.9;
const PME_ORDER: u32 = 5;
const GRID_A: [u32; 3] = [64, 64, 72];
const GRID_B: [u32; 3] = [72, 72, 80];
/// Each thread sums pair energies in single precision, so more threads lose less. Measured
/// on this system 2026-12-27: about 40 kJ/mol between 1 and 8 threads, a few kJ/mol above.
const GROMACS_THREADS: usize = 32;
/// Relative Coulomb changes used to measure GROMACS rounding. They span the factor between
/// the AMBER and SDK Coulomb constants (3.5e-5).
const COULOMB_PROBES: [f64; 6] = [-5.0e-5, -3.0e-5, -1.0e-5, 1.0e-5, 3.0e-5, 5.0e-5];

#[derive(Debug, Clone, Copy)]
struct Noise {
    energy: f64,
    force: f64,
    torque: f64,
}

impl Noise {
    fn combine(self, other: Self) -> Self {
        Self {
            energy: self.energy + other.energy,
            force: self.force + other.force,
            torque: self.torque + other.torque,
        }
    }
}

static NOISE: OnceLock<Result<BTreeMap<VsEngine, Noise>, String>> = OnceLock::new();

struct GeneratedProtein {
    _directory: tempfile::TempDir,
    prmtop: PathBuf,
    rigid_inpcrd: PathBuf,
    base: molecular_sdk::LoadedSystem,
    water_atoms: Vec<[usize; 4]>,
    hashes: BTreeMap<String, String>,
    atom_count: usize,
    water_count: usize,
    ion_count: usize,
    cmap_terms: usize,
    cmap_grids: usize,
}

static PROTEIN: OnceLock<Result<GeneratedProtein, String>> = OnceLock::new();

struct Tools {
    tleap: PathBuf,
    amber: PathBuf,
    gromacs: PathBuf,
    openmm: PathBuf,
}

impl Tools {
    fn find() -> Option<Self> {
        Some(Self {
            tleap: find_executable("tleap")?,
            amber: find_executable("sander").or_else(|| find_executable("pmemd"))?,
            gromacs: find_executable("gmx")?,
            openmm: find_openmm_prefix()?,
        })
    }
}

#[derive(Debug, Clone)]
struct EngineFiles {
    topology: PathBuf,
    coordinates: PathBuf,
    settings: PathBuf,
}

impl EngineFiles {
    fn new(directory: &Path, engine: VsEngine, name: &str) -> Self {
        let [topology, coordinates, settings] = match engine {
            VsEngine::Amber => ["prmtop", "inpcrd", "mdin"],
            VsEngine::Gromacs => ["top", "gro", "mdp"],
            VsEngine::OpenMm => ["xml", "txt", "mdp"],
        };
        Self {
            topology: directory.join(format!("{name}.{topology}")),
            coordinates: directory.join(format!("{name}.{coordinates}")),
            settings: directory.join(format!("{name}.{settings}")),
        }
    }
}

fn hash(path: &Path) -> std::io::Result<String> {
    Ok(format!("{:x}", Sha256::digest(fs::read(path)?)))
}

fn generate(root: &Path, tools: &Tools) -> Result<GeneratedProtein, String> {
    let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
    fs::copy(root.join(LEAP_IN), directory.path().join("protein-leap.in"))
        .map_err(|error| error.to_string())?;
    fs::copy(root.join(UBQ_PDB), directory.path().join("ubq.pdb"))
        .map_err(|error| error.to_string())?;
    let mut commands = Vec::new();
    run_command(
        &tools.tleap,
        &["-f", "protein-leap.in"],
        directory.path(),
        None,
        &mut commands,
    )
    .map_err(|error| format!("tleap failed: {error}"))?;
    let prmtop = directory.path().join("sys.prmtop");
    let inpcrd = directory.path().join("sys.inpcrd");
    let mut system = molecular_sdk::load_system(
        &prmtop,
        Some(&inpcrd),
        &molecular_sdk::SystemLoadOptions::default(),
    )
    .map_err(|error| format!("generated AMBER load failed: {error}"))?;
    let water_atoms = water_atoms(&system)?;
    rigidify_water(&mut system, &water_atoms)?;
    let rigid_inpcrd = directory.path().join("rigid.inpcrd");
    write_inpcrd(&rigid_inpcrd, &system)?;
    let mut base = molecular_sdk::load_system(
        &prmtop,
        Some(&rigid_inpcrd),
        &molecular_sdk::SystemLoadOptions::default(),
    )
    .map_err(|error| format!("rigid AMBER load failed: {error}"))?;
    configure_pme_xyz(&mut base.hamiltonian.settings, GRID_A);
    let mut hashes = BTreeMap::new();
    hashes.insert(
        "protein-leap.in".to_owned(),
        hash(&root.join(LEAP_IN)).map_err(|e| e.to_string())?,
    );
    hashes.insert(
        "ubq.pdb".to_owned(),
        hash(&root.join(UBQ_PDB)).map_err(|e| e.to_string())?,
    );
    hashes.insert(
        "sys.prmtop".to_owned(),
        hash(&prmtop).map_err(|e| e.to_string())?,
    );
    hashes.insert(
        "sys.inpcrd".to_owned(),
        hash(&inpcrd).map_err(|e| e.to_string())?,
    );
    hashes.insert(
        "rigid.inpcrd".to_owned(),
        hash(&rigid_inpcrd).map_err(|e| e.to_string())?,
    );
    let ion_count = system
        .structure
        .atoms
        .iter()
        .filter(|atom| matches!(atom.element.as_deref(), Some("Na") | Some("Cl")))
        .count();
    Ok(GeneratedProtein {
        _directory: directory,
        prmtop,
        rigid_inpcrd,
        atom_count: system.structure.atoms.len(),
        water_count: water_atoms.len(),
        ion_count,
        cmap_terms: system
            .hamiltonian
            .terms
            .iter()
            .filter(|term| matches!(term, mol_model::PotentialTerm::Cmap { .. }))
            .count(),
        cmap_grids: system.hamiltonian.cmap_grids.len(),
        water_atoms,
        hashes,
        base,
    })
}

fn protein(root: &Path, tools: &Tools) -> Result<&'static GeneratedProtein, String> {
    PROTEIN
        .get_or_init(|| generate(root, tools))
        .as_ref()
        .map_err(Clone::clone)
}

fn water_atoms(system: &molecular_sdk::LoadedSystem) -> Result<Vec<[usize; 4]>, String> {
    let mut waters = Vec::new();
    for residue in &system.structure.residues {
        if residue.name != "WAT" {
            continue;
        }
        let atoms = system
            .structure
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, atom)| atom.residue == Some(residue.id))
            .map(|(index, _)| index)
            .collect::<Vec<_>>();
        if atoms.len() != 4 {
            return Err(format!(
                "water residue has {} atoms instead of four",
                atoms.len()
            ));
        }
        waters.push([atoms[0], atoms[1], atoms[2], atoms[3]]);
    }
    if waters.is_empty() {
        return Err("generated system has no WAT residues".to_owned());
    }
    Ok(waters)
}

fn write_inpcrd(path: &Path, system: &molecular_sdk::LoadedSystem) -> Result<(), String> {
    let frame = system
        .coordinates
        .as_ref()
        .ok_or_else(|| "protein system has no coordinates".to_owned())?;
    AmberInpcrdWriter::write_path(
        path,
        &AmberCoordinates {
            frame: frame.clone(),
            title: "rigid OPC protein acceptance".to_owned(),
        },
    )
    .map_err(|error| error.to_string())
}

fn rigidify_water(
    system: &mut molecular_sdk::LoadedSystem,
    waters: &[[usize; 4]],
) -> Result<(), String> {
    let frame = system
        .coordinates
        .as_mut()
        .ok_or_else(|| "protein system has no coordinates".to_owned())?;
    let mut positions = frame.positions().to_vec();
    let Some(first_water) = waters.first().copied() else {
        return Err("no water to rigidify".to_owned());
    };
    let [oxygen, first_hydrogen, second_hydrogen, extra_point] = first_water;
    let bond_length = |first: usize, second: usize| -> Result<f64, String> {
        system
            .hamiltonian
            .terms
            .iter()
            .find_map(|term| match term {
                mol_model::PotentialTerm::BondHarmonic {
                    atoms, equilibrium, ..
                } => {
                    let pair = [atoms[0].index(), atoms[1].index()];
                    (pair == [first, second] || pair == [second, first])
                        .then_some(equilibrium.as_nm())
                }
                _ => None,
            })
            .ok_or_else(|| format!("missing water bond {first}-{second}"))
    };
    let length_oh = bond_length(oxygen, first_hydrogen)?;
    let length_hh = bond_length(first_hydrogen, second_hydrogen)?;
    let half = length_hh / 2.0;
    let height = (length_oh * length_oh - half * half).sqrt();
    if height <= 0.0 {
        return Err("rigid water geometry is degenerate".to_owned());
    }
    let length_ep = system
        .topology
        .virtual_sites
        .iter()
        .find(|site| site.atom.index() == extra_point)
        .and_then(|site| match &site.geometry {
            mol_model::VirtualSiteGeometry::Linear { weights } if weights.len() == 3 => {
                Some((weights[1] + weights[2]) * height)
            }
            _ => None,
        })
        .ok_or_else(|| "water extra point has no supported linear geometry".to_owned())?;
    let normalize = |vector: [f64; 3]| -> Result<[f64; 3], String> {
        let length = vector.iter().map(|value| value * value).sum::<f64>().sqrt();
        if length <= 1.0e-12 {
            return Err("water orientation is degenerate".to_owned());
        }
        Ok(vector.map(|value| value / length))
    };
    for &[oxygen, first_hydrogen, second_hydrogen, extra_point] in waters {
        let o = point(&positions, oxygen);
        let first = subtract(point(&positions, first_hydrogen), o);
        let second = subtract(point(&positions, second_hydrogen), o);
        let axis = normalize(add(normalize(first)?, normalize(second)?))?;
        let side = subtract(first, second);
        let side = normalize(subtract(side, scale(axis, dot(side, axis))))?;
        let first_new = add(o, add(scale(axis, height), scale(side, half)));
        let second_new = add(o, subtract(scale(axis, height), scale(side, half)));
        let ep_new = add(o, scale(axis, length_ep));
        set_point(&mut positions, first_hydrogen, first_new);
        set_point(&mut positions, second_hydrogen, second_new);
        set_point(&mut positions, extra_point, ep_new);
    }
    frame
        .set_positions(positions)
        .map_err(|error| error.to_string())
}

fn configure_pme_xyz(settings: &mut mol_model::SimulationSettings, grid: [u32; 3]) {
    settings.boundary = BoundaryCondition::Periodic;
    settings.long_range_electrostatics = LongRangeElectrostatics::Pme;
    settings.cutoff = Some(mol_core::Length::new(CUTOFF_NM));
    settings.pme = Some(PmeSettings {
        beta_per_nm: Some(BETA_PER_NM),
        nx: Some(grid[0]),
        ny: Some(grid[1]),
        nz: Some(grid[2]),
        fourier_spacing_nm: None,
        interpolation_order: Some(PME_ORDER),
    });
    settings.force_switch = mol_model::ForceSwitch::None;
    settings.lj_potential_switch = PotentialSwitch::None;
    settings.coulomb_potential_switch = PotentialSwitch::None;
    settings.switch_distance = None;
    settings.dielectric_constant = None;
    settings.reaction_field_dielectric_constant = None;
}

fn point(positions: &[f64], atom: usize) -> [f64; 3] {
    [
        positions[atom * 3],
        positions[atom * 3 + 1],
        positions[atom * 3 + 2],
    ]
}

fn set_point(positions: &mut [f64], atom: usize, value: [f64; 3]) {
    positions[atom * 3..atom * 3 + 3].copy_from_slice(&value);
}

fn add(left: [f64; 3], right: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|axis| left[axis] + right[axis])
}

fn subtract(left: [f64; 3], right: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|axis| left[axis] - right[axis])
}

fn scale(vector: [f64; 3], factor: f64) -> [f64; 3] {
    vector.map(|value| value * factor)
}

fn dot(left: [f64; 3], right: [f64; 3]) -> f64 {
    left.iter()
        .zip(right)
        .map(|(left, right)| left * right)
        .sum()
}

fn frame_of(system: &molecular_sdk::LoadedSystem) -> Result<Frame, String> {
    system
        .coordinates
        .clone()
        .ok_or_else(|| "protein system has no coordinates".to_owned())
}

fn write_input(
    mut loaded: molecular_sdk::LoadedSystem,
    engine: VsEngine,
    files: &EngineFiles,
    grid: [u32; 3],
    constraints: molecular_sdk::ConstraintMode,
    original_amber: Option<&GeneratedProtein>,
) -> Result<(), String> {
    if engine == VsEngine::Amber {
        if let Some(original) = original_amber {
            fs::copy(&original.prmtop, &files.topology).map_err(|error| error.to_string())?;
            write_inpcrd(&files.coordinates, &loaded)?;
            return Ok(());
        }
    }
    configure_pme_xyz(&mut loaded.hamiltonian.settings, grid);
    let target = match engine {
        VsEngine::Amber => molecular_sdk::SystemFormat::AmberPrmtopInpcrd,
        VsEngine::Gromacs => molecular_sdk::SystemFormat::GromacsTopology,
        VsEngine::OpenMm => molecular_sdk::SystemFormat::OpenMmSystemXml,
    };
    let prepared = molecular_sdk::prepare_conversion(
        loaded,
        target,
        &molecular_sdk::ConversionOptions {
            policy: vs_conversion_policy(),
            openmm_method: Some(molecular_sdk::OpenMmMethod::Pme),
            gromacs_method: Some(molecular_sdk::GromacsMethod::Pme),
            cutoff_nm: Some(CUTOFF_NM),
            constraints,
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    )
    .map_err(|error| format!("SDK {:?} plan failed: {error}", engine))?;
    if !prepared.plan.execution_ready {
        return Err(format!(
            "SDK {:?} plan blocked: {:?}",
            engine, prepared.plan.blockers
        ));
    }
    let coordinates = match engine {
        VsEngine::Amber | VsEngine::Gromacs => Some(files.coordinates.as_path()),
        VsEngine::OpenMm => None,
    };
    let settings = (engine == VsEngine::Gromacs).then_some(files.settings.as_path());
    molecular_sdk::write_prepared_system(&prepared, &files.topology, coordinates, settings)
        .map_err(|error| format!("SDK {:?} write failed: {error}", engine))?;
    if engine == VsEngine::Gromacs && !prepared.loaded.topology.constraints.is_empty() {
        keep_input_coordinates(&files.settings)?;
    }
    if engine == VsEngine::OpenMm {
        let frame = prepared
            .loaded
            .coordinates
            .as_ref()
            .ok_or_else(|| "OpenMM input has no coordinates".to_owned())?;
        let mut positions = frame.positions().to_vec();
        prepared
            .loaded
            .topology
            .reconstruct_virtual_sites(&mut positions)
            .map_err(|error| error.to_string())?;
        write_openmm_coordinates(&files.coordinates, &positions)
            .map_err(|error| error.to_string())?;
    }
    Ok(())
}

/// With `continuation = no`, mdrun moves atoms onto their constraints before step 0, so
/// the engines would be compared at different coordinates.
fn keep_input_coordinates(settings: &Path) -> Result<(), String> {
    let mdp = fs::read_to_string(settings).map_err(|error| error.to_string())?;
    fs::write(
        settings,
        mdp.replace("continuation = no", "continuation = yes"),
    )
    .map_err(|error| error.to_string())
}

fn read_input(
    engine: VsEngine,
    files: &EngineFiles,
    frame: &Frame,
) -> Result<molecular_sdk::LoadedSystem, String> {
    let mut loaded = match engine {
        VsEngine::Amber => molecular_sdk::load_system(
            &files.topology,
            Some(&files.coordinates),
            &molecular_sdk::SystemLoadOptions::default(),
        )
        .map_err(|error| error.to_string()),
        VsEngine::Gromacs => molecular_sdk::load_system(
            &files.topology,
            Some(&files.coordinates),
            &molecular_sdk::SystemLoadOptions {
                mdp: Some(files.settings.clone()),
                ..molecular_sdk::SystemLoadOptions::default()
            },
        )
        .map_err(|error| error.to_string()),
        VsEngine::OpenMm => load_openmm_with_txt(
            &files.topology,
            &files.coordinates,
            BETA_PER_NM,
            GRID_A[0],
            PME_ORDER,
        )
        .map_err(|error| error.to_string()),
    }
    .map_err(|error| format!("SDK {:?} reload failed: {error}", engine))?;
    loaded.coordinates = Some(frame.clone());
    if let Some(cell) = frame.cell() {
        loaded.cell = Some(*cell);
    }
    Ok(loaded)
}

#[allow(clippy::too_many_arguments)]
fn run_engine(
    root: &Path,
    tools: &Tools,
    engine: VsEngine,
    files: &EngineFiles,
    frame: &Frame,
    grid: [u32; 3],
    constrained: bool,
    case: &mut CaseReport,
) -> Result<Values, String> {
    match engine {
        VsEngine::Amber => amber_external_xyz(
            &tools.amber,
            &files.topology,
            &files.coordinates,
            grid,
            constrained,
            &mut case.commands,
        ),
        VsEngine::Gromacs => gromacs_external_paths_with_trr_threads(
            &tools.gromacs,
            &files.topology,
            &files.coordinates,
            &files.settings,
            frame,
            GROMACS_THREADS,
            frame.positions().len(),
            &mut case.commands,
        ),
        VsEngine::OpenMm => openmm_external_paths(
            root,
            &tools.openmm,
            &files.topology,
            &files.coordinates,
            case,
        ),
    }
    .map_err(|error| error.to_string())
}

/// `opt_infl=0` selects the plain smooth-PME influence function that OpenMM and GROMACS
/// use; sander's optimized one shifts this system by 0.6 kJ/mol.
fn amber_external_xyz(
    tool: &Path,
    topology: &Path,
    coordinates: &Path,
    grid: [u32; 3],
    constrained: bool,
    commands: &mut Vec<String>,
) -> std::io::Result<Values> {
    let temp = tempfile::tempdir()?;
    let (ntc, ntf) = if constrained { (2, 2) } else { (1, 1) };
    fs::write(
        temp.path().join("min.in"),
        format!(
            "SDK protein PME single point\n &cntrl\n  imin=0, nstlim=1, irest=0, ntx=1, ntb=1, igb=0, cut={cutoff},\n  ntc={ntc}, ntf={ntf}, ntpr=1, ntt=0, tempi=0.0\n /\n &ewald\n  nfft1={}, nfft2={}, nfft3={}, ew_coeff={}, order={}, vdwmeth=0, opt_infl=0, skinnb=0\n /\n &debugf\n  do_debugf=1, dumpfrc=1\n /\n",
            grid[0],
            grid[1],
            grid[2],
            BETA_PER_NM / 10.0,
            PME_ORDER,
            cutoff = CUTOFF_NM * 10.0,
        ),
    )?;
    run_command(
        tool,
        &[
            "-O",
            "-i",
            "min.in",
            "-o",
            "min.out",
            "-p",
            topology
                .to_str()
                .ok_or_else(|| std::io::Error::other("non-UTF8 prmtop path"))?,
            "-c",
            coordinates
                .to_str()
                .ok_or_else(|| std::io::Error::other("non-UTF8 inpcrd path"))?,
            "-r",
            "restrt",
            "-x",
            "mdcrd",
        ],
        temp.path(),
        None,
        commands,
    )?;
    let (energy, forces) =
        parse_amber_force_dump(&fs::read_to_string(temp.path().join("forcedump.dat"))?)?;
    Ok(Values {
        energy_kj_per_mol: energy * AMBER_KCAL_TO_KJ,
        forces_kj_per_mol_nm: forces
            .into_iter()
            .map(|force| force * AMBER_KCAL_TO_KJ / AMBER_ANGSTROM_TO_NM)
            .collect(),
    })
}

fn perturbed_frame(frame: &Frame) -> Result<Frame, String> {
    let mut perturbed = frame.clone();
    let positions = frame
        .positions()
        .iter()
        .enumerate()
        .map(|(index, value)| {
            let delta = (((index * 37 + 11) % 101) as f64 - 50.0) * 2.0e-10;
            value + delta
        })
        .collect::<Vec<_>>();
    perturbed
        .set_positions(positions)
        .map_err(|error| error.to_string())?;
    Ok(perturbed)
}

fn value_difference(left: &Values, right: &Values) -> Result<(f64, f64), String> {
    if left.forces_kj_per_mol_nm.len() != right.forces_kj_per_mol_nm.len() {
        return Err("force length mismatch while measuring noise".to_owned());
    }
    Ok((
        (left.energy_kj_per_mol - right.energy_kj_per_mol).abs(),
        left.forces_kj_per_mol_nm
            .iter()
            .zip(&right.forces_kj_per_mol_nm)
            .map(|(left, right)| (left - right).abs())
            .fold(0.0_f64, f64::max),
    ))
}

fn water_torque_difference(
    left: &Values,
    right: &Values,
    positions: &[f64],
    waters: &[[usize; 4]],
) -> Result<f64, String> {
    let mut maximum = 0.0_f64;
    for &[oxygen, first_hydrogen, second_hydrogen, _] in waters {
        let origin = point(positions, oxygen);
        let mut left_torque = [0.0; 3];
        let mut right_torque = [0.0; 3];
        for hydrogen in [first_hydrogen, second_hydrogen] {
            let arm = subtract(point(positions, hydrogen), origin);
            let left_force = [
                left.forces_kj_per_mol_nm[hydrogen * 3],
                left.forces_kj_per_mol_nm[hydrogen * 3 + 1],
                left.forces_kj_per_mol_nm[hydrogen * 3 + 2],
            ];
            let right_force = [
                right.forces_kj_per_mol_nm[hydrogen * 3],
                right.forces_kj_per_mol_nm[hydrogen * 3 + 1],
                right.forces_kj_per_mol_nm[hydrogen * 3 + 2],
            ];
            let left_cross = cross(arm, left_force);
            let right_cross = cross(arm, right_force);
            for axis in 0..3 {
                left_torque[axis] += left_cross[axis];
                right_torque[axis] += right_cross[axis];
            }
        }
        for axis in 0..3 {
            maximum = maximum.max((left_torque[axis] - right_torque[axis]).abs());
        }
    }
    Ok(maximum)
}

fn cross(left: [f64; 3], right: [f64; 3]) -> [f64; 3] {
    [
        left[1] * right[2] - left[2] * right[1],
        left[2] * right[0] - left[0] * right[2],
        left[0] * right[1] - left[1] * right[0],
    ]
}

/// Energy rounding of mixed-precision GROMACS.
///
/// The potential is exactly linear in a common factor on all Coulomb interactions, so the
/// spread around the fitted line is numerical. A 1e-8 nm displacement cannot show it: that
/// is below the resolution of single-precision coordinates.
fn gromacs_energy_rounding(
    root: &Path,
    tools: &Tools,
    generated: &GeneratedProtein,
    unscaled_energy: f64,
) -> Result<f64, String> {
    let probe = |change: f64| -> Result<(f64, f64), String> {
        let temp = tempfile::tempdir().map_err(|error| error.to_string())?;
        let frame = frame_of(&generated.base)?;
        let files = EngineFiles::new(temp.path(), VsEngine::Gromacs, "probe");
        let mut loaded = generated.base.clone();
        scale_coulomb(&mut loaded, 1.0 + change);
        write_input(
            loaded,
            VsEngine::Gromacs,
            &files,
            GRID_A,
            molecular_sdk::ConstraintMode::None,
            None,
        )?;
        let mut case = base_case("protein_noise_probe", "GROMACS", &FIXTURES, root);
        let values = run_engine(
            root,
            tools,
            VsEngine::Gromacs,
            &files,
            &frame,
            GRID_A,
            false,
            &mut case,
        )?;
        Ok((change, values.energy_kj_per_mol))
    };
    let mut points = std::thread::scope(|scope| {
        let probe = &probe;
        COULOMB_PROBES
            .map(|change| scope.spawn(move || probe(change)))
            .into_iter()
            .map(|worker| {
                worker
                    .join()
                    .unwrap_or_else(|payload| std::panic::resume_unwind(payload))
            })
            .collect::<Result<Vec<_>, String>>()
    })?;
    points.push((0.0, unscaled_energy));
    Ok(spread_around_line(&points))
}

/// Range of the residuals of a least-squares line through `points`.
fn spread_around_line(points: &[(f64, f64)]) -> f64 {
    let count = points.len() as f64;
    let mean_x = points.iter().map(|(x, _)| x).sum::<f64>() / count;
    let mean_y = points.iter().map(|(_, y)| y).sum::<f64>() / count;
    let covariance = points
        .iter()
        .map(|(x, y)| (x - mean_x) * (y - mean_y))
        .sum::<f64>();
    let variance = points
        .iter()
        .map(|(x, _)| (x - mean_x).powi(2))
        .sum::<f64>();
    let slope = covariance / variance;
    let (low, high) = points
        .iter()
        .map(|(x, y)| y - mean_y - slope * (x - mean_x))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), value| {
            (low.min(value), high.max(value))
        });
    high - low
}

fn initialize_noise(root: &Path, tools: &Tools) -> Result<BTreeMap<VsEngine, Noise>, String> {
    let generated = protein(root, tools)?;
    let mut result = BTreeMap::new();
    for engine in [VsEngine::Amber, VsEngine::Gromacs, VsEngine::OpenMm] {
        let temp = tempfile::tempdir().map_err(|error| error.to_string())?;
        let frame = frame_of(&generated.base)?;
        let perturbed = perturbed_frame(&frame)?;
        let mut runs = Vec::new();
        for (name, run_frame, grid) in [
            ("grid_a", frame.clone(), GRID_A),
            ("grid_b", frame.clone(), GRID_B),
            ("perturbed", perturbed, GRID_A),
        ] {
            let files = EngineFiles::new(temp.path(), engine, name);
            let mut loaded = generated.base.clone();
            loaded.coordinates = Some(run_frame.clone());
            write_input(
                loaded,
                engine,
                &files,
                grid,
                molecular_sdk::ConstraintMode::None,
                (engine == VsEngine::Amber).then_some(generated),
            )?;
            let mut case = base_case("protein_noise_probe", engine.label(), &FIXTURES, root);
            let values = run_engine(
                root, tools, engine, &files, &run_frame, grid, false, &mut case,
            )?;
            runs.push((run_frame, values));
        }
        let (grid_energy, grid_force) = value_difference(&runs[0].1, &runs[1].1)?;
        let (coordinate_energy, coordinate_force) = value_difference(&runs[0].1, &runs[2].1)?;
        let grid_torque = water_torque_difference(
            &runs[0].1,
            &runs[1].1,
            runs[0].0.positions(),
            &generated.water_atoms,
        )?;
        let coordinate_torque = water_torque_difference(
            &runs[0].1,
            &runs[2].1,
            runs[0].0.positions(),
            &generated.water_atoms,
        )?;
        let rounding = if engine == VsEngine::Gromacs {
            gromacs_energy_rounding(root, tools, generated, runs[0].1.energy_kj_per_mol)?
        } else {
            0.0
        };
        result.insert(
            engine,
            Noise {
                energy: grid_energy.max(coordinate_energy).max(rounding),
                force: grid_force.max(coordinate_force),
                torque: grid_torque.max(coordinate_torque),
            },
        );
    }
    Ok(result)
}

fn noise(root: &Path, tools: &Tools) -> Result<&'static BTreeMap<VsEngine, Noise>, String> {
    NOISE
        .get_or_init(|| initialize_noise(root, tools))
        .as_ref()
        .map_err(Clone::clone)
}

fn peak_rss_kb() -> Option<u64> {
    let status = fs::read_to_string("/proc/self/status").ok()?;
    status.lines().find_map(|line| {
        line.strip_prefix("VmHWM:")
            .and_then(|value| value.split_whitespace().next())
            .and_then(|value| value.parse::<u64>().ok())
    })
}

pub(super) fn run_noise(root: &Path) -> CaseReport {
    let mut case = base_case("protein_noise_and_performance", "all", &FIXTURES, root);
    let Some(tools) = Tools::find() else {
        return skip_case(
            &mut case,
            "tleap, sander/pmemd, gmx, and OpenMM are required",
        );
    };
    case.tool = Some("tleap + sander/pmemd + gmx + OpenMM".to_owned());
    let generated = match protein(root, &tools) {
        Ok(generated) => generated,
        Err(error) => return fail_case(&mut case, error),
    };
    case.fixture_sha256.extend(generated.hashes.clone());
    let started = Instant::now();
    let mut loaded = match molecular_sdk::load_system(
        &generated.prmtop,
        Some(&generated.rigid_inpcrd),
        &molecular_sdk::SystemLoadOptions::default(),
    ) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    configure_pme_xyz(&mut loaded.hamiltonian.settings, GRID_A);
    let read_ms = started.elapsed().as_secs_f64() * 1000.0;
    let started = Instant::now();
    let prepared = match molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::GromacsTopology,
        &molecular_sdk::ConversionOptions {
            policy: vs_conversion_policy(),
            gromacs_method: Some(molecular_sdk::GromacsMethod::Pme),
            cutoff_nm: Some(CUTOFF_NM),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    ) {
        Ok(prepared) => prepared,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let convert_ms = started.elapsed().as_secs_f64() * 1000.0;
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let started = Instant::now();
    if let Err(error) = molecular_sdk::write_prepared_system(
        &prepared,
        &temp.path().join("performance.top"),
        Some(&temp.path().join("performance.gro")),
        Some(&temp.path().join("performance.mdp")),
    ) {
        return fail_case(&mut case, error.to_string());
    }
    let write_ms = started.elapsed().as_secs_f64() * 1000.0;
    let peak_rss_kb = peak_rss_kb();
    let measured = match noise(root, &tools) {
        Ok(noise) => noise,
        Err(error) => return fail_case(&mut case, error),
    };
    let metrics = serde_json::json!({
        "atoms": generated.atom_count,
        "waters": generated.water_count,
        "ions": generated.ion_count,
        "cmap_terms": generated.cmap_terms,
        "cmap_grids": generated.cmap_grids,
        "grid_a": GRID_A,
        "grid_b": GRID_B,
        "coordinate_perturbation_nm": 1.0e-8,
        "noise": measured.iter().map(|(engine, noise)| {
            (format!("{engine:?}"), serde_json::json!({
                "energy_kj_per_mol": noise.energy,
                "force_kj_per_mol_nm": noise.force,
                "torque_kj_per_mol": noise.torque,
            }))
        }).collect::<BTreeMap<_, _>>(),
        "read_ms": read_ms,
        "convert_ms": convert_ms,
        "write_gromacs_ms": write_ms,
        "peak_rss_kb": peak_rss_kb,
        "profile": if cfg!(debug_assertions) { "debug" } else { "release" },
    });
    case.metrics = Some(metrics);
    case.status = ValidationStatus::Passed;
    case.reason = Some("protein noise measured and frozen for cross-engine comparisons".to_owned());
    case
}

fn compare_protein(
    reference: &Values,
    external: &Values,
    positions: &[f64],
    waters: &[[usize; 4]],
    involves_amber: bool,
    tolerance: Noise,
) -> Comparison {
    if reference.forces_kj_per_mol_nm.len() != external.forces_kj_per_mol_nm.len()
        || !reference.energy_kj_per_mol.is_finite()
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
            first_failure: Some("protein force length mismatch or non-finite value".to_owned()),
        };
    }
    if !involves_amber {
        return compare_with_tolerances(
            reference,
            external,
            tolerance.force,
            0.0,
            tolerance.energy,
            0.0,
        );
    }
    let energy_abs_error = (external.energy_kj_per_mol - reference.energy_kj_per_mol).abs();
    let energy_rel_error = relative_error(energy_abs_error, reference.energy_kj_per_mol);
    let atom_count = reference.forces_kj_per_mol_nm.len() / 3;
    let mut is_water_atom = vec![false; atom_count];
    for &[oxygen, first, second, extra] in waters {
        is_water_atom[oxygen] = true;
        is_water_atom[first] = true;
        is_water_atom[second] = true;
        is_water_atom[extra] = true;
    }
    let mut max_atom_force = 0.0_f64;
    let mut max_atom_relative = 0.0_f64;
    let mut first_failure = None;
    for (atom, is_water) in is_water_atom.iter().enumerate() {
        if *is_water {
            continue;
        }
        for axis in 0..3 {
            let index = atom * 3 + axis;
            let expected = reference.forces_kj_per_mol_nm[index];
            let actual = external.forces_kj_per_mol_nm[index];
            let absolute = (actual - expected).abs();
            let relative = relative_error(absolute, expected);
            max_atom_force = max_atom_force.max(absolute);
            max_atom_relative = max_atom_relative.max(relative);
            if first_failure.is_none() && absolute > tolerance.force {
                first_failure = Some(format!(
                    "protein/ion force component {index}: reference {expected:.12}, external {actual:.12}, absolute error {absolute:.6}"
                ));
            }
        }
    }
    let mut max_net_force = 0.0_f64;
    let mut max_net_relative = 0.0_f64;
    let mut max_torque = 0.0_f64;
    let mut max_vs_force = 0.0_f64;
    for &[oxygen, first, second, extra] in waters {
        for axis in 0..3 {
            max_vs_force = max_vs_force
                .max(reference.forces_kj_per_mol_nm[extra * 3 + axis].abs())
                .max(external.forces_kj_per_mol_nm[extra * 3 + axis].abs());
            let expected = (0..3)
                .map(|offset| {
                    reference.forces_kj_per_mol_nm[([oxygen, first, second][offset]) * 3 + axis]
                })
                .sum::<f64>();
            let actual = (0..3)
                .map(|offset| {
                    external.forces_kj_per_mol_nm[([oxygen, first, second][offset]) * 3 + axis]
                })
                .sum::<f64>();
            let absolute = (actual - expected).abs();
            let relative = relative_error(absolute, expected);
            max_net_force = max_net_force.max(absolute);
            max_net_relative = max_net_relative.max(relative);
            if first_failure.is_none() && absolute > tolerance.force {
                first_failure = Some(format!(
                    "water net force axis {axis}: reference {expected:.12}, external {actual:.12}, absolute error {absolute:.6}"
                ));
            }
        }
        let origin = point(positions, oxygen);
        let mut expected_torque = [0.0; 3];
        let mut actual_torque = [0.0; 3];
        for hydrogen in [first, second] {
            let arm = subtract(point(positions, hydrogen), origin);
            let expected_force = [
                reference.forces_kj_per_mol_nm[hydrogen * 3],
                reference.forces_kj_per_mol_nm[hydrogen * 3 + 1],
                reference.forces_kj_per_mol_nm[hydrogen * 3 + 2],
            ];
            let actual_force = [
                external.forces_kj_per_mol_nm[hydrogen * 3],
                external.forces_kj_per_mol_nm[hydrogen * 3 + 1],
                external.forces_kj_per_mol_nm[hydrogen * 3 + 2],
            ];
            let expected_cross = cross(arm, expected_force);
            let actual_cross = cross(arm, actual_force);
            for axis in 0..3 {
                expected_torque[axis] += expected_cross[axis];
                actual_torque[axis] += actual_cross[axis];
            }
        }
        for axis in 0..3 {
            let absolute = (actual_torque[axis] - expected_torque[axis]).abs();
            max_torque = max_torque.max(absolute);
            if first_failure.is_none() && absolute > tolerance.torque {
                first_failure = Some(format!(
                    "water torque axis {axis}: reference {:.12}, external {:.12}, absolute error {absolute:.6}",
                    expected_torque[axis], actual_torque[axis]
                ));
            }
        }
    }
    let energy_passed = energy_abs_error <= tolerance.energy;
    if energy_passed && first_failure.is_none() && max_vs_force > 1.0e-12 {
        first_failure = Some(format!(
            "virtual-site force is not zero: {max_vs_force:.3e}"
        ));
    }
    Comparison {
        passed: energy_passed && first_failure.is_none(),
        energy_abs_error,
        energy_rel_error,
        force_max_abs_error: max_atom_force.max(max_net_force),
        force_max_rel_error: max_atom_relative.max(max_net_relative),
        first_failure,
    }
}

fn finish_protein_case(
    case: &mut CaseReport,
    external: Values,
    positions: &[f64],
    waters: &[[usize; 4]],
    from: VsEngine,
    to: VsEngine,
    tolerance: Noise,
) -> CaseReport {
    let Some(reference) = case.reference.as_ref() else {
        return fail_case(case, "protein reference values are missing");
    };
    let involves_amber = from == VsEngine::Amber || to == VsEngine::Amber;
    let comparison = compare_protein(
        reference,
        &external,
        positions,
        waters,
        involves_amber,
        tolerance,
    );
    case.status = if comparison.passed {
        ValidationStatus::Passed
    } else {
        ValidationStatus::Failed
    };
    if !comparison.passed {
        case.reason = Some("protein energy/force comparison exceeded measured noise".to_owned());
    } else {
        case.reason = Some(format!(
            "protein comparison passed: energy_err={:.6}, force_err={:.6}",
            comparison.energy_abs_error, comparison.force_max_abs_error
        ));
    }
    case.external = Some(external);
    case.comparison = Some(comparison);
    case.clone()
}

pub(super) fn run_conversion(
    root: &Path,
    from: VsEngine,
    to: VsEngine,
    constrained_gromacs_source: bool,
) -> CaseReport {
    let id = if constrained_gromacs_source {
        "protein_gromacs_h_bonds_to_openmm".to_owned()
    } else {
        format!("protein_{}_to_{}", from.slug(), to.slug())
    };
    let mut case = base_case(&id, to.label(), &FIXTURES, root);
    let Some(tools) = Tools::find() else {
        return skip_case(
            &mut case,
            "tleap, sander/pmemd, gmx, and OpenMM are required",
        );
    };
    let generated = match protein(root, &tools) {
        Ok(generated) => generated,
        Err(error) => return fail_case(&mut case, error),
    };
    case.fixture_sha256.extend(generated.hashes.clone());
    let measured = match noise(root, &tools) {
        Ok(noise) => noise,
        Err(error) => return fail_case(&mut case, error),
    };
    let tolerance = measured[&from].combine(measured[&to]);
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let frame = match frame_of(&generated.base) {
        Ok(frame) => frame,
        Err(error) => return fail_case(&mut case, error),
    };
    let source = EngineFiles::new(temp.path(), from, "source");
    let target = EngineFiles::new(temp.path(), to, "target");
    let mut source_loaded = generated.base.clone();
    if constrained_gromacs_source {
        source_loaded = match apply_constraints(source_loaded) {
            Ok(loaded) => loaded,
            Err(error) => return fail_case(&mut case, error),
        };
    }
    if let Err(error) = write_input(
        source_loaded,
        from,
        &source,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        (from == VsEngine::Amber).then_some(generated),
    ) {
        return fail_case(&mut case, error);
    }
    let reference = match run_engine(
        root, &tools, from, &source, &frame, GRID_A, false, &mut case,
    ) {
        Ok(reference) => reference,
        Err(error) => return fail_case(&mut case, error),
    };
    case.reference = Some(reference);
    let mut loaded = match read_input(from, &source, &frame) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, error),
    };
    if from == VsEngine::Amber {
        scale_coulomb(&mut loaded, AMBER_TO_SDK_COULOMB);
    } else if to == VsEngine::Amber {
        scale_coulomb(&mut loaded, 1.0 / AMBER_TO_SDK_COULOMB);
    }
    if let Err(error) = write_input(
        loaded,
        to,
        &target,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        None,
    ) {
        return fail_case(&mut case, error);
    }
    match run_engine(root, &tools, to, &target, &frame, GRID_A, false, &mut case) {
        Ok(external) => finish_protein_case(
            &mut case,
            external,
            frame.positions(),
            &generated.water_atoms,
            from,
            to,
            tolerance,
        ),
        Err(error) => fail_case(&mut case, error),
    }
}

fn apply_constraints(
    loaded: molecular_sdk::LoadedSystem,
) -> Result<molecular_sdk::LoadedSystem, String> {
    let prepared = molecular_sdk::prepare_conversion(
        loaded,
        molecular_sdk::SystemFormat::GromacsTopology,
        &molecular_sdk::ConversionOptions {
            policy: vs_conversion_policy(),
            gromacs_method: Some(molecular_sdk::GromacsMethod::Pme),
            cutoff_nm: Some(CUTOFF_NM),
            constraints: molecular_sdk::ConstraintMode::HBonds,
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    )
    .map_err(|error| format!("constraint plan failed: {error}"))?;
    if !prepared.plan.execution_ready {
        return Err(format!(
            "constraint plan blocked: {:?}",
            prepared.plan.blockers
        ));
    }
    Ok(prepared.loaded)
}

pub(super) fn run_constrained_amber(root: &Path, to: VsEngine) -> CaseReport {
    let mut case = base_case(
        format!("protein_amber_h_bonds_to_{}", to.slug()),
        to.label(),
        &FIXTURES,
        root,
    );
    let Some(tools) = Tools::find() else {
        return skip_case(
            &mut case,
            "tleap, sander/pmemd, gmx, and OpenMM are required",
        );
    };
    let generated = match protein(root, &tools) {
        Ok(generated) => generated,
        Err(error) => return fail_case(&mut case, error),
    };
    case.fixture_sha256.extend(generated.hashes.clone());
    let measured = match noise(root, &tools) {
        Ok(noise) => noise,
        Err(error) => return fail_case(&mut case, error),
    };
    let tolerance = measured[&VsEngine::Amber].combine(measured[&to]);
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let frame = match frame_of(&generated.base) {
        Ok(frame) => frame,
        Err(error) => return fail_case(&mut case, error),
    };
    let source = EngineFiles::new(temp.path(), VsEngine::Amber, "source");
    if let Err(error) = write_input(
        generated.base.clone(),
        VsEngine::Amber,
        &source,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        Some(generated),
    ) {
        return fail_case(&mut case, error);
    }
    let reference = match run_engine(
        root,
        &tools,
        VsEngine::Amber,
        &source,
        &frame,
        GRID_A,
        true,
        &mut case,
    ) {
        Ok(reference) => reference,
        Err(error) => return fail_case(&mut case, error),
    };
    case.reference = Some(reference);
    let mut loaded = match read_input(VsEngine::Amber, &source, &frame) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, error),
    };
    scale_coulomb(&mut loaded, AMBER_TO_SDK_COULOMB);
    let loaded = match apply_constraints(loaded) {
        Ok(loaded) => loaded,
        Err(error) => return fail_case(&mut case, error),
    };
    let target = EngineFiles::new(temp.path(), to, "target");
    if let Err(error) = write_input(
        loaded,
        to,
        &target,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        None,
    ) {
        return fail_case(&mut case, error);
    }
    match run_engine(root, &tools, to, &target, &frame, GRID_A, false, &mut case) {
        Ok(external) => finish_protein_case(
            &mut case,
            external,
            frame.positions(),
            &generated.water_atoms,
            VsEngine::Amber,
            to,
            tolerance,
        ),
        Err(error) => fail_case(&mut case, error),
    }
}

pub(super) fn run_slice_merge(root: &Path) -> CaseReport {
    let mut case = base_case("protein_slice_merge_sander", "AMBER", &FIXTURES, root);
    let Some(tools) = Tools::find() else {
        return skip_case(&mut case, "tleap and sander/pmemd are required");
    };
    let generated = match protein(root, &tools) {
        Ok(generated) => generated,
        Err(error) => return fail_case(&mut case, error),
    };
    case.fixture_sha256.extend(generated.hashes.clone());
    let protein_mask = generated
        .base
        .structure
        .atoms
        .iter()
        .map(|atom| {
            atom.residue
                .and_then(|residue| generated.base.structure.residues.get(residue.index()))
                .is_some_and(|residue| !matches!(residue.name.as_str(), "WAT" | "Na+" | "Cl-"))
        })
        .collect::<Vec<_>>();
    let protein_atoms = protein_mask
        .iter()
        .enumerate()
        .filter(|(_, keep)| **keep)
        .map(|(index, _)| molecular_sdk::AtomId::from_raw(index as u32))
        .collect::<Vec<_>>();
    let solvent_atoms = protein_mask
        .iter()
        .enumerate()
        .filter(|(_, keep)| !**keep)
        .map(|(index, _)| molecular_sdk::AtomId::from_raw(index as u32))
        .collect::<Vec<_>>();
    let (protein, protein_report) =
        match molecular_sdk::slice_system(&generated.base, &protein_atoms, SliceOptions::default())
        {
            Ok(result) => result,
            Err(error) => return fail_case(&mut case, error.to_string()),
        };
    let (solvent, solvent_report) =
        match molecular_sdk::slice_system(&generated.base, &solvent_atoms, SliceOptions::default())
        {
            Ok(result) => result,
            Err(error) => return fail_case(&mut case, error.to_string()),
        };
    let (merged, merge_report) =
        match molecular_sdk::merge_systems(&[protein, solvent], &MergeOptions::default()) {
            Ok(result) => result,
            Err(error) => return fail_case(&mut case, error.to_string()),
        };
    if merged.structure.atoms.len() != generated.atom_count
        || merged
            .structure
            .atoms
            .iter()
            .zip(&generated.base.structure.atoms)
            .any(|(merged, original)| {
                merged.name != original.name || merged.element != original.element
            })
    {
        return fail_case(
            &mut case,
            "slice→merge did not restore the original atom order",
        );
    }
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let merged_topology = temp.path().join("merged.prmtop");
    let merged_coordinates = temp.path().join("merged.inpcrd");
    if let Err(error) = write_input(
        merged,
        VsEngine::Amber,
        &EngineFiles {
            topology: merged_topology.clone(),
            coordinates: merged_coordinates.clone(),
            settings: temp.path().join("merged.mdin"),
        },
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        None,
    ) {
        return fail_case(&mut case, error);
    }
    if let Err(error) = fs::copy(&generated.rigid_inpcrd, &merged_coordinates) {
        return fail_case(&mut case, error.to_string());
    }
    let frame = match frame_of(&generated.base) {
        Ok(frame) => frame,
        Err(error) => return fail_case(&mut case, error),
    };
    let reference = match run_engine(
        root,
        &tools,
        VsEngine::Amber,
        &EngineFiles {
            topology: generated.prmtop.clone(),
            coordinates: generated.rigid_inpcrd.clone(),
            settings: temp.path().join("source.mdin"),
        },
        &frame,
        GRID_A,
        false,
        &mut case,
    ) {
        Ok(reference) => reference,
        Err(error) => return fail_case(&mut case, error),
    };
    case.reference = Some(reference.clone());
    let external = match run_engine(
        root,
        &tools,
        VsEngine::Amber,
        &EngineFiles {
            topology: merged_topology,
            coordinates: merged_coordinates,
            settings: temp.path().join("merged.mdin"),
        },
        &frame,
        GRID_A,
        false,
        &mut case,
    ) {
        Ok(external) => external,
        Err(error) => return fail_case(&mut case, error),
    };
    let comparison = compare_with_tolerances(&reference, &external, 1.0e-6, 0.0, 1.0e-6, 0.0);
    case.status = if comparison.passed {
        ValidationStatus::Passed
    } else {
        ValidationStatus::Failed
    };
    case.reason = Some(format!(
        "slice→merge at identical coordinates: protein_atoms={}, solvent_atoms={}, energy_err={:.3e}, force_err={:.3e}",
        protein_report.mappings.new_to_old_atoms.len(),
        solvent_report.mappings.new_to_old_atoms.len(),
        comparison.energy_abs_error,
        comparison.force_max_abs_error
    ));
    case.external = Some(external);
    case.comparison = Some(comparison);
    case.metrics = Some(serde_json::json!({
        "protein_atoms": protein_report.mappings.new_to_old_atoms.len(),
        "solvent_atoms": solvent_report.mappings.new_to_old_atoms.len(),
        "merge_origins": merge_report.origins.len(),
    }));
    case
}

/// The solvated system from tleap, assigned again by the SDK from OpenMM's
/// ff19SB, OPC, and ion files.
pub(super) fn run_assigned(root: &Path) -> CaseReport {
    let mut case = base_case("forcefield_ff19sb_opc_to_amber", "AMBER", &FIXTURES, root);
    match assigned(root, &mut case) {
        Ok(()) => case,
        Err(error) => fail_case(&mut case, error),
    }
}

fn assigned(root: &Path, case: &mut CaseReport) -> Result<(), String> {
    use super::forcefield;
    let tools = Tools::find().ok_or("tleap, sander/pmemd, gmx, and OpenMM are required")?;
    let generated = protein(root, &tools)?;
    case.fixture_sha256.extend(generated.hashes.clone());
    let text = |error: std::io::Error| error.to_string();
    let data = forcefield::data_directory(&tools.openmm).map_err(text)?;
    let frame = frame_of(&generated.base)?;
    let mut assigned = forcefield::assign(
        generated.base.structure.clone(),
        frame.clone(),
        &data,
        &["amber19/protein.ff19SB.xml", "amber19/opc.xml"],
        case,
    )
    .map_err(text)?;
    let mut metrics = forcefield::assignment_metrics(&assigned);
    metrics["impropers_reordered"] =
        forcefield::adopt_improper_order(&mut assigned.system, &generated.base).into();
    let temp = tempfile::tempdir().map_err(text)?;
    let source = EngineFiles::new(temp.path(), VsEngine::Amber, "leap");
    let target = EngineFiles::new(temp.path(), VsEngine::Amber, "sdk");
    fs::copy(&generated.prmtop, &source.topology).map_err(text)?;
    fs::copy(&generated.rigid_inpcrd, &source.coordinates).map_err(text)?;
    write_input(
        assigned.system,
        VsEngine::Amber,
        &target,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        None,
    )?;
    fs::copy(&generated.rigid_inpcrd, &target.coordinates).map_err(text)?;
    let mut run = |files: &EngineFiles| {
        run_engine(
            root,
            &tools,
            VsEngine::Amber,
            files,
            &frame,
            GRID_A,
            false,
            case,
        )
    };
    let reference = run(&source)?;
    let external = run(&target)?;
    forcefield::finish(
        case,
        reference,
        external,
        forcefield::ROUNDED_ANGLES,
        metrics,
    );
    Ok(())
}

pub(super) fn run_negative_nacl(root: &Path) -> CaseReport {
    let mut case = base_case("protein_negative_nacl_swap", "GROMACS", &FIXTURES, root);
    let Some(tools) = Tools::find() else {
        return skip_case(
            &mut case,
            "tleap, sander/pmemd, gmx, and OpenMM are required",
        );
    };
    let generated = match protein(root, &tools) {
        Ok(generated) => generated,
        Err(error) => return fail_case(&mut case, error),
    };
    case.fixture_sha256.extend(generated.hashes.clone());
    let measured = match noise(root, &tools) {
        Ok(noise) => noise,
        Err(error) => return fail_case(&mut case, error),
    };
    let tolerance = measured[&VsEngine::Amber].combine(measured[&VsEngine::Gromacs]);
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let frame = match frame_of(&generated.base) {
        Ok(frame) => frame,
        Err(error) => return fail_case(&mut case, error),
    };
    let source = EngineFiles::new(temp.path(), VsEngine::Amber, "source");
    if let Err(error) = write_input(
        generated.base.clone(),
        VsEngine::Amber,
        &source,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        Some(generated),
    ) {
        return fail_case(&mut case, error);
    }
    let reference = match run_engine(
        root,
        &tools,
        VsEngine::Amber,
        &source,
        &frame,
        GRID_A,
        false,
        &mut case,
    ) {
        Ok(reference) => reference,
        Err(error) => return fail_case(&mut case, error),
    };
    let mut loaded = generated.base.clone();
    scale_coulomb(&mut loaded, AMBER_TO_SDK_COULOMB);
    let sodium = loaded
        .structure
        .atoms
        .iter()
        .position(|atom| atom.element.as_deref() == Some("Na"));
    let chloride = loaded
        .structure
        .atoms
        .iter()
        .position(|atom| atom.element.as_deref() == Some("Cl"));
    let (Some(sodium), Some(chloride)) = (sodium, chloride) else {
        return fail_case(&mut case, "generated system lacks Na or Cl");
    };
    let pairwise = loaded
        .hamiltonian
        .pairwise
        .as_mut()
        .ok_or_else(|| std::io::Error::other("pairwise parameters are missing"));
    let pairwise = match pairwise {
        Ok(pairwise) => pairwise,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    pairwise.charges_e.swap(sodium, chloride);
    pairwise.type_indexes.swap(sodium, chloride);
    let target = EngineFiles::new(temp.path(), VsEngine::Gromacs, "target");
    if let Err(error) = write_input(
        loaded,
        VsEngine::Gromacs,
        &target,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        None,
    ) {
        return fail_case(&mut case, error);
    }
    let external = match run_engine(
        root,
        &tools,
        VsEngine::Gromacs,
        &target,
        &frame,
        GRID_A,
        false,
        &mut case,
    ) {
        Ok(external) => external,
        Err(error) => return fail_case(&mut case, error),
    };
    let comparison = compare_protein(
        &reference,
        &external,
        frame.positions(),
        &generated.water_atoms,
        true,
        tolerance,
    );
    if comparison.passed {
        return fail_case(&mut case, "Na/Cl parameter swap was not detected");
    }
    case.status = ValidationStatus::Passed;
    case.reason = Some("Na/Cl parameter swap rejected as expected".to_owned());
    case.reference = Some(reference);
    case.external = Some(external);
    case.comparison = Some(comparison);
    case.metrics = Some(serde_json::json!({ "sodium_atom": sodium, "chloride_atom": chloride }));
    case
}

pub(super) fn run_negative_cmap(root: &Path) -> CaseReport {
    let mut case = base_case("protein_negative_cmap_grid", "OpenMM", &FIXTURES, root);
    let Some(tools) = Tools::find() else {
        return skip_case(
            &mut case,
            "tleap, sander/pmemd, gmx, and OpenMM are required",
        );
    };
    let generated = match protein(root, &tools) {
        Ok(generated) => generated,
        Err(error) => return fail_case(&mut case, error),
    };
    case.fixture_sha256.extend(generated.hashes.clone());
    let measured = match noise(root, &tools) {
        Ok(noise) => noise,
        Err(error) => return fail_case(&mut case, error),
    };
    let tolerance = measured[&VsEngine::Amber].combine(measured[&VsEngine::OpenMm]);
    let temp = match tempfile::tempdir() {
        Ok(temp) => temp,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let frame = match frame_of(&generated.base) {
        Ok(frame) => frame,
        Err(error) => return fail_case(&mut case, error),
    };
    let source = EngineFiles::new(temp.path(), VsEngine::Amber, "source");
    if let Err(error) = write_input(
        generated.base.clone(),
        VsEngine::Amber,
        &source,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        Some(generated),
    ) {
        return fail_case(&mut case, error);
    }
    let reference = match run_engine(
        root,
        &tools,
        VsEngine::Amber,
        &source,
        &frame,
        GRID_A,
        false,
        &mut case,
    ) {
        Ok(reference) => reference,
        Err(error) => return fail_case(&mut case, error),
    };
    let mut loaded = generated.base.clone();
    scale_coulomb(&mut loaded, AMBER_TO_SDK_COULOMB);
    let grid_count = loaded.hamiltonian.cmap_grids.len();
    if grid_count < 2 {
        return fail_case(&mut case, "CMAP negative control needs at least two grids");
    }
    let Some((term_index, old_grid)) =
        loaded
            .hamiltonian
            .terms
            .iter()
            .enumerate()
            .find_map(|(index, term)| match term {
                mol_model::PotentialTerm::Cmap { grid, .. } => Some((index, *grid)),
                _ => None,
            })
    else {
        return fail_case(&mut case, "generated system has no CMAP term");
    };
    let positions = match loaded.coordinates.as_ref() {
        Some(frame) => frame.positions(),
        None => return fail_case(&mut case, "CMAP negative control has no coordinates"),
    };
    let mut original_cmap = loaded.hamiltonian.clone();
    original_cmap.pairwise = None;
    original_cmap
        .terms
        .retain(|term| matches!(term, mol_model::PotentialTerm::Cmap { .. }));
    let reference_energy = match original_cmap.evaluate_reference(positions) {
        Ok(evaluation) => evaluation.energy_kj_per_mol,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let mut best = None;
    for candidate in 0..grid_count {
        if candidate == old_grid {
            continue;
        }
        let mut cmap_only = loaded.hamiltonian.clone();
        cmap_only.pairwise = None;
        cmap_only
            .terms
            .retain(|term| matches!(term, mol_model::PotentialTerm::Cmap { .. }));
        if let mol_model::PotentialTerm::Cmap { grid, .. } = &mut cmap_only.terms[0] {
            *grid = candidate;
        }
        let energy = match cmap_only.evaluate_reference(positions) {
            Ok(evaluation) => evaluation.energy_kj_per_mol,
            Err(error) => return fail_case(&mut case, error.to_string()),
        };
        let difference = (energy - reference_energy).abs();
        if best.is_none_or(|(_, best_difference)| difference > best_difference) {
            best = Some((candidate, difference));
        }
    }
    let Some((new_grid, difference)) = best else {
        return fail_case(&mut case, "CMAP negative control needs at least two grids");
    };
    if difference <= 1.0e-12 {
        return fail_case(
            &mut case,
            "all alternative CMAP grids are identical at the source angles",
        );
    }
    if let mol_model::PotentialTerm::Cmap { grid, .. } = &mut loaded.hamiltonian.terms[term_index] {
        *grid = new_grid;
    }
    let changed = (old_grid, new_grid);
    let target = EngineFiles::new(temp.path(), VsEngine::OpenMm, "target");
    if let Err(error) = write_input(
        loaded,
        VsEngine::OpenMm,
        &target,
        GRID_A,
        molecular_sdk::ConstraintMode::None,
        None,
    ) {
        return fail_case(&mut case, error);
    }
    let external = match run_engine(
        root,
        &tools,
        VsEngine::OpenMm,
        &target,
        &frame,
        GRID_A,
        false,
        &mut case,
    ) {
        Ok(external) => external,
        Err(error) => return fail_case(&mut case, error),
    };
    let comparison = compare_protein(
        &reference,
        &external,
        frame.positions(),
        &generated.water_atoms,
        true,
        tolerance,
    );
    if comparison.passed {
        return fail_case(&mut case, "CMAP grid swap was not detected");
    }
    case.status = ValidationStatus::Passed;
    case.reason = Some("CMAP grid swap rejected as expected".to_owned());
    case.reference = Some(reference);
    case.external = Some(external);
    case.comparison = Some(comparison);
    case.metrics = Some(serde_json::json!({ "old_grid": changed.0, "new_grid": changed.1 }));
    case
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;

    #[test]
    fn spread_around_line_ignores_the_slope() {
        let line = [(-1.0, 5.0), (0.0, 3.0), (1.0, 1.0)];
        assert!(spread_around_line(&line).abs() < 1.0e-12);
        let scattered = [(-1.0, 0.0), (0.0, 3.0), (1.0, 0.0)];
        assert!((spread_around_line(&scattered) - 3.0).abs() < 1.0e-12);
    }

    #[test]
    fn rigid_water_projection_restores_all_three_distances() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
        let mut system = molecular_sdk::load_system(
            &root.join("tests/fixtures/amber/opc-box.prmtop"),
            Some(&root.join("tests/fixtures/amber/opc-box.inpcrd")),
            &molecular_sdk::SystemLoadOptions::default(),
        )
        .unwrap();
        let waters = water_atoms(&system).unwrap();
        rigidify_water(&mut system, &waters).unwrap();
        let positions = system.coordinates.as_ref().unwrap().positions();
        for [oxygen, first, second, extra] in waters {
            let distance = |first: usize, second: usize| {
                let delta = subtract(point(positions, first), point(positions, second));
                dot(delta, delta).sqrt()
            };
            assert!((distance(oxygen, first) - 0.087243313).abs() < 1.0e-7);
            assert!((distance(oxygen, second) - 0.087243313).abs() < 1.0e-7);
            assert!((distance(first, second) - 0.13712051).abs() < 1.0e-7);
            assert!((distance(oxygen, extra) - 0.015939833).abs() < 1.0e-7);
        }
    }

    #[test]
    fn coordinate_perturbation_stays_within_inpcrd_precision() {
        let frame = Frame::new(vec![0.0, 0.1, -0.2, 0.3, -0.4, 0.5]).unwrap();
        let perturbed = perturbed_frame(&frame).unwrap();
        for (before, after) in frame.positions().iter().zip(perturbed.positions()) {
            assert!((after - before).abs() <= 1.0e-8);
        }
    }
}
