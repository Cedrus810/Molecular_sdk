//! CMAP cases: ff19SB alanine dipeptide in AMBER, GROMACS, and OpenMM.
//!
//! The tleap coordinates have phi = psi = 180 degrees, where a transposed grid
//! gives the same energy. Every case therefore sets phi and psi first.

use super::*;

const PRMTOP: &str = "tests/fixtures/amber/ff19sb-ala.prmtop";
const INPCRD: &str = "tests/fixtures/amber/ff19sb-ala.inpcrd";
const FIXTURES: [(&str, &str); 2] = [(PRMTOP, "ff19sb-ala.prmtop"), (INPCRD, "ff19sb-ala.inpcrd")];

/// Phi and psi (degrees) used by the conversion cases and negative controls.
const GENERAL_ANGLES: [f64; 2] = [-67.3, 141.9];
/// Covers every pair of the dipeptide and no periodic image in a 3 nm box.
const DIPEPTIDE_BOX: GromacsBox = GromacsBox {
    edge_nm: 3.0,
    cutoff_nm: 1.4,
};

/// GROMACS has no calculation without a box; this one contains all pairs of a
/// molecule and none of its periodic images.
#[derive(Debug, Clone, Copy)]
pub(super) struct GromacsBox {
    pub(super) edge_nm: f64,
    pub(super) cutoff_nm: f64,
}

impl GromacsBox {
    pub(super) fn cell(self) -> std::io::Result<mol_core::Cell> {
        mol_core::Cell::orthogonal([self.edge_nm; 3], [mol_core::Periodicity::Periodic; 3])
            .map_err(other)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum GridPlacement {
    /// Exactly on a grid point, where no interpolation contributes to the energy.
    Point,
    /// In the middle of a grid square, where interpolation differences are largest.
    Between,
}

impl GridPlacement {
    pub(super) const ALL: [Self; 2] = [Self::Point, Self::Between];

    const fn slug(self) -> &'static str {
        match self {
            Self::Point => "grid_point",
            Self::Between => "between_points",
        }
    }

    /// The ff19SB grid spacing is 15 degrees.
    const fn angles(self) -> [f64; 2] {
        match self {
            Self::Point => [-90.0, -30.0],
            Self::Between => [-82.5, -22.5],
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum GridError {
    Transposed,
    HalfPeriodShift,
}

impl GridError {
    pub(super) const ALL: [Self; 2] = [Self::Transposed, Self::HalfPeriodShift];

    const fn slug(self) -> &'static str {
        match self {
            Self::Transposed => "transposed_grid",
            Self::HalfPeriodShift => "half_period_shift",
        }
    }

    fn apply(self, grid: &mut mol_model::CmapGrid) {
        let size = grid.size;
        let source = grid.energies_kj_per_mol.clone();
        for phi in 0..size {
            for psi in 0..size {
                let from = match self {
                    Self::Transposed => psi * size + phi,
                    Self::HalfPeriodShift => {
                        (phi + size / 2) % size * size + (psi + size / 2) % size
                    }
                };
                grid.energies_kj_per_mol[phi * size + psi] = source[from];
            }
        }
    }
}

/// Installed engines; a missing one makes the case skip.
pub(super) struct Tools {
    amber: Option<PathBuf>,
    gromacs: Option<PathBuf>,
    openmm: Option<PathBuf>,
}

impl Tools {
    pub(super) fn find() -> Self {
        Self {
            amber: find_executable("sander").or_else(|| find_executable("pmemd")),
            gromacs: find_executable("gmx"),
            openmm: find_openmm_prefix(),
        }
    }

    pub(super) fn get(&self, engine: VsEngine) -> Option<&PathBuf> {
        match engine {
            VsEngine::Amber => self.amber.as_ref(),
            VsEngine::Gromacs => self.gromacs.as_ref(),
            VsEngine::OpenMm => self.openmm.as_ref(),
        }
    }

    fn require(&self, engine: VsEngine) -> std::io::Result<&PathBuf> {
        self.get(engine)
            .ok_or_else(|| std::io::Error::other(format!("{} was not found", engine.label())))
    }

    pub(super) fn record(&self, engine: VsEngine, case: &mut CaseReport) {
        if let Some(tool) = self.get(engine) {
            case.tool = Some(tool.display().to_string());
            if engine != VsEngine::OpenMm {
                case.version = best_effort_version(tool);
            }
        }
    }
}

/// Files of one engine input: topology (or System XML), coordinates, settings.
pub(super) struct EngineFiles {
    pub(super) topology: PathBuf,
    pub(super) coordinates: PathBuf,
    pub(super) settings: PathBuf,
}

impl EngineFiles {
    pub(super) fn new(directory: &Path, engine: VsEngine, name: &str) -> Self {
        let [topology, coordinates] = match engine {
            VsEngine::Amber => ["prmtop", "inpcrd"],
            VsEngine::Gromacs => ["top", "gro"],
            VsEngine::OpenMm => ["xml", "txt"],
        };
        Self {
            topology: directory.join(format!("{name}.{topology}")),
            coordinates: directory.join(format!("{name}.{coordinates}")),
            settings: directory.join(format!("{name}.mdp")),
        }
    }
}

pub(super) fn other(error: impl std::fmt::Display) -> std::io::Error {
    std::io::Error::other(error.to_string())
}

fn load_ff19sb(root: &Path, angles: [f64; 2]) -> std::io::Result<molecular_sdk::LoadedSystem> {
    let mut loaded = molecular_sdk::load_system(
        &root.join(PRMTOP),
        Some(&root.join(INPCRD)),
        &molecular_sdk::SystemLoadOptions::default(),
    )
    .map_err(|error| other(format!("SDK AMBER load failed: {error}")))?;
    set_cmap_angles(&mut loaded, angles)?;
    Ok(loaded)
}

fn point(positions: &[f64], atom: usize) -> [f64; 3] {
    [
        positions[atom * 3],
        positions[atom * 3 + 1],
        positions[atom * 3 + 2],
    ]
}

fn subtract(left: [f64; 3], right: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|axis| left[axis] - right[axis])
}

fn cross(left: [f64; 3], right: [f64; 3]) -> [f64; 3] {
    [
        left[1] * right[2] - left[2] * right[1],
        left[2] * right[0] - left[0] * right[2],
        left[0] * right[1] - left[1] * right[0],
    ]
}

fn dot(left: [f64; 3], right: [f64; 3]) -> f64 {
    left[0] * right[0] + left[1] * right[1] + left[2] * right[2]
}

fn dihedral_rad(positions: &[f64], atoms: [usize; 4]) -> f64 {
    let [a, b, c, d] = atoms.map(|atom| point(positions, atom));
    let (first, axis, last) = (subtract(b, a), subtract(c, b), subtract(d, c));
    let (left, right) = (cross(first, axis), cross(axis, last));
    (dot(axis, axis).sqrt() * dot(first, right)).atan2(dot(left, right))
}

/// Rotates everything bonded beyond `atoms[1]-atoms[2]` until the dihedral has the target value.
pub(super) fn set_dihedral(
    positions: &mut [f64],
    bonds: &[mol_model::BondTerm],
    atoms: [usize; 4],
    target_rad: f64,
) {
    let angle = target_rad - dihedral_rad(positions, atoms);
    let origin = point(positions, atoms[1]);
    let axis = subtract(point(positions, atoms[2]), origin);
    let length = dot(axis, axis).sqrt();
    let unit = axis.map(|value| value / length);
    let mut moving = vec![atoms[2]];
    let mut next = 0;
    while next < moving.len() {
        let atom = moving[next];
        next += 1;
        for bond in bonds {
            let [first, second] = bond.atoms.map(|atom| atom.index());
            let neighbor = if first == atom {
                second
            } else if second == atom {
                first
            } else {
                continue;
            };
            if neighbor != atoms[1] && !moving.contains(&neighbor) {
                moving.push(neighbor);
            }
        }
    }
    let (sine, cosine) = angle.sin_cos();
    for atom in moving {
        let offset = subtract(point(positions, atom), origin);
        let along = dot(offset, unit);
        let normal = cross(unit, offset);
        for component in 0..3 {
            positions[atom * 3 + component] = origin[component]
                + offset[component] * cosine
                + normal[component] * sine
                + unit[component] * along * (1.0 - cosine);
        }
    }
}

fn set_cmap_angles(
    loaded: &mut molecular_sdk::LoadedSystem,
    degrees: [f64; 2],
) -> std::io::Result<()> {
    let atoms = loaded
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            mol_model::PotentialTerm::Cmap { atoms, .. } => Some(atoms.map(|atom| atom.index())),
            _ => None,
        })
        .ok_or_else(|| other("ff19SB fixture has no CMAP term"))?;
    let frame = loaded
        .coordinates
        .as_mut()
        .ok_or_else(|| other("ff19SB fixture has no coordinates"))?;
    let mut positions = frame.positions().to_vec();
    let bonds = &loaded.topology.bonds;
    let [c0, n, ca, c, n1] = atoms;
    set_dihedral(
        &mut positions,
        bonds,
        [c0, n, ca, c],
        degrees[0].to_radians(),
    );
    set_dihedral(
        &mut positions,
        bonds,
        [n, ca, c, n1],
        degrees[1].to_radians(),
    );
    frame.set_positions(positions).map_err(other)
}

/// Rounds coordinates to multiples of 1/256 nm, which inpcrd (seven decimals in
/// angstrom) and GROMACS (single precision) both store exactly. Otherwise their
/// rounding of up to 6e-8 nm times bond constants near 5e5 kJ/(mol nm^2) gives
/// force differences above the tolerance that have nothing to do with parameters.
pub(super) fn round_to_shared_precision(
    loaded: &mut molecular_sdk::LoadedSystem,
) -> std::io::Result<()> {
    let frame = loaded
        .coordinates
        .as_mut()
        .ok_or_else(|| other("CMAP source has no coordinates"))?;
    let positions = frame
        .positions()
        .iter()
        .map(|value| (value * 256.0).round() / 256.0)
        .collect();
    frame.set_positions(positions).map_err(other)
}

/// GROMACS runs the dipeptide in a box with a plain cutoff, AMBER and OpenMM
/// without a boundary. Both descriptions include exactly the same pairs.
fn set_boundary(
    loaded: &mut molecular_sdk::LoadedSystem,
    engine: VsEngine,
    gromacs_box: GromacsBox,
) -> std::io::Result<()> {
    let periodic = engine == VsEngine::Gromacs;
    let cell = if periodic {
        Some(gromacs_box.cell()?)
    } else {
        None
    };
    loaded.cell = cell;
    if let Some(frame) = &mut loaded.coordinates {
        frame.set_cell(cell).map_err(other)?;
    }
    let settings = &mut loaded.hamiltonian.settings;
    if periodic {
        settings.boundary = BoundaryCondition::Periodic;
        settings.long_range_electrostatics = LongRangeElectrostatics::Cutoff;
        settings.cutoff = Some(mol_core::Length::new(gromacs_box.cutoff_nm));
        settings.dielectric_constant = Some(1.0);
    } else {
        settings.boundary = BoundaryCondition::NonPeriodic;
        settings.long_range_electrostatics = LongRangeElectrostatics::None;
        settings.cutoff = None;
        settings.dielectric_constant = None;
    }
    settings.reaction_field_dielectric_constant = None;
    settings.force_switch = mol_model::ForceSwitch::None;
    settings.lj_potential_switch = PotentialSwitch::None;
    settings.coulomb_potential_switch = PotentialSwitch::None;
    settings.switch_distance = None;
    Ok(())
}

/// Writes `loaded` as an input of `engine` through the conversion planner.
pub(super) fn write_input(
    mut loaded: molecular_sdk::LoadedSystem,
    engine: VsEngine,
    files: &EngineFiles,
    gromacs_box: GromacsBox,
) -> std::io::Result<()> {
    set_boundary(&mut loaded, engine, gromacs_box)?;
    let positions = loaded
        .coordinates
        .as_ref()
        .ok_or_else(|| other("CMAP conversion has no coordinates"))?
        .positions()
        .to_vec();
    let target = match engine {
        VsEngine::Amber => molecular_sdk::SystemFormat::AmberPrmtopInpcrd,
        VsEngine::Gromacs => molecular_sdk::SystemFormat::GromacsTopology,
        VsEngine::OpenMm => molecular_sdk::SystemFormat::OpenMmSystemXml,
    };
    let prepared = molecular_sdk::prepare_conversion(
        loaded,
        target,
        &molecular_sdk::ConversionOptions {
            // prmtop holds rigid waters as bonds.
            policy: vs_conversion_policy().allow_loss(molecular_sdk::LossKind::Constraints),
            gromacs_method: (engine == VsEngine::Gromacs)
                .then_some(molecular_sdk::GromacsMethod::Cutoff),
            cutoff_nm: (engine == VsEngine::Gromacs).then_some(gromacs_box.cutoff_nm),
            coordinates_preserved_separately: true,
            ..molecular_sdk::ConversionOptions::default()
        },
    )
    .map_err(|error| other(format!("SDK {} plan failed: {error}", engine.label())))?;
    if !prepared.plan.execution_ready {
        return Err(other(format!(
            "SDK {} plan is blocked: {:?}",
            engine.label(),
            prepared.plan.blockers
        )));
    }
    let (coordinates, settings) = match engine {
        VsEngine::Amber => (Some(files.coordinates.as_path()), None),
        VsEngine::Gromacs => (
            Some(files.coordinates.as_path()),
            Some(files.settings.as_path()),
        ),
        VsEngine::OpenMm => (None, None),
    };
    let restraints = (engine == VsEngine::Gromacs
        && prepared.plan.summary.position_restraint_terms > 0)
        .then(|| restraint_coordinates(&files.coordinates));
    let tables = if engine == VsEngine::Gromacs {
        molecular_sdk::dihedral_table_paths(
            &files.topology.with_extension(""),
            &prepared.loaded.hamiltonian,
        )
    } else {
        Vec::new()
    };
    molecular_sdk::write_prepared_files(
        &prepared,
        &molecular_sdk::SystemOutputPaths {
            system: &files.topology,
            coordinates,
            mdp: settings,
            restraint_coordinates: restraints.as_deref(),
            dihedral_tables: &tables,
        },
    )
    .map_err(|error| other(format!("SDK {} write failed: {error}", engine.label())))?;
    if engine == VsEngine::OpenMm {
        write_openmm_coordinates(&files.coordinates, &positions)?;
    }
    Ok(())
}

/// Reads an engine input back. GRO keeps 0.001 nm, so the exact frame is restored.
pub(super) fn read_input(
    engine: VsEngine,
    files: &EngineFiles,
    frame: &Frame,
) -> std::io::Result<molecular_sdk::LoadedSystem> {
    let mdp = (engine == VsEngine::Gromacs).then(|| files.settings.clone());
    let coordinates = (engine != VsEngine::OpenMm).then_some(files.coordinates.as_path());
    let mut loaded = molecular_sdk::load_system(
        &files.topology,
        coordinates,
        &molecular_sdk::SystemLoadOptions {
            mdp,
            ..molecular_sdk::SystemLoadOptions::default()
        },
    )
    .map_err(|error| other(format!("SDK {} load failed: {error}", engine.label())))?;
    loaded.coordinates = Some(frame.clone());
    Ok(loaded)
}

pub(super) fn run_engine(
    root: &Path,
    tools: &Tools,
    engine: VsEngine,
    files: &EngineFiles,
    frame: &Frame,
    gromacs_box: GromacsBox,
    case: &mut CaseReport,
) -> std::io::Result<Values> {
    let tool = tools.require(engine)?;
    match engine {
        VsEngine::Amber => amber_external_paths(
            tool,
            &files.topology,
            &files.coordinates,
            999.0,
            &mut case.commands,
        ),
        VsEngine::Gromacs => {
            let mut boxed = frame.clone();
            let cell = gromacs_box.cell()?;
            boxed.set_cell(Some(cell)).map_err(other)?;
            gromacs_external_paths_with_trr(
                tool,
                &files.topology,
                &files.coordinates,
                &files.settings,
                &boxed,
                frame.positions().len(),
                &mut case.commands,
            )
        }
        VsEngine::OpenMm => {
            openmm_external_paths(root, tool, &files.topology, &files.coordinates, case)
        }
    }
}

pub(super) fn frame_of(loaded: &molecular_sdk::LoadedSystem) -> std::io::Result<Frame> {
    loaded
        .coordinates
        .clone()
        .ok_or_else(|| other("CMAP source has no coordinates"))
}

/// Writes the tleap prmtop itself, not an SDK rewrite, as the AMBER input.
fn write_original_amber(root: &Path, files: &EngineFiles, frame: &Frame) -> std::io::Result<()> {
    fs::copy(root.join(PRMTOP), &files.topology)?;
    AmberInpcrdWriter::write_path(
        &files.coordinates,
        &AmberCoordinates {
            frame: frame.clone(),
            title: "SDK CMAP coordinates".to_owned(),
        },
    )
    .map_err(other)?;
    Ok(())
}

/// Replaces every `CMAP_PARAMETER_01` value of a prmtop by zero.
fn zero_prmtop_cmap(path: &Path) -> std::io::Result<()> {
    let text = fs::read_to_string(path)?;
    let mut in_grid = false;
    let mut output = String::with_capacity(text.len());
    for line in text.lines() {
        if line.starts_with("%FLAG") {
            in_grid = line.starts_with("%FLAG CMAP_PARAMETER_");
        }
        if in_grid && !line.starts_with('%') {
            for _ in line.split_whitespace() {
                output.push_str("  0.00000");
            }
        } else {
            output.push_str(line);
        }
        output.push('\n');
    }
    fs::write(path, output)
}

/// Compares the CMAP contribution alone: the engine value with the grid minus
/// the engine value with an all-zero grid, against the SDK CMAP term.
pub(super) fn run_component(root: &Path, engine: VsEngine, placement: GridPlacement) -> CaseReport {
    let mut case = base_case(
        format!("cmap_component_{}_{}", engine.slug(), placement.slug()),
        engine.label(),
        &FIXTURES,
        root,
    );
    let tools = Tools::find();
    if tools.get(engine).is_none() {
        return skip_case(&mut case, format!("{} was not found", engine.label()));
    }
    tools.record(engine, &mut case);
    match component_values(root, &tools, engine, placement, &mut case) {
        Ok((reference, external)) => {
            case.reference = Some(reference);
            finish_case(&mut case, external)
        }
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn component_values(
    root: &Path,
    tools: &Tools,
    engine: VsEngine,
    placement: GridPlacement,
    case: &mut CaseReport,
) -> std::io::Result<(Values, Values)> {
    let loaded = load_ff19sb(root, placement.angles())?;
    let frame = frame_of(&loaded)?;
    let mut cmap_only = loaded.hamiltonian.clone();
    cmap_only.pairwise = None;
    cmap_only
        .terms
        .retain(|term| matches!(term, mol_model::PotentialTerm::Cmap { .. }));
    let reference = cmap_only
        .evaluate_reference(frame.positions())
        .map_err(other)?;

    let temp = tempfile::tempdir()?;
    let with = EngineFiles::new(temp.path(), engine, "with");
    let without = EngineFiles::new(temp.path(), engine, "without");
    if engine == VsEngine::Amber {
        write_original_amber(root, &with, &frame)?;
        write_original_amber(root, &without, &frame)?;
        zero_prmtop_cmap(&without.topology)?;
    } else {
        let mut zeroed = loaded.clone();
        for grid in &mut zeroed.hamiltonian.cmap_grids {
            grid.energies_kj_per_mol.fill(0.0);
        }
        write_input(loaded, engine, &with, DIPEPTIDE_BOX)?;
        write_input(zeroed, engine, &without, DIPEPTIDE_BOX)?;
    }
    let with = run_engine(root, tools, engine, &with, &frame, DIPEPTIDE_BOX, case)?;
    let without = run_engine(root, tools, engine, &without, &frame, DIPEPTIDE_BOX, case)?;
    let external = Values {
        energy_kj_per_mol: with.energy_kj_per_mol - without.energy_kj_per_mol,
        forces_kj_per_mol_nm: with
            .forces_kj_per_mol_nm
            .iter()
            .zip(&without.forces_kj_per_mol_nm)
            .map(|(with, without)| with - without)
            .collect(),
    };
    Ok((
        Values {
            energy_kj_per_mol: reference.energy_kj_per_mol,
            forces_kj_per_mol_nm: reference.forces_kj_per_mol_nm,
        },
        external,
    ))
}

/// Runs the source engine on its own input, converts that input, and runs the target engine.
pub(super) fn run_conversion(
    root: &Path,
    from: VsEngine,
    to: VsEngine,
    configuration: Configuration,
) -> CaseReport {
    let mut case = base_case(
        format!(
            "cmap_ff19sb_{}_to_{}_{}",
            from.slug(),
            to.slug(),
            configuration.suffix()
        ),
        to.label(),
        &FIXTURES,
        root,
    );
    let tools = Tools::find();
    for engine in [from, to] {
        if tools.get(engine).is_none() {
            return skip_case(&mut case, format!("{} was not found", engine.label()));
        }
    }
    let result = conversion_values(root, &tools, from, to, configuration, None, &mut case);
    tools.record(to, &mut case);
    match result {
        Ok((reference, external)) => {
            case.reference = Some(reference);
            finish_case(&mut case, external)
        }
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

fn conversion_values(
    root: &Path,
    tools: &Tools,
    from: VsEngine,
    to: VsEngine,
    configuration: Configuration,
    grid_error: Option<GridError>,
    case: &mut CaseReport,
) -> std::io::Result<(Values, Values)> {
    let mut base = load_ff19sb(root, GENERAL_ANGLES)?;
    apply_configuration(&mut base, configuration)?;
    round_to_shared_precision(&mut base)?;
    let frame = frame_of(&base)?;
    let temp = tempfile::tempdir()?;
    let source = EngineFiles::new(temp.path(), from, "source");
    let target = EngineFiles::new(temp.path(), to, "converted");
    if from == VsEngine::Amber {
        write_original_amber(root, &source, &frame)?;
    } else {
        write_input(base, from, &source, DIPEPTIDE_BOX)?;
    }
    let reference = run_engine(root, tools, from, &source, &frame, DIPEPTIDE_BOX, case)?;
    let mut loaded = read_input(from, &source, &frame)?;
    // AMBER defines a different Coulomb constant; compensate so that the
    // comparison tests the converted parameters.
    if from == VsEngine::Amber {
        scale_coulomb(&mut loaded, AMBER_TO_SDK_COULOMB);
    } else if to == VsEngine::Amber {
        scale_coulomb(&mut loaded, 1.0 / AMBER_TO_SDK_COULOMB);
    }
    if let Some(grid_error) = grid_error {
        for grid in &mut loaded.hamiltonian.cmap_grids {
            grid_error.apply(grid);
        }
    }
    write_input(loaded, to, &target, DIPEPTIDE_BOX)?;
    let external = run_engine(root, tools, to, &target, &frame, DIPEPTIDE_BOX, case)?;
    Ok((reference, external))
}

/// AMBER to OpenMM with a deliberately wrong grid; the comparison has to fail.
pub(super) fn run_negative(root: &Path, grid_error: GridError) -> CaseReport {
    let mut case = base_case(
        format!("negative_cmap_{}", grid_error.slug()),
        "OpenMM",
        &FIXTURES,
        root,
    );
    let tools = Tools::find();
    for engine in [VsEngine::Amber, VsEngine::OpenMm] {
        if tools.get(engine).is_none() {
            return skip_case(&mut case, format!("{} was not found", engine.label()));
        }
    }
    let result = conversion_values(
        root,
        &tools,
        VsEngine::Amber,
        VsEngine::OpenMm,
        Configuration::Equilibrium,
        Some(grid_error),
        &mut case,
    );
    tools.record(VsEngine::OpenMm, &mut case);
    let (reference, external) = match result {
        Ok(values) => values,
        Err(error) => return fail_case(&mut case, error.to_string()),
    };
    let comparison = compare(&reference, &external, FORCE_ATOL);
    if comparison.passed {
        return fail_case(&mut case, "CMAP negative control was not detected");
    }
    case.status = ValidationStatus::Passed;
    case.reason = Some("CMAP negative control rejected as expected".to_owned());
    case.reference = Some(reference);
    case.external = Some(external);
    case.comparison = Some(comparison);
    case
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;

    #[test]
    fn dipeptide_reaches_the_requested_phi_and_psi() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
        for degrees in [GENERAL_ANGLES, [-90.0, -30.0], [-82.5, -22.5]] {
            let loaded = load_ff19sb(&root, degrees).unwrap();
            let positions = loaded.coordinates.as_ref().unwrap().positions();
            let phi = dihedral_rad(positions, [4, 6, 8, 14]).to_degrees();
            let psi = dihedral_rad(positions, [6, 8, 14, 16]).to_degrees();
            assert!((phi - degrees[0]).abs() < 1.0e-9, "{phi}");
            assert!((psi - degrees[1]).abs() < 1.0e-9, "{psi}");
        }
    }
}
