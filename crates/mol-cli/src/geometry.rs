//! Operations that move the atoms of trajectory frames.

use std::path::{Path, PathBuf};

use molecular_sdk::{
    center_of_geometry, center_of_mass, complete_bonds, load_parameters, make_whole, rmsd,
    select_particles, structure_from_metadata, superpose, wrap_molecules, AtomId, BondSource, Cell,
    Connectivity, Frame, FrameUnwrapper, GromacsReadOptions, GromacsTopologyReader, LoadedSystem,
    MolError, MoleculeCenter, ReadStatus, RigidTransform, Selection, SelectionOptions,
    StructureMetadata, SystemFormat, SystemLoadOptions,
};
use serde::Serialize;

use crate::error::AppError;
use crate::files::PendingGroup;
use crate::report::{RmsdReport, RmsdValue};
use crate::workflow::{
    check_outputs, open_and_detect, open_reader, parse_frame_range, particle_metadata,
    read_first_positions, read_structure, write_json, BondSourceArg, CommandOutput, InputOptions,
    SelectionArgs,
};

/// Options shared by the commands that move frames before using them.
#[derive(Debug, Clone, clap::Args)]
pub struct GeometryOptions {
    /// Put molecules that the periodic boundary splits back together.
    #[arg(long)]
    pub whole: bool,
    /// Remove periodic jumps between consecutive frames.
    #[arg(long)]
    pub unwrap: bool,
    /// Atoms that decide the rotation and translation onto the reference.
    #[arg(long, value_name = "SELECTION")]
    pub fit: Option<String>,
    /// File with the reference coordinates of all atoms. Defaults to the first
    /// frame of the input.
    #[arg(long)]
    pub reference: Option<PathBuf>,
    /// Weight centers, fits, and deviations by mass, which needs a system file
    /// as --structure.
    #[arg(long)]
    pub mass_weighted: bool,
    #[arg(long, value_enum, default_value = "auto")]
    pub bonds: BondSourceArg,
    /// Include directory of a GROMACS topology given as --structure.
    #[arg(long)]
    pub include_dir: Vec<PathBuf>,
    /// CHARMM parameter files of a PSF given as --structure.
    #[arg(long)]
    pub parameters: Vec<PathBuf>,
}

/// Options that place molecules in the cell.
#[derive(Debug, Clone, Default, clap::Args)]
pub struct PlacementOptions {
    /// Move the center of these atoms to the middle of the cell, or to the origin
    /// when there is none.
    #[arg(long, value_name = "SELECTION")]
    pub center: Option<String>,
    /// Move every molecule so that its center lies inside the cell. Implies --whole.
    #[arg(long, conflicts_with = "unwrap")]
    pub wrap: bool,
}

impl GeometryOptions {
    /// Loads a system file that names the atoms of a trajectory.
    pub fn load_system(&self, path: &Path) -> Result<LoadedSystem, AppError> {
        let mut gromacs = GromacsReadOptions::default();
        gromacs
            .include_roots
            .extend(self.include_dir.iter().cloned());
        // Names, bonds, and masses need no reference positions and no tables.
        if SystemFormat::from_path(path) == Some(SystemFormat::GromacsTopology) {
            let topology = GromacsTopologyReader::read_path(path, gromacs).map_err(failed)?;
            return Ok(LoadedSystem {
                source: SystemFormat::GromacsTopology,
                structure: topology.structure,
                topology: topology.topology,
                hamiltonian: topology.hamiltonian,
                cell: None,
                coordinates: None,
                warnings: topology.warnings,
            });
        }
        load_parameters(
            path,
            None,
            &SystemLoadOptions {
                gromacs,
                charmm_parameters: self.parameters.clone(),
                ..SystemLoadOptions::default()
            },
        )
        .map_err(failed)
    }
}

/// What was done to the frames.
#[derive(Debug, Clone, Default, Serialize)]
pub struct GeometryReport {
    /// In the order in which they were applied.
    pub operations: Vec<&'static str>,
    pub bonds_from_distances: usize,
    /// Frames in which at least one molecule was split.
    pub repaired_frames: u64,
    /// Frames where an atom moved half a cell or more since the previous one.
    pub uncertain_unwrap_frames: u64,
    /// Frames whose fitted atoms leave the rotation undetermined.
    pub ambiguous_fit_frames: u64,
}

impl GeometryReport {
    pub fn warnings(&self) -> Vec<String> {
        let mut warnings = Vec::new();
        if self.bonds_from_distances > 0 {
            warnings.push(format!(
                "{} bond(s) were found from the distances in the first frame",
                self.bonds_from_distances
            ));
        }
        if self.uncertain_unwrap_frames > 0 {
            warnings.push(format!(
                "in {} frame(s) an atom moved half a cell or more since the previous frame; its unwrapped position is not certain",
                self.uncertain_unwrap_frames
            ));
        }
        if self.ambiguous_fit_frames > 0 {
            warnings.push(format!(
                "in {} frame(s) the fitted atoms do not determine a single best rotation",
                self.ambiguous_fit_frames
            ));
        }
        warnings
    }
}

/// Atoms compared with a reference.
struct Comparison {
    atoms: Vec<AtomId>,
    reference: Vec<f64>,
    weights: Option<Vec<f64>>,
}

/// The operations, resolved for the atoms of one trajectory.
pub struct FrameGeometry {
    connectivity: Option<Connectivity>,
    unwrapper: Option<FrameUnwrapper>,
    center: Option<Vec<AtomId>>,
    /// Molecules to wrap.
    molecules: Option<Vec<Vec<AtomId>>>,
    masses: Option<Vec<f64>>,
    fit: Option<Comparison>,
    report: GeometryReport,
}

/// Where names, bonds, and masses come from.
pub struct AtomSource<'a> {
    pub metadata: Option<&'a StructureMetadata>,
    pub system: Option<&'a LoadedSystem>,
    pub selection: SelectionOptions,
    pub atom_count: usize,
}

impl AtomSource<'_> {
    pub fn select(&self, expression: &str) -> Result<Vec<AtomId>, AppError> {
        let selection = Selection::parse(expression).map_err(|error| AppError {
            code: 2,
            ..AppError::from_mol(error, 2)
        })?;
        if expression.trim() == "all" {
            return (0..self.atom_count)
                .map(|index| {
                    AtomId::from_index(index).ok_or_else(|| AppError::new(3, "too many atoms"))
                })
                .collect();
        }
        let metadata = self.metadata.ok_or_else(|| {
            AppError::new(
                2,
                "this trajectory format has no atom names; add --structure to select atoms",
            )
        })?;
        let atoms = select_particles(&selection, metadata, self.selection)
            .map_err(failed)?
            .atoms;
        if atoms.is_empty() {
            return Err(AppError::new(
                2,
                format!("the selection \"{expression}\" matches no atoms"),
            ));
        }
        Ok(atoms)
    }

    fn masses(&self) -> Result<Vec<f64>, AppError> {
        self.system
            .and_then(|system| {
                let atoms = &system.structure.atoms;
                atoms
                    .iter()
                    .map(|atom| atom.mass.map(|mass| mass.as_da()))
                    .collect()
            })
            .ok_or_else(|| {
                AppError::new(
                    2,
                    "--mass-weighted needs masses; give a prmtop, top, psf, or System XML file as --structure",
                )
            })
    }

    /// Connections between atoms and how many of them come from distances.
    fn connectivity(
        &self,
        first: &Frame,
        bonds: BondSource,
    ) -> Result<(Connectivity, usize), AppError> {
        if let Some(system) = self.system {
            let connectivity =
                Connectivity::from_system(&system.structure, &system.topology).map_err(failed)?;
            return Ok((connectivity, 0));
        }
        let metadata = self.metadata.ok_or_else(|| {
            AppError::new(
                2,
                "this trajectory format has no bonds; add --structure with a system, PDB, or mmCIF file",
            )
        })?;
        if bonds != BondSource::Structure
            && metadata.bonds.is_empty()
            && metadata
                .particles
                .iter()
                .all(|particle| particle.element.is_none())
        {
            return Err(AppError::new(
                2,
                "bonds cannot be found without elements; add --structure with a system, PDB, or mmCIF file",
            ));
        }
        let mut structure = structure_from_metadata(metadata).map_err(failed)?;
        let found = complete_bonds(&mut structure, first, bonds).map_err(failed)?;
        Ok((
            Connectivity::from_structure(&structure).map_err(failed)?,
            found,
        ))
    }
}

impl FrameGeometry {
    /// Resolves the options for the atoms of `first`, the first frame, and applies
    /// [`Self::follow`] to it.
    pub fn new(
        options: &GeometryOptions,
        placement: &PlacementOptions,
        source: &AtomSource<'_>,
        first: &mut Frame,
        reference: Option<Vec<f64>>,
    ) -> Result<Self, AppError> {
        let whole = options.whole || placement.wrap;
        let (connectivity, bonds_from_distances) = if whole {
            let (connectivity, found) = source.connectivity(first, options.bonds.into())?;
            (Some(connectivity), found)
        } else {
            (None, 0)
        };
        let masses = options.mass_weighted.then(|| source.masses()).transpose()?;
        let select = |expression: &Option<String>| {
            expression
                .as_deref()
                .map(|expression| source.select(expression))
                .transpose()
        };
        let mut geometry = Self {
            molecules: placement
                .wrap
                .then(|| connectivity.as_ref().map(Connectivity::molecules))
                .flatten(),
            connectivity,
            unwrapper: options.unwrap.then(FrameUnwrapper::new),
            center: select(&placement.center)?,
            masses,
            fit: None,
            report: GeometryReport {
                operations: [
                    (whole, "whole"),
                    (options.unwrap, "unwrap"),
                    (placement.center.is_some(), "center"),
                    (placement.wrap, "wrap"),
                    (options.fit.is_some(), "fit"),
                ]
                .into_iter()
                .filter_map(|(used, name)| used.then_some(name))
                .collect(),
                bonds_from_distances,
                ..GeometryReport::default()
            },
        };
        let fit = select(&options.fit)?;
        geometry.follow(first)?;
        let reference = reference.unwrap_or_else(|| first.positions().to_vec());
        if reference.len() != first.positions().len() {
            return Err(atom_count_error("reference", first.particle_count()));
        }
        geometry.fit = fit.map(|atoms| geometry.comparison(atoms, &reference));
        Ok(geometry)
    }

    fn comparison(&self, atoms: Vec<AtomId>, reference: &[f64]) -> Comparison {
        Comparison {
            reference: gather(reference, &atoms),
            weights: self
                .masses
                .as_ref()
                .map(|masses| atoms.iter().map(|atom| masses[atom.index()]).collect()),
            atoms,
        }
    }

    /// Whether frames that are not used still have to pass through `follow`.
    pub fn needs_every_frame(&self) -> bool {
        self.unwrapper.is_some()
    }

    /// Restores molecules and continuity. Every frame goes through once, in order.
    pub fn follow(&mut self, frame: &mut Frame) -> Result<(), AppError> {
        if let Some(connectivity) = &self.connectivity {
            let cell = *frame.cell().ok_or_else(|| no_cell("--whole and --wrap"))?;
            let mut positions = frame.positions().to_vec();
            let report = make_whole(&mut positions, &cell, connectivity).map_err(failed)?;
            self.report.repaired_frames += u64::from(report.repaired_molecules > 0);
            frame.set_positions(positions).map_err(failed)?;
        }
        if let Some(unwrapper) = &mut self.unwrapper {
            let report = unwrapper.unwrap(frame).map_err(failed)?;
            self.report.uncertain_unwrap_frames += u64::from(!report.is_certain());
        }
        Ok(())
    }

    /// Centers, wraps, and fits a frame that went through [`Self::follow`].
    pub fn place(&mut self, frame: &mut Frame) -> Result<(), AppError> {
        let mut positions = frame.positions().to_vec();
        if let Some(atoms) = &self.center {
            let center = match &self.masses {
                Some(masses) => center_of_mass(&positions, masses, atoms),
                None => center_of_geometry(&positions, atoms),
            }
            .map_err(failed)?;
            let target = frame.cell().map_or([0.0; 3], middle);
            let transform = RigidTransform {
                translation: std::array::from_fn(|axis| target[axis] - center[axis]),
                ..RigidTransform::IDENTITY
            };
            transform
                .apply_to_positions(&mut positions)
                .map_err(failed)?;
        }
        if let Some(molecules) = &self.molecules {
            let cell = frame.cell().ok_or_else(|| no_cell("--wrap"))?;
            let center = match &self.masses {
                Some(masses) => MoleculeCenter::Mass(masses),
                None => MoleculeCenter::Geometry,
            };
            wrap_molecules(&mut positions, cell, molecules, center).map_err(failed)?;
        }
        let transform = self.transform(&positions)?;
        if let Some(transform) = transform {
            transform
                .apply_to_positions(&mut positions)
                .map_err(failed)?;
            for (vectors, set) in [
                (
                    frame.velocities().map(<[f64]>::to_vec),
                    Frame::set_velocities as fn(&mut Frame, Option<Vec<f64>>) -> _,
                ),
                (frame.forces().map(<[f64]>::to_vec), Frame::set_forces),
            ] {
                if let Some(mut vectors) = vectors {
                    transform.rotate_vectors(&mut vectors).map_err(failed)?;
                    set(frame, Some(vectors)).map_err(failed)?;
                }
            }
            // The rotated cell has no place in formats that store a triangular one,
            // and the old cell no longer matches the coordinates.
            frame.set_cell(None).map_err(failed)?;
        }
        frame.set_positions(positions).map_err(failed)
    }

    fn transform(&mut self, positions: &[f64]) -> Result<Option<RigidTransform>, AppError> {
        let Some(fit) = &self.fit else {
            return Ok(None);
        };
        let result = superpose(
            &gather(positions, &fit.atoms),
            &fit.reference,
            fit.weights.as_deref(),
        )
        .map_err(failed)?;
        self.report.ambiguous_fit_frames += u64::from(!result.is_unique());
        Ok(Some(result.transform))
    }

    pub fn report(&self) -> &GeometryReport {
        &self.report
    }
}

/// Deviation of a group of atoms from a reference, frame by frame.
pub struct Deviation {
    comparison: Comparison,
}

impl Deviation {
    pub fn new(geometry: &FrameGeometry, atoms: Vec<AtomId>, reference: &[f64]) -> Self {
        Self {
            comparison: geometry.comparison(atoms, reference),
        }
    }

    /// RMSD in nm after the fit of `geometry`, when it has one.
    pub fn measure(
        &self,
        geometry: &mut FrameGeometry,
        positions: &[f64],
    ) -> Result<f64, AppError> {
        let transform = geometry.transform(positions)?;
        let mut group = gather(positions, &self.comparison.atoms);
        if let Some(transform) = transform {
            transform.apply_to_positions(&mut group).map_err(failed)?;
        }
        rmsd(
            &group,
            &self.comparison.reference,
            self.comparison.weights.as_deref(),
        )
        .map_err(failed)
    }
}

fn gather(positions: &[f64], atoms: &[AtomId]) -> Vec<f64> {
    atoms
        .iter()
        .flat_map(|atom| positions[atom.index() * 3..][..3].iter().copied())
        .collect()
}

fn middle(cell: &Cell) -> [f64; 3] {
    std::array::from_fn(|axis| 0.5 * cell.vectors.iter().map(|vector| vector[axis]).sum::<f64>())
}

fn no_cell(option: &str) -> AppError {
    AppError::new(3, format!("{option} need a periodic cell in every frame"))
}

fn failed(error: MolError) -> AppError {
    AppError::from_mol(error, 4)
}

pub struct RmsdRequest<'a> {
    pub input: &'a Path,
    pub frames: Option<&'a str>,
    pub report: Option<&'a Path>,
    pub input_options: InputOptions,
    pub selection: SelectionArgs,
    pub geometry: GeometryOptions,
    pub no_fit: bool,
}

/// Measures how far a group of atoms is from a reference in every frame.
pub fn rmsd_command(request: RmsdRequest<'_>) -> Result<CommandOutput, AppError> {
    let RmsdRequest {
        input,
        frames,
        report,
        input_options,
        selection,
        mut geometry,
        no_fit,
    } = request;
    if selection.drop_crossing_terms {
        return Err(AppError::new(
            2,
            "--drop-crossing-terms requires a system input",
        ));
    }
    let measured = selection.select.as_deref().unwrap_or("all").to_owned();
    if !no_fit && geometry.fit.is_none() {
        geometry.fit = Some(measured.clone());
    }
    let inputs = std::iter::once(input)
        .chain(selection.structure.as_deref())
        .chain(geometry.reference.as_deref())
        .collect::<Vec<_>>();
    check_outputs(&inputs, report.as_slice())?;
    let (start, stop, step) =
        frames
            .map(parse_frame_range)
            .transpose()?
            .unwrap_or((0, u64::MAX, 1));
    let named = selection
        .structure
        .as_deref()
        .map(|path| read_structure(path, input_options, Some(&geometry)))
        .transpose()?;
    let reference = geometry
        .reference
        .as_deref()
        .map(|path| read_first_positions(path, input_options))
        .transpose()?;
    let mut reader = open_reader(input, open_and_detect(input)?, input_options)?;
    let mut frame = Frame::empty();
    let mut state: Option<(FrameGeometry, Deviation)> = None;
    let mut values = Vec::new();
    for index in 0..stop {
        match reader.read_into(&mut frame).map_err(failed)? {
            ReadStatus::Ready => {}
            ReadStatus::End => break,
            ReadStatus::Truncated => {
                return Err(AppError::new(3, "input trajectory is truncated"));
            }
        }
        let used = index >= start && (index - start).is_multiple_of(step);
        let (operations, deviation) = match &mut state {
            Some((operations, deviation)) => {
                if used || operations.needs_every_frame() {
                    operations.follow(&mut frame)?;
                }
                (operations, deviation)
            }
            None => {
                let own = particle_metadata(reader.as_ref());
                let source = AtomSource {
                    metadata: named.as_ref().map(|named| &named.metadata).or(own.as_ref()),
                    system: named.as_ref().and_then(|named| named.system.as_ref()),
                    selection: selection.options(),
                    atom_count: frame.particle_count(),
                };
                let count = source.atom_count;
                if source
                    .metadata
                    .is_some_and(|metadata| metadata.particles.len() != count)
                {
                    return Err(atom_count_error("structure", count));
                }
                let operations = FrameGeometry::new(
                    &geometry,
                    &PlacementOptions::default(),
                    &source,
                    &mut frame,
                    reference.clone(),
                )?;
                let atoms = source.select(&measured)?;
                let reference = reference.as_deref().unwrap_or_else(|| frame.positions());
                let deviation = Deviation::new(&operations, atoms, reference);
                let (operations, deviation) = state.insert((operations, deviation));
                (operations, deviation)
            }
        };
        if used {
            values.push(RmsdValue {
                frame: index,
                time_ps: frame.time().map(|time| time.as_ps()),
                rmsd_nm: deviation.measure(operations, frame.positions())?,
            });
        }
    }
    let (operations, deviation) =
        state.ok_or_else(|| AppError::new(3, "input contains no frames"))?;
    let result = RmsdReport {
        input: input.display().to_string(),
        reference: geometry
            .reference
            .as_ref()
            .map(|path| path.display().to_string()),
        atoms: deviation.comparison.atoms.len(),
        warnings: reader
            .warnings()
            .into_iter()
            .chain(operations.report().warnings())
            .collect(),
        geometry: operations.report().clone(),
        values,
    };
    if let Some(path) = report {
        let mut outputs = PendingGroup::default();
        outputs.push(write_json(path, &result)?, path);
        outputs.commit()?;
    }
    Ok(CommandOutput::Rmsd(result))
}

fn atom_count_error(what: &str, expected: usize) -> AppError {
    AppError::new(
        3,
        format!("the {what} does not have the {expected} atom(s) of the trajectory"),
    )
}
