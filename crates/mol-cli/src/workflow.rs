use std::collections::HashSet;
use std::f64::consts::FRAC_PI_2;
use std::io::Write;
use std::path::{Path, PathBuf};

use molecular_sdk::{
    cell_from_lengths_angles, detect_format, detect_trajectory_format, dihedral_table_paths,
    load_parameters, load_partial_charges, load_structure, load_system, merge_systems,
    open_trajectory, parameterize as assign_parameters, parameterize_by_environment,
    prepare_conversion, select_frame_atoms, select_particles, slice_system, structure_metadata,
    write_prepared_files, AltLocPolicy, AssignOptions, AssignmentReport, AtomId, BondOrder,
    BondSource, BoundaryPolicy, ConflictPolicy, ConstraintMode, ConversionOptions, Diagnostic,
    DiagnosticCode, EnvironmentOptions, Format, Frame, GromacsReadOptions, H5mdPrecision,
    LoadedStructure, LoadedSystem, LossKind, MergeOptions, MergeReport, MissingFieldPolicy,
    MolError, MoleculeFormat, OpenMMForceFieldReadOptions, OpenMMForceFieldReader, OpenMmMethod,
    ParameterizeOptions, ParameterizedSystem, ReadStatus, ResidueId, Selection, SelectionOptions,
    SliceOptions, SmirnoffReadOptions, SmirnoffReader, Structure, StructureMetadata, SystemFormat,
    SystemLoadOptions, SystemOutputPaths, TrajectoryFileWriter, TrajectoryReadOptions,
    TrajectoryReader, TrajectoryWriteOptions, TrajectoryWriter, TrrPrecision, XyzUnit,
    SELECTION_VOCABULARY_VERSION,
};
use serde::Serialize;

use crate::error::AppError;
use crate::files::{reject_existing_output, reject_same_file, PendingFile, PendingGroup};
use crate::geometry::{AtomSource, FrameGeometry, GeometryOptions, PlacementOptions};
use crate::molecules;
use crate::report::{
    ConversionReport, FieldHandling, InspectReport, MoleculeLibraryReport, RmsdReport,
    SelectionReport, ValidateReport,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum UnitArg {
    Angstrom,
    Nanometre,
}

impl From<UnitArg> for XyzUnit {
    fn from(value: UnitArg) -> Self {
        match value {
            UnitArg::Angstrom => XyzUnit::Angstrom,
            UnitArg::Nanometre => XyzUnit::Nanometre,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum OpenMmMethodArg {
    NoCutoff,
    ReactionField,
    Pme,
}

impl From<OpenMmMethodArg> for OpenMmMethod {
    fn from(value: OpenMmMethodArg) -> Self {
        match value {
            OpenMmMethodArg::NoCutoff => Self::NoCutoff,
            OpenMmMethodArg::ReactionField => Self::ReactionField,
            OpenMmMethodArg::Pme => Self::Pme,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum GromacsMethodArg {
    Cutoff,
    ReactionField,
    Pme,
}

impl From<GromacsMethodArg> for molecular_sdk::GromacsMethod {
    fn from(value: GromacsMethodArg) -> Self {
        match value {
            GromacsMethodArg::Cutoff => Self::Cutoff,
            GromacsMethodArg::ReactionField => Self::ReactionField,
            GromacsMethodArg::Pme => Self::Pme,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum ConstraintModeArg {
    None,
    HBonds,
}

impl From<ConstraintModeArg> for ConstraintMode {
    fn from(value: ConstraintModeArg) -> Self {
        match value {
            ConstraintModeArg::None => Self::None,
            ConstraintModeArg::HBonds => Self::HBonds,
        }
    }
}

/// Options for writing engine systems; rejected for plain trajectories.
#[derive(Debug, Clone, Default, clap::Args)]
pub struct SystemConvertOptions {
    /// Coordinate file of the input system. Repeat once per input when merging.
    #[arg(long)]
    pub coordinates: Vec<PathBuf>,
    #[arg(long)]
    pub output_coordinates: Option<PathBuf>,
    #[arg(long)]
    pub output_mdp: Option<PathBuf>,
    #[arg(long)]
    pub mdp: Option<PathBuf>,
    #[arg(long)]
    pub include_dir: Vec<PathBuf>,
    /// GRO file with the reference positions of GROMACS position restraints, as
    /// given to grompp with -r.
    #[arg(long)]
    pub restraint_coordinates: Option<PathBuf>,
    /// GRO file for the reference positions of position restraints, for grompp -r.
    #[arg(long)]
    pub output_restraint_coordinates: Option<PathBuf>,
    /// Table of GROMACS function 8 dihedrals, as given to mdrun with -tableb; the name
    /// ends in _d<number>.xvg. Repeat once per table.
    #[arg(long)]
    pub table: Vec<PathBuf>,
    /// Write the dihedral tables of GROMACS output to PREFIX_d0.xvg, PREFIX_d1.xvg, ...
    #[arg(long, value_name = "PREFIX")]
    pub output_tables: Option<PathBuf>,
    /// CHARMM parameter files; repeat once per `.prm` or `.str` input.
    #[arg(long)]
    pub parameters: Vec<PathBuf>,
    /// Periodic cell of a CHARMM system as A,B,C or A,B,C,ALPHA,BETA,GAMMA, in nm
    /// and degrees. PSF and CRD files hold none.
    #[arg(long, value_delimiter = ',')]
    pub box_nm: Vec<f64>,
    #[arg(long, value_delimiter = ',')]
    pub allow_loss: Vec<LossKind>,
    #[arg(long, value_enum)]
    pub openmm_method: Option<OpenMmMethodArg>,
    #[arg(long, value_enum)]
    pub gromacs_method: Option<GromacsMethodArg>,
    #[arg(long, value_enum)]
    pub constraints: Option<ConstraintModeArg>,
    #[arg(long)]
    pub cutoff_nm: Option<f64>,
    #[arg(long)]
    pub rf_dielectric: Option<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum MissingFieldArg {
    /// Stop when an atom lacks a property the selection tests.
    Error,
    /// Treat the atom as not matching.
    Skip,
}

/// Options that choose atoms.
#[derive(Debug, Clone, clap::Args)]
pub struct SelectionArgs {
    /// Keep only matching atoms, for example "protein and not name H*".
    #[arg(long)]
    pub select: Option<String>,
    /// PDB, mmCIF, GRO, or XYZ file, or a prmtop, top, psf, or System XML file, that
    /// names the atoms of a trajectory, in the same order. Its names are also used for output formats that store names.
    #[arg(long)]
    pub structure: Option<PathBuf>,
    #[arg(long, value_enum, default_value = "error")]
    pub missing_field: MissingFieldArg,
    /// Allow a system selection to cut bonded terms and constraints.
    #[arg(long)]
    pub drop_crossing_terms: bool,
}

impl SelectionArgs {
    pub fn parse(&self) -> Result<Option<Selection>, AppError> {
        self.select
            .as_deref()
            .map(Selection::parse)
            .transpose()
            .map_err(|error| AppError {
                code: 2,
                ..AppError::from_mol(error, 2)
            })
    }

    pub fn options(&self) -> SelectionOptions {
        SelectionOptions {
            missing_field: match self.missing_field {
                MissingFieldArg::Error => MissingFieldPolicy::Error,
                MissingFieldArg::Skip => MissingFieldPolicy::Skip,
            },
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum DropField {
    Velocities,
    Forces,
    /// What the other molecule format cannot store.
    Chemistry,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum PrecisionArg {
    Single,
    Double,
}

/// Options that control how trajectories are written.
#[derive(Debug, Clone, clap::Args)]
pub struct OutputOptions {
    /// Quantization steps per nm.
    #[arg(long, default_value_t = 1000.0)]
    pub xtc_precision: f32,
    #[arg(long, value_enum, default_value = "single")]
    pub trr_precision: PrecisionArg,
    /// GROMACS reads only single-precision H5MD files.
    #[arg(long, value_enum, default_value = "double")]
    pub h5md_precision: PrecisionArg,
    /// Discard fields that the output format cannot store.
    #[arg(long, value_enum, value_delimiter = ',')]
    pub drop: Vec<DropField>,
}

/// Properties taken from the first system when merged systems disagree.
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum MergeConflict {
    Cell,
    Time,
    Settings,
}

impl SystemConvertOptions {
    fn is_empty(&self) -> bool {
        self.coordinates.is_empty()
            && self.output_coordinates.is_none()
            && self.output_mdp.is_none()
            && self.restraint_coordinates.is_none()
            && self.output_restraint_coordinates.is_none()
            && self.table.is_empty()
            && self.output_tables.is_none()
            && self.mdp.is_none()
            && self.include_dir.is_empty()
            && self.parameters.is_empty()
            && self.box_nm.is_empty()
            && self.allow_loss.is_empty()
            && self.openmm_method.is_none()
            && self.gromacs_method.is_none()
            && self.constraints.is_none()
            && self.cutoff_nm.is_none()
            && self.rf_dielectric.is_none()
    }
}

impl InputOptions {
    fn read_options(self) -> TrajectoryReadOptions {
        TrajectoryReadOptions {
            xyz_unit: self.xyz_unit.map(Into::into),
            alternate_locations: self.altloc.unwrap_or_default(),
        }
    }
}

/// Options that control how input files are read.
#[derive(Debug, Clone, Copy, clap::Args)]
pub struct InputOptions {
    #[arg(long, value_enum)]
    pub xyz_unit: Option<UnitArg>,
    /// Conformer to keep where a PDB file has alternate locations: "highest"
    /// for the highest occupancy, or a label such as "A".
    #[arg(long, value_parser = parse_altloc)]
    pub altloc: Option<AltLocPolicy>,
}

fn parse_altloc(value: &str) -> Result<AltLocPolicy, String> {
    let mut characters = value.chars();
    match (characters.next(), characters.next()) {
        (Some(label), None) if label.is_ascii_graphic() => Ok(AltLocPolicy::Label(label)),
        _ if value.eq_ignore_ascii_case("highest") => Ok(AltLocPolicy::HighestOccupancy),
        _ => Err("expected \"highest\" or a single-character label".to_owned()),
    }
}

#[derive(Debug, Serialize)]
#[serde(tag = "command", rename_all = "snake_case")]
pub enum CommandOutput {
    Inspect(InspectReport),
    #[serde(rename = "inspect")]
    Molecules(MoleculeLibraryReport),
    Validate(ValidateReport),
    Rmsd(RmsdReport),
    Convert(Box<ConversionReport>),
}

impl CommandOutput {
    pub fn json(&self) -> serde_json::Value {
        serde_json::to_value(self).unwrap_or_else(|error| {
            serde_json::json!({"error": "report_serialization_failed", "message": error.to_string()})
        })
    }

    pub fn summary(&self) -> String {
        match self {
            Self::Inspect(report) => format!(
                "{}: {} frame(s), {} particle(s)",
                report.input,
                report.frames,
                report
                    .particles
                    .map(|count| count.to_string())
                    .unwrap_or_else(|| "unknown".to_owned())
            ),
            Self::Molecules(report) => format!(
                "{}: {} molecule(s), {} atom(s)",
                report.input,
                report.molecules.len(),
                report
                    .molecules
                    .iter()
                    .map(|molecule| molecule.atoms)
                    .sum::<usize>()
            ),
            Self::Validate(report) => format!(
                "{}: {}",
                report.input,
                if report.valid { "valid" } else { "invalid" }
            ),
            Self::Rmsd(report) => {
                let mut lines = vec!["frame\ttime_ps\trmsd_nm".to_owned()];
                lines.extend(report.values.iter().map(|value| {
                    let time = value
                        .time_ps
                        .map_or_else(|| "-".to_owned(), |time| time.to_string());
                    format!("{}\t{time}\t{:.6}", value.frame, value.rmsd_nm)
                }));
                lines.join("\n")
            }
            Self::Convert(report) => format!(
                "{} -> {}: {} frame(s)",
                report.input, report.output, report.frames
            ),
        }
    }

    pub fn is_valid(&self) -> bool {
        !matches!(self, Self::Validate(report) if !report.valid)
    }
}

pub fn inspect(input: &Path, options: InputOptions) -> Result<CommandOutput, AppError> {
    if let Some(format) = MoleculeFormat::from_path(input) {
        return molecules::inspect(input, format);
    }
    let format = open_and_detect(input)?;
    let mut reader = open_reader(input, format, options)?;
    let mut frame = Frame::empty();
    let mut frames = 0;
    let mut particles = None;
    loop {
        match reader
            .read_into(&mut frame)
            .map_err(|error| AppError::from_mol(error, 4))?
        {
            ReadStatus::Ready => {
                frames += 1;
                particles.get_or_insert(frame.particle_count());
            }
            ReadStatus::End => break,
            ReadStatus::Truncated => {
                return Err(AppError::new(3, "input trajectory is truncated"));
            }
        }
    }
    Ok(CommandOutput::Inspect(InspectReport {
        input: input.display().to_string(),
        format,
        capabilities: format.capabilities(),
        frames,
        particles,
        unit_assumption: Some(unit_description(format, options.xyz_unit)),
        warnings: reader.warnings(),
    }))
}

pub fn validate(
    input: &Path,
    structure: Option<&Path>,
    options: InputOptions,
) -> Result<CommandOutput, AppError> {
    let format = open_and_detect(input)?;
    let expected_particles = match structure {
        Some(path) => Some(read_first_particle_count(path, options)?),
        None => None,
    };
    let mut warnings = Vec::new();
    if structure.is_none() {
        warnings.push("structure not provided; particle identity was not verified".to_owned());
    } else {
        warnings.push(
            "structure provided; only particle count was verified, not atom identity".to_owned(),
        );
    }
    let mut reader = match open_reader(input, format, options) {
        Ok(reader) => reader,
        Err(error) => {
            if let Some(diagnostic) = error.diagnostic {
                return Ok(CommandOutput::Validate(ValidateReport {
                    input: input.display().to_string(),
                    format,
                    valid: false,
                    frames: 0,
                    particles: None,
                    diagnostics: vec![*diagnostic],
                    warnings,
                }));
            }
            return Err(error);
        }
    };
    let mut frame = Frame::empty();
    let mut frames = 0;
    let mut particles = None;
    let mut diagnostics = Vec::new();

    loop {
        match reader.read_into(&mut frame) {
            Ok(ReadStatus::Ready) => {
                frames += 1;
                particles.get_or_insert(frame.particle_count());
                if let Some(expected) = expected_particles {
                    if frame.particle_count() != expected {
                        diagnostics.push(
                            Diagnostic::error(
                                DiagnosticCode::LengthMismatch,
                                "trajectory particle count does not match structure",
                            )
                            .with_frame(frames - 1)
                            .with_expected(expected.to_string())
                            .with_actual(frame.particle_count().to_string()),
                        );
                    }
                }
            }
            Ok(ReadStatus::End) => break,
            Ok(ReadStatus::Truncated) => {
                if let Some(diagnostic) = reader.last_diagnostic() {
                    diagnostics.push(diagnostic.clone());
                }
                break;
            }
            Err(MolError::Diagnostic { diagnostic }) => diagnostics.push(*diagnostic),
            Err(error) => return Err(AppError::from_mol(error, 4)),
        }
    }
    let valid = diagnostics.is_empty();
    warnings.extend(reader.warnings());
    Ok(CommandOutput::Validate(ValidateReport {
        input: input.display().to_string(),
        format,
        valid,
        frames,
        particles,
        diagnostics,
        warnings,
    }))
}

fn require_unit(unit: Option<UnitArg>) -> Result<UnitArg, AppError> {
    unit.ok_or_else(|| AppError::new(2, "XYZ requires an explicit --xyz-unit"))
}

fn unit_name(unit: UnitArg) -> &'static str {
    match unit {
        UnitArg::Angstrom => "angstrom",
        UnitArg::Nanometre => "nanometre",
    }
}

pub fn open_and_detect(path: &Path) -> Result<Format, AppError> {
    detect_trajectory_format(path).map_err(|error| AppError::from_mol(error, 4))
}

fn format_unit(format: Format) -> &'static str {
    match format {
        Format::Xyz => "explicit --xyz-unit",
        Format::Pdb => "angstrom (PDB fixed)",
        Format::Mmcif => "angstrom (mmCIF fixed)",
        Format::Gro => "nanometre (GRO fixed)",
        Format::Xtc => "nanometre (XTC fixed)",
        Format::Trr => "nanometre (TRR fixed)",
        Format::Dcd => "angstrom (DCD fixed)",
        Format::Netcdf => "angstrom (AMBER NetCDF convention)",
        Format::H5md => "unit attributes (H5MD units module)",
    }
}

fn unit_description(format: Format, unit: Option<UnitArg>) -> String {
    match format {
        Format::Xyz => unit
            .map(|value| unit_name(value).to_owned())
            .unwrap_or_else(|| "explicit --xyz-unit".to_owned()),
        _ => format_unit(format).to_owned(),
    }
}

pub fn open_reader(
    path: &Path,
    format: Format,
    options: InputOptions,
) -> Result<Box<dyn TrajectoryReader + Send>, AppError> {
    if format == Format::Xyz {
        require_unit(options.xyz_unit)?;
    }
    open_trajectory(path, format, &options.read_options())
        .map_err(|error| AppError::from_mol(error, 4))
}

/// Names of the atoms of a trajectory, given in another file.
pub struct NamedAtoms {
    pub metadata: StructureMetadata,
    /// Topology and masses, when the file describes a system.
    pub system: Option<LoadedSystem>,
}

/// Particle names of the first frame of a structure file, or of a system.
pub fn read_structure(
    path: &Path,
    options: InputOptions,
    geometry: Option<&GeometryOptions>,
) -> Result<NamedAtoms, AppError> {
    if SystemFormat::from_path(path).is_some() {
        let system = match geometry {
            Some(geometry) => geometry.load_system(path)?,
            None => load_parameters(path, None, &SystemLoadOptions::default())
                .map_err(|error| AppError::from_mol(error, 4))?,
        };
        let mut metadata = structure_metadata(&system.structure);
        // Engine files list bonds without saying how strong they are.
        for bond in &mut metadata.bonds {
            bond.order = BondOrder::Unknown;
        }
        return Ok(NamedAtoms {
            metadata,
            system: Some(system),
        });
    }
    let format = open_and_detect(path)?;
    let mut reader = open_reader(path, format, options)?;
    let mut frame = Frame::empty();
    match reader
        .read_into(&mut frame)
        .map_err(|error| AppError::from_mol(error, 4))?
    {
        ReadStatus::Ready => particle_metadata(reader.as_ref())
            .map(|metadata| NamedAtoms {
                metadata,
                system: None,
            })
            .ok_or_else(|| {
                AppError::new(
                    4,
                    format!("{} does not store particle names", format.extension()),
                )
            }),
        ReadStatus::End => Err(AppError::new(3, "structure file contains no frames")),
        ReadStatus::Truncated => Err(AppError::new(3, "structure file is truncated")),
    }
}

pub fn particle_metadata(reader: &dyn TrajectoryReader) -> Option<StructureMetadata> {
    reader.structure_metadata().cloned().or_else(|| {
        reader.particle_names().map(|names| StructureMetadata {
            particles: names
                .iter()
                .map(|name| molecular_sdk::ParticleMetadata::new(name.clone()))
                .collect(),
            bonds: Vec::new(),
        })
    })
}

/// Changes applied to every frame between reading and writing.
struct FramePipeline {
    range: Option<(u64, u64, u64)>,
    selection: Option<Selection>,
    selection_options: SelectionOptions,
    /// Atom names supplied with `--structure`.
    structure: Option<StructureMetadata>,
    transform: Option<Transform>,
    geometry: Option<FrameGeometry>,
    drop: Vec<DropField>,
    output: Format,
    atoms: Option<Vec<AtomId>>,
    /// Names written instead of those of the reader.
    metadata: Option<StructureMetadata>,
    source_atoms: usize,
    /// Chain names of a system file that do not fit into a PDB file.
    dropped_chains: usize,
}

/// Geometric operations before they are resolved for the atoms of the input.
struct Transform {
    options: GeometryOptions,
    placement: PlacementOptions,
    system: Option<LoadedSystem>,
    reference: Option<Vec<f64>>,
}

struct Written {
    frames: u64,
    particles: Option<usize>,
}

impl FramePipeline {
    /// Resolves names and the selection once the first frame is known.
    fn prepare(
        &mut self,
        reader: &dyn TrajectoryReader,
        frame: &mut Frame,
    ) -> Result<(), AppError> {
        self.source_atoms = frame.particle_count();
        if let Some(structure) = &self.structure {
            if structure.particles.len() != frame.particle_count() {
                return Err(AppError::new(
                    3,
                    format!(
                        "structure has {} particle(s) but the trajectory has {}",
                        structure.particles.len(),
                        frame.particle_count()
                    ),
                ));
            }
        }
        if let Some(transform) = &mut self.transform {
            let own;
            let metadata = match &self.structure {
                Some(structure) => Some(structure),
                None => {
                    own = particle_metadata(reader);
                    own.as_ref()
                }
            };
            self.geometry = Some(FrameGeometry::new(
                &transform.options,
                &transform.placement,
                &AtomSource {
                    metadata,
                    system: transform.system.as_ref(),
                    selection: self.selection_options,
                    atom_count: self.source_atoms,
                },
                frame,
                transform.reference.take(),
            )?);
        }
        let Some(selection) = &self.selection else {
            self.metadata = self.structure.take();
            return Ok(());
        };
        let metadata = self
            .structure
            .take()
            .or_else(|| particle_metadata(reader))
            .ok_or_else(|| {
                AppError::new(
                    2,
                    "this trajectory format has no atom names; add --structure to use --select",
                )
            })?;
        let atoms = select_particles(selection, &metadata, self.selection_options)
            .map_err(|error| AppError::from_mol(error, 4))?
            .atoms;
        if atoms.is_empty() {
            return Err(AppError::new(2, "the selection matches no atoms"));
        }
        let indexes = atoms.iter().map(|atom| atom.index()).collect::<Vec<_>>();
        self.metadata = Some(
            metadata
                .select(&indexes)
                .map_err(|error| AppError::from_mol(error, 4))?,
        );
        self.atoms = Some(atoms);
        Ok(())
    }

    /// Systems name chains after molecule types, for which PDB has no room.
    fn drop_long_chain_names(&mut self) {
        let Some(metadata) = self
            .metadata
            .as_mut()
            .filter(|_| self.output == Format::Pdb)
        else {
            return;
        };
        let mut dropped = HashSet::new();
        for particle in &mut metadata.particles {
            if let Some(name) = particle.chain_id.take_if(|name| name.len() > 1) {
                dropped.insert(name);
            }
        }
        self.dropped_chains = dropped.len();
    }

    fn write(
        &mut self,
        writer: &mut TrajectoryFileWriter,
        reader: &dyn TrajectoryReader,
        frame: &mut Frame,
    ) -> Result<(), AppError> {
        if let Some(geometry) = &mut self.geometry {
            geometry.place(frame)?;
        }
        let fields = self.output.stored_fields();
        if self.drop.contains(&DropField::Velocities) && !fields.velocities {
            frame
                .set_velocities(None)
                .map_err(|error| AppError::from_mol(error, 4))?;
        }
        if self.drop.contains(&DropField::Forces) && !fields.forces {
            frame
                .set_forces(None)
                .map_err(|error| AppError::from_mol(error, 4))?;
        }
        for (present, stored, name) in [
            (
                frame.velocities().is_some(),
                fields.velocities,
                "velocities",
            ),
            (frame.forces().is_some(), fields.forces, "forces"),
        ] {
            if present && !stored {
                return Err(AppError::new(
                    4,
                    format!(
                        "{} cannot store {name}; add --drop {name} to discard them",
                        self.output.extension()
                    ),
                ));
            }
        }
        let selected = self
            .atoms
            .as_deref()
            .map(|atoms| select_frame_atoms(frame, atoms))
            .transpose()
            .map_err(|error| AppError::from_mol(error, 4))?;
        let frame = selected.as_ref().unwrap_or(frame);
        let comment = reader.frame_comment();
        let result = match (&self.metadata, reader.structure_metadata()) {
            (Some(metadata), _) | (None, Some(metadata)) => {
                writer.write_frame_with_structure_metadata(frame, Some(metadata), comment)
            }
            (None, None) => {
                writer.write_frame_with_metadata(frame, reader.particle_names(), comment)
            }
        };
        result.map_err(|error| AppError::from_mol(error, 4))
    }

    fn run(
        &mut self,
        mut writer: TrajectoryFileWriter,
        reader: &mut dyn TrajectoryReader,
    ) -> Result<Written, AppError> {
        let mut frame = Frame::empty();
        let mut source_index = 0_u64;
        let mut written = Written {
            frames: 0,
            particles: None,
        };
        loop {
            if self.range.is_some_and(|(_, stop, _)| source_index >= stop) {
                break;
            }
            match reader
                .read_into(&mut frame)
                .map_err(|error| AppError::from_mol(error, 4))?
            {
                ReadStatus::Ready => {}
                ReadStatus::End => break,
                ReadStatus::Truncated => {
                    return Err(AppError::new(3, "input trajectory is truncated"));
                }
            }
            if source_index == 0 {
                self.prepare(reader, &mut frame)?;
                self.drop_long_chain_names();
            }
            let selected = self.range.is_none_or(|(start, stop, step)| {
                source_index >= start
                    && source_index < stop
                    && (source_index - start).is_multiple_of(step)
            });
            // Preparing the operations already applied them to the first frame.
            if let Some(geometry) = &mut self.geometry {
                if source_index > 0 && (selected || geometry.needs_every_frame()) {
                    geometry.follow(&mut frame)?;
                }
            }
            if selected {
                self.write(&mut writer, reader, &mut frame)?;
                written.frames += 1;
                written.particles.get_or_insert(
                    self.atoms
                        .as_ref()
                        .map_or_else(|| frame.particle_count(), Vec::len),
                );
            }
            source_index += 1;
        }
        writer
            .finish()
            .map_err(|error| AppError::from_mol(error, 4))?;
        Ok(written)
    }
}

/// Positions of the first frame, in nm.
pub fn read_first_positions(path: &Path, options: InputOptions) -> Result<Vec<f64>, AppError> {
    let mut reader = open_reader(path, open_and_detect(path)?, options)?;
    let mut frame = Frame::empty();
    match reader
        .read_into(&mut frame)
        .map_err(|error| AppError::from_mol(error, 4))?
    {
        ReadStatus::Ready => Ok(frame.positions().to_vec()),
        ReadStatus::End => Err(AppError::new(3, "reference file contains no frames")),
        ReadStatus::Truncated => Err(AppError::new(3, "reference file is truncated")),
    }
}

fn read_first_particle_count(path: &Path, options: InputOptions) -> Result<usize, AppError> {
    let format = open_and_detect(path)?;
    let mut reader = open_reader(path, format, options)?;
    let mut frame = Frame::empty();
    match reader
        .read_into(&mut frame)
        .map_err(|error| AppError::from_mol(error, 4))?
    {
        ReadStatus::Ready => Ok(frame.particle_count()),
        ReadStatus::End => Err(AppError::new(3, "structure file contains no frames")),
        ReadStatus::Truncated => Err(AppError::new(3, "structure file is truncated")),
    }
}

/// Rejects outputs that exist, repeat, or would replace an input.
pub fn check_outputs(inputs: &[&Path], outputs: &[&Path]) -> Result<(), AppError> {
    for (index, output) in outputs.iter().enumerate() {
        for other in inputs.iter().chain(&outputs[..index]) {
            reject_same_file(other, output)?;
        }
        reject_existing_output(output)?;
    }
    Ok(())
}

pub struct ConvertRequest<'a> {
    pub input: &'a Path,
    pub output: &'a Path,
    pub frames: Option<&'a str>,
    pub report: Option<&'a Path>,
    pub input_options: InputOptions,
    pub output_options: OutputOptions,
    pub selection: SelectionArgs,
    pub system: SystemConvertOptions,
    pub transform: Option<(GeometryOptions, PlacementOptions)>,
}

pub fn convert(request: ConvertRequest<'_>) -> Result<CommandOutput, AppError> {
    let ConvertRequest {
        input,
        output,
        frames: selection,
        report,
        input_options: options,
        output_options,
        selection: selection_args,
        system: system_options,
        transform,
    } = request;
    let xtc_precision = output_options.xtc_precision;
    if !xtc_precision.is_finite() || xtc_precision <= 0.0 {
        return Err(AppError::new(
            2,
            "--xtc-precision must be positive and finite",
        ));
    }
    let outputs = [
        Some(output),
        report,
        system_options.output_coordinates.as_deref(),
        system_options.output_mdp.as_deref(),
        system_options.output_restraint_coordinates.as_deref(),
    ]
    .into_iter()
    .flatten()
    .collect::<Vec<_>>();
    let inputs = std::iter::once(input)
        .chain(selection_args.structure.as_deref())
        .chain(
            transform
                .as_ref()
                .and_then(|(options, _)| options.reference.as_deref()),
        )
        .collect::<Vec<_>>();
    check_outputs(&inputs, &outputs)?;
    let atom_selection = selection_args.parse()?;
    match (
        MoleculeFormat::from_path(input),
        MoleculeFormat::from_path(output),
    ) {
        (None, None) => {}
        (Some(from), Some(to)) => {
            if selection.is_some() || atom_selection.is_some() || !system_options.is_empty() {
                return Err(AppError::new(
                    2,
                    "frame, atom, and system options do not apply to molecule files",
                ));
            }
            let drop_chemistry = output_options.drop.contains(&DropField::Chemistry);
            return molecules::convert(input, from, output, to, drop_chemistry, report);
        }
        _ => {
            return Err(AppError::new(
                4,
                "SDF and MOL2 convert only into each other; other formats store no bond orders",
            ));
        }
    }
    let input_system = SystemFormat::from_path(input);
    let output_system = SystemFormat::from_path(output);
    if transform.is_some() && (input_system.is_some() || output_system.is_some()) {
        return Err(AppError::new(
            2,
            "geometric operations apply to trajectories; give the system file as --structure",
        ));
    }
    if input_system.is_some() || output_system.is_some() {
        if selection.is_some() {
            return Err(AppError::new(
                2,
                "frame selection is only valid for trajectory conversion",
            ));
        }
        let (Some(input_system), Some(output_system)) = (input_system, output_system) else {
            return Err(AppError::new(
                4,
                "system conversion requires both input and output to be system formats",
            ));
        };
        if selection_args.structure.is_some() {
            return Err(AppError::new(
                2,
                "--structure is only valid for trajectories; systems name their own atoms",
            ));
        }
        let coordinates = match system_options.coordinates.as_slice() {
            [] => None,
            [path] => Some(path.as_path()),
            _ => {
                return Err(AppError::new(
                    2,
                    "--coordinates may be repeated only when merging",
                ))
            }
        };
        let mut loaded = load(input, coordinates, &system_options)?;
        let selected = atom_selection
            .map(|selection| select_system_atoms(&mut loaded, &selection, &selection_args))
            .transpose()?;
        return write_system(
            loaded,
            SystemOutput {
                inputs: input.display().to_string(),
                input_format: input_system,
                output,
                output_format: output_system,
                report,
                selection: selected,
                merge: None,
                assignment: None,
            },
            &system_options,
        );
    }
    if !system_options.is_empty() {
        return Err(AppError::new(
            2,
            "system conversion options require a system input or output format",
        ));
    }
    if selection_args.drop_crossing_terms {
        return Err(AppError::new(
            2,
            "--drop-crossing-terms requires a system input",
        ));
    }
    let input_format = open_and_detect(input)?;
    let output_format = detect_format(output.extension().and_then(|value| value.to_str()), &[])
        .map_err(|error| AppError::from_mol(error, 4))?;
    if output_format == Format::Xyz {
        require_unit(options.xyz_unit)?;
    }
    let range = selection.map(parse_frame_range).transpose()?;
    let structure = selection_args
        .structure
        .as_deref()
        .map(|path| {
            read_structure(
                path,
                options,
                transform.as_ref().map(|(options, _)| options),
            )
        })
        .transpose()?;
    let reference = transform
        .as_ref()
        .and_then(|(options, _)| options.reference.as_deref())
        .map(|path| read_first_positions(path, options))
        .transpose()?;

    let mut reader = open_reader(input, input_format, options)?;
    // Names are optional in H5MD, so the format alone does not tell.
    let source = SourceNames {
        format: input_format,
        stored: match input_format {
            Format::H5md => reader.structure_metadata().is_some(),
            _ => input_format.stored_fields().particle_names,
        },
        supplied: structure.is_some(),
    };
    let (structure, system) =
        structure.map_or((None, None), |named| (Some(named.metadata), named.system));
    let mut pipeline = FramePipeline {
        range,
        selection: atom_selection,
        selection_options: selection_args.options(),
        structure,
        transform: transform.map(|(options, placement)| Transform {
            options,
            placement,
            system,
            reference,
        }),
        geometry: None,
        drop: output_options.drop.clone(),
        output: output_format,
        atoms: None,
        metadata: None,
        source_atoms: 0,
        dropped_chains: 0,
    };
    let pending = PendingFile::create_path(output)?;
    let writer = TrajectoryFileWriter::create(
        pending.path(),
        output_format,
        &TrajectoryWriteOptions {
            xyz_unit: options.xyz_unit.map(Into::into),
            xtc_precision,
            trr_precision: match output_options.trr_precision {
                PrecisionArg::Single => TrrPrecision::Single,
                PrecisionArg::Double => TrrPrecision::Double,
            },
            h5md_precision: match output_options.h5md_precision {
                PrecisionArg::Single => H5mdPrecision::Single,
                PrecisionArg::Double => H5mdPrecision::Double,
            },
        },
    )
    .map_err(|error| AppError::from_mol(error, 4))?;
    let Written {
        frames: written,
        particles,
    } = pipeline.run(writer, reader.as_mut())?;
    let mut outputs = PendingGroup::default();
    outputs.push(pending, output);
    let selected = selection_args.select.as_ref().map(|expression| {
        let atoms = pipeline.atoms.unwrap_or_default();
        SelectionReport {
            expression: expression.clone(),
            vocabulary_version: SELECTION_VOCABULARY_VERSION,
            source_atoms: pipeline.source_atoms,
            selected_atoms: atoms.len(),
            atom_indexes: Some(atoms.into_iter().map(AtomId::index).collect()),
            dropped: None,
        }
    });

    let geometry = pipeline
        .geometry
        .as_ref()
        .map(|geometry| geometry.report().clone());

    let mut conversion = ConversionReport {
        input: input.display().to_string(),
        output: output.display().to_string(),
        input_format: input_format.into(),
        output_format: output_format.into(),
        backend: if input_format == Format::H5md || output_format == Format::H5md {
            "rust-hdf5".to_owned()
        } else if [input_format, output_format]
            .iter()
            .any(|format| matches!(format, Format::Xtc | Format::Trr))
        {
            "rust-xdr".to_owned()
        } else if input_format == Format::Dcd || output_format == Format::Dcd {
            "rust-dcd".to_owned()
        } else if input_format == Format::Netcdf {
            "rust-netcdf".to_owned()
        } else {
            "rust-text".to_owned()
        },
        frames: written,
        particles,
        frame_selection: selection.map(str::to_owned),
        unit_assumption: Some(format!(
            "input: {}; output: {}",
            unit_description(input_format, options.xyz_unit),
            unit_description(output_format, options.xyz_unit)
        )),
        xtc_precision: (output_format == Format::Xtc).then_some(xtc_precision),
        field_handling: conversion_fields(
            source,
            output_format,
            xtc_precision,
            &output_options.drop,
        ),
        warnings: conversion_warnings(source, output_format, xtc_precision)
            .into_iter()
            .chain(reader.warnings())
            .collect(),
        output_coordinates: None,
        output_mdp: None,
        plan: None,
        selection: selected,
        merge: None,
        atom_order: None,
        geometry: None,
    };
    if pipeline.dropped_chains > 0 {
        conversion.warnings.push(format!(
            "{} chain name(s) longer than one character were left out of the PDB file",
            pipeline.dropped_chains
        ));
    }
    if let Some(geometry) = geometry {
        if geometry.operations.contains(&"fit") {
            for handling in &mut conversion.field_handling {
                if handling.field == "cell" {
                    *handling = field(
                        "cell",
                        "dropped",
                        "the cell does not match coordinates rotated by --fit",
                    );
                }
            }
        }
        conversion.warnings.extend(geometry.warnings());
        conversion.geometry = Some(geometry);
    }
    finish_conversion(conversion, outputs, report)
}

pub fn write_json(path: &Path, value: &impl Serialize) -> Result<PendingFile, AppError> {
    let failed = |message: String| AppError::new(5, message);
    let text = serde_json::to_vec_pretty(value).map_err(|error| failed(error.to_string()))?;
    let mut pending = PendingFile::create(path)?;
    pending
        .file_mut()
        .write_all(&text)
        .map_err(|error| failed(error.to_string()))?;
    Ok(pending)
}

/// Writes the report next to the other pending outputs and commits them all.
pub fn finish_conversion(
    mut conversion: ConversionReport,
    mut outputs: PendingGroup,
    report: Option<&Path>,
) -> Result<CommandOutput, AppError> {
    if let Some(path) = report {
        outputs.push(write_json(path, &conversion)?, path);
    }
    outputs.commit()?;
    if let Some(selection) = &mut conversion.selection {
        selection.atom_indexes = None;
    }
    conversion.atom_order = None;
    Ok(CommandOutput::Convert(Box::new(conversion)))
}

fn load(
    input: &Path,
    coordinates: Option<&Path>,
    options: &SystemConvertOptions,
) -> Result<LoadedSystem, AppError> {
    load_system(input, coordinates, &load_options(options)?)
        .map_err(|error| AppError::from_mol(error, 4))
}

fn load_options(options: &SystemConvertOptions) -> Result<SystemLoadOptions, AppError> {
    let cell = match options.box_nm.as_slice() {
        [] => None,
        [a, b, c] => Some(cell_from_lengths_angles([*a, *b, *c], [FRAC_PI_2; 3])),
        [a, b, c, alpha, beta, gamma] => Some(cell_from_lengths_angles(
            [*a, *b, *c],
            [*alpha, *beta, *gamma].map(f64::to_radians),
        )),
        _ => return Err(AppError::new(2, "--box-nm needs three or six numbers")),
    }
    .transpose()
    .map_err(|error| AppError::from_mol(error, 2))?;
    let mut gromacs = GromacsReadOptions::default();
    gromacs
        .include_roots
        .extend(options.include_dir.iter().cloned());
    Ok(SystemLoadOptions {
        cell,
        gromacs,
        mdp: options.mdp.clone(),
        restraint_coordinates: options.restraint_coordinates.clone(),
        dihedral_tables: options.table.clone(),
        charmm_parameters: options.parameters.clone(),
        ..SystemLoadOptions::default()
    })
}

fn select_system_atoms(
    system: &mut LoadedSystem,
    selection: &Selection,
    args: &SelectionArgs,
) -> Result<SelectionReport, AppError> {
    let atoms = selection
        .evaluate(&system.structure, args.options())
        .map_err(|error| AppError::from_mol(error, 4))?
        .atoms;
    if atoms.is_empty() {
        return Err(AppError::new(2, "the selection matches no atoms"));
    }
    let source_atoms = system.structure.atoms.len();
    let boundary = if args.drop_crossing_terms {
        BoundaryPolicy::DropCrossingTerms
    } else {
        BoundaryPolicy::RequireComplete
    };
    let (sliced, report) =
        slice_system(system, &atoms, SliceOptions { boundary }).map_err(|error| {
            let mut error = AppError::from_mol(error, 4);
            error.message = error
                .message
                .replace("use DropCrossingTerms", "add --drop-crossing-terms");
            error
        })?;
    *system = sliced;
    Ok(SelectionReport {
        expression: args.select.clone().unwrap_or_default(),
        vocabulary_version: SELECTION_VOCABULARY_VERSION,
        source_atoms,
        selected_atoms: atoms.len(),
        atom_indexes: Some(atoms.into_iter().map(AtomId::index).collect()),
        dropped: Some(report.dropped),
    })
}

/// Merges systems in the given order and writes the result.
pub fn merge(
    inputs: &[PathBuf],
    output: &Path,
    report: Option<&Path>,
    use_first: &[MergeConflict],
    system_options: &SystemConvertOptions,
) -> Result<CommandOutput, AppError> {
    let input_paths = inputs
        .iter()
        .chain(&system_options.coordinates)
        .map(PathBuf::as_path)
        .collect::<Vec<_>>();
    let outputs = [
        Some(output),
        report,
        system_options.output_coordinates.as_deref(),
        system_options.output_mdp.as_deref(),
        system_options.output_restraint_coordinates.as_deref(),
    ]
    .into_iter()
    .flatten()
    .collect::<Vec<_>>();
    check_outputs(&input_paths, &outputs)?;
    if !system_options.coordinates.is_empty() && system_options.coordinates.len() != inputs.len() {
        return Err(AppError::new(
            2,
            format!(
                "merging {} systems requires --coordinates once per system, not {} time(s)",
                inputs.len(),
                system_options.coordinates.len()
            ),
        ));
    }
    let format = |path: &Path| {
        SystemFormat::from_path(path).ok_or_else(|| {
            AppError::new(
                4,
                format!("{} is not a molecular system file", path.display()),
            )
        })
    };
    let output_format = format(output)?;
    let input_format = inputs
        .first()
        .map(|path| format(path))
        .transpose()?
        .ok_or_else(|| AppError::new(2, "merging requires at least one system"))?;
    let systems = inputs
        .iter()
        .enumerate()
        .map(|(index, input)| {
            let coordinates = system_options.coordinates.get(index).map(PathBuf::as_path);
            load(input, coordinates, system_options)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let policy = |conflict| {
        if use_first.contains(&conflict) {
            ConflictPolicy::UseFirst
        } else {
            ConflictPolicy::RequireEqual
        }
    };
    let options = MergeOptions {
        cell: policy(MergeConflict::Cell),
        time: policy(MergeConflict::Time),
        settings: policy(MergeConflict::Settings),
        cross_lj: Vec::new(),
    };
    let (merged, merge_report) = merge_systems(&systems, &options).map_err(|error| {
        let mut error = AppError::from_mol(error, 4);
        error.message = error.message.replace(
            "choose ConflictPolicy::UseFirst to keep the first",
            "add --use-first with cell, time, or settings to keep the first",
        );
        error
    })?;
    write_system(
        merged,
        SystemOutput {
            inputs: inputs
                .iter()
                .map(|path| path.display().to_string())
                .collect::<Vec<_>>()
                .join(", "),
            input_format,
            output,
            output_format,
            report,
            selection: None,
            merge: Some(merge_report),
            assignment: None,
        },
        system_options,
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum BondSourceArg {
    /// Find bonds from distances when the input leaves atoms unbonded.
    Auto,
    /// Use only the bonds of the input.
    Input,
    /// Always add bonds found from distances.
    Distances,
}

impl From<BondSourceArg> for BondSource {
    fn from(value: BondSourceArg) -> Self {
        match value {
            BondSourceArg::Auto => Self::Auto,
            BondSourceArg::Input => Self::Structure,
            BondSourceArg::Distances => Self::Distances,
        }
    }
}

/// Options that control how force-field parameters are assigned.
#[derive(Debug, Clone, clap::Args)]
pub struct ForceFieldOptions {
    /// OpenMM force-field XML or SMIRNOFF OFFXML file. Repeat for each file, such as
    /// protein and water.
    #[arg(long = "forcefield", required = true)]
    pub files: Vec<PathBuf>,
    /// Template for one residue, as CHAIN:NUMBER=NAME or NUMBER=NAME.
    #[arg(long = "template", value_parser = parse_template)]
    pub templates: Vec<ResidueTemplateArg>,
    #[arg(long, value_enum, default_value = "auto")]
    pub bonds: BondSourceArg,
    /// MOL2 or SDF file with the partial charges for a SMIRNOFF force field. Its atoms
    /// have the order of the input.
    #[arg(long)]
    pub charges: Option<PathBuf>,
    /// Continue when bonds or angles have no parameters. The terms are left out.
    #[arg(long)]
    pub allow_missing: bool,
    /// Write the template, type, and rule chosen for every atom as JSON.
    #[arg(long)]
    pub assignment: Option<PathBuf>,
}

#[derive(Debug, Clone)]
pub struct ResidueTemplateArg {
    chain: Option<String>,
    number: i32,
    template: String,
}

fn parse_template(value: &str) -> Result<ResidueTemplateArg, String> {
    let parsed = value.split_once('=').and_then(|(residue, template)| {
        let (chain, number) = match residue.rsplit_once(':') {
            Some((chain, number)) => (Some(chain.to_owned()), number),
            None => (None, residue),
        };
        Some(ResidueTemplateArg {
            chain,
            number: number.parse().ok()?,
            template: (!template.is_empty()).then(|| template.to_owned())?,
        })
    });
    parsed.ok_or_else(|| "expected CHAIN:NUMBER=NAME or NUMBER=NAME".to_owned())
}

fn find_residue(structure: &Structure, wanted: &ResidueTemplateArg) -> Result<ResidueId, AppError> {
    let mut found = structure.residues.iter().filter(|residue| {
        residue.source_number == Some(wanted.number)
            && wanted.chain.as_ref().is_none_or(|name| {
                residue
                    .chain
                    .is_some_and(|chain| structure.chains[chain.index()].name == *name)
            })
    });
    match (found.next(), found.next()) {
        (Some(residue), None) => Ok(residue.id),
        (None, _) => Err(AppError::new(
            2,
            format!("--template: no residue has number {}", wanted.number),
        )),
        (Some(_), Some(_)) => Err(AppError::new(
            2,
            format!(
                "--template: several residues have number {}; add the chain",
                wanted.number
            ),
        )),
    }
}

/// Whether the files are SMIRNOFF rather than OpenMM force fields.
fn uses_environments(force_field: &ForceFieldOptions) -> Result<bool, AppError> {
    let count = force_field
        .files
        .iter()
        .filter(|path| {
            path.extension()
                .is_some_and(|extension| extension.eq_ignore_ascii_case("offxml"))
        })
        .count();
    let usage = |message| Err(AppError::new(2, message));
    if count == 0 {
        return if force_field.charges.is_some() {
            usage("--charges applies to SMIRNOFF force fields; residue templates hold their own charges")
        } else {
            Ok(false)
        };
    }
    if count < force_field.files.len() {
        return usage("OpenMM XML and SMIRNOFF OFFXML files cannot be combined; parameterize the parts and use mol merge");
    }
    if !force_field.templates.is_empty() || force_field.bonds == BondSourceArg::Distances {
        return usage(
            "SMIRNOFF force fields use no residue templates and take bonds from the input",
        );
    }
    Ok(true)
}

fn assign_by_environment(
    loaded: LoadedStructure,
    force_field: &ForceFieldOptions,
) -> Result<ParameterizedSystem, AppError> {
    let failed = |error| AppError::from_mol(error, 4);
    let library = SmirnoffReader::read_paths(&force_field.files, &SmirnoffReadOptions::default())
        .map_err(failed)?;
    let charges = match &force_field.charges {
        Some(path) => Some(load_partial_charges(path, &loaded.structure).map_err(failed)?),
        None => loaded.partial_charges_e,
    };
    let options = EnvironmentOptions {
        charges_e: charges.as_deref(),
        allow_missing: force_field.allow_missing,
    };
    parameterize_by_environment(&loaded.structure, loaded.frame, &library, &options).map_err(failed)
}

fn assign_by_templates(
    loaded: LoadedStructure,
    force_field: &ForceFieldOptions,
) -> Result<ParameterizedSystem, AppError> {
    let failed = |error| AppError::from_mol(error, 4);
    let library = OpenMMForceFieldReader::read_paths(
        &force_field.files,
        OpenMMForceFieldReadOptions::default(),
    )
    .map_err(failed)?;
    let templates = force_field
        .templates
        .iter()
        .map(|wanted| {
            Ok((
                find_residue(&loaded.structure, wanted)?,
                wanted.template.clone(),
            ))
        })
        .collect::<Result<_, AppError>>()?;
    let options = ParameterizeOptions {
        assign: AssignOptions {
            templates,
            allow_missing: force_field.allow_missing,
        },
        bonds: force_field.bonds.into(),
    };
    assign_parameters(loaded.structure, loaded.frame, &library, &options).map_err(failed)
}

/// Assigns force-field parameters to a structure and writes an engine system.
pub fn parameterize(
    input: &Path,
    output: &Path,
    report: Option<&Path>,
    input_options: InputOptions,
    force_field: &ForceFieldOptions,
    system_options: &SystemConvertOptions,
) -> Result<CommandOutput, AppError> {
    let inputs = std::iter::once(input)
        .chain(force_field.files.iter().map(PathBuf::as_path))
        .chain(force_field.charges.iter().map(PathBuf::as_path))
        .chain(system_options.coordinates.iter().map(PathBuf::as_path))
        .collect::<Vec<_>>();
    let outputs = [
        Some(output),
        report,
        force_field.assignment.as_deref(),
        system_options.output_coordinates.as_deref(),
        system_options.output_mdp.as_deref(),
        system_options.output_restraint_coordinates.as_deref(),
    ]
    .into_iter()
    .flatten()
    .collect::<Vec<_>>();
    check_outputs(&inputs, &outputs)?;
    if system_options.coordinates.len() > 1 {
        return Err(AppError::new(2, "--coordinates may be given once"));
    }
    let output_format = SystemFormat::from_path(output).ok_or_else(|| {
        AppError::new(
            4,
            format!("{} is not a molecular system file", output.display()),
        )
    })?;
    let failed = |error| AppError::from_mol(error, 4);
    let by_environment = uses_environments(force_field)?;
    let loaded = load_structure(
        input,
        system_options.coordinates.first().map(PathBuf::as_path),
        &input_options.read_options(),
        &load_options(system_options)?,
    )
    .map_err(failed)?;
    let input_warnings = loaded.warnings.clone();
    let mut assigned = if by_environment {
        assign_by_environment(loaded, force_field)?
    } else {
        assign_by_templates(loaded, force_field)?
    };
    assigned.system.warnings.extend(input_warnings);
    write_system(
        assigned.system,
        SystemOutput {
            inputs: input.display().to_string(),
            input_format: SystemFormat::ForceField,
            output,
            output_format,
            report,
            selection: None,
            merge: None,
            assignment: force_field
                .assignment
                .as_deref()
                .map(|path| (path, &assigned.report)),
        },
        system_options,
    )
}

struct SystemOutput<'a> {
    inputs: String,
    input_format: SystemFormat,
    output: &'a Path,
    output_format: SystemFormat,
    report: Option<&'a Path>,
    selection: Option<SelectionReport>,
    merge: Option<MergeReport>,
    assignment: Option<(&'a Path, &'a AssignmentReport)>,
}

fn write_system(
    loaded: LoadedSystem,
    target: SystemOutput<'_>,
    system_options: &SystemConvertOptions,
) -> Result<CommandOutput, AppError> {
    let output = target.output;
    // Writing an edited system back to its own format cannot lose what the
    // format never stored; the plan still lists these entries.
    let edited = target.selection.is_some() || target.merge.is_some();
    let inherent: &[LossKind] = match (edited, target.input_format, target.output_format) {
        (true, SystemFormat::AmberPrmtopInpcrd, SystemFormat::AmberPrmtopInpcrd) => {
            &[LossKind::BondOrders, LossKind::UnknownRunSettings]
        }
        (true, input, output) if input == output => &[LossKind::BondOrders],
        _ => &[],
    };
    let policy = system_options
        .allow_loss
        .iter()
        .chain(inherent)
        .copied()
        .fold(
            molecular_sdk::ConversionPolicy::default(),
            |policy, kind| policy.allow_loss(kind),
        );
    let conversion_options = ConversionOptions {
        policy,
        openmm_method: system_options.openmm_method.map(Into::into),
        gromacs_method: system_options.gromacs_method.map(Into::into),
        constraints: system_options
            .constraints
            .map_or(ConstraintMode::None, Into::into),
        cutoff_nm: system_options.cutoff_nm,
        rf_dielectric: system_options.rf_dielectric,
        coordinates_preserved_separately: system_options.output_coordinates.is_some(),
    };
    let prepared = prepare_conversion(loaded, target.output_format, &conversion_options)
        .map_err(|error| AppError::from_mol(error, 4))?;
    if !prepared.plan.execution_ready {
        let mut required = prepared
            .plan
            .losses
            .iter()
            .filter(|loss| !loss.approved)
            .map(|loss| loss.kind.as_str())
            .collect::<Vec<_>>();
        required.sort_unstable();
        required.dedup();
        let blockers = prepared
            .plan
            .blockers
            .iter()
            .map(|issue| issue.message.as_str())
            .collect::<Vec<_>>();
        let mut message = String::from("conversion blocked");
        if !required.is_empty() {
            message.push_str(&format!("; add --allow-loss {}", required.join(",")));
        }
        if !blockers.is_empty() {
            message.push_str(&format!("; {}", blockers.join("; ")));
        }
        return Err(AppError::new(4, message));
    }

    let pending_output = PendingFile::create_path(output)?;
    let pending_coordinates = system_options
        .output_coordinates
        .as_ref()
        .map(|path| PendingFile::create_path(path))
        .transpose()?;
    let pending_mdp = system_options
        .output_mdp
        .as_ref()
        .map(|path| PendingFile::create_path(path))
        .transpose()?;
    let pending_restraints = system_options
        .output_restraint_coordinates
        .as_ref()
        .map(|path| PendingFile::create_path(path))
        .transpose()?;
    let table_paths = system_options
        .output_tables
        .as_deref()
        .map_or_else(Vec::new, |prefix| {
            dihedral_table_paths(prefix, &prepared.loaded.hamiltonian)
        });
    let pending_tables = table_paths
        .iter()
        .map(|path| PendingFile::create_path(path))
        .collect::<Result<Vec<_>, _>>()?;
    let write_summary = write_prepared_files(
        &prepared,
        &SystemOutputPaths {
            system: pending_output.path(),
            coordinates: pending_coordinates.as_ref().map(PendingFile::path),
            mdp: pending_mdp.as_ref().map(PendingFile::path),
            restraint_coordinates: pending_restraints.as_ref().map(PendingFile::path),
            dihedral_tables: &pending_tables
                .iter()
                .map(|pending| pending.path().to_path_buf())
                .collect::<Vec<_>>(),
        },
    )
    .map_err(|error| AppError::from_mol(error, 4))?;

    let field_handling = prepared
        .plan
        .losses
        .iter()
        .map(|loss| FieldHandling {
            field: loss.field.clone(),
            action: "approved-loss".to_owned(),
            detail: loss.detail.clone(),
        })
        .chain(
            system_options
                .output_coordinates
                .as_ref()
                .map(|path| FieldHandling {
                    field: "coordinates".to_owned(),
                    action: "preserved".to_owned(),
                    detail: format!("written separately to {}", path.display()),
                }),
        )
        .collect();
    let warnings = prepared
        .warnings
        .into_iter()
        .chain(write_summary.warnings)
        .chain(
            (target.output_format == SystemFormat::OpenMmSystemXml
                && system_options.output_coordinates.is_some()
                && prepared.loaded.cell.is_none())
            .then(|| "non-periodic coordinates written to GRO with a dummy 2 nm box".to_owned()),
        )
        .chain(prepared.loaded.warnings.iter().cloned())
        .chain(
            prepared
                .plan
                .warnings
                .iter()
                .map(|warning| warning.message.clone()),
        )
        .collect();
    let conversion = ConversionReport {
        input: target.inputs,
        output: output.display().to_string(),
        input_format: target.input_format.into(),
        output_format: target.output_format.into(),
        backend: format!("rust-{}", target.output_format.as_str()),
        frames: prepared.loaded.coordinates.as_ref().map_or(0, |_| 1),
        particles: Some(prepared.loaded.structure.atoms.len()),
        frame_selection: None,
        unit_assumption: None,
        xtc_precision: None,
        field_handling,
        warnings,
        output_coordinates: system_options
            .output_coordinates
            .as_ref()
            .map(|path| path.display().to_string()),
        output_mdp: system_options
            .output_mdp
            .as_ref()
            .map(|path| path.display().to_string()),
        plan: Some(prepared.plan),
        selection: target.selection,
        merge: target.merge,
        atom_order: prepared.atom_order,
        geometry: None,
    };
    let mut outputs = PendingGroup::default();
    outputs.push(pending_output, output);
    for (pending, path) in [
        (
            pending_coordinates,
            system_options.output_coordinates.as_deref(),
        ),
        (pending_mdp, system_options.output_mdp.as_deref()),
        (
            pending_restraints,
            system_options.output_restraint_coordinates.as_deref(),
        ),
    ] {
        if let (Some(pending), Some(path)) = (pending, path) {
            outputs.push(pending, path);
        }
    }
    for (pending, path) in pending_tables.into_iter().zip(&table_paths) {
        outputs.push(pending, path);
    }
    if let Some((path, assignment)) = target.assignment {
        outputs.push(write_json(path, assignment)?, path);
    }
    finish_conversion(conversion, outputs, target.report)
}

fn field(name: &str, action: &str, detail: impl Into<String>) -> FieldHandling {
    FieldHandling {
        field: name.to_owned(),
        action: action.to_owned(),
        detail: detail.into(),
    }
}

/// Handling of a field that is copied when both formats store it.
fn copied_field(
    name: &str,
    input: (Format, bool),
    output: (Format, bool),
    copied: &str,
) -> FieldHandling {
    match (input.1, output.1) {
        (true, true) => field(name, "preserved", copied),
        (true, false) => field(
            name,
            "dropped",
            format!("{} has no {name} representation", output.0.extension()),
        ),
        (false, _) => field(
            name,
            "dropped",
            format!(
                "the {} adapter does not provide {name}",
                input.0.extension()
            ),
        ),
    }
}

/// Where the particle names of a trajectory come from.
#[derive(Clone, Copy)]
struct SourceNames {
    format: Format,
    /// The input file itself names its particles.
    stored: bool,
    /// Names were given with `--structure`.
    supplied: bool,
}

fn conversion_fields(
    names: SourceNames,
    output: Format,
    xtc_precision: f32,
    drop: &[DropField],
) -> Vec<FieldHandling> {
    let SourceNames {
        format: input,
        stored,
        supplied: named_by_structure,
    } = names;
    let (mut source, target) = (input.stored_fields(), output.stored_fields());
    source.particle_names = stored;
    source.residues &= stored;
    let names = match (
        source.particle_names || named_by_structure,
        target.particle_names,
    ) {
        (true, true) if named_by_structure => field(
            "particle_names",
            "supplied",
            "names taken from --structure in particle order",
        ),
        (true, true) => field(
            "particle_names",
            "preserved",
            "particle names copied in source order",
        ),
        (_, false) => field(
            "particle_names",
            "dropped",
            format!(
                "the {} adapter does not store particle names",
                output.extension()
            ),
        ),
        (false, true) => field(
            "particle_names",
            "dropped",
            format!("the {} input has no particle names", input.extension()),
        ),
    };
    let coordinates = if output == Format::Xtc {
        field(
            "coordinates",
            "quantized",
            format!(
                "{} -> {} at {xtc_precision} quantization steps per nm",
                format_unit(input),
                format_unit(output)
            ),
        )
    } else {
        field(
            "coordinates",
            "converted",
            format!("{} -> {}", format_unit(input), format_unit(output)),
        )
    };
    let metadata = match (source.residues || named_by_structure, target.residues) {
        (true, true) if matches!(input, Format::Pdb | Format::Mmcif | Format::H5md) && output == Format::Gro => field(
            "structured_metadata",
            "preserved",
            "residue and atom identifiers preserved; chain, insertion code, and structure bonds dropped",
        ),
        (true, true) => field(
            "structured_metadata",
            "preserved",
            "available particle metadata preserved",
        ),
        (false, true) if output == Format::H5md => field(
            "structured_metadata",
            "dropped",
            format!("the {} input has no residue metadata", input.extension()),
        ),
        (false, true) => field(
            "structured_metadata",
            "dropped",
            "residue and source identifiers generated from particle order",
        ),
        (_, false) => field(
            "structured_metadata",
            "dropped",
            format!(
                "the {} adapter does not store residue, chain, insertion-code, or bond metadata",
                output.extension()
            ),
        ),
    };
    let dropped_on_request = |name: DropField, stored: bool| drop.contains(&name) && !stored;
    let velocities = if dropped_on_request(DropField::Velocities, target.velocities) {
        field("velocities", "dropped", "discarded by --drop velocities")
    } else {
        copied_field(
            "velocities",
            (input, source.velocities),
            (output, target.velocities),
            "copied in nm/ps when present",
        )
    };
    let forces = if dropped_on_request(DropField::Forces, target.forces) {
        field("forces", "dropped", "discarded by --drop forces")
    } else {
        copied_field(
            "forces",
            (input, source.forces),
            (output, target.forces),
            "copied in kJ/(mol nm) when present",
        )
    };
    vec![
        names,
        coordinates,
        metadata,
        if target.cell {
            field(
                "cell",
                "preserved",
                "cell written when present and representable by the target format",
            )
        } else {
            field("cell", "dropped", "XYZ has no cell representation")
        },
        velocities,
        forces,
        copied_field(
            "step_and_time",
            (input, source.step_and_time),
            (output, target.step_and_time),
            "step and physical time copied without interpolation when present",
        ),
    ]
}

fn conversion_warnings(names: SourceNames, output: Format, xtc_precision: f32) -> Vec<String> {
    let SourceNames {
        format: input,
        stored,
        supplied: named_by_structure,
    } = names;
    let mut warnings = Vec::new();
    if output == Format::Xtc {
        warnings.push(format!(
            "XTC output quantizes coordinates at {xtc_precision} steps per nm and does not preserve particle names or structured metadata"
        ));
    }
    if named_by_structure {
        warnings.push(
            "atom names come from --structure; only the particle count was checked against the trajectory"
                .to_owned(),
        );
    } else if !stored {
        warnings.push(format!(
            "{} contains no atom identities; particle identity was not verified",
            input.extension().to_uppercase()
        ));
    }
    if matches!(output, Format::Trr | Format::Dcd) && stored {
        warnings.push(format!(
            "{} does not store particle names or structured metadata",
            output.extension().to_uppercase()
        ));
    }
    if output == Format::Xyz
        && matches!(
            input,
            Format::Pdb | Format::Mmcif | Format::Gro | Format::H5md
        )
    {
        warnings.push(
            "XYZ cannot preserve cell, velocities, residue/chain metadata, or structure bonds; these fields were dropped"
                .to_owned(),
        );
    }
    if matches!(input, Format::Pdb | Format::Mmcif | Format::H5md) && output == Format::Gro {
        warnings.push(
            "GRO cannot preserve chain identifiers, insertion codes, or structure bonds; these fields were dropped"
                .to_owned(),
        );
    }
    if input == Format::Xyz && matches!(output, Format::Pdb | Format::Mmcif | Format::Gro) {
        warnings.push(
            "XYZ has no residue or source identifiers; target metadata was generated from particle order"
                .to_owned(),
        );
    }
    warnings
}

pub fn parse_frame_range(value: &str) -> Result<(u64, u64, u64), AppError> {
    let parts: Vec<&str> = value.split(':').collect();
    if !(2..=3).contains(&parts.len()) {
        return Err(AppError::new(2, "frame range must be start:stop[:step]"));
    }
    let parse = |value: &str| -> Result<u64, AppError> {
        value
            .parse::<u64>()
            .map_err(|_| AppError::new(2, format!("invalid frame range component: {value}")))
    };
    let start = parse(parts[0])?;
    let stop = parse(parts[1])?;
    let step = if parts.len() == 3 {
        parse(parts[2])?
    } else {
        1
    };
    if step == 0 {
        return Err(AppError::new(
            2,
            "frame range step must be greater than zero",
        ));
    }
    if start > stop {
        return Err(AppError::new(2, "frame range start must not exceed stop"));
    }
    Ok((start, stop, step))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_frame_ranges() {
        assert_eq!(parse_frame_range("0:100:10").unwrap(), (0, 100, 10));
        assert_eq!(parse_frame_range("2:5").unwrap(), (2, 5, 1));
        assert!(parse_frame_range("0:5:0").is_err());
        assert!(parse_frame_range("5:2").is_err());
        assert!(parse_frame_range("bad").is_err());
    }
}
