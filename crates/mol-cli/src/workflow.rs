use std::fs::{self, File};
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use molecular_sdk::{
    detect_format, load_system, prepare_conversion, write_prepared_system, AltLocPolicy,
    ConversionOptions, Diagnostic, DiagnosticCode, Format, Frame, GroReader, GroWriter,
    GromacsReadOptions, H5mdReader, H5mdWriter, LossKind, MolError, OpenMmMethod, PdbReader,
    PdbWriter, ReadStatus, SystemFormat, SystemLoadOptions, TrajectoryReader, TrajectoryWriter,
    WriteSummary, XtcReader, XtcWriter, XyzReader, XyzUnit, XyzWriter,
};
use serde::Serialize;

use crate::error::AppError;
use crate::files::{reject_existing_output, reject_same_file, PendingFile};
use crate::report::{ConversionReport, FieldHandling, InspectReport, ValidateReport};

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

#[derive(Debug, Clone, Default)]
pub struct SystemConvertOptions {
    pub coordinates: Option<PathBuf>,
    pub output_coordinates: Option<PathBuf>,
    pub output_mdp: Option<PathBuf>,
    pub mdp: Option<PathBuf>,
    pub include_dirs: Vec<PathBuf>,
    pub allow_loss: Vec<LossKind>,
    pub openmm_method: Option<OpenMmMethodArg>,
    pub gromacs_method: Option<GromacsMethodArg>,
    pub cutoff_nm: Option<f64>,
    pub rf_dielectric: Option<f64>,
}

impl SystemConvertOptions {
    fn is_empty(&self) -> bool {
        self.coordinates.is_none()
            && self.output_coordinates.is_none()
            && self.output_mdp.is_none()
            && self.mdp.is_none()
            && self.include_dirs.is_empty()
            && self.allow_loss.is_empty()
            && self.openmm_method.is_none()
            && self.gromacs_method.is_none()
            && self.cutoff_nm.is_none()
            && self.rf_dielectric.is_none()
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
    Validate(ValidateReport),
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
            Self::Validate(report) => format!(
                "{}: {}",
                report.input,
                if report.valid { "valid" } else { "invalid" }
            ),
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
    let format = open_and_detect(input)?;
    ensure_supported(format)?;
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
    ensure_supported(format)?;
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

fn open_and_detect(path: &Path) -> Result<Format, AppError> {
    let mut file = File::open(path)?;
    let mut prefix = [0_u8; 4096];
    let read = file.read(&mut prefix)?;
    file.seek(SeekFrom::Start(0))?;
    detect_format(
        path.extension().and_then(|value| value.to_str()),
        &prefix[..read],
    )
    .map_err(|error| AppError::from_mol(error, 4))
}

fn ensure_supported(format: Format) -> Result<(), AppError> {
    if matches!(
        format,
        Format::Xyz | Format::Pdb | Format::Gro | Format::Xtc | Format::H5md
    ) {
        Ok(())
    } else {
        Err(AppError::new(
            4,
            format!(
                "{} is not implemented by the current CLI",
                format.extension()
            ),
        ))
    }
}

fn format_unit(format: Format) -> &'static str {
    match format {
        Format::Xyz => "explicit --xyz-unit",
        Format::Pdb => "angstrom (PDB fixed)",
        Format::Gro => "nanometre (GRO fixed)",
        Format::Xtc => "nanometre (XTC fixed)",
        Format::H5md => "unit attributes (nm/ps subset)",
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

fn open_reader(
    path: &Path,
    format: Format,
    options: InputOptions,
) -> Result<Box<dyn TrajectoryReader>, AppError> {
    if format == Format::H5md {
        return H5mdReader::new(path)
            .map(|reader| Box::new(reader) as Box<dyn TrajectoryReader>)
            .map_err(|error| AppError::from_mol(error, 4));
    }
    let file = File::open(path)?;
    match format {
        Format::Xyz => Ok(Box::new(XyzReader::new(
            BufReader::new(file),
            require_unit(options.xyz_unit)?.into(),
        ))),
        Format::Pdb => Ok(Box::new(
            PdbReader::new(BufReader::new(file))
                .with_alternate_locations(options.altloc.unwrap_or_default()),
        )),
        Format::Gro => Ok(Box::new(GroReader::new(BufReader::new(file)))),
        Format::Xtc => Ok(Box::new(XtcReader::new(BufReader::new(file)))),
        _ => Err(AppError::new(4, "unsupported input format")),
    }
}

fn write_frame(
    writer: &mut dyn TrajectoryWriter,
    reader: &dyn TrajectoryReader,
    frame: &Frame,
) -> Result<(), AppError> {
    let result = if let Some(metadata) = reader.structure_metadata() {
        writer.write_frame_with_structure_metadata(frame, Some(metadata), reader.frame_comment())
    } else {
        writer.write_frame_with_metadata(frame, reader.particle_names(), reader.frame_comment())
    };
    result.map_err(|error| AppError::from_mol(error, 4))
}

fn write_frames<W: TrajectoryWriter>(
    mut writer: W,
    reader: &mut dyn TrajectoryReader,
    frame: &mut Frame,
    range: Option<(u64, u64, u64)>,
) -> Result<(WriteSummary, u64, Option<usize>), AppError> {
    let mut source_index = 0_u64;
    let mut written = 0_u64;
    let mut particles = None;
    loop {
        if range.is_some_and(|(_, stop, _)| source_index >= stop) {
            break;
        }
        match reader
            .read_into(frame)
            .map_err(|error| AppError::from_mol(error, 4))?
        {
            ReadStatus::Ready => {}
            ReadStatus::End => break,
            ReadStatus::Truncated => {
                return Err(AppError::new(3, "input trajectory is truncated"));
            }
        }
        let selected = range.is_none_or(|(start, stop, step)| {
            source_index >= start
                && source_index < stop
                && (source_index - start).is_multiple_of(step)
        });
        if selected {
            write_frame(&mut writer, reader, frame)?;
            written += 1;
            particles.get_or_insert(frame.particle_count());
        }
        source_index += 1;
    }
    let summary = writer
        .finish()
        .map_err(|error| AppError::from_mol(error, 4))?;
    Ok((summary, written, particles))
}

fn read_first_particle_count(path: &Path, options: InputOptions) -> Result<usize, AppError> {
    let format = open_and_detect(path)?;
    ensure_supported(format)?;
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

pub fn convert(
    input: &Path,
    output: &Path,
    selection: Option<&str>,
    report: Option<&Path>,
    options: InputOptions,
    xtc_precision: f32,
    system_options: SystemConvertOptions,
) -> Result<CommandOutput, AppError> {
    if !xtc_precision.is_finite() || xtc_precision <= 0.0 {
        return Err(AppError::new(
            2,
            "--xtc-precision must be positive and finite",
        ));
    }
    reject_same_file(input, output)?;
    reject_existing_output(output)?;
    if let Some(report_path) = report {
        reject_same_file(input, report_path)?;
        reject_same_file(output, report_path)?;
        reject_existing_output(report_path)?;
    }
    if let Some(coordinates) = &system_options.output_coordinates {
        reject_same_file(input, coordinates)?;
        reject_same_file(output, coordinates)?;
        if let Some(report_path) = report {
            reject_same_file(report_path, coordinates)?;
        }
        reject_existing_output(coordinates)?;
    }
    if let Some(mdp) = &system_options.output_mdp {
        reject_same_file(input, mdp)?;
        reject_same_file(output, mdp)?;
        if let Some(coordinates) = &system_options.output_coordinates {
            reject_same_file(coordinates, mdp)?;
        }
        if let Some(report_path) = report {
            reject_same_file(report_path, mdp)?;
        }
        reject_existing_output(mdp)?;
    }
    let input_system = SystemFormat::from_path(input);
    let output_system = SystemFormat::from_path(output);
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
        return convert_system(
            input,
            output,
            report,
            input_system,
            output_system,
            system_options,
        );
    }
    if !system_options.is_empty() {
        return Err(AppError::new(
            2,
            "system conversion options require a system input or output format",
        ));
    }
    let input_format = open_and_detect(input)?;
    ensure_supported(input_format)?;
    let output_format = detect_format(output.extension().and_then(|value| value.to_str()), &[])
        .map_err(|error| AppError::from_mol(error, 4))?;
    ensure_supported(output_format)?;
    let range = selection.map(parse_frame_range).transpose()?;

    let mut reader = open_reader(input, input_format, options)?;
    let mut frame = Frame::empty();
    let mut pending = if output_format == Format::H5md {
        PendingFile::create_path(output)?
    } else {
        PendingFile::create(output)?
    };
    let (summary, written, particles) = match output_format {
        Format::Xyz => write_frames(
            XyzWriter::new(pending.file_mut(), require_unit(options.xyz_unit)?.into()),
            reader.as_mut(),
            &mut frame,
            range,
        )?,
        Format::Pdb => write_frames(
            PdbWriter::new(pending.file_mut()),
            reader.as_mut(),
            &mut frame,
            range,
        )?,
        Format::Gro => write_frames(
            GroWriter::new(pending.file_mut()),
            reader.as_mut(),
            &mut frame,
            range,
        )?,
        Format::Xtc => write_frames(
            XtcWriter::new(pending.file_mut(), xtc_precision),
            reader.as_mut(),
            &mut frame,
            range,
        )?,
        Format::H5md => write_frames(
            H5mdWriter::new(pending.path()).map_err(|error| AppError::from_mol(error, 4))?,
            reader.as_mut(),
            &mut frame,
            range,
        )?,
    };
    debug_assert_eq!(summary.frames, written);
    pending.commit(output)?;

    let conversion = ConversionReport {
        input: input.display().to_string(),
        output: output.display().to_string(),
        input_format: input_format.into(),
        output_format: output_format.into(),
        backend: if input_format == Format::H5md || output_format == Format::H5md {
            "rust-hdf5".to_owned()
        } else if input_format == Format::Xtc || output_format == Format::Xtc {
            "rust-xdr".to_owned()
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
        field_handling: conversion_fields(input_format, output_format, xtc_precision),
        warnings: conversion_warnings(input_format, output_format, xtc_precision)
            .into_iter()
            .chain(reader.warnings())
            .collect(),
        output_coordinates: None,
        output_mdp: None,
        plan: None,
    };
    if let Some(report_path) = report {
        write_report(report_path, &conversion)?;
    }
    Ok(CommandOutput::Convert(Box::new(conversion)))
}

fn convert_system(
    input: &Path,
    output: &Path,
    report: Option<&Path>,
    source: SystemFormat,
    target: SystemFormat,
    system_options: SystemConvertOptions,
) -> Result<CommandOutput, AppError> {
    let mut gromacs = GromacsReadOptions::default();
    gromacs.include_roots.extend(system_options.include_dirs);
    let load_options = SystemLoadOptions {
        gromacs,
        mdp: system_options.mdp.clone(),
        ..SystemLoadOptions::default()
    };
    let loaded = load_system(input, system_options.coordinates.as_deref(), &load_options)
        .map_err(|error| AppError::from_mol(error, 4))?;
    let policy = system_options.allow_loss.iter().copied().fold(
        molecular_sdk::ConversionPolicy::default(),
        |policy, kind| policy.allow_loss(kind),
    );
    let conversion_options = ConversionOptions {
        policy,
        openmm_method: system_options.openmm_method.map(Into::into),
        gromacs_method: system_options.gromacs_method.map(Into::into),
        cutoff_nm: system_options.cutoff_nm,
        rf_dielectric: system_options.rf_dielectric,
        coordinates_preserved_separately: system_options.output_coordinates.is_some(),
    };
    let prepared = prepare_conversion(loaded, target, &conversion_options)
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
    let mut pending_report = report.map(PendingFile::create).transpose()?;
    let write_summary = write_prepared_system(
        &prepared,
        pending_output.path(),
        pending_coordinates.as_ref().map(|pending| pending.path()),
        pending_mdp.as_ref().map(|pending| pending.path()),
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
            (target == SystemFormat::OpenMmSystemXml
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
        input: input.display().to_string(),
        output: output.display().to_string(),
        input_format: source.into(),
        output_format: target.into(),
        backend: format!("rust-{}", target.as_str()),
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
        plan: Some(prepared.plan.clone()),
    };
    if let Some(pending) = pending_report.as_mut() {
        serde_json::to_writer_pretty(pending.file_mut(), &conversion)
            .map_err(|error| AppError::new(5, error.to_string()))?;
    }
    pending_output.commit(output)?;
    if let (Some(pending), Some(path)) = (
        pending_coordinates,
        system_options.output_coordinates.as_deref(),
    ) {
        if let Err(error) = pending.commit(path) {
            let _ = fs::remove_file(output);
            return Err(error);
        }
    }
    if let (Some(pending), Some(path)) = (pending_mdp, system_options.output_mdp.as_deref()) {
        if let Err(error) = pending.commit(path) {
            let _ = fs::remove_file(output);
            if let Some(path) = system_options.output_coordinates.as_deref() {
                let _ = fs::remove_file(path);
            }
            return Err(error);
        }
    }
    if let (Some(pending), Some(path)) = (pending_report, report) {
        if let Err(error) = pending.commit(path) {
            let _ = fs::remove_file(output);
            if let Some(path) = system_options.output_coordinates.as_deref() {
                let _ = fs::remove_file(path);
            }
            if let Some(path) = system_options.output_mdp.as_deref() {
                let _ = fs::remove_file(path);
            }
            return Err(error);
        }
    }
    Ok(CommandOutput::Convert(Box::new(conversion)))
}

fn conversion_fields(input: Format, output: Format, xtc_precision: f32) -> Vec<FieldHandling> {
    let binary_involved =
        matches!(input, Format::Xtc | Format::H5md) || matches!(output, Format::Xtc | Format::H5md);
    let mut fields = vec![
        FieldHandling {
            field: "particle_names".to_owned(),
            action: if binary_involved {
                "dropped"
            } else {
                "preserved"
            }
            .to_owned(),
            detail: if binary_involved {
                "XTC and the H5MD position subset do not store particle names".to_owned()
            } else {
                "particle names copied in source order".to_owned()
            },
        },
        FieldHandling {
            field: "coordinates".to_owned(),
            action: if output == Format::Xtc {
                "quantized"
            } else {
                "converted"
            }
            .to_owned(),
            detail: if output == Format::Xtc {
                format!(
                    "{} -> {} at {xtc_precision} quantization steps per nm",
                    format_unit(input),
                    format_unit(output)
                )
            } else {
                format!("{} -> {}", format_unit(input), format_unit(output))
            },
        },
    ];
    let structured =
        matches!(input, Format::Pdb | Format::Gro) && matches!(output, Format::Pdb | Format::Gro);
    fields.push(FieldHandling {
        field: "structured_metadata".to_owned(),
        action: if structured { "preserved" } else { "dropped" }.to_owned(),
        detail: match (input, output) {
            (Format::Xtc, _) | (_, Format::Xtc) => {
                "XTC does not store residue, chain, insertion-code, or bond metadata".to_owned()
            }
            (Format::H5md, _) | (_, Format::H5md) => {
                "the H5MD position subset does not store residue, chain, insertion-code, or bond metadata".to_owned()
            }
            (Format::Pdb, Format::Gro) => {
                "residue and atom identifiers preserved; chain, insertion code, and CONECT bonds dropped".to_owned()
            }
            (Format::Pdb | Format::Gro, Format::Xyz) => {
                "XYZ retains particle names only".to_owned()
            }
            (Format::Xyz, Format::Pdb | Format::Gro) => {
                "residue and source identifiers generated from particle order".to_owned()
            }
            _ => "available particle metadata preserved".to_owned(),
        },
    });
    fields.push(FieldHandling {
        field: "cell".to_owned(),
        action: if output == Format::Xyz {
            "dropped"
        } else {
            "preserved"
        }
        .to_owned(),
        detail: if output == Format::Xyz {
            "XYZ has no cell representation"
        } else {
            "cell written when present and representable by the target format"
        }
        .to_owned(),
    });
    fields.push(FieldHandling {
        field: "velocities".to_owned(),
        action: if input == Format::Gro && output == Format::Gro {
            "preserved"
        } else {
            "dropped"
        }
        .to_owned(),
        detail: if input == Format::Gro && output == Format::Gro {
            "GRO velocity columns copied in nm/ps"
        } else {
            "only GRO preserves velocities in the current adapters"
        }
        .to_owned(),
    });
    fields.push(FieldHandling {
        field: "step_and_time".to_owned(),
        action: if matches!(input, Format::Xtc | Format::H5md)
            && matches!(output, Format::Xtc | Format::H5md)
        {
            "preserved"
        } else {
            "dropped"
        }
        .to_owned(),
        detail: if matches!(input, Format::Xtc | Format::H5md)
            && matches!(output, Format::Xtc | Format::H5md)
        {
            "step and physical time copied without interpolation when present".to_owned()
        } else {
            "current text adapters do not store step and physical time".to_owned()
        }
        .to_owned(),
    });
    fields
}

fn conversion_warnings(input: Format, output: Format, xtc_precision: f32) -> Vec<String> {
    let mut warnings = Vec::new();
    if output == Format::Xtc {
        warnings.push(format!(
            "XTC output quantizes coordinates at {xtc_precision} steps per nm and does not preserve particle names or structured metadata"
        ));
    }
    if input == Format::Xtc {
        warnings
            .push("XTC contains no atom identities; particle identity was not verified".to_owned());
    }
    if output == Format::H5md {
        warnings.push(
            "H5MD output uses the single-particle-group position subset and does not preserve particle names or structured metadata"
                .to_owned(),
        );
    }
    if input == Format::H5md {
        warnings.push(
            "H5MD input was limited to one particle group and position/step/time/box data"
                .to_owned(),
        );
    }
    if output == Format::Xyz && matches!(input, Format::Pdb | Format::Gro) {
        warnings.push(
            "XYZ cannot preserve cell, velocities, residue/chain metadata, or CONECT bonds; these fields were dropped"
                .to_owned(),
        );
    }
    if input == Format::Pdb && output == Format::Gro {
        warnings.push(
            "GRO cannot preserve PDB chain identifiers, insertion codes, or CONECT bonds; these fields were dropped"
                .to_owned(),
        );
    }
    if input == Format::Xyz && matches!(output, Format::Pdb | Format::Gro) {
        warnings.push(
            "XYZ has no residue or source identifiers; target metadata was generated from particle order"
                .to_owned(),
        );
    }
    warnings
}

fn parse_frame_range(value: &str) -> Result<(u64, u64, u64), AppError> {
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

fn write_report(path: &Path, report: &ConversionReport) -> Result<(), AppError> {
    let mut pending = PendingFile::create(path)?;
    serde_json::to_writer_pretty(pending.file_mut(), report)
        .map_err(|error| AppError::new(5, error.to_string()))?;
    pending.commit(path)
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
