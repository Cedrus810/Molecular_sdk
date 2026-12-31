//! AMBER NetCDF trajectories (`.nc`) and restart files (`.ncrst`).
//!
//! Both follow the AMBER convention on top of NetCDF-3, whose fixed layout
//! gives the position of every frame, so frames are skipped without reading.
//! The convention stores a time but no step.

mod header;

use std::io::{Read, Seek, SeekFrom};

use mol_core::{Cell, Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Time};

use crate::amber::cell_from_lengths_angles;
use crate::trajectory::io_error;
use crate::{Capabilities, Format, ReadStatus, TrajectoryReader};
use header::{number, text, Header, HeaderReader, Type, Variable};

const NM_PER_ANGSTROM: f64 = 0.1;
const KJ_PER_KCAL: f64 = 4.184;

/// Where the values of one frame field are stored.
#[derive(Debug, Clone, Copy)]
struct Field {
    begin: u64,
    /// Distance between frames.
    stride: u64,
    values: usize,
    double: bool,
    /// Converts stored values to SDK units.
    scale: f64,
}

pub struct NetcdfReader<R> {
    reader: R,
    length: u64,
    /// Current position of `reader`.
    position: u64,
    title: String,
    frames: u64,
    frame_index: u64,
    coordinates: Field,
    velocities: Option<Field>,
    forces: Option<Field>,
    time: Option<Field>,
    cell: Option<(Field, Field)>,
    bytes: Vec<u8>,
    terminated: bool,
    diagnostic: Option<Diagnostic>,
    warnings: Vec<String>,
}

fn invalid(message: impl Into<String>) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message).with_field("netcdf"),
    )
}

/// Collects fields that share the frame layout of the coordinates.
struct Layout<'a> {
    header: &'a Header,
    /// `None` for restart files, which hold a single frame.
    frame_dimension: Option<usize>,
    record_bytes: u64,
    warnings: Vec<String>,
}

impl Layout<'_> {
    fn variable(&self, name: &str) -> Option<&Variable> {
        self.header
            .variables
            .iter()
            .find(|variable| variable.name == name)
    }

    /// `unit_scale` converts the unit that the AMBER convention prescribes.
    fn field(
        &mut self,
        name: &str,
        shape: &[u64],
        unit: &str,
        unit_scale: f64,
    ) -> MolResult<Field> {
        let variable = self
            .variable(name)
            .ok_or_else(|| invalid(format!("NetCDF file has no {name} variable")))?;
        let double = match variable.kind {
            Type::Float => false,
            Type::Double => true,
            _ => {
                return Err(invalid(format!(
                    "NetCDF {name} must be stored as float or double"
                )))
            }
        };
        let own = match self.frame_dimension {
            Some(frame) if variable.dimensions.first() == Some(&frame) => &variable.dimensions[1..],
            Some(_) => {
                return Err(invalid(format!(
                    "NetCDF {name} is not stored for every frame"
                )))
            }
            None => &variable.dimensions[..],
        };
        let lengths = own
            .iter()
            .map(|index| self.header.dimensions[*index].length)
            .collect::<Vec<_>>();
        if lengths != shape.iter().copied().map(Some).collect::<Vec<_>>() {
            return Err(invalid(format!("NetCDF {name} has unexpected dimensions")));
        }
        let scale = number(&variable.attributes, "scale_factor").unwrap_or(1.0);
        if !scale.is_finite() {
            return Err(invalid(format!("NetCDF {name} scale factor is not finite")));
        }
        let stored_unit = text(&variable.attributes, "units").map(str::to_owned);
        let values = shape
            .iter()
            .try_fold(1_u64, |total, length| total.checked_mul(*length))
            .and_then(|values| usize::try_from(values).ok())
            .filter(|values| *values <= isize::MAX as usize / 8)
            .ok_or_else(|| invalid(format!("NetCDF {name} is too large")))?;
        let field = Field {
            begin: variable.begin,
            stride: if self.header.is_record(variable) {
                self.record_bytes
            } else {
                values as u64 * variable.kind.size()
            },
            values,
            double,
            scale: scale * unit_scale,
        };
        match stored_unit.as_deref().map(str::trim) {
            Some(stored) if stored.trim_end_matches('s') == unit => Ok(field),
            Some(stored) => Err(MolError::unsupported(format!(
                "NetCDF {name} is stored in {stored}; the AMBER convention requires {unit}"
            ))),
            None => {
                self.warnings
                    .push(format!("NetCDF {name} has no unit; {unit} was assumed"));
                Ok(field)
            }
        }
    }

    /// A field that may be missing. One that cannot be read is reported and
    /// left out, because the coordinates are still usable.
    fn optional(
        &mut self,
        name: &str,
        shape: &[u64],
        unit: &str,
        unit_scale: f64,
    ) -> Option<Field> {
        self.variable(name)?;
        self.field(name, shape, unit, unit_scale)
            .map_err(|error| self.warnings.push(format!("{name} ignored: {error}")))
            .ok()
    }
}

impl<R: Read + Seek> NetcdfReader<R> {
    pub fn new(mut reader: R) -> MolResult<Self> {
        let length = reader.seek(SeekFrom::End(0)).map_err(io_error)?;
        reader.seek(SeekFrom::Start(0)).map_err(io_error)?;
        let (header, position) = HeaderReader::new(&mut reader).read()?;

        let coordinates = header
            .variables
            .iter()
            .find(|variable| variable.name == "coordinates")
            .ok_or_else(|| invalid("NetCDF file has no coordinates variable"))?;
        let (frame_dimension, atom_dimension) = match coordinates.dimensions[..] {
            [frame, atom, _] => (Some(frame), atom),
            [atom, _] => (None, atom),
            _ => return Err(invalid("NetCDF coordinates has unexpected dimensions")),
        };
        let atoms = header.dimensions[atom_dimension]
            .length
            .ok_or_else(|| invalid("NetCDF atom dimension must have a fixed length"))?;
        let record_bytes = header
            .record_bytes()
            .ok_or_else(|| invalid("NetCDF record is too large"))?;
        let mut layout = Layout {
            header: &header,
            frame_dimension,
            record_bytes,
            warnings: Vec::new(),
        };
        let coordinates = layout.field("coordinates", &[atoms, 3], "angstrom", NM_PER_ANGSTROM)?;
        let velocities = layout.optional(
            "velocities",
            &[atoms, 3],
            "angstrom/picosecond",
            NM_PER_ANGSTROM,
        );
        let forces = layout.optional(
            "forces",
            &[atoms, 3],
            "kilocalorie/mole/angstrom",
            KJ_PER_KCAL / NM_PER_ANGSTROM,
        );
        let time = layout.optional("time", &[], "picosecond", 1.0);
        // A cell that cannot be read would silently turn into "no cell".
        let cell = match (
            layout.variable("cell_lengths").is_some(),
            layout.variable("cell_angles").is_some(),
        ) {
            (false, false) => None,
            (true, true) => Some((
                layout.field("cell_lengths", &[3], "angstrom", NM_PER_ANGSTROM)?,
                layout.field("cell_angles", &[3], "degree", 1.0_f64.to_radians())?,
            )),
            _ => {
                return Err(invalid(
                    "NetCDF cell needs both cell_lengths and cell_angles",
                ))
            }
        };
        let warnings = layout.warnings;
        let frames = match frame_dimension.map(|index| header.dimensions[index].length) {
            None => 1,
            Some(Some(frames)) => frames,
            Some(None) => match header.records {
                Some(records) => records,
                // The writer streamed the file, so its length has to tell.
                None => length
                    .saturating_sub(header.records_begin().unwrap_or(length))
                    .checked_div(record_bytes)
                    .unwrap_or(0),
            },
        };
        Ok(Self {
            reader,
            length,
            position,
            title: text(&header.attributes, "title").unwrap_or("").to_owned(),
            frames,
            frame_index: 0,
            coordinates,
            velocities,
            forces,
            time,
            cell,
            bytes: Vec::new(),
            terminated: false,
            diagnostic: None,
            warnings,
        })
    }

    /// Number of frames in the file.
    pub fn frame_count(&self) -> u64 {
        self.frames
    }

    /// Index of the next frame.
    pub fn frame_index(&self) -> u64 {
        self.frame_index
    }

    pub fn title(&self) -> &str {
        &self.title
    }

    fn error(&self, code: DiagnosticCode, message: impl Into<String>) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(code, message)
                .with_frame(self.frame_index)
                .with_byte_offset(self.position)
                .with_field("netcdf"),
        )
    }

    fn read_field(&mut self, field: Field, name: &str) -> MolResult<Vec<f64>> {
        let bytes = field.values * if field.double { 8 } else { 4 };
        let start = self
            .frame_index
            .checked_mul(field.stride)
            .and_then(|offset| offset.checked_add(field.begin));
        // Checked before allocating, so a corrupt atom count is harmless.
        let Some(start) = start.filter(|start| {
            start
                .checked_add(bytes as u64)
                .is_some_and(|end| end <= self.length)
        }) else {
            return Err(self.error(
                DiagnosticCode::TruncatedFrame,
                format!("NetCDF file ends before the {name} of this frame"),
            ));
        };
        // A relative seek keeps the contents of a buffered reader.
        self.reader
            .seek_relative(start.wrapping_sub(self.position) as i64)
            .map_err(io_error)?;
        self.position = start;
        self.bytes.resize(bytes, 0);
        self.reader.read_exact(&mut self.bytes).map_err(io_error)?;
        self.position += bytes as u64;
        let scale = field.scale;
        let values = if field.double {
            self.bytes
                .as_chunks::<8>()
                .0
                .iter()
                .map(|bytes| f64::from_be_bytes(*bytes) * scale)
                .collect::<Vec<_>>()
        } else {
            self.bytes
                .as_chunks::<4>()
                .0
                .iter()
                .map(|bytes| f64::from(f32::from_be_bytes(*bytes)) * scale)
                .collect()
        };
        if values.iter().any(|value| !value.is_finite()) {
            return Err(self.error(
                DiagnosticCode::InvalidData,
                format!("NetCDF {name} is not finite"),
            ));
        }
        Ok(values)
    }

    fn read_cell(&mut self) -> MolResult<Option<Cell>> {
        let Some((lengths, angles)) = self.cell else {
            return Ok(None);
        };
        let lengths = self.read_field(lengths, "cell_lengths")?;
        let angles = self.read_field(angles, "cell_angles")?;
        if lengths.iter().all(|length| *length == 0.0) {
            return Ok(None);
        }
        cell_from_lengths_angles(
            [lengths[0], lengths[1], lengths[2]],
            [angles[0], angles[1], angles[2]],
        )
        .map(Some)
        .map_err(|_| self.error(DiagnosticCode::InvalidData, "NetCDF unit cell is invalid"))
    }

    fn read_frame(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.frame_index >= self.frames {
            return Ok(ReadStatus::End);
        }
        let positions = self.read_field(self.coordinates, "coordinates")?;
        let time = match self.time {
            Some(field) => Some(Time::from_ps(self.read_field(field, "time")?[0])?),
            None => None,
        };
        let velocities = match self.velocities {
            Some(field) => Some(self.read_field(field, "velocities")?),
            None => None,
        };
        let forces = match self.forces {
            Some(field) => Some(self.read_field(field, "forces")?),
            None => None,
        };
        let cell = self.read_cell()?;
        frame.clear_optional_fields();
        frame.set_positions(positions)?;
        frame.set_time(time)?;
        frame.set_velocities(velocities)?;
        frame.set_forces(forces)?;
        frame.set_cell(cell)?;
        self.frame_index += 1;
        Ok(ReadStatus::Ready)
    }
}

impl<R: Read + Seek> TrajectoryReader for NetcdfReader<R> {
    fn capabilities(&self) -> Capabilities {
        Format::Netcdf.capabilities()
    }

    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.terminated {
            return Ok(ReadStatus::End);
        }
        match self.read_frame(frame) {
            Ok(status) => Ok(status),
            Err(error) => {
                self.terminated = true;
                *frame = Frame::empty();
                match error {
                    MolError::Diagnostic { diagnostic }
                        if diagnostic.code == DiagnosticCode::TruncatedFrame =>
                    {
                        self.diagnostic = Some(*diagnostic);
                        Ok(ReadStatus::Truncated)
                    }
                    error => Err(error),
                }
            }
        }
    }

    fn skip_frames(&mut self, count: u64) -> MolResult<u64> {
        if self.terminated {
            return Ok(0);
        }
        let skipped = count.min(self.frames - self.frame_index);
        self.frame_index += skipped;
        Ok(skipped)
    }

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        self.diagnostic.as_ref()
    }

    fn warnings(&self) -> Vec<String> {
        self.warnings.clone()
    }
}
