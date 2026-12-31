//! CHARMM/NAMD/X-PLOR DCD trajectory codec.
//!
//! DCD is a sequence of Fortran records holding single-precision coordinates
//! in angstrom. Step and time are not stored per frame: the header gives the
//! first step, the step interval, and the time step in AKMA units.

use std::io::{Read, Seek, SeekFrom, Write};

use mol_core::{Cell, Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Periodicity, Time};

use crate::amber::cell_from_lengths_angles;
use crate::trajectory::io_error;
use crate::{Capabilities, Format, ReadStatus, TrajectoryReader, TrajectoryWriter, WriteSummary};

/// One AKMA time unit in ps, as used by CHARMM, NAMD, and OpenMM.
const AKMA_PS: f64 = 0.048_888_21;
const HEADER_BYTES: usize = 84;
const NM_PER_ANGSTROM: f64 = 0.1;
/// CHARMM itself stores the symmetric shape matrix from this version on. Other
/// programs identify themselves as version 24 and store lengths and angles.
const FIRST_SHAPE_MATRIX_VERSION: i32 = 25;
/// Largest accepted title, far above the few lines programs write.
const MAX_TITLE_BYTES: usize = 1 << 20;
const READ_CHUNK_BYTES: usize = 1 << 20;
const TITLE: &[u8] = b"Created by Molecular SDK";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ByteOrder {
    Little,
    Big,
}

impl ByteOrder {
    fn i32(self, bytes: [u8; 4]) -> i32 {
        match self {
            Self::Little => i32::from_le_bytes(bytes),
            Self::Big => i32::from_be_bytes(bytes),
        }
    }

    fn f32(self, bytes: [u8; 4]) -> f32 {
        f32::from_bits(self.i32(bytes) as u32)
    }

    fn f64(self, bytes: [u8; 8]) -> f64 {
        match self {
            Self::Little => f64::from_le_bytes(bytes),
            Self::Big => f64::from_be_bytes(bytes),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CellEncoding {
    /// A, gamma, B, beta, alpha, C with angles in degrees or as cosines.
    LengthsAngles,
    /// Lower triangle of the symmetric CHARMM shape matrix.
    ShapeMatrix,
}

struct Header {
    order: ByteOrder,
    particles: usize,
    declared_frames: i32,
    first_step: i32,
    step_interval: i32,
    time_step_ps: f64,
    cell: Option<CellEncoding>,
    fourth_dimension: bool,
    /// Zero-based moving atoms when some atoms are fixed.
    free_atoms: Option<Vec<usize>>,
}

pub struct DcdReader<R> {
    reader: R,
    header: Option<Header>,
    /// Angstrom coordinates of the first frame; supplies fixed atoms.
    fixed: Vec<f32>,
    axes: [Vec<f32>; 3],
    frame_index: u64,
    byte_offset: u64,
    terminated: bool,
    ended: bool,
    diagnostic: Option<Diagnostic>,
}

impl<R: Read> DcdReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            header: None,
            fixed: Vec::new(),
            axes: [Vec::new(), Vec::new(), Vec::new()],
            frame_index: 0,
            byte_offset: 0,
            terminated: false,
            ended: false,
            diagnostic: None,
        }
    }

    pub fn frame_index(&self) -> u64 {
        self.frame_index
    }

    fn error(&self, code: DiagnosticCode, message: impl Into<String>) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(code, message)
                .with_frame(self.frame_index)
                .with_byte_offset(self.byte_offset)
                .with_field("dcd"),
        )
    }

    fn invalid(&self, message: impl Into<String>) -> MolError {
        self.error(DiagnosticCode::InvalidData, message)
    }

    fn fill(&mut self, bytes: &mut [u8], allow_end: bool) -> MolResult<bool> {
        let mut filled = 0;
        while filled < bytes.len() {
            match self.reader.read(&mut bytes[filled..]) {
                Ok(0) if filled == 0 && allow_end => return Ok(false),
                Ok(0) => {
                    return Err(self.error(DiagnosticCode::TruncatedFrame, "truncated DCD record"))
                }
                Ok(count) => filled += count,
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
                Err(error) => return Err(io_error(error)),
            }
        }
        self.byte_offset += bytes.len() as u64;
        Ok(true)
    }

    fn read_marker(&mut self, order: ByteOrder) -> MolResult<i32> {
        let mut bytes = [0; 4];
        self.fill(&mut bytes, false)?;
        Ok(order.i32(bytes))
    }

    /// Reads a record body of `length` bytes and its closing marker.
    fn read_body(&mut self, order: ByteOrder, length: usize) -> MolResult<Vec<u8>> {
        let mut body = Vec::new();
        while body.len() < length {
            let start = body.len();
            body.resize(length.min(start + READ_CHUNK_BYTES), 0);
            self.fill(&mut body[start..], false)?;
        }
        if usize::try_from(self.read_marker(order)?) != Ok(length) {
            return Err(self.invalid("DCD record markers disagree"));
        }
        Ok(body)
    }

    fn read_record(&mut self, order: ByteOrder, length: usize, name: &str) -> MolResult<Vec<u8>> {
        let marker = self.read_marker(order)?;
        if usize::try_from(marker) != Ok(length) {
            return Err(self.invalid(format!(
                "DCD {name} record has {marker} bytes; expected {length}"
            )));
        }
        self.read_body(order, length)
    }

    fn read_header(&mut self) -> MolResult<Option<Header>> {
        let mut marker = [0; 4];
        if !self.fill(&mut marker, true)? {
            return Ok(None);
        }
        let order = if i32::from_le_bytes(marker) == HEADER_BYTES as i32 {
            ByteOrder::Little
        } else if i32::from_be_bytes(marker) == HEADER_BYTES as i32 {
            ByteOrder::Big
        } else {
            return Err(self.invalid("not a DCD file with 32-bit record markers"));
        };
        let body = self.read_body(order, HEADER_BYTES)?;
        match &body[..4] {
            b"CORD" => {}
            b"VELD" => {
                return Err(MolError::unsupported(
                    "this DCD file stores velocities instead of coordinates",
                ))
            }
            _ => return Err(self.invalid("unknown DCD content type")),
        }
        let words = body[4..].as_chunks::<4>().0;
        let control = |index: usize| order.i32(words[index]);
        let version = control(19);
        // X-PLOR leaves the version empty and stores a double-precision step.
        let (time_step, has_cell, fourth_dimension) = if version == 0 {
            let mut bytes = [0; 8];
            bytes.copy_from_slice(&body[4 + 9 * 4..4 + 11 * 4]);
            (order.f64(bytes), false, false)
        } else {
            (
                f64::from(order.f32(words[9])),
                control(10) != 0,
                control(11) != 0,
            )
        };
        if !time_step.is_finite() || time_step < 0.0 {
            return Err(self.invalid("DCD time step must be nonnegative and finite"));
        }

        let title_length = self.read_marker(order)?;
        let title_length = usize::try_from(title_length)
            .ok()
            .filter(|length| (4..=MAX_TITLE_BYTES).contains(length))
            .ok_or_else(|| self.invalid("invalid DCD title record"))?;
        self.read_body(order, title_length)?;

        let count = self.read_record(order, 4, "particle-count")?;
        let particles = order.i32([count[0], count[1], count[2], count[3]]);
        let particles = usize::try_from(particles)
            .ok()
            .filter(|count| *count > 0 && *count <= i32::MAX as usize / 4)
            .ok_or_else(|| self.invalid("DCD particle count is out of range"))?;

        let fixed = usize::try_from(control(8))
            .ok()
            .filter(|fixed| *fixed < particles)
            .ok_or_else(|| self.invalid("DCD fixed-atom count is out of range"))?;
        let free_atoms = if fixed == 0 {
            None
        } else {
            let body = self.read_record(order, (particles - fixed) * 4, "free-atom")?;
            let atoms = body
                .as_chunks::<4>()
                .0
                .iter()
                .map(|bytes| {
                    usize::try_from(order.i32(*bytes))
                        .ok()
                        .filter(|atom| (1..=particles).contains(atom))
                        .map(|atom| atom - 1)
                        .ok_or_else(|| self.invalid("DCD free-atom index is out of range"))
                })
                .collect::<MolResult<Vec<_>>>()?;
            Some(atoms)
        };
        Ok(Some(Header {
            order,
            particles,
            declared_frames: control(0),
            first_step: control(1),
            step_interval: control(2),
            time_step_ps: time_step * AKMA_PS,
            cell: has_cell.then_some(if version >= FIRST_SHAPE_MATRIX_VERSION {
                CellEncoding::ShapeMatrix
            } else {
                CellEncoding::LengthsAngles
            }),
            fourth_dimension,
            free_atoms,
        }))
    }

    fn decode_cell(&self, encoding: CellEncoding, values: [f64; 6]) -> MolResult<Option<Cell>> {
        if values.iter().any(|value| !value.is_finite()) {
            return Err(self.invalid("DCD unit cell is not finite"));
        }
        let lengths = match encoding {
            CellEncoding::LengthsAngles => [values[0], values[2], values[5]],
            CellEncoding::ShapeMatrix => [values[0], values[2], values[5]],
        };
        if lengths == [0.0; 3] {
            return Ok(None);
        }
        let cell = match encoding {
            CellEncoding::LengthsAngles => {
                let [_, gamma, _, beta, alpha, _] = values;
                let angles = [alpha, beta, gamma];
                // NAMD stores cosines, other programs store degrees.
                let angles = if angles.iter().all(|value| value.abs() <= 1.0) {
                    angles.map(f64::acos)
                } else {
                    angles.map(f64::to_radians)
                };
                cell_from_lengths_angles(lengths.map(|value| value * NM_PER_ANGSTROM), angles)
            }
            CellEncoding::ShapeMatrix => {
                let [xx, xy, yy, xz, yz, zz] = values.map(|value| value * NM_PER_ANGSTROM);
                Cell::new(
                    [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]],
                    [Periodicity::Periodic; 3],
                )
            }
        };
        cell.map(Some)
            .map_err(|_| self.invalid("DCD unit cell is invalid"))
    }

    fn read_frame(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.header.is_none() {
            self.header = self.read_header()?;
        }
        let Some(header) = self.header.take() else {
            return Err(self.error(DiagnosticCode::TruncatedFrame, "DCD file is empty"));
        };
        let result = self.read_frame_with(&header, frame);
        self.header = Some(header);
        result
    }

    fn read_frame_with(&mut self, header: &Header, frame: &mut Frame) -> MolResult<ReadStatus> {
        let order = header.order;
        let mut marker = [0; 4];
        if !self.fill(&mut marker, true)? {
            self.ended = true;
            return Ok(ReadStatus::End);
        }
        let mut length = usize::try_from(order.i32(marker))
            .map_err(|_| self.invalid("DCD record length is negative"))?;
        let mut cell = None;
        if let Some(encoding) = header.cell {
            if length != 48 {
                return Err(self.invalid("DCD unit-cell record must have 48 bytes"));
            }
            let body = self.read_body(order, length)?;
            let mut values = [0.0; 6];
            for (value, bytes) in values.iter_mut().zip(body.as_chunks::<8>().0) {
                *value = order.f64(*bytes);
            }
            cell = self.decode_cell(encoding, values)?;
            length = usize::try_from(self.read_marker(order)?)
                .map_err(|_| self.invalid("DCD record length is negative"))?;
        }
        // The first frame lists every atom even when some are fixed.
        let moving = match &header.free_atoms {
            Some(atoms) if self.frame_index > 0 => Some(atoms),
            _ => None,
        };
        let expected = moving.map_or(header.particles, Vec::len) * 4;
        for axis in 0..3 {
            if axis > 0 {
                length = usize::try_from(self.read_marker(order)?)
                    .map_err(|_| self.invalid("DCD record length is negative"))?;
            }
            if length != expected {
                return Err(self.invalid(format!(
                    "DCD coordinate record has {length} bytes; expected {expected}"
                )));
            }
            let body = self.read_body(order, length)?;
            let values = &mut self.axes[axis];
            values.clear();
            values.extend(
                body.as_chunks::<4>()
                    .0
                    .iter()
                    .map(|bytes| order.f32(*bytes)),
            );
            if values.iter().any(|value| !value.is_finite()) {
                return Err(self.invalid("DCD coordinate is not finite"));
            }
        }
        if header.fourth_dimension {
            let length = usize::try_from(self.read_marker(order)?)
                .map_err(|_| self.invalid("DCD record length is negative"))?;
            if length != expected {
                return Err(self.invalid("DCD fourth-dimension record has a wrong length"));
            }
            self.read_body(order, length)?;
        }

        let [x, y, z] = &self.axes;
        let interleaved = x
            .iter()
            .zip(y)
            .zip(z)
            .flat_map(|((x, y), z)| [*x, *y, *z])
            .collect::<Vec<_>>();
        let angstrom = match moving {
            Some(atoms) => {
                let mut all = self.fixed.clone();
                for (atom, point) in atoms.iter().zip(interleaved.as_chunks::<3>().0) {
                    all[atom * 3..atom * 3 + 3].copy_from_slice(point);
                }
                all
            }
            None => interleaved,
        };
        frame.clear_optional_fields();
        frame.set_positions(
            angstrom
                .iter()
                .map(|value| f64::from(*value) * NM_PER_ANGSTROM)
                .collect(),
        )?;
        if header.free_atoms.is_some() && self.frame_index == 0 {
            self.fixed = angstrom;
        }
        if header.step_interval > 0 {
            let step = i64::try_from(self.frame_index)
                .ok()
                .and_then(|index| index.checked_mul(i64::from(header.step_interval)))
                .and_then(|step| step.checked_add(i64::from(header.first_step)))
                .ok_or_else(|| self.invalid("DCD step overflows"))?;
            frame.set_step(Some(step));
            if header.time_step_ps > 0.0 {
                frame.set_time(Some(Time::from_ps(step as f64 * header.time_step_ps)?))?;
            }
        }
        frame.set_cell(cell)?;
        self.frame_index += 1;
        Ok(ReadStatus::Ready)
    }
}

impl<R: Read> TrajectoryReader for DcdReader<R> {
    fn capabilities(&self) -> Capabilities {
        Format::Dcd.capabilities()
    }

    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.terminated {
            return Ok(ReadStatus::End);
        }
        match self.read_frame(frame) {
            Ok(status) => {
                self.terminated = status == ReadStatus::End;
                Ok(status)
            }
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

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        self.diagnostic.as_ref()
    }

    fn warnings(&self) -> Vec<String> {
        let mut warnings = Vec::new();
        let Some(header) = &self.header else {
            return warnings;
        };
        if self.ended && u64::try_from(header.declared_frames) != Ok(self.frame_index) {
            warnings.push(format!(
                "DCD header declares {} frame(s) but the file contains {}",
                header.declared_frames, self.frame_index
            ));
        }
        if header.step_interval <= 0 {
            warnings.push("DCD header has no step interval; step and time are unknown".to_owned());
        } else if header.time_step_ps == 0.0 {
            warnings.push("DCD header has no time step; time is unknown".to_owned());
        }
        if header.fourth_dimension {
            warnings.push("DCD fourth-dimension coordinates were ignored".to_owned());
        }
        warnings
    }
}

/// Time axis of the frames written so far: `time = step * time step`.
#[derive(Debug, Clone, Copy)]
struct TimeAxis {
    first_step: i64,
    last_step: i64,
    interval: Option<i64>,
    has_time: bool,
    /// Time steps in ps compatible with every frame.
    time_step: (f64, f64),
}

/// Writes little-endian CHARMM-style DCD, the variant other programs read.
///
/// The header is completed by [`TrajectoryWriter::finish`], so the output must
/// be seekable.
pub struct DcdWriter<W> {
    writer: W,
    buffer: Vec<u8>,
    start: u64,
    frames: u64,
    particles: usize,
    has_cell: bool,
    /// `None` when frames carry no step.
    axis: Option<TimeAxis>,
    failed: bool,
}

impl<W: Write + Seek> DcdWriter<W> {
    pub fn new(writer: W) -> Self {
        Self {
            writer,
            buffer: Vec::new(),
            start: 0,
            frames: 0,
            particles: 0,
            has_cell: false,
            axis: None,
            failed: false,
        }
    }

    fn advance_axis(&self, frame: &Frame) -> MolResult<Option<TimeAxis>> {
        let Some(step) = frame.step() else {
            if frame.time().is_some() {
                return Err(MolError::unsupported(
                    "DCD cannot store a time without a step",
                ));
            }
            if self.axis.is_some() {
                return Err(MolError::invalid("step is missing from some DCD frames"));
            }
            return Ok(None);
        };
        if i32::try_from(step).is_err() {
            return Err(MolError::invalid(
                "DCD step does not fit in a signed 32-bit integer",
            ));
        }
        let mut axis = match self.axis {
            Some(axis) => axis,
            None if self.frames > 0 => {
                return Err(MolError::invalid("step is missing from some DCD frames"))
            }
            None => TimeAxis {
                first_step: step,
                last_step: step,
                interval: None,
                has_time: frame.time().is_some(),
                time_step: (0.0, f64::INFINITY),
            },
        };
        if self.frames > 0 {
            let interval = step - axis.last_step;
            if interval <= 0 || axis.interval.is_some_and(|expected| expected != interval) {
                return Err(MolError::unsupported(
                    "DCD requires a constant positive step interval",
                ));
            }
            axis.interval = Some(interval);
            axis.last_step = step;
        }
        if axis.has_time != frame.time().is_some() {
            return Err(MolError::invalid("time is missing from some DCD frames"));
        }
        if let Some(time) = frame.time() {
            let time = time.as_ps();
            // Times read from XTC, TRR, or DCD carry single-precision error.
            let error = 4.0 * f64::from(f32::EPSILON) * time.abs();
            let (low, high) = if step == 0 {
                if time == 0.0 {
                    axis.time_step
                } else {
                    (f64::INFINITY, 0.0)
                }
            } else {
                let bounds = [(time - error) / step as f64, (time + error) / step as f64];
                (
                    axis.time_step.0.max(bounds[0].min(bounds[1])),
                    axis.time_step.1.min(bounds[0].max(bounds[1])),
                )
            };
            if low > high {
                return Err(MolError::unsupported(format!(
                    "DCD stores time only as step times a constant time step; step {step} at {time} ps does not fit"
                )));
            }
            axis.time_step = (low, high);
        }
        Ok(Some(axis))
    }

    fn push_record(&mut self, body: &[u8]) {
        let length = (body.len() as u32).to_le_bytes();
        self.buffer.extend_from_slice(&length);
        self.buffer.extend_from_slice(body);
        self.buffer.extend_from_slice(&length);
    }

    fn push_header(&mut self) -> MolResult<()> {
        let mut control = [0_i32; 20];
        control[0] = i32::try_from(self.frames)
            .map_err(|_| MolError::invalid("too many frames for a DCD header"))?;
        if let Some(axis) = &self.axis {
            let interval = axis.interval.unwrap_or(1);
            let narrow = |value: i64| {
                i32::try_from(value)
                    .map_err(|_| MolError::invalid("DCD step range exceeds 32-bit integers"))
            };
            control[1] = narrow(axis.first_step)?;
            control[2] = narrow(interval)?;
            control[3] = narrow(axis.last_step - axis.first_step + interval)?;
            let (low, high) = axis.time_step;
            if axis.has_time && high.is_finite() {
                let time_step = (0.5 * (low + high) / AKMA_PS) as f32;
                control[9] = time_step.to_bits() as i32;
            }
        }
        control[10] = i32::from(self.has_cell);
        control[19] = FIRST_SHAPE_MATRIX_VERSION - 1;
        let mut body = b"CORD".to_vec();
        for value in control {
            body.extend_from_slice(&value.to_le_bytes());
        }
        self.push_record(&body);
        Ok(())
    }

    fn encode(&mut self, frame: &Frame) -> MolResult<Option<TimeAxis>> {
        frame.validate()?;
        if frame.velocities().is_some() || frame.forces().is_some() {
            return Err(MolError::unsupported(
                "DCD cannot preserve velocities or forces",
            ));
        }
        let particles = frame.particle_count();
        if particles == 0 || particles > i32::MAX as usize / 4 {
            return Err(MolError::invalid("DCD particle count is out of range"));
        }
        if self.frames > 0 {
            if particles != self.particles {
                return Err(MolError::invalid(
                    "DCD particle count changed between frames",
                ));
            }
            if frame.cell().is_some() != self.has_cell {
                return Err(MolError::unsupported(
                    "DCD requires a cell in every frame or in none",
                ));
            }
        }
        let axis = self.advance_axis(frame)?;
        self.buffer.clear();
        if self.frames == 0 {
            self.has_cell = frame.cell().is_some();
            self.push_header()?;
            let mut title = 1_i32.to_le_bytes().to_vec();
            title.extend_from_slice(TITLE);
            title.resize(4 + 80, b' ');
            self.push_record(&title);
            self.push_record(&(particles as i32).to_le_bytes());
        }
        if let Some(cell) = frame.cell() {
            let record = encode_cell(cell)?;
            self.push_record(&record);
        }
        for axis in 0..3 {
            let mut record = Vec::with_capacity(particles * 4);
            for point in frame.positions().as_chunks::<3>().0 {
                let value = (point[axis] / NM_PER_ANGSTROM) as f32;
                if !value.is_finite() {
                    return Err(MolError::invalid(
                        "DCD coordinate does not fit in single precision",
                    ));
                }
                record.extend_from_slice(&value.to_le_bytes());
            }
            self.push_record(&record);
        }
        Ok(axis)
    }
}

/// Lengths and angles imply a cell with `a` along x and `b` in the xy plane.
fn encode_cell(cell: &Cell) -> MolResult<Vec<u8>> {
    let [a, b, c] = cell.vectors;
    let scale = cell
        .vectors
        .iter()
        .flatten()
        .fold(0.0_f64, |high, value| high.max(value.abs()));
    if cell.periodicity != [Periodicity::Periodic; 3] {
        return Err(MolError::unsupported(
            "DCD cells must be periodic in all directions",
        ));
    }
    if [a[1], a[2], b[2]]
        .iter()
        .any(|value| value.abs() > f64::from(f32::EPSILON) * scale)
        || a[0] <= 0.0
        || b[1] <= 0.0
        || c[2] <= 0.0
    {
        return Err(MolError::unsupported(
            "DCD cannot preserve this rotated cell orientation",
        ));
    }
    let dot = |left: [f64; 3], right: [f64; 3]| -> f64 {
        (0..3).map(|axis| left[axis] * right[axis]).sum()
    };
    let length = |vector| dot(vector, vector).sqrt();
    let angle = |left, right| {
        (dot(left, right) / (length(left) * length(right)))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees()
    };
    Ok([
        length(a) / NM_PER_ANGSTROM,
        angle(a, b),
        length(b) / NM_PER_ANGSTROM,
        angle(a, c),
        angle(b, c),
        length(c) / NM_PER_ANGSTROM,
    ]
    .iter()
    .flat_map(|value| value.to_le_bytes())
    .collect())
}

impl<W: Write + Seek> TrajectoryWriter for DcdWriter<W> {
    fn capabilities(&self) -> Capabilities {
        Format::Dcd.capabilities()
    }

    fn write_frame(&mut self, frame: &Frame) -> MolResult<()> {
        if self.failed {
            return Err(MolError::io("DCD writer is in a failed state"));
        }
        let axis = self.encode(frame)?;
        let result = (|| {
            if self.frames == 0 {
                self.start = self.writer.stream_position()?;
            }
            self.writer.write_all(&self.buffer)
        })();
        if let Err(error) = result {
            self.failed = true;
            return Err(io_error(error));
        }
        self.axis = axis;
        self.frames += 1;
        self.particles = frame.particle_count();
        Ok(())
    }

    fn finish(mut self) -> MolResult<WriteSummary> {
        if self.failed {
            return Err(MolError::io("DCD writer is in a failed state"));
        }
        if self.frames == 0 {
            return Err(MolError::invalid(
                "a DCD file needs at least one frame to define its particle count",
            ));
        }
        self.buffer.clear();
        self.push_header()?;
        let result = (|| {
            let end = self.writer.stream_position()?;
            self.writer.seek(SeekFrom::Start(self.start))?;
            self.writer.write_all(&self.buffer)?;
            self.writer.seek(SeekFrom::Start(end))?;
            self.writer.flush()
        })();
        result.map_err(io_error)?;
        Ok(WriteSummary {
            format: Format::Dcd,
            frames: self.frames,
            particles: self.particles,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn frame(index: i64) -> Frame {
        let mut frame = Frame::new(
            (0..15)
                .map(|value| 0.25 * f64::from(value) - 1.0 + index as f64)
                .collect(),
        )
        .unwrap();
        frame.set_step(Some(100 + index * 50));
        frame
            .set_time(Some(
                Time::from_ps((100 + index * 50) as f64 * 0.002).unwrap(),
            ))
            .unwrap();
        frame
            .set_cell(Some(
                Cell::new(
                    [[4.0, 0.0, 0.0], [0.5, 4.5, 0.0], [0.25, 0.75, 5.0]],
                    [Periodicity::Periodic; 3],
                )
                .unwrap(),
            ))
            .unwrap();
        frame
    }

    fn write(frames: &[Frame]) -> Vec<u8> {
        let mut output = Cursor::new(Vec::new());
        let mut writer = DcdWriter::new(&mut output);
        for frame in frames {
            writer.write_frame(frame).unwrap();
        }
        writer.finish().unwrap();
        output.into_inner()
    }

    fn read_all(bytes: &[u8]) -> (Vec<Frame>, Vec<String>) {
        let mut reader = DcdReader::new(Cursor::new(bytes));
        let mut frames = Vec::new();
        let mut frame = Frame::empty();
        while reader.read_into(&mut frame).unwrap() == ReadStatus::Ready {
            frames.push(frame.clone());
        }
        (frames, reader.warnings())
    }

    fn assert_same(actual: &Frame, expected: &Frame) {
        assert_eq!(actual.step(), expected.step());
        let close = |left: f64, right: f64| (left - right).abs() <= 1.0e-6 * right.abs().max(1.0);
        for (left, right) in actual.positions().iter().zip(expected.positions()) {
            assert!(close(*left, *right), "{left} vs {right}");
        }
        assert_eq!(actual.time().is_some(), expected.time().is_some());
        if let (Some(left), Some(right)) = (actual.time(), expected.time()) {
            assert!(close(left.as_ps(), right.as_ps()));
        }
        assert_eq!(actual.cell().is_some(), expected.cell().is_some());
        if let (Some(left), Some(right)) = (actual.cell(), expected.cell()) {
            for (left, right) in left
                .vectors
                .iter()
                .flatten()
                .zip(right.vectors.iter().flatten())
            {
                assert!(close(*left, *right));
            }
        }
    }

    /// Reverses every number of a file written by this module.
    fn swap_bytes(bytes: &[u8]) -> Vec<u8> {
        let mut swapped = Vec::new();
        let mut offset = 0;
        let mut record = 0;
        while offset < bytes.len() {
            let mut marker = [0; 4];
            marker.copy_from_slice(&bytes[offset..offset + 4]);
            let length = u32::from_le_bytes(marker) as usize;
            let body = &bytes[offset + 4..offset + 4 + length];
            swapped.extend_from_slice(&(length as u32).to_be_bytes());
            let (text, width) = match (record, length) {
                (0, _) => (0..4, 4),
                (1, _) => (4..length, 4),
                (_, 48) => (0..0, 8),
                _ => (0..0, 4),
            };
            let mut position = 0;
            while position < length {
                if text.contains(&position) {
                    swapped.push(body[position]);
                    position += 1;
                } else {
                    swapped.extend(body[position..position + width].iter().rev());
                    position += width;
                }
            }
            swapped.extend_from_slice(&(length as u32).to_be_bytes());
            offset += length + 8;
            record += 1;
        }
        swapped
    }

    #[test]
    fn round_trips_positions_cell_step_and_time() {
        let frames = [frame(0), frame(1), frame(2)];
        let bytes = write(&frames);
        for bytes in [bytes.clone(), swap_bytes(&bytes)] {
            let (read, warnings) = read_all(&bytes);
            assert_eq!(read.len(), 3);
            for (actual, expected) in read.iter().zip(&frames) {
                assert_same(actual, expected);
            }
            assert!(warnings.is_empty(), "{warnings:?}");
        }
    }

    #[test]
    fn reads_an_openmm_trajectory() {
        let (frames, warnings) = read_all(include_bytes!("../../../tests/fixtures/engine.dcd"));
        assert!(warnings.is_empty(), "{warnings:?}");
        assert_eq!(frames.len(), 4);
        for (index, frame) in frames.iter().enumerate() {
            assert_eq!(frame.step(), Some(500 * (index as i64 + 1)));
            let time = frame.time().unwrap().as_ps();
            assert!((time - (index + 1) as f64).abs() < 1.0e-6);
        }
        // Reference values printed by mdtraj, in angstrom.
        for (actual, expected) in frames[0].positions()[..3]
            .iter()
            .zip([6.911684, 16.432364, 6.608741])
        {
            assert!((actual * 10.0 - expected).abs() < 1.0e-5);
        }
        let [a, b, c] = frames[0].cell().unwrap().vectors;
        let length =
            |vector: [f64; 3]| vector.iter().map(|value| value * value).sum::<f64>().sqrt();
        for (vector, expected) in [(a, 4.0), (b, 4.5), (c, 5.0)] {
            assert!((length(vector) - expected).abs() < 1.0e-6);
        }
        let cosine = (b[0] * c[0] + b[1] * c[1]) / (4.5 * 5.0);
        assert!((cosine - 80.0_f64.to_radians().cos()).abs() < 1.0e-6);
    }

    #[test]
    fn missing_step_time_and_cell_stay_missing() {
        let bare = Frame::new(vec![0.5; 6]).unwrap();
        let (read, warnings) = read_all(&write(&[bare.clone(), bare.clone()]));
        assert_same(&read[1], &bare);
        assert_eq!(warnings.len(), 1);
        let mut stepped = bare;
        stepped.set_step(Some(7));
        let (read, warnings) = read_all(&write(&[stepped.clone()]));
        assert_same(&read[0], &stepped);
        assert_eq!(warnings.len(), 1);
    }

    #[test]
    fn single_precision_times_from_other_formats_are_accepted() {
        let mut frames = Vec::new();
        for index in 0..2000_i64 {
            let mut frame = Frame::new(vec![0.0; 3]).unwrap();
            frame.set_step(Some(index * 50));
            let time = (index as f64 * 0.1) as f32;
            frame
                .set_time(Some(Time::from_ps(f64::from(time)).unwrap()))
                .unwrap();
            frames.push(frame);
        }
        let (read, _) = read_all(&write(&frames));
        let last = read[1999].time().unwrap().as_ps();
        assert!((last - 199.9).abs() < 1.0e-4, "{last}");
    }

    #[test]
    fn unrepresentable_frames_are_rejected_without_damaging_the_file() {
        let mut output = Cursor::new(Vec::new());
        let mut writer = DcdWriter::new(&mut output);
        writer.write_frame(&frame(0)).unwrap();
        writer.write_frame(&frame(1)).unwrap();
        let irregular = frame(3);
        let mut offset_time = frame(2);
        offset_time.set_time(Some(Time::new(0.9))).unwrap();
        let mut no_time = frame(2);
        no_time.set_time(None).unwrap();
        let mut no_cell = frame(2);
        no_cell.set_cell(None).unwrap();
        let mut moving = frame(2);
        moving.set_velocities(Some(vec![0.0; 15])).unwrap();
        let mut rotated = frame(2);
        rotated
            .set_cell(Some(
                Cell::new(
                    [[4.0, 0.1, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]],
                    [Periodicity::Periodic; 3],
                )
                .unwrap(),
            ))
            .unwrap();
        for rejected in [irregular, offset_time, no_time, no_cell, moving, rotated] {
            assert!(writer.write_frame(&rejected).is_err());
        }
        writer.write_frame(&frame(2)).unwrap();
        writer.finish().unwrap();
        assert_eq!(output.into_inner(), write(&[frame(0), frame(1), frame(2)]));
        assert!(DcdWriter::new(Cursor::new(Vec::new())).finish().is_err());
    }

    #[test]
    fn namd_cosines_and_charmm_shape_matrices_are_decoded() {
        let plain = write(&[frame(0)]);
        let cell_at = 92 + 92 + 12 + 4;
        let store = |values: [f64; 6], version: i32| {
            let mut bytes = plain.clone();
            for (index, value) in values.iter().enumerate() {
                bytes[cell_at + index * 8..cell_at + index * 8 + 8]
                    .copy_from_slice(&value.to_le_bytes());
            }
            bytes[4 + 4 + 19 * 4..4 + 4 + 20 * 4].copy_from_slice(&version.to_le_bytes());
            read_all(&bytes).0[0].cell().copied()
        };
        let cosine = store([40.0, 0.5, 40.0, 0.0, 0.0, 50.0], 24).unwrap();
        assert!((cosine.vectors[1][0] - 2.0).abs() < 1.0e-12);
        assert!((cosine.vectors[1][1] - 4.0 * 0.75_f64.sqrt()).abs() < 1.0e-12);
        let shape = store([40.0, 2.0, 41.0, 3.0, 4.0, 42.0], 40).unwrap();
        for (row, column, expected) in [(0, 1, 0.2), (1, 0, 0.2), (0, 2, 0.3), (2, 1, 0.4)] {
            assert!((shape.vectors[row][column] - expected).abs() < 1.0e-12);
        }
        assert_eq!(store([0.0; 6], 24), None);
    }

    #[test]
    fn fixed_atoms_keep_their_first_position() {
        let mut bytes = Vec::new();
        let mut push = |body: Vec<u8>| {
            bytes.extend_from_slice(&(body.len() as u32).to_le_bytes());
            bytes.extend_from_slice(&body);
            bytes.extend_from_slice(&(body.len() as u32).to_le_bytes());
        };
        let mut control = [0_i32; 20];
        control[0] = 2;
        control[2] = 1;
        control[8] = 2;
        let mut header = b"CORD".to_vec();
        header.extend(control.iter().flat_map(|value| value.to_le_bytes()));
        // X-PLOR layout: version zero and a double-precision time step.
        header[4 + 36..4 + 44].copy_from_slice(&2.0_f64.to_le_bytes());
        push(header);
        push([&0_i32.to_le_bytes()[..]].concat());
        push(3_i32.to_le_bytes().to_vec());
        push(2_i32.to_le_bytes().to_vec());
        for start in [10.0_f32, 20.0, 30.0] {
            push(
                [0.0, 1.0, 2.0]
                    .iter()
                    .flat_map(|value| (start + value).to_le_bytes())
                    .collect(),
            );
        }
        for value in [15.0_f32, 25.0, 35.0] {
            push(value.to_le_bytes().to_vec());
        }
        let (read, warnings) = read_all(&bytes);
        assert!(warnings.is_empty(), "{warnings:?}");
        let expected = [1.0, 2.0, 3.0, 1.5, 2.5, 3.5, 1.2, 2.2, 3.2];
        for (actual, expected) in read[1].positions().iter().zip(expected) {
            assert!((actual - expected).abs() < 1.0e-6);
        }
        let time = read[1].time().unwrap().as_ps();
        assert!((time - 2.0 * AKMA_PS).abs() < 1.0e-12);
    }

    #[test]
    fn truncation_damage_and_wrong_frame_counts_are_reported() {
        let one = write(&[frame(0)]).len();
        let bytes = write(&[frame(0), frame(1)]);
        for length in (one + 1)..bytes.len() {
            let mut reader = DcdReader::new(Cursor::new(&bytes[..length]));
            let mut buffer = Frame::empty();
            assert_eq!(reader.read_into(&mut buffer).unwrap(), ReadStatus::Ready);
            assert_eq!(
                reader.read_into(&mut buffer).unwrap(),
                ReadStatus::Truncated
            );
            assert_eq!(reader.read_into(&mut buffer).unwrap(), ReadStatus::End);
        }
        let (read, warnings) = read_all(&bytes[..one]);
        assert_eq!((read.len(), warnings.len()), (1, 1));
        let mut empty = Frame::empty();
        assert_eq!(
            DcdReader::new(Cursor::new(b""))
                .read_into(&mut empty)
                .unwrap(),
            ReadStatus::Truncated
        );
        for (offset, value) in [(0, 85_i32), (4, 0), (88, 80), (92 + 92 + 4, -1), (196, 40)] {
            let mut damaged = bytes.clone();
            damaged[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
            assert!(
                DcdReader::new(Cursor::new(damaged))
                    .read_into(&mut empty)
                    .is_err(),
                "offset {offset}"
            );
        }
    }
}
