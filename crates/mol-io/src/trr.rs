//! GROMACS TRR trajectory codec: uncompressed XDR positions, velocities, and
//! forces in single or double precision.

use std::io::{Read, Write};

use mol_core::{Cell, Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Periodicity, Time};

use crate::trajectory::io_error;
use crate::{Capabilities, Format, ReadStatus, TrajectoryReader, TrajectoryWriter, WriteSummary};

const TRR_MAGIC: i32 = 1993;
const VERSION: &[u8; 12] = b"GMX_trn_file";
/// Coordinates are read in pieces so a forged header cannot force a large
/// allocation before the file runs out.
const READ_CHUNK_BYTES: usize = 1 << 20;

/// Floating-point width of the stored values.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum TrrPrecision {
    /// What mixed-precision GROMACS builds write.
    #[default]
    Single,
    Double,
}

impl TrrPrecision {
    const fn bytes(self) -> usize {
        match self {
            Self::Single => 4,
            Self::Double => 8,
        }
    }
}

struct Header {
    precision: TrrPrecision,
    box_size: usize,
    /// Virial and pressure tensors, which `Frame` does not represent.
    skipped_size: usize,
    position_size: usize,
    velocity_size: usize,
    force_size: usize,
    particles: usize,
    step: i32,
    time: f64,
}

pub struct TrrReader<R> {
    reader: R,
    frame_index: u64,
    skipped_without_positions: u64,
    expected_particles: Option<usize>,
    byte_offset: u64,
    terminated: bool,
    diagnostic: Option<Diagnostic>,
}

impl<R: Read> TrrReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            frame_index: 0,
            skipped_without_positions: 0,
            expected_particles: None,
            byte_offset: 0,
            terminated: false,
            diagnostic: None,
        }
    }

    /// Number of frames returned so far.
    pub fn frame_index(&self) -> u64 {
        self.frame_index
    }

    fn error(&self, code: DiagnosticCode, message: impl Into<String>) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(code, message)
                .with_frame(self.frame_index + self.skipped_without_positions)
                .with_byte_offset(self.byte_offset)
                .with_field("trr"),
        )
    }

    fn invalid(&self, message: impl Into<String>) -> MolError {
        self.error(DiagnosticCode::InvalidData, message)
    }

    /// Returns `false` only at a clean end of file.
    fn fill(&mut self, bytes: &mut [u8], allow_end: bool) -> MolResult<bool> {
        let mut filled = 0;
        while filled < bytes.len() {
            match self.reader.read(&mut bytes[filled..]) {
                Ok(0) if filled == 0 && allow_end => return Ok(false),
                Ok(0) => {
                    return Err(self.error(DiagnosticCode::TruncatedFrame, "truncated TRR frame"))
                }
                Ok(count) => filled += count,
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
                Err(error) => return Err(io_error(error)),
            }
        }
        self.byte_offset += bytes.len() as u64;
        Ok(true)
    }

    fn read_i32(&mut self) -> MolResult<i32> {
        let mut bytes = [0; 4];
        self.fill(&mut bytes, false)?;
        Ok(i32::from_be_bytes(bytes))
    }

    fn read_size(&mut self, field: &str) -> MolResult<usize> {
        let value = self.read_i32()?;
        usize::try_from(value).map_err(|_| self.invalid(format!("TRR {field} is negative")))
    }

    fn read_reals(
        &mut self,
        byte_count: usize,
        precision: TrrPrecision,
        field: &str,
    ) -> MolResult<Vec<f64>> {
        let mut values = Vec::new();
        let mut buffer = vec![0; byte_count.min(READ_CHUNK_BYTES)];
        let mut remaining = byte_count;
        while remaining > 0 {
            let count = remaining.min(READ_CHUNK_BYTES);
            self.fill(&mut buffer[..count], false)?;
            match precision {
                TrrPrecision::Single => values.extend(
                    buffer[..count]
                        .as_chunks::<4>()
                        .0
                        .iter()
                        .map(|bytes| f64::from(f32::from_be_bytes(*bytes))),
                ),
                TrrPrecision::Double => values.extend(
                    buffer[..count]
                        .as_chunks::<8>()
                        .0
                        .iter()
                        .map(|bytes| f64::from_be_bytes(*bytes)),
                ),
            }
            remaining -= count;
        }
        if values.iter().any(|value| !value.is_finite()) {
            return Err(self.invalid(format!("TRR {field} is not finite")));
        }
        Ok(values)
    }

    fn skip(&mut self, byte_count: usize) -> MolResult<()> {
        let mut buffer = vec![0; byte_count.min(READ_CHUNK_BYTES)];
        let mut remaining = byte_count;
        while remaining > 0 {
            let count = remaining.min(READ_CHUNK_BYTES);
            self.fill(&mut buffer[..count], false)?;
            remaining -= count;
        }
        Ok(())
    }

    fn read_header(&mut self) -> MolResult<Option<Header>> {
        let mut magic = [0; 4];
        if !self.fill(&mut magic, true)? {
            return Ok(None);
        }
        let magic = i32::from_be_bytes(magic);
        if magic != TRR_MAGIC {
            return Err(self.invalid(format!("invalid TRR magic {magic}")));
        }
        // The version string is stored with its C length and its XDR length.
        let c_length = self.read_i32()?;
        let xdr_length = self.read_i32()?;
        let mut version = [0; VERSION.len()];
        self.fill(&mut version, false)?;
        if c_length != VERSION.len() as i32 + 1
            || xdr_length != VERSION.len() as i32
            || version != *VERSION
        {
            return Err(self.invalid("unknown TRR version string"));
        }
        let input_record = self.read_size("input-record size")?;
        let energy = self.read_size("energy size")?;
        let box_size = self.read_size("box size")?;
        let virial = self.read_size("virial size")?;
        let pressure = self.read_size("pressure size")?;
        let topology = self.read_size("topology size")?;
        let symbols = self.read_size("symbol size")?;
        let position_size = self.read_size("position size")?;
        let velocity_size = self.read_size("velocity size")?;
        let force_size = self.read_size("force size")?;
        let particles = self.read_size("particle count")?;
        let step = self.read_i32()?;
        let _energy_count = self.read_i32()?;
        if [input_record, energy, topology, symbols] != [0; 4] {
            return Err(self.invalid("TRR frame contains obsolete data blocks"));
        }
        if particles == 0 {
            return Err(self.invalid("TRR particle count must be positive"));
        }
        let vectors = particles
            .checked_mul(3)
            .ok_or_else(|| self.invalid("TRR particle count overflows"))?;
        let sized = [
            (box_size, 9),
            (virial, 9),
            (pressure, 9),
            (position_size, vectors),
            (velocity_size, vectors),
            (force_size, vectors),
        ];
        let Some((bytes, count)) = sized.into_iter().find(|(bytes, _)| *bytes != 0) else {
            return Err(self.invalid("TRR frame contains no data to infer its precision"));
        };
        let precision = [TrrPrecision::Single, TrrPrecision::Double]
            .into_iter()
            .find(|precision| count.checked_mul(precision.bytes()) == Some(bytes))
            .ok_or_else(|| self.invalid("TRR block size matches neither precision"))?;
        if sized
            .iter()
            .any(|(bytes, count)| *bytes != 0 && *bytes != count * precision.bytes())
        {
            return Err(self.invalid("TRR block sizes disagree with the particle count"));
        }
        let time = self.read_reals(precision.bytes(), precision, "time")?[0];
        let _lambda = self.read_reals(precision.bytes(), precision, "lambda")?;
        Ok(Some(Header {
            precision,
            box_size,
            skipped_size: virial + pressure,
            position_size,
            velocity_size,
            force_size,
            particles,
            step,
            time,
        }))
    }

    fn read_frame(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        loop {
            let Some(header) = self.read_header()? else {
                return Ok(ReadStatus::End);
            };
            if let Some(expected) = self.expected_particles {
                if header.particles != expected {
                    return Err(self.invalid(format!(
                        "TRR particle count changed from {expected} to {}",
                        header.particles
                    )));
                }
            }
            let cell = self.read_cell(&header)?;
            self.skip(header.skipped_size)?;
            if header.position_size == 0 {
                self.skip(header.velocity_size)?;
                self.skip(header.force_size)?;
                self.expected_particles = Some(header.particles);
                self.skipped_without_positions += 1;
                continue;
            }
            let precision = header.precision;
            let positions = self.read_reals(header.position_size, precision, "position")?;
            let velocities = (header.velocity_size != 0)
                .then(|| self.read_reals(header.velocity_size, precision, "velocity"))
                .transpose()?;
            let forces = (header.force_size != 0)
                .then(|| self.read_reals(header.force_size, precision, "force"))
                .transpose()?;
            frame.clear_optional_fields();
            frame.set_positions(positions)?;
            frame.set_velocities(velocities)?;
            frame.set_forces(forces)?;
            frame.set_step(Some(i64::from(header.step)));
            frame.set_time(Some(Time::from_ps(header.time)?))?;
            frame.set_cell(cell)?;
            self.expected_particles = Some(header.particles);
            self.frame_index += 1;
            self.diagnostic = None;
            return Ok(ReadStatus::Ready);
        }
    }

    fn read_cell(&mut self, header: &Header) -> MolResult<Option<Cell>> {
        let values = self.read_reals(header.box_size, header.precision, "box")?;
        if values.iter().all(|value| *value == 0.0) {
            return Ok(None);
        }
        let vectors = [0, 1, 2].map(|row| [0, 1, 2].map(|column| values[row * 3 + column]));
        Cell::new(vectors, [Periodicity::Periodic; 3])
            .map(Some)
            .map_err(|error| self.invalid(error.to_string()))
    }
}

impl<R: Read> TrajectoryReader for TrrReader<R> {
    fn capabilities(&self) -> Capabilities {
        Format::Trr.capabilities()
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

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        self.diagnostic.as_ref()
    }

    fn warnings(&self) -> Vec<String> {
        if self.skipped_without_positions == 0 {
            return Vec::new();
        }
        vec![format!(
            "skipped {} TRR frame(s) that store velocities or forces without positions",
            self.skipped_without_positions
        )]
    }
}

pub struct TrrWriter<W> {
    writer: W,
    precision: TrrPrecision,
    buffer: Vec<u8>,
    frames: u64,
    particles: usize,
    failed: bool,
}

impl<W: Write> TrrWriter<W> {
    pub fn new(writer: W, precision: TrrPrecision) -> Self {
        Self {
            writer,
            precision,
            buffer: Vec::new(),
            frames: 0,
            particles: 0,
            failed: false,
        }
    }

    fn encode(&mut self, frame: &Frame) -> MolResult<()> {
        frame.validate()?;
        if frame.particle_count() == 0 {
            return Err(MolError::invalid("TRR particle count must be positive"));
        }
        if self.frames > 0 && frame.particle_count() != self.particles {
            return Err(MolError::invalid(
                "TRR particle count changed between frames",
            ));
        }
        let step = frame
            .step()
            .ok_or_else(|| MolError::unsupported("TRR writing requires an explicit step"))?;
        let step = i32::try_from(step)
            .map_err(|_| MolError::invalid("TRR step does not fit in a signed 32-bit integer"))?;
        let time = frame
            .time()
            .ok_or_else(|| MolError::unsupported("TRR writing requires an explicit time"))?;
        let size = |count: usize| {
            count
                .checked_mul(self.precision.bytes())
                .and_then(|bytes| i32::try_from(bytes).ok())
                .ok_or_else(|| MolError::invalid("TRR frame exceeds the format's size limit"))
        };
        let optional = |values: Option<&[f64]>| values.map_or(Ok(0), |values| size(values.len()));
        let header = [TRR_MAGIC, VERSION.len() as i32 + 1, VERSION.len() as i32];
        let sizes = [
            0,
            0,
            if frame.cell().is_some() { size(9)? } else { 0 },
            0,
            0,
            0,
            0,
            size(frame.positions().len())?,
            optional(frame.velocities())?,
            optional(frame.forces())?,
            i32::try_from(frame.particle_count())
                .map_err(|_| MolError::invalid("TRR particle count does not fit in i32"))?,
            step,
            0,
        ];
        self.buffer.clear();
        for value in header {
            self.buffer.extend_from_slice(&value.to_be_bytes());
        }
        self.buffer.extend_from_slice(VERSION);
        for value in sizes {
            self.buffer.extend_from_slice(&value.to_be_bytes());
        }
        self.push_reals(&[time.as_ps(), 0.0], "time")?;
        if let Some(cell) = frame.cell() {
            self.push_reals(cell.vectors.as_flattened(), "box")?;
        }
        self.push_reals(frame.positions(), "position")?;
        self.push_reals(frame.velocities().unwrap_or_default(), "velocity")?;
        self.push_reals(frame.forces().unwrap_or_default(), "force")
    }

    fn push_reals(&mut self, values: &[f64], field: &str) -> MolResult<()> {
        for value in values {
            match self.precision {
                TrrPrecision::Single => {
                    let value = *value as f32;
                    if !value.is_finite() {
                        return Err(MolError::invalid(format!(
                            "TRR {field} does not fit in single precision"
                        )));
                    }
                    self.buffer.extend_from_slice(&value.to_be_bytes());
                }
                TrrPrecision::Double => self.buffer.extend_from_slice(&value.to_be_bytes()),
            }
        }
        Ok(())
    }
}

impl<W: Write> TrajectoryWriter for TrrWriter<W> {
    fn capabilities(&self) -> Capabilities {
        Format::Trr.capabilities()
    }

    fn write_frame(&mut self, frame: &Frame) -> MolResult<()> {
        if self.failed {
            return Err(MolError::io("TRR writer is in a failed state"));
        }
        // Encoding finishes before any byte is written, so a rejected frame
        // leaves the output intact.
        self.encode(frame)?;
        if let Err(error) = self.writer.write_all(&self.buffer) {
            self.failed = true;
            return Err(io_error(error));
        }
        self.frames += 1;
        self.particles = frame.particle_count();
        Ok(())
    }

    fn finish(mut self) -> MolResult<WriteSummary> {
        if self.failed {
            return Err(MolError::io("TRR writer is in a failed state"));
        }
        self.writer.flush().map_err(io_error)?;
        Ok(WriteSummary {
            format: Format::Trr,
            frames: self.frames,
            particles: self.particles,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn full_frame(step: i64) -> Frame {
        let values = |scale: f64| (0..12).map(|index| scale * (index as f64 - 5.5)).collect();
        let mut frame = Frame::new(values(0.25)).unwrap();
        frame.set_velocities(Some(values(0.5))).unwrap();
        frame.set_forces(Some(values(100.0))).unwrap();
        frame.set_step(Some(step));
        frame
            .set_time(Some(Time::from_ps(step as f64 * 0.5).unwrap()))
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

    fn write(frames: &[Frame], precision: TrrPrecision) -> Vec<u8> {
        let mut bytes = Vec::new();
        let mut writer = TrrWriter::new(&mut bytes, precision);
        for frame in frames {
            writer.write_frame(frame).unwrap();
        }
        assert_eq!(writer.finish().unwrap().frames, frames.len() as u64);
        bytes
    }

    #[test]
    fn round_trips_every_field_in_both_precisions() {
        let mut bare = full_frame(4);
        bare.set_velocities(None).unwrap();
        bare.set_forces(None).unwrap();
        bare.set_cell(None).unwrap();
        // Values are binary fractions, so single precision is exact as well.
        let frames = [full_frame(0), bare, full_frame(8)];
        for precision in [TrrPrecision::Single, TrrPrecision::Double] {
            let mut reader = TrrReader::new(Cursor::new(write(&frames, precision)));
            let mut frame = Frame::empty();
            for expected in &frames {
                assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
                assert_eq!(frame, *expected);
            }
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
            assert!(reader.warnings().is_empty());
        }
    }

    #[test]
    fn reads_a_gromacs_trajectory() {
        let bytes = include_bytes!("../../../tests/fixtures/engine.trr");
        let mut reader = TrrReader::new(Cursor::new(bytes));
        let mut frame = Frame::empty();
        for step in [0, 4, 8, 12] {
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
            assert_eq!(frame.step(), Some(step));
            assert!((frame.time().unwrap().as_ps() - step as f64 * 0.001).abs() < 1.0e-9);
            assert_eq!(frame.particle_count(), 8);
            assert!(frame.velocities().is_some());
            // Forces were written every third step.
            assert_eq!(frame.forces().is_some(), step % 3 == 0);
        }
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
        assert_eq!(reader.warnings().len(), 1);
    }

    #[test]
    fn frames_without_positions_are_skipped_and_reported() {
        let mut bytes = write(&[full_frame(0)], TrrPrecision::Single);
        let mut second = write(&[full_frame(1)], TrrPrecision::Single);
        // Clear the position size and remove the position block.
        let size_at = 24 + 7 * 4;
        second[size_at..size_at + 4].fill(0);
        let positions_at = 24 + 13 * 4 + 8 + 36;
        second.drain(positions_at..positions_at + 48);
        bytes.extend(second);
        bytes.extend(write(&[full_frame(2)], TrrPrecision::Single));
        let mut reader = TrrReader::new(Cursor::new(bytes));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame, full_frame(2));
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
        assert_eq!(reader.warnings().len(), 1);
    }

    #[test]
    fn every_truncation_point_is_reported() {
        let one = write(&[full_frame(0)], TrrPrecision::Single);
        let two = write(&[full_frame(0), full_frame(1)], TrrPrecision::Single);
        for length in one.len() + 1..two.len() {
            let mut reader = TrrReader::new(Cursor::new(&two[..length]));
            let mut frame = Frame::empty();
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Truncated);
            assert_eq!(reader.last_diagnostic().unwrap().frame, Some(1));
            assert_eq!(frame.particle_count(), 0);
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
        }
    }

    #[test]
    fn malformed_headers_are_rejected() {
        let good = write(&[full_frame(0)], TrrPrecision::Single);
        // Magic, version, topology size, box size, particle count, position NaN.
        for (offset, value) in [
            (0, 1995_i32),
            (12, 0),
            (24 + 5 * 4, 4),
            (24 + 2 * 4, 40),
            (24 + 10 * 4, i32::MAX),
            (24 + 13 * 4 + 8 + 36, f32::NAN.to_bits() as i32),
        ] {
            let mut bytes = good.clone();
            bytes[offset..offset + 4].copy_from_slice(&value.to_be_bytes());
            let mut frame = Frame::empty();
            assert!(
                TrrReader::new(Cursor::new(bytes))
                    .read_into(&mut frame)
                    .is_err(),
                "offset {offset}"
            );
        }
    }

    #[test]
    fn rejected_frames_leave_the_output_readable() {
        let mut bytes = Vec::new();
        let mut writer = TrrWriter::new(&mut bytes, TrrPrecision::Single);
        writer.write_frame(&full_frame(0)).unwrap();
        let mut no_step = full_frame(1);
        no_step.set_step(None);
        let mut no_time = full_frame(1);
        no_time.set_time(None).unwrap();
        let mut late = full_frame(1);
        late.set_step(Some(i64::from(i32::MAX) + 1));
        let mut huge = full_frame(1);
        huge.set_velocities(Some(vec![1.0e300; 12])).unwrap();
        for frame in [no_step, no_time, late, huge, Frame::empty()] {
            assert!(writer.write_frame(&frame).is_err());
        }
        assert_eq!(writer.finish().unwrap().frames, 1);
        assert_eq!(bytes, write(&[full_frame(0)], TrrPrecision::Single));
    }
}
