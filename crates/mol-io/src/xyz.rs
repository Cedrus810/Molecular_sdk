//! XYZ multi-frame format adapter.

use std::io::{BufRead, Write};

use mol_core::{Diagnostic, DiagnosticCode, Frame, MolError, MolResult};

use crate::{Capabilities, Format, ReadStatus, TrajectoryReader, TrajectoryWriter, WriteSummary};

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum XyzUnit {
    Angstrom,
    Nanometre,
}

impl XyzUnit {
    fn to_nm(self, value: f64) -> f64 {
        match self {
            Self::Angstrom => value / 10.0,
            Self::Nanometre => value,
        }
    }

    fn to_unit(self, value: f64) -> f64 {
        match self {
            Self::Angstrom => value * 10.0,
            Self::Nanometre => value,
        }
    }
}

pub struct XyzReader<R> {
    reader: R,
    unit: XyzUnit,
    line_number: usize,
    line_buffer: String,
    names: Vec<String>,
    positions: Vec<f64>,
    comment: String,
    expected_particles: Option<usize>,
    frame_index: u64,
    terminated: bool,
    diagnostic: Option<Diagnostic>,
}

impl<R: BufRead> XyzReader<R> {
    pub fn new(reader: R, unit: XyzUnit) -> Self {
        Self {
            reader,
            unit,
            line_number: 0,
            line_buffer: String::new(),
            names: Vec::new(),
            positions: Vec::new(),
            comment: String::new(),
            expected_particles: None,
            frame_index: 0,
            terminated: false,
            diagnostic: None,
        }
    }

    pub fn frame_index(&self) -> u64 {
        self.frame_index
    }

    fn read_line(&mut self) -> std::io::Result<Option<String>> {
        self.line_buffer.clear();
        let read = self.reader.read_line(&mut self.line_buffer)?;
        if read == 0 {
            return Ok(None);
        }
        self.line_number += 1;
        while self.line_buffer.ends_with(['\n', '\r']) {
            self.line_buffer.pop();
        }
        Ok(Some(self.line_buffer.clone()))
    }

    fn malformed(&self, message: impl Into<String>, line: usize) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(DiagnosticCode::InvalidData, message)
                .with_text_position(line, 1)
                .with_field("xyz"),
        )
    }

    fn truncate(&mut self, frame: &mut Frame, message: impl Into<String>) -> ReadStatus {
        self.terminated = true;
        self.diagnostic = Some(
            Diagnostic::error(DiagnosticCode::TruncatedFrame, message)
                .with_text_position(self.line_number + 1, 1)
                .with_frame(self.frame_index)
                .with_field("xyz"),
        );
        *frame = Frame::empty();
        ReadStatus::Truncated
    }
}

impl<R: BufRead> TrajectoryReader for XyzReader<R> {
    fn capabilities(&self) -> Capabilities {
        Format::Xyz.capabilities()
    }

    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        let result = self.read_frame(frame);
        if result.is_err() {
            *frame = Frame::empty();
        }
        result
    }

    fn particle_names(&self) -> Option<&[String]> {
        Some(&self.names)
    }

    fn frame_comment(&self) -> Option<&str> {
        Some(&self.comment)
    }

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        self.diagnostic.as_ref()
    }
}

impl<R: BufRead> XyzReader<R> {
    fn read_frame(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.terminated {
            return Ok(ReadStatus::End);
        }
        let Some(count_line) = self.read_line().map_err(crate::trajectory::io_error)? else {
            return Ok(ReadStatus::End);
        };
        let count = count_line
            .trim()
            .parse::<usize>()
            .map_err(|_| self.malformed("invalid XYZ particle count", self.line_number))?;
        if let Some(expected) = self.expected_particles {
            if count != expected {
                *frame = Frame::empty();
                return Err(self.malformed(
                    format!("particle count changed from {expected} to {count} between frames"),
                    self.line_number,
                ));
            }
        }

        let Some(comment) = self.read_line().map_err(crate::trajectory::io_error)? else {
            return Ok(self.truncate(frame, "XYZ frame has no comment line"));
        };
        self.positions.clear();
        self.names.clear();
        let expected_values = count.saturating_mul(3);
        if self.positions.capacity() < expected_values {
            self.positions.reserve(expected_values.min(12_288));
        }
        if self.names.capacity() < count {
            self.names.reserve(count.min(4096));
        }
        for atom_index in 0..count {
            let Some(atom_line) = self.read_line().map_err(crate::trajectory::io_error)? else {
                return Ok(self.truncate(
                    frame,
                    format!("XYZ frame ended after {atom_index} of {count} atom records"),
                ));
            };
            let fields: Vec<&str> = atom_line.split_whitespace().collect();
            if fields.len() != 4 {
                *frame = Frame::empty();
                return Err(self.malformed(
                    "XYZ atom records must contain a name and three coordinates",
                    self.line_number,
                ));
            }
            let mut coordinates = [0.0_f64; 3];
            for (axis, field) in fields[1..].iter().enumerate() {
                coordinates[axis] = field.parse::<f64>().map_err(|_| {
                    self.malformed(
                        format!("invalid coordinate on axis {axis}: {field}"),
                        self.line_number,
                    )
                })?;
                if !coordinates[axis].is_finite() {
                    *frame = Frame::empty();
                    return Err(self.malformed(
                        format!("coordinate on axis {axis} is not finite"),
                        self.line_number,
                    ));
                }
                coordinates[axis] = self.unit.to_nm(coordinates[axis]);
            }
            self.names.push(fields[0].to_owned());
            self.positions.extend_from_slice(&coordinates);
        }

        frame.clear_optional_fields();
        frame.set_positions_from_slice(&self.positions)?;
        self.comment = comment;
        self.expected_particles = Some(count);
        self.frame_index += 1;
        self.diagnostic = None;
        Ok(ReadStatus::Ready)
    }
}

pub struct XyzWriter<W> {
    writer: W,
    unit: XyzUnit,
    frames: u64,
    particles: usize,
    failed: bool,
}

impl<W: Write> XyzWriter<W> {
    pub fn new(writer: W, unit: XyzUnit) -> Self {
        Self {
            writer,
            unit,
            frames: 0,
            particles: 0,
            failed: false,
        }
    }
}

impl<W: Write> TrajectoryWriter for XyzWriter<W> {
    fn capabilities(&self) -> Capabilities {
        Format::Xyz.capabilities()
    }

    fn write_frame(&mut self, _frame: &Frame) -> MolResult<()> {
        Err(MolError::unsupported(
            "XYZ writing requires particle names; use write_frame_with_metadata",
        ))
    }

    fn write_frame_with_metadata(
        &mut self,
        frame: &Frame,
        names: Option<&[String]>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        if self.failed {
            return Err(MolError::io("XYZ writer is in a failed state"));
        }
        frame.validate()?;
        let names =
            names.ok_or_else(|| MolError::unsupported("XYZ writing requires particle names"))?;
        if names.len() != frame.particle_count() {
            return Err(MolError::invalid(format!(
                "particle name count {} does not match frame particle count {}",
                names.len(),
                frame.particle_count()
            )));
        }
        let result = (|| -> std::io::Result<()> {
            writeln!(self.writer, "{}", frame.particle_count())?;
            writeln!(self.writer, "{}", comment.unwrap_or("Molecular SDK"))?;
            for (atom_index, (name, coordinates)) in names
                .iter()
                .zip(frame.positions().as_chunks::<3>().0)
                .enumerate()
            {
                if name.is_empty() || name.chars().any(char::is_whitespace) {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidInput,
                        format!("invalid particle name at index {atom_index}"),
                    ));
                }
                writeln!(
                    self.writer,
                    "{} {:.10} {:.10} {:.10}",
                    name,
                    self.unit.to_unit(coordinates[0]),
                    self.unit.to_unit(coordinates[1]),
                    self.unit.to_unit(coordinates[2])
                )?;
            }
            Ok(())
        })();
        if let Err(error) = result {
            self.failed = true;
            return Err(MolError::io(error.to_string()));
        }
        self.frames += 1;
        self.particles = frame.particle_count();
        Ok(())
    }

    fn finish(mut self) -> MolResult<WriteSummary> {
        if self.failed {
            return Err(MolError::io("XYZ writer is in a failed state"));
        }
        self.writer.flush().map_err(|error| {
            self.failed = true;
            MolError::io(error.to_string())
        })?;
        Ok(WriteSummary {
            format: Format::Xyz,
            frames: self.frames,
            particles: self.particles,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::io::{self, Cursor, Read};

    use super::*;

    struct OneByteReader<R>(R);

    impl<R: Read> Read for OneByteReader<R> {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            if buffer.is_empty() {
                return Ok(0);
            }
            self.0.read(&mut buffer[..1])
        }
    }

    struct FailingReader;

    impl Read for FailingReader {
        fn read(&mut self, _buffer: &mut [u8]) -> io::Result<usize> {
            Err(io::Error::other("read failed"))
        }
    }

    struct GeneratedXyz {
        frame: u64,
        frames: u64,
        offset: usize,
    }

    impl GeneratedXyz {
        const FRAME: &'static [u8] = b"1\nframe\nC 0 0 0\n";

        fn new(frames: u64) -> Self {
            Self {
                frame: 0,
                frames,
                offset: 0,
            }
        }
    }

    impl Read for GeneratedXyz {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            if self.frame == self.frames || buffer.is_empty() {
                return Ok(0);
            }
            let remaining = Self::FRAME.len() - self.offset;
            let count = buffer.len().min(remaining);
            buffer[..count].copy_from_slice(&Self::FRAME[self.offset..self.offset + count]);
            self.offset += count;
            if self.offset == Self::FRAME.len() {
                self.offset = 0;
                self.frame += 1;
            }
            Ok(count)
        }
    }

    struct FailOnSecondFrame {
        bytes: Vec<u8>,
    }

    impl Write for FailOnSecondFrame {
        fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
            self.bytes.extend_from_slice(buffer);
            if self.bytes.windows(3).any(|window| window == b"\n1\n") {
                Err(io::Error::other("write failed"))
            } else {
                Ok(buffer.len())
            }
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn reads_multiple_frames_with_short_reads_and_preserves_metadata() {
        let input = b"2\nfirst frame\nC 0 0 0\nO 1 0 0\n2\nsecond frame\nC 0 0 0\nO 1.2 0 0\n";
        let reader = OneByteReader(Cursor::new(input));
        let mut xyz = XyzReader::new(
            std::io::BufReader::with_capacity(1, reader),
            XyzUnit::Angstrom,
        );
        let mut frame = Frame::empty();
        assert_eq!(xyz.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.particle_count(), 2);
        assert_eq!(frame.positions()[3], 0.1);
        assert_eq!(xyz.particle_names().unwrap(), ["C", "O"]);
        assert_eq!(xyz.frame_comment(), Some("first frame"));
        assert_eq!(xyz.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert!((frame.positions()[3] - 0.12).abs() < 1e-12);
        assert_eq!(xyz.frame_comment(), Some("second frame"));
        assert_eq!(xyz.read_into(&mut frame).unwrap(), ReadStatus::End);
    }

    #[test]
    fn reports_truncation_and_clears_failed_buffer() {
        let mut xyz = XyzReader::new(Cursor::new(b"2\ncomment\nC 0 0 0\n"), XyzUnit::Nanometre);
        let mut frame = Frame::with_particle_count(1).unwrap();
        assert_eq!(xyz.read_into(&mut frame).unwrap(), ReadStatus::Truncated);
        assert_eq!(frame.particle_count(), 0);
        assert_eq!(
            xyz.last_diagnostic().unwrap().code,
            DiagnosticCode::TruncatedFrame
        );
        assert_eq!(xyz.read_into(&mut frame).unwrap(), ReadStatus::End);
    }

    #[test]
    fn empty_stream_ends_and_io_failure_clears_buffer() {
        let mut empty = XyzReader::new(Cursor::new(b""), XyzUnit::Nanometre);
        let mut frame = Frame::with_particle_count(1).unwrap();
        assert_eq!(empty.read_into(&mut frame).unwrap(), ReadStatus::End);

        let mut failing =
            XyzReader::new(std::io::BufReader::new(FailingReader), XyzUnit::Nanometre);
        assert!(failing.read_into(&mut frame).is_err());
        assert_eq!(frame.particle_count(), 0);
    }

    #[test]
    fn absurd_particle_count_does_not_trigger_a_large_upfront_allocation() {
        let mut reader = XyzReader::new(
            Cursor::new(format!("{}\nshort\n", usize::MAX)),
            XyzUnit::Nanometre,
        );
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Truncated);
    }

    #[test]
    fn diagnostics_serialize_with_stable_codes_and_locations() {
        let diagnostic = Diagnostic::error(DiagnosticCode::TruncatedFrame, "short frame")
            .with_text_position(7, 1)
            .with_frame(2)
            .with_dataset_path("particles/value/position");
        let json = serde_json::to_string(&MolError::diagnostic(diagnostic)).unwrap();
        assert!(json.contains("truncated_frame"));
        assert!(json.contains("\"line\":7"));
        assert!(json.contains("particles/value/position"));
    }

    #[test]
    fn rejects_particle_count_changes_and_resets_optional_fields() {
        let input = b"1\nfirst\nC 0 0 0\n2\nsecond\nC 0 0 0\nO 1 0 0\n";
        let mut xyz = XyzReader::new(Cursor::new(input), XyzUnit::Nanometre);
        let mut frame = Frame::with_particle_count(1).unwrap();
        frame.set_velocities(Some(vec![1.0; 3])).unwrap();
        frame.set_step(Some(9));
        assert_eq!(xyz.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert!(frame.velocities().is_none());
        assert!(frame.step().is_none());
        assert!(xyz.read_into(&mut frame).is_err());
    }

    #[test]
    fn round_trips_names_comments_and_coordinates() {
        let mut output = Vec::new();
        let summary = {
            let mut writer = XyzWriter::new(&mut output, XyzUnit::Angstrom);
            let frame = Frame::new(vec![0.0, 0.0, 0.0, 0.1, 0.0, 0.0]).unwrap();
            writer
                .write_frame_with_metadata(
                    &frame,
                    Some(&["C".to_owned(), "O".to_owned()]),
                    Some("round trip"),
                )
                .unwrap();
            writer.finish().unwrap()
        };
        assert_eq!(summary.frames, 1);
        let mut reader = XyzReader::new(Cursor::new(output), XyzUnit::Angstrom);
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(reader.frame_comment(), Some("round trip"));
        assert_eq!(reader.particle_names().unwrap(), ["C", "O"]);
        assert!((frame.positions()[3] - 0.1).abs() < 1e-12);
    }

    struct FailingFlush;

    impl Write for FailingFlush {
        fn write(&mut self, _buffer: &[u8]) -> io::Result<usize> {
            Ok(_buffer.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Err(io::Error::other("flush failed"))
        }
    }

    #[test]
    fn distinguishes_final_flush_failure() {
        let mut writer = XyzWriter::new(FailingFlush, XyzUnit::Nanometre);
        let frame = Frame::new(vec![0.0; 3]).unwrap();
        writer
            .write_frame_with_metadata(&frame, Some(&["C".to_owned()]), None)
            .unwrap();
        assert!(writer.finish().is_err());
    }

    #[test]
    fn reports_failure_on_later_frame_and_poisons_writer() {
        let mut writer =
            XyzWriter::new(FailOnSecondFrame { bytes: Vec::new() }, XyzUnit::Nanometre);
        let frame = Frame::new(vec![0.0; 3]).unwrap();
        writer
            .write_frame_with_metadata(&frame, Some(&["C".to_owned()]), None)
            .unwrap();
        assert!(writer
            .write_frame_with_metadata(&frame, Some(&["C".to_owned()]), None)
            .is_err());
        assert!(writer
            .write_frame_with_metadata(&frame, Some(&["C".to_owned()]), None)
            .is_err());
        assert!(writer.finish().is_err());
    }

    #[test]
    fn long_generated_stream_keeps_a_constant_frame_buffer() {
        let mut reader = XyzReader::new(
            std::io::BufReader::with_capacity(64, GeneratedXyz::new(100_000)),
            XyzUnit::Nanometre,
        );
        let mut frame = Frame::empty();
        let mut frames = 0_u64;
        let mut first_coordinate_pointer = None;
        while reader.read_into(&mut frame).unwrap() == ReadStatus::Ready {
            frames += 1;
            let pointer = frame.positions().as_ptr();
            if let Some(first) = first_coordinate_pointer {
                assert_eq!(pointer, first);
            } else {
                first_coordinate_pointer = Some(pointer);
            }
        }
        assert_eq!(frames, 100_000);
        assert!(first_coordinate_pointer.is_some());
    }
}
