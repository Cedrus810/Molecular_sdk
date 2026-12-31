//! Fixed-column GRO structure and trajectory adapter.

use std::io::{BufRead, Write};

use mol_core::{Cell, Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Periodicity};

use crate::{
    Capabilities, Format, ParticleMetadata, ReadStatus, StructureMetadata, TrajectoryReader,
    TrajectoryWriter, WriteSummary,
};

pub struct GroReader<R> {
    reader: R,
    line: String,
    line_number: usize,
    frame_index: u64,
    names: Vec<String>,
    comment: String,
    metadata: Option<StructureMetadata>,
    terminated: bool,
    diagnostic: Option<Diagnostic>,
}

impl<R: BufRead> GroReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            line: String::new(),
            line_number: 0,
            frame_index: 0,
            names: Vec::new(),
            comment: String::new(),
            metadata: None,
            terminated: false,
            diagnostic: None,
        }
    }

    pub fn frame_index(&self) -> u64 {
        self.frame_index
    }

    fn read_line(&mut self) -> std::io::Result<Option<String>> {
        self.line.clear();
        if self.reader.read_line(&mut self.line)? == 0 {
            return Ok(None);
        }
        self.line_number += 1;
        while self.line.ends_with(['\n', '\r']) {
            self.line.pop();
        }
        Ok(Some(self.line.clone()))
    }

    fn malformed(&self, message: impl Into<String>, line: usize) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(DiagnosticCode::InvalidData, message)
                .with_text_position(line, 1)
                .with_frame(self.frame_index)
                .with_field("gro"),
        )
    }

    fn field<'a>(
        &self,
        line: &'a str,
        start: usize,
        end: usize,
        number: usize,
    ) -> MolResult<&'a str> {
        line.get(start..end)
            .map(str::trim)
            .ok_or_else(|| self.malformed("GRO record is shorter than its fixed columns", number))
    }

    fn parse_number(&self, value: &str, line: usize, field: &str) -> MolResult<f64> {
        let parsed = value
            .parse::<f64>()
            .map_err(|_| self.malformed(format!("invalid GRO {field}: {value}"), line))?;
        if !parsed.is_finite() {
            return Err(self.malformed(format!("GRO {field} is not finite"), line));
        }
        Ok(parsed)
    }

    fn truncate(&mut self, frame: &mut Frame, message: impl Into<String>) -> ReadStatus {
        self.terminated = true;
        self.diagnostic = Some(
            Diagnostic::error(DiagnosticCode::TruncatedFrame, message)
                .with_text_position(self.line_number + 1, 1)
                .with_frame(self.frame_index)
                .with_field("gro"),
        );
        *frame = Frame::empty();
        ReadStatus::Truncated
    }
}

impl<R: BufRead> TrajectoryReader for GroReader<R> {
    fn capabilities(&self) -> Capabilities {
        Format::Gro.capabilities()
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

    fn structure_metadata(&self) -> Option<&StructureMetadata> {
        self.metadata.as_ref()
    }

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        self.diagnostic.as_ref()
    }
}

impl<R: BufRead> GroReader<R> {
    fn read_frame(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.terminated {
            return Ok(ReadStatus::End);
        }
        let Some(comment) = self.read_line().map_err(crate::trajectory::io_error)? else {
            return Ok(ReadStatus::End);
        };
        let title_line = self.line_number;
        self.comment = comment.to_owned();
        let Some(count_line) = self.read_line().map_err(crate::trajectory::io_error)? else {
            return Ok(self.truncate(frame, "GRO frame has no particle count"));
        };
        let count = count_line
            .trim()
            .parse::<usize>()
            .map_err(|_| self.malformed("invalid GRO particle count", self.line_number))?;
        let mut positions = Vec::new();
        let mut velocities = Vec::new();
        let mut has_velocities = false;
        let mut metadata = StructureMetadata::default();
        self.names.clear();
        for index in 0..count {
            let Some(record) = self.read_line().map_err(crate::trajectory::io_error)? else {
                return Ok(self.truncate(
                    frame,
                    format!("GRO frame ended after {index} of {count} atom records"),
                ));
            };
            let number = self.line_number;
            if !record.is_ascii() {
                return Err(self.malformed("GRO fixed-column records must be ASCII", number));
            }
            let residue_name = self.field(&record, 5, 10, number)?.to_owned();
            let residue_number = self
                .field(&record, 0, 5, number)?
                .parse::<i32>()
                .map_err(|_| self.malformed("invalid GRO residue number", number))?;
            let name = self.field(&record, 10, 15, number)?.to_owned();
            let source_number = record
                .get(15..20)
                .ok_or_else(|| self.malformed("GRO atom serial is missing", number))?
                .trim()
                .parse::<i32>()
                .map_err(|_| self.malformed("invalid GRO atom serial", number))?;
            for start in [20, 28, 36] {
                // The last coordinate may be written without padding to column 44.
                let end = (start + 8).min(record.len().max(start));
                positions.push(self.parse_number(
                    self.field(&record, start, end, number)?,
                    number,
                    "coordinate",
                )?);
            }
            if record.get(44..).is_some_and(|rest| !rest.trim().is_empty()) {
                if record.len() < 68 {
                    return Err(self.malformed("GRO velocity columns are incomplete", number));
                }
                has_velocities = true;
                for start in [44, 52, 60] {
                    velocities.push(self.parse_number(
                        self.field(&record, start, start + 8, number)?,
                        number,
                        "velocity",
                    )?);
                }
            }
            self.names.push(name.clone());
            metadata.particles.push(ParticleMetadata {
                element: infer_element(&name),
                name,
                residue_name: Some(residue_name),
                residue_number: Some(residue_number),
                insertion_code: None,
                chain_id: None,
                source_number: Some(source_number.rem_euclid(100_000) as u32),
                formal_charge: None,
                canonical: None,
            });
        }
        let Some(box_line) = self.read_line().map_err(crate::trajectory::io_error)? else {
            return Ok(self.truncate(frame, "GRO frame has no box record"));
        };
        let cell = parse_box(self, &box_line, self.line_number)?;
        frame.clear_optional_fields();
        frame.set_positions(positions)?;
        frame.set_velocities(has_velocities.then_some(velocities))?;
        frame.set_cell(cell)?;
        if self
            .metadata
            .as_ref()
            .is_some_and(|previous| previous != &metadata)
        {
            return Err(self.malformed("GRO particle metadata changed between frames", title_line));
        }
        self.metadata = Some(metadata);
        self.frame_index += 1;
        self.diagnostic = None;
        Ok(ReadStatus::Ready)
    }
}

/// Wraps a residue number into the five columns GRO provides.
fn wrap_residue_number(number: i32) -> i32 {
    if number < -9_999 {
        number.rem_euclid(100_000)
    } else {
        number % 100_000
    }
}

pub struct GroWriter<W> {
    writer: W,
    frames: u64,
    particles: usize,
    failed: bool,
}

impl<W: Write> GroWriter<W> {
    pub fn new(writer: W) -> Self {
        Self {
            writer,
            frames: 0,
            particles: 0,
            failed: false,
        }
    }

    fn write_validated(
        &mut self,
        frame: &Frame,
        metadata: &StructureMetadata,
        comment: Option<&str>,
    ) -> MolResult<()> {
        if self.failed {
            return Err(MolError::io("GRO writer is in a failed state"));
        }
        frame.validate()?;
        if self.frames > 0 && frame.particle_count() != self.particles {
            return Err(MolError::invalid(
                "GRO particle count changed between frames",
            ));
        }
        if metadata.particles.len() != frame.particle_count() {
            return Err(MolError::invalid(
                "GRO metadata particle count does not match frame",
            ));
        }
        let result = (|| -> std::io::Result<()> {
            writeln!(self.writer, "{}", comment.unwrap_or("Molecular SDK"))?;
            writeln!(self.writer, "{}", frame.particle_count())?;
            for (index, (particle, xyz)) in metadata
                .particles
                .iter()
                .zip(frame.positions().as_chunks::<3>().0)
                .enumerate()
            {
                validate_particle(particle, index)?;
                let residue = particle.residue_name.as_deref().unwrap_or("MOL");
                let residue_number = particle.residue_number.unwrap_or(index as i32 + 1);
                let serial = particle.source_number.unwrap_or(index as u32 + 1);
                write!(
                    self.writer,
                    "{:>5}{:<5}{:>5}{:>5}",
                    wrap_residue_number(residue_number),
                    residue,
                    particle.name,
                    (serial % 100_000) as i32
                )?;
                for coordinate in xyz {
                    write!(self.writer, "{}", fixed(*coordinate, 8, 3)?)?;
                }
                if let Some(velocity) = frame.velocities() {
                    for value in &velocity[index * 3..index * 3 + 3] {
                        write!(self.writer, "{}", fixed(*value, 8, 4)?)?;
                    }
                }
                writeln!(self.writer)?;
            }
            // Three zeros stand for no box, as in GROMACS.
            let numbers = match frame.cell().map(|cell| cell.vectors) {
                Some([a, b, c]) => &[a[0], b[1], c[2], a[1], a[2], b[0], b[2], c[0], c[1]][..],
                None => &[0.0; 3],
            };
            for value in numbers {
                write!(self.writer, "{}", fixed(*value, 8, 3)?)?;
            }
            writeln!(self.writer)
        })();
        if let Err(error) = result {
            self.failed = true;
            return Err(MolError::io(error.to_string()));
        }
        self.frames += 1;
        self.particles = frame.particle_count();
        Ok(())
    }
}

fn validate_particle(particle: &ParticleMetadata, index: usize) -> std::io::Result<()> {
    for (field, value, width) in [
        ("atom name", particle.name.as_str(), 5),
        (
            "residue name",
            particle.residue_name.as_deref().unwrap_or("MOL"),
            5,
        ),
    ] {
        if value.is_empty()
            || value.len() > width
            || !value.is_ascii()
            || value.chars().any(char::is_whitespace)
        {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("invalid GRO {field} at particle {index}"),
            ));
        }
    }
    Ok(())
}

fn fixed(value: f64, width: usize, precision: usize) -> std::io::Result<String> {
    let rendered = format!("{value:.precision$}");
    if rendered.len() > width || !value.is_finite() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("value {value} does not fit a GRO {width}-column field"),
        ));
    }
    Ok(format!("{rendered:>width$}"))
}

impl<W: Write> TrajectoryWriter for GroWriter<W> {
    fn capabilities(&self) -> Capabilities {
        Format::Gro.capabilities()
    }

    fn write_frame(&mut self, _frame: &Frame) -> MolResult<()> {
        Err(MolError::unsupported(
            "GRO writing requires particle names; use write_frame_with_metadata",
        ))
    }

    fn write_frame_with_metadata(
        &mut self,
        frame: &Frame,
        names: Option<&[String]>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        let names =
            names.ok_or_else(|| MolError::unsupported("GRO writing requires particle names"))?;
        let metadata = StructureMetadata {
            particles: names
                .iter()
                .enumerate()
                .map(|(index, name)| ParticleMetadata {
                    source_number: Some(index as u32 + 1),
                    residue_number: Some(index as i32 + 1),
                    canonical: None,
                    ..ParticleMetadata::new(name.clone())
                })
                .collect(),
            bonds: Vec::new(),
        };
        self.write_validated(frame, &metadata, comment)
    }

    fn write_frame_with_structure_metadata(
        &mut self,
        frame: &Frame,
        metadata: Option<&StructureMetadata>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        match metadata {
            Some(metadata) => self.write_validated(frame, metadata, comment),
            None => self.write_frame_with_metadata(frame, None, comment),
        }
    }

    fn finish(mut self) -> MolResult<WriteSummary> {
        if self.failed {
            return Err(MolError::io("GRO writer is in a failed state"));
        }
        self.writer
            .flush()
            .map_err(|error| MolError::io(error.to_string()))?;
        Ok(WriteSummary {
            format: Format::Gro,
            frames: self.frames,
            particles: self.particles,
        })
    }
}

fn infer_element(name: &str) -> Option<String> {
    name.chars()
        .find(|character| character.is_alphabetic())
        .map(|value| value.to_ascii_uppercase().to_string())
}

/// Reads the box record. Zeros mean that there is no box.
fn parse_box<R: BufRead>(
    reader: &GroReader<R>,
    line: &str,
    number: usize,
) -> MolResult<Option<Cell>> {
    let values = line.split_whitespace().collect::<Vec<_>>();
    if !matches!(values.len(), 3 | 9) {
        return Err(reader.malformed("GRO box must contain three or nine values", number));
    }
    let mut numbers = [0.0_f64; 9];
    for (index, value) in values.iter().enumerate() {
        numbers[index] = reader.parse_number(value, number, "box component")?;
    }
    if numbers == [0.0; 9] {
        return Ok(None);
    }
    let vectors = if values.len() == 3 {
        [
            [numbers[0], 0.0, 0.0],
            [0.0, numbers[1], 0.0],
            [0.0, 0.0, numbers[2]],
        ]
    } else {
        [
            [numbers[0], numbers[3], numbers[4]],
            [numbers[6], numbers[1], numbers[7]],
            [numbers[8], numbers[5], numbers[2]],
        ]
    };
    Cell::new(vectors, [Periodicity::Periodic; 3])
        .map(Some)
        .map_err(|error| reader.malformed(error.to_string(), number))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    const FIXTURE: &str = concat!(
        "GRO fixture\n",
        "2\n",
        "    1MOL      C    1   0.100   0.200   0.300  1.0000  2.0000  3.0000\n",
        "    2MOL      O    2  -0.400   0.500   0.600 -1.0000 -2.0000 -3.0000\n",
        "  1.000  2.000  3.000  0.100  0.200  0.300  0.400  0.500  0.600\n",
    );

    #[test]
    fn zeros_stand_for_no_box() {
        let text = FIXTURE.replace(
            "  1.000  2.000  3.000  0.100  0.200  0.300  0.400  0.500  0.600\n",
            "   0.00000   0.00000   0.00000\n",
        );
        let mut reader = GroReader::new(Cursor::new(text.into_bytes()));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert!(frame.cell().is_none());
        let mut output = Vec::new();
        let mut writer = GroWriter::new(&mut output);
        writer
            .write_frame_with_structure_metadata(&frame, reader.structure_metadata(), None)
            .unwrap();
        writer.finish().unwrap();
        let text = String::from_utf8(output).unwrap();
        assert!(text.ends_with("\n   0.000   0.000   0.000\n"), "{text}");
    }

    #[test]
    fn reads_velocities_triclinic_box_and_particle_metadata() {
        let mut reader = GroReader::new(Cursor::new(FIXTURE));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(reader.frame_comment(), Some("GRO fixture"));
        assert_eq!(frame.positions(), &[0.1, 0.2, 0.3, -0.4, 0.5, 0.6]);
        assert_eq!(
            frame.velocities().unwrap(),
            &[1.0, 2.0, 3.0, -1.0, -2.0, -3.0]
        );
        let cell = frame.cell().unwrap();
        assert_eq!(cell.vectors[0], [1.0, 0.1, 0.2]);
        assert_eq!(cell.vectors[1], [0.4, 2.0, 0.5]);
        assert_eq!(cell.vectors[2], [0.6, 0.3, 3.0]);
        let metadata = reader.structure_metadata().unwrap();
        assert_eq!(metadata.particles[0].name, "C");
        assert_eq!(metadata.particles[0].residue_number, Some(1));
        assert_eq!(metadata.particles[1].source_number, Some(2));
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    }

    #[test]
    fn round_trips_structured_metadata_and_checks_column_overflow() {
        let mut reader = GroReader::new(Cursor::new(FIXTURE));
        let mut frame = Frame::empty();
        reader.read_into(&mut frame).unwrap();
        let metadata = reader.structure_metadata().unwrap();
        let mut output = Vec::new();
        let mut writer = GroWriter::new(&mut output);
        writer
            .write_frame_with_structure_metadata(&frame, Some(metadata), Some("round trip"))
            .unwrap();
        writer.finish().unwrap();
        let mut reader = GroReader::new(Cursor::new(output));
        let mut decoded = Frame::empty();
        assert_eq!(reader.read_into(&mut decoded).unwrap(), ReadStatus::Ready);
        for (actual, expected) in decoded.positions().iter().zip(frame.positions()) {
            assert!(
                (actual - expected).abs() <= 0.00005 + 1.0e-12,
                "actual={actual} expected={expected}"
            );
        }
        assert_eq!(reader.structure_metadata(), Some(metadata));

        let mut writer = GroWriter::new(Vec::new());
        let oversized = Frame::new(vec![10_000.0, 0.0, 0.0]).unwrap();
        let metadata = StructureMetadata {
            particles: vec![ParticleMetadata::new("C")],
            bonds: Vec::new(),
        };
        assert!(writer
            .write_frame_with_structure_metadata(&oversized, Some(&metadata), None)
            .is_err());
    }

    #[test]
    fn writes_velocities_in_nm_per_ps_and_reads_unpadded_coordinates() {
        let mut reader = GroReader::new(Cursor::new(FIXTURE));
        let mut frame = Frame::empty();
        reader.read_into(&mut frame).unwrap();
        let mut output = Vec::new();
        let mut writer = GroWriter::new(&mut output);
        writer
            .write_frame_with_structure_metadata(&frame, reader.structure_metadata(), None)
            .unwrap();
        writer.finish().unwrap();
        let output = String::from_utf8(output).unwrap();
        assert!(output.contains("  1.0000  2.0000  3.0000\n"), "{output}");

        let unpadded = "s\n1\n    1MOL      C    1   0.100   0.200   0.30\n 1.0 1.0 1.0\n";
        let mut reader = GroReader::new(Cursor::new(unpadded));
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.positions(), &[0.1, 0.2, 0.3]);
        assert!(frame.velocities().is_none());
    }

    #[test]
    fn reports_truncated_records_and_invalid_velocity_columns() {
        let mut reader = GroReader::new(Cursor::new(
            "short\n2\n    1MOL      C    1   0.000   0.000   0.000\n",
        ));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Truncated);
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);

        let malformed =
            "bad\n1\n    1MOL      C    1   0.000   0.000   0.000  1.0\n  1.000  1.000  1.000\n";
        let mut reader = GroReader::new(Cursor::new(malformed));
        assert!(reader.read_into(&mut frame).is_err());
    }
}
