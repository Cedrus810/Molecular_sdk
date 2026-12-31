//! mmCIF coordinate writer for the declared `_atom_site` subset.

use std::io::Write;

use mol_core::{Cell, Frame, MolError, MolResult};

use crate::{
    CanonicalParticleIds, Capabilities, Format, MetadataBond, ParticleMetadata, StructureMetadata,
    TrajectoryWriter, WriteSummary,
};

pub struct MmcifWriter<W> {
    writer: W,
    frames: u64,
    particles: usize,
    metadata: Option<StructureMetadata>,
    cell: Option<Cell>,
    started: bool,
    failed: bool,
}

impl<W: Write> MmcifWriter<W> {
    pub fn new(writer: W) -> Self {
        Self {
            writer,
            frames: 0,
            particles: 0,
            metadata: None,
            cell: None,
            started: false,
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
            return Err(MolError::io("mmCIF writer is in a failed state"));
        }
        frame.validate()?;
        if frame.velocities().is_some() || frame.forces().is_some() {
            return Err(MolError::unsupported(
                "mmCIF cannot represent velocities or forces",
            ));
        }
        if metadata.particles.len() != frame.particle_count() {
            return Err(MolError::invalid(
                "mmCIF metadata particle count does not match frame",
            ));
        }
        if self.frames > 0 {
            if frame.particle_count() != self.particles {
                return Err(MolError::invalid(
                    "mmCIF particle count changed between models",
                ));
            }
            if self
                .metadata
                .as_ref()
                .is_some_and(|previous| previous != metadata)
            {
                return Err(MolError::invalid(
                    "mmCIF particle metadata changed between models",
                ));
            }
            if self.cell != frame.cell().copied() {
                return Err(MolError::invalid(
                    "mmCIF cell changed between models; cell is file-level metadata",
                ));
            }
        }
        for bond in &metadata.bonds {
            if bond.first >= frame.particle_count() || bond.second >= frame.particle_count() {
                return Err(MolError::invalid(
                    "mmCIF struct_conn atom index is out of bounds",
                ));
            }
            if bond.first == bond.second {
                return Err(MolError::invalid(
                    "mmCIF struct_conn connects an atom to itself",
                ));
            }
        }
        for particle in &metadata.particles {
            validate_particle(particle)?;
        }

        let result = (|| -> std::io::Result<()> {
            if !self.started {
                writeln!(self.writer, "data_molecular_sdk")?;
                if let Some(comment) = comment {
                    write!(self.writer, "_struct.title ")?;
                    write_value(&mut self.writer, comment)?;
                    writeln!(self.writer)?;
                }
                if let Some(cell) = frame.cell() {
                    write_cell(&mut self.writer, cell)?;
                }
                write_atom_header(&mut self.writer)?;
                self.started = true;
            }
            for (index, (particle, xyz)) in metadata
                .particles
                .iter()
                .zip(frame.positions().as_chunks::<3>().0)
                .enumerate()
            {
                write_atom(&mut self.writer, particle, index, xyz, self.frames + 1)?;
            }
            Ok(())
        })();
        if let Err(error) = result {
            self.failed = true;
            return Err(MolError::io(error.to_string()));
        }
        self.frames += 1;
        self.particles = frame.particle_count();
        self.metadata = Some(metadata.clone());
        self.cell = frame.cell().copied();
        Ok(())
    }
}

impl<W: Write> TrajectoryWriter for MmcifWriter<W> {
    fn capabilities(&self) -> Capabilities {
        Format::Mmcif.capabilities()
    }

    fn write_frame(&mut self, _frame: &Frame) -> MolResult<()> {
        Err(MolError::unsupported(
            "mmCIF writing requires particle names; use write_frame_with_metadata",
        ))
    }

    fn write_frame_with_metadata(
        &mut self,
        frame: &Frame,
        names: Option<&[String]>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        let names =
            names.ok_or_else(|| MolError::unsupported("mmCIF writing requires particle names"))?;
        if names.len() != frame.particle_count() {
            return Err(MolError::invalid(
                "mmCIF particle name count does not match frame",
            ));
        }
        let metadata = StructureMetadata {
            particles: names
                .iter()
                .enumerate()
                .map(|(index, name)| ParticleMetadata {
                    source_number: Some(index as u32 + 1),
                    residue_number: Some(index as i32 + 1),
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
            return Err(MolError::io("mmCIF writer is in a failed state"));
        }
        let result = (|| -> std::io::Result<()> {
            if !self.started {
                writeln!(self.writer, "data_molecular_sdk")?;
                self.started = true;
            }
            if let Some(metadata) = &self.metadata {
                if !metadata.bonds.is_empty() {
                    write_connection_header(&mut self.writer)?;
                    for (index, bond) in metadata.bonds.iter().enumerate() {
                        write_connection(&mut self.writer, index + 1, bond, metadata)?;
                    }
                }
            }
            self.writer.flush()?;
            Ok(())
        })();
        if let Err(error) = result {
            return Err(MolError::io(error.to_string()));
        }
        Ok(WriteSummary {
            format: Format::Mmcif,
            frames: self.frames,
            particles: self.particles,
        })
    }
}

fn validate_particle(particle: &ParticleMetadata) -> MolResult<()> {
    if particle.name.is_empty() || particle.name.chars().any(char::is_control) {
        return Err(MolError::invalid("invalid mmCIF atom name"));
    }
    if particle
        .element
        .as_deref()
        .is_some_and(|value| value.is_empty() || value.chars().any(char::is_control))
    {
        return Err(MolError::invalid("invalid mmCIF element"));
    }
    if particle
        .residue_name
        .as_deref()
        .is_some_and(|value| value.is_empty() || value.chars().any(char::is_control))
        || particle
            .chain_id
            .as_deref()
            .is_some_and(|value| value.is_empty() || value.chars().any(char::is_control))
    {
        return Err(MolError::invalid(
            "invalid mmCIF residue or chain identifier",
        ));
    }
    if particle
        .insertion_code
        .is_some_and(|value| value.is_whitespace() || value.is_control())
    {
        return Err(MolError::invalid("invalid mmCIF insertion code"));
    }
    if particle
        .formal_charge
        .is_some_and(|value| !value.is_finite())
    {
        return Err(MolError::invalid("mmCIF formal charge must be finite"));
    }
    if let Some(canonical) = &particle.canonical {
        if canonical.atom_id.is_empty()
            || canonical.asym_id.is_empty()
            || canonical.entity_id.is_empty()
            || [&canonical.atom_id, &canonical.asym_id, &canonical.entity_id]
                .iter()
                .any(|value| value.chars().any(char::is_control))
        {
            return Err(MolError::invalid("invalid mmCIF canonical identifiers"));
        }
    }
    Ok(())
}

fn write_atom_header<W: Write>(writer: &mut W) -> std::io::Result<()> {
    writeln!(
        writer,
        "loop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n\
_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n\
_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.label_entity_id\n\
_atom_site.pdbx_PDB_ins_code\n_atom_site.auth_atom_id\n_atom_site.auth_comp_id\n\
_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.pdbx_formal_charge\n\
_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.Cartn_x\n\
_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.pdbx_PDB_model_num"
    )
}

fn write_atom<W: Write>(
    writer: &mut W,
    particle: &ParticleMetadata,
    index: usize,
    xyz: &[f64],
    model: u64,
) -> std::io::Result<()> {
    let residue_name = particle.residue_name.as_deref().unwrap_or("MOL");
    let residue_number = particle.residue_number.unwrap_or(index as i32 + 1);
    let source_number = particle.source_number.unwrap_or(index as u32 + 1);
    let element = particle
        .element
        .clone()
        .or_else(|| infer_element(&particle.name));
    let canonical = particle
        .canonical
        .clone()
        .unwrap_or_else(|| CanonicalParticleIds {
            atom_id: particle.name.clone(),
            asym_id: particle.chain_id.clone().unwrap_or_else(|| "A".to_owned()),
            seq_id: Some(residue_number),
            entity_id: "1".to_owned(),
        });
    let values = [
        if canonical.seq_id.is_some() {
            "ATOM".to_owned()
        } else {
            "HETATM".to_owned()
        },
        source_number.to_string(),
        element.unwrap_or_else(|| ".".to_owned()),
        canonical.atom_id.clone(),
        ".".to_owned(),
        residue_name.to_owned(),
        canonical.asym_id.clone(),
        canonical
            .seq_id
            .map_or_else(|| ".".to_owned(), |value| value.to_string()),
        canonical.entity_id.clone(),
        particle
            .insertion_code
            .map_or_else(|| ".".to_owned(), |value| value.to_string()),
        particle.name.clone(),
        residue_name.to_owned(),
        particle.chain_id.clone().unwrap_or_else(|| ".".to_owned()),
        particle
            .residue_number
            .map_or_else(|| ".".to_owned(), |value| value.to_string()),
        particle
            .formal_charge
            .map_or_else(|| ".".to_owned(), |value| value.to_string()),
        "1.0".to_owned(),
        "0.0".to_owned(),
        (xyz[0] * 10.0).to_string(),
        (xyz[1] * 10.0).to_string(),
        (xyz[2] * 10.0).to_string(),
        model.to_string(),
    ];
    write_row(writer, &values)
}

fn write_cell<W: Write>(writer: &mut W, cell: &Cell) -> std::io::Result<()> {
    let [a, b, c] = cell.vectors;
    let length = |vector: [f64; 3]| vector.iter().map(|value| value * value).sum::<f64>().sqrt();
    let angle = |first: [f64; 3], second: [f64; 3]| {
        let dot = first
            .iter()
            .zip(second)
            .map(|(left, right)| left * right)
            .sum::<f64>();
        (dot / (length(first) * length(second)))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees()
    };
    for (tag, value) in [
        ("_cell.length_a", length(a) * 10.0),
        ("_cell.length_b", length(b) * 10.0),
        ("_cell.length_c", length(c) * 10.0),
        ("_cell.angle_alpha", angle(b, c)),
        ("_cell.angle_beta", angle(a, c)),
        ("_cell.angle_gamma", angle(a, b)),
    ] {
        writeln!(writer, "{tag} {value}")?;
    }
    Ok(())
}

fn write_connection_header<W: Write>(writer: &mut W) -> std::io::Result<()> {
    writeln!(
        writer,
        "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n\
_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_seq_id\n\
_struct_conn.ptnr1_label_comp_id\n_struct_conn.ptnr1_label_atom_id\n\
_struct_conn.ptnr1_auth_asym_id\n_struct_conn.ptnr1_auth_seq_id\n\
_struct_conn.ptnr1_auth_comp_id\n_struct_conn.ptnr1_auth_atom_id\n\
_struct_conn.ptnr1_symmetry\n_struct_conn.ptnr2_label_asym_id\n\
_struct_conn.ptnr2_label_seq_id\n_struct_conn.ptnr2_label_comp_id\n\
_struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_auth_asym_id\n\
_struct_conn.ptnr2_auth_seq_id\n_struct_conn.ptnr2_auth_comp_id\n\
_struct_conn.ptnr2_auth_atom_id\n_struct_conn.ptnr2_symmetry"
    )
}

fn write_connection<W: Write>(
    writer: &mut W,
    id: usize,
    bond: &MetadataBond,
    metadata: &StructureMetadata,
) -> std::io::Result<()> {
    let first = &metadata.particles[bond.first];
    let second = &metadata.particles[bond.second];
    let endpoint = |index: usize, particle: &ParticleMetadata| {
        let canonical = particle
            .canonical
            .clone()
            .unwrap_or_else(|| CanonicalParticleIds {
                atom_id: particle.name.clone(),
                asym_id: particle.chain_id.clone().unwrap_or_else(|| "A".to_owned()),
                seq_id: Some(particle.residue_number.unwrap_or(index as i32 + 1)),
                entity_id: "1".to_owned(),
            });
        [
            canonical.asym_id,
            canonical
                .seq_id
                .map_or_else(|| ".".to_owned(), |value| value.to_string()),
            particle
                .residue_name
                .clone()
                .unwrap_or_else(|| "MOL".to_owned()),
            canonical.atom_id,
            particle.chain_id.clone().unwrap_or_else(|| ".".to_owned()),
            particle
                .residue_number
                .map_or_else(|| ".".to_owned(), |value| value.to_string()),
            particle
                .residue_name
                .clone()
                .unwrap_or_else(|| "MOL".to_owned()),
            particle.name.clone(),
            "1_555".to_owned(),
        ]
    };
    let mut values = vec![id.to_string(), "covale".to_owned()];
    values.extend(endpoint(bond.first, first));
    values.extend(endpoint(bond.second, second));
    write_row(writer, &values)
}

fn write_row<W: Write>(writer: &mut W, values: &[String]) -> std::io::Result<()> {
    for (index, value) in values.iter().enumerate() {
        if index > 0 {
            write!(writer, " ")?;
        }
        if matches!(value.as_str(), "." | "?") {
            write!(writer, "{value}")?;
        } else {
            write_value(writer, value)?;
        }
    }
    writeln!(writer)
}

fn write_value<W: Write>(writer: &mut W, value: &str) -> std::io::Result<()> {
    if value.is_empty() {
        return write!(writer, "''");
    }
    let lower = value.to_ascii_lowercase();
    let reserved = ["data_", "loop_", "stop_", "save_", "global_"]
        .iter()
        .any(|prefix| lower.starts_with(prefix));
    let bare = !value.chars().any(|character| {
        character.is_whitespace()
            || character.is_control()
            || matches!(character, '#' | '_' | ';' | '\'' | '"')
    }) && !matches!(value, "?" | ".")
        && !reserved;
    if bare {
        return write!(writer, "{value}");
    }
    if !value.contains('\n') && !value.contains('\r') {
        if !value.contains('"') {
            return write!(writer, "\"{value}\"");
        }
        if !value.contains('\'') {
            return write!(writer, "'{value}'");
        }
    }
    if value.lines().any(|line| line.starts_with(';')) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "mmCIF value cannot contain a line beginning with a semicolon",
        ));
    }
    write!(writer, "\n;{value}\n;\n")
}

fn infer_element(name: &str) -> Option<String> {
    let trimmed = name.trim_start_matches(|character: char| character.is_ascii_digit());
    trimmed
        .chars()
        .next()
        .map(|value| value.to_ascii_lowercase().to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MmcifReader, ReadStatus, TrajectoryReader};
    use mol_core::{BondOrder, Periodicity};
    use std::io::Cursor;

    fn metadata() -> StructureMetadata {
        StructureMetadata {
            particles: vec![
                ParticleMetadata {
                    name: "CA".to_owned(),
                    element: Some("c".to_owned()),
                    residue_name: Some("GLY".to_owned()),
                    residue_number: Some(7),
                    insertion_code: Some('B'),
                    chain_id: Some("A".to_owned()),
                    source_number: Some(10),
                    formal_charge: Some(0.5),
                    canonical: Some(CanonicalParticleIds {
                        atom_id: "CA".to_owned(),
                        asym_id: "L".to_owned(),
                        seq_id: Some(3),
                        entity_id: "2".to_owned(),
                    }),
                },
                ParticleMetadata {
                    name: "O5'".to_owned(),
                    element: Some("o".to_owned()),
                    residue_name: Some("A B".to_owned()),
                    residue_number: Some(-2),
                    insertion_code: None,
                    chain_id: Some("chain one".to_owned()),
                    source_number: Some(20),
                    formal_charge: None,
                    canonical: None,
                },
            ],
            bonds: vec![MetadataBond {
                first: 0,
                second: 1,
                order: BondOrder::Unknown,
            }],
        }
    }

    #[test]
    fn round_trips_models_cell_canonical_ids_bonds_and_quoted_values() {
        let cell = Cell::orthogonal([1.0, 1.1, 1.2], [Periodicity::Periodic; 3]).unwrap();
        let mut first = Frame::new(vec![0.1, 0.2, 0.3, -0.4, 0.5, 0.6]).unwrap();
        first.set_cell(Some(cell)).unwrap();
        let mut second = Frame::new(vec![0.2, 0.3, 0.4, -0.5, 0.6, 0.7]).unwrap();
        second.set_cell(Some(cell)).unwrap();
        let expected = metadata();
        let mut expected_roundtrip = expected.clone();
        expected_roundtrip.particles[1].canonical = Some(CanonicalParticleIds {
            atom_id: "O5'".to_owned(),
            asym_id: "chain one".to_owned(),
            seq_id: Some(-2),
            entity_id: "1".to_owned(),
        });
        let mut output = Vec::new();
        let mut writer = MmcifWriter::new(&mut output);
        writer
            .write_frame_with_structure_metadata(&first, Some(&expected), Some("title with space"))
            .unwrap();
        writer
            .write_frame_with_structure_metadata(&second, Some(&expected), None)
            .unwrap();
        let summary = writer.finish().unwrap();
        assert_eq!((summary.frames, summary.particles), (2, 2));
        let text = String::from_utf8(output).unwrap();
        assert!(text.contains("'A B'") || text.contains("\"A B\""));
        assert!(text.contains("'O5''") || text.contains("\"O5'\""));

        let mut reader = MmcifReader::new(Cursor::new(text));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        for (actual, expected) in frame.positions().iter().zip(first.positions()) {
            assert!((actual - expected).abs() < 1.0e-12);
        }
        assert_eq!(reader.structure_metadata(), Some(&expected_roundtrip));
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        for (actual, expected) in frame.positions().iter().zip(second.positions()) {
            assert!((actual - expected).abs() < 1.0e-12);
        }
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    }

    #[test]
    fn quotes_values_containing_double_quotes() {
        let mut expected = metadata();
        expected.particles[0].name = "C\"A".to_owned();
        expected.bonds.clear();
        let frame = Frame::new(vec![0.0; 6]).unwrap();
        let mut output = Vec::new();
        let mut writer = MmcifWriter::new(&mut output);
        writer
            .write_frame_with_structure_metadata(&frame, Some(&expected), None)
            .unwrap();
        writer.finish().unwrap();
        let text = String::from_utf8(output).unwrap();
        assert!(text.contains("'C\"A'"));
        let mut reader = MmcifReader::new(Cursor::new(text));
        let mut decoded = Frame::empty();
        assert_eq!(reader.read_into(&mut decoded).unwrap(), ReadStatus::Ready);
        assert_eq!(
            reader.structure_metadata().unwrap().particles[0].name,
            "C\"A"
        );
    }

    #[test]
    fn rejects_velocities_metadata_changes_and_cell_changes() {
        let expected = metadata();
        let mut frame = Frame::new(vec![0.0; 6]).unwrap();
        frame.set_velocities(Some(vec![0.0; 6])).unwrap();
        let mut writer = MmcifWriter::new(Vec::new());
        assert!(writer
            .write_frame_with_structure_metadata(&frame, Some(&expected), None)
            .is_err());

        let frame = Frame::new(vec![0.0; 6]).unwrap();
        let mut writer = MmcifWriter::new(Vec::new());
        writer
            .write_frame_with_structure_metadata(&frame, Some(&expected), None)
            .unwrap();
        let mut changed = expected.clone();
        changed.particles[0].name = "N".to_owned();
        assert!(writer
            .write_frame_with_structure_metadata(&frame, Some(&changed), None)
            .is_err());

        let mut frame = Frame::new(vec![0.0; 6]).unwrap();
        frame
            .set_cell(Some(
                Cell::orthogonal([1.0; 3], [Periodicity::Periodic; 3]).unwrap(),
            ))
            .unwrap();
        let mut writer = MmcifWriter::new(Vec::new());
        writer
            .write_frame_with_structure_metadata(&frame, Some(&expected), None)
            .unwrap();
        frame
            .set_cell(Some(
                Cell::orthogonal([2.0; 3], [Periodicity::Periodic; 3]).unwrap(),
            ))
            .unwrap();
        assert!(writer
            .write_frame_with_structure_metadata(&frame, Some(&expected), None)
            .is_err());
    }
}
