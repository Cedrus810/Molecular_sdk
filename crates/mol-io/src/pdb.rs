//! PDB text adapter for the explicitly supported coordinate-model subset.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};

use mol_core::{
    BondOrder, Cell, Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Periodicity,
};

use crate::{
    Capabilities, Format, MetadataBond, ParticleMetadata, ReadStatus, StructureMetadata,
    TrajectoryReader, TrajectoryWriter, WriteSummary,
};

/// How atoms with alternate locations are read.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum AltLocPolicy {
    /// Fail rather than pick a conformer silently.
    #[default]
    Reject,
    /// Keep the conformer with the highest mean occupancy in each residue; the
    /// first label wins a tie.
    HighestOccupancy,
    /// Keep this label, or the highest occupancy in residues that lack it.
    Label(char),
}

/// The conformer kept for one residue.
#[derive(Debug, Clone, PartialEq)]
pub struct AltLocChoice {
    pub chain_id: Option<String>,
    pub residue_number: Option<i32>,
    pub insertion_code: Option<char>,
    pub label: char,
    /// Mean occupancy of the atoms with this label.
    pub occupancy: f64,
    pub rejected: Vec<char>,
}

pub struct PdbReader<R> {
    reader: R,
    line: String,
    line_number: usize,
    frame_index: u64,
    names: Vec<String>,
    metadata: Option<StructureMetadata>,
    cell: Option<Cell>,
    terminated: bool,
    diagnostic: Option<Diagnostic>,
    alternate_locations: AltLocPolicy,
    choices: Vec<AltLocChoice>,
}

impl<R: BufRead> PdbReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            line: String::new(),
            line_number: 0,
            frame_index: 0,
            names: Vec::new(),
            metadata: None,
            cell: None,
            terminated: false,
            diagnostic: None,
            alternate_locations: AltLocPolicy::default(),
            choices: Vec::new(),
        }
    }

    pub fn with_alternate_locations(mut self, policy: AltLocPolicy) -> Self {
        self.alternate_locations = policy;
        self
    }

    /// Conformers kept in the last frame, one entry per affected residue.
    pub fn alternate_location_choices(&self) -> &[AltLocChoice] {
        &self.choices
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
                .with_field("pdb"),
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
            .ok_or_else(|| self.malformed("PDB record is shorter than its fixed columns", number))
    }

    fn number(
        &self,
        line: &str,
        start: usize,
        end: usize,
        number: usize,
        field: &str,
    ) -> MolResult<f64> {
        let text = self.field(line, start, end, number)?;
        let value = text
            .parse::<f64>()
            .map_err(|_| self.malformed(format!("invalid PDB {field}: {text}"), number))?;
        if !value.is_finite() {
            return Err(self.malformed(format!("PDB {field} is not finite"), number));
        }
        Ok(value)
    }

    fn truncate(&mut self, frame: &mut Frame, message: impl Into<String>) -> ReadStatus {
        self.terminated = true;
        self.diagnostic = Some(
            Diagnostic::error(DiagnosticCode::TruncatedFrame, message)
                .with_text_position(self.line_number + 1, 1)
                .with_frame(self.frame_index)
                .with_field("pdb"),
        );
        *frame = Frame::empty();
        ReadStatus::Truncated
    }

    /// Keeps one conformer per residue and returns the serials of dropped atoms.
    fn apply_alternate_locations(
        &mut self,
        positions: &mut Vec<f64>,
        alternates: &[(Option<char>, f64)],
        particles: &mut Vec<ParticleMetadata>,
    ) -> HashSet<u32> {
        type ResidueKey = (Option<String>, Option<i32>, Option<char>);
        let key = |particle: &ParticleMetadata| -> ResidueKey {
            (
                particle.chain_id.clone(),
                particle.residue_number,
                particle.insertion_code,
            )
        };
        // Occupancy sum and atom count per label, in label order.
        let mut residues = HashMap::<ResidueKey, BTreeMap<char, (f64, usize)>>::new();
        let mut order = Vec::new();
        for (particle, (label, occupancy)) in particles.iter().zip(alternates) {
            if let Some(label) = label {
                let labels = residues.entry(key(particle)).or_insert_with(|| {
                    order.push(key(particle));
                    BTreeMap::new()
                });
                let total = labels.entry(*label).or_default();
                total.0 += occupancy;
                total.1 += 1;
            }
        }
        let mut chosen = HashMap::new();
        self.choices.clear();
        for residue in order {
            let mut labels = residues[&residue]
                .iter()
                .map(|(label, (sum, count))| (*label, sum / *count as f64))
                .collect::<Vec<_>>();
            // A stable sort leaves equal occupancies in label order.
            labels.sort_by(|first, second| second.1.total_cmp(&first.1));
            let requested = match self.alternate_locations {
                AltLocPolicy::Label(wanted) => labels.iter().find(|(label, _)| *label == wanted),
                _ => None,
            };
            let (label, occupancy) = *requested.unwrap_or(&labels[0]);
            self.choices.push(AltLocChoice {
                chain_id: residue.0.clone(),
                residue_number: residue.1,
                insertion_code: residue.2,
                label,
                occupancy,
                rejected: labels
                    .iter()
                    .map(|(other, _)| *other)
                    .filter(|other| *other != label)
                    .collect(),
            });
            chosen.insert(residue, label);
        }

        let mut dropped = HashSet::new();
        let mut kept_particles = Vec::with_capacity(particles.len());
        let mut kept_positions = Vec::with_capacity(positions.len());
        for (index, particle) in particles.drain(..).enumerate() {
            let label = alternates[index].0;
            if label.is_none() || label == chosen.get(&key(&particle)).copied() {
                kept_positions.extend_from_slice(&positions[index * 3..index * 3 + 3]);
                kept_particles.push(particle);
            } else {
                dropped.extend(particle.source_number);
            }
        }
        *particles = kept_particles;
        *positions = kept_positions;
        dropped
    }

    #[allow(clippy::too_many_arguments)]
    fn finish_frame(
        &mut self,
        frame: &mut Frame,
        mut parsed: Frame,
        mut positions: Vec<f64>,
        alternates: &[(Option<char>, f64)],
        mut metadata: StructureMetadata,
        mut connections: Vec<(u32, u32, BondOrder)>,
    ) -> MolResult<ReadStatus> {
        if metadata.particles.is_empty() {
            return Err(self.malformed("PDB model contains no atoms", self.line_number));
        }
        let dropped = if alternates.iter().any(|(label, _)| label.is_some()) {
            self.apply_alternate_locations(&mut positions, alternates, &mut metadata.particles)
        } else {
            self.choices.clear();
            HashSet::new()
        };
        parsed.set_positions(positions)?;
        // Bonds to atoms of a conformer that was not chosen disappear with it.
        connections
            .retain(|(first, second, _)| !dropped.contains(first) && !dropped.contains(second));
        let mut serials: HashMap<u32, Vec<usize>> = HashMap::new();
        for (index, particle) in metadata.particles.iter().enumerate() {
            if let Some(serial) = particle.source_number {
                serials.entry(serial).or_default().push(index);
            }
        }
        metadata.bonds = connections
            .drain(..)
            .map(|(first, second, order)| {
                let resolve = |serial: u32| -> MolResult<usize> {
                    let indexes = serials.get(&serial).ok_or_else(|| {
                        self.malformed(
                            format!("CONECT references unknown atom serial {serial}"),
                            self.line_number,
                        )
                    })?;
                    if indexes.len() != 1 {
                        return Err(self.malformed(
                            format!("CONECT atom serial {serial} is ambiguous"),
                            self.line_number,
                        ));
                    }
                    Ok(indexes[0])
                };
                let first = resolve(first)?;
                let second = resolve(second)?;
                Ok(MetadataBond {
                    first,
                    second,
                    order,
                })
            })
            .collect::<MolResult<Vec<_>>>()?;
        metadata
            .bonds
            .sort_by_key(|bond| (bond.first.min(bond.second), bond.first.max(bond.second)));
        // wwPDB files list each bond from both atoms and repeat it for multiple bonds.
        metadata
            .bonds
            .dedup_by_key(|bond| (bond.first.min(bond.second), bond.first.max(bond.second)));
        if self
            .metadata
            .as_ref()
            .is_some_and(|previous| previous != &metadata)
        {
            return Err(self.malformed(
                "PDB particle metadata changed between models",
                self.line_number,
            ));
        }
        self.names = metadata
            .particles
            .iter()
            .map(|atom| atom.name.clone())
            .collect();
        self.metadata = Some(metadata);
        self.cell = parsed.cell().copied();
        self.frame_index += 1;
        self.diagnostic = None;
        frame.validate()?;
        *frame = parsed;
        Ok(ReadStatus::Ready)
    }
}

impl<R: BufRead> TrajectoryReader for PdbReader<R> {
    fn capabilities(&self) -> Capabilities {
        Format::Pdb.capabilities()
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

    fn structure_metadata(&self) -> Option<&StructureMetadata> {
        self.metadata.as_ref()
    }

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        self.diagnostic.as_ref()
    }

    fn warnings(&self) -> Vec<String> {
        self.choices
            .iter()
            .map(|choice| {
                let rejected = choice
                    .rejected
                    .iter()
                    .map(char::to_string)
                    .collect::<Vec<_>>();
                format!(
                    "alternate locations: chain {} residue {}{} kept {} (occupancy {:.2}), dropped {}",
                    choice.chain_id.as_deref().unwrap_or("-"),
                    choice
                        .residue_number
                        .map_or_else(|| "-".to_owned(), |number| number.to_string()),
                    choice
                        .insertion_code
                        .map_or_else(String::new, |code| code.to_string()),
                    choice.label,
                    choice.occupancy,
                    if rejected.is_empty() {
                        "none".to_owned()
                    } else {
                        rejected.join(", ")
                    }
                )
            })
            .collect()
    }
}

impl<R: BufRead> PdbReader<R> {
    fn read_frame(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.terminated {
            return Ok(ReadStatus::End);
        }
        let mut parsed = Frame::empty();
        if let Some(cell) = self.cell {
            parsed.set_cell(Some(cell))?;
        }
        let mut positions = Vec::new();
        let mut alternates = Vec::new();
        let mut metadata = StructureMetadata::default();
        let mut connections = Vec::new();
        let mut saw_record = false;
        let mut in_model = false;
        loop {
            let Some(record) = self.read_line().map_err(crate::trajectory::io_error)? else {
                if in_model {
                    return Ok(self.truncate(frame, "PDB MODEL has no ENDMDL record"));
                }
                if saw_record {
                    return self.finish_frame(
                        frame,
                        parsed,
                        positions,
                        &alternates,
                        metadata,
                        connections,
                    );
                }
                return Ok(ReadStatus::End);
            };
            let number = self.line_number;
            if !record.is_ascii() {
                return Err(self.malformed("PDB records must be ASCII", number));
            }
            let kind = record[..record.len().min(6)].trim_end();
            match kind {
                "MODEL" => {
                    if in_model || !metadata.particles.is_empty() {
                        return Err(self
                            .malformed("PDB MODEL starts before the previous model ends", number));
                    }
                    in_model = true;
                }
                "ENDMDL" => {
                    if !in_model {
                        return Err(self.malformed("PDB ENDMDL has no matching MODEL", number));
                    }
                    return self.finish_frame(
                        frame,
                        parsed,
                        positions,
                        &alternates,
                        metadata,
                        connections,
                    );
                }
                "END" => {
                    if metadata.particles.is_empty() {
                        if self.frame_index > 0 {
                            self.terminated = true;
                            return Ok(ReadStatus::End);
                        }
                        return Err(self.malformed("PDB END has no model", number));
                    }
                    self.terminated = true;
                    return self.finish_frame(
                        frame,
                        parsed,
                        positions,
                        &alternates,
                        metadata,
                        connections,
                    );
                }
                "ATOM" | "HETATM" => {
                    saw_record = true;
                    let serial = self
                        .field(&record, 6, 11, number)?
                        .parse::<u32>()
                        .map_err(|_| self.malformed("invalid PDB atom serial", number))?;
                    let altloc = record.as_bytes().get(16).copied().unwrap_or(b' ');
                    let label = (!altloc.is_ascii_whitespace()).then_some(altloc as char);
                    if label.is_some() && self.alternate_locations == AltLocPolicy::Reject {
                        return Err(self.malformed(
                            "PDB atom has alternate locations; choose a conformer with an AltLocPolicy (CLI: --altloc)",
                            number,
                        ));
                    }
                    let occupancy = match record.get(54..60).map(str::trim) {
                        None | Some("") => 1.0,
                        Some(_) => self.number(&record, 54, 60, number, "occupancy")?,
                    };
                    alternates.push((label, occupancy));
                    let name = self.field(&record, 12, 16, number)?.to_owned();
                    if name.is_empty() {
                        return Err(self.malformed("PDB atom name is empty", number));
                    }
                    let residue_name = self.field(&record, 17, 20, number)?;
                    let chain = self.field(&record, 21, 22, number)?;
                    let residue_number = self
                        .field(&record, 22, 26, number)?
                        .parse::<i32>()
                        .map_err(|_| self.malformed("invalid PDB residue number", number))?;
                    let insertion = record.as_bytes().get(26).copied().unwrap_or(b' ');
                    let insertion_code =
                        (!insertion.is_ascii_whitespace()).then_some(insertion as char);
                    let mut coordinates = [0.0_f64; 3];
                    for (axis, (start, end)) in
                        [(30, 38), (38, 46), (46, 54)].into_iter().enumerate()
                    {
                        coordinates[axis] =
                            self.number(&record, start, end, number, "coordinate")? / 10.0;
                    }
                    let element = self
                        .field(&record, 76, 78, number)
                        .ok()
                        .filter(|value| !value.is_empty())
                        .map(|value| value.to_ascii_lowercase())
                        .or_else(|| infer_element(&name));
                    metadata.particles.push(ParticleMetadata {
                        element,
                        name,
                        residue_name: (!residue_name.is_empty()).then(|| residue_name.to_owned()),
                        residue_number: Some(residue_number),
                        insertion_code,
                        chain_id: (!chain.is_empty()).then(|| chain.to_owned()),
                        source_number: Some(serial),
                        formal_charge: None,
                    });
                    positions.extend_from_slice(&coordinates);
                }
                "CRYST1" => {
                    let cell = parse_cryst1(self, &record, number)?;
                    if parsed.cell().is_some_and(|previous| {
                        previous
                            .vectors
                            .iter()
                            .flatten()
                            .zip(cell.vectors.iter().flatten())
                            .any(|(left, right)| (left - right).abs() > 1.0e-10)
                    }) {
                        return Err(self.malformed("conflicting PDB CRYST1 records", number));
                    }
                    parsed.set_cell(Some(cell))?;
                    self.cell = Some(cell);
                    saw_record = true;
                }
                "CONECT" => {
                    let first = self
                        .field(&record, 6, 11, number)?
                        .parse::<u32>()
                        .map_err(|_| self.malformed("invalid CONECT atom serial", number))?;
                    for (start, end) in [(11, 16), (16, 21), (21, 26), (26, 31)] {
                        if record
                            .get(start..end)
                            .is_some_and(|value| !value.trim().is_empty())
                        {
                            let second =
                                self.number(&record, start, end, number, "CONECT serial")? as u32;
                            connections.push((first, second, BondOrder::Unknown));
                        }
                    }
                    saw_record = true;
                }
                // Standard wwPDB records that carry nothing this reader represents.
                "HEADER" | "OBSLTE" | "TITLE" | "SPLIT" | "CAVEAT" | "COMPND" | "SOURCE"
                | "KEYWDS" | "EXPDTA" | "NUMMDL" | "MDLTYP" | "AUTHOR" | "REVDAT" | "SPRSDE"
                | "JRNL" | "REMARK" | "DBREF" | "DBREF1" | "DBREF2" | "SEQADV" | "SEQRES"
                | "MODRES" | "HET" | "HETNAM" | "HETSYN" | "FORMUL" | "HELIX" | "SHEET"
                | "TURN" | "SSBOND" | "LINK" | "HYDBND" | "SLTBRG" | "CISPEP" | "SITE"
                | "ORIGX1" | "ORIGX2" | "ORIGX3" | "SCALE1" | "SCALE2" | "SCALE3" | "MTRIX1"
                | "MTRIX2" | "MTRIX3" | "TVECT" | "SIGATM" | "ANISOU" | "SIGUIJ" | "TER"
                | "MASTER" => {}
                _ => {
                    return Err(self.malformed("unsupported PDB record type", number));
                }
            }
        }
    }
}

pub struct PdbWriter<W> {
    writer: W,
    frames: u64,
    particles: usize,
    metadata: Option<StructureMetadata>,
    failed: bool,
}

impl<W: Write> PdbWriter<W> {
    pub fn new(writer: W) -> Self {
        Self {
            writer,
            frames: 0,
            particles: 0,
            metadata: None,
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
            return Err(MolError::io("PDB writer is in a failed state"));
        }
        frame.validate()?;
        if frame.velocities().is_some() {
            return Err(MolError::unsupported("PDB cannot represent velocities"));
        }
        if self.frames > 0 && frame.particle_count() != self.particles {
            return Err(MolError::invalid(
                "PDB particle count changed between models",
            ));
        }
        if metadata.particles.len() != frame.particle_count() {
            return Err(MolError::invalid(
                "PDB metadata particle count does not match frame",
            ));
        }
        if self
            .metadata
            .as_ref()
            .is_some_and(|previous| previous != metadata)
        {
            return Err(MolError::invalid(
                "PDB particle metadata changed between models",
            ));
        }
        for bond in &metadata.bonds {
            if bond.order != BondOrder::Unknown {
                return Err(MolError::unsupported(
                    "PDB CONECT writing currently preserves only unspecified bond orders",
                ));
            }
            if bond.first >= frame.particle_count() || bond.second >= frame.particle_count() {
                return Err(MolError::invalid("PDB CONECT atom index is out of bounds"));
            }
        }
        if comment.is_some_and(|value| !value.is_ascii() || value.len() > 70) {
            return Err(MolError::invalid(
                "PDB TITLE must be ASCII and at most 70 characters",
            ));
        }
        let result = (|| -> std::io::Result<()> {
            writeln!(self.writer, "MODEL     {:>4}", self.frames + 1)?;
            if let Some(comment) = comment {
                writeln!(self.writer, "TITLE     {comment}")?;
            }
            if let Some(cell) = frame.cell() {
                write_cryst1(&mut self.writer, cell)?;
            }
            for (index, (particle, xyz)) in metadata
                .particles
                .iter()
                .zip(frame.positions().as_chunks::<3>().0)
                .enumerate()
            {
                write_atom(&mut self.writer, particle, index, xyz)?;
            }
            for bond in &metadata.bonds {
                let first = metadata.particles[bond.first]
                    .source_number
                    .unwrap_or(bond.first as u32 + 1);
                let second = metadata.particles[bond.second]
                    .source_number
                    .unwrap_or(bond.second as u32 + 1);
                writeln!(self.writer, "CONECT{first:>5}{second:>5}")?;
            }
            writeln!(self.writer, "ENDMDL")?;
            Ok(())
        })();
        if let Err(error) = result {
            self.failed = true;
            return Err(MolError::io(error.to_string()));
        }
        self.frames += 1;
        self.particles = frame.particle_count();
        self.metadata = Some(metadata.clone());
        Ok(())
    }
}

fn write_atom<W: Write>(
    writer: &mut W,
    particle: &ParticleMetadata,
    index: usize,
    xyz: &[f64],
) -> std::io::Result<()> {
    let serial = particle.source_number.unwrap_or(index as u32 + 1);
    if serial == 0 || serial > 99_999 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("PDB atom serial {serial} does not fit five columns"),
        ));
    }
    let name = &particle.name;
    if name.is_empty()
        || name.len() > 4
        || !name.is_ascii()
        || name.chars().any(char::is_whitespace)
    {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("invalid PDB atom name at particle {index}"),
        ));
    }
    let residue = particle.residue_name.as_deref().unwrap_or("MOL");
    if residue.is_empty() || residue.len() > 3 || !residue.is_ascii() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("invalid PDB residue name at particle {index}"),
        ));
    }
    let residue_number = particle.residue_number.unwrap_or(index as i32 + 1) as i64;
    if !(-999..=9999).contains(&residue_number) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("PDB residue number {residue_number} does not fit four columns"),
        ));
    }
    let chain = particle.chain_id.as_deref().unwrap_or(" ");
    if chain.len() != 1 || !chain.is_ascii() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("invalid PDB chain identifier at particle {index}"),
        ));
    }
    let insertion = particle.insertion_code.unwrap_or(' ');
    if !insertion.is_ascii()
        || insertion.is_ascii_control()
        || insertion.is_ascii_whitespace() && insertion != ' '
    {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("invalid PDB insertion code at particle {index}"),
        ));
    }
    let element = particle.element.as_deref().unwrap_or(" ");
    if element.len() > 2 || !element.is_ascii() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("invalid PDB element at particle {index}"),
        ));
    }
    writeln!(
        writer,
        "ATOM  {serial:>5} {name:>4} {residue:>3} {chain}{residue_number:>4}{insertion}   {}{}{}  1.00  0.00          {element:>2}  ",
        fixed(xyz[0] * 10.0, 8, 3)?,
        fixed(xyz[1] * 10.0, 8, 3)?,
        fixed(xyz[2] * 10.0, 8, 3)?,
    )
}

fn write_cryst1<W: Write>(writer: &mut W, cell: &Cell) -> std::io::Result<()> {
    let [a, b, c] = cell.vectors;
    let tolerance = 1.0e-10_f64;
    if a[1].abs() > tolerance
        || a[2].abs() > tolerance
        || b[2].abs() > tolerance
        || a[0] <= 0.0
        || b[1] <= 0.0
        || c[2] <= 0.0
    {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "PDB CRYST1 cannot preserve this rotated cell orientation",
        ));
    }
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
    writeln!(
        writer,
        "CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} {:>11}   1",
        length(a) * 10.0,
        length(b) * 10.0,
        length(c) * 10.0,
        angle(b, c),
        angle(a, c),
        angle(a, b),
        "P 1",
    )
}

fn fixed(value: f64, width: usize, precision: usize) -> std::io::Result<String> {
    let rendered = format!("{value:.precision$}");
    if rendered.len() > width || !value.is_finite() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("value {value} does not fit a PDB {width}-column field"),
        ));
    }
    Ok(format!("{rendered:>width$}"))
}

impl<W: Write> TrajectoryWriter for PdbWriter<W> {
    fn capabilities(&self) -> Capabilities {
        Format::Pdb.capabilities()
    }

    fn write_frame(&mut self, _frame: &Frame) -> MolResult<()> {
        Err(MolError::unsupported(
            "PDB writing requires particle names; use write_frame_with_metadata",
        ))
    }

    fn write_frame_with_metadata(
        &mut self,
        frame: &Frame,
        names: Option<&[String]>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        let names =
            names.ok_or_else(|| MolError::unsupported("PDB writing requires particle names"))?;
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
            return Err(MolError::io("PDB writer is in a failed state"));
        }
        writeln!(self.writer, "END").map_err(|error| MolError::io(error.to_string()))?;
        self.writer
            .flush()
            .map_err(|error| MolError::io(error.to_string()))?;
        Ok(WriteSummary {
            format: Format::Pdb,
            frames: self.frames,
            particles: self.particles,
        })
    }
}

fn infer_element(name: &str) -> Option<String> {
    let trimmed = name.trim_start_matches(|character: char| character.is_ascii_digit());
    trimmed
        .chars()
        .next()
        .map(|value| value.to_ascii_lowercase().to_string())
}

fn parse_cryst1<R: BufRead>(reader: &PdbReader<R>, line: &str, number: usize) -> MolResult<Cell> {
    let lengths = [
        reader.number(line, 6, 15, number, "cell length a")? / 10.0,
        reader.number(line, 15, 24, number, "cell length b")? / 10.0,
        reader.number(line, 24, 31, number, "cell length c")? / 10.0,
    ];
    let alpha = reader
        .number(line, 33, 40, number, "cell angle alpha")?
        .to_radians();
    let beta = reader
        .number(line, 40, 47, number, "cell angle beta")?
        .to_radians();
    let gamma = reader
        .number(line, 47, 54, number, "cell angle gamma")?
        .to_radians();
    if lengths.iter().any(|value| *value <= 0.0)
        || [alpha, beta, gamma]
            .iter()
            .any(|angle| !(0.0..std::f64::consts::PI).contains(angle))
    {
        return Err(reader.malformed("invalid PDB CRYST1 lengths or angles", number));
    }
    let [a, b, c] = lengths;
    let sin_gamma = gamma.sin();
    let cx = c * beta.cos();
    let cy = c * (alpha.cos() - beta.cos() * gamma.cos()) / sin_gamma;
    let cz_squared = c * c - cx * cx - cy * cy;
    if cz_squared <= 0.0 {
        return Err(reader.malformed("PDB CRYST1 defines a degenerate cell", number));
    }
    Cell::new(
        [
            [a, 0.0, 0.0],
            [b * gamma.cos(), b * sin_gamma, 0.0],
            [cx, cy, cz_squared.sqrt()],
        ],
        [Periodicity::Periodic; 3],
    )
    .map_err(|error| reader.malformed(error.to_string(), number))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    const MODEL: &str = concat!(
        "MODEL        1\n",
        "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1\n",
        "ATOM      1  C   GLY A   7B     1.000   2.000   3.000  1.00 20.00           C  \n",
        "ATOM      2  O   GLY A   7B     2.000   2.000   3.000  1.00 20.00           O  \n",
        "CONECT    1    2\n",
        "ENDMDL\n",
    );

    #[test]
    fn reads_models_insertion_codes_cell_and_connections() {
        let mut reader = PdbReader::new(Cursor::new(MODEL));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.positions(), &[0.1, 0.2, 0.3, 0.2, 0.2, 0.3]);
        assert_eq!(frame.cell().unwrap().vectors[0], [1.0, 0.0, 0.0]);
        let metadata = reader.structure_metadata().unwrap();
        assert_eq!(metadata.particles[0].insertion_code, Some('B'));
        assert_eq!(metadata.particles[0].chain_id.as_deref(), Some("A"));
        assert_eq!(metadata.particles[0].element.as_deref(), Some("c"));
        assert_eq!(metadata.bonds.len(), 1);
        assert_eq!(metadata.bonds[0].first, 0);
        assert_eq!(metadata.bonds[0].second, 1);
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    }

    #[test]
    fn accepts_cryst1_before_model_and_round_trips_metadata() {
        let input = format!(
            "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1\n{MODEL}"
        );
        let mut reader = PdbReader::new(Cursor::new(input));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        let metadata = reader.structure_metadata().unwrap();
        let mut output = Vec::new();
        let mut writer = PdbWriter::new(&mut output);
        writer
            .write_frame_with_structure_metadata(&frame, Some(metadata), None)
            .unwrap();
        writer.finish().unwrap();
        let mut reader = PdbReader::new(Cursor::new(output));
        let mut decoded = Frame::empty();
        assert_eq!(reader.read_into(&mut decoded).unwrap(), ReadStatus::Ready);
        for (actual, expected) in decoded.positions().iter().zip(frame.positions()) {
            assert!((actual - expected).abs() <= 0.00005 + 1.0e-12);
        }
        assert_eq!(reader.structure_metadata(), Some(metadata));
    }

    #[test]
    fn accepts_standard_wwpdb_records_and_repeated_conect_entries() {
        let input = concat!(
            "HEADER    TEST\nKEYWDS    X\nEXPDTA    X-RAY DIFFRACTION\nAUTHOR    A.B\n",
            "REVDAT   1\nJRNL        AUTH\nDBREF  X\nSCALE1      1.0\n",
            "ATOM      1  C   GLY A   1       1.000   2.000   3.000  1.00  0.00           C\n",
            "ATOM      2  O   GLY A   1       2.000   2.000   3.000  1.00  0.00           O\n",
            "TER\nCONECT    1    2    2\nCONECT    2    1    1\nMASTER        0\nEND\n",
        );
        let mut reader = PdbReader::new(Cursor::new(input));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.particle_count(), 2);
        assert_eq!(reader.structure_metadata().unwrap().bonds.len(), 1);
    }

    #[test]
    fn selects_and_records_alternate_locations_and_reads_negative_residue_numbers() {
        // Residue -3 has conformers A (0.4) and B (0.6); residue 7 only has a C.
        let input = concat!(
            "ATOM      1  N   SER A  -3       1.000   0.000   0.000  1.00  0.00           N\n",
            "ATOM      2  CA ASER A  -3       2.000   0.000   0.000  0.40  0.00           C\n",
            "ATOM      3  CA BSER A  -3       3.000   0.000   0.000  0.60  0.00           C\n",
            "ATOM      4  OG ASER A  -3       4.000   0.000   0.000  0.40  0.00           O\n",
            "ATOM      5  CA CGLY A   7       5.000   0.000   0.000  0.50  0.00           C\n",
            "CONECT    1    2    3\nCONECT    2    4\nEND\n",
        );
        let read = |policy| {
            let mut reader = PdbReader::new(Cursor::new(input)).with_alternate_locations(policy);
            let mut frame = Frame::empty();
            reader.read_into(&mut frame).map(|_| {
                let x = frame
                    .positions()
                    .iter()
                    .step_by(3)
                    .copied()
                    .collect::<Vec<_>>();
                (x, reader)
            })
        };
        assert!(read(AltLocPolicy::Reject).is_err());

        let (x, reader) = read(AltLocPolicy::HighestOccupancy).unwrap();
        assert_eq!(x, [0.1, 0.3, 0.5]);
        let metadata = reader.structure_metadata().unwrap();
        assert_eq!(metadata.particles[0].residue_number, Some(-3));
        assert_eq!(metadata.bonds.len(), 1);
        assert_eq!((metadata.bonds[0].first, metadata.bonds[0].second), (0, 1));
        let choices = reader.alternate_location_choices();
        assert_eq!((choices[0].label, choices[0].occupancy), ('B', 0.6));
        assert_eq!(choices[0].rejected, ['A']);
        assert_eq!(choices[1].label, 'C');
        assert_eq!(reader.warnings().len(), 2);

        let (x, reader) = read(AltLocPolicy::Label('A')).unwrap();
        assert_eq!(x, [0.1, 0.2, 0.4, 0.5]);
        assert_eq!(reader.structure_metadata().unwrap().bonds.len(), 2);

        let mut output = Vec::new();
        let mut frame = Frame::empty();
        frame
            .set_positions(vec![
                0.1, 0.0, 0.0, 0.2, 0.0, 0.0, 0.4, 0.0, 0.0, 0.5, 0.0, 0.0,
            ])
            .unwrap();
        let mut writer = PdbWriter::new(&mut output);
        writer
            .write_frame_with_structure_metadata(&frame, reader.structure_metadata(), None)
            .unwrap();
        writer.finish().unwrap();
        assert!(String::from_utf8(output).unwrap().contains(" SER A  -3 "));
    }

    #[test]
    fn rejects_altloc_unknown_records_and_ambiguous_connections() {
        let mut frame = Frame::empty();
        let altloc = MODEL.replace(" C   GLY", "C   GLY");
        let mut bytes = altloc.into_bytes();
        bytes[16] = b'A';
        let mut reader = PdbReader::new(Cursor::new(bytes));
        assert!(reader.read_into(&mut frame).is_err());

        let unknown = MODEL.replace("ENDMDL", "XYZREC\nENDMDL");
        let mut reader = PdbReader::new(Cursor::new(unknown));
        assert!(reader.read_into(&mut frame).is_err());

        let duplicate_serial = MODEL.replace("ATOM      2", "ATOM      1");
        let mut reader = PdbReader::new(Cursor::new(duplicate_serial));
        assert!(reader.read_into(&mut frame).is_err());
    }

    #[test]
    fn reports_unterminated_model_as_truncated() {
        let input = MODEL.replace("ENDMDL\n", "");
        let mut reader = PdbReader::new(Cursor::new(input));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Truncated);
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    }
}
