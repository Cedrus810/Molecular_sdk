//! Object-safe streaming interfaces shared by format adapters.

use serde::{Deserialize, Serialize};

use mol_core::{BondOrder, Diagnostic, Frame, MolError, MolResult};

use crate::Format;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Capabilities {
    pub sequential_read: bool,
    pub sequential_write: bool,
    pub random_access: bool,
    pub partial_read: bool,
    pub append: bool,
    pub compression: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ReadStatus {
    Ready,
    End,
    Truncated,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct WriteSummary {
    pub format: Format,
    pub frames: u64,
    pub particles: usize,
}

/// mmCIF label identifiers, kept separately from author identifiers.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CanonicalParticleIds {
    pub atom_id: String,
    pub asym_id: String,
    /// `None` for non-polymer entities whose `label_seq_id` is not applicable.
    pub seq_id: Option<i32>,
    pub entity_id: String,
}

/// Format-level particle identity retained by structured text adapters.
#[derive(Debug, Clone, PartialEq)]
pub struct ParticleMetadata {
    pub name: String,
    pub element: Option<String>,
    pub residue_name: Option<String>,
    pub residue_number: Option<i32>,
    pub insertion_code: Option<char>,
    pub chain_id: Option<String>,
    pub source_number: Option<u32>,
    pub formal_charge: Option<f64>,
    pub canonical: Option<CanonicalParticleIds>,
}

impl ParticleMetadata {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            element: None,
            residue_name: None,
            residue_number: None,
            insertion_code: None,
            chain_id: None,
            source_number: None,
            formal_charge: None,
            canonical: None,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct MetadataBond {
    pub first: usize,
    pub second: usize,
    pub order: BondOrder,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct StructureMetadata {
    pub particles: Vec<ParticleMetadata>,
    pub bonds: Vec<MetadataBond>,
}

impl StructureMetadata {
    /// Keeps the listed particles in the given order, with the bonds whose
    /// ends are both kept.
    pub fn select(&self, particles: &[usize]) -> MolResult<Self> {
        let mut positions = vec![None; self.particles.len()];
        let mut selected = Vec::with_capacity(particles.len());
        for (new, old) in particles.iter().enumerate() {
            let particle = self
                .particles
                .get(*old)
                .ok_or_else(|| MolError::invalid("selected particle is out of bounds"))?;
            if positions[*old].replace(new).is_some() {
                return Err(MolError::invalid("a particle was selected twice"));
            }
            selected.push(particle.clone());
        }
        let position = |old: usize| positions.get(old).copied().flatten();
        Ok(Self {
            particles: selected,
            bonds: self
                .bonds
                .iter()
                .filter_map(|bond| {
                    Some(MetadataBond {
                        first: position(bond.first)?,
                        second: position(bond.second)?,
                        order: bond.order,
                    })
                })
                .collect(),
        })
    }
}

pub trait TrajectoryReader {
    fn capabilities(&self) -> Capabilities;
    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus>;

    /// Moves past up to `count` frames and returns how many there were; fewer
    /// means the end was reached. Skipped frames are not fully checked. Formats
    /// without a faster way decode and discard them.
    fn skip_frames(&mut self, count: u64) -> MolResult<u64> {
        let mut scratch = Frame::empty();
        for skipped in 0..count {
            match self.read_into(&mut scratch)? {
                ReadStatus::Ready => {}
                ReadStatus::End => return Ok(skipped),
                ReadStatus::Truncated => {
                    return Err(self.last_diagnostic().map_or_else(
                        || MolError::invalid("the trajectory is truncated"),
                        |diagnostic| MolError::diagnostic(diagnostic.clone()),
                    ))
                }
            }
        }
        Ok(count)
    }

    fn particle_names(&self) -> Option<&[String]> {
        None
    }

    fn structure_metadata(&self) -> Option<&StructureMetadata> {
        None
    }

    fn frame_comment(&self) -> Option<&str> {
        None
    }

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        None
    }

    /// Choices made while reading the last frame that the caller should report.
    fn warnings(&self) -> Vec<String> {
        Vec::new()
    }
}

pub trait TrajectoryWriter {
    fn capabilities(&self) -> Capabilities;
    fn write_frame(&mut self, frame: &Frame) -> MolResult<()>;

    fn write_frame_with_metadata(
        &mut self,
        frame: &Frame,
        names: Option<&[String]>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        let _ = (names, comment);
        self.write_frame(frame)
    }

    fn write_frame_with_structure_metadata(
        &mut self,
        frame: &Frame,
        metadata: Option<&StructureMetadata>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        let names = metadata.map(|value| {
            value
                .particles
                .iter()
                .map(|particle| particle.name.clone())
                .collect::<Vec<_>>()
        });
        self.write_frame_with_metadata(frame, names.as_deref(), comment)
    }

    fn finish(self) -> MolResult<WriteSummary>
    where
        Self: Sized;
}

pub(crate) fn io_error(error: impl std::fmt::Display) -> MolError {
    MolError::io(error.to_string())
}
