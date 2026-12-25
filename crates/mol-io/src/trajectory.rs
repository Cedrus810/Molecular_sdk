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

pub trait TrajectoryReader {
    fn capabilities(&self) -> Capabilities;
    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus>;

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
