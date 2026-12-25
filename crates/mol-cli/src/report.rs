use molecular_sdk::{Capabilities, ConversionPlan, Format, SystemFormat};
use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ConversionFormat {
    Xyz,
    Pdb,
    Gro,
    Xtc,
    H5md,
    AmberPrmtop,
    #[serde(rename = "openmm_system_xml")]
    OpenMmSystemXml,
    GromacsTopology,
}

impl From<Format> for ConversionFormat {
    fn from(value: Format) -> Self {
        match value {
            Format::Xyz => Self::Xyz,
            Format::Pdb => Self::Pdb,
            Format::Gro => Self::Gro,
            Format::Xtc => Self::Xtc,
            Format::H5md => Self::H5md,
        }
    }
}

impl From<SystemFormat> for ConversionFormat {
    fn from(value: SystemFormat) -> Self {
        match value {
            SystemFormat::AmberPrmtopInpcrd => Self::AmberPrmtop,
            SystemFormat::OpenMmSystemXml => Self::OpenMmSystemXml,
            SystemFormat::GromacsTopology => Self::GromacsTopology,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct InspectReport {
    pub input: String,
    pub format: Format,
    pub capabilities: Capabilities,
    pub frames: u64,
    pub particles: Option<usize>,
    pub unit_assumption: Option<String>,
    pub warnings: Vec<String>,
}

#[derive(Debug, Serialize)]
pub struct ValidateReport {
    pub input: String,
    pub format: Format,
    pub valid: bool,
    pub frames: u64,
    pub particles: Option<usize>,
    pub diagnostics: Vec<molecular_sdk::Diagnostic>,
    pub warnings: Vec<String>,
}

#[derive(Debug, Serialize)]
pub struct ConversionReport {
    pub input: String,
    pub output: String,
    pub input_format: ConversionFormat,
    pub output_format: ConversionFormat,
    pub backend: String,
    pub frames: u64,
    pub particles: Option<usize>,
    pub frame_selection: Option<String>,
    pub unit_assumption: Option<String>,
    pub xtc_precision: Option<f32>,
    pub field_handling: Vec<FieldHandling>,
    pub warnings: Vec<String>,
    pub output_coordinates: Option<String>,
    pub output_mdp: Option<String>,
    pub plan: Option<ConversionPlan>,
}

#[derive(Debug, Serialize)]
pub struct FieldHandling {
    pub field: String,
    pub action: String,
    pub detail: String,
}
