use molecular_sdk::{
    Capabilities, ConversionPlan, DroppedTerms, Format, MergeReport, MoleculeFormat, SystemFormat,
};
use serde::Serialize;

use crate::geometry::GeometryReport;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ConversionFormat {
    Xyz,
    Pdb,
    Mmcif,
    Gro,
    Xtc,
    H5md,
    Trr,
    Dcd,
    Netcdf,
    AmberPrmtop,
    #[serde(rename = "openmm_system_xml")]
    OpenMmSystemXml,
    GromacsTopology,
    CharmmPsf,
    ForceField,
    Sdf,
    Mol2,
}

impl From<MoleculeFormat> for ConversionFormat {
    fn from(value: MoleculeFormat) -> Self {
        match value {
            MoleculeFormat::Sdf => Self::Sdf,
            MoleculeFormat::Mol2 => Self::Mol2,
        }
    }
}

impl From<Format> for ConversionFormat {
    fn from(value: Format) -> Self {
        match value {
            Format::Xyz => Self::Xyz,
            Format::Pdb => Self::Pdb,
            Format::Mmcif => Self::Mmcif,
            Format::Gro => Self::Gro,
            Format::Xtc => Self::Xtc,
            Format::H5md => Self::H5md,
            Format::Trr => Self::Trr,
            Format::Dcd => Self::Dcd,
            Format::Netcdf => Self::Netcdf,
        }
    }
}

impl From<SystemFormat> for ConversionFormat {
    fn from(value: SystemFormat) -> Self {
        match value {
            SystemFormat::AmberPrmtopInpcrd => Self::AmberPrmtop,
            SystemFormat::OpenMmSystemXml => Self::OpenMmSystemXml,
            SystemFormat::GromacsTopology => Self::GromacsTopology,
            SystemFormat::CharmmPsf => Self::CharmmPsf,
            SystemFormat::ForceField => Self::ForceField,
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
pub struct MoleculeLibraryReport {
    pub input: String,
    pub format: MoleculeFormat,
    pub molecules: Vec<MoleculeSummary>,
}

#[derive(Debug, Serialize)]
pub struct MoleculeSummary {
    pub name: String,
    pub atoms: usize,
    pub bonds: usize,
    /// Missing when the file does not record formal charges.
    pub formal_charge: Option<f64>,
    pub partial_charge: Option<f64>,
    /// Names of the attached data items.
    pub data: Vec<String>,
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
    #[serde(skip_serializing_if = "Option::is_none")]
    pub selection: Option<SelectionReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub merge: Option<MergeReport>,
    /// Source index of every written atom, when the target needed another order.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub atom_order: Option<Vec<usize>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub geometry: Option<GeometryReport>,
}

/// Deviation from a reference, frame by frame.
#[derive(Debug, Serialize)]
pub struct RmsdReport {
    pub input: String,
    /// Missing when the first frame of the input is the reference.
    pub reference: Option<String>,
    pub atoms: usize,
    pub geometry: GeometryReport,
    pub values: Vec<RmsdValue>,
    pub warnings: Vec<String>,
}

#[derive(Debug, Serialize)]
pub struct RmsdValue {
    pub frame: u64,
    pub time_ps: Option<f64>,
    pub rmsd_nm: f64,
}

/// Which atoms were kept and what was cut away with the others.
#[derive(Debug, Serialize)]
pub struct SelectionReport {
    pub expression: String,
    pub vocabulary_version: u32,
    pub source_atoms: usize,
    pub selected_atoms: usize,
    /// Zero-based source index of every output atom. Written to the report
    /// file only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub atom_indexes: Option<Vec<usize>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dropped: Option<DroppedTerms>,
}

#[derive(Debug, Serialize)]
pub struct FieldHandling {
    pub field: String,
    pub action: String,
    pub detail: String,
}
