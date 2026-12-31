//! Strict semantic conversion planning for molecular system formats.

mod planner;

use std::collections::BTreeSet;
use std::path::Path;

use mol_core::{Cell, Frame, MolResult, Structure};
use mol_model::{Hamiltonian, Topology};
use serde::{Deserialize, Serialize};

pub use planner::ConversionPlanner;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SystemFormat {
    GromacsTopology,
    OpenMmSystemXml,
    AmberPrmtopInpcrd,
    CharmmPsf,
    /// Parameters assigned from a force field; never read from or written to a file.
    ForceField,
}

impl SystemFormat {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::GromacsTopology => "gromacs_topology",
            Self::OpenMmSystemXml => "openmm_system_xml",
            Self::AmberPrmtopInpcrd => "amber_prmtop_inpcrd",
            Self::CharmmPsf => "charmm_psf",
            Self::ForceField => "force_field",
        }
    }

    pub const fn reader_implemented(self) -> bool {
        !matches!(self, Self::ForceField)
    }

    pub const fn writer_implemented(self) -> bool {
        matches!(
            self,
            Self::GromacsTopology | Self::OpenMmSystemXml | Self::AmberPrmtopInpcrd
        )
    }

    pub fn from_extension(extension: &str) -> Option<Self> {
        match extension
            .trim_start_matches('.')
            .to_ascii_lowercase()
            .as_str()
        {
            "prmtop" | "parm7" => Some(Self::AmberPrmtopInpcrd),
            "xml" => Some(Self::OpenMmSystemXml),
            "top" | "itp" => Some(Self::GromacsTopology),
            "psf" => Some(Self::CharmmPsf),
            _ => None,
        }
    }

    pub fn from_path(path: impl AsRef<Path>) -> Option<Self> {
        path.as_ref()
            .extension()
            .and_then(|value| value.to_str())
            .and_then(Self::from_extension)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LossKind {
    StructuralMetadata,
    FormalCharges,
    BondOrders,
    DihedralKind,
    Constraints,
    VirtualSites,
    RunSettings,
    UnknownRunSettings,
    NonbondedCombinationRule,
    NonbondedScaling,
    TopologyClassification,
    CellOrientation,
    CoordinateMetadata,
    Coordinates,
    PositionRestraints,
}

impl LossKind {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::StructuralMetadata => "structural-metadata",
            Self::FormalCharges => "formal-charges",
            Self::BondOrders => "bond-orders",
            Self::DihedralKind => "dihedral-kind",
            Self::Constraints => "constraints",
            Self::VirtualSites => "virtual-sites",
            Self::RunSettings => "run-settings",
            Self::UnknownRunSettings => "unknown-run-settings",
            Self::NonbondedCombinationRule => "nonbonded-combination-rule",
            Self::NonbondedScaling => "nonbonded-scaling",
            Self::TopologyClassification => "topology-classification",
            Self::CellOrientation => "cell-orientation",
            Self::CoordinateMetadata => "coordinate-metadata",
            Self::Coordinates => "coordinates",
            Self::PositionRestraints => "position-restraints",
        }
    }
}

impl std::str::FromStr for LossKind {
    type Err = String;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "structural-metadata" => Ok(Self::StructuralMetadata),
            "formal-charges" => Ok(Self::FormalCharges),
            "bond-orders" => Ok(Self::BondOrders),
            "dihedral-kind" => Ok(Self::DihedralKind),
            "constraints" => Ok(Self::Constraints),
            "virtual-sites" => Ok(Self::VirtualSites),
            "run-settings" => Ok(Self::RunSettings),
            "unknown-run-settings" => Ok(Self::UnknownRunSettings),
            "nonbonded-combination-rule" => Ok(Self::NonbondedCombinationRule),
            "nonbonded-scaling" => Ok(Self::NonbondedScaling),
            "topology-classification" => Ok(Self::TopologyClassification),
            "cell-orientation" => Ok(Self::CellOrientation),
            "coordinate-metadata" => Ok(Self::CoordinateMetadata),
            "coordinates" => Ok(Self::Coordinates),
            "position-restraints" => Ok(Self::PositionRestraints),
            _ => Err(format!("unknown loss kind {value}")),
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConversionPolicy {
    pub approved_losses: BTreeSet<LossKind>,
}

impl ConversionPolicy {
    pub fn allow_loss(mut self, kind: LossKind) -> Self {
        self.approved_losses.insert(kind);
        self
    }

    pub fn allow_losses(mut self, kinds: impl IntoIterator<Item = LossKind>) -> Self {
        self.approved_losses.extend(kinds);
        self
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConversionRequest {
    pub source: SystemFormat,
    pub target: SystemFormat,
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub cell: Option<Cell>,
    pub coordinates: Option<Frame>,
    /// Whether coordinates are preserved in a separate output file.
    #[serde(default)]
    pub coordinates_preserved_separately: bool,
    pub policy: ConversionPolicy,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PlanStatus {
    Ready,
    ReadyWithApprovedLosses,
    Blocked,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Equivalence {
    Exact,
    Approximate,
    NotEstablished,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ImplementationStatus {
    pub reader_implemented: bool,
    pub writer_implemented: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Mapping {
    pub source_field: String,
    pub target_field: String,
    pub count: usize,
    pub detail: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct UnitChange {
    pub field: String,
    pub source_unit: String,
    pub target_unit: String,
    pub formula: String,
    pub affected: usize,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FieldLoss {
    pub kind: LossKind,
    pub field: String,
    pub detail: String,
    pub affected: usize,
    pub approved: bool,
    pub alternative: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PlanIssue {
    pub code: String,
    pub message: String,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConversionSummary {
    pub atoms: usize,
    pub residues: usize,
    pub chains: usize,
    pub bonds: usize,
    pub angles: usize,
    pub dihedrals: usize,
    pub exclusions: usize,
    pub exceptions: usize,
    pub constraints: usize,
    pub virtual_sites: usize,
    pub bond_terms: usize,
    pub angle_terms: usize,
    #[serde(default)]
    pub urey_bradley_terms: usize,
    #[serde(default)]
    pub improper_harmonic_terms: usize,
    pub dihedral_terms: usize,
    #[serde(default)]
    pub ryckaert_bellemans_terms: usize,
    #[serde(default)]
    pub tabulated_dihedral_terms: usize,
    #[serde(default)]
    pub position_restraint_terms: usize,
    pub lj_terms: usize,
    /// Explicit LJ126 and Coulomb terms, such as 1-4 exceptions.
    pub coulomb_terms: usize,
    #[serde(default)]
    pub cmap_terms: usize,
    /// Atoms with pairwise nonbonded parameters.
    #[serde(default)]
    pub pairwise_atoms: usize,
    /// Entries in the pairwise Lennard-Jones type table.
    #[serde(default)]
    pub lj_type_pairs: usize,
    pub has_cell: bool,
    pub has_coordinates: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConversionPlan {
    pub source: SystemFormat,
    pub target: SystemFormat,
    pub status: PlanStatus,
    pub equivalence: Equivalence,
    pub execution_ready: bool,
    pub implementation: ImplementationStatus,
    pub mappings: Vec<Mapping>,
    pub unit_changes: Vec<UnitChange>,
    pub losses: Vec<FieldLoss>,
    pub warnings: Vec<PlanIssue>,
    pub blockers: Vec<PlanIssue>,
    pub summary: ConversionSummary,
}

impl ConversionPlan {
    pub(crate) fn new(source: SystemFormat, target: SystemFormat) -> Self {
        Self {
            source,
            target,
            status: PlanStatus::Blocked,
            equivalence: Equivalence::NotEstablished,
            execution_ready: false,
            implementation: ImplementationStatus {
                reader_implemented: target.reader_implemented(),
                writer_implemented: target.writer_implemented(),
            },
            mappings: Vec::new(),
            unit_changes: Vec::new(),
            losses: Vec::new(),
            warnings: Vec::new(),
            blockers: Vec::new(),
            summary: ConversionSummary::default(),
        }
    }

    pub(crate) fn finish(&mut self) {
        if !self.blockers.is_empty() {
            self.status = PlanStatus::Blocked;
            self.equivalence = Equivalence::NotEstablished;
        } else if self.losses.is_empty() {
            self.status = PlanStatus::Ready;
            self.equivalence = Equivalence::Exact;
        } else {
            self.status = PlanStatus::ReadyWithApprovedLosses;
            self.equivalence = Equivalence::Approximate;
        }
        self.execution_ready = self.implementation.writer_implemented && self.blockers.is_empty();
    }
}

pub type ConversionResult<T> = MolResult<T>;
