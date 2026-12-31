//! What an assignment chose, and why.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TermKind {
    Bond,
    Angle,
    UreyBradley,
    ProperTorsion,
    PeriodicImproper,
    HarmonicImproper,
    Cmap,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ResidueAssignment {
    pub index: usize,
    pub name: String,
    pub number: Option<i32>,
    pub chain: Option<String>,
    pub template: String,
    pub source: String,
    /// Every template that fits; more than one means they were compared.
    pub candidates: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AtomAssignment {
    pub index: usize,
    pub name: String,
    pub residue: usize,
    /// Name of the atom in the template of its residue; empty without templates.
    pub template_atom: String,
    pub atom_type: String,
    pub mass_da: f64,
    pub charge_e: f64,
    pub sigma_nm: f64,
    pub epsilon_kj_per_mol: f64,
    pub type_source: String,
    pub nonbonded_source: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RuleCandidate {
    pub source: String,
    pub wildcard: bool,
    pub selected: bool,
}

/// Rules of equal priority that match the same atom types with different
/// parameters.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RuleConflict {
    pub kind: TermKind,
    pub types: Vec<String>,
    /// First atoms the conflict affects.
    pub atoms: Vec<usize>,
    pub occurrences: usize,
    pub candidates: Vec<RuleCandidate>,
}

/// Bonded atoms for which the force field has no rule.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MissingParameters {
    pub kind: TermKind,
    pub types: Vec<String>,
    /// First atoms without a rule.
    pub atoms: Vec<usize>,
    pub occurrences: usize,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct AssignmentReport {
    pub residues: Vec<ResidueAssignment>,
    pub atoms: Vec<AtomAssignment>,
    /// Number of assigned terms per kind.
    pub terms: BTreeMap<TermKind, usize>,
    pub conflicts: Vec<RuleConflict>,
    pub missing: Vec<MissingParameters>,
    pub total_charge_e: f64,
    pub warnings: Vec<String>,
}
