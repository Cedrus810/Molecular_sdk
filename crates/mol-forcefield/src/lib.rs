//! Force-field libraries: explicit atom types, residue templates, patches, and
//! the rules that turn a structure into a parameterized system.
//!
//! [`ForceField`] finds parameters through residue templates and atom types,
//! [`SmirnoffForceField`] through SMARTS patterns. The crate reads no files;
//! `mol-io` fills both from XML.

#![cfg_attr(test, allow(clippy::unwrap_used, clippy::expect_used))]

mod assign;
mod chemistry;
mod graph;
mod model;
mod patch;
mod report;
mod rules;
mod smarts;
mod smirnoff;
mod system;
mod template;

pub use assign::{AssignOptions, Assignment};
pub use model::{
    AngleParameters, AtomType, BondParameters, CmapParameters, ForceField, HarmonicImproper,
    ImproperOrder, LjTable, NbfixParameters, NonbondedParameters, Patch, PatchAtom,
    PeriodicImproper, PeriodicTorsion, ResidueTemplate, Rule, RuleSource, TemplateAtom,
    TemplateSite, TorsionComponent, TypeSelector, UreyBradleyParameters,
};
pub use report::{
    AssignmentReport, AtomAssignment, MissingParameters, ResidueAssignment, RuleCandidate,
    RuleConflict, TermKind,
};
pub use smarts::Pattern;
pub use smirnoff::{
    EnvironmentOptions, EnvironmentRule, LjAtomParameters, SmirnoffForceField, SmirnoffSite,
    SmirnoffSiteKind,
};
