//! Versioned residue-name vocabulary behind selection classes.
//!
//! Any change to these lists changes what a selection means, so it must come
//! with a new [`SELECTION_VOCABULARY_VERSION`].

use serde::{Deserialize, Serialize};

pub const SELECTION_VOCABULARY_VERSION: u32 = 2;

/// Named groups of atoms decided by residue and atom names.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SelectionClass {
    All,
    None,
    /// Amino acids, their protonation variants, and terminal caps.
    Protein,
    Nucleic,
    Water,
    /// Monatomic ions.
    Ion,
    /// Protein atoms named N, CA, C, or O.
    Backbone,
}

impl SelectionClass {
    pub const ALL: [Self; 7] = [
        Self::All,
        Self::None,
        Self::Protein,
        Self::Nucleic,
        Self::Water,
        Self::Ion,
        Self::Backbone,
    ];

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::All => "all",
            Self::None => "none",
            Self::Protein => "protein",
            Self::Nucleic => "nucleic",
            Self::Water => "water",
            Self::Ion => "ion",
            Self::Backbone => "backbone",
        }
    }

    pub(crate) fn from_word(word: &str) -> Option<Self> {
        Self::ALL
            .into_iter()
            .find(|class| word.eq_ignore_ascii_case(class.as_str()))
    }

    /// Residue names are compared without regard to ASCII case.
    pub(crate) fn contains(self, atom_name: &str, residue_name: &str) -> bool {
        let residue = residue_name.to_ascii_uppercase();
        let residue = residue.as_str();
        match self {
            Self::All => true,
            Self::None => false,
            Self::Protein => is_protein(residue),
            Self::Nucleic => is_nucleic(residue),
            Self::Water => WATER.contains(&residue),
            Self::Ion => ION.contains(&residue),
            Self::Backbone => is_protein(residue) && matches!(atom_name, "N" | "CA" | "C" | "O"),
        }
    }

    pub(crate) const fn needs_residue_name(self) -> bool {
        !matches!(self, Self::All | Self::None)
    }
}

const AMINO_ACIDS: [&str; 20] = [
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
    "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
];

const PROTEIN_VARIANTS: [&str; 27] = [
    // Protonation and disulfide variants of AMBER, CHARMM, and GROMACS.
    "ASH", "GLH", "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "LYN", "ARN", "ASPH",
    "GLUH", "LYSH", "HISD", "HISE", "HISH", "CYS2", // Modified amino acids.
    "MSE", "SEC", "PYL", "HYP", // Terminal caps.
    "ACE", "NME", "NMA", "NH2",
];

const NUCLEOTIDES: [&str; 14] = [
    "A", "C", "G", "U", "DA", "DC", "DG", "DT", "DU", "RA", "RC", "RG", "RU", "DI",
];

const NUCLEOTIDE_NAMES: [&str; 5] = ["ADE", "CYT", "GUA", "THY", "URA"];

const WATER: [&str; 13] = [
    "HOH", "WAT", "SOL", "H2O", "DOD", "TIP", "TIP3", "TIP4", "TIP5", "TP3", "TP4", "SPC", "OPC",
];

const ION: [&str; 48] = [
    "LI", "LI+", "LIT", "NA", "NA+", "SOD", "K", "K+", "POT", "RB", "RB+", "RUB", "CS", "CS+",
    "CES", "F", "F-", "CL", "CL-", "CLA", "BR", "BR-", "IOD", "I-", "MG", "MG2", "MG2+", "CA",
    "CA2+", "CAL", "BA", "BAR", "SR", "ZN", "ZN2", "ZN2+", "MN", "FE", "FE2", "CU", "CU1", "NI",
    "CO", "CD", "CD2", "HG", "AG", "AL",
];

fn is_protein(residue: &str) -> bool {
    if AMINO_ACIDS.contains(&residue) || PROTEIN_VARIANTS.contains(&residue) {
        return true;
    }
    // AMBER force fields prefix terminal residues, as in NALA and CGLY.
    residue.len() == 4
        && residue
            .strip_prefix(['N', 'C'])
            .is_some_and(|name| AMINO_ACIDS.contains(&name) || PROTEIN_VARIANTS.contains(&name))
}

fn is_nucleic(residue: &str) -> bool {
    if NUCLEOTIDES.contains(&residue) || NUCLEOTIDE_NAMES.contains(&residue) {
        return true;
    }
    // AMBER marks 5' and 3' ends and isolated nucleosides, as in DA5 and G3.
    residue
        .strip_suffix(['5', '3', 'N'])
        .is_some_and(|name| NUCLEOTIDES.contains(&name))
}
