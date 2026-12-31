//! Molecule libraries: SDF/MOL and MOL2 records with their chemistry.

mod elements;
mod mol2;
mod sdf;

pub use mol2::{Mol2Reader, Mol2Writer};
pub use sdf::{SdfReader, SdfWriter};

use std::io::BufRead;
use std::path::Path;

use mol_core::{Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Structure};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum MoleculeFormat {
    Sdf,
    Mol2,
}

impl MoleculeFormat {
    pub fn from_path(path: &Path) -> Option<Self> {
        match path.extension()?.to_str()?.to_ascii_lowercase().as_str() {
            "sdf" | "sd" | "mol" => Some(Self::Sdf),
            "mol2" => Some(Self::Mol2),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Sdf => "SDF",
            Self::Mol2 => "MOL2",
        }
    }
}

/// Spin state of a radical center.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Radical {
    Singlet,
    Doublet,
    Triplet,
}

/// Drawn stereochemistry of a bond, seen from its first atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BondStereo {
    Up,
    Down,
    /// Undefined: a wavy single bond or a crossed double bond.
    Either,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct AtomChemistry {
    /// SYBYL or force-field type of a MOL2 atom.
    pub atom_type: Option<String>,
    pub partial_charge_e: Option<f64>,
    /// Mass number; `None` is the natural mixture.
    pub isotope: Option<u32>,
    pub radical: Option<Radical>,
    /// Stated valence, where the file overrides the usual one.
    pub valence: Option<u8>,
    /// Atom parity as stored; readers are free to ignore it.
    pub parity: Option<u8>,
    /// Reaction atom number.
    pub atom_map: Option<u32>,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct BondChemistry {
    /// Bond type of the file where [`mol_core::BondOrder`] cannot express it.
    pub source_type: Option<String>,
    pub stereo: Option<BondStereo>,
}

/// Named text attached to an SDF record.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DataItem {
    pub name: String,
    pub value: String,
}

/// Source lines that were kept but not interpreted.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RetainedText {
    /// Property code, block name, or section name.
    pub section: String,
    pub lines: Vec<String>,
}

/// One molecule of a library file.
#[derive(Debug, Clone, PartialEq)]
pub struct MoleculeRecord {
    pub source: MoleculeFormat,
    pub name: String,
    pub comment: String,
    pub structure: Structure,
    pub frame: Frame,
    /// One entry per atom of `structure`.
    pub atoms: Vec<AtomChemistry>,
    /// One entry per bond of `structure`.
    pub bonds: Vec<BondChemistry>,
    /// SDF chiral flag: the drawn stereo centers are absolute.
    pub chiral: bool,
    /// MOL2 molecule type, such as `SMALL`.
    pub molecule_type: Option<String>,
    /// MOL2 charge type, such as `GASTEIGER`.
    pub charge_type: Option<String>,
    pub data: Vec<DataItem>,
    pub retained: Vec<RetainedText>,
    pub warnings: Vec<String>,
}

impl MoleculeRecord {
    fn new(source: MoleculeFormat) -> Self {
        Self {
            source,
            name: String::new(),
            comment: String::new(),
            structure: Structure::new(),
            frame: Frame::empty(),
            atoms: Vec::new(),
            bonds: Vec::new(),
            chiral: false,
            molecule_type: None,
            charge_type: None,
            data: Vec::new(),
            retained: Vec::new(),
            warnings: Vec::new(),
        }
    }

    fn retain(&mut self, section: &str, line: &str) {
        if let Some(last) = self
            .retained
            .last_mut()
            .filter(|last| last.section == section)
        {
            last.lines.push(line.to_owned());
        } else {
            self.retained.push(RetainedText {
                section: section.to_owned(),
                lines: vec![line.to_owned()],
            });
        }
    }

    fn warn_about_retained(&mut self) {
        for section in &self.retained {
            self.warnings.push(format!(
                "{} was kept as text and not interpreted ({} line(s))",
                section.section,
                section.lines.len()
            ));
        }
    }

    pub fn validate(&self) -> MolResult<()> {
        self.structure.validate()?;
        self.frame.validate()?;
        if self.frame.particle_count() != self.structure.atoms.len()
            || self.atoms.len() != self.structure.atoms.len()
            || self.bonds.len() != self.structure.bonds.len()
        {
            return Err(MolError::invalid(
                "a molecule record needs coordinates and chemistry for every atom and bond",
            ));
        }
        Ok(())
    }

    /// What `target` cannot store of this record.
    pub fn losses(&self, target: MoleculeFormat) -> Vec<String> {
        let mut losses = Vec::new();
        let mut add = |present: bool, text: &str| {
            if present {
                losses.push(text.to_owned());
            }
        };
        let any = |test: fn(&AtomChemistry) -> bool| self.atoms.iter().any(test);
        match target {
            MoleculeFormat::Sdf => {
                add(
                    any(|atom| atom.partial_charge_e.is_some()),
                    "partial charges",
                );
                add(any(|atom| atom.atom_type.is_some()), "atom types");
                add(
                    self.structure
                        .atoms
                        .iter()
                        .any(|atom| atom.formal_charge.is_none()),
                    "unknown formal charges (SDF would state zero)",
                );
                add(
                    !self.structure.residues.is_empty(),
                    "atom names and residues",
                );
                add(self.frame.cell().is_some(), "the cell");
                add(
                    self.bonds.iter().any(|bond| {
                        bond.source_type
                            .as_deref()
                            .is_some_and(|kind| kind != sdf::DATIVE)
                    }),
                    "bond types that SDF does not have",
                );
            }
            MoleculeFormat::Mol2 => {
                add(
                    any(|atom| atom.atom_type.is_none()),
                    "missing SYBYL atom types (element symbols are written)",
                );
                add(any(|atom| atom.isotope.is_some()), "isotopes");
                add(any(|atom| atom.radical.is_some()), "radicals");
                add(any(|atom| atom.valence.is_some()), "stated valences");
                add(any(|atom| atom.atom_map.is_some()), "atom map numbers");
                add(
                    self.bonds.iter().any(|bond| bond.stereo.is_some()) || self.chiral,
                    "drawn stereochemistry",
                );
                add(
                    self.bonds
                        .iter()
                        .any(|bond| bond.source_type.as_deref() == Some(sdf::DATIVE)),
                    "dative bonds",
                );
                add(!self.data.is_empty(), "data items");
            }
        }
        if self.source != target {
            add(!self.retained.is_empty(), "uninterpreted source text");
        }
        losses
    }

    /// Fails when `target` cannot store the whole record and `allowed` is false.
    fn check_losses(&self, target: MoleculeFormat, allowed: bool) -> MolResult<Vec<String>> {
        self.validate()?;
        let losses = self.losses(target);
        if !allowed && !losses.is_empty() {
            return Err(MolError::unsupported(format!(
                "{} cannot store part of molecule \"{}\": {}",
                target.as_str(),
                self.name,
                losses.join(", ")
            )));
        }
        Ok(losses)
    }
}

/// Reads molecules one after another.
pub trait MoleculeReader {
    /// The next record, or `None` after the last.
    fn read_record(&mut self) -> MolResult<Option<MoleculeRecord>>;
}

pub trait MoleculeWriter {
    /// Writes one record and returns what it had to leave out.
    fn write_record(&mut self, record: &MoleculeRecord) -> MolResult<Vec<String>>;
    fn finish(&mut self) -> MolResult<()>;
}

#[derive(Debug, Clone, Copy, Default)]
pub struct MoleculeWriteOptions {
    /// Leave out what the format cannot store instead of failing.
    pub drop_unrepresentable: bool,
}

/// Lines with their numbers and one line of look-ahead.
struct Lines<R> {
    reader: R,
    number: usize,
    ahead: Option<String>,
}

impl<R: BufRead> Lines<R> {
    fn new(reader: R) -> Self {
        Self {
            reader,
            number: 0,
            ahead: None,
        }
    }

    fn next(&mut self) -> MolResult<Option<String>> {
        let line = match self.ahead.take() {
            Some(line) => Some(line),
            None => self.fetch()?,
        };
        if line.is_some() {
            self.number += 1;
        }
        Ok(line)
    }

    fn peek(&mut self) -> MolResult<Option<&str>> {
        if self.ahead.is_none() {
            self.ahead = self.fetch()?;
        }
        Ok(self.ahead.as_deref())
    }

    fn fetch(&mut self) -> MolResult<Option<String>> {
        let mut line = String::new();
        let count = self
            .reader
            .read_line(&mut line)
            .map_err(|error| MolError::io(format!("cannot read molecule file: {error}")))?;
        if count == 0 {
            return Ok(None);
        }
        line.truncate(line.trim_end_matches(['\r', '\n']).len());
        Ok(Some(line))
    }

    fn error(&self, message: impl Into<String>) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(DiagnosticCode::InvalidData, message)
                .with_text_position(self.number, 1),
        )
    }

    fn unsupported(&self, message: impl std::fmt::Display) -> MolError {
        MolError::unsupported(format!("line {}: {message}", self.number))
    }

    fn number<T: std::str::FromStr>(&self, text: &str, what: &str) -> MolResult<T> {
        text.trim()
            .parse()
            .map_err(|_| self.error(format!("invalid {what}: \"{}\"", text.trim())))
    }

    fn coordinate(&self, text: &str) -> MolResult<f64> {
        let value = self.number::<f64>(text, "coordinate")?;
        if value.is_finite() {
            Ok(value / 10.0)
        } else {
            Err(self.error("coordinates must be finite"))
        }
    }
}

/// Coordinates in angstrom.
fn angstrom(record: &MoleculeRecord, atom: usize) -> [f64; 3] {
    let positions = record.frame.positions();
    // Adding zero turns -0.0 into 0.0.
    std::array::from_fn(|axis| positions[3 * atom + axis] * 10.0 + 0.0)
}

/// Text for one line of a file that ends records and sections by lines.
fn single_line<'a>(text: &'a str, what: &str) -> MolResult<&'a str> {
    if text.contains(['\r', '\n']) {
        return Err(MolError::invalid(format!("{what} must fit on one line")));
    }
    Ok(text)
}
