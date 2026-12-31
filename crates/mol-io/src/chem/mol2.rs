//! Tripos MOL2 files.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::{BufRead, Write};

use mol_core::{
    BondOrder, Cell, Frame, MolError, MolResult, NewAtom, Periodicity, StructureBuilder,
};

use super::elements::symbol;
use super::{
    angstrom, single_line, AtomChemistry, BondChemistry, Lines, MoleculeFormat, MoleculeReader,
    MoleculeRecord, MoleculeWriteOptions, MoleculeWriter, RetainedText,
};
use crate::amber::cell_from_lengths_angles;

const TAG: &str = "@<TRIPOS>";
/// Placeholder for a field without a value.
const EMPTY: &str = "****";

/// Streams the molecules of a MOL2 file.
#[derive(Debug)]
pub struct Mol2Reader<R> {
    lines: Lines<R>,
}

struct AtomRow {
    name: String,
    position: [f64; 3],
    atom_type: String,
    substructure: Option<(i64, String)>,
    charge: Option<f64>,
}

#[derive(Default)]
struct Substructure {
    name: String,
    chain: Option<String>,
    residue_type: Option<String>,
}

impl<R: BufRead> Mol2Reader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            lines: Lines::new(reader),
        }
    }

    /// Next line of the current section, without comments and joined where a
    /// backslash continues it.
    fn row(&mut self) -> MolResult<Option<String>> {
        let mut row = String::new();
        loop {
            if row.is_empty() && self.lines.peek()?.is_none_or(|line| line.starts_with(TAG)) {
                return Ok(None);
            }
            let Some(line) = self.lines.next()? else {
                return Err(self.lines.error("the file ends inside a continued line"));
            };
            if row.is_empty() && (line.starts_with('#') || line.trim().is_empty()) {
                continue;
            }
            match line.trim_end().strip_suffix('\\') {
                Some(part) => {
                    row.push_str(part);
                    row.push(' ');
                }
                None => {
                    row.push_str(&line);
                    return Ok(Some(row));
                }
            }
        }
    }

    /// Reads the section after `@<TRIPOS>MOLECULE` and returns its counts.
    fn molecule(&mut self, record: &mut MoleculeRecord) -> MolResult<[usize; 2]> {
        // These lines count by position, so blank ones matter.
        let mut lines = Vec::new();
        while self
            .lines
            .peek()?
            .is_some_and(|line| !line.starts_with(TAG))
        {
            if let Some(line) = self.lines.next()? {
                if !line.starts_with('#') {
                    lines.push(line);
                }
            }
        }
        if lines.len() < 4 {
            return Err(self.lines.error("the MOLECULE section is too short"));
        }
        record.name = lines[0].trim().to_owned();
        if record.name == EMPTY {
            record.name.clear();
        }
        record.molecule_type = Some(lines[2].trim().to_owned());
        record.charge_type = Some(lines[3].trim().to_owned());
        if let Some(status) = lines.get(4).filter(|line| !line.trim().is_empty()) {
            record.retain(STATUS_BITS, status);
        }
        record.comment = lines
            .get(5)
            .map_or_else(String::new, |line| line.trim().to_owned());
        let mut counts = lines[1].split_whitespace();
        let mut count = |what| {
            counts
                .next()
                .map_or(Ok(0), |text| self.lines.number::<usize>(text, what))
        };
        Ok([count("atom count")?, count("bond count")?])
    }

    fn atom(&self, row: &str, with_charges: bool) -> MolResult<(i64, AtomRow)> {
        let words = row.split_whitespace().collect::<Vec<_>>();
        if words.len() < 6 {
            return Err(self.lines.error("the ATOM line is too short"));
        }
        let mut position = [0.0; 3];
        for (axis, value) in position.iter_mut().enumerate() {
            *value = self.lines.coordinate(words[2 + axis])?;
        }
        let substructure = words
            .get(6)
            .map(|id| {
                let name = words.get(7).copied().unwrap_or(EMPTY);
                Ok::<_, MolError>((
                    self.lines.number::<i64>(id, "substructure number")?,
                    name.to_owned(),
                ))
            })
            .transpose()?;
        let charge = words
            .get(8)
            .filter(|text| with_charges && **text != EMPTY)
            .map(|text| self.lines.number::<f64>(text, "atomic charge"))
            .transpose()?;
        if charge.is_some_and(|charge| !charge.is_finite()) {
            return Err(self.lines.error("atomic charges must be finite"));
        }
        Ok((
            self.lines.number(words[0], "atom number")?,
            AtomRow {
                name: words[1].to_owned(),
                position,
                atom_type: words[5].to_owned(),
                substructure,
                charge,
            },
        ))
    }

    fn bond(&self, row: &str) -> MolResult<([i64; 2], BondOrder, BondChemistry)> {
        let words = row.split_whitespace().collect::<Vec<_>>();
        if words.len() < 4 {
            return Err(self.lines.error("the BOND line is too short"));
        }
        let ends = [
            self.lines.number(words[1], "atom number")?,
            self.lines.number(words[2], "atom number")?,
        ];
        let kind = words[3].to_ascii_lowercase();
        let (order, kept) = match kind.as_str() {
            "1" => (BondOrder::Single, false),
            "2" => (BondOrder::Double, false),
            "3" => (BondOrder::Triple, false),
            "ar" => (BondOrder::Aromatic, false),
            "am" => (BondOrder::Single, true),
            "un" => (BondOrder::Unknown, false),
            "du" => (BondOrder::Unknown, true),
            _ => {
                return Err(self
                    .lines
                    .unsupported(format!("bond type {} is not a bond", words[3])))
            }
        };
        Ok((
            ends,
            order,
            BondChemistry {
                source_type: kept.then_some(kind),
                stereo: None,
            },
        ))
    }

    fn cell(&self, row: &str, record: &mut MoleculeRecord) -> MolResult<Cell> {
        let words = row.split_whitespace().collect::<Vec<_>>();
        if words.len() < 6 {
            return Err(self.lines.error("the CRYSIN line is too short"));
        }
        let mut values = [0.0; 6];
        for (value, text) in values.iter_mut().zip(&words) {
            *value = self.lines.number(text, "cell parameter")?;
        }
        if words.len() > 6 && words[6] != "1" {
            record.warnings.push(format!(
                "space group {} was not applied; the atoms are those of the file",
                words[6]
            ));
        }
        cell_from_lengths_angles(
            [values[0], values[1], values[2]].map(|value| value / 10.0),
            [values[3], values[4], values[5]].map(f64::to_radians),
        )
        .map_err(|error| self.lines.error(error.to_string()))
    }

    /// Formal charges, as Open Babel stores them.
    fn attributes(&mut self) -> MolResult<Vec<(i64, i32)>> {
        let mut charges = Vec::new();
        while let Some(row) = self.row()? {
            let words = row.split_whitespace().collect::<Vec<_>>();
            let [atom, count] = words[..] else {
                return Err(self
                    .lines
                    .error("expected an atom number and an attribute count"));
            };
            let atom = self.lines.number(atom, "atom number")?;
            for _ in 0..self.lines.number::<usize>(count, "attribute count")? {
                let Some(row) = self.row()? else {
                    return Err(self.lines.error("an atom attribute is missing"));
                };
                match row.split_whitespace().collect::<Vec<_>>()[..] {
                    ["charge", value] => {
                        charges.push((atom, self.lines.number(value, "formal charge")?));
                    }
                    _ => return Err(self.lines.unsupported(format!("atom attribute \"{row}\""))),
                }
            }
        }
        Ok(charges)
    }
}

/// Element of a SYBYL or GAFF atom type. `None` when the type leaves it open.
fn element_of_type(atom_type: &str) -> Option<&'static str> {
    let stem = atom_type.split('.').next().unwrap_or(atom_type);
    if atom_type.contains('.') || symbol(atom_type).is_some() {
        return symbol(stem);
    }
    // GAFF types are lower case and at most three characters.
    if !atom_type.starts_with(|first: char| first.is_ascii_lowercase()) || atom_type.len() > 3 {
        return None;
    }
    match atom_type {
        _ if atom_type.starts_with("cl") => Some("Cl"),
        _ if atom_type.starts_with("br") => Some("Br"),
        _ => match atom_type.as_bytes()[0] {
            b'h' => Some("H"),
            b'c' => Some("C"),
            b'n' => Some("N"),
            b'o' => Some("O"),
            b'f' => Some("F"),
            b'p' => Some("P"),
            b's' => Some("S"),
            b'i' => Some("I"),
            _ => None,
        },
    }
}

/// Dummy atoms and lone pairs, which have no element by design.
fn is_dummy(atom_type: &str) -> bool {
    matches!(atom_type, "Du" | "Du.C" | "LP")
}

/// Splits a name such as `ALA12` when `residue_type` is `ALA`.
fn residue_identity(id: i64, substructure: &Substructure) -> (String, Option<i32>) {
    let number = i32::try_from(id).ok();
    let Some(kind) = &substructure.residue_type else {
        return (substructure.name.clone(), number);
    };
    match substructure
        .name
        .strip_prefix(kind.as_str())
        .map(str::parse::<i32>)
    {
        Some(Ok(number)) => (kind.clone(), Some(number)),
        _ if substructure.name == *kind => (kind.clone(), number),
        _ => (substructure.name.clone(), number),
    }
}

impl<R: BufRead> MoleculeReader for Mol2Reader<R> {
    fn read_record(&mut self) -> MolResult<Option<MoleculeRecord>> {
        loop {
            match self.lines.next()? {
                None => return Ok(None),
                Some(line) if line.trim_end() == "@<TRIPOS>MOLECULE" => break,
                Some(line) if line.trim().is_empty() || line.starts_with('#') => {}
                Some(_) => return Err(self.lines.error("expected @<TRIPOS>MOLECULE")),
            }
        }
        let mut record = MoleculeRecord::new(MoleculeFormat::Mol2);
        let [atom_count, bond_count] = self.molecule(&mut record)?;
        let with_charges = record.charge_type.as_deref() != Some("NO_CHARGES");
        let mut atoms = Vec::new();
        let mut bonds = Vec::new();
        let mut substructures = BTreeMap::<i64, Substructure>::new();
        let mut formal_charges = None;
        let mut cell = None;
        while let Some(line) = self.lines.peek()?.map(|line| line.trim_end().to_owned()) {
            if line == "@<TRIPOS>MOLECULE" {
                break;
            }
            self.lines.next()?;
            let section = line.strip_prefix(TAG).unwrap_or(&line);
            match section {
                "ATOM" => {
                    while let Some(row) = self.row()? {
                        atoms.push(self.atom(&row, with_charges)?);
                    }
                }
                "BOND" => {
                    while let Some(row) = self.row()? {
                        bonds.push(self.bond(&row)?);
                    }
                }
                "SUBSTRUCTURE" => {
                    while let Some(row) = self.row()? {
                        let words = row.split_whitespace().collect::<Vec<_>>();
                        if words.len() < 3 {
                            return Err(self.lines.error("the SUBSTRUCTURE line is too short"));
                        }
                        let field = |index: usize| {
                            words
                                .get(index)
                                .filter(|text| **text != EMPTY)
                                .map(|text| (*text).to_owned())
                        };
                        substructures.insert(
                            self.lines.number(words[0], "substructure number")?,
                            Substructure {
                                name: words[1].to_owned(),
                                chain: field(5),
                                residue_type: field(6),
                            },
                        );
                    }
                }
                "UNITY_ATOM_ATTR" => formal_charges = Some(self.attributes()?),
                "CRYSIN" => {
                    let Some(row) = self.row()? else {
                        return Err(self.lines.error("the CRYSIN section is empty"));
                    };
                    cell = Some(self.cell(&row, &mut record)?);
                }
                _ => {
                    let mut lines = Vec::new();
                    while self
                        .lines
                        .peek()?
                        .is_some_and(|line| !line.starts_with(TAG))
                    {
                        lines.extend(self.lines.next()?);
                    }
                    // Blank lines at the end only separate sections.
                    while lines.last().is_some_and(|line| line.trim().is_empty()) {
                        lines.pop();
                    }
                    record.retained.push(RetainedText {
                        section: section.to_owned(),
                        lines,
                    });
                }
            }
        }
        if atoms.len() != atom_count || bonds.len() != bond_count {
            return Err(self.lines.error(format!(
                "molecule \"{}\" states {atom_count} atoms and {bond_count} bonds but holds {} and {}",
                record.name,
                atoms.len(),
                bonds.len()
            )));
        }

        let mut structure = StructureBuilder::new();
        let mut chains = HashMap::new();
        let mut residues = HashMap::new();
        let mut residue_numbers = HashSet::new();
        let mut ids = HashMap::new();
        let mut positions = Vec::with_capacity(3 * atoms.len());
        let mut unknown = Vec::new();
        for (number, row) in &atoms {
            let element = element_of_type(&row.atom_type);
            if element.is_none() && !is_dummy(&row.atom_type) {
                unknown.push(format!("{} ({})", row.name, row.atom_type));
            }
            let mut atom = NewAtom::new(row.name.clone());
            atom.element = element.map(str::to_owned);
            if formal_charges.is_some() {
                atom.formal_charge = Some(0.0);
            }
            if let Some((id, name)) = &row.substructure {
                let stated = substructures.entry(*id).or_insert_with(|| Substructure {
                    name: name.clone(),
                    ..Substructure::default()
                });
                let residue = match residues.get(id) {
                    Some(residue) => *residue,
                    None => {
                        let chain = match &stated.chain {
                            None => None,
                            Some(name) => Some(match chains.get(name) {
                                Some(chain) => *chain,
                                None => {
                                    let chain = structure.add_chain(name.clone(), None)?;
                                    chains.insert(name.clone(), chain);
                                    chain
                                }
                            }),
                        };
                        let (name, number) = residue_identity(*id, stated);
                        // Files without chain names can repeat numbers.
                        let number =
                            number.filter(|number| residue_numbers.insert((chain, *number)));
                        let residue = (structure.add_residue(name, number, chain)?, chain);
                        residues.insert(*id, residue);
                        residue
                    }
                };
                atom = atom.with_residue(residue.0, residue.1);
            }
            let id = structure.add_atom(atom)?;
            if ids.insert(*number, id).is_some() {
                return Err(self
                    .lines
                    .error(format!("atom number {number} is repeated")));
            }
            positions.extend(row.position);
            record.atoms.push(AtomChemistry {
                atom_type: Some(row.atom_type.clone()),
                partial_charge_e: row.charge,
                ..AtomChemistry::default()
            });
        }
        let find = |number: &i64| {
            ids.get(number).copied().ok_or_else(|| {
                self.lines
                    .error(format!("molecule \"{}\" has no atom {number}", record.name))
            })
        };
        for (ends, order, chemistry) in bonds {
            structure.add_bond(find(&ends[0])?, find(&ends[1])?, order)?;
            record.bonds.push(chemistry);
        }
        let mut structure = structure.build();
        for (number, charge) in formal_charges.into_iter().flatten() {
            structure.atoms[find(&number)?.index()].formal_charge = Some(f64::from(charge));
        }
        let mut frame = Frame::with_particle_count(atoms.len())?;
        frame.set_positions(positions)?;
        frame.set_cell(cell)?;
        record.structure = structure;
        record.frame = frame;
        if !unknown.is_empty() {
            record.warnings.push(format!(
                "the atom types do not tell the element of {}",
                unknown.join(", ")
            ));
        }
        record.warn_about_retained();
        record.validate()?;
        Ok(Some(record))
    }
}

#[derive(Debug)]
pub struct Mol2Writer<W> {
    writer: W,
    options: MoleculeWriteOptions,
}

impl<W: Write> Mol2Writer<W> {
    pub fn new(writer: W, options: MoleculeWriteOptions) -> Self {
        Self { writer, options }
    }

    pub fn into_inner(self) -> W {
        self.writer
    }
}

/// A field that whitespace ends.
fn word<'a>(text: &'a str, what: &str) -> MolResult<&'a str> {
    if text.is_empty() || text.contains(char::is_whitespace) {
        return Err(MolError::unsupported(format!(
            "MOL2 cannot store the {what} \"{text}\""
        )));
    }
    Ok(text)
}

/// Line of the MOLECULE section, which has no place for an empty value.
fn or_empty(text: &str) -> &str {
    if text.is_empty() {
        EMPTY
    } else {
        text
    }
}

fn write_text(record: &MoleculeRecord) -> MolResult<String> {
    let structure = &record.structure;
    let mut text = String::new();
    let has_charges = record
        .atoms
        .iter()
        .any(|atom| atom.partial_charge_e.is_some());
    let charge_type = match record.charge_type.as_deref() {
        Some(kind) if has_charges || kind == "NO_CHARGES" => kind,
        _ if has_charges => "USER_CHARGES",
        _ => "NO_CHARGES",
    };
    let status = record
        .retained
        .iter()
        .find(|text| text.section == STATUS_BITS)
        .and_then(|text| text.lines.first())
        .map_or("", String::as_str);
    let _ = writeln!(
        text,
        "{TAG}MOLECULE\n{}\n{} {} {} 0 0\n{}\n{charge_type}\n{status}\n{}",
        or_empty(single_line(&record.name, "a molecule name")?),
        structure.atoms.len(),
        structure.bonds.len(),
        structure.residues.len(),
        record.molecule_type.as_deref().unwrap_or("SMALL"),
        single_line(&record.comment, "a molecule comment")?
    );

    let _ = writeln!(text, "{TAG}ATOM");
    let mut element_counts = HashMap::<&str, usize>::new();
    for (index, atom) in structure.atoms.iter().enumerate() {
        let chemistry = &record.atoms[index];
        let element = atom.element.as_deref().and_then(symbol);
        // SDF atoms are named by their element alone.
        let name = match element {
            Some(element) if atom.name == element && atom.residue.is_none() => {
                let count = element_counts.entry(element).or_insert(0);
                *count += 1;
                format!("{element}{count}")
            }
            _ => word(&atom.name, "atom name")?.to_owned(),
        };
        let kind = match (&chemistry.atom_type, element) {
            (Some(kind), _) => word(kind, "atom type")?,
            (None, Some(element)) => element,
            (None, None) => {
                return Err(MolError::unsupported(format!(
                    "MOL2 needs a type or an element for atom {} ({})",
                    index + 1,
                    atom.name
                )))
            }
        };
        let [x, y, z] = angstrom(record, index);
        let _ = write!(
            text,
            "{:7} {name:<8} {x:10.4} {y:10.4} {z:10.4} {kind:<6}",
            index + 1
        );
        match (atom.residue, chemistry.partial_charge_e) {
            (Some(residue), charge) => {
                let _ = write!(
                    text,
                    " {:5} {:<8}",
                    residue.index() + 1,
                    substructure_name(record, residue.index())?
                );
                if let Some(charge) = charge {
                    let _ = write!(text, " {charge:10.6}");
                }
            }
            (None, Some(charge)) => {
                let _ = write!(text, "     1 {EMPTY}     {charge:10.6}");
            }
            (None, None) => {}
        }
        text.push('\n');
    }

    let _ = writeln!(text, "{TAG}BOND");
    for (index, bond) in structure.bonds.iter().enumerate() {
        let kind = match (record.bonds[index].source_type.as_deref(), bond.order) {
            (Some(kind @ ("am" | "du")), _) => kind,
            (_, BondOrder::Single) => "1",
            (_, BondOrder::Double) => "2",
            (_, BondOrder::Triple) => "3",
            (_, BondOrder::Aromatic) => "ar",
            (_, BondOrder::Unknown) => "un",
        };
        let _ = writeln!(
            text,
            "{:6} {:5} {:5} {kind}",
            index + 1,
            bond.first.index() + 1,
            bond.second.index() + 1
        );
    }

    if !structure.residues.is_empty() {
        let _ = writeln!(text, "{TAG}SUBSTRUCTURE");
        for (index, residue) in structure.residues.iter().enumerate() {
            let root = structure
                .atoms
                .iter()
                .position(|atom| atom.residue == Some(residue.id))
                .map_or(1, |atom| atom + 1);
            let chain = residue
                .chain
                .map(|chain| structure.chains[chain.index()].name.as_str())
                .filter(|name| !name.trim().is_empty())
                .unwrap_or(EMPTY);
            let _ = writeln!(
                text,
                "{:6} {:<8} {root:5} RESIDUE 0 {} {}",
                index + 1,
                substructure_name(record, index)?,
                word(chain, "chain name")?,
                word(&residue.name, "residue name")?
            );
        }
    }

    let charged = structure
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            atom.formal_charge
                .filter(|charge| *charge != 0.0)
                .map(|charge| (index, charge))
        })
        .collect::<Vec<_>>();
    if !charged.is_empty() {
        let _ = writeln!(text, "{TAG}UNITY_ATOM_ATTR");
        for (index, charge) in charged {
            if charge.fract() != 0.0 {
                return Err(MolError::unsupported(format!(
                    "MOL2 cannot store the formal charge {charge} of atom {}",
                    index + 1
                )));
            }
            let _ = writeln!(text, "{} 1\ncharge {charge:.0}", index + 1);
        }
    }
    if let Some(cell) = record.frame.cell() {
        text.push_str(&crystal_line(cell)?);
    }
    for retained in &record.retained {
        if record.source == MoleculeFormat::Mol2 && retained.section != STATUS_BITS {
            let _ = writeln!(text, "{TAG}{}", retained.section);
            for line in &retained.lines {
                let _ = writeln!(text, "{line}");
            }
        }
    }
    text.push('\n');
    Ok(text)
}

const STATUS_BITS: &str = "MOLECULE status bits";

/// The residue name, followed by the residue number where it differs from the
/// position of the substructure.
fn substructure_name(record: &MoleculeRecord, residue: usize) -> MolResult<String> {
    let info = &record.structure.residues[residue];
    let name = word(&info.name, "residue name")?;
    Ok(match info.source_number {
        Some(number) if usize::try_from(number) != Ok(residue + 1) => format!("{name}{number}"),
        _ => name.to_owned(),
    })
}

fn crystal_line(cell: &Cell) -> MolResult<String> {
    if cell.periodicity != [Periodicity::Periodic; 3] {
        return Err(MolError::unsupported(
            "MOL2 stores only cells that are periodic in three directions",
        ));
    }
    let [a, b, c] = cell.vectors;
    if [a[1], a[2], b[2]].iter().any(|value| value.abs() > 1.0e-10) {
        return Err(MolError::unsupported(
            "MOL2 cannot store the orientation of this cell",
        ));
    }
    let dot =
        |left: [f64; 3], right: [f64; 3]| left.iter().zip(right).map(|(x, y)| x * y).sum::<f64>();
    let length = |vector: [f64; 3]| dot(vector, vector).sqrt();
    let angle = |left: [f64; 3], right: [f64; 3]| {
        (dot(left, right) / (length(left) * length(right)))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees()
    };
    Ok(format!(
        "{TAG}CRYSIN\n{:.4} {:.4} {:.4} {:.4} {:.4} {:.4} 1 1\n",
        length(a) * 10.0,
        length(b) * 10.0,
        length(c) * 10.0,
        angle(b, c),
        angle(a, c),
        angle(a, b)
    ))
}

impl<W: Write> MoleculeWriter for Mol2Writer<W> {
    fn write_record(&mut self, record: &MoleculeRecord) -> MolResult<Vec<String>> {
        let losses =
            record.check_losses(MoleculeFormat::Mol2, self.options.drop_unrepresentable)?;
        self.writer
            .write_all(write_text(record)?.as_bytes())
            .map_err(|error| MolError::io(format!("cannot write MOL2: {error}")))?;
        Ok(losses)
    }

    fn finish(&mut self) -> MolResult<()> {
        self.writer
            .flush()
            .map_err(|error| MolError::io(format!("cannot write MOL2: {error}")))
    }
}
