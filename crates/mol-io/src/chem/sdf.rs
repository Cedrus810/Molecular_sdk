//! SDF and MOL files, V2000 and V3000.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{BufRead, Write};

use mol_core::{AtomId, BondOrder, Frame, MolError, MolResult, NewAtom, StructureBuilder};

use super::elements::{reference_mass, symbol};
use super::{
    angstrom, single_line, AtomChemistry, BondChemistry, BondStereo, DataItem, Lines,
    MoleculeFormat, MoleculeReader, MoleculeRecord, MoleculeWriteOptions, MoleculeWriter, Radical,
};

/// Dative bond of V3000, from donor to acceptor.
pub(super) const DATIVE: &str = "9";
/// Largest atom and bond count of a V2000 counts line.
const V2000_LIMIT: usize = 999;
const V3000_PREFIX: &str = "M  V30 ";

/// Streams the records of an SDF file, or the one record of a MOL file.
#[derive(Debug)]
pub struct SdfReader<R> {
    lines: Lines<R>,
}

impl<R> std::fmt::Debug for Lines<R> {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("Lines")
            .field("number", &self.number)
            .finish_non_exhaustive()
    }
}

/// Atoms and bonds while a record is read.
#[derive(Default)]
struct Builder {
    structure: StructureBuilder,
    ids: Vec<AtomId>,
    positions: Vec<f64>,
    atoms: Vec<AtomChemistry>,
    bonds: Vec<BondChemistry>,
}

impl Builder {
    fn atom(
        &mut self,
        element: &str,
        position: [f64; 3],
        charge: i32,
        chemistry: AtomChemistry,
    ) -> MolResult<()> {
        let atom = NewAtom::new(element)
            .with_element(element)
            .with_formal_charge(f64::from(charge));
        self.ids.push(self.structure.add_atom(atom)?);
        self.positions.extend(position);
        self.atoms.push(chemistry);
        Ok(())
    }

    fn bond(
        &mut self,
        ends: [usize; 2],
        order: BondOrder,
        chemistry: BondChemistry,
    ) -> MolResult<()> {
        self.structure
            .add_bond(self.ids[ends[0]], self.ids[ends[1]], order)?;
        self.bonds.push(chemistry);
        Ok(())
    }
}

impl<R: BufRead> SdfReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            lines: Lines::new(reader),
        }
    }

    /// Next line of a record that has begun.
    fn line(&mut self) -> MolResult<String> {
        self.lines
            .next()?
            .ok_or_else(|| self.lines.error("the file ends inside a molecule"))
    }

    fn column<T: std::str::FromStr + Default>(
        &self,
        line: &str,
        range: std::ops::Range<usize>,
        what: &str,
    ) -> MolResult<T> {
        let text = line.get(range.start.min(line.len())..range.end.min(line.len()));
        match text.map(str::trim) {
            None => Err(self.lines.error("the line has misplaced columns")),
            Some("") => Ok(T::default()),
            Some(text) => self.lines.number(text, what),
        }
    }

    /// Element of an atom symbol, with the isotope that `D` and `T` stand for.
    fn element(&self, text: &str) -> MolResult<(&'static str, Option<u32>)> {
        match text {
            "D" => Ok(("H", Some(2))),
            "T" => Ok(("H", Some(3))),
            _ => symbol(text).map(|element| (element, None)).ok_or_else(|| {
                self.lines.unsupported(format!(
                    "\"{text}\" is not an element; query atoms and R groups are not supported"
                ))
            }),
        }
    }

    fn radical(&self, code: u32) -> MolResult<Option<Radical>> {
        Ok(match code {
            0 => None,
            1 => Some(Radical::Singlet),
            2 => Some(Radical::Doublet),
            3 => Some(Radical::Triplet),
            _ => return Err(self.lines.error(format!("unknown radical code {code}"))),
        })
    }

    fn order(&self, code: u32) -> MolResult<(BondOrder, Option<String>)> {
        Ok(match code {
            1 => (BondOrder::Single, None),
            2 => (BondOrder::Double, None),
            3 => (BondOrder::Triple, None),
            4 => (BondOrder::Aromatic, None),
            9 => (BondOrder::Unknown, Some(DATIVE.to_owned())),
            _ => {
                return Err(self.lines.unsupported(format!(
                    "bond type {code} is a query or a hydrogen bond, not a covalent bond"
                )))
            }
        })
    }

    fn v2000(&mut self, counts: &str, record: &mut MoleculeRecord) -> MolResult<Builder> {
        let atom_count = self.column::<usize>(counts, 0..3, "atom count")?;
        let bond_count = self.column::<usize>(counts, 3..6, "bond count")?;
        for (range, what) in [(6..9, "atom lists"), (15..18, "text entries")] {
            if self.column::<usize>(counts, range, what)? != 0 {
                return Err(self.lines.unsupported(format!("{what} are not supported")));
            }
        }
        record.chiral = self.column::<u32>(counts, 12..15, "chiral flag")? == 1;

        let mut rows = Vec::with_capacity(atom_count);
        for _ in 0..atom_count {
            let line = self.line()?;
            if !line.is_ascii() {
                return Err(self.lines.error("atom lines must be ASCII"));
            }
            let mut position = [0.0; 3];
            for (axis, value) in position.iter_mut().enumerate() {
                let text = line
                    .get(10 * axis..10 * (axis + 1))
                    .ok_or_else(|| self.lines.error("the atom line is too short"))?;
                *value = self.lines.coordinate(text)?;
            }
            let (element, isotope) =
                self.element(line.get(31..34.min(line.len())).map_or("", str::trim))?;
            let difference = self.column::<i32>(&line, 34..36, "mass difference")?;
            let isotope = if difference == 0 {
                isotope
            } else {
                reference_mass(element).and_then(|mass| mass.checked_add_signed(difference))
            };
            let (charge, radical) = match self.column::<u32>(&line, 36..39, "charge")? {
                0 => (0, None),
                4 => (0, Some(Radical::Doublet)),
                code @ 1..=7 => (4 - code as i32, None),
                code => return Err(self.lines.error(format!("unknown charge code {code}"))),
            };
            for (range, what) in [
                (42..45, "hydrogen count"),
                (45..48, "stereo care"),
                (63..66, "inversion"),
                (66..69, "exact change"),
            ] {
                if self.column::<i32>(&line, range, what)? != 0 {
                    return Err(self.lines.unsupported(format!(
                        "the {what} field belongs to queries and reactions"
                    )));
                }
            }
            let some = |value: u32| (value != 0).then_some(value);
            let chemistry = AtomChemistry {
                isotope,
                radical,
                parity: some(self.column(&line, 39..42, "parity")?).map(|value| value as u8),
                valence: some(self.column(&line, 48..51, "valence")?).map(|value| {
                    if value == 15 {
                        0
                    } else {
                        value as u8
                    }
                }),
                atom_map: some(self.column(&line, 60..63, "atom map number")?),
                ..AtomChemistry::default()
            };
            rows.push((element, position, charge, chemistry));
        }
        let mut bonds = Vec::with_capacity(bond_count);
        for _ in 0..bond_count {
            let line = self.line()?;
            let mut ends = [0; 2];
            for (index, end) in ends.iter_mut().enumerate() {
                let number =
                    self.column::<usize>(&line, 3 * index..3 * (index + 1), "atom number")?;
                *end = number
                    .checked_sub(1)
                    .filter(|end| *end < atom_count)
                    .ok_or_else(|| self.lines.error(format!("the bond names atom {number}")))?;
            }
            let code = self.column(&line, 6..9, "bond type")?;
            let (order, source_type) = self.order(code)?;
            let stereo = match (self.column::<u32>(&line, 9..12, "bond stereo")?, order) {
                (0, _) => None,
                (1, _) => Some(BondStereo::Up),
                (6, _) => Some(BondStereo::Down),
                (4, _) | (3, BondOrder::Double) => Some(BondStereo::Either),
                (code, _) => {
                    return Err(self.lines.error(format!("unknown bond stereo code {code}")))
                }
            };
            if self.column::<i32>(&line, 15..18, "bond topology")? != 0
                || self.column::<i32>(&line, 18..21, "reacting center")? != 0
            {
                return Err(self
                    .lines
                    .unsupported("bond topology and reacting centers belong to queries"));
            }
            bonds.push((
                ends,
                order,
                BondChemistry {
                    source_type,
                    stereo,
                },
            ));
        }

        let mut charges_replaced = false;
        let mut isotopes_replaced = false;
        loop {
            let line = self.line()?;
            let code = line.get(..6).unwrap_or(&line);
            match code {
                "M  END" => break,
                "M  CHG" | "M  RAD" => {
                    // Either line replaces all charges and radicals of the atom block.
                    if !std::mem::replace(&mut charges_replaced, true) {
                        for row in &mut rows {
                            row.2 = 0;
                            row.3.radical = None;
                        }
                    }
                    for (atom, value) in self.pairs(&line, atom_count)? {
                        if code == "M  CHG" {
                            rows[atom].2 = value;
                        } else {
                            rows[atom].3.radical =
                                self.radical(u32::try_from(value).unwrap_or(u32::MAX))?;
                        }
                    }
                }
                "M  ISO" => {
                    if !std::mem::replace(&mut isotopes_replaced, true) {
                        for row in &mut rows {
                            row.3.isotope = None;
                        }
                    }
                    for (atom, value) in self.pairs(&line, atom_count)? {
                        rows[atom].3.isotope = Some(
                            u32::try_from(value)
                                .map_err(|_| self.lines.error("isotope masses are positive"))?,
                        );
                    }
                }
                "M  ALS" | "M  RGP" | "M  LOG" | "M  SUB" | "M  UNS" | "M  RBC" | "M  LIN" => {
                    return Err(self
                        .lines
                        .unsupported(format!("{code} belongs to queries and R groups")));
                }
                _ if line.trim().is_empty() => {}
                _ => {
                    record.retain(code.trim_end(), &line);
                    // Aliases and group abbreviations continue on the next line.
                    if line.starts_with("A  ") || line.starts_with("G  ") {
                        let text = self.line()?;
                        record.retain(code.trim_end(), &text);
                    }
                }
            }
        }

        let mut builder = Builder::default();
        for (element, position, charge, chemistry) in rows {
            builder.atom(element, position, charge, chemistry)?;
        }
        for (ends, order, chemistry) in bonds {
            builder.bond(ends, order, chemistry)?;
        }
        Ok(builder)
    }

    /// `(atom, value)` entries of a property line.
    fn pairs(&self, line: &str, atom_count: usize) -> MolResult<Vec<(usize, i32)>> {
        let count = self.column::<usize>(line, 6..9, "entry count")?;
        (0..count)
            .map(|entry| {
                let start = 9 + 8 * entry;
                let atom = self.column::<usize>(line, start..start + 4, "atom number")?;
                let value = self.column::<i32>(line, start + 4..start + 8, "value")?;
                atom.checked_sub(1)
                    .filter(|atom| *atom < atom_count)
                    .map(|atom| (atom, value))
                    .ok_or_else(|| self.lines.error(format!("the line names atom {atom}")))
            })
            .collect()
    }

    /// Logical V3000 line, joined where a dash continues it.
    fn v3000_line(&mut self) -> MolResult<Option<String>> {
        let mut text = String::new();
        loop {
            let line = self.line()?;
            if line.trim_end() == "M  END" && text.is_empty() {
                return Ok(None);
            }
            let part = line
                .strip_prefix(V3000_PREFIX)
                .or_else(|| line.strip_prefix(V3000_PREFIX.trim_end()))
                .ok_or_else(|| {
                    self.lines
                        .error("expected a line starting with \"M  V30 \"")
                })?;
            match part.trim_end().strip_suffix('-') {
                Some(part) => text.push_str(part),
                None => {
                    text.push_str(part);
                    return Ok(Some(text));
                }
            }
        }
    }

    fn v3000(&mut self, record: &mut MoleculeRecord) -> MolResult<Builder> {
        let mut builder = Builder::default();
        let mut numbers = HashMap::new();
        let mut counts = None;
        let mut block = Vec::<String>::new();
        while let Some(line) = self.v3000_line()? {
            let words = tokens(&line).ok_or_else(|| {
                self.lines
                    .error("a quoted text or a list in parentheses does not end")
            })?;
            let word = |index: usize| words.get(index).map_or("", String::as_str);
            if word(0) == "BEGIN" {
                block.push(word(1).to_owned());
                if !matches!(
                    word(1),
                    "CTAB" | "ATOM" | "BOND" | "SGROUP" | "COLLECTION" | "OBJ3D"
                ) {
                    return Err(self.lines.unsupported(format!("V3000 block {}", word(1))));
                }
                continue;
            }
            if word(0) == "END" {
                if block.pop().as_deref() != Some(word(1)) {
                    return Err(self.lines.error(format!("unexpected END {}", word(1))));
                }
                continue;
            }
            match block.last().map(String::as_str) {
                Some("CTAB") if word(0) == "COUNTS" => {
                    counts = Some([
                        self.lines.number::<usize>(word(1), "atom count")?,
                        self.lines.number::<usize>(word(2), "bond count")?,
                    ]);
                    record.chiral = word(5) == "1";
                }
                Some("ATOM") => {
                    let number = self.lines.number::<usize>(word(0), "atom number")?;
                    if numbers.insert(number, builder.ids.len()).is_some() {
                        return Err(self.lines.error(format!("atom {number} is repeated")));
                    }
                    self.v3000_atom(&words, &mut builder)?;
                }
                Some("BOND") => self.v3000_bond(&words, &numbers, &mut builder)?,
                Some(name @ ("SGROUP" | "COLLECTION" | "OBJ3D")) => {
                    let section = format!("V30 {name}");
                    record.retain(&section, &line);
                }
                _ => return Err(self.lines.unsupported(format!("V3000 line \"{line}\""))),
            }
        }
        if !block.is_empty() {
            return Err(self.lines.error("a V3000 block does not end"));
        }
        if counts != Some([builder.ids.len(), builder.bonds.len()]) {
            return Err(self
                .lines
                .error("the V3000 counts do not match the atoms and bonds"));
        }
        Ok(builder)
    }

    fn v3000_atom(&self, words: &[String], builder: &mut Builder) -> MolResult<()> {
        if words.len() < 6 {
            return Err(self.lines.error("the V3000 atom line is too short"));
        }
        let (element, isotope) = self.element(&words[1])?;
        let mut position = [0.0; 3];
        for (axis, value) in position.iter_mut().enumerate() {
            *value = self.lines.coordinate(&words[2 + axis])?;
        }
        let map = self.lines.number::<u32>(&words[5], "atom map number")?;
        let mut chemistry = AtomChemistry {
            isotope,
            atom_map: (map != 0).then_some(map),
            ..AtomChemistry::default()
        };
        let mut charge = 0;
        for (key, value) in self.options(&words[6..])? {
            match key {
                "CHG" => charge = self.lines.number(value, "charge")?,
                "RAD" => chemistry.radical = self.radical(self.lines.number(value, "radical")?)?,
                "MASS" => chemistry.isotope = Some(self.lines.number(value, "isotope mass")?),
                "CFG" => {
                    let parity = self.lines.number::<u8>(value, "atom parity")?;
                    chemistry.parity = (parity != 0).then_some(parity);
                }
                "VAL" => {
                    let valence = self.lines.number::<i32>(value, "valence")?;
                    chemistry.valence = match valence {
                        0 => None,
                        -1 => Some(0),
                        _ => Some(
                            u8::try_from(valence)
                                .map_err(|_| self.lines.error("invalid valence"))?,
                        ),
                    };
                }
                _ => return Err(self.lines.unsupported(format!("V3000 atom property {key}"))),
            }
        }
        builder.atom(element, position, charge, chemistry)
    }

    fn v3000_bond(
        &self,
        words: &[String],
        numbers: &HashMap<usize, usize>,
        builder: &mut Builder,
    ) -> MolResult<()> {
        if words.len() < 4 {
            return Err(self.lines.error("the V3000 bond line is too short"));
        }
        let (order, source_type) = self.order(self.lines.number(&words[1], "bond type")?)?;
        let mut ends = [0; 2];
        for (index, end) in ends.iter_mut().enumerate() {
            let number = self
                .lines
                .number::<usize>(&words[2 + index], "atom number")?;
            *end = *numbers
                .get(&number)
                .ok_or_else(|| self.lines.error(format!("the bond names atom {number}")))?;
        }
        let mut stereo = None;
        for (key, value) in self.options(&words[4..])? {
            match (key, value) {
                ("CFG", "0") => {}
                ("CFG", "1") => stereo = Some(BondStereo::Up),
                ("CFG", "2") => stereo = Some(BondStereo::Either),
                ("CFG", "3") => stereo = Some(BondStereo::Down),
                _ => {
                    return Err(self
                        .lines
                        .unsupported(format!("V3000 bond property {key}={value}")))
                }
            }
        }
        builder.bond(
            ends,
            order,
            BondChemistry {
                source_type,
                stereo,
            },
        )
    }

    fn options<'a>(&self, words: &'a [String]) -> MolResult<Vec<(&'a str, &'a str)>> {
        words
            .iter()
            .map(|word| {
                word.split_once('=').ok_or_else(|| {
                    self.lines
                        .error(format!("expected KEY=VALUE, not \"{word}\""))
                })
            })
            .collect()
    }

    fn data(&mut self, record: &mut MoleculeRecord) -> MolResult<()> {
        while let Some(line) = self.lines.next()? {
            if line.starts_with("$$$$") {
                return Ok(());
            }
            if line.trim().is_empty() {
                continue;
            }
            let Some(header) = line.strip_prefix('>') else {
                record.retain(TRAILING_TEXT, &line);
                continue;
            };
            let name = match (header.find('<'), header.rfind('>')) {
                (Some(start), Some(end)) if start < end => &header[start + 1..end],
                _ => header.trim(),
            };
            let name = name.to_owned();
            let mut value = Vec::new();
            loop {
                if self
                    .lines
                    .peek()?
                    .is_none_or(|line| line.starts_with("$$$$"))
                {
                    break;
                }
                match self.lines.next()? {
                    Some(line) if !line.trim().is_empty() => value.push(line),
                    _ => break,
                }
            }
            record.data.push(DataItem {
                name,
                value: value.join("\n"),
            });
        }
        Ok(())
    }
}

/// Splits at spaces outside quotes and parentheses. Quotes are kept.
fn tokens(line: &str) -> Option<Vec<String>> {
    let mut words = Vec::new();
    let mut word = String::new();
    let mut quoted = false;
    let mut depth = 0_usize;
    for character in line.chars() {
        match character {
            '"' => quoted = !quoted,
            '(' if !quoted => depth += 1,
            ')' if !quoted => depth = depth.checked_sub(1)?,
            _ => {}
        }
        if character.is_whitespace() && !quoted && depth == 0 {
            if !word.is_empty() {
                words.push(std::mem::take(&mut word));
            }
        } else {
            word.push(character);
        }
    }
    if !word.is_empty() {
        words.push(word);
    }
    (!quoted && depth == 0).then_some(words)
}

impl<R: BufRead> MoleculeReader for SdfReader<R> {
    fn read_record(&mut self) -> MolResult<Option<MoleculeRecord>> {
        let mut header = Vec::with_capacity(4);
        while header.len() < 4 {
            let Some(line) = self.lines.next()? else {
                // Blank lines after the last record.
                if header.iter().all(|line: &String| line.trim().is_empty()) {
                    return Ok(None);
                }
                return Err(self.lines.error("the file ends inside a molecule header"));
            };
            header.push(line);
            // The fourth line holds the counts, so four blank lines are no header.
            if header.len() == 4 && header.iter().all(|line| line.trim().is_empty()) {
                header.remove(0);
            }
        }
        let mut record = MoleculeRecord::new(MoleculeFormat::Sdf);
        record.name = header[0].trim_end().to_owned();
        record.comment = header[2].trim_end().to_owned();
        let counts = &header[3];
        let builder = match counts.get(33..).map(str::trim) {
            Some("V3000") => self.v3000(&mut record)?,
            Some("V2000") => self.v2000(counts, &mut record)?,
            _ => {
                return Err(self
                    .lines
                    .error("the counts line names neither V2000 nor V3000"))
            }
        };
        let mut frame = Frame::with_particle_count(builder.ids.len())?;
        frame.set_positions(builder.positions)?;
        record.frame = frame;
        record.structure = builder.structure.build();
        record.atoms = builder.atoms;
        record.bonds = builder.bonds;
        self.data(&mut record)?;
        record.warn_about_retained();
        record.validate()?;
        Ok(Some(record))
    }
}

/// Writes V2000 records, or V3000 where V2000 has no room.
#[derive(Debug)]
pub struct SdfWriter<W> {
    writer: W,
    options: MoleculeWriteOptions,
}

impl<W: Write> SdfWriter<W> {
    pub fn new(writer: W, options: MoleculeWriteOptions) -> Self {
        Self { writer, options }
    }

    pub fn into_inner(self) -> W {
        self.writer
    }
}

fn charge(record: &MoleculeRecord, atom: usize) -> MolResult<i32> {
    let charge = record.structure.atoms[atom].formal_charge.unwrap_or(0.0);
    if charge.fract() != 0.0 || charge.abs() > 15.0 {
        return Err(MolError::unsupported(format!(
            "SDF cannot store the formal charge {charge} of atom {}",
            atom + 1
        )));
    }
    Ok(charge as i32)
}

fn element(record: &MoleculeRecord, atom: usize) -> MolResult<&'static str> {
    record.structure.atoms[atom]
        .element
        .as_deref()
        .and_then(symbol)
        .ok_or_else(|| {
            MolError::unsupported(format!(
                "SDF needs the element of atom {} ({})",
                atom + 1,
                record.structure.atoms[atom].name
            ))
        })
}

fn bond_code(record: &MoleculeRecord, bond: usize) -> MolResult<u32> {
    Ok(match record.structure.bonds[bond].order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Aromatic => 4,
        BondOrder::Unknown if record.bonds[bond].source_type.as_deref() == Some(DATIVE) => 9,
        BondOrder::Unknown => {
            let bond = &record.structure.bonds[bond];
            return Err(MolError::unsupported(format!(
                "SDF needs the order of the bond between atoms {} and {}",
                bond.first.index() + 1,
                bond.second.index() + 1
            )));
        }
    })
}

const fn radical_code(radical: Radical) -> u32 {
    match radical {
        Radical::Singlet => 1,
        Radical::Doublet => 2,
        Radical::Triplet => 3,
    }
}

/// Whether the record needs V3000, or an error when neither version fits.
fn needs_v3000(record: &MoleculeRecord) -> bool {
    let wide = |value: f64| format!("{value:.4}").len() > 10;
    record.structure.atoms.len() > V2000_LIMIT
        || record.structure.bonds.len() > V2000_LIMIT
        || (0..record.structure.atoms.len())
            .any(|atom| angstrom(record, atom).iter().any(|v| wide(*v)))
        || record
            .atoms
            .iter()
            .any(|atom| atom.atom_map.is_some_and(|map| map > 999))
        || record
            .bonds
            .iter()
            .any(|bond| bond.source_type.as_deref() == Some(DATIVE))
        || record
            .retained
            .iter()
            .any(|text| text.section.starts_with("V30 "))
}

/// Property lines hold at most eight entries.
fn property_lines(text: &mut String, code: &str, entries: &[(usize, i64)]) {
    for chunk in entries.chunks(8) {
        let _ = write!(text, "M  {code}{:3}", chunk.len());
        for (atom, value) in chunk {
            let _ = write!(text, " {:3} {value:3}", atom + 1);
        }
        text.push('\n');
    }
}

fn write_v2000(record: &MoleculeRecord, text: &mut String) -> MolResult<()> {
    let _ = writeln!(
        text,
        "{:3}{:3}  0  0{:3}  0  0  0  0  0999 V2000",
        record.structure.atoms.len(),
        record.structure.bonds.len(),
        u8::from(record.chiral)
    );
    let mut properties = [Vec::new(), Vec::new(), Vec::new()];
    for (index, atom) in record.atoms.iter().enumerate() {
        let [x, y, z] = angstrom(record, index);
        let valence = match atom.valence {
            None => 0,
            Some(0) => 15,
            Some(value) => value,
        };
        let _ = writeln!(
            text,
            "{x:10.4}{y:10.4}{z:10.4} {:<3} 0  0{:3}  0  0{valence:3}  0  0  0{:3}  0  0",
            element(record, index)?,
            atom.parity.unwrap_or(0),
            atom.atom_map.unwrap_or(0)
        );
        let charge = charge(record, index)?;
        if charge != 0 {
            properties[0].push((index, i64::from(charge)));
        }
        if let Some(radical) = atom.radical {
            properties[1].push((index, i64::from(radical_code(radical))));
        }
        if let Some(isotope) = atom.isotope {
            properties[2].push((index, i64::from(isotope)));
        }
    }
    for (index, bond) in record.structure.bonds.iter().enumerate() {
        let stereo = match (record.bonds[index].stereo, bond.order) {
            (None, _) => 0,
            (Some(BondStereo::Up), _) => 1,
            (Some(BondStereo::Down), _) => 6,
            (Some(BondStereo::Either), BondOrder::Double) => 3,
            (Some(BondStereo::Either), _) => 4,
        };
        let _ = writeln!(
            text,
            "{:3}{:3}{:3}{stereo:3}",
            bond.first.index() + 1,
            bond.second.index() + 1,
            bond_code(record, index)?
        );
    }
    for (code, entries) in ["CHG", "RAD", "ISO"].iter().zip(&properties) {
        property_lines(text, code, entries);
    }
    Ok(())
}

fn write_v3000(record: &MoleculeRecord, text: &mut String) -> MolResult<()> {
    let mut line = |content: String| {
        // Lines hold 80 characters; a dash continues them.
        let mut rest = content.as_str();
        while rest.len() > 72 {
            let _ = writeln!(text, "{V3000_PREFIX}{}-", &rest[..72]);
            rest = &rest[72..];
        }
        let _ = writeln!(text, "{V3000_PREFIX}{rest}");
    };
    line("BEGIN CTAB".to_owned());
    line(format!(
        "COUNTS {} {} 0 0 {}",
        record.structure.atoms.len(),
        record.structure.bonds.len(),
        u8::from(record.chiral)
    ));
    line("BEGIN ATOM".to_owned());
    for (index, atom) in record.atoms.iter().enumerate() {
        let [x, y, z] = angstrom(record, index);
        let mut content = format!(
            "{} {} {x:.6} {y:.6} {z:.6} {}",
            index + 1,
            element(record, index)?,
            atom.atom_map.unwrap_or(0)
        );
        let charge = charge(record, index)?;
        if charge != 0 {
            let _ = write!(content, " CHG={charge}");
        }
        if let Some(radical) = atom.radical {
            let _ = write!(content, " RAD={}", radical_code(radical));
        }
        if let Some(isotope) = atom.isotope {
            let _ = write!(content, " MASS={isotope}");
        }
        if let Some(parity) = atom.parity {
            let _ = write!(content, " CFG={parity}");
        }
        match atom.valence {
            None => {}
            Some(0) => content.push_str(" VAL=-1"),
            Some(valence) => {
                let _ = write!(content, " VAL={valence}");
            }
        }
        line(content);
    }
    line("END ATOM".to_owned());
    if !record.structure.bonds.is_empty() {
        line("BEGIN BOND".to_owned());
        for (index, bond) in record.structure.bonds.iter().enumerate() {
            let stereo = match record.bonds[index].stereo {
                None => "",
                Some(BondStereo::Up) => " CFG=1",
                Some(BondStereo::Either) => " CFG=2",
                Some(BondStereo::Down) => " CFG=3",
            };
            line(format!(
                "{} {} {} {}{stereo}",
                index + 1,
                bond_code(record, index)?,
                bond.first.index() + 1,
                bond.second.index() + 1
            ));
        }
        line("END BOND".to_owned());
    }
    for retained in &record.retained {
        if let Some(name) = retained.section.strip_prefix("V30 ") {
            line(format!("BEGIN {name}"));
            for content in &retained.lines {
                line(content.clone());
            }
            line(format!("END {name}"));
        }
    }
    line("END CTAB".to_owned());
    Ok(())
}

fn write_data(record: &MoleculeRecord, text: &mut String) -> MolResult<()> {
    for item in &record.data {
        let name = single_line(&item.name, "an SDF data name")?;
        let blank = !item.value.is_empty() && item.value.lines().any(|line| line.trim().is_empty());
        if blank || item.value.lines().any(|line| line.starts_with("$$$$")) {
            return Err(MolError::unsupported(format!(
                "SDF cannot store the value of \"{name}\": it holds a blank line or $$$$"
            )));
        }
        let _ = write!(text, ">  <{name}>\n{}", item.value);
        text.push_str(if item.value.is_empty() { "\n" } else { "\n\n" });
    }
    Ok(())
}

impl<W: Write> MoleculeWriter for SdfWriter<W> {
    fn write_record(&mut self, record: &MoleculeRecord) -> MolResult<Vec<String>> {
        let mut losses =
            record.check_losses(MoleculeFormat::Sdf, self.options.drop_unrepresentable)?;
        let extended = needs_v3000(record);
        // Property lines of V2000 have no place in V3000.
        let homeless = record.source == MoleculeFormat::Sdf
            && extended
            && record.retained.iter().any(|text| {
                text.section.starts_with(['M', 'A', 'G', 'V', 'S'])
                    && !text.section.starts_with("V30 ")
            });
        if homeless {
            let message = "V2000 property lines of a molecule that needs V3000";
            if !self.options.drop_unrepresentable {
                return Err(MolError::unsupported(format!(
                    "SDF cannot store part of molecule \"{}\": {message}",
                    record.name
                )));
            }
            losses.push(message.to_owned());
        }
        let flat = record
            .frame
            .positions()
            .as_chunks::<3>()
            .0
            .iter()
            .all(|at| at[2] == 0.0);
        let mut text = String::new();
        let _ = writeln!(
            text,
            "{}\n  MolSDK            {}\n{}",
            single_line(&record.name, "a molecule name")?,
            if flat { "2D" } else { "3D" },
            single_line(&record.comment, "a molecule comment")?
        );
        if extended {
            text.push_str("  0  0  0     0  0            999 V3000\n");
            write_v3000(record, &mut text)?;
        } else {
            write_v2000(record, &mut text)?;
            for retained in &record.retained {
                if record.source == MoleculeFormat::Sdf && retained.section != TRAILING_TEXT {
                    for line in &retained.lines {
                        let _ = writeln!(text, "{line}");
                    }
                }
            }
        }
        text.push_str("M  END\n");
        write_data(record, &mut text)?;
        text.push_str("$$$$\n");
        self.writer
            .write_all(text.as_bytes())
            .map_err(|error| MolError::io(format!("cannot write SDF: {error}")))?;
        Ok(losses)
    }

    fn finish(&mut self) -> MolResult<()> {
        self.writer
            .flush()
            .map_err(|error| MolError::io(format!("cannot write SDF: {error}")))
    }
}

/// Section name of stray text between `M  END` and `$$$$`.
const TRAILING_TEXT: &str = "text after the molecule";
