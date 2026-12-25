//! Bonded-type tables and the lookup rules `grompp` applies to them.

use std::collections::HashMap;

use mol_core::MolResult;

use super::parse::{error, parse_f64, parse_u32, RawDihedralKind};
use super::preprocess::SourceLine;

/// Phase (degrees), force constant, and multiplicity.
pub(crate) type DihedralParameters = (f64, f64, u32);

#[derive(Debug, Clone)]
struct DihedralType {
    /// `X` matches any atom type.
    types: [String; 4],
    parameters: Vec<DihedralParameters>,
}

#[derive(Debug, Default)]
pub(crate) struct BondedTypes {
    bonds: HashMap<[String; 2], (f64, f64)>,
    angles: HashMap<[String; 3], (f64, f64)>,
    constraints: HashMap<[String; 2], f64>,
    /// Functions 1 and 9 share one table.
    proper: Vec<DihedralType>,
    improper: Vec<DihedralType>,
}

fn canonical<const N: usize>(types: [&str; N]) -> [String; N] {
    let mut reversed = types;
    reversed.reverse();
    types.min(reversed).map(str::to_owned)
}

impl BondedTypes {
    // Later entries replace earlier ones, as in grompp. Entries for functions
    // outside the subset are skipped here; using such a function is an error.

    pub fn add_bond(&mut self, line: &SourceLine, fields: &[String]) -> MolResult<()> {
        if fields.len() < 3 {
            return Err(error(line, "[bondtypes] requires two types and a function"));
        }
        if parse_u32(line, &fields[2], "function")? == 1 {
            let [length, constant] = numbers(line, &fields[3..], "bond type")?;
            self.bonds
                .insert(canonical([&fields[0], &fields[1]]), (length, constant));
        }
        Ok(())
    }

    pub fn add_angle(&mut self, line: &SourceLine, fields: &[String]) -> MolResult<()> {
        if fields.len() < 4 {
            return Err(error(
                line,
                "[angletypes] requires three types and a function",
            ));
        }
        if parse_u32(line, &fields[3], "function")? == 1 {
            let [angle, constant] = numbers(line, &fields[4..], "angle type")?;
            self.angles.insert(
                canonical([&fields[0], &fields[1], &fields[2]]),
                (angle, constant),
            );
        }
        Ok(())
    }

    pub fn add_constraint(&mut self, line: &SourceLine, fields: &[String]) -> MolResult<()> {
        if fields.len() < 4 {
            return Err(error(
                line,
                "[constrainttypes] requires two types, a function, and a length",
            ));
        }
        if matches!(parse_u32(line, &fields[2], "function")?, 1 | 2) {
            let [length] = numbers(line, &fields[3..], "constraint type")?;
            self.constraints
                .insert(canonical([&fields[0], &fields[1]]), length);
        }
        Ok(())
    }

    pub fn add_dihedral(&mut self, line: &SourceLine, fields: &[String]) -> MolResult<()> {
        let is_function = |index: usize| {
            fields
                .get(index)
                .is_some_and(|value| is_single_digit(value))
        };
        let (types, function_index) = if is_function(2) {
            // Two types: the outer pair for impropers, the inner pair otherwise.
            let (first, second) = (&fields[0], &fields[1]);
            let types = if matches!(fields[2].as_str(), "2" | "4") {
                [first.as_str(), "X", "X", second]
            } else {
                ["X", first, second, "X"]
            };
            (types, 2)
        } else if is_function(4) {
            (
                [
                    fields[0].as_str(),
                    fields[1].as_str(),
                    fields[2].as_str(),
                    fields[3].as_str(),
                ],
                4,
            )
        } else {
            return Err(error(
                line,
                "[dihedraltypes] requires two or four types and a function",
            ));
        };
        let function = parse_u32(line, &fields[function_index], "function")?;
        let table = match function {
            1 | 9 => &mut self.proper,
            4 => &mut self.improper,
            _ => return Ok(()),
        };
        let values = &fields[function_index + 1..];
        let [phase, constant] = numbers(line, values, "dihedral type")?;
        let multiplicity = values
            .get(2)
            .ok_or_else(|| error(line, "dihedral type requires a multiplicity"))?;
        let parameters = (
            phase,
            constant,
            parse_u32(line, multiplicity, "multiplicity")?,
        );
        let types = types.map(str::to_owned);
        if function == 9 {
            // Consecutive lines with the same types add up.
            if let Some(last) = table.last_mut().filter(|last| last.types == types) {
                last.parameters.push(parameters);
                return Ok(());
            }
        }
        let mut reversed = types.clone();
        reversed.reverse();
        let existing = table
            .iter_mut()
            .find(|entry| entry.types == types || entry.types == reversed);
        match existing {
            Some(entry) if function == 9 => {
                if entry.parameters != [parameters] {
                    return Err(error(
                        line,
                        "lines of a function 9 dihedral type must be consecutive",
                    ));
                }
            }
            Some(entry) => entry.parameters = vec![parameters],
            None => table.push(DihedralType {
                types,
                parameters: vec![parameters],
            }),
        }
        Ok(())
    }

    pub fn bond(&self, types: [&str; 2]) -> Option<(f64, f64)> {
        self.bonds.get(&canonical(types)).copied()
    }

    pub fn angle(&self, types: [&str; 3]) -> Option<(f64, f64)> {
        self.angles.get(&canonical(types)).copied()
    }

    pub fn constraint(&self, types: [&str; 2]) -> Option<f64> {
        self.constraints.get(&canonical(types)).copied()
    }

    /// Finds the first entry with the most exact, non-wildcard type matches.
    pub fn dihedral(
        &self,
        kind: RawDihedralKind,
        types: [&str; 4],
    ) -> Option<&[DihedralParameters]> {
        let table = match kind {
            RawDihedralKind::Proper => &self.proper,
            RawDihedralKind::Improper => &self.improper,
        };
        let mut reversed = types;
        reversed.reverse();
        let mut best: Option<(usize, &DihedralType)> = None;
        for entry in table {
            let matches = exact_matches(&entry.types, types)
                .into_iter()
                .chain(exact_matches(&entry.types, reversed))
                .max();
            if let Some(count) = matches {
                if best.is_none_or(|(previous, _)| count > previous) {
                    best = Some((count, entry));
                }
            }
        }
        best.map(|(_, entry)| entry.parameters.as_slice())
    }
}

/// Number of exact matches, or `None` when the entry does not apply.
fn exact_matches(entry: &[String; 4], types: [&str; 4]) -> Option<usize> {
    let mut count = 0;
    for (pattern, actual) in entry.iter().zip(types) {
        if pattern == actual {
            count += 1;
        } else if pattern != "X" {
            return None;
        }
    }
    Some(count)
}

fn is_single_digit(value: &str) -> bool {
    value.len() == 1 && value.as_bytes()[0].is_ascii_digit()
}

fn numbers<const N: usize>(
    line: &SourceLine,
    fields: &[String],
    label: &str,
) -> MolResult<[f64; N]> {
    let mut values = [0.0; N];
    for (index, value) in values.iter_mut().enumerate() {
        let field = fields
            .get(index)
            .ok_or_else(|| error(line, format!("{label} has too few parameters")))?;
        *value = parse_f64(line, field, label)?;
    }
    Ok(values)
}
