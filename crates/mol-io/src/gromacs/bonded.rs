//! Bonded-type tables and the lookup rules `grompp` applies to them.

use std::collections::{HashMap, HashSet};

use mol_core::MolResult;

use super::parse::{
    error, parse_f64, parse_u32, parse_usize, without_equal_b_state, RawCmapType, RawDihedralKind,
};
use super::preprocess::SourceLine;

/// Phase (degrees), force constant, and multiplicity.
pub(crate) type DihedralParameters = (f64, f64, u32);

#[derive(Debug, Clone)]
struct DihedralType<P> {
    /// `X` matches any atom type.
    types: [String; 4],
    parameters: P,
}

type PeriodicType = DihedralType<Vec<DihedralParameters>>;

pub(crate) struct DihedralMatch<'a> {
    pub parameters: &'a [DihedralParameters],
    /// Type strings in the same orientation as the matched atoms.
    pub types: [&'a str; 4],
}

#[derive(Debug, Default)]
pub(crate) struct LeapReordering {
    improper_types: HashSet<[String; 4]>,
    improper_indices: HashSet<[usize; 4]>,
}

impl LeapReordering {
    pub fn reorder(
        &mut self,
        kind: RawDihedralKind,
        mut atoms: [usize; 4],
        types: [&str; 4],
        force_constant: f64,
    ) -> [usize; 4] {
        let mut typed_atoms: [(String, usize); 4] = std::array::from_fn(|index| {
            let atom_type = if types[index] == "X" {
                " "
            } else {
                types[index]
            };
            (atom_type.to_owned(), atoms[index])
        });
        if force_constant != 0.0
            && (typed_atoms[0].0 > typed_atoms[3].0
                || (typed_atoms[0].0 == typed_atoms[3].0 && typed_atoms[1].0 > typed_atoms[2].0))
        {
            typed_atoms.reverse();
            atoms.reverse();
        }
        if kind == RawDihedralKind::Improper {
            let atom_types = std::array::from_fn(|index| typed_atoms[index].0.clone());
            if !self.improper_types.contains(&atom_types) && !self.improper_indices.contains(&atoms)
            {
                self.improper_types.insert(atom_types);
                self.improper_indices.insert(atoms);
            } else {
                let mut noncentral = [
                    typed_atoms[0].clone(),
                    typed_atoms[1].clone(),
                    typed_atoms[3].clone(),
                ];
                noncentral.sort();
                atoms[0] = noncentral[0].1;
                atoms[1] = noncentral[1].1;
                atoms[3] = noncentral[2].1;
            }
        }
        atoms
    }
}

#[derive(Debug, Default)]
pub(crate) struct BondedTypes {
    bonds: HashMap<[String; 2], (f64, f64)>,
    angles: HashMap<[String; 3], (f64, f64)>,
    urey_bradley: HashMap<[String; 3], (f64, f64)>,
    constraints: HashMap<[String; 2], f64>,
    /// Functions 1 and 9 share one table.
    proper: Vec<PeriodicType>,
    improper: Vec<PeriodicType>,
    improper_harmonic: Vec<PeriodicType>,
    /// Functions 3 and 5; the latter is converted when it is read, as in grompp.
    ryckaert_bellemans: Vec<DihedralType<[f64; 6]>>,
    /// Function 8: table number and scale. Here grompp knows no wildcards.
    tabulated: HashMap<[String; 4], (usize, f64)>,
    cmap_indexes: HashMap<[String; 5], usize>,
    cmap_types: Vec<RawCmapType>,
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
        let function = parse_u32(line, &fields[3], "function")?;
        if function == 1 {
            let [angle, constant] = numbers(line, &fields[4..], "angle type")?;
            self.angles.insert(
                canonical([&fields[0], &fields[1], &fields[2]]),
                (angle, constant),
            );
        } else if function == 5 {
            let [angle, constant, distance, ub_constant] =
                numbers(line, &fields[4..], "Urey-Bradley angle type")?;
            let key = canonical([&fields[0], &fields[1], &fields[2]]);
            self.angles.insert(key.clone(), (angle, constant));
            if ub_constant != 0.0 {
                self.urey_bradley.insert(key, (distance, ub_constant));
            }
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
        let types = types.map(str::to_owned);
        if let Some(coefficients) =
            ryckaert_bellemans_parameters(line, function, &fields[function_index + 1..])?
        {
            let mut reversed = types.clone();
            reversed.reverse();
            let table = &mut self.ryckaert_bellemans;
            match table
                .iter_mut()
                .find(|entry| entry.types == types || entry.types == reversed)
            {
                Some(entry) => entry.parameters = coefficients,
                None => table.push(DihedralType {
                    types,
                    parameters: coefficients,
                }),
            }
            return Ok(());
        }
        if function == 8 {
            let parameters = tabulated_parameters(line, fields, function_index + 1)?;
            self.tabulated
                .insert(canonical(types.each_ref().map(String::as_str)), parameters);
            return Ok(());
        }
        let table = match function {
            1 | 9 => &mut self.proper,
            4 => &mut self.improper,
            2 => &mut self.improper_harmonic,
            _ => return Ok(()),
        };
        let values = &fields[function_index + 1..];
        let [phase, constant] = numbers(line, values, "dihedral type")?;
        let parameters = if function == 2 {
            (phase, constant, 1)
        } else {
            let multiplicity = values
                .get(2)
                .ok_or_else(|| error(line, "dihedral type requires a multiplicity"))?;
            (
                phase,
                constant,
                parse_u32(line, multiplicity, "multiplicity")?,
            )
        };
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

    /// `[ cmaptypes ]`: five atom types, function 1, `size size`, then `size * size` values.
    pub fn add_cmap(&mut self, line: &SourceLine, fields: &[String]) -> MolResult<()> {
        if fields.len() < 8 {
            return Err(error(
                line,
                "[cmaptypes] requires five types, a function, two grid sizes, and values",
            ));
        }
        if parse_u32(line, &fields[5], "function")? != 1 {
            return Ok(());
        }
        let size_x = parse_u32(line, &fields[6], "CMAP grid size")? as usize;
        let size_y = parse_u32(line, &fields[7], "CMAP grid size")? as usize;
        if size_x != size_y || size_x < 4 {
            return Err(error(
                line,
                "CMAP grids must be square with at least four points per axis",
            ));
        }
        let expected = size_x * size_y;
        let values = &fields[8..];
        if values.len() != expected {
            return Err(error(
                line,
                format!(
                    "CMAP grid expects {expected} values, found {}",
                    values.len()
                ),
            ));
        }
        let energies = values
            .iter()
            .map(|value| parse_f64(line, value, "CMAP energy"))
            .collect::<MolResult<Vec<_>>>()?;
        let grid = RawCmapType {
            size: size_x,
            energies_kj_per_mol: energies,
        };
        let types: [String; 5] = std::array::from_fn(|index| fields[index].clone());
        if let Some(index) = self.cmap_indexes.get(&types) {
            self.cmap_types[*index] = grid;
        } else {
            self.cmap_indexes.insert(types, self.cmap_types.len());
            self.cmap_types.push(grid);
        }
        Ok(())
    }

    pub fn cmap_types(&self) -> &[RawCmapType] {
        &self.cmap_types
    }

    /// Exact five-type match in the listed orientation.
    pub fn cmap(&self, types: [&str; 5]) -> Option<usize> {
        let key = types.map(str::to_owned);
        self.cmap_indexes.get(&key).copied()
    }

    pub fn bond(&self, types: [&str; 2]) -> Option<(f64, f64)> {
        self.bonds.get(&canonical(types)).copied()
    }

    pub fn angle(&self, types: [&str; 3]) -> Option<(f64, f64)> {
        self.angles.get(&canonical(types)).copied()
    }

    pub fn urey_bradley(&self, types: [&str; 3]) -> Option<(f64, f64)> {
        self.urey_bradley.get(&canonical(types)).copied()
    }

    pub fn constraint(&self, types: [&str; 2]) -> Option<f64> {
        self.constraints.get(&canonical(types)).copied()
    }

    /// Finds the first entry with the most exact, non-wildcard type matches.
    pub fn dihedral(&self, kind: RawDihedralKind, types: [&str; 4]) -> Option<DihedralMatch<'_>> {
        let table = match kind {
            RawDihedralKind::Proper => &self.proper,
            RawDihedralKind::Improper => &self.improper,
            RawDihedralKind::ImproperHarmonic => &self.improper_harmonic,
        };
        best_match(table, types).map(|(entry, reversed)| {
            let mut types = std::array::from_fn(|index| entry.types[index].as_str());
            if reversed {
                types.reverse();
            }
            DihedralMatch {
                parameters: entry.parameters.as_slice(),
                types,
            }
        })
    }

    pub fn ryckaert_bellemans(&self, types: [&str; 4]) -> Option<[f64; 6]> {
        best_match(&self.ryckaert_bellemans, types).map(|(entry, _)| entry.parameters)
    }

    pub fn tabulated(&self, types: [&str; 4]) -> Option<(usize, f64)> {
        self.tabulated.get(&canonical(types)).copied()
    }
}

/// Table number and scale of a function 8 dihedral, which begin at field `start`.
pub(super) fn tabulated_parameters(
    line: &SourceLine,
    fields: &[String],
    start: usize,
) -> MolResult<(usize, f64)> {
    let fields = without_equal_b_state(line, fields, start, 2)?;
    let [table, scale] = &fields[start..] else {
        return Err(error(
            line,
            "dihedral function 8 requires a table number and a scale",
        ));
    };
    Ok((
        parse_usize(line, table, "table number")?,
        parse_f64(line, scale, "table scale")?,
    ))
}

/// Coefficients of a function 3 or function 5 dihedral; `None` for other functions.
pub(super) fn ryckaert_bellemans_parameters(
    line: &SourceLine,
    function: u32,
    fields: &[String],
) -> MolResult<Option<[f64; 6]>> {
    let count = |expected| {
        if fields.len() == expected {
            Ok(())
        } else {
            Err(error(
                line,
                format!("dihedral function {function} requires {expected} parameters"),
            ))
        }
    };
    match function {
        3 => {
            count(6)?;
            numbers(line, fields, "Ryckaert-Bellemans dihedral").map(Some)
        }
        5 => {
            count(4)?;
            let [f1, f2, f3, f4] = numbers(line, fields, "Fourier dihedral")?;
            Ok(Some([
                f2 + 0.5 * (f1 + f3),
                0.5 * (3.0 * f3 - f1),
                4.0 * f4 - f2,
                -2.0 * f3,
                -4.0 * f4,
                0.0,
            ]))
        }
        _ => Ok(None),
    }
}

/// The first entry with the most exact, non-wildcard type matches, and whether
/// it matches in reverse.
fn best_match<'a, P>(
    table: &'a [DihedralType<P>],
    types: [&str; 4],
) -> Option<(&'a DihedralType<P>, bool)> {
    let mut best: Option<(usize, &DihedralType<P>, bool)> = None;
    for entry in table {
        let forward = exact_matches(&entry.types, types);
        let mut reversed_types = entry.types.clone();
        reversed_types.reverse();
        let reversed = exact_matches(&reversed_types, types);
        let (count, reversed) = match (forward, reversed) {
            (Some(forward), Some(reversed)) => (forward.max(reversed), reversed > forward),
            (Some(forward), None) => (forward, false),
            (None, Some(reversed)) => (reversed, true),
            (None, None) => continue,
        };
        if best.is_none_or(|(previous, _, _)| count > previous) {
            best = Some((count, entry, reversed));
        }
    }
    best.map(|(_, entry, reversed)| (entry, reversed))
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
